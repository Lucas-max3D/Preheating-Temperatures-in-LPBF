"""Pull the top-surface temperature field out of an Abaqus XY report.

`nodes_top.csv` is a 16.6 GB `writeXYReport` dump in SEPARATE_TABLES layout:
one table per node, each holding the same 477 time points of NT11. Abaqus
writes it with fixed-width records and CRLF endings, which makes it a
fixed-record file in disguise:

    block 1      22996 bytes   (2 header blanks + 2 header lines + 1 blank
                                + 477 data records)
    block k > 1  23000 bytes   (as above with 3 leading blanks)
    record         48 bytes    "<time><temperature>\r\n"

so any node's data can be reached by arithmetic instead of by scanning. The
offsets are checked against the `N: <label>` header of every run before its
data is read, so a wrong assumption fails loudly rather than returning the
neighbouring node's history.

Only the top surface is wanted. The node labels cycle z = 0.010, 0.005, 0.000
in blocks of 1201 (one y-column each), so the surface is 201 contiguous runs
of 1201 nodes — 5.5 GB read instead of 16.6.

Usage:  python convert_top.py <sim_dir> <out_dir>
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..", "..")))
import lpbf_paths

import json
import os
import sys
import time

import numpy as np

REC = 48          # bytes per data record, CRLF included
NDATA = 477       # time points per node: t=0, 475 output points, t=400
BLK = 23000       # bytes per table after the first
FIRST = 22996     # bytes in the first table
HDR = 104         # bytes before the data in a block, once padded uniform

SIM = sys.argv[1] if len(sys.argv) > 1 else \
    _os.path.join(lpbf_paths.SIM_DIR, "Large", "128W_500mms_bidi")
OUT = sys.argv[2] if len(sys.argv) > 2 else \
    os.path.join(os.environ["LOCALAPPDATA"], "FlirSimCache", "Large_128W_500mms_bidi")


def block_start(k):
    return 0 if k == 1 else FIRST + (k - 2) * BLK


def header_len(k):
    return 100 if k == 1 else 104


def parse_run(buf, k0, n):
    """Temperatures for the n nodes starting at label k0, from their raw bytes.

    Both columns are handed to the parser and the time half is thrown away.
    Slicing the temperature out by fixed column looks tempting — the records
    are fixed width — but Abaqus does not right-align the field: most values
    print as `1.03555E+03` starting at column 35 while a round one prints as
    `1000.` starting at 32, so a fixed slice either clips a digit or splits a
    number. Parsing both costs one extra pass over 26 MB per run and cannot
    silently return a wrong number.

    Returns (n, NDATA) float32.
    """
    if k0 == 1:
        # the first table has two fewer blank lines; pad it so every block in
        # the buffer has the same length and header offset
        buf = b"\r\n\r\n" + buf
    a = np.frombuffer(buf, np.uint8).reshape(n, BLK)

    labels = a[:, HDR - 2 - REC: HDR - 2]           # the "X   N: <label>" line
    for i in (0, n // 2, n - 1):                    # cheap end-to-end check
        want = b"N: %d" % (k0 + i)
        if want not in labels[i].tobytes():
            raise AssertionError("node %d: expected %r in %r"
                                 % (k0 + i, want, labels[i].tobytes()))

    d = a[:, HDR: HDR + NDATA * REC].reshape(n, NDATA, REC)[:, :, :REC - 2]
    v = np.fromstring(d.tobytes(), dtype=np.float64, sep=" ")
    if v.size != 2 * n * NDATA:
        raise ValueError("parsed %d numbers, expected %d" % (v.size, 2 * n * NDATA))
    out = v.reshape(n, NDATA, 2)[:, :, 1].astype(np.float32)
    if out.min() < 250.0:
        raise ValueError("temperature %.3f K below ambient — field misaligned"
                         % out.min())
    return out


def main():
    t0 = time.time()
    os.makedirs(OUT, exist_ok=True)
    nodes = np.loadtxt(os.path.join(SIM, "topNodes.txt"), delimiter=",")
    lab = nodes[:, 0].astype(np.int64)
    x, y, z = nodes[:, 1], nodes[:, 2], nodes[:, 3]
    assert np.array_equal(lab, np.arange(1, len(lab) + 1)), "labels not 1..N"

    zt = z.max()                       # local z = 0.010 is global z = 0, the surface
    sel = np.flatnonzero(np.isclose(z, zt))
    xs, ys = np.unique(x[sel]), np.unique(y[sel])
    nx, ny = len(xs), len(ys)
    assert nx * ny == len(sel), "top surface is not a full grid"
    ix = np.searchsorted(xs, x[sel])
    iy = np.searchsorted(ys, y[sel])

    # contiguous runs of labels within the surface selection
    breaks = np.flatnonzero(np.diff(sel) != 1)
    starts = np.concatenate(([0], breaks + 1))
    ends = np.concatenate((breaks + 1, [len(sel)]))
    print("top surface: %d nodes, %d x %d grid, %d runs"
          % (len(sel), nx, ny, len(starts)), flush=True)

    field = np.empty((NDATA, nx, ny), np.float32)
    path = os.path.join(SIM, "nodes_top.csv")
    total = os.path.getsize(path)
    read = 0
    with open(path, "rb") as fh:
        for r, (s, e) in enumerate(zip(starts, ends)):
            k0 = int(sel[s]) + 1
            n = e - s
            beg = block_start(k0)
            end = block_start(k0 + n)          # start of the block after the run
            fh.seek(beg)
            buf = fh.read(end - beg)
            if len(buf) != end - beg:
                raise IOError("short read at node %d" % k0)
            read += len(buf)
            t = parse_run(buf, k0, n)
            field[:, ix[s:e], iy[s:e]] = t.T
            if r % 20 == 0 or r == len(starts) - 1:
                el = time.time() - t0
                print("  run %3d/%d  node %7d  %5.1f%% of file  %.0f s  %.0f MB/s"
                      % (r + 1, len(starts), k0, 100.0 * read / total, el,
                         read / 1e6 / max(el, 1e-9)), flush=True)

    # the time column is the same in every table; take it from the first node
    with open(path, "rb") as fh:
        fh.seek(block_start(1) + header_len(1))
        d = fh.read(NDATA * REC)
    a = np.frombuffer(d, np.uint8).reshape(NDATA, REC)[:, :REC - 2]
    times = np.fromstring(a.tobytes(), dtype=np.float64, sep=" ")[0::2]
    assert len(times) == NDATA

    np.save(os.path.join(OUT, "top_NT11.npy"), field)
    np.save(os.path.join(OUT, "times.npy"), times)
    np.save(os.path.join(OUT, "x.npy"), xs.astype(np.float32))
    np.save(os.path.join(OUT, "y.npy"), ys.astype(np.float32))
    meta = {
        "source": path, "nodes": int(len(sel)), "nx": int(nx), "ny": int(ny),
        "ntimes": int(NDATA), "z_local": float(zt), "z_global": 0.0,
        "units": {"length": "mm", "time": "s", "temperature": "K"},
        "t_min": float(times.min()), "t_max": float(times.max()),
        "T_min": float(field.min()), "T_max": float(field.max()),
        "bytes_read": int(read), "seconds": round(time.time() - t0, 1),
    }
    with open(os.path.join(OUT, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    print(json.dumps(meta, indent=1), flush=True)


if __name__ == "__main__":
    main()
