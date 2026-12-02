"""The FlirSimulation set: 36 Abaqus runs, and pre-heat extracted from them.

``$LPBF_SIM/{Large,medium,Small}/<condition>`` holds one run
per processing condition and sample length. Each carries the same files as the
older single run next door — `nodes_top.csv`, `topNodes.txt` and an `ESL_*.csv`
event series — but there are 36 of them and `nodes_top.csv` alone totals 317 GB,
so nothing here reads the share more than once.

Two stages:

  convert   stream the top third of one `nodes_top.csv` into a local
            `top_NT11.npy` (shape (increments, nx, ny), float32). This is the
            only expensive step: about a third of each file, ~107 GB over the
            whole set.
  preheat   derived from that array in memory, so the three hyper-parameters
            can be changed freely without touching the share again.

The dump is a fixed-record file in disguise, as it was for the earlier run: the
geometry differs per sample length but the layout does not, so every constant
below is derived from the run's own `topNodes.txt` rather than assumed.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..")))
import lpbf_paths

import json
import math
import os
import re
import threading
import time

import numpy as np

ROOT = lpbf_paths.SIM_DIR
CACHE = os.path.join(os.environ.get("LOCALAPPDATA", "."), "FlirSimCache2")
SIZES = ("Large", "medium", "Small")

GEOM_VER = 2      # bump when the geometry dict changes shape
REC = 48          # bytes per data record, CRLF included
HDR = 104         # bytes before the data in a block, once padded uniform


def key_of(size, cond):
    return "%s__%s" % (size, cond)


def parts_of(key):
    a, _, b = key.partition("__")
    return a, b


def sim_dir(size, cond):
    return os.path.join(ROOT, size, cond)


def cache_dir(size, cond):
    return os.path.join(CACHE, key_of(size, cond))


def parse_cond(cond):
    """Power, speed and scan pattern out of a folder name."""
    w = re.search(r"(\d+)W", cond)
    v = re.search(r"(\d+)mms", cond)
    return {"power": int(w.group(1)) if w else None,
            "speed": int(v.group(1)) if v else None,
            "scan": "bidi" if re.search(r"bidi", cond, re.I) else "uni"}


def event_series(size, cond):
    """The laser trajectory: rows of (t, x, y, z, power).

    Read from `ESL_*.csv` rather than the 40-120 MB `Job-1.inp`. For the older
    run the two were identical and `ESR_*` was unused; the same holds here, and
    `deck_speed` below re-derives the traverse speed from whichever file this
    returns so a mismatch shows up rather than being assumed away.

    Cached locally on first read. The files are under a kilobyte each, but there
    are 36 of them and reaching across the share for every listing cost a minute
    while a conversion had the link busy.
    """
    cd = cache_dir(size, cond)
    cp = os.path.join(cd, "events.json")
    if os.path.exists(cp):
        try:
            with open(cp) as fh:
                return json.load(fh)
        except (OSError, ValueError):
            pass
    d = sim_dir(size, cond)
    try:
        names = [n for n in os.listdir(d) if n.startswith("ESL_") and n.endswith(".csv")]
    except OSError:
        return []
    if not names:
        return []
    try:
        a = np.loadtxt(os.path.join(d, sorted(names)[0]), delimiter=",")
    except (OSError, ValueError):
        return []
    ev = [[float(v) for v in row] for row in np.atleast_2d(a)]
    try:
        os.makedirs(cd, exist_ok=True)
        with open(cp, "w") as fh:
            json.dump(ev, fh)
    except OSError:
        pass
    return ev


def deck_speed(ev):
    """(traverse, jump) speeds the deck actually uses, mm/s.

    Taken from the segments rather than the folder name: on the older data set
    the two disagreed by a factor of two, and one run here still has them
    swapped.
    """
    tv, jv = [], []
    for i in range(len(ev) - 1):
        t0, x0, y0, _z, p0 = ev[i]
        t1, x1, y1, _z1, _p1 = ev[i + 1]
        if t1 <= t0:
            continue
        d = float(np.hypot(x1 - x0, y1 - y0))
        (tv if p0 > 0 else jv).append(d / (t1 - t0))
    return (float(np.median(tv)) if tv else None,
            float(np.median(jv)) if jv else None)


# The export writes whole part instances, not a depth slice. PART-6-1 is the
# fine surface part and PART-4-1 the coarse one under it; the four other part
# instances in the model are not exported at all.
PARTS = {"top":    ("topNodes.txt",    "nodes_top.csv",    "top_NT11.npy"),
         "bottom": ("bottomNodes.txt", "nodes_bottom.csv", "bottom_NT11.npy"),
         "below":  ("belowNodes.txt",  "nodes_below.csv",  "below_NT11.npy"),
         "below2": ("below2Nodes.txt", "nodes_below2.csv", "below2_NT11.npy")}
# surface first, each sitting under the one before it and sharing its lowest
# plane with the next one's highest. Each is coarser than the last: 5 um pitch
# over 10 um of depth, then 10 um over 40, then 20 um over 100, then 50 um over
# 400 - 550 um in all. The node volumes that weight the mean therefore run
# 1x, 8x, 64x, 1000x, which is why they can never be pooled node for node.
PART_ORDER = ("top", "bottom", "below", "below2")

# Slack on the surface of the pre-heat region, so a node lying exactly on it is
# always inside.
#
# The node coordinates come out of the odb as float32, so a coordinate carries
# about 1e-7 of relative error - 6e-7 mm on the far end of a 6 mm vector. That
# is nothing next to the 5 um mesh, but the region's boundary test is an
# equality in disguise: a width that is a whole multiple of the node pitch puts
# a column of nodes exactly on the half-ellipse, and whether `(across/rx)**2`
# then lands at 0.99999997 or 1.00000024 decides whether that whole column is
# in or out. In float32 a 210 um wide region got 1.0000002 on one side and so
# dropped its outermost column, while the other side kept it: the region was
# asymmetric, and by a column of several dozen nodes right next to the melt
# pool, which is worth tens of kelvin. Worse, it only happened at widths that
# are multiples of the pitch - exactly the widths a matched-width study asks
# for - so the width axis would have carried a sawtooth that is pure rounding.
#
# The same held along the track, and there it was not even a coin flip. With a
# 150 um offset on a 250 um increment the trimmed segment is 100 um long and
# starts on a round position, so its far end landed exactly on a node plane
# every single time, and the whole row there - 23 of 483 nodes, the row nearest
# the returning beam - was dropped from every reading.
#
# The slack is relative on the ellipse (1e-5 of the quadratic form, about
# 5e-6 of a radius) and absolute at the two flat ends (1e-6 mm, a nanometre).
# Both are far above the float32 noise and far below anything physical, so the
# rule is simply: a node on the surface counts as inside, always, on every side.
#
# One consequence, left as it is on purpose: `want` below is the analytic *cell*
# count of the region, so a region whose boundaries fall on node planes now
# holds one row and one column more than `want`. `miss` goes negative and no
# fill is added, which is right - the region is not off the part. Where it
# genuinely does hang off the edge the fill comes out a few percent small, and
# understating an ambient correction is the safe direction.
EDGE_Q = 1e-5
EDGE_MM = 1e-6
# The value a node carries before the element that owns it exists. The top
# 50 um is AM material under `*Element Progressive Activation`, so its nodes
# report this until the deposition front reaches them.
INIT_K = 300.0


def part_suffix(part):
    return "" if part == "top" else "_" + part


def geometry(size, cond, part="top"):
    """Grid and record layout, derived from this run's own node list.

    Returns the node coordinates, the axes, the layer depths and the byte
    geometry of the part's CSV. Cached on disk: the node lists are 12-37 MB on
    the share and this is wanted every time a run is opened.

    `depth_um` is measured from the **free surface** for both parts, so the two
    can be read on one scale. The top part's own z maximum is that surface; the
    bottom part sits under it, and its depths are offset by the top part's
    thickness. The offset is not assumed - the two parts share a face, and
    `convert_bottom` checks that the shared plane really does carry identical
    temperatures before the result is used.
    """
    cd = cache_dir(size, cond)
    gp = os.path.join(cd, "geom%s.npz" % part_suffix(part))
    if os.path.exists(gp):
        try:
            z = np.load(gp)
            # stamped, so a cache written by an earlier shape of this function
            # is rebuilt rather than half-used
            if "ver" in z.files and int(z["ver"][0]) == GEOM_VER:
                return {k: z[k] for k in z.files}
        except (OSError, ValueError):
            pass
    d = sim_dir(size, cond)
    a = np.loadtxt(os.path.join(d, PARTS[part][0]), delimiter=",")
    lab = a[:, 0].astype(np.int64)
    if not np.array_equal(lab, np.arange(1, len(lab) + 1)):
        raise ValueError("node labels are not 1..N")
    x, y, z = a[:, 1], a[:, 2], a[:, 3]
    xs, ys, zs = np.unique(x), np.unique(y), np.unique(z)
    if len(xs) * len(ys) * len(zs) != len(lab):
        raise ValueError("the part is not a full grid")
    tp = [n for n in os.listdir(d) if n.startswith("timepoints")]
    if not tp:
        raise ValueError("no timepoints file")
    with open(os.path.join(d, sorted(tp)[0])) as fh:
        ntime = sum(1 for line in fh if line.strip())
    # Every layer is kept, not only the surface: the pre-heat region has a depth
    # in z. The part's local z maximum is the free surface (global z = 0), so
    # depth below it runs the other way — layer 0 of `depth_um` is the surface.
    order = np.argsort(-zs)                          # surface first, downwards
    zsort = zs[order]
    iz = np.searchsorted(zsort[::-1], z)             # index into ascending
    iz = (len(zsort) - 1) - iz.astype(np.int32)      # flip to surface-first
    # Both parts number their own z from 0, so the bottom one has to be told how
    # far down it starts: the thickness of the part above it.
    off_um = 0.0
    i = PART_ORDER.index(part)
    if i > 0:
        above = geometry(size, cond, PART_ORDER[i - 1])
        off_um = float(above["depth_um"][-1])
    out = {"ix": np.searchsorted(xs, x).astype(np.int32),
           "iy": np.searchsorted(ys, y).astype(np.int32),
           "iz": iz,
           "x": xs.astype(np.float64), "y": ys.astype(np.float64),
           "depth_um": (off_um + (zsort[0] - zsort) * 1000.0).astype(np.float64),
           "ndata": np.array([ntime + 2]),          # t=0, the points, and t=end
           "nnodes": np.array([len(lab)]),
           "ver": np.array([GEOM_VER])}
    os.makedirs(cd, exist_ok=True)
    try:
        np.savez(gp, **out)
    except OSError:
        pass
    return out


def measure_ndata(path, nnodes):
    """Rows per node, taken from the file's own record stride.

    The run's `timepoints` file is not trustworthy. Two medium runs stopped
    early - 307 and 171 output points instead of 323 - and still carry a
    323-line timepoints file, so a stride computed from it is 768 bytes per node
    too long and the reader is out of step by node 201. The gap between the
    first two node headers is the file's own answer, and the total length
    confirms it: a short dump of a shorter run still has every node, so
    `nnodes * stride` must account for the whole file. A file that is genuinely
    truncated fails that check instead of being read as garbage.
    """
    with open(path, "rb") as fh:
        head = fh.read(1 << 16)                 # two blocks even for Large
    off = [m.start() for m in re.finditer(rb"N: \d+", head)]
    if len(off) < 2:
        raise ValueError("found %d node headers in the first 64 kB" % len(off))
    stride = off[1] - off[0]
    nd, rem = divmod(stride - HDR, REC)
    if rem or nd < 3:
        raise ValueError("stride %d is not a header plus whole records" % stride)
    size = os.path.getsize(path)
    short = nnodes * stride - size
    if not -64 <= short <= 64:
        # Either the dump stops early, or - more often - the node list and the
        # dump were exported from different picks and simply describe different
        # numbers of nodes. Say which way round it is; they need different fixes.
        raise ValueError(
            "the node list and the dump disagree: the list has %d nodes, which "
            "at %d bytes each needs %.2f GB, but the file is %.2f GB (%.0f "
            "nodes). %s"
            % (nnodes, stride, nnodes * stride / 1e9, size / 1e9,
               size / float(stride),
               "The dump is short - truncated, or still being written."
               if short > 0 else
               "The dump holds more nodes than the list - they were exported "
               "from different picks; re-export both from the same one."))
    return nd


def _block(ndata):
    return HDR + ndata * REC


def block_start(k, ndata):
    """Byte offset of node k's block. The first block has two fewer blank lines,
    which is the only irregularity in the file."""
    b = _block(ndata)
    return 0 if k == 1 else (b - 4) + (k - 2) * b


def parse_run(buf, k0, n, ndata):
    """Temperatures for the n nodes starting at label k0.

    Both columns go to the parser and the time half is dropped: Abaqus does not
    right-align the temperature field, so a fixed column slice clips a digit on
    the round values. Costs one extra pass and cannot go quietly wrong.
    """
    if k0 == 1:
        buf = b"\r\n\r\n" + buf                     # pad block 1 to the rest
    b = _block(ndata)
    a = np.frombuffer(buf, np.uint8).reshape(n, b)
    for i in (0, n // 2, n - 1):                    # cheap end-to-end check
        want = b"N: %d" % (k0 + i)
        if want not in a[i, HDR - 2 - REC: HDR - 2].tobytes():
            raise AssertionError("node %d: header does not match" % (k0 + i))
    d = a[:, HDR: HDR + ndata * REC].reshape(n, ndata, REC)[:, :, :REC - 2]
    v = np.fromstring(d.tobytes(), dtype=np.float64, sep=" ")
    if v.size != 2 * n * ndata:
        raise ValueError("parsed %d numbers, expected %d" % (v.size, 2 * n * ndata))
    out = v.reshape(n, ndata, 2)[:, :, 1].astype(np.float32)
    if out.min() < 250.0:
        raise ValueError("temperature %.1f K below ambient" % out.min())
    return out


CHUNK_NODES = 400          # blocks per read; ~3-9 MB, well past the seek cost


def convert(size, cond, progress=None):
    """Stream one run's whole top part into the local cache.

    Every z layer is kept, not only the surface, because the pre-heat region has
    a depth. That means the entire file rather than the third the surface alone
    needed — but it is read straight through in order, which the share likes
    better than seeking, so it is not three times the wall clock.
    """
    t0 = time.time()
    g = geometry(size, cond)
    ix, iy, iz = g["ix"], g["iy"], g["iz"]
    nx, ny, nz = len(g["x"]), len(g["y"]), len(g["depth_um"])
    nnodes = int(g["nnodes"][0])

    path = os.path.join(sim_dir(size, cond), "nodes_top.csv")
    total = os.path.getsize(path)
    ndata = measure_ndata(path, nnodes)
    hinted = int(g["ndata"][0])                  # what timepoints* claims
    field = np.empty((ndata, nz, nx, ny), np.float32)
    read = 0
    with open(path, "rb") as fh:
        k = 1
        while k <= nnodes:
            n = min(CHUNK_NODES, nnodes - k + 1)
            beg, end = block_start(k, ndata), block_start(k + n, ndata)
            fh.seek(beg)
            buf = fh.read(end - beg)
            if len(buf) != end - beg:
                raise IOError("short read at node %d" % k)
            read += len(buf)
            t = parse_run(buf, k, n, ndata).T          # (ndata, n)
            s = slice(k - 1, k - 1 + n)
            field[:, iz[s], ix[s], iy[s]] = t
            k += n
            if progress and ((k // CHUNK_NODES) % 10 == 0 or k > nnodes):
                progress(min(k - 1, nnodes), nnodes, read, total, time.time() - t0)

    # the time column repeats in every block; take it from the first node
    with open(path, "rb") as fh:
        fh.seek(block_start(1, ndata) + HDR - 4)
        raw = fh.read(ndata * REC)
    a = np.frombuffer(raw, np.uint8).reshape(ndata, REC)[:, :REC - 2]
    times = np.fromstring(a.tobytes(), dtype=np.float64, sep=" ")[0::2]

    cd = cache_dir(size, cond)
    os.makedirs(cd, exist_ok=True)
    np.save(os.path.join(cd, "top_NT11.npy"), field)
    np.save(os.path.join(cd, "times.npy"), times)
    np.save(os.path.join(cd, "x.npy"), g["x"].astype(np.float32))
    np.save(os.path.join(cd, "y.npy"), g["y"].astype(np.float32))
    np.save(os.path.join(cd, "depth_um.npy"), g["depth_um"].astype(np.float32))
    ev = event_series(size, cond)
    tv, jv = deck_speed(ev)
    meta = {"size": size, "cond": cond, "key": key_of(size, cond),
            "nx": nx, "ny": ny, "nz": nz, "ntimes": int(ndata),
            "ntimes_hinted": hinted, "short_dump": bool(ndata != hinted),
            "depth_um": [float(v) for v in g["depth_um"]],
            "format": 2,
            "x_mm": [float(g["x"][0]), float(g["x"][-1])],
            "y_mm": [float(g["y"][0]), float(g["y"][-1])],
            "t_s": [float(times[0]), float(times[-1])],
            "T_K": [float(field.min()), float(field.max())],
            "deck_speed_mms": tv, "deck_jump_mms": jv,
            "events": len(ev), "bytes_read": int(read), "of_file": int(total),
            "seconds": round(time.time() - t0, 1),
            "converted": time.strftime("%Y-%m-%d %H:%M")}
    meta.update(parse_cond(cond))
    with open(os.path.join(cd, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    with open(os.path.join(cd, "events.json"), "w") as fh:
        json.dump(ev, fh)
    return meta


# ------------------------------------------------------------------ listing

# What the listing needs off the share — which runs exist, how big the export
# is, and the deck's own speeds — does not change unless someone adds a run, but
# walking three directories and stat-ing 36 multi-gigabyte exports costs over a
# minute while a conversion has the link busy. So that half is written to disk
# once and only refreshed on request; the half that comes from the local cache
# is recomputed every call, so a run that finishes converting shows up at once.
INDEX = os.path.join(CACHE, "share_index.json")


def _axis_match(fine, coarse):
    """Index of the fine axis node nearest each coarse one, and the worst gap.

    Not `searchsorted`: the cached axes are float32 and the node lists float64,
    so a coarse 0.01 sits just above the stored 0.00999999977 and a left-side
    search steps one node past it. The grids are small enough that the honest
    nearest-neighbour search costs nothing.
    """
    f = np.asarray(fine, dtype=np.float64)
    c = np.asarray(coarse, dtype=np.float64)
    j = np.abs(f[None, :] - c[:, None]).argmin(axis=1)
    return j, float(np.abs(f[j] - c).max())


def _shared_axis(fine, coarse, tol):
    """Where a coarse axis genuinely lands on a fine one.

    `_axis_match` assumes every coarse node has a fine node under it, which held
    while each part was exactly twice the pitch of the one above: 5, 10, 20 um
    all divide into each other. The fourth part is 50 um against 20 um and they
    are **incommensurate** - lcm is 100 um, so 0.05 and 0.15 mm sit exactly
    halfway between fine nodes and only every other coarse node coincides.
    Demanding all of them match rejects a perfectly good export over a 10 um
    gap that is a property of the two meshes.

    So take the subset that does coincide and check the seam on that. Returns
    the coarse indices that have a fine node within `tol` and the fine indices
    under them.
    """
    f = np.asarray(fine, dtype=np.float64)
    c = np.asarray(coarse, dtype=np.float64)
    j = np.abs(f[None, :] - c[:, None]).argmin(axis=1)
    ok = np.flatnonzero(np.abs(f[j] - c) <= tol)
    return ok.astype(np.int64), j[ok].astype(np.int64)


def part_ready(size, cond, part):
    return os.path.exists(os.path.join(cache_dir(size, cond),
                                       PARTS[part][2]))


def bottom_ready(size, cond):
    return part_ready(size, cond, "bottom")


def below_ready(size, cond):
    return part_ready(size, cond, "below")


def convert_bottom(size, cond, progress=None, part="bottom"):
    """Stream one run's bottom part into the cache, beside the top one.

    A separate pass on purpose: the top part is what most work needs and 27 runs
    of it were already converted when this was added, so this adds the extra
    40 um without touching them.

    The two parts **share their interface plane** - the top part's 10 um layer
    and the bottom part's shallowest one are the same nodes - which is how the
    bottom part's depths are placed on the free-surface scale at all. That is
    checked here against the converted top field rather than assumed, because
    everything below depends on it and a silent offset would push every bottom
    reading one plane out.
    """
    t0 = time.time()
    above = PART_ORDER[PART_ORDER.index(part) - 1]
    if not part_ready(size, cond, above):
        raise ValueError("convert the %s part first" % above)
    g = geometry(size, cond, part)
    ix, iy, iz = g["ix"], g["iy"], g["iz"]
    nx, ny, nz = len(g["x"]), len(g["y"]), len(g["depth_um"])
    nnodes = int(g["nnodes"][0])

    path = os.path.join(sim_dir(size, cond), PARTS[part][1])
    total = os.path.getsize(path)
    ndata = measure_ndata(path, nnodes)
    e = load(size, cond)
    up = e["field"] if above == "top" else \
        next(q["field"] for q in e["deep"] if q["part"] == above)
    upx = e["x"] if above == "top" else \
        next(q["x"] for q in e["deep"] if q["part"] == above)
    upy = e["y"] if above == "top" else \
        next(q["y"] for q in e["deep"] if q["part"] == above)
    if ndata != up.shape[0]:
        raise ValueError("%s has %d increments, %s has %d"
                         % (part, ndata, above, up.shape[0]))
    # Everything that can be known before the read is checked before the read,
    # so a run that cannot work fails in milliseconds rather than after a
    # gigabyte of it has come off the share.
    tol = 0.1 * float(upx[1] - upx[0])
    icx, jfx = _shared_axis(upx, g["x"], tol)
    icy, jfy = _shared_axis(upy, g["y"], tol)
    if len(icx) < 3 or len(icy) < 3:
        raise ValueError("the two parts share too few lateral node positions "
                         "to check the seam on: %d of %d in x, %d of %d in y"
                         % (len(icx), nx, len(icy), ny))
    field = np.empty((ndata, nz, nx, ny), np.float32)
    read = 0
    with open(path, "rb") as fh:
        k = 1
        while k <= nnodes:
            n = min(CHUNK_NODES, nnodes - k + 1)
            beg, end = block_start(k, ndata), block_start(k + n, ndata)
            fh.seek(beg)
            buf = fh.read(end - beg)
            if len(buf) != end - beg:
                raise IOError("short read at node %d" % k)
            read += len(buf)
            t = parse_run(buf, k, n, ndata).T
            sl = slice(k - 1, k - 1 + n)
            field[:, iz[sl], ix[sl], iy[sl]] = t
            k += n
            if progress and ((k // CHUNK_NODES) % 10 == 0 or k > nnodes):
                progress(min(k - 1, nnodes), nnodes, read, total, time.time() - t0)

    # The interface: this part's shallowest plane against the one above it at
    # its deepest, at every lateral node the coarse grid shares with the fine
    # one - but only where the material above has been born.
    #
    # The two legitimately disagree ahead of the deposition front. The parts in
    # the top 50 um are progressively activated, so a node there reads INIT_K
    # until its element exists, while the substrate underneath is active for the
    # whole analysis and reports the real conducted temperature from the start.
    # Ahead of the front that is a difference of up to 1700 K and means nothing;
    # behind it the two are identical to the last bit, which is what actually
    # places the depths. Measured rather than assumed: of 8385 disagreeing
    # samples in Small/180W_700mms_uni_8sub every single one had the part above
    # at exactly 300.000 K, and each one stopped disagreeing - to 0.0 K - at the
    # increment its element activated.
    A = np.asarray(up[:, -1][:, jfx][:, :, jfy])
    dif = np.abs(A - field[:, 0][:, icx][:, :, icy])
    born = A != INIT_K
    seam = float(dif[born].max()) if born.any() else 0.0
    unborn = float(dif[~born].max()) if not born.all() else 0.0
    if seam > 1.0:
        raise ValueError("the parts do not meet: where the material above has "
                         "been activated the shared plane still differs by up "
                         "to %.1f K, so the depths cannot be placed" % seam)
    if not born.any():
        raise ValueError("nothing in the part above ever leaves %.0f K - the "
                         "node list does not belong to this run" % INIT_K)

    cd = cache_dir(size, cond)
    sx = part_suffix(part)
    np.save(os.path.join(cd, PARTS[part][2]), field)
    np.save(os.path.join(cd, "x%s.npy" % sx), g["x"].astype(np.float32))
    np.save(os.path.join(cd, "y%s.npy" % sx), g["y"].astype(np.float32))
    np.save(os.path.join(cd, "depth%s_um.npy" % sx),
            g["depth_um"].astype(np.float32))
    meta = e["meta"]
    meta.update({part: True,
                 part + "_nx": nx, part + "_ny": ny, part + "_nz": nz,
                 part + "_depth_um": [float(v) for v in g["depth_um"]],
                 part + "_seam_K": round(seam, 6),
                 part + "_seam_nodes": [int(len(icx)), int(nx),
                                        int(len(icy)), int(ny)],
                 part + "_born_frac": round(float(born.mean()), 6),
                 part + "_unborn_gap_K": round(unborn, 3),
                 part + "_T_K": [float(field.min()), float(field.max())],
                 part + "_bytes_read": int(read), part + "_of_file": int(total),
                 part + "_seconds": round(time.time() - t0, 1),
                 "depth_total_um": max(float(g["depth_um"][-1]),
                                       float(meta.get("depth_total_um", 0))),
                 part + "_converted": time.strftime("%Y-%m-%d %H:%M")})
    with open(os.path.join(cd, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    return meta


def share_index(force=False):
    if not force and os.path.exists(INDEX):
        try:
            with open(INDEX) as fh:
                d = json.load(fh)
            if d.get("runs"):
                return d
        except (OSError, ValueError):
            pass
    runs = []
    for size in SIZES:
        base = os.path.join(ROOT, size)
        try:
            conds = sorted(os.listdir(base))
        except OSError:
            continue
        for cond in conds:
            d = os.path.join(base, cond)
            if not os.path.isdir(d):
                continue
            top = os.path.join(d, "nodes_top.csv")
            if not os.path.exists(top):
                continue
            ev = event_series(size, cond)
            tv, jv = deck_speed(ev)
            # When each part was exported, so a re-export can be noticed. The
            # byte size cannot do it: the export is fixed-width, so re-running
            # the same mesh for the same number of increments writes a file of
            # exactly the same length, and `of_file` in the cache's meta
            # matches a solution it was never built from.
            mt = {}
            for part in PART_ORDER:
                pp = os.path.join(d, PARTS[part][1])
                try:
                    mt[part] = os.path.getmtime(pp)
                except OSError:
                    pass
            e = {"key": key_of(size, cond), "size": size, "cond": cond,
                 "gb": round(os.path.getsize(top) / 1e9, 2),
                 "src_mtime": mt,
                 "deck_speed_mms": tv, "deck_jump_mms": jv, "events": len(ev)}
            e.update(parse_cond(cond))
            # the folder name is not evidence; say so when the deck disagrees
            e["speed_mismatch"] = bool(
                e["speed"] and tv and abs(tv - e["speed"]) / e["speed"] > 0.05)
            runs.append(e)
    out = {"scanned": time.strftime("%Y-%m-%d %H:%M"), "runs": runs}
    try:
        os.makedirs(CACHE, exist_ok=True)
        with open(INDEX, "w") as fh:
            json.dump(out, fh, indent=1)
    except OSError:
        pass
    return out


def listing(force=False):
    idx = share_index(force)
    out = []
    for e in idx["runs"]:
        e = dict(e)
        mp = os.path.join(CACHE, e["key"], "meta.json")
        meta = None
        if os.path.exists(mp):
            try:
                with open(mp) as fh:
                    meta = json.load(fh)
            except (OSError, ValueError):
                meta = None
        # a cache written before the depth layers were kept cannot serve the
        # region any more, so it counts as not converted
        # the meta alone is not the cache: the array it describes has to be
        # there too, or a run whose field was moved aside reads as converted
        # and fails only when something tries to open it
        e["ready"] = (bool(meta) and meta.get("format", 1) >= 2
                      and part_ready(e["size"], e["cond"], "top"))
        e["meta"] = meta
        e["stale"] = bool(meta) and meta.get("format", 1) < 2
        # ... and neither can one built from an export that has since been
        # rewritten. A run whose model was re-solved keeps its cache, its
        # `format` and its byte count, so nothing else here would notice; it
        # would go on serving the previous solution under the new deck's name,
        # which is worse than having no cache at all. The mtimes come from the
        # index rather than from the share, so this costs local stats only -
        # but that also means a re-export shows up at the next rescan, not the
        # moment it lands.
        e["stale_src"] = _stale_parts(e)
        if e["stale_src"]:
            e["ready"] = False
            e["stale"] = True
        out.append(e)
    return out


def _stale_parts(e):
    """Parts whose export is newer than the array converted from it.

    A minute of slack: the two timestamps come from different filesystems, and
    a conversion that starts in the same minute as the export it reads is the
    normal case for a short part, not a stale one.
    """
    src = e.get("src_mtime") or {}
    cd = cache_dir(e["size"], e["cond"])
    bad = []
    for part in PART_ORDER:
        if part not in src:
            continue
        dst = os.path.join(cd, PARTS[part][2])
        try:
            dmt = os.path.getmtime(dst)
        except OSError:
            continue              # not converted; that is not staleness
        if src[part] > dmt + 60:
            bad.append(part)
    return bad


def load(size, cond):
    cd = cache_dir(size, cond)
    with open(os.path.join(cd, "meta.json")) as fh:
        meta = json.load(fh)
    with open(os.path.join(cd, "events.json")) as fh:
        ev = json.load(fh)
    if meta.get("format", 1) < 2:
        raise ValueError("converted before the depth layers were kept — "
                         "re-convert this run")
    out = {"meta": meta, "events": ev,
           "field": np.load(os.path.join(cd, "top_NT11.npy"), mmap_mode="r"),
           "times": np.load(os.path.join(cd, "times.npy")),
           "x": np.load(os.path.join(cd, "x.npy")),
           "y": np.load(os.path.join(cd, "y.npy")),
           "depth": np.load(os.path.join(cd, "depth_um.npy")),
           "bfield": None, "bx": None, "by": None, "bdepth": None,
           "deep": []}
    # every deeper part that has been converted, surface-first
    for part in PART_ORDER[1:]:
        fp = os.path.join(cd, PARTS[part][2])
        if not os.path.exists(fp):
            continue
        sx = part_suffix(part)
        q = {"part": part,
             "field": np.load(fp, mmap_mode="r"),
             "x": np.load(os.path.join(cd, "x%s.npy" % sx)),
             "y": np.load(os.path.join(cd, "y%s.npy" % sx)),
             "depth": np.load(os.path.join(cd, "depth%s_um.npy" % sx))}
        out["deep"].append(q)
        if part == "bottom":          # the names the older callers still use
            out["bfield"], out["bx"] = q["field"], q["x"]
            out["by"], out["bdepth"] = q["y"], q["depth"]
    return out


# ------------------------------------------------------------- the pre-heat

def laser_at(ev, t):
    """(x, y, on) of the source at time t, or None outside the scan."""
    if not ev or t < ev[0][0] or t > ev[-1][0]:
        return None
    for i in range(len(ev) - 1):
        a, b = ev[i], ev[i + 1]
        if a[0] <= t <= b[0]:
            f = 0.0 if b[0] == a[0] else (t - a[0]) / (b[0] - a[0])
            return (a[1] + f * (b[1] - a[1]), a[2] + f * (b[2] - a[2]), a[4] > 0)
    return None


def segment_at(ev, t0, t1):
    """Index of the event whose span contains the whole of [t0, t1], else -1.

    -1 means the window straddles an event boundary, so it contains a turnaround
    and is not one stretch of travel. Callers still have to check the power: a
    window can sit wholly inside a jump.
    """
    for i in range(len(ev) - 1):
        if ev[i][0] <= t0 and t1 <= ev[i + 1][0]:
            return i
    return -1


def scan_lines(ev):
    """The power-on stretches of the event series, in scan order.

    One per scan line, and the power-off stretches between them are the jumps:
    38 events give 37 stretches, of which 19 are lines and 18 are jumps. Each
    line carries the point it starts from, which for a bidirectional deck is the
    turnaround the previous line ended at - so distance measured from it is the
    "distance from the turnaround" the measured plots use.
    """
    out = []
    for i in range(len(ev) - 1):
        if ev[i][4] > 0:
            a, b = ev[i], ev[i + 1]
            out.append({"line": len(out) + 1, "seg": i,
                        "t0": a[0], "t1": b[0],
                        "x0": a[1], "y0": a[2], "x1": b[1], "y1": b[2]})
    return out


def is_enlarged(cond):
    """A rerun on a domain extended past the scanned patch.

    These carry the same power, speed and scan as their normal counterpart, so
    without excluding them `companion` would see two candidates for one
    condition and pick by whichever key sorted first. They are a separate study
    and are only returned when asked for by name.
    """
    return "enlarg" in cond.lower()


def scan_alignment(size, cond, hot_K=1000.0):
    """Does the exported field sit where the event series says the laser went?

    The node coordinates come from `topNodes.txt` and the temperatures from
    `nodes_top.csv`, and nothing ties the two together except that they were
    exported from the same model at the same time. When they are not - the
    enlarged reruns shipped a node list describing the old domain while the
    CSV held the new one - the field is placed a fixed distance from where it
    belongs. Nothing else notices: the geometry is a valid grid, the record
    stride is right, line 1 still reads ambient because virgin material is
    ambient wherever you look at it. The pre-heat just quietly collapses
    towards 300 K because the region is reading beside the track instead of on
    it.

    So compare the two directly: the box that encloses the material the field
    ever got hot in, against the box the trajectory covers. They should agree
    to about a melt-pool width. Returns the offset of one from the other.
    """
    e = load(size, cond)
    F, xs, ys, ev = e["field"], e["x"], e["y"], e["events"]
    peak = np.asarray(F).max(axis=(0, 1))          # over time and depth
    hot = peak > hot_K
    if not hot.any():
        return {"ok": False, "why": "no melted material in the export"}
    ix = np.flatnonzero(hot.any(axis=1))
    iy = np.flatnonzero(hot.any(axis=0))
    fbox = [float(xs[ix[0]]), float(xs[ix[-1]]),
            float(ys[iy[0]]), float(ys[iy[-1]])]
    # Both ends of every line, not just the power-on events: a unidirectional
    # deck starts every line at the same y, so the start points alone collapse
    # the box to a line and the comparison becomes meaningless.
    lines = scan_lines(ev)
    if not lines:
        return {"ok": False, "why": "no power-on segments"}
    px = [q["x0"] for q in lines] + [q["x1"] for q in lines]
    py = [q["y0"] for q in lines] + [q["y1"] for q in lines]
    sbox = [min(px), max(px), min(py), max(py)]
    # the field box is wider than the track by roughly the melt pool, so compare
    # the centres rather than the edges
    dx = 0.5 * ((fbox[0] + fbox[1]) - (sbox[0] + sbox[1]))
    dy = 0.5 * ((fbox[2] + fbox[3]) - (sbox[2] + sbox[3]))
    tol = 10.0 * float(xs[1] - xs[0])               # ten node pitches
    return {"ok": bool(abs(dx) <= tol and abs(dy) <= tol),
            "dx_mm": round(dx, 4), "dy_mm": round(dy, 4),
            "tol_mm": round(tol, 4),
            "field_box": [round(v, 4) for v in fbox],
            "scan_box": [round(v, 4) for v in sbox],
            "why": "" if abs(dx) <= tol and abs(dy) <= tol else
                   "the exported node coordinates and the trajectory disagree "
                   "by (%+.3f, %+.3f) mm - the node list does not belong to "
                   "this run's mesh" % (dx, dy)}


def normal_of(cond):
    """The ordinary run an enlarged one is the counterpart of."""
    for suf in ("_enlarged", "_enlarge", "-enlarged"):
        if cond.lower().endswith(suf):
            return cond[: -len(suf)]
    return cond


def enlarged_pairs():
    """Every (normal, enlarged) pair that exists, both halves converted.

    The two export the *same* node patch - same extent, same 5 um pitch, same
    three layers - so they can be compared cell for cell. Only the material
    around that patch differs, which is the whole point of the comparison.
    """
    runs = {r["key"]: r for r in listing()}
    out = []
    for r in runs.values():
        if not is_enlarged(r["cond"]):
            continue
        nk = key_of(r["size"], normal_of(r["cond"]))
        n = runs.get(nk)
        if not n:
            continue
        out.append({"enlarged": r["key"], "normal": nk,
                    "size": r["size"], "power": r["power"],
                    "speed": r["speed"], "scan": r["scan"],
                    "ready": bool(r["ready"] and n["ready"]),
                    "label": "%d W, %d mm/s, %s" % (r["power"], r["speed"], r["scan"])})
    return sorted(out, key=lambda q: q["enlarged"])


def companion(power, speed, scan, size="Large", tol=3, enlarged=False):
    """The simulated run that goes with a measured processing condition.

    `size` is the sample, not a property of the condition: one master holds
    three 19-line samples - big, medium and small - and they are the 6, 4 and
    2 mm vectors that Large, medium and Small simulate. The caller passes
    whichever one is on screen.

    Power is matched within a few watts because the same parameter set is
    written 150 W in the measurements and 152 W in the simulations. Returns None
    when nothing matches, which is not an error - a sample can simply have no
    simulation, as the 2 mm 152 W 500 mm/s bidirectional one does.
    """
    cands = []
    for r in listing():
        if r["size"] != size or r["scan"] != scan or r["speed"] != speed:
            continue
        if is_enlarged(r["cond"]) != bool(enlarged):
            continue
        if r["power"] is None or abs(r["power"] - power) > tol:
            continue
        # Closest power first, then a deck whose speeds match its own name over
        # one whose do not, then the key, so the choice never depends on the
        # order the share happened to be listed in. The second term matters:
        # the medium set has two 150 W 700 mm/s bidirectional runs and one of
        # them has traverse and jump swapped.
        cands.append((abs(r["power"] - power),
                      1 if r.get("speed_mismatch") else 0,
                      r["key"], r))
    if not cands:
        return None
    return sorted(cands, key=lambda c: c[:3])[0][3]


def preheat(size, cond, inc_front=1, width_um=250.0, offset_um=0.0,
            depth_um=10.0, stat="mean", fill_300=True, ambient_K=300.0,
            length_um=None, active_only=False):
    """Pre-heat per increment, by the rule the hyper-parameters describe.

    `active_only` leaves out the nodes of the progressively activated top 50 um
    that still read INIT_K, i.e. elements the deposition has not reached yet -
    in practice the tracks not yet scanned, which the region overlaps by up to
    half its width. By default they count, at 300 K, like any other node. They
    are dropped from the mean only: the volume they stand for is still part of
    the region, so it is not refilled at ambient by `fill_300` either. Off-part
    volume is unaffected.

    For increment n the laser covers a segment between increments
    `n + inc_front - 1` and `n + inc_front`. That segment, trimmed by `offset`
    at its start and thickened by `width`, is the region; the field is read at
    increment **n**, so the temperature is what the material is at before the
    source gets there. The reported position is the centre of the untrimmed
    segment, as specified.

    The region is a **half ellipse in the x-z plane extruded along the scan**:
    `width` across the track, `depth` into the material from the free surface,
    and `length` along the direction of travel. Flat ends, since it is extruded
    rather than swept. `offset` exists to push the near end off the material the
    source has just melted.

    `length_um` is the extent along the track, measured from the trimmed start
    forward, in the direction of travel. Left as None it is `L - offset`, where
    L is how far the source moves between the two increments that bracket the
    window - 250 um for every deck in this set, since the solver writes a frame
    every 250 um of travel rather than every fixed interval of time. That was
    the only behaviour this function had, and it made the length a consequence
    of the output interval and the offset rather than a choice: the published
    rule's bidirectional placement, offset 200 um, reads a region 50 um long.
    Given explicitly, the length is honoured whether it is shorter or longer
    than one increment of travel, and a window whose far end would leave the
    power-on stretch it started in is skipped and counted under `long` - the
    same treatment a window straddling a turnaround already got, for the same
    reason: there is no single stretch of travel to read it over.

    **The temperature is reported at the centre of that region**, not at the
    centre of the laser movement, so the position means the place the number
    came from. One consequence is that a line is covered from half a region in
    from its start to half a region short of its end — the centre cannot reach
    closer to either end than that.

    **Jump motion is excluded.** A window that does not lie wholly inside one
    power-on stretch of the event series carries no pre-heat to read, and the
    counts of what was skipped and why come back with the result.

    **Two different cold volumes sit in the region, and only one of them used to
    count.** The first is material the laser has not reached yet: it is meshed,
    it is exported, it sits at the ambient 300 K, and it has always been
    averaged in - about 29 % of a typical region, and the black ground in the
    map view. The second is region that hangs off the edge of the part. There
    are no nodes under it, so it contributed nothing at all, which quietly
    shrank the region on the first and last hatches: 29 % of the volume on
    lines 1 and 19, 8 % on lines 2 and 18, 0.1 % in between. That made the edge
    lines read hotter than the same region elsewhere would.

    `fill_300` makes the second behave like the first. The region's full volume
    is worked out from its own geometry, the part of it with no node under it is
    counted at `ambient_K`, and `fill_frac` comes back so the size of the
    correction is visible rather than assumed. Set it False for the old
    behaviour.
    """
    e = load(size, cond)
    F, ts, xs, ys, ev = e["field"], e["times"], e["x"], e["y"], e["events"]
    meta = e["meta"]
    dep = e["depth"]                      # depth below the free surface, µm
    nt = len(ts)
    w = float(width_um) / 1000.0
    off = float(offset_um) / 1000.0
    rx = w / 2.0
    rz = max(float(depth_um), 1e-9)

    # The export is two parts on one depth scale: a fine one over the top 10 µm
    # and a coarse one from 10 to 50 µm. They are **not** poolable node for
    # node - the coarse grid is 10 µm in every direction against the fine one's
    # 5 µm, so one of its nodes stands for eight times the material. Averaging
    # the two node sets together would weight the surface eight times too
    # heavily and drag the answer up. Each part therefore carries the volume of
    # the cell its nodes represent, and the mean is weighted by it.
    #
    # The parts share their interface plane, which `convert_bottom` verified
    # carries identical temperatures, so the bottom part's copy of it is
    # dropped rather than counted twice.
    def part_of(fld, ax, ay, dp, skip_first, name):
        if fld is None:
            return None
        k = np.flatnonzero(dp <= rz + 1e-9)
        if skip_first:
            k = k[k > 0]
        if not len(k):
            return None
        hx, hy = float(ax[1] - ax[0]), float(ay[1] - ay[0])
        cell = hx * hy * (float(dp[1] - dp[0]) / 1000.0)      # mm³ per node
        return {"part": name,
                "F": fld, "X": ax[:, None], "Y": ay[None, :], "dep": dp,
                "ax": np.ascontiguousarray(ax, dtype=np.float64),
                "ay": np.ascontiguousarray(ay, dtype=np.float64),
                "k": k, "zfrac": (dp[k] / rz) ** 2, "w": cell,
                "hx": hx, "hy": hy}

    top = part_of(F, xs, ys, dep, False, "top")
    if top is None:                       # the region is thinner than one layer
        hx, hy = float(xs[1] - xs[0]), float(ys[1] - ys[0])
        top = {"part": "top",
               "F": F, "X": xs[:, None], "Y": ys[None, :], "dep": dep,
               "ax": np.ascontiguousarray(xs, dtype=np.float64),
               "ay": np.ascontiguousarray(ys, dtype=np.float64),
               "k": np.array([0]), "zfrac": np.array([0.0]),
               "w": hx * hy * (float(dep[1] - dep[0]) / 1000.0),
               "hx": hx, "hy": hy}
    parts = [top]
    for q in e["deep"]:
        pq = part_of(q["field"], q["x"], q["y"], q["depth"], True, q["part"])
        if pq:
            parts.append(pq)
    deepest = max(float(q["dep"][q["k"][-1]]) for q in parts)
    available = float(e["deep"][-1]["depth"][-1]) if e["deep"] else float(dep[-1])
    zk = top["k"]
    X = top["X"]
    Y = top["Y"]
    lines = scan_lines(ev)
    seg2line = {d["seg"]: d for d in lines}
    skipped = {"jump": 0, "off_grid": 0, "empty": 0, "short": 0, "long": 0}
    seg_fixed = None if length_um is None else float(length_um) / 1000.0
    rows = []
    for n in range(nt):
        i0, i1 = n + inc_front - 1, n + inc_front
        if i0 < 0 or i1 >= nt:
            skipped["off_grid"] += 1
            continue
        t0, t1 = float(ts[i0]), float(ts[i1])
        si = segment_at(ev, t0, t1)
        if si < 0 or ev[si][4] <= 0:
            skipped["jump"] += 1          # a jump, a turnaround, or off the scan
            continue
        ln = seg2line[si]
        p0, p1 = laser_at(ev, t0), laser_at(ev, t1)
        if not p0 or not p1:
            skipped["off_grid"] += 1
            continue
        ax, ay = p0[0], p0[1]
        bx, by = p1[0], p1[1]
        L = float(np.hypot(bx - ax, by - ay))
        if L <= 1e-9:
            skipped["short"] += 1
            continue
        ux, uy = (bx - ax) / L, (by - ay) / L
        sx, sy = ax + ux * off, ay + uy * off          # trimmed start
        seg = (L - off) if seg_fixed is None else seg_fixed
        if seg <= 0:
            skipped["short"] += 1
            continue
        if seg_fixed is not None:
            # How much travel is left in this power-on stretch past the start of
            # the window. A region longer than that would reach across a
            # turnaround or into a jump, where there is nothing to read.
            ex, ey = ev[si + 1][1], ev[si + 1][2]
            room = float(np.hypot(ex - ax, ey - ay))
            # A couple of microns of slack. The solver's output interval is not
            # exactly uniform - 249.9 to 250.6 um across this set - so the last
            # window of a line can overhang its end by a fraction of a micron,
            # and dropping a reading over that would be an artefact of the
            # timebase rather than a region that does not fit.
            if off + seg > room + 2e-3:
                skipped["long"] += 1
                continue
        # Along the track: between the trimmed start and the far end. Across it:
        # the in-plane perpendicular, which for these decks is x since every
        # line runs along y — taken from the segment rather than assumed, so a
        # deck that scanned the other way would still work.
        num = 0.0
        den = 0.0
        cnt = 0
        cold = 0
        fill = 0.0                        # weighted volume with no node under it
        peak = -1e30
        pool = []                         # only built when the median is asked
        # Only a sliver of each plane can be inside the region — a quarter of a
        # millimetre of travel across a fraction of a millimetre, out of a
        # 1 x 6 mm surface — so the mask is built on the rows and columns that
        # could possibly qualify instead of on the whole plane. The window is
        # the axis-aligned hull of the region widened by one node pitch, so a
        # node sitting on its boundary cannot be lost, and every node outside it
        # fails the along or across test by construction. It is therefore the
        # same mask over the same nodes in the same order: the sums are what the
        # full-plane version produced, bit for bit, about ten times faster.
        # Verified against a stored sample of the full-plane output over nine
        # parameter sets and all three sizes before it replaced it.
        nvx, nvy = -uy * rx, ux * rx
        xs2 = (sx, sx + ux * seg)
        ys2 = (sy, sy + uy * seg)
        xlo = min(c + d for c in xs2 for d in (nvx, -nvx))
        xhi = max(c + d for c in xs2 for d in (nvx, -nvx))
        ylo = min(c + d for c in ys2 for d in (nvy, -nvy))
        yhi = max(c + d for c in ys2 for d in (nvy, -nvy))
        for q in parts:
            ax_, ay_ = q["ax"], q["ay"]
            ix0 = int(np.searchsorted(ax_, xlo - q["hx"], "left"))
            ix1 = int(np.searchsorted(ax_, xhi + q["hx"], "right"))
            iy0 = int(np.searchsorted(ay_, ylo - q["hy"], "left"))
            iy1 = int(np.searchsorted(ay_, yhi + q["hy"], "right"))
            # An empty window is not a part to skip: a region that hangs off
            # this part entirely still has volume, and `fill_300` counts it at
            # ambient. Dropping the part here would quietly shrink the region
            # instead.
            empty = ix1 <= ix0 or iy1 <= iy0
            if not empty:
                dxg = ax_[ix0:ix1, None] - sx
                dyg = ay_[None, iy0:iy1] - sy
                along = dxg * ux + dyg * uy
                across = dxg * (-uy) + dyg * ux
                inseg = (along >= -EDGE_MM) & (along <= seg + EDGE_MM)
                xterm = (across / rx) ** 2
            for j, k in enumerate(q["k"]):
                if empty:
                    got = 0
                else:
                    m = inseg & ((xterm + q["zfrac"][j]) <= 1.0 + EDGE_Q)
                    got = int(m.sum())
                if got:
                    vv = np.asarray(q["F"][n, k, ix0:ix1, iy0:iy1])[m]
                    if active_only and q["part"] in ("top", "bottom"):
                        vv = vv[np.abs(vv - INIT_K) >= 1e-3]
                if got and vv.size:
                    num += float(vv.sum()) * q["w"]
                    den += vv.size * q["w"]
                    cnt += vv.size
                    cold += int(np.count_nonzero(np.abs(vv - ambient_K) < 0.5))
                    peak = max(peak, float(vv.max()))
                    if stat != "mean":
                        pool.append(np.repeat(vv, max(int(round(q["w"] / top["w"])), 1)))
                if not fill_300:
                    continue
                # what an untruncated slice of the half ellipse would hold here
                halfw = rx * math.sqrt(max(1.0 - float(q["zfrac"][j]), 0.0))
                want = (2.0 * halfw / q["hx"]) * (seg / q["hy"])
                miss = want - got
                if miss <= 0.5:
                    continue
                num += ambient_K * miss * q["w"]
                den += miss * q["w"]
                fill += miss * q["w"]
                if stat != "mean":
                    pool.append(np.full(int(round(miss *
                        max(q["w"] / top["w"], 1e-9))), ambient_K, np.float32))
        if not cnt and fill <= 0:
            skipped["empty"] += 1
            continue
        T = (num / den) if stat == "mean" else float(np.median(np.concatenate(pool)))
        # the centre of the region actually sampled, which is the trimmed
        # segment — not the centre of the laser movement, which `offset` has
        # already moved away from
        cx, cy = (sx + bx) / 2.0, (sy + by) / 2.0
        rows.append({"inc": n, "t": round(t0, 6),
                     "x": round(cx, 4), "y": round(cy, 4),
                     "line": ln["line"],
                     "d_mm": round(float(np.hypot(cx - ln["x0"],
                                                  cy - ln["y0"])), 5),
                     "len_mm": round(seg, 5),
                     "T": round(T - 273.15, 2), "n": int(cnt),
                     "cold_frac": round(cold / cnt, 4) if cnt else 1.0,
                     "fill_frac": round(fill / den, 4) if den > 0 else 0.0,
                     "Tmax": round(peak - 273.15, 2) if peak > -1e29
                             else round(ambient_K - 273.15, 2)})
    return {"key": key_of(size, cond), "meta": meta,
            "n_lines": len(lines),
            "inc_front": inc_front, "width_um": width_um,
            "offset_um": offset_um, "depth_um": depth_um,
            "layers_used": [float(q["dep"][k]) for q in parts for k in q["k"]],
            "layers_available": ([float(v) for v in dep]
                                 + [float(v) for q in e["deep"]
                                    for v in q["depth"][1:]]),
            "deepest_um": deepest,
            "has_bottom": e["bfield"] is not None,
            "parts_used": [q["part"] for q in parts],
            "parts_loaded": ["top"] + [q["part"] for q in e["deep"]],
            "node_volume_um3": {q["part"]: round(q["w"] * 1e9, 3)
                                for q in parts},
            "depth_clipped": bool(rz > available + 1e-9),
            "stat": stat, "n_points": len(rows), "skipped": skipped,
            "fill_300": bool(fill_300), "ambient_K": float(ambient_K),
            "active_only": bool(active_only),
            "cold_frac": round(float(np.mean([r["cold_frac"] for r in rows])), 4)
                         if rows else 0.0,
            "fill_frac": round(float(np.mean([r["fill_frac"] for r in rows])), 4)
                         if rows else 0.0,
            "points": rows}


# ------------------------------------------------------ the conversion queue

# Enough structure for a progress bar rather than a sentence: which run, how far
# through it, how far through the queue, and the rate actually being achieved so
# the estimate corrects itself instead of trusting a figure measured once.
_job = {"running": False, "queue": [], "done": [], "failed": [], "cancel": False,
        "current": None, "started": None,
        "run_bytes": 0, "run_total": 0, "run_started": None,
        "job_bytes": 0, "job_total": 0}
_lock = threading.Lock()


def job_status():
    with _lock:
        j = dict(_job, queue=list(_job["queue"]), done=list(_job["done"]),
                 failed=list(_job["failed"]))
    now = time.time()
    el = (now - j["started"]) if j["started"] else 0.0
    rate = j["job_bytes"] / el if el > 1 else 0.0          # B/s over the whole job
    left = max(j["job_total"] - j["job_bytes"], 0)
    j["elapsed_s"] = round(el, 1)
    j["rate_mbs"] = round(rate / 1e6, 2)
    j["eta_s"] = round(left / rate) if rate > 1e4 else None
    j["run_frac"] = (j["run_bytes"] / j["run_total"]) if j["run_total"] else 0.0
    j["job_frac"] = (j["job_bytes"] / j["job_total"]) if j["job_total"] else 0.0
    j["n_done"] = len(j["done"])
    j["n_total"] = len(j["done"]) + len(j["failed"]) + len(j["queue"]) \
        + (1 if j["current"] else 0)
    return j


def start_jobs(keys):
    """Convert these runs one after another on a worker thread.

    Serial on purpose: the cost is the share's sequential throughput, and two
    readers would only make each other seek.
    """
    idx = {r["key"]: r for r in share_index()["runs"]}
    keys = [k for k in keys if k in idx]
    if not keys:
        return False
    with _lock:
        if _job["running"]:
            return False
        _job.update(running=True, queue=list(keys), done=[], failed=[],
                    cancel=False, current=None, started=time.time(),
                    run_bytes=0, run_total=0, run_started=None, job_bytes=0,
                    job_total=sum(idx[k]["gb"] * 1e9 for k in keys))
    threading.Thread(target=_worker, daemon=True).start()
    return True


def cancel_jobs():
    """Stop after the run in progress. Killing mid-run would leave a partial
    array behind, and the run is only a few minutes."""
    with _lock:
        if not _job["running"]:
            return False
        _job["cancel"] = True
        _job["queue"] = []
    return True


def _worker():
    base = 0
    while True:
        with _lock:
            if _job["cancel"] or not _job["queue"]:
                _job.update(running=False, current=None)
                return
            k = _job["queue"].pop(0)
            _job.update(current=k, run_bytes=0, run_total=0,
                        run_started=time.time())
            base = _job["job_bytes"]
        size, cond = parts_of(k)
        try:
            def prog(a, b, read, total, el, _base=base):
                with _lock:
                    _job.update(run_bytes=read, run_total=total,
                                job_bytes=_base + read)
            convert(size, cond, prog)
            with _lock:
                _job["done"].append(k)
                _job["job_bytes"] = base + _job["run_total"]
        except Exception as ex:                       # noqa: BLE001 - reported
            with _lock:
                _job["failed"].append({"key": k, "error": str(ex)})
