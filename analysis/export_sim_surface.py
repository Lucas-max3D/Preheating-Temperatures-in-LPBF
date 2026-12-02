"""Top-surface read-out of the simulated preheating temperature, timed like the camera.

    python export_sim_surface.py

For every run of the matrix (the same runs as export_sim_paper.py), the free surface under
a 378 um x 377.5 um window (9 x 9 camera pixels) is centred on the position the laser is
about to reach and read at the 12 increments before the laser arrives and at the one after
(approach curves, as for the camera). Two means per reading: all nodes, with the not yet
activated powder of the current layer at 27 C (T_C), and the activated material only
(T_active_C). Writes analysis/sim_points_surface.csv, one row per (reading, increment).
Takes about as long as export_sim_endmodes.py timed. Nothing else is changed.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..")))
import lpbf_paths

import csv
import io
import math
import os
import time

import numpy as np

import optimise
import simset
from simset import (load, scan_lines, segment_at, laser_at, key_of,
                    INIT_K, EDGE_MM, EDGE_Q)

HERE = os.path.dirname(os.path.abspath(__file__))
K_BACK = 12


def preheat_surface(size, cond, width_um=378.0, depth_um=1.0, length_um=377.5,
                    k_back=12, fill_300=True, ambient_K=300.0, offset_um=0.0):
    """Top-surface read-out timed like the camera (variant of preheat_timed in
    export_sim_endmodes.py, which reads a semicircular volume).

    For every output increment m during exposure, a 378 um x 377.5 um area of the free
    surface (the top node plane only, depth_um < 5 um) is centred on the laser position at
    m, i.e. on the position the laser is about to reach, and its mean temperature is
    evaluated, fixed in space, at the increments m-k_back ... m+1. Two means per increment:
      T         all nodes, including those of elements not yet activated (powder of the
                current layer), which carry the initial 27 C, and the area beyond the part
                edges counted at ambient_K (fill_300), as in the paper's read-out
      T_active  activated material only: nodes at the initial temperature (within 0.5 K)
                and the area beyond the part are left out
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
    lines = scan_lines(ev)
    seg2line = {d["seg"]: d for d in lines}
    seg = float(length_um) / 1000.0
    out = []

    def laser_line(t):
        si = segment_at(ev, t, t + 1e-9)
        if si < 0 or ev[si][4] <= 0 or si not in seg2line:
            return -1
        return seg2line[si]["line"]

    for m in range(nt - 1):
        t0, t1 = float(ts[m]), float(ts[m + 1])
        si = segment_at(ev, t0, t1)
        if si >= 0 and ev[si][4] > 0:
            p0, p1 = laser_at(ev, t0), laser_at(ev, t1)
            here = p0
        else:
            # the increment at which the laser arrives at the end of a line: centre the
            # region there too, so the read-out reaches the end of the vector
            if m == 0:
                continue
            si = segment_at(ev, float(ts[m - 1]), t0)
            if si < 0 or ev[si][4] <= 0:
                continue                  # the laser is not on a scan line here
            p0, p1 = laser_at(ev, float(ts[m - 1])), laser_at(ev, t0)
            here = p1
        ln = seg2line[si]
        if not p0 or not p1:
            continue
        L = float(np.hypot(p1[0] - p0[0], p1[1] - p0[1]))
        if L <= 1e-9:
            continue
        ux, uy = (p1[0] - p0[0]) / L, (p1[1] - p0[1]) / L
        cx, cy = here[0], here[1]                     # the region centre
        sx, sy = cx - ux * seg / 2.0, cy - uy * seg / 2.0
        # the same masks as simset.preheat, built once per region
        nvx, nvy = -uy * rx, ux * rx
        xs2 = (sx, sx + ux * seg)
        ys2 = (sy, sy + uy * seg)
        xlo = min(c + d for c in xs2 for d in (nvx, -nvx))
        xhi = max(c + d for c in xs2 for d in (nvx, -nvx))
        ylo = min(c + d for c in ys2 for d in (nvy, -nvy))
        yhi = max(c + d for c in ys2 for d in (nvy, -nvy))
        sel = []                                      # (F, k, window, mask, weight)
        fill = 0.0
        full = 0.0
        for q in parts:
            ax_, ay_ = q["ax"], q["ay"]
            ix0 = int(np.searchsorted(ax_, xlo - q["hx"], "left"))
            ix1 = int(np.searchsorted(ax_, xhi + q["hx"], "right"))
            iy0 = int(np.searchsorted(ay_, ylo - q["hy"], "left"))
            iy1 = int(np.searchsorted(ay_, yhi + q["hy"], "right"))
            empty = ix1 <= ix0 or iy1 <= iy0
            if not empty:
                dxg = ax_[ix0:ix1, None] - sx
                dyg = ay_[None, iy0:iy1] - sy
                along = dxg * ux + dyg * uy
                across = dxg * (-uy) + dyg * ux
                inseg = (along >= -EDGE_MM) & (along <= seg + EDGE_MM)
                xterm = (across / rx) ** 2
            for jl, k in enumerate(q["k"]):
                if empty:
                    got = 0
                else:
                    msk = inseg & ((xterm + q["zfrac"][jl]) <= 1.0 + EDGE_Q)
                    got = int(msk.sum())
                    if got:
                        sel.append((q["F"], int(k), (ix0, ix1, iy0, iy1), msk, q["w"]))
                if not fill_300:
                    continue
                halfw = rx * math.sqrt(max(1.0 - float(q["zfrac"][jl]), 0.0))
                want = (2.0 * halfw / q["hx"]) * (seg / q["hy"])
                miss = want - got
                if miss > 0.5:
                    fill += miss * q["w"]
        d_mm = float(np.hypot(cx - ln["x0"], cy - ln["y0"]))
        for jt in range(max(m - k_back, 0), min(m + 1, nt - 1) + 1):
            num, den, cnt, cold = ambient_K * fill, fill, 0, 0
            na, da = 0.0, 0.0
            for (Fq, k, (ix0, ix1, iy0, iy1), msk, wq) in sel:
                vv = np.asarray(Fq[jt, k, ix0:ix1, iy0:iy1])[msk]
                num += float(vv.sum()) * wq
                den += vv.size * wq
                cnt += vv.size
                hot = np.abs(vv - ambient_K) >= 0.5
                nh = int(np.count_nonzero(hot))
                cold += vv.size - nh
                na += float(vv[hot].sum()) * wq
                da += nh * wq
            if den <= 0:
                continue
            out.append({"m": m, "k": m - jt, "line": ln["line"], "d_mm": round(d_mm, 5),
                        "t_rel_ms": round((float(ts[jt]) - t0) * 1000.0, 4),
                        "T": round(num / den - 273.15, 2),
                        "T_active": round(na / da - 273.15, 2) if da > 0 else float("nan"),
                        "cold_frac": round(cold / cnt, 4) if cnt else 1.0,
                        "fill_frac": round(fill / den, 4),
                        "laser_line": laser_line(float(ts[jt]))})
    return out


def runs():
    for n, (P, V) in optimise.PPC.items():
        for scan in ("uni", "bidi"):
            for L, size in optimise.ZONES.items():
                run = optimise.companion(P, V, scan, size)
                if not run or not run["ready"]:
                    print("no usable run: PPC %d %s %g mm" % (n, scan, L))
                    continue
                if run["key"] in optimise.EXCLUDE:
                    print("excluded:      %s" % run["key"])
                    continue
                sz, cond = simset.parts_of(run["key"])
                yield n, P, V, scan, L, run["key"], sz, cond


def main():
    out = os.path.join(lpbf_paths.ANALYSIS_DIR, "sim_points_surface.csv")
    rows, t_start = 0, time.time()
    with io.open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["ppc", "P", "V", "scan", "L_mm", "run", "m", "k", "line", "d_mm",
                    "t_rel_ms", "T_C", "T_active_C", "cold_frac", "fill_frac", "laser_line"])
        for n, P, V, scan, L, key, sz, cond in runs():
            t0 = time.time()
            for q in preheat_surface(sz, cond, 378.0, 1.0, 377.5, K_BACK):
                w.writerow([n, P, V, scan, L, key, q["m"], q["k"], q["line"], q["d_mm"],
                            q["t_rel_ms"], q["T"], q["T_active"], q["cold_frac"],
                            q["fill_frac"], q["laser_line"]])
                rows += 1
            fh.flush()
            print("surface  PPC %d %-4s %g mm  %s  %.0f s" % (n, scan, L, key, time.time() - t0))
    print("%d rows -> %s  (%.1f min)" % (rows, out, (time.time() - t_start) / 60.0))


if __name__ == "__main__":
    main()
