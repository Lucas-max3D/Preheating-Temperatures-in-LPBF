"""Simulated pre-heat for other region lengths, end-of-vector treatments and a read-out
timed like the camera (a test; nothing in the viewer or in the paper's exports is changed).

    python export_sim_endmodes.py            both parts below
    python export_sim_endmodes.py timed      only the camera-timed read-out (faster)
    python export_sim_endmodes.py ends       only the lengths / end treatments

Camera-timed read-out -> analysis/sim_points_timed.csv
  The camera window is centred on the position the laser is about to reach and read
  0.8-1.7 ms before it gets there. Here the region (378 um x 377.5 um, semicircle 189 um
  deep) is likewise centred on the laser position of every output increment m and
  evaluated, fixed in space, at the increments m-12 ... m+1. No spatial offset, no
  dependence on where the laser is at the time of reading, so it is defined at the
  turnaround and at the end of a vector as well. One row per (m, k).

Lengths and end treatments -> analysis/sim_points_endmodes.csv

Same runs as export_sim_paper.py (optimise.PPC x scan x ZONES, optimise.companion), same
region width and depth (analysis/rule_paper.json: 378 um, semicircle 189 um), read-out
increment inc_front 1, off-part volume at 300 K. Varied:
  length along the scan   252.5, 377.5 (the paper: 9 camera pixels) and 447.5 um
  end of the vector       skip   - regions that do not fit are dropped (the paper)
                          shrink - the region is cut at the end of the vector
                          powder - the region runs past the end, the part beyond counted
                                   at 300 K; any other powder temperature Tp follows as
                                   T + fill_frac * (Tp - 27 C) for lines 6-14
  start ahead of laser    0, 50, 100 um
Writes analysis/sim_points_endmodes.csv. About three times as long as export_sim_paper.py.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..")))
import lpbf_paths

import csv
import io
import json
import math
import os
import sys
import time

import numpy as np

import optimise
import simset
from simset import (load, scan_lines, segment_at, laser_at, key_of,
                    INIT_K, EDGE_MM, EDGE_Q)

HERE = os.path.dirname(os.path.abspath(__file__))
# Odd multiples of 2.5 um, as in optimise_length.py: a length that is a multiple of 5 um puts
# the far face of the region exactly on a plane of nodes, and whether that plane counts is
# then decided by rounding.
LENGTHS = [252.5, 377.5, 447.5]
K_BACK = 12
ENDS = ["skip", "shrink", "powder"]
OFFS = [0.0, 50.0, 100.0]


def preheat_end(size, cond, inc_front=1, width_um=250.0, offset_um=0.0,
                depth_um=10.0, stat="mean", fill_300=True, ambient_K=300.0,
                length_um=None, active_only=False, end="skip"):
    """Copy of simset.preheat with a choice of what happens at the end of a scan vector,
    where a region of the given length no longer fits (only with length_um set):
      end="skip"    the reading is dropped (simset.preheat's behaviour, the paper)
      end="shrink"  the region is cut at the end of the vector, so it gets shorter
      end="powder"  the region keeps its length and runs past the end of the vector,
                    over powder; the volume without nodes there is counted at
                    ambient_K (fill_300), as at the side faces. Read as long as the
                    region centre is still on the vector.
    Each point also carries d_old_mm, the position simset.preheat reports, (sx+bx)/2.
    With a fixed length that is not the centre of the region but lies (length -
    (travel - offset)) / 2 behind it, 64 um (uni) / 89 um (bidi) for the paper's rule;
    d_mm here is the centre of the region. lam_mm is the laser position at the read-out
    increment, both measured from the start of the line.

    Pre-heat per increment, by the rule the hyper-parameters describe.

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
                if end == "shrink":
                    # stop 2.5 um short of the end, off every node plane (the end of
                    # a vector can lie on one)
                    seg = room - off - 2.5e-3
                    if seg < 0.025:              # less than one 25 um slice left
                        skipped["long"] += 1
                        continue
                elif end == "powder":
                    if off + seg / 2.0 > room + 2e-3:
                        skipped["long"] += 1
                        continue
                else:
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
        ox, oy = (sx + bx) / 2.0, (sy + by) / 2.0
        cx, cy = sx + ux * seg / 2.0, sy + uy * seg / 2.0
        rows.append({"inc": n, "t": round(t0, 6),
                     "d_old_mm": round(float(np.hypot(ox - ln["x0"], oy - ln["y0"])), 5),
                     "lam_mm": round(float(np.hypot(ax - ln["x0"], ay - ln["y0"])), 5),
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


def preheat_timed(size, cond, width_um=378.0, depth_um=189.0, length_um=377.5,
                  k_back=12, fill_300=True, ambient_K=300.0, offset_um=0.0):
    """Read-out timed like the camera instead of placed ahead of the laser.

    For every output increment m during exposure the region (width_um across, length_um
    along the track, half-elliptic cross-section depth_um deep, as in simset.preheat) is
    CENTRED on the laser position at m, i.e. on the position the laser is about to reach,
    and its volume-weighted mean is evaluated at the earlier increments m-k_back ... m+1,
    with the region fixed in space. The analysis then reads it a given time before the
    laser arrives, by interpolating in time, or by the paper's rule (last increment
    before the rise). Near the start and end of a vector the region extends past the
    vector; what has no node under it counts at ambient_K (fill_300), like the camera
    window, which reaches over the turnaround or the powder there.
    Rows: one per (m, k): position of the region centre on its line, t_rel = t(m-k) -
    t(m) (the laser reaches the centre at t(m)), T, cold and fill fractions, and the line
    the laser is on at t(m-k) (-1 during a jump or turnaround).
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
            for (Fq, k, (ix0, ix1, iy0, iy1), msk, wq) in sel:
                vv = np.asarray(Fq[jt, k, ix0:ix1, iy0:iy1])[msk]
                num += float(vv.sum()) * wq
                den += vv.size * wq
                cnt += vv.size
                cold += int(np.count_nonzero(np.abs(vv - ambient_K) < 0.5))
            if den <= 0:
                continue
            out.append({"m": m, "k": m - jt, "line": ln["line"], "d_mm": round(d_mm, 5),
                        "t_rel_ms": round((float(ts[jt]) - t0) * 1000.0, 4),
                        "T": round(num / den - 273.15, 2),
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


def main_timed(width, depth):
    out = os.path.join(lpbf_paths.ANALYSIS_DIR, "sim_points_timed.csv")
    rows, t_start = 0, time.time()
    with io.open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["ppc", "P", "V", "scan", "L_mm", "run", "m", "k", "line", "d_mm",
                    "t_rel_ms", "T_C", "cold_frac", "fill_frac", "laser_line"])
        for n, P, V, scan, L, key, sz, cond in runs():
            t0 = time.time()
            for q in preheat_timed(sz, cond, width, depth, 377.5, K_BACK):
                w.writerow([n, P, V, scan, L, key, q["m"], q["k"], q["line"], q["d_mm"],
                            q["t_rel_ms"], q["T"], q["cold_frac"], q["fill_frac"],
                            q["laser_line"]])
                rows += 1
            fh.flush()
            print("timed  PPC %d %-4s %g mm  %s  %.0f s" % (n, scan, L, key, time.time() - t0))
    print("%d rows -> %s  (%.1f min)\n" % (rows, out, (time.time() - t_start) / 60.0))


def main():
    with io.open(os.path.join(lpbf_paths.ANALYSIS_DIR, "rule_paper.json"), encoding="utf-8") as fh:
        rule = json.load(fh)["best"]
    width, depth = rule["width"], rule["depth"]
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("all", "timed"):
        main_timed(width, depth)
    if what not in ("all", "ends"):
        return
    out = os.path.join(lpbf_paths.ANALYSIS_DIR, "sim_points_endmodes.csv")
    rows, t_start = 0, time.time()
    with io.open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["ppc", "P", "V", "scan", "L_mm", "run", "inc", "offset_um", "length_um",
                    "end_mode", "line", "lam_mm", "d_mm", "d_old_mm", "len_eff_um", "T_C",
                    "cold_frac", "fill_frac", "t_s"])
        for n, P, V, scan, L, key, sz, cond in runs():
            t0 = time.time()
            for length in LENGTHS:
                for end in ENDS:
                    for off in OFFS:
                        r = preheat_end(sz, cond, 1, width, off, depth, "mean",
                                        fill_300=True, length_um=length, end=end)
                        for q in r["points"]:
                            w.writerow([n, P, V, scan, L, key, q["inc"], off,
                                        length, end, q["line"], q["lam_mm"],
                                        q["d_mm"], q["d_old_mm"],
                                        round(q["len_mm"] * 1000.0, 2), q["T"],
                                        q["cold_frac"], q["fill_frac"], q["t"]])
                            rows += 1
            fh.flush()
            print("ends   PPC %d %-4s %g mm  %s  %.0f s" % (n, scan, L, key, time.time() - t0))
    print("\n%d rows -> %s  (%.1f min)" % (rows, out, (time.time() - t_start) / 60.0))


if __name__ == "__main__":
    main()
