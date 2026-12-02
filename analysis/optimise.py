"""Fit the pre-heat reading rule so the simulation lines up with the camera.

    python optimise.py            the staged search
    python optimise.py baseline   just score the current settings

What is being fitted is the **reading rule**: where in the simulated field the
pre-heat is taken from, and under what emissivity the measurement is converted.
Nothing about the simulation itself changes. The region parameters stay global -
one rule for every sample, with only the split between scan patterns that a
unidirectional and a bidirectional line genuinely justify. Letting them vary per
sample length would fit each length separately and would say nothing.

The measured side comes out of the page, which owns the calibration and the
hand-over, as `analysis/measured_grid.json`: a mean per case for a grid of
emissivity and line window. The simulated side is recomputed here.

Score is the RMS of (simulated - measured) over the cases, with the bias and
the per-length breakdown carried alongside, because a rule that cancels a
positive and a negative error is not the same as one that fits.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..")))
import lpbf_paths

import io
import itertools
import json
import os
import sys
import time

import numpy as np

import simset

HERE = os.path.dirname(os.path.abspath(__file__))
GRID = os.path.join(lpbf_paths.ANALYSIS_DIR, "measured_grid.json")
GRID_META = os.path.join(lpbf_paths.ANALYSIS_DIR, "measured_grid.meta.json")


def grid_width():
    """The pre-heat box width the measured means were computed over.

    Printed rather than assumed. The camera's box and the simulated region's
    width are the same physical quantity measured two ways, so fitting one
    against a grid built at an unknown width would make the fitted width
    meaningless - and nothing in the grid itself records it.
    """
    try:
        with io.open(GRID_META, encoding="utf-8") as fh:
            m = json.load(fh)
    except (OSError, ValueError):
        return None
    return m
ZONES = {6.0: "Large", 4.0: "medium", 2.0: "Small"}
PPC = {1: (128, 500), 2: (152, 500), 3: (152, 700),
       4: (180, 500), 5: (180, 700), 6: (213, 700)}

_runs = {r["key"]: r for r in simset.listing()}

# Runs left out of the fit, and why. Named here rather than dropped quietly,
# because a score may only be compared against another score over the same
# cases and an exclusion changes the case count for every set equally.
EXCLUDE = {}

# Lifted on 2026-11-10: Large__8subdivision_213W_700mms_uni.
#
# It was out for two reasons and both were retested against the re-export of
# 2026-11-05 rather than assumed to have been fixed:
#
#   * its parts were different thermal solutions of the same model - every born
#     temperature rise in the below export was 0.866 +- 0.009 of the part above
#     it over 4.2 M samples. The fresh export gives a ratio of 1.00000 +-
#     0.00000 over the same 4.19 M warm samples, and the top/bottom seam is 0 K
#     exactly over 28.9 M of them.
#   * it was the only deck at absorptivity 0.6. Job-1.inp was rewritten on
#     2026-11-02 and now reads 0.5, like the other 34 decks.
#
# The old export peaked at 9840 K and the new one at 8312 K, a rise ratio of
# 0.840 against 0.5/0.6 = 0.833, which is what the anomaly always was: two
# exports of the same mesh at two different absorptivities.
#
# Anything published before this date was fitted over 34 cases and will not
# reproduce against the current 36.


def companion(power, speed, scan, size):
    best = None
    for r in _runs.values():
        if r["size"] != size or r["scan"] != scan or r["speed"] != speed:
            continue
        if r["power"] is None or abs(r["power"] - power) > 3:
            continue
        rank = (abs(r["power"] - power), 1 if r.get("speed_mismatch") else 0, r["key"])
        if best is None or rank < best[0]:
            best = (rank, r)
    return best[1] if best else None


_cache = {}


def sim_mean(ppc_n, scan, L, p, win):
    """Mean simulated pre-heat over the central half of the vector.

    `win` is the line window, and it has to be applied here as well as on the
    measured side. The page restricts both to it; leaving the simulated side
    unrestricted quietly included line 1 - virgin material at ambient - in the
    simulated mean and in nothing else, which dragged every simulated value
    down and made the fitted rule compensate for a line the comparison never
    actually uses.
    """
    power, speed = PPC[ppc_n]
    run = companion(power, speed, scan, ZONES[L])
    if not run or not run["ready"] or run["key"] in EXCLUDE:
        return None
    inc = p["inc_b"] if scan == "bidi" else p["inc_u"]
    off = p["off_b"] if scan == "bidi" else p["off_u"]
    key = (run["key"], inc, p["width"], p["depth"], off, p["stat"], p["fill"], win)
    if key in _cache:
        return _cache[key]
    size, cond = simset.parts_of(run["key"])
    try:
        r = simset.preheat(size, cond, inc, p["width"], off, p["depth"],
                           p["stat"], fill_300=p["fill"])
    except (OSError, ValueError):
        _cache[key] = None
        return None
    lo, hi = win
    v = [q["T"] for q in r["points"]
         if lo <= q["line"] <= hi and 0.25 * L <= q["d_mm"] <= 0.75 * L]
    # A depth deeper than the run has meshed is not the depth that was asked
    # for: the region quietly stops at the last plane that exists. Carried out
    # so a set cannot win by naming a depth the material does not reach.
    out = (float(np.mean(v)), bool(r["depth_clipped"]),
           float(r["deepest_um"])) if v else None
    _cache[key] = out
    return out


# The region is a half ellipse: `width` across the track, `depth` into the
# material. Until the `below` part was converted the mesh only reached 50 um, so
# depth could never be made comparable to width and the search was capped there.
# A fourth part takes it to 550 um, 50 um planes from 150 down. Every earlier
# search preferred the deepest region available, monotonically, which is why the
# range now runs well past where any sensible answer should lie: if rms is still
# falling at 550 um the parameter is absorbing a model error rather than
# describing the measurement. It also makes a true semicircle testable at every
# fitted width, which it was not below 300 um.
WIDTHS = [100.0, 175.0, 250.0, 300.0, 400.0, 500.0, 600.0]
DEPTHS = [10.0, 25.0, 50.0, 100.0, 150.0, 200.0, 250.0, 300.0, 400.0, 550.0]

NEED = [None]            # how many cases a valid parameter set has to produce


def window_of(key):
    """The line window carried in a measured-grid key, "<lo>-<hi>|<eps>"."""
    a = key.split("|")[0].split("-")
    return (int(a[0]), int(a[1]))


def score(p, meas, win=(6, 14)):
    """RMS, bias and per-length bias for one parameter set.

    Returns None unless the set produces the full case list. That guard is not
    cosmetic: the region is one output increment long, about 250 um of travel,
    so an offset of 400 um empties it completely. Scored on whatever survived,
    such a set looked like the best in the search - it had quietly dropped all
    18 bidirectional cases and was being judged on the 18 unidirectional ones
    alone. A score may only be compared against another score over the same
    cases.
    """
    d, byL = [], {6.0: [], 4.0: [], 2.0: []}
    pairs = []
    clipped, reach = 0, []
    for k, m in meas.items():
        n, scan, L = k.split("|")
        n, L = int(n), float(L)
        q = sim_mean(n, scan, L, p, win)
        if q is None:
            continue
        s, clip, deep = q
        if clip:
            clipped += 1
        reach.append(deep)
        d.append(s - m)
        byL[L].append(s - m)
        pairs.append((m, s))
    if not d:
        return None
    if clipped:
        return {"clipped": clipped, "n": len(d),
                "reach": min(reach) if reach else 0.0}
    if NEED[0] is None:
        NEED[0] = len(d)
    elif len(d) != NEED[0]:
        return None                      # dropped cases, not comparable
    d = np.array(d)
    m = np.array([q[0] for q in pairs])
    s = np.array([q[1] for q in pairs])
    ss = float(np.sum((s - m) ** 2))
    tt = float(np.sum((m - m.mean()) ** 2))
    return {"clipped": 0, "reach": min(reach),
            "n": len(d), "rms": float(np.sqrt((d ** 2).mean())),
            "bias": float(d.mean()), "sd": float(d.std()),
            "r2": 1.0 - ss / tt if tt > 0 else float("nan"),
            "corr": float(np.corrcoef(m, s)[0, 1]) if len(d) > 2 else float("nan"),
            "byL": {k: (float(np.mean(v)) if v else None) for k, v in byL.items()}}


def usable(sc):
    """A score that can be compared: it exists, covers every case and did not
    reach past the meshed depth."""
    return bool(sc) and not sc.get("clipped") and "rms" in sc


def better(sc, best):
    return usable(sc) and (not usable(best) or sc["rms"] < best["rms"])


def show(tag, p, sc):
    if sc is None:
        print("  %-46s (no valid cases - region emptied, skipped)" % tag, flush=True)
        return
    if sc.get("clipped"):
        print("  %-42s skipped: %d of %d runs are not meshed that deep "
              "(deepest common %.0f um)"
              % (tag, sc["clipped"], sc["n"], sc["reach"]), flush=True)
        return
    bl = sc["byL"]
    print("  %-42s n%3d  rms %6.1f  bias %+7.1f  sd %6.1f  |  6mm %+7.1f  4mm %+7.1f  2mm %+7.1f  spread %6.1f"
          % (tag, sc["n"], sc["rms"], sc["bias"], sc["sd"],
             bl[6.0] or 0, bl[4.0] or 0, bl[2.0] or 0,
             (bl[2.0] or 0) - (bl[6.0] or 0)), flush=True)


def main():
    grid = json.load(io.open(GRID, encoding="utf-8"))
    gm = grid_width()
    if gm:
        print("MEASURED  %d px camera box (about %d um at %d um/px)"
              % (gm["width_px"], gm.get("roi_um_approx", 0), gm.get("px_um", 0)))
    else:
        print("MEASURED  box width unrecorded - analysis/measured_grid.meta.json "
              "is missing, so the fitted region width cannot be compared with "
              "the camera's own footprint")
    print("")
    base_meas = grid["6-14|0.350"]
    p0 = {"inc_b": 2, "inc_u": 2, "width": 250.0, "depth": 50.0,
          "off_b": 0.0, "off_u": 0.0, "stat": "mean", "fill": True}

    t0 = time.time()
    for k, why in sorted(EXCLUDE.items()):
        print("EXCLUDED  %s" % k)
        print("          %s" % why)
    if EXCLUDE:
        print("")
    print("BASELINE  (inc 2/2, 250x50 um, offset 0, mean, fill on, eps 0.35, lines 6-14)")
    sc = score(p0, base_meas, window_of("6-14|0.350"))
    show("baseline", p0, sc)
    if len(sys.argv) > 1 and sys.argv[1] == "baseline":
        return

    best = dict(p0)
    bestsc = sc

    # ---- stage 1: the shared region, width and depth ----------------------
    print("\nSTAGE 1  region size (shared by both scan patterns)")
    for w, dz in itertools.product(WIDTHS, DEPTHS):
        p = dict(best, width=w, depth=dz)
        s = score(p, base_meas, window_of("6-14|0.350"))
        show("width %5.0f  depth %5.0f%s" % (w, dz,
             "  <- semicircle" if abs(dz - w / 2.0) < 1e-6 else ""), p, s)
        if better(s, bestsc):
            best, bestsc = p, s
    print("  -> best so far: width %.0f depth %.0f" % (best["width"], best["depth"]))

    # ---- stage 2: inc_front and offset, per scan pattern ------------------
    print("\nSTAGE 2  inc_front and offset, bidirectional")
    for inc, off in itertools.product([1, 2, 3, 4], [0.0, 50.0, 100.0, 150.0, 200.0]):
        p = dict(best, inc_b=inc, off_b=off)
        s = score(p, base_meas, window_of("6-14|0.350"))
        show("bidi inc %d offset %4.0f" % (inc, off), p, s)
        if better(s, bestsc):
            best, bestsc = p, s
    print("\nSTAGE 2  inc_front and offset, unidirectional")
    for inc, off in itertools.product([1, 2, 3, 4], [0.0, 50.0, 100.0, 150.0, 200.0]):
        p = dict(best, inc_u=inc, off_u=off)
        s = score(p, base_meas, window_of("6-14|0.350"))
        show("uni  inc %d offset %4.0f" % (inc, off), p, s)
        if better(s, bestsc):
            best, bestsc = p, s

    # ---- stage 3: statistic and the edge fill ----------------------------
    print("\nSTAGE 3  statistic and edge fill")
    for st, fl in itertools.product(["mean", "median"], [True, False]):
        p = dict(best, stat=st, fill=fl)
        s = score(p, base_meas, window_of("6-14|0.350"))
        show("stat %-6s fill %s" % (st, fl), p, s)
        if better(s, bestsc):
            best, bestsc = p, s

    # ---- stage 4: the measured side, emissivity and line window ----------
    print("\nSTAGE 4  emissivity and line window (measured side)")
    bestkey = "6-14|0.350"
    for key in sorted(grid):
        s = score(best, grid[key], window_of(key))
        if better(s, bestsc):
            bestsc, bestkey = s, key
    for key in sorted(grid):
        s = score(best, grid[key], window_of(key))
        if usable(s) and (s["rms"] < 1.25 * bestsc["rms"]):
            show(key, best, s)
    print("  -> best measured setting: %s" % bestkey)

    # ---- refine the region once more under the new emissivity ------------
    print("")
    print("STAGE 5  polish: region, offsets and statistic, cycled to a fixed point")
    # Not one more pass over the region. The stages are greedy and the groups
    # interact: stage 2 fixed a 50 um bidirectional offset, and with that held a
    # 500 um region scored worse than a 400 um one - while at zero offset it beat
    # anything the staged path could reach. Re-checking only the region leaves
    # that optimum unreachable, so cycle every group until none of them moves.
    meas = grid[bestkey]
    win = window_of(bestkey)
    bestsc = score(best, meas, win)
    for sweep in range(1, 7):
        moved = False
        for w, dz in itertools.product(WIDTHS, DEPTHS):
            p = dict(best, width=w, depth=dz)
            sc2 = score(p, meas, win)
            if better(sc2, bestsc):
                best, bestsc, moved = p, sc2, True
                show("  region %5.0f x %4.0f" % (w, dz), p, sc2)
        for which in ("b", "u"):
            for inc, off in itertools.product([1, 2, 3, 4],
                                              [0.0, 50.0, 100.0, 150.0, 200.0]):
                p = dict(best, **{"inc_" + which: inc, "off_" + which: off})
                sc2 = score(p, meas, win)
                if better(sc2, bestsc):
                    best, bestsc, moved = p, sc2, True
                    show("  %s inc %d offset %4.0f"
                         % ("bidi" if which == "b" else "uni ", inc, off),
                         p, sc2)
        for st, fl in itertools.product(["mean", "median"], [True, False]):
            p = dict(best, stat=st, fill=fl)
            sc2 = score(p, meas, win)
            if better(sc2, bestsc):
                best, bestsc, moved = p, sc2, True
                show("  stat %-6s fill %s" % (st, fl), p, sc2)
        if not moved:
            print("  sweep %d changed nothing - fixed point" % sweep)
            break
        print("  sweep %d done, rms %.1f" % (sweep, bestsc["rms"]), flush=True)

    # ---- stage 6: the aspect-matched family, depth = width / 2 -----------
    # Reported in its own right rather than only as four points inside stage 5,
    # because "the same width and depth" is a constraint on the shape and the
    # question is what it costs to hold it.
    print("")
    print("STAGE 6  semicircular cross-section, depth = width / 2")
    semi, semisc = None, None
    for w in sorted(set(WIDTHS + [150.0, 200.0, 800.0, 1100.0])):
        dz = w / 2.0
        p = dict(best, width=w, depth=dz)
        s = score(p, meas, win)
        show("width %5.0f  depth %5.0f" % (w, dz), p, s)
        if better(s, semisc):
            semi, semisc = p, s
    if usable(semisc):
        print("  -> best semicircle: %.0f um wide x %.0f um deep, rms %.1f"
              % (semi["width"], semi["depth"], semisc["rms"]))
        if better(semisc, bestsc):
            best, bestsc = semi, semisc
            print("     and it is the best rule overall")
        else:
            print("     the free shape is better by %.1f K rms"
                  % (semisc["rms"] - bestsc["rms"]))

    print("\n" + "=" * 100)
    print("BEST RULE")
    print("  inc_front  bidi %d   uni %d" % (best["inc_b"], best["inc_u"]))
    print("  offset     bidi %.0f um   uni %.0f um" % (best["off_b"], best["off_u"]))
    print("  region     %.0f um wide x %.0f um deep,  %s,  edge fill %s"
          % (best["width"], best["depth"], best["stat"], best["fill"]))
    print("  measured   %s  (line window | emissivity)" % bestkey)
    show("score", best, bestsc)
    print("\n%d evaluations cached, %.1f min elapsed" % (len(_cache), (time.time()-t0)/60))
    json.dump({"best": best, "measured_key": bestkey, "score": bestsc,
               "semicircle": semi, "semicircle_score": semisc},
              io.open(os.path.join(lpbf_paths.ANALYSIS_DIR, "best_rule.json"), "w",
                      encoding="utf-8"), indent=1)


if __name__ == "__main__":
    main()
