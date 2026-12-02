"""Where along a bidirectional vector does a longer lead read hotter, and where colder?

    python lead_profile.py            writes analysis/lead_profile.json

Near a turnaround the window sits on material the laser passed microseconds ago on the
neighbouring track, and the heat of that pass is still arriving: the temperature there is
RISING at the moment of reading, so reading earlier reads COLDER. Further along the
vector the last pass is milliseconds old and the material is cooling, so reading earlier
reads HOTTER. The sign of dT/dlead therefore flips somewhere along the vector, and where
it flips is what decides whether one lead can serve a whole vector - it is the reason HT
bidirectional has to keep dn = 1, and the reason a lead tilts a profile rather than
offsetting it.

Same paired reading as preheat_lead.py: the 9x9 box at the same place one frame earlier,
out of the box cache, the same layers in both, pooled on counts and converted at 0.350.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..")))
import lpbf_paths
import json
import os
import sys

import numpy as np

TRK = _os.path.join(lpbf_paths.HERE, "apps", "tracker")
sys.path.insert(0, TRK)
sys.argv = sys.argv[:1]

import app                                                    # noqa: E402
import preheat                                                # noqa: E402
import preheat_boxes as pb                                    # noqa: E402
import preheat_lead as pl                                     # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
HALF = 4
BINS = [(i / 10.0, (i + 1) / 10.0) for i in range(10)]
EDGES = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 4.5]
ZL = {0: 6.0, 1: 4.0, 2: 2.0}


def collect():
    out = {}
    masters = [m for m, _ in pb.masters_with_results() if os.path.exists(pb.cache_path(m))]
    for m in masters:
        d = pl.load_cache(m)
        cfg = d["meta"]["config"]
        if cfg != "LT" or "bidi" not in m:
            continue
        cal = app.calibration(cfg)
        ms = 1000.0 / pl.FPS[cfg]
        base, _ = pl.readings(d, HALF, 0, cal)
        plus, _ = pl.readings(d, HALF, 1, cal)
        fa = pl.frac_along(d, list(base))
        V = int([t for t in m.replace("_", " ").split() if t.endswith("mms")][0][:-3])
        for zi in range(3):
            lo_l, hi_l = zi * 19 + 6, zi * 19 + 14
            for i in base:
                if not (lo_l <= int(d["line"][i]) <= hi_l) or i not in plus:
                    continue
                ok = {l for l, (_, v) in base[i].items() if v >= preheat.GLOBAL_VALID} & \
                     {l for l, (_, v) in plus[i].items() if v >= preheat.GLOBAL_VALID}
                if not ok:
                    continue
                a = pl.pooled(base[i], ok, cfg)
                b = pl.pooled(plus[i], ok, cfg)
                f = fa.get(i, -1.0)
                if not a or not b or f < 0:
                    continue
                out.setdefault((ZL[zi], V), []).append(
                    (f, (b[1] - a[1]) / ms, f * ZL[zi]))
    return out


def main():
    out = collect()
    print("dT/dlead along a bidirectional vector, K per ms, LT masters, 9x9 box, "
          "lines 6-14")
    print("fraction of the vector from the turnaround -> median gradient (n)")
    print("")
    print("  %-14s" % "L mm / V" + "".join("%11s" % ("%.1f-%.1f" % b) for b in BINS))
    by_case = {}
    for key in sorted(out):
        v = out[key]
        row = "  %-14s" % ("%g mm %d" % key)
        cells = []
        for b in BINS:
            q = [g for f, g, _ in v if b[0] <= f < b[1]]
            cells.append({"f_lo": b[0], "f_hi": b[1], "n": len(q),
                          "median": float(np.median(q)) if len(q) >= 4 else None})
            row += "%11s" % ("%+.0f(%d)" % (np.median(q), len(q)) if len(q) >= 4 else "-")
        by_case["%g|%d" % key] = cells
        print(row)
    print("")
    print("the same against the distance from the turnaround, pooled over every bidi "
          "LT run")
    allv = [(dl, g) for v in out.values() for _, g, dl in v]
    prof = []
    print("  %-12s %8s %8s %6s" % ("mm from TA", "median", "mean", "n"))
    for a, b in zip(EDGES, EDGES[1:]):
        q = [g for dl, g in allv if a <= dl < b]
        if len(q) < 4:
            continue
        prof.append({"mm_lo": a, "mm_hi": b, "median": float(np.median(q)),
                     "mean": float(np.mean(q)), "n": len(q)})
        print("  %-12s %+8.1f %+8.1f %6d"
              % ("%.1f-%.1f" % (a, b), np.median(q), np.mean(q), len(q)))
    neg = [dl for dl, g in allv if g < 0]
    near = 100.0 * sum(1 for x in neg if x < 1.0) / max(len(neg), 1)
    print("")
    print("  gradient negative (a longer lead reads colder) at %d of %d points; "
          "%.0f %% of them lie within 1 mm of the turnaround"
          % (len(neg), len(allv), near))
    dst = os.path.join(lpbf_paths.ANALYSIS_DIR, "lead_profile.json")
    with open(dst, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"width_px": 2 * HALF + 1, "shift_frames": 1, "config": "LT",
                   "scan": "bidi", "line_window": [6, 14],
                   "unit": "K per ms of lead",
                   "by_case_fraction": by_case, "pooled_distance": prof,
                   "points": len(allv), "negative_points": len(neg),
                   "negative_within_1mm_pct": near}, fh, indent=1)
    print("")
    print("wrote %s" % dst)


if __name__ == "__main__":
    main()
