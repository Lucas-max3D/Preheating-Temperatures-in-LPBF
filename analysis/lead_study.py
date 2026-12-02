"""The read-out lead: what it is, what it is worth, and what a common one would cost.

    python lead_study.py            all four parts
    python lead_study.py gradient   only the measured-against-simulated gradient
    python lead_study.py options    only the table of conventions
    python lead_study.py hrt        only the HRT fits

The question
------------
The camera reads its 9x9 window dn frames before the laser arrives, dn being a whole
number of frames in each preset's own clock - 2175 Hz on LT, 1209 Hz on HT - so the lead
is a different physical time in every condition:

    LT 500 mm/s   dn=3   1.379 ms    690 um ahead
    LT 700 mm/s   dn=2   0.920 ms    644 um
    HT uni        dn=2   1.654 ms    827 um (500) / 1158 um (700)
    HT bidi       dn=1   0.827 ms    414 um (500) /  579 um (700)

A factor of two in time, and it lines up with scan speed, which is also what sets the
HRT. The simulated region, placed 0-50 um ahead of the laser and read at the increment,
is reached 0.27-0.48 ms after its own reading, so the two sides share a footprint but not
a clock - Section 2.3.1 of the paper says so and leaves it absorbed in the fitted
placement. This script measures what that is worth and what the alternatives cost.

Inputs
------
analysis/sim_points_timed.csv    the simulated region at ANY lead (export_sim_endmodes.py
                                 timed): the camera's own geometry, centred on the position
                                 the laser is about to reach, evaluated at the increments
                                 m-12 ... m+1 with the region fixed in space
analysis/sim_points_paper.csv    the published simulated side (rows with rule == 1)
analysis/lead_measured.json      the measured dT/dlead, paired point by point out of the
                                 box cache (preheat_lead.py)
analysis/measured_grid_w9.json   the measured case means the paper compares against
figures/readings_w9.csv          the 4350 readings of Figure 15a, each with the preset it
                                 came from, hence its own lead
figures/readings_lt_w9.csv       the same positions from LT alone, with the saturation flag

The two reading tables come out of the viewer, which owns the calibration and the
hand-over. They were written from its console, so that nothing about the measured side is
reimplemented here:

    state.expW = 9; await loadConditions(); state.cuts = {};
    state.all = await loadAllResults();
    // then, per PAPER.ppc x scan x PAPER.zones, with cfg = figCfg():
    //   combined: seriesOf(ppc, scan, zone, cfg, false)      -> readings_w9.csv
    //   LT only : samplePoints(dd.LT, state.cals.LT, zone, cfg.em, cfg.thr,
    //                          sampleExtent([dd.LT, dd.HT], zone))  -> readings_lt_w9.csv
    // POSTed to /api/savedata as {name, ext:"csv", text}

Check every rebuild against this: the central-half mean of readings_w9.csv reproduces
measured_grid_w9.json to 0.00 K, and the HRT fit over all of its readings reproduces the
paper's a = 1124, b = 0.210, c = 0.044 ms, R2 = 0.68, 59 K.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..")))
import lpbf_paths

import csv
import json
import os
import sys

import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
A = lpbf_paths.ANALYSIS_DIR
FIG = os.path.join(lpbf_paths.HERE, "data", "figures")

MS = {"LT": 1000.0 / 2175.0, "HT": 1000.0 / 1209.0}
DN = {("LT", "uni", 500): 3, ("LT", "uni", 700): 2,
      ("LT", "bidi", 500): 3, ("LT", "bidi", 700): 2,
      ("HT", "uni", 500): 2, ("HT", "uni", 700): 2,
      ("HT", "bidi", 500): 1, ("HT", "bidi", 700): 1}
PPC = {1: (128, 500), 2: (152, 500), 3: (152, 700),
       4: (180, 500), 5: (180, 700), 6: (213, 700)}
PPC_OF = {(128, 500): 1, (152, 500): 2, (152, 700): 3,
          (180, 500): 4, (180, 700): 5, (213, 700): 6}
ZL = {0: 6.0, 1: 4.0, 2: 2.0}
HATCH, VJ = 0.05, 1000.0
TARGET = 3 * MS["LT"]      # 1.379 ms: the longest lead the LT data already uses
MIN_PAIR = 0.75            # a shifted zone counts only if this share of its points paired
STEP_MAX = 2.0             # ms; a longer step between output increments crossed a pause


def lead_of(src, scan, V):
    if src in MS:
        return DN[(src, scan, V)] * MS[src]
    return 0.5 * (DN[("LT", scan, V)] * MS["LT"] + DN[("HT", scan, V)] * MS["HT"])


def hrt_of(scan, L, V, dL):
    if scan == "bidi":
        return (2.0 * dL / V + HATCH / VJ) * 1000.0
    return (L / V + float(np.hypot(HATCH, L)) / VJ) * 1000.0


def load_readings(name, lt_only):
    out = {}
    with open(os.path.join(FIG, name), newline="") as fh:
        for r in csv.DictReader(fh):
            V = int(float(r["V"]))
            L = float(r["L_mm"])
            src = "LT" if lt_only else r["src"]
            out.setdefault("%s|%s|%g" % (r["ppc"], r["scan"], L), []).append(
                {"T": float(r["T_C"]), "src": src, "f": float(r["dL_mm"]) / L,
                 "dL": float(r["dL_mm"]), "hrt": float(r["hrt_ms"]),
                 "lead": lead_of(src, r["scan"], V), "sat": r.get("sat") == "1",
                 "V": V, "scan": r["scan"], "L": L})
    return out


pub = load_readings("readings_w9.csv", False)
lt = load_readings("readings_lt_w9.csv", True)
meas = json.load(open(os.path.join(A, "measured_grid_w9.json")))["6-14|0.350"]
CASES = sorted(meas)

# ----------------------------------------------------------- the measured gradient
lm = json.load(open(os.path.join(A, "lead_measured.json")))
grad, curve = {}, []
for m, v in lm["masters"].items():
    if v["config"] != "LT":
        continue                       # HT cannot be shifted at 9 px: see preheat_lead
    scan = "bidi" if "bidi" in m else "uni"
    toks = m.replace("_", " ").split()
    P = int([t for t in toks if t.endswith("W")][0][:-1])
    V = int([t for t in toks if t.endswith("mms")][0][:-3])
    n = PPC_OF[(152 if P == 150 else P, V)]
    for zi, z in v["zones"].items():
        q, qa = z.get("shift+1"), z.get("shift-1")
        if not q or z["points"] < 8 or q["paired_points"] < MIN_PAIR * z["points"]:
            continue
        grad["%d|%s|%g" % (n, scan, ZL[int(zi)])] = {
            "per_ms": q["per_ms_median"], "n": q["paired_points"],
            "lead_a": v["dn"] * v["frame_ms"], "lead_b": (v["dn"] + 1) * v["frame_ms"]}
        if qa and qa["paired_points"] >= MIN_PAIR * z["points"]:
            curve.append((ZL[int(zi)], qa["per_ms_median"], q["per_ms_median"]))
bylen = {L: float(np.mean([v["per_ms"] for k, v in grad.items()
                           if float(k.split("|")[2]) == L])) for L in (6.0, 4.0, 2.0)}


def gradient(case):
    """The measured gradient of this case, or the mean of its vector length.

    The gradient varies by a factor of five with vector length and by much less within
    one, so a case without reach of its own borrows from its length and not from its
    neighbours in power.
    """
    g = grad.get(case)
    return g["per_ms"] if g else bylen[float(case.split("|")[2])]


# ----------------------------------------------------------------- simulated side
ser, pos = {}, {}
with open(os.path.join(A, "sim_points_timed.csv"), newline="") as fh:
    for r in csv.DictReader(fh):
        if not (6 <= int(r["line"]) <= 14):
            continue
        case = "%s|%s|%g" % (r["ppc"], r["scan"], float(r["L_mm"]))
        ser.setdefault(case, {}).setdefault(int(r["m"]), []).append(
            (float(r["t_rel_ms"]), float(r["T_C"])))
        pos[(case, int(r["m"]))] = float(r["d_mm"])


def sim_at(case, lead):
    """The simulated region's mean over the central half, read `lead` before arrival."""
    L = float(case.split("|")[2])
    v = []
    for m in ser.get(case, {}):
        if not (0.25 * L <= pos[(case, m)] <= 0.75 * L):
            continue
        p = sorted(ser[case][m])
        t = np.array([q[0] for q in p])
        T = np.array([q[1] for q in p])
        if len(t) < 2 or -lead < t.min() or -lead > t.max():
            continue
        j = min(max(int(np.searchsorted(t, -lead)), 1), len(t) - 1)
        if t[j] - t[j - 1] > STEP_MAX:
            continue
        v.append(float(np.interp(-lead, t[j - 1:j + 1], T[j - 1:j + 1])))
    return float(np.mean(v)) if v else None


rr = {}
with open(os.path.join(A, "sim_points_paper.csv"), newline="") as fh:
    for r in csv.DictReader(fh):
        if r["rule"] != "1":           # the file holds the whole offset x inc grid
            continue
        L, d = float(r["L_mm"]), float(r["d_mm"])
        if not (6 <= int(r["line"]) <= 14) or not (0.25 * L <= d <= 0.75 * L):
            continue
        rr.setdefault("%s|%s|%g" % (r["ppc"], r["scan"], L), []).append(float(r["T_C"]))
sim_pub = {k: float(np.mean(v)) for k, v in rr.items()}


def case_mean(reads, drop_sat=False, move_to=None, move_lt_only=False):
    out = {}
    for c, q in reads.items():
        cen = [r for r in q if 0.25 <= r["f"] <= 0.75 and not (drop_sat and r["sat"])]
        if not cen:
            continue
        g = gradient(c)
        out[c] = float(np.mean(
            [r["T"] + (g * (move_to - r["lead"])
                       if move_to and (r["src"] == "LT" or not move_lt_only) else 0.0)
             for r in cen]))
    return out


def score(sim, mm, tag):
    cs = [c for c in CASES if sim.get(c) is not None and mm.get(c) is not None]
    s = np.array([sim[c] for c in cs])
    m = np.array([mm[c] for c in cs])
    h = np.array([hrt_of(c.split("|")[1], float(c.split("|")[2]),
                         PPC[int(c.split("|")[0])][1], float(c.split("|")[2]) / 2.0)
                  for c in cs])
    d = s - m
    byL = {L: float(np.mean([d[i] for i, c in enumerate(cs)
                             if float(c.split("|")[2]) == L])) for L in (6.0, 4.0, 2.0)}
    print("  %-52s rms %6.1f  bias %+7.1f  r %5.3f  slope %5.2f  r_hrt %+6.3f / %+6.3f"
          "  spread %+6.1f  n %2d"
          % (tag, float(np.sqrt((d ** 2).mean())), d.mean(),
             np.corrcoef(m, s)[0, 1], np.polyfit(m, s, 1)[0],
             np.corrcoef(h, s)[0, 1], np.corrcoef(h, m)[0, 1],
             byL[2.0] - byL[6.0], len(cs)))
    return {"tag": tag, "rms": float(np.sqrt((d ** 2).mean())), "bias": float(d.mean()),
            "r": float(np.corrcoef(m, s)[0, 1]),
            "slope": float(np.polyfit(m, s, 1)[0]),
            "r_hrt": float(np.corrcoef(h, s)[0, 1]),
            "r_meas": float(np.corrcoef(h, m)[0, 1]),
            "spread": byL[2.0] - byL[6.0], "n": len(cs)}


def model(x, a, b, c):
    return a * np.power(x, -b) * np.exp(-c / x)


def hrtfit(reads, tag, move_to=None, drop_sat=False, shift_axis=True,
           move_lt_only=False):
    xs, ys = [], []
    for c, q in reads.items():
        g = gradient(c)
        for r in q:
            if drop_sat and r["sat"]:
                continue
            # move_lt_only: the LT readings go to the common lead, the HT readings stay
            # where their calibration range pins them, so the two must not share one x
            mv = bool(move_to) and (r["src"] == "LT" or not move_lt_only)
            used = move_to if mv else r["lead"]
            x = r["hrt"] - (used if shift_axis else 0.0)
            if x <= 0.02:
                continue
            xs.append(x)
            ys.append(r["T"] + (g * (move_to - r["lead"]) if mv else 0.0))
    x, y = np.array(xs), np.array(ys)
    p, _ = curve_fit(model, x, y, p0=(1124.0, 0.21, 0.044), maxfev=400000)
    res = y - model(x, *p)
    r2 = 1.0 - (res ** 2).sum() / ((y - y.mean()) ** 2).sum()
    print("  %-52s a %7.1f  b %6.3f  c %7.4f   R2 %5.3f  rms %4.1f K  n %d"
          % (tag, p[0], p[1], p[2], r2, float(np.sqrt((res ** 2).mean())), len(y)))
    return {"tag": tag, "a": p[0], "b": p[1], "c": p[2], "r2": r2,
            "rms": float(np.sqrt((res ** 2).mean())), "n": len(y)}


def part_inventory(out):
    print("=" * 142)
    print("1  WHAT EACH MEASURED CASE MEAN IS READ AT")
    print("")
    print("  case        readings central   mean lead    range     not LT     grid    check")
    mid = {}
    for c in CASES:
        cen = [r for r in pub.get(c, []) if 0.25 <= r["f"] <= 0.75]
        if not cen:
            continue
        lead = np.array([r["lead"] for r in cen])
        mid[c] = {"lead": float(lead.mean()), "n": len(cen),
                  "ht": float(np.mean([r["src"] != "LT" for r in cen])),
                  "T": float(np.mean([r["T"] for r in cen]))}
        print("  %-11s %5d   %5d   %7.3f  %4.2f-%.2f  %5.1f %%  %7.2f  %+5.2f"
              % (c, len(pub[c]), len(cen), lead.mean(), lead.min(), lead.max(),
                 100 * mid[c]["ht"], meas[c], mid[c]["T"] - meas[c]))
    dd = np.array([mid[c]["T"] - meas[c] for c in mid])
    print("  the central-half mean of the exported readings reproduces the grid to "
          "%.2f K rms" % np.sqrt((dd ** 2).mean()))
    la = np.array([mid[c]["lead"] for c in mid])
    print("  per-case lead %.3f-%.3f ms, sd %.3f; correlation with the measured mean "
          "r = %+.3f" % (la.min(), la.max(), la.std(),
                         np.corrcoef(la, [meas[c] for c in mid])[0, 1]))
    allp = np.array([r["lead"] for q in pub.values() for r in q])
    for tag, a in (("as published", allp),
                   ("LT moved to 3 frames",
                    np.array([TARGET if r["src"] == "LT" else r["lead"]
                              for q in pub.values() for r in q]))):
        u, cc = np.unique(np.round(a, 3), return_counts=True)
        print("  %-22s %s   sd %.3f"
              % (tag, "  ".join("%.3f:%.1f%%" % (x, 100.0 * n / len(a))
                                for x, n in zip(u, cc)), a.std()))
    out["inventory"] = mid


def part_gradient(out):
    print("")
    print("=" * 142)
    print("2  dT/dlead: MEASURED AGAINST SIMULATED, EACH OVER THAT CASE'S OWN INTERVAL")
    print("")
    print("  case        interval ms  measured   n    simulated  ratio")
    rows = []
    for c in CASES:
        g = grad.get(c)
        if not g or c not in ser:
            continue
        a, b = g["lead_a"], g["lead_b"]
        sa, sb = sim_at(c, a), sim_at(c, b)
        if sa is None or sb is None:
            continue
        gs = (sb - sa) / (b - a)
        rows.append((c, g["per_ms"], gs, g["n"]))
        print("  %-11s %4.2f-%4.2f   %+8.1f %4d    %+8.1f  %5.2f"
              % (c, a, b, g["per_ms"], g["n"], gs, gs / g["per_ms"]))
    gm = np.array([r[1] for r in rows])
    gs = np.array([r[2] for r in rows])
    print("")
    print("  %d cases.  measured %+5.1f K/ms, simulated %+5.1f, ratio of means %.2f, "
          "r %.3f, median ratio %.2f"
          % (len(rows), gm.mean(), gs.mean(), gs.mean() / gm.mean(),
             np.corrcoef(gm, gs)[0, 1], np.median(gs / gm)))
    for L in (6.0, 4.0, 2.0):
        k = [i for i, r in enumerate(rows) if float(r[0].split("|")[2]) == L]
        print("    %g mm: measured %+5.1f  simulated %+5.1f  ratio %.2f  (%d)"
              % (L, gm[k].mean(), gs[k].mean(), gs[k].mean() / gm[k].mean(), len(k)))
    print("")
    print("  the shape of the curve: the measured gradient over dn-1 -> dn against "
          "dn -> dn+1")
    for L in (6.0, 4.0, 2.0):
        q = [(x, y) for l, x, y in curve if l == L]
        if q:
            neg = sum(1 for x, _ in q if x < 0)
            print("    %g mm: %+6.1f K/ms earlier, %+6.1f later; the earlier one is "
                  "negative in %d of %d runs"
                  % (L, np.mean([x for x, _ in q]), np.mean([y for _, y in q]),
                     neg, len(q)))
    print("    a negative gradient over dn-1 -> dn means the frame after dn is already "
          "warming: dn sits at the knee, so the lead can only be made LONGER.")
    out["gradient"] = [{"case": r[0], "measured": r[1], "simulated": r[2], "n": r[3]}
                       for r in rows]


def part_options(out):
    print("")
    print("=" * 142)
    print("3  THE CASE-WISE COMPARISON UNDER EACH CONVENTION")
    print("")
    sim_t = {c: sim_at(c, TARGET) for c in CASES}
    o = []
    o.append(score(sim_pub, meas, "1  as published"))
    o.append(score(sim_pub, case_mean(pub, move_to=TARGET, move_lt_only=True),
                   "2  LT readings moved to 1.379 ms, HT left"))
    o.append(score(sim_pub, case_mean(pub, move_to=TARGET),
                   "3  every reading moved to 1.379 ms"))
    o.append(score(sim_pub, case_mean(lt), "4  LT only, at its own two leads"))
    o.append(score(sim_pub, case_mean(lt, move_to=TARGET),
                   "5  LT only, moved to 1.379 ms"))
    o.append(score(sim_pub, case_mean(lt, drop_sat=True, move_to=TARGET),
                   "6  LT only, saturated dropped, 1.379 ms"))
    o.append(score(sim_t, meas, "7  simulation at 1.379 ms, measurement published"))
    o.append(score(sim_t, case_mean(pub, move_to=TARGET), "8  both at 1.379 ms"))
    o.append(score(sim_t, case_mean(lt, move_to=TARGET),
                   "9  both at 1.379 ms, LT only"))
    out["options"] = o


def part_hrt(out):
    print("")
    print("=" * 142)
    print("4  THE HRT RELATION   T(x) = a x^-b exp(-c/x)")
    print("")
    f = [hrtfit(pub, "published, x = HRT (Figure 15b)", shift_axis=False),
         hrtfit(pub, "published, x = HRT - its own lead"),
         hrtfit(pub, "every reading at 1.379 ms, x = HRT - 1.379", move_to=TARGET),
         hrtfit(lt, "LT only at 1.379 ms, x = HRT - 1.379", move_to=TARGET),
         hrtfit(lt, "LT only at 1.379, saturated dropped", move_to=TARGET,
                drop_sat=True)]
    print("")
    print("  readings whose lead exceeds their own HRT - read before the neighbouring")
    print("  track was laid, so they cannot carry that HRT at all:")
    for tag, reads, mv in (("published", pub, None), ("all at 1.379 ms", pub, TARGET),
                           ("LT only at 1.379 ms", lt, TARGET)):
        nb = sum(1 for q in reads.values() for r in q if r["scan"] == "bidi")
        bad = [r for q in reads.values() for r in q
               if r["scan"] == "bidi" and r["hrt"] - (mv or r["lead"]) <= 0]
        print("    %-20s %3d of %4d bidirectional readings (%4.1f %%), %d of them in "
              "the central half"
              % (tag, len(bad), nb, 100.0 * len(bad) / nb,
                 sum(1 for r in bad if 0.25 <= r["f"] <= 0.75)))
    out["hrt"] = f


def main():
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    out = {}
    if what in ("all", "inventory"):
        part_inventory(out)
    if what in ("all", "gradient"):
        part_gradient(out)
    if what in ("all", "options"):
        part_options(out)
    if what in ("all", "hrt"):
        part_hrt(out)
    dst = os.path.join(A, "lead_study.json")
    with open(dst, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
    print("")
    print("wrote %s" % dst)


if __name__ == "__main__":
    main()
