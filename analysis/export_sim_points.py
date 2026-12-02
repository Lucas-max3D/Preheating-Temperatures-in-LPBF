"""Export every simulated pre-heat point at the fitted reading rule, for the paper.

    python export_sim_points.py

Writes analysis/sim_points_bestrule.csv: one row per extracted increment of every
usable FlirSimulation run, all 19 lines, with the run it came from. The reading
rule is read from analysis/best_rule.json (the same one `load optimum` uses), so
nothing here is chosen independently of optimise.py. Needs the local simulation
cache, like optimise.py does. About a minute with a warm cache.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..")))
import lpbf_paths

import csv
import io
import json
import os

import optimise   # reuses its run matching (power within 3 W, speed-consistent deck first)
import simset

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(lpbf_paths.ANALYSIS_DIR, "sim_points_bestrule.csv")


def main():
    rule = json.load(io.open(os.path.join(lpbf_paths.ANALYSIS_DIR, "best_rule.json"),
                             encoding="utf-8"))["best"]
    rows = 0
    with io.open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["ppc", "P", "V", "scan", "L_mm", "run", "line", "d_mm",
                    "T_C", "Tmax_C", "cold_frac", "fill_frac", "t_s"])
        for n, (P, V) in optimise.PPC.items():
            for scan in ("uni", "bidi"):
                for L, size in optimise.ZONES.items():
                    run = optimise.companion(P, V, scan, size)
                    if not run or not run["ready"]:
                        print("no usable run: PPC %d %s %g mm" % (n, scan, L))
                        continue
                    inc = rule["inc_b"] if scan == "bidi" else rule["inc_u"]
                    off = rule["off_b"] if scan == "bidi" else rule["off_u"]
                    sz, cond = simset.parts_of(run["key"])
                    r = simset.preheat(sz, cond, inc, rule["width"], off,
                                       rule["depth"], rule["stat"],
                                       fill_300=rule["fill"])
                    for q in r["points"]:
                        w.writerow([n, P, V, scan, L, run["key"], q["line"],
                                    q["d_mm"], q["T"], q["Tmax"], q["cold_frac"],
                                    q["fill_frac"], q["t"]])
                        rows += 1
                    print("PPC %d %-4s %g mm  %-45s %4d points"
                          % (n, scan, L, run["key"], len(r["points"])))
    print("\n%d rows -> %s" % (rows, OUT))


if __name__ == "__main__":
    main()
