"""Export simulated pre-heat points at the paper's region, for the manuscript.

    python export_sim_paper.py                     the region of rule_paper.json
    python export_sim_paper.py best_rule_matched.json
    python export_sim_paper.py --active            leave out not-yet-activated nodes
                                                   -> sim_points_paper_active.csv

Writes analysis/sim_points_paper.csv: every extracted increment of every run in
the matrix (all 36 since 2026-11-10), all 19 lines, for each placement of the
region on the same small grid as before (inc_front 1-2, offset 0-200 um), at
the region size of the rule file - width, depth and length along the scan
(rule_paper.json: the camera's 9 px box, 378 x 377.5 um, semicircle 189 um
deep). The size is not varied; only the placement, so it can be checked
outside the viewer that the rule's placement is the best one at lines 6-14 and
emissivity 0.350.

The `rule` column is 1 on the rows of the rule file's own placement. Runs in
optimise.EXCLUDE are skipped. A few minutes with a warm cache.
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
import sys

import optimise   # run matching (power within 3 W, speed-consistent deck first)
import simset

HERE = os.path.dirname(os.path.abspath(__file__))
INCS = [1, 2]
OFFS = [0.0, 50.0, 100.0, 150.0, 200.0]


def main():
    args = [a for a in sys.argv[1:] if a != "--active"]
    active = "--active" in sys.argv[1:]
    name = args[0] if args else "rule_paper.json"
    rule = json.load(io.open(os.path.join(lpbf_paths.ANALYSIS_DIR, name), encoding="utf-8"))["best"]
    width, depth, length = rule["width"], rule["depth"], rule.get("length")
    out = os.path.join(lpbf_paths.ANALYSIS_DIR, "sim_points_paper%s.csv" % ("_active" if active else ""))
    rows = 0
    with io.open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["ppc", "P", "V", "scan", "L_mm", "run", "inc_front", "offset_um",
                    "width_um", "depth_um", "length_um", "line", "d_mm", "T_C", "Tmax_C",
                    "cold_frac", "fill_frac", "t_s", "rule"])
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
                    rinc = rule["inc_b"] if scan == "bidi" else rule["inc_u"]
                    roff = rule["off_b"] if scan == "bidi" else rule["off_u"]
                    for inc in INCS:
                        for off in OFFS:
                            r = simset.preheat(sz, cond, inc, width, off, depth,
                                               rule.get("stat", "mean"),
                                               fill_300=rule.get("fill", True),
                                               length_um=length,
                                               active_only=active)
                            flag = int(inc == rinc and off == roff)
                            for q in r["points"]:
                                w.writerow([n, P, V, scan, L, run["key"], inc, off,
                                            width, depth, length, q["line"], q["d_mm"],
                                            q["T"], q["Tmax"], q["cold_frac"],
                                            q["fill_frac"], q["t"], flag])
                                rows += 1
                    print("PPC %d %-4s %g mm  %s" % (n, scan, L, run["key"]))
    print("\n%d rows -> %s" % (rows, out))


if __name__ == "__main__":
    main()
