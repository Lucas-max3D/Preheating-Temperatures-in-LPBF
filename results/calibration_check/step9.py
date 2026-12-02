"""Where the paper's own readings sit on the calibration, and the HT table's kink."""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..", "..")))
import lpbf_paths
import csv
import os

import numpy as np

import common as c

BUNDLE = _os.path.join(lpbf_paths.HERE, "results", "figures_15",
                       "readings_published.csv")
EM = 0.350
VERIFIED = {"LT": (965, 15133), "HT": (2589, 7852)}    # what an export actually covers

rows = list(csv.DictReader(open(BUNDLE)))
print("%d readings in readings_published.csv" % len(rows))
for cfg in ("LT", "HT"):
    cs, cur = c.em_curve(cfg, EM, decimated=False)
    k = np.r_[True, np.diff(cur) > 0]
    cu, tu = cs[k], cur[k]
    T = np.array([float(r["T_C_published"]) for r in rows if r["src"] == cfg])
    cnt = np.interp(T, tu, cu, left=np.nan, right=np.nan)
    cal = c.calibration(cfg)
    lo, hi = VERIFIED[cfg]
    print("\n%s: %d readings  T %.1f..%.1f C  ->  counts %.0f..%.0f"
          % (cfg, T.size, T.min(), T.max(), np.nanmin(cnt), np.nanmax(cnt)))
    print("   calibrated window %.0f..%.0f ; verified against a FLIR export %d..%d"
          % (cal["lo"], cal["hi"], lo, hi))
    inside = (cnt >= lo) & (cnt <= hi)
    print("   inside the verified range: %d of %d (%.2f %%)"
          % (inside.sum(), T.size, 100.0 * inside.mean()))
    for p in (50, 90, 99, 100):
        print("     p%-3d count %.0f  (T %.1f C)"
              % (p, np.percentile(cnt, p), np.percentile(T, p)))

# the HT table's slope: is it smooth?
print("\nslope of the table, K per 100 counts, and where it jumps:")
for cfg in ("LT", "HT"):
    a = c.raw(cfg)
    cal = c.calibration(cfg)
    lo, hi = cal["lo_i"], cal["hi_i"]
    cnt = a[lo:hi + 1, 0]
    col = a[lo:hi + 1, c.CALIB_EM.index(0.4) + 1]
    g = np.gradient(col, cnt) * 100.0
    j = np.abs(np.diff(g))
    i = int(np.argmax(j))
    print("  %s: slope %.3f..%.3f ; largest single-step change %.3f at count %.0f "
          "(%.1f C), slope %.3f -> %.3f"
          % (cfg, g.min(), g.max(), j[i], cnt[i], col[i], g[i], g[i + 1]))
    big = np.flatnonzero(j > 5 * np.median(j))
    print("     %d steps above 5x the median step; counts %s"
          % (big.size, np.unique(np.round(cnt[big] / 100) * 100)[:12]))
