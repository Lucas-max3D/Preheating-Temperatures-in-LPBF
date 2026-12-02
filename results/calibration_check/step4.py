"""Is each table column internally consistent with Wien's law?

For a narrow-band pyrometer the emissivity enters as 1/T = 1/T_bb - (lam/c2) ln(eps) at
fixed counts, so across the columns 1/T must be a straight line in ln(eps) and its slope
must correspond to a sensible effective wavelength. A column built by a different route
shows up as a residual off that line.
"""
import numpy as np, common as c

C2 = 14387.77                                   # um K, second radiation constant

for cfg in ("LT", "HT"):
    a = c.raw(cfg)
    cal = c.calibration(cfg)
    lo, hi = cal["lo_i"], cal["hi_i"]
    cnt = a[lo:hi + 1, 0]
    ems = np.array(cal["em"])
    cols = np.array([a[lo:hi + 1, c.CALIB_EM.index(e) + 1] for e in ems]) + 273.15
    y = 1.0 / cols                              # (nem, ncount)
    x = np.log(ems)
    # least squares per count over all columns
    X = np.vstack([np.ones_like(x), x]).T
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    fit = X @ beta
    resT = 1.0 / fit - cols                      # K, fitted minus table
    lam = -beta[1] * C2
    print("\n=== %s   counts %.0f..%.0f  (%d rows)  columns %s"
          % (cfg, cnt[0], cnt[-1], len(cnt), list(ems)))
    print("  implied effective wavelength from the eps dependence: "
          "%.3f..%.3f um (median %.3f)" % (lam.min(), lam.max(), np.median(lam)))
    print("  per-column departure from the Wien line (K):")
    for i, e in enumerate(ems):
        r = resT[i]
        print("     eps %.1f : mean %+8.3f  rms %7.3f  max|.| %8.3f"
              % (e, r.mean(), (r ** 2).mean() ** 0.5, np.abs(r).max()))
    # drop one column at a time, predict it from the rest
    print("  hold-one-out: predict a column from the others on the Wien line (K):")
    for i, e in enumerate(ems):
        k = [j for j in range(len(ems)) if j != i]
        Xk = np.vstack([np.ones(len(k)), x[k]]).T
        bk, *_ = np.linalg.lstsq(Xk, y[k], rcond=None)
        pred = 1.0 / (bk[0] + bk[1] * x[i])
        d = pred - cols[i]
        print("     eps %.1f : mean %+8.3f  rms %7.3f  max|.| %8.3f"
              % (e, d.mean(), (d ** 2).mean() ** 0.5, np.abs(d).max()))
