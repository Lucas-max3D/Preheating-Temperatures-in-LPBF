"""The table against FLIR's own chain, column by column, and at the paper's 0.350.

The band inverse L_obj -> T is pooled from every emissivity export of one recording,
using L_obj(eps) = 0.4 * L_radiance / eps (verified to 1e-4 in step5). That gives a
measured, model-free conversion over a wide radiance range, which the calibration CSV
columns are then checked against.
"""
import numpy as np, common as c

REC = {
 "HT": dict(cnt="311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_counts",
            rad="311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_radiance",
            e0=0.4, nf=8,
            T={0.1: "311_P10_bidi_213W_700mms_HT_L4__01_emmisivity_07_distance_temperature",
               0.3: "311_P10_bidi_213W_700mms_HT_L4__03_emmisivity_07_distance_temperature",
               0.4: "311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_temperature",
               0.5: "311_P10_bidi_213W_700mms_HT_L4__05_emmisivity_07_distance_temperature"}),
 "LT": dict(cnt="044_ P1_uni_180W_500mms_L4_404___03_emmisivity_07m_distance_counts",
            rad="044_ P1_uni_180W_500mms_L4_404___03_emmisivity_07m_distance_radiance",
            e0=0.3, nf=8,
            T={0.1: "044_ P1_uni_180W_500mms_L4_404___01_emmisivity_07m_distance_temperature",
               0.3: "044_ P1_uni_180W_500mms_L4_404___03_emmisivity_07m_distance",
               0.4: "044_ P1_uni_180W_500mms_L4_404___04_emmisivity_07m_distance_temperature",
               0.5: "044_ P1_uni_180W_500mms_L4_404___05_emmisivity_07m_distance"}),
}
EMS = np.round(np.arange(0.10, 0.6001, 0.0005), 4)
out = {}

for cfg, s in REC.items():
    fc, fr = c.frames(s["cnt"]), c.frames(s["rad"])
    ids = set(fc) & set(fr)
    for d in s["T"].values():
        ids &= set(c.frames(d))
    ids = sorted(ids)
    use = ids[len(ids) // 3:len(ids) // 3 + s["nf"]]
    C = np.concatenate([c.frame(fc[f])[1].ravel() for f in use])
    R = np.concatenate([c.frame(fr[f])[1].ravel() for f in use])
    Ts = {e: np.concatenate([c.frame(c.frames(d)[f])[1].ravel() for f in use])
          for e, d in s["T"].items()}
    e0 = s["e0"]
    # count -> apparent radiance (eps-free): A = e0 * L_rad
    oo = np.argsort(C)
    Cs = C[oo]
    keep = np.r_[True, np.diff(Cs) > 0]
    cnt_u, app_u = Cs[keep], (e0 * R[oo])[keep]
    # pooled band inverse: (L_obj, T) from every export
    L, T = [], []
    for e, t in Ts.items():
        L.append(e0 * R / e)
        T.append(t)
    L, T = np.concatenate(L), np.concatenate(T)
    oo = np.argsort(L)
    L, T = L[oo], T[oo]
    keep = np.r_[True, np.diff(L) > 0]
    L, T = L[keep], T[keep]
    print("\n=== %s   frames %s   %d distinct counts %.0f..%.0f" %
          (cfg, use[0], cnt_u.size, cnt_u[0], cnt_u[-1]))
    print("  band inverse pooled from %d emissivities: %d points, "
          "L %.4f..%.4f -> T %.1f..%.1f C"
          % (len(Ts), L.size, L[0], L[-1], T[0], T[-1]))

    def exact(counts, em):
        a = np.interp(counts, cnt_u, app_u, left=np.nan, right=np.nan)
        return np.interp(a / em, L, T, left=np.nan, right=np.nan)

    cal = c.calibration(cfg)
    a = c.raw(cfg)
    lo, hi = cal["lo_i"], cal["hi_i"]
    tc = a[lo:hi + 1, 0]
    # only where the measured chain reaches
    good = (tc >= cnt_u[0]) & (tc <= cnt_u[-1])
    tc = tc[good]
    print("  table rows inside the recorded count range: %d of %d (counts %.0f..%.0f)"
          % (tc.size, hi - lo + 1, tc.min(), tc.max()))
    print("  table column minus FLIR's own chain, over those counts (K):")
    for e in cal["em"]:
        col = a[lo:hi + 1, c.CALIB_EM.index(e) + 1][good]
        ex = exact(tc, e)
        m = np.isfinite(ex)
        d = col[m] - ex[m]
        print("     eps %.1f : n=%5d  mean %+9.3f  rms %8.3f  max|.| %9.3f"
              % (e, m.sum(), d.mean(), (d ** 2).mean() ** 0.5, np.abs(d).max()))
    # what emissivity does each column actually hold?
    print("  emissivity each column actually corresponds to (median over counts):")
    grid = np.array([exact(tc, e) for e in EMS])          # (nem, ncount)
    for e in cal["em"]:
        col = a[lo:hi + 1, c.CALIB_EM.index(e) + 1][good]
        eff = np.full(tc.size, np.nan)
        for j in range(tc.size):
            y = grid[:, j]
            m = np.isfinite(y)
            if m.sum() < 5:
                continue
            yy, xx = y[m], EMS[m]
            o2 = np.argsort(yy)
            eff[j] = np.interp(col[j], yy[o2], xx[o2], left=np.nan, right=np.nan)
        f = np.isfinite(eff)
        print("     column eps %.1f -> %.4f  (p05 %.4f, p95 %.4f, n=%d)"
              % (e, np.median(eff[f]), np.percentile(eff[f], 5),
                 np.percentile(eff[f], 95), f.sum()))
    # the paper's working point
    print("  the paper's 0.350: app.py's ln(eps) interpolation against the exact chain:")
    for e in (0.30, 0.35, 0.40, 0.45, 0.50):
        _, curve = c.em_curve(cfg, e, decimated=False)
        col = curve[good]
        ex = exact(tc, e)
        m = np.isfinite(ex)
        d = col[m] - ex[m]
        print("     eps %.2f : n=%5d  mean %+9.3f  rms %8.3f  max|.| %9.3f K"
              % (e, m.sum(), d.mean(), (d ** 2).mean() ** 0.5, np.abs(d).max()))
    out[cfg] = dict(cnt_u=cnt_u, app_u=app_u, L=L, T=T, tc=tc)

np.savez("chain.npz", **{"%s_%s" % (k, n): v[n]
                         for k, v in out.items() for n in ("cnt_u", "app_u", "L", "T")})
print("\nchain saved")
