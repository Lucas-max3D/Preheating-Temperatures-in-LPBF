"""The verification with no interpolation at all, plus a smooth chain for 0.350.

For every count the recording actually contains, FLIR's exported temperature at a given
emissivity is a measured number, so the table row at that count can be compared to it
directly. That is the strict check. The radiance chain is only needed for emissivities
that were never exported (0.350 above all), and there the band inverse is interpolated
in (ln L, 1/T), where it is nearly a straight line, instead of in (L, T).
"""
import numpy as np

import common as c

REC = {
 "HT": dict(cnt="311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_counts",
            rad="311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_radiance",
            e0=0.4, nf=24,
            T={0.1: "311_P10_bidi_213W_700mms_HT_L4__01_emmisivity_07_distance_temperature",
               0.3: "311_P10_bidi_213W_700mms_HT_L4__03_emmisivity_07_distance_temperature",
               0.4: "311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_temperature",
               0.5: "311_P10_bidi_213W_700mms_HT_L4__05_emmisivity_07_distance_temperature"}),
 "LT": dict(cnt="044_ P1_uni_180W_500mms_L4_404___03_emmisivity_07m_distance_counts",
            rad="044_ P1_uni_180W_500mms_L4_404___03_emmisivity_07m_distance_radiance",
            e0=0.3, nf=24,
            T={0.1: "044_ P1_uni_180W_500mms_L4_404___01_emmisivity_07m_distance_temperature",
               0.3: "044_ P1_uni_180W_500mms_L4_404___03_emmisivity_07m_distance",
               0.4: "044_ P1_uni_180W_500mms_L4_404___04_emmisivity_07m_distance_temperature",
               0.5: "044_ P1_uni_180W_500mms_L4_404___05_emmisivity_07m_distance"}),
}
store = {}

for cfg, s in REC.items():
    fc, fr = c.frames(s["cnt"]), c.frames(s["rad"])
    ids = set(fc) & set(fr)
    for d in s["T"].values():
        ids &= set(c.frames(d))
    ids = sorted(ids)
    use = ids[len(ids) // 4:len(ids) // 4 + s["nf"]]
    C = np.concatenate([c.frame(fc[f])[1].ravel() for f in use])
    R = np.concatenate([c.frame(fr[f])[1].ravel() for f in use])
    Ts = {e: np.concatenate([c.frame(c.frames(d)[f])[1].ravel() for f in use])
          for e, d in s["T"].items()}
    e0 = s["e0"]
    print("\n=== %s   %d frames, %d px, counts %.0f..%.0f"
          % (cfg, len(use), C.size, C.min(), C.max()))

    o = np.argsort(C, kind="stable")
    Cs = C[o]
    edges = np.flatnonzero(np.diff(Cs)) + 1
    starts = np.r_[0, edges]
    ucnt = Cs[starts]
    app = np.array([g.mean() for g in np.split((e0 * R)[o], edges)])

    a = c.raw(cfg)
    cal = c.calibration(cfg)
    lo, hi = cal["lo_i"], cal["hi_i"]
    tcnt = a[lo:hi + 1, 0]
    row = {int(v): i for i, v in enumerate(tcnt)}
    have = np.array([int(v) in row for v in ucnt])
    print("  %d distinct counts, %d of them inside the calibrated window"
          % (ucnt.size, have.sum()))
    idx = np.array([row[int(v)] for v in ucnt[have]])

    store["%s_counts" % cfg] = ucnt[have]
    for e in sorted(Ts):
        g = np.split(Ts[e][o], edges)
        spread = np.array([x.max() - x.min() for x in g])
        tval = np.array([x[0] for x in g])
        col = a[lo:hi + 1, c.CALIB_EM.index(e) + 1][idx]
        d = col - tval[have]
        print("  eps %.1f export: single-valued per count (worst spread %.2e K) ; "
              "table - export  mean %+9.3f  rms %8.3f  max|.| %9.3f K  n=%d"
              % (e, spread.max(), d.mean(), (d ** 2).mean() ** 0.5,
                 np.abs(d).max(), d.size))
        store["%s_res_%s" % (cfg, ("%.1f" % e).replace(".", ""))] = d
        store["%s_exp_%s" % (cfg, ("%.1f" % e).replace(".", ""))] = tval[have]

    # Band inverse for the emissivities that were never exported. Pooling the exports
    # puts near-duplicate radiances with slightly different temperatures next to each
    # other and the interpolation then jitters by up to 1.5 K, so a single export
    # carries it: the eps 0.3 one, whose radiance range brackets 0.350 from below at
    # every count. The other exports are predictions, which is what checks it.
    eb = 0.3
    Lb = (e0 / eb) * np.array([g.mean() for g in np.split(R[o], edges)])
    Tb = np.array([x[0] for x in np.split(Ts[eb][o], edges)])
    kk = np.r_[True, np.diff(Lb) > 0]
    L, T = Lb[kk], Tb[kk]
    lnL, invT = np.log(L), 1.0 / (T + 273.15)

    def exact(counts, em):
        A = np.interp(counts, ucnt, app, left=np.nan, right=np.nan)
        y = np.interp(np.log(A / em), lnL, invT, left=np.nan, right=np.nan)
        return 1.0 / y - 273.15

    # does the smooth chain reproduce the exports it was built from?
    print("  smooth chain against the exports it was built from:")
    for e in sorted(Ts):
        ex = exact(ucnt[have], e)
        tval = np.array([x[0] for x in np.split(Ts[e][o], edges)])[have]
        m = np.isfinite(ex)
        d = ex[m] - tval[m]
        print("     eps %.1f : mean %+8.4f  rms %7.4f  max|.| %8.4f K"
              % (e, d.mean(), (d ** 2).mean() ** 0.5, np.abs(d).max()))

    cnts = ucnt[have]
    store["%s_chain_counts" % cfg] = cnts
    store["%s_ucnt" % cfg] = ucnt
    store["%s_app" % cfg] = app
    store["%s_lnL" % cfg] = lnL
    store["%s_invT" % cfg] = invT
    for e in (0.30, 0.35, 0.40, 0.45, 0.50, 0.60):
        store["%s_chain_%03d" % (cfg, int(round(e * 100)))] = exact(cnts, e)
    _, cur = c.em_curve(cfg, 0.35, decimated=False)
    tbl35 = cur[idx]
    ex35 = exact(cnts, 0.35)
    m = np.isfinite(ex35)
    d = tbl35[m] - ex35[m]
    print("  the paper's 0.350, interpolated table against the smooth chain: "
          "mean %+8.3f  rms %7.3f  max|.| %8.3f K" % (d.mean(), (d ** 2).mean() ** 0.5,
                                                      np.abs(d).max()))
    store["%s_res_035" % cfg] = tbl35 - ex35
    store["%s_tbl_035" % cfg] = tbl35

np.savez("direct.npz", **store)
print("\nsaved direct.npz")
