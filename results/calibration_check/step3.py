"""Turn the folder labels into measurements: which emissivity does each export behave as?

For the two recordings that also carry a counts export, the count image is converted at a
fine ladder of emissivities and the one that reproduces FLIR's own temperature image best
is reported. A label that is right lands on itself.
"""
import numpy as np, common as c

SETS = {
 "044 LT": ("LT", "044_ P1_uni_180W_500mms_L4_404___03_emmisivity_07m_distance_counts",
   {0.1: "044_ P1_uni_180W_500mms_L4_404___01_emmisivity_07m_distance_temperature",
    0.3: "044_ P1_uni_180W_500mms_L4_404___03_emmisivity_07m_distance",
    0.4: "044_ P1_uni_180W_500mms_L4_404___04_emmisivity_07m_distance_temperature",
    0.5: "044_ P1_uni_180W_500mms_L4_404___05_emmisivity_07m_distance"}),
 "311 HT": ("HT", "311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_counts",
   {0.1: "311_P10_bidi_213W_700mms_HT_L4__01_emmisivity_07_distance_temperature",
    0.3: "311_P10_bidi_213W_700mms_HT_L4__03_emmisivity_07_distance_temperature",
    0.4: "311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_temperature",
    0.5: "311_P10_bidi_213W_700mms_HT_L4__05_emmisivity_07_distance_temperature"}),
}
LAD = np.round(np.arange(0.10, 0.5001, 0.0025), 4)

for label, (cfg, cdir, tdirs) in SETS.items():
    fc = c.frames(cdir)
    ids = set(fc)
    for d in tdirs.values():
        ids &= set(c.frames(d))
    ids = sorted(ids)
    use = [ids[len(ids) // 3], ids[len(ids) // 2], ids[2 * len(ids) // 3]]
    print("\n=== %s   %d common frames, probing %s" % (label, len(ids), use))
    Cs = [c.frame(fc[f])[1] for f in use]
    for em, d in sorted(tdirs.items()):
        ft = c.frames(d)
        Ts = [c.frame(ft[f])[1] for f in use]
        best, rms = None, None
        for e in LAD:
            num, n = 0.0, 0
            for C, T in zip(Cs, Ts):
                o = c.temp_of(cfg, float(e), C.ravel(), decimated=False)
                m = np.isfinite(o)
                num += float(((o[m] - T.ravel()[m]) ** 2).sum()); n += int(m.sum())
            r = (num / n) ** 0.5
            if rms is None or r < rms:
                best, rms = float(e), r
        o = c.temp_of(cfg, em, np.concatenate([C.ravel() for C in Cs]), decimated=False)
        t = np.concatenate([T.ravel() for T in Ts])
        m = np.isfinite(o)
        dd = o[m] - t[m]
        print("  label em %.2f -> behaves as em %.4f (rms %.3f K) ; at the label: "
              "bias %+8.3f  rms %8.3f  max|.| %8.3f K  n=%d"
              % (em, best, rms, dd.mean(), (dd ** 2).mean() ** 0.5, np.abs(dd).max(), dd.size))
