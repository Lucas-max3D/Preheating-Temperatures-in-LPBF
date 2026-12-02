"""Which preset each recording is, and does every emissivity export match its column?"""
import numpy as np, common as c

SETS = {
 "044 (P1_uni_180W_500mms_L4, no HT/LT in the name)": {
   "counts": "044_ P1_uni_180W_500mms_L4_404___03_emmisivity_07m_distance_counts",
   "T": {0.1: "044_ P1_uni_180W_500mms_L4_404___01_emmisivity_07m_distance_temperature",
         0.3: "044_ P1_uni_180W_500mms_L4_404___03_emmisivity_07m_distance",
         0.4: "044_ P1_uni_180W_500mms_L4_404___04_emmisivity_07m_distance_temperature",
         0.5: "044_ P1_uni_180W_500mms_L4_404___05_emmisivity_07m_distance"}},
 "311 (P10_bidi_213W_700mms_HT_L4)": {
   "counts": "311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_counts",
   "T": {0.1: "311_P10_bidi_213W_700mms_HT_L4__01_emmisivity_07_distance_temperature",
         0.3: "311_P10_bidi_213W_700mms_HT_L4__03_emmisivity_07_distance_temperature",
         0.4: "311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_temperature",
         0.5: "311_P10_bidi_213W_700mms_HT_L4__05_emmisivity_07_distance_temperature"}},
}

for label, s in SETS.items():
    print("\n=== %s" % label)
    fc = c.frames(s["counts"])
    ids = set(fc)
    for d in s["T"].values():
        ids &= set(c.frames(d))
    ids = sorted(ids)
    fid = ids[len(ids) // 2]
    hc, C = c.frame(fc[fid])
    print("  frames %d   probe frame %d   %s" % (len(ids), fid, C.shape))
    print("  header: Preset %s  ActivePreset %s  FrameRate %s  IntegrationTime %s"
          % (hc.get("Preset"), hc.get("ActivePreset"), hc.get("FrameRate"),
             hc.get("IntegrationTime")))
    print("  header: SaturationThreshold %s  SaturatedPixels %s  FPAGain %s  FilterID %s"
          % (hc.get("SaturationThreshold"), hc.get("SaturatedPixels"),
             hc.get("FPAGain"), hc.get("FilterID")))
    print("  header keys mentioning em/dist/trans: %s"
          % [k for k in hc if any(t in k.lower() for t in
                                  ("emis", "dist", "trans", "atmos", "object", "refl"))])
    print("  counts %.0f..%.0f" % (C.min(), C.max()))
    for cfg in ("LT", "HT"):
        cal = c.calibration(cfg)
        row = []
        for em, d in sorted(s["T"].items()):
            _, T = c.frame(c.frames(d)[fid])
            ours = c.temp_of(cfg, em, C.ravel(), decimated=False).reshape(C.shape)
            ok = np.isfinite(ours)
            if ok.sum() < 20:
                row.append("em %.1f: only %d px in window" % (em, ok.sum()))
                continue
            dd = ours[ok] - T[ok]
            row.append("em %.1f: n=%5d  mean %+8.3f  max|.| %8.3f K"
                       % (em, ok.sum(), dd.mean(), np.abs(dd).max()))
        print("  %s table (window %.0f..%.0f):" % (cfg, cal["lo"], cal["hi"]))
        for r in row:
            print("     " + r)
