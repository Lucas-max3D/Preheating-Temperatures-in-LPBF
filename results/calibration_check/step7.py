"""Independent confirmation on the two recordings that have no counts export.

567 (LT) and 581 (HT) were exported at 0.1 / 0.2 / 0.3 / 0.4 / 0.6 - the ladder the
tables turn out to hold. The eps 0.3 export is inverted through the column that was
verified correct, which recovers the counts, and every other export is then predicted
from the table. The fifth column is tried both as the 0.5 it is labelled and as the 0.6
the chain says it is.
"""
import numpy as np, common as c

REC = {
 "567 LT (P23_Sep_bidi_LT_213W_700mms_L5)": ("LT", {
   0.1: "567_ P23_Sep_bidi_LT_213W_700mms_L5_01_emissivity_07_distance_temperature",
   0.2: "567_ P23_Sep_bidi_LT_213W_700mms_L5_02_emissivity_07_distance_temperature",
   0.3: "567_ P23_Sep_bidi_LT_213W_700mms_L5_03_emissivity_07_distance_temperature",
   0.4: "567_ P23_Sep_bidi_LT_213W_700mms_L5_04_emissivity_07_distance_temperature",
   0.6: "567_ P23_Sep_bidi_LT_213W_700mms_L5_06_emissivity_07_distance_temperature"}),
 "581 HT (P24_Sep_bidi_HT_213W_700mms_L9)": ("HT", {
   0.1: "581_ P24_Sep_bidi_HT_213W_700mms_L9__01_emissivity_07_distance",
   0.3: "581_ P24_Sep_bidi_HT_213W_700mms_L9__03_emissivity_07_distance",
   0.4: "581_ P24_Sep_bidi_HT_213W_700mms_L9__04_emissivity_07_distance",
   0.6: "581_ P24_Sep_bidi_HT_213W_700mms_L9__06_emissivity_07_distance"}),
}

for label, (cfg, dirs) in REC.items():
    ids = None
    for d in dirs.values():
        s = set(c.frames(d))
        ids = s if ids is None else (ids & s)
    ids = sorted(ids)
    use = ids[len(ids) // 3:len(ids) // 3 + 4]
    hd, _ = c.frame(c.frames(dirs[0.3])[use[0]])
    print("\n=== %s   %d frames, probing %s" % (label, len(ids), use))
    print("  header: Units %r  Preset %s  FrameRate %s  IntegrationTime %s"
          % (hd.get("Units"), hd.get("Preset"), hd.get("FrameRate"),
             hd.get("IntegrationTime")))
    T = {e: np.concatenate([c.frame(c.frames(d)[f])[1].ravel() for f in use])
         for e, d in dirs.items()}
    # invert the verified 0.3 column to recover the counts
    cs, cur = c.em_curve(cfg, 0.3, decimated=False)
    k = np.r_[True, np.diff(cur) > 0]
    counts = np.interp(T[0.3], cur[k], cs[k], left=np.nan, right=np.nan)
    inside = np.isfinite(counts) & (T[0.3] > cur[k][0] + 1e-9) & (T[0.3] < cur[k][-1] - 1e-9)
    print("  recovered counts for %d of %d px  (%.0f..%.0f)"
          % (inside.sum(), counts.size, np.nanmin(counts[inside]), np.nanmax(counts[inside])))
    for e in sorted(dirs):
        if e == 0.3:
            continue
        for ask, tag in ((e, "as labelled"),
                         (0.5, "through the column labelled 0.5")) if e == 0.6 else ((e, ""),):
            pred = c.temp_of(cfg, ask, counts[inside], decimated=False)
            m = np.isfinite(pred)
            d = pred[m] - T[e][inside][m]
            print("     export %.1f %-32s: n=%6d  mean %+9.3f  rms %8.3f  max|.| %9.3f K"
                  % (e, tag, m.sum(), d.mean(), (d ** 2).mean() ** 0.5, np.abs(d).max()))
