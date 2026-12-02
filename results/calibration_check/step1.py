"""Does the paper's table reproduce FLIR's own temperature export? HT, em 0.4."""
import numpy as np, common as c

CNT = "311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_counts"
TMP = "311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_temperature"
RAD = "311_P10_bidi_213W_700mms_HT_L4__04_emmisivity_07_distance_radiance"

fc, ft, fr = c.frames(CNT), c.frames(TMP), c.frames(RAD)
ids = sorted(set(fc) & set(ft) & set(fr))
print("frames: counts %d  temperature %d  radiance %d  common %d  (%d..%d)"
      % (len(fc), len(ft), len(fr), len(ids), ids[0], ids[-1]))

cal = c.calibration("HT")
print("HT table: %d em cols %s  missing %s  calibrated window %.0f..%.0f counts"
      % (len(cal["em"]), cal["em"], cal["missing"], cal["lo"], cal["hi"]))

pick = [ids[0], ids[len(ids) // 2], ids[-1]]
for fid in pick:
    hc, C = c.frame(fc[fid]);  ht, T = c.frame(ft[fid]);  hr, R = c.frame(fr[fid])
    assert C.shape == T.shape == R.shape, (C.shape, T.shape, R.shape)
    ours = c.temp_of("HT", 0.4, C.ravel(), decimated=False).reshape(C.shape)
    ok = np.isfinite(ours)
    d = ours[ok] - T.ravel().reshape(T.shape)[ok]
    print("\nframe %d  shape %s  units %s/%s/%s  preset %s  satpix %s"
          % (fid, C.shape, hc.get("Units"), ht.get("Units"), hr.get("Units"),
             hc.get("Preset"), hc.get("SaturatedPixels")))
    print("  counts %.0f..%.0f   FLIR T %.1f..%.1f C   in window %d/%d px"
          % (C.min(), C.max(), T.min(), T.max(), ok.sum(), C.size))
    if ok.sum():
        print("  ours - FLIR:  mean %+.3f  sd %.3f  max|.| %.3f K   (n=%d)"
              % (d.mean(), d.std(), np.abs(d).max(), d.size))
    out = ~ok
    if out.sum():
        print("  outside window: FLIR reports %.1f..%.1f C there"
              % (T[out].min(), T[out].max()))
