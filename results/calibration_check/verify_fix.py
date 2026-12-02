"""After the fix: the tracker's own temp_of against FLIR's conversion, 0.1 to 0.6.

Imports the real app rather than a copy of it, so this checks what the apps actually do.
The reference is the chain recovered in step8.py (direct.npz): counts -> apparent radiance
-> temperature, read off FLIR's own counts / radiance / temperature exports.

    python verify_fix.py
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..", "..")))
import lpbf_paths
import os
import sys

import numpy as np

TRACKER = _os.path.join(lpbf_paths.HERE, "apps", "tracker")
sys.path.insert(0, TRACKER)
sys.argv = ["app.py"]
import app                                                    # noqa: E402

D = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "direct.npz"))


def exact(cfg, counts, em):
    A = np.interp(counts, D["%s_ucnt" % cfg], D["%s_app" % cfg],
                  left=np.nan, right=np.nan)
    y = np.interp(np.log(A / em), D["%s_lnL" % cfg], D["%s_invT" % cfg],
                  left=np.nan, right=np.nan)
    return 1.0 / y - 273.15


print("CALIB_EM = %s" % app.CALIB_EM)
bad = 0
for cfg in ("LT", "HT"):
    cal = app.calibration(cfg)
    cnt = D["%s_chain_counts" % cfg]
    print("\n%s  columns %s  missing %s  window %.0f..%.0f  (%d counts probed)"
          % (cfg, cal["em"], cal["missing"], cal["lo"], cal["hi"], cnt.size))
    for em in (0.10, 0.20, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60):
        ours = np.array([np.nan if v is None else v
                         for v in app.temp_of(cfg, em, list(cnt))])
        ref = exact(cfg, cnt, em)
        m = np.isfinite(ours) & np.isfinite(ref)
        d = ours[m] - ref[m]
        tag = "  <- the paper" if abs(em - 0.35) < 1e-9 else ""
        print("   em %.2f : n=%5d  mean %+8.3f  rms %7.3f  max|.| %8.3f K%s"
              % (em, m.sum(), d.mean(), (d ** 2).mean() ** 0.5, np.abs(d).max(), tag))
        if np.abs(d).max() > 3.0:
            bad += 1
print("\n%s" % ("every emissivity within 3 K of FLIR's own conversion"
                if not bad else "%d emissivities still off by more than 3 K" % bad))
