"""Shared helpers: the paper's calibration tables and the FLIR frame CSVs."""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..", "..")))
import lpbf_paths
import os
import numpy as np

CAL = lpbf_paths.CALIB_DIR
# The per-frame FLIR exports are not redistributed with this repository; point
# LPBF_CONVERSION_VIDEOS at them to re-run the comparison from scratch. Without
# them, direct.npz beside this file still carries the recovered chain, which is
# all figures.py and verify_fix.py need.
ROOT = _os.environ.get("LPBF_CONVERSION_VIDEOS", "")
FILES = {"HT": "HighTemperatureCalibration.csv", "LT": "LowTemperatureCalibration.csv"}
CALIB_EM = [0.1, 0.2, 0.3, 0.4, 0.5]
_raw, _cal = {}, {}


def raw(cfg):
    """The table exactly as it sits on disk: count, then the five emissivities."""
    if cfg not in _raw:
        _raw[cfg] = np.loadtxt(os.path.join(CAL, FILES[cfg]), delimiter=",")
    return _raw[cfg]


def calibration(cfg):
    """app.calibration, reimplemented here so the check does not import the app."""
    if cfg in _cal:
        return _cal[cfg]
    a = raw(cfg)
    cnt = a[:, 0]
    cols, ems = [], []
    for i, e in enumerate(CALIB_EM, start=1):
        c = a[:, i]
        if np.all(c == 0):
            continue
        cols.append(c)
        ems.append(e)
    ch = np.flatnonzero(np.diff(cols[0]) != 0)
    lo_i, hi_i = int(ch[0]), int(ch[-1] + 1)
    stride = max(1, (hi_i - lo_i) // 2500)
    idx = list(range(lo_i, hi_i + 1, stride))
    if idx[-1] != hi_i:
        idx.append(hi_i)
    out = {"config": cfg, "em": ems,
           "counts": np.array([float(cnt[i]) for i in idx]),
           "temps": [np.array([float(c[i]) for i in idx]) for c in cols],
           "lo": float(cnt[lo_i]), "hi": float(cnt[hi_i]),
           "lo_i": lo_i, "hi_i": hi_i,
           "missing": [e for e in CALIB_EM if e not in ems]}
    _cal[cfg] = out
    return out


def em_curve(cfg, em, decimated=True):
    """Count -> temperature for one emissivity: 1/T linear in ln(em), as app.py."""
    if decimated:
        cal = calibration(cfg)
        cs, ems, cols = cal["counts"], cal["em"], cal["temps"]
    else:
        a = raw(cfg)
        cal = calibration(cfg)
        lo, hi = cal["lo_i"], cal["hi_i"]
        cs = a[lo:hi + 1, 0]
        ems = cal["em"]
        cols = [a[lo:hi + 1, CALIB_EM.index(e) + 1] for e in ems]
    e = min(max(float(em), ems[0]), ems[-1])
    j = min(max(int(np.searchsorted(ems, e)), 1), len(ems) - 1)
    lo_e, hi_e = ems[j - 1], ems[j]
    tl, th = cols[j - 1] + 273.15, cols[j] + 273.15
    if hi_e == lo_e:
        curve = tl - 273.15
    else:
        w = (np.log(e) - np.log(lo_e)) / (np.log(hi_e) - np.log(lo_e))
        curve = 1.0 / (1.0 / tl + w * (1.0 / th - 1.0 / tl)) - 273.15
    return np.asarray(cs, float), np.asarray(curve, float)


def temp_of(cfg, em, counts, decimated=True):
    """Vectorised app.temp_of: NaN where the count is outside the calibrated window."""
    cal = calibration(cfg)
    cs, curve = em_curve(cfg, em, decimated)
    c = np.asarray(counts, float)
    out = np.interp(c, cs, curve)
    out[(c < cal["lo"]) | (c > cal["hi"])] = np.nan
    return out


def frame(path):
    """One FLIR frame CSV: the header as a dict and the pixel matrix."""
    head, rows = {}, []
    with open(path, "r") as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if not rows and "=" in ln and not ln[:1].isdigit():
                k, _, v = ln.partition("=")
                head[k.strip()] = v.strip()
                continue
            if not ln.strip():
                continue
            rows.append(np.fromstring(ln, sep=","))
    n = max(len(r) for r in rows)
    rows = [r for r in rows if len(r) == n]
    return head, np.array(rows)


def frames(dirname):
    """Frame id -> path for one export directory."""
    d = os.path.join(ROOT, dirname)
    out = {}
    for n in os.listdir(d):
        if n.lower().endswith(".csv"):
            out[int(n.rsplit("_", 1)[1][:-4])] = os.path.join(d, n)
    return out
