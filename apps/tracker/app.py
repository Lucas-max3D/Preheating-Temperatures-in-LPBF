"""Laser spot tracker — Flask backend.

Usage:  python3 app.py [master_dir] [family_dir] [port]

Data lives in two places:
  master_dir  one master file per parameter set — the left-hand menu
  family_dir  the other layers of those parameter sets — the second menu,
              filled in once a master file is selected
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..", "..")))
import lpbf_paths

import csv
import io
import json
import os
import re
import sys
import threading
import time

import numpy as np
from scipy import ndimage
from flask import Flask, jsonify, request, send_from_directory, Response

import tracker

MASTER_DIR = sys.argv[1] if len(sys.argv) > 1 else lpbf_paths.DATA_DIR
FAMILY_DIR = sys.argv[2] if len(sys.argv) > 2 else lpbf_paths.FAMILY_DIR
PORT = int(sys.argv[3]) if len(sys.argv) > 3 else 8124

DIRS = {"master": MASTER_DIR, "family": FAMILY_DIR}

PIXEL_UM = 42.0          # camera pixel on the sample; the same value as the
                         # pre-heat analysis and the browser UI, and the one every
                         # pre-heat geometry in the paper is quoted at
FPS_HT = 1209.0          # frame rate for HT measurements
FPS_LT = 2175.0          # frame rate for LT measurements


def file_physics(fname):
    """Expected spot displacement (px/frame), bidi flag, and frame rate."""
    m = re.search(r"(\d+)mms", fname)
    speed = float(m.group(1)) if m else None
    fps = FPS_HT if "HT" in fname else FPS_LT if "LT" in fname else None
    exp = speed * 1000.0 / fps / PIXEL_UM if speed and fps else None
    return exp, bool(re.search(r"bidi", fname, re.I)), fps

app = Flask(__name__, static_folder="static")

state = {
    "file": None,       # current h5 filename
    "dir": None,        # which data dir it came from: "master" | "family"
    "fileid": None,     # "<dir>|<name>" — file identity for /api/frame
    "arr": None,        # (y, x, z) uint16
    "results": None,    # list of per-frame dicts from tracker
    "meta": None,
    "edits": {},        # z -> {x, y}  (manual points)
    "deleted": [],      # frames whose auto point is rejected (e.g. cooling tail)
    "accepted": [],     # list of accepted (reviewed-ok) frames
    "deleted": [],      # frames whose auto point was removed by the user
    "params": {"on_frac": 0.55, "blob_frac": 0.9},
    "ref": None,        # reference CSV points [{z, x, y}]
    "imposed": None,    # record of a track copied over from the master file
    "lines": {},        # z -> scan line set by hand (0 = "belongs to no line")
    "auto_lines": {},   # z -> scan line filled in by ⟳ auto-assign
}
lock = threading.Lock()
master_lock = threading.Lock()   # guards the master-track cache, not `state`
global_lock = threading.Lock()   # one whole-set sweep at a time


def touch_imposed(z):
    """Hand a frame back to the user: once edited by hand it is no longer part
    of the imposed track, so clearing that track must leave it alone."""
    imp = state["imposed"]
    if not imp:
        return
    imp["frames"] = [f for f in imp["frames"] if f != z]
    imp["removed"] = [f for f in imp["removed"] if f != z]
    imp["lineframes"] = [f for f in imp.get("lineframes", []) if f != z]


def edits_path(fname):
    """Edits always live beside the master files, so the shared network drive
    holding the other layers is never written to."""
    return os.path.join(MASTER_DIR, fname + ".track.json")


# Detector settings tuned per processing condition against the hand-edited
# master files (see README, "Tuned detector settings"). The split is physical:
# LT records at 2175 fps, so a cooling tail that lasts a given time spans far
# more frames than at HT's 1209, and the laser-on threshold has to be much
# higher to cut it off. LT also wants a tight blob, HT a loose one.
TUNED = {
    ("HT", "uni",  500): {"on_frac": 0.60, "blob_frac": 0.750, "axis_dir": True},
    ("HT", "uni",  700): {"on_frac": 0.60, "blob_frac": 0.650, "axis_dir": True},
    ("HT", "bidi", 500): {"on_frac": 0.60, "blob_frac": 0.650, "axis_dir": False},
    ("HT", "bidi", 700): {"on_frac": 0.65, "blob_frac": 0.650, "axis_dir": True},
    ("LT", "uni",  500): {"on_frac": 0.98, "blob_frac": 0.980, "axis_dir": False},
    ("LT", "uni",  700): {"on_frac": 0.98, "blob_frac": 0.965, "axis_dir": False},
    ("LT", "bidi", 500): {"on_frac": 0.98, "blob_frac": 0.965, "axis_dir": True},
    ("LT", "bidi", 700): {"on_frac": 0.98, "blob_frac": 0.930, "axis_dir": True},
}
UNTUNED = {"on_frac": 0.55, "blob_frac": 0.9}


def tuned_params(fname):
    """Detector settings for this file's processing condition.

    Falls back to the old defaults for anything outside the eight conditions —
    notably a file whose name carries no HT/LT marker.
    """
    temp = "HT" if "_HT_" in fname else "LT" if "_LT_" in fname else None
    scan = "bidi" if re.search(r"bidi", fname, re.I) else "uni"
    m = re.search(r"(\d+)mms", fname)
    speed = int(m.group(1)) if m else None
    return dict(TUNED.get((temp, scan, speed), UNTUNED))


CALIB_DIR = lpbf_paths.CALIB_DIR
CALIB_FILES = {"HT": "HighTemperatureCalibration.csv",
               "LT": "LowTemperatureCalibration.csv"}
# The fifth column is 0.6, not the 0.5 it was taken for. Checked against FLIR's own
# per-frame exports in Conversion_videos: the first four columns reproduce them to
# 0.001 K, and the fifth reproduces the 0.6 exports of two further recordings to
# 0.000 K, while reading it as 0.5 is 55 K (LT) to 101 K (HT) out.
# See preheat_viewer\calib_check\README.md.
CALIB_EM = [0.1, 0.2, 0.3, 0.4, 0.6]
_calib = {}


def file_config(fname):
    """Which camera configuration a file was recorded with."""
    return "HT" if "_HT_" in fname else "LT" if "_LT_" in fname else None


def calibration(config):
    """Pixel count -> temperature, for the emissivities the table provides.

    Only the part of the table that actually varies is returned. Both tables
    hold a constant value beyond their ends — HT below 2589 counts and above
    21845, LT below 965 and above 14951 — and reading a temperature back from
    there would be inventing one, so a count outside the window is reported as
    out of range instead.

    A column of zeros means that emissivity was not measured for this
    configuration (HT has no 0.2); it is left out, and asking for it
    interpolates from the neighbours that do exist.
    """
    if config in _calib:
        return _calib[config]
    a = np.loadtxt(os.path.join(CALIB_DIR, CALIB_FILES[config]), delimiter=",")
    cnt = a[:, 0]
    cols, ems = [], []
    for i, e in enumerate(CALIB_EM, start=1):
        c = a[:, i]
        if np.all(c == 0):
            continue
        cols.append(c)
        ems.append(e)
    if not cols:
        raise ValueError("no usable emissivity column")
    ch = np.flatnonzero(np.diff(cols[0]) != 0)
    lo_i, hi_i = int(ch[0]), int(ch[-1] + 1)
    stride = max(1, (hi_i - lo_i) // 2500)
    idx = list(range(lo_i, hi_i + 1, stride))
    if idx[-1] != hi_i:
        idx.append(hi_i)
    out = {"config": config, "em": ems,
           "counts": [float(cnt[i]) for i in idx],
           "temps": [[round(float(c[i]), 3) for i in idx] for c in cols],
           "lo": float(cnt[lo_i]), "hi": float(cnt[hi_i]),
           "missing": [e for e in CALIB_EM if e not in ems]}
    _calib[config] = out
    return out


def temp_of(config, em, counts):
    """Temperature for a sequence of counts, or None where out of range.

    Between two emissivity columns the interpolation is on 1/T against
    ln(emissivity), not on T against emissivity. For a pyrometer the two are
    related by Wien's law, and it shows: filling the LT table's 0.2 column from
    its neighbours lands within 2.6 K that way, against 90 K interpolating
    linearly in emissivity.
    """
    cal = calibration(config)
    ems = cal["em"]
    e = min(max(float(em), ems[0]), ems[-1])
    j = min(max(np.searchsorted(ems, e), 1), len(ems) - 1)
    lo, hi = ems[j - 1], ems[j]
    tl = np.array(cal["temps"][j - 1]) + 273.15
    th = np.array(cal["temps"][j]) + 273.15
    if hi == lo:
        curve = tl - 273.15
    else:
        w = (np.log(e) - np.log(lo)) / (np.log(hi) - np.log(lo))
        curve = 1.0 / (1.0 / tl + w * (1.0 / th - 1.0 / tl)) - 273.15
    cs = np.array(cal["counts"])
    out = []
    for c in counts:
        if c is None or c < cal["lo"] or c > cal["hi"]:
            out.append(None)
        else:
            out.append(round(float(np.interp(c, cs, curve)), 1))
    return out


def em_curve(config, em):
    """The count -> temperature curve for one emissivity, as two arrays."""
    cal = calibration(config)
    ems = cal["em"]
    e = min(max(float(em), ems[0]), ems[-1])
    j = min(max(np.searchsorted(ems, e), 1), len(ems) - 1)
    lo, hi = ems[j - 1], ems[j]
    tl = np.array(cal["temps"][j - 1]) + 273.15
    th = np.array(cal["temps"][j]) + 273.15
    if hi == lo:
        curve = tl - 273.15
    else:
        w = (np.log(e) - np.log(lo)) / (np.log(hi) - np.log(lo))
        curve = 1.0 / (1.0 / tl + w * (1.0 / th - 1.0 / tl)) - 273.15
    return np.array(cal["counts"]), curve


def count_at_temp(config, em, temp):
    """The pixel count that corresponds to a temperature, or None if that
    temperature lies outside what the table covers."""
    counts, curve = em_curve(config, em)
    if temp < curve[0] or temp > curve[-1]:
        return None
    return float(np.interp(temp, curve, counts))


_melt_cache = {}

PREHEAT_HALF = 2          # a 5x5 square, the default


def preheat_half(get, default=PREHEAT_HALF):
    """Half-width of the square read for pre-heat, from a width in pixels.

    Asked for in pixels because that is what the camera gives; the simulation
    asks for its region in micrometres, and one pixel is about 42 um on these
    files, so the 5 px default is roughly 210 um across.

    Only odd widths are allowed. The square is (2h+1) a side centred on the
    tracked pixel, so an even width cannot be centred - it would sit half a
    pixel off the track in both directions and bias every reading the same way.
    """
    v = get("width_px")
    if v in (None, ""):
        return default
    w = int(v)
    if w < 1 or w > 41:
        raise ValueError("pre-heat width must be 1 to 41 pixels, not %d" % w)
    if w % 2 == 0:
        raise ValueError("pre-heat width must be odd so the square centres on "
                         "the tracked pixel; %d is even" % w)
    return (w - 1) // 2
# How many frames before the laser arrives the square is read. Measured on the
# reviewed unidirectional masters: at the tracked location of frame n, the 5x5
# mean falls while the material cools from earlier passes and then rises as the
# laser approaches; the offset is the last frame before that rise, taken at the
# 90th percentile over several hundred points per condition so it sits clear of
# the rise rather than on top of it.
#
# Keyed by configuration and scan speed only, so a bidirectional file of the
# same condition gets the same offset. The measurement was made on the
# unidirectional data; on bidirectional runs the number that matters most is at
# the turnaround, which is where the material has had the least time to cool.
#
#   condition   offset   that far ahead   pixels inside the calibration
#   HT 500 mm/s    2        20.7 px                 30 %
#   HT 700 mm/s    2        29.0 px                 41 %
#   LT 500 mm/s    3        17.2 px                 95 %
#   LT 700 mm/s    2        16.1 px                 95 %
#
# The HT figures are low because HT cannot see that cold: its table starts at
# 2589 counts and the pre-heat sits near the 1530-count background. The valid
# percentage plotted next to the temperature is what shows this.
# Frames between reading the square and the laser reaching it, per condition.
# HT bidirectional is the one case that differs from its unidirectional twin:
# there the square is read 1 frame ahead, not 2.
PREHEAT_OFFSET = {("HT", "uni",  500): 2, ("HT", "uni",  700): 2,
                  ("HT", "bidi", 500): 1, ("HT", "bidi", 700): 1,
                  ("LT", "uni",  500): 3, ("LT", "uni",  700): 2,
                  ("LT", "bidi", 500): 3, ("LT", "bidi", 700): 2}


def scan_of(fname):
    return "bidi" if re.search(r"bidi", fname, re.I) else "uni"


def preheat_offset(fname):
    """Frames between reading the square and the laser reaching it."""
    m = re.search(r"(\d+)mms", fname)
    speed = int(m.group(1)) if m else None
    return PREHEAT_OFFSET.get((file_config(fname), scan_of(fname), speed), 2)


def parse_tags(name):
    tags = {}
    m = re.search(r"(uni|bidi)", name, re.I)
    if m:
        tags["scan"] = m.group(1).lower()
    m = re.search(r"([HL]T)", name)
    if m:
        tags["temp"] = m.group(1)
    m = re.search(r"(\d+)W", name)
    if m:
        tags["power"] = m.group(1) + " W"
    m = re.search(r"(\d+)mms", name)
    if m:
        tags["speed"] = m.group(1) + " mm/s"
    return tags


def find_ref_csv(h5name, root):
    """Match a reference CSV by the leading run number of the h5 file, looking
    beside the file first and then among the master files."""
    num = h5name.split("_")[0].strip()
    for d in (root, MASTER_DIR):
        try:
            names = sorted(os.listdir(d))
        except OSError:
            continue
        for fn in names:
            if fn.lower().endswith(".csv") and fn.split("_")[0].strip() == num:
                try:
                    with open(os.path.join(d, fn)) as fh:
                        rows = list(csv.DictReader(fh))
                    pts = [{"z": int(r["Slice"]), "x": float(r["XM"]), "y": float(r["YM"])}
                           for r in rows if r.get("Slice")]
                    return {"file": fn, "points": pts}
                except Exception:
                    return None
    return None


def family_key(name):
    """Parameter-set identity: the name without its run number and layer index,
    so `446_P11_Sep_bidi_LT_150W_500mms_L6` and
    `445_ P11_Sep_bidi_LT_150W_500mms_L5` collapse onto the same key."""
    base = os.path.splitext(name)[0]
    base = re.sub(r"^\s*\d+\s*_\s*", "", base)             # leading run number
    base = re.sub(r"_+L\d+\s*$", "", base, flags=re.I)     # trailing layer index
    return re.sub(r"[\s_]+", "", base).lower()


def layer_num(name):
    m = re.search(r"_L(\d+)\s*$", os.path.splitext(name)[0], re.I)
    return int(m.group(1)) if m else None


def run_num(name):
    m = re.match(r"\s*(\d+)", name)
    return int(m.group(1)) if m else None


_family_cache = {"t": 0.0, "index": None}
FAMILY_TTL = 60.0


def family_index():
    """{family_key: [names]} for FAMILY_DIR. Cached: that directory sits on a
    network share and holds a few hundred files."""
    now = time.time()
    if _family_cache["index"] is not None and now - _family_cache["t"] < FAMILY_TTL:
        return _family_cache["index"]
    idx = {}
    try:
        names = os.listdir(FAMILY_DIR)
    except OSError:
        names = []
    for fn in names:
        if fn.lower().endswith((".h5", ".hdf5")):
            idx.setdefault(family_key(fn), []).append(fn)
    _family_cache["index"] = idx
    _family_cache["t"] = now
    return idx


def master_for(fname):
    """The master file of the parameter set `fname` belongs to, or None.

    A set occasionally has two masters (e.g. runs 446 and 448 of P11); the
    reviewed one is the useful one to impose from.
    """
    key = family_key(fname)
    try:
        names = sorted(os.listdir(MASTER_DIR))
    except OSError:
        return None
    hits = [fn for fn in names
            if fn.lower().endswith((".h5", ".hdf5")) and family_key(fn) == key]
    if not hits:
        return None
    for fn in hits:
        if os.path.exists(edits_path(fn)):
            return fn
    return hits[0]


def resolved_line(r, hand, auto):
    """A frame's scan line given that file's own two override stores."""
    v = hand.get(r["z"])
    if v is not None:
        return v or None
    return auto.get(r["z"]) or r.get("line")


def curated_points(results, edits, deleted):
    """{z: (x, y)} of the track as reviewed: manual points win over auto ones,
    deleted frames drop out."""
    drop = set(deleted)
    pts = {}
    for r in results:
        z = r["z"]
        if z in drop:
            continue
        m = edits.get(z)
        if m:
            pts[z] = (float(m["x"]), float(m["y"]))
        elif r.get("x") is not None and "x" in r:
            pts[z] = (float(r["x"]), float(r["y"]))
    return pts


ANCHOR_MULT = 3.0     # x background


def anchor_of(arr):
    """The first frame that reaches ANCHOR_MULT x background, and the centre of
    the blob at that level.

    A landmark that needs no tracking at all, so it is still right on a file
    the tracker handles badly. It also survives files recorded with a different
    intensity calibration, because the level is taken from each file's own
    background rather than from a shared number.
    """
    fmax = arr.max(axis=(0, 1)).astype(np.float64)
    valid = np.flatnonzero(fmax > 0)
    if not len(valid):
        return None
    quiet = valid[np.argsort(fmax[valid])[:20]]        # the darkest frames
    base = float(np.median(arr[:, :, quiet]))
    thr = ANCHOR_MULT * max(base, 1.0)
    hit = valid[fmax[valid] >= thr]
    if not len(hit):
        return None
    z = int(hit[0])
    fr = arr[:, :, z].astype(np.float64)
    lab, n = ndimage.label(fr >= thr)
    if n == 0:
        return None
    sizes = ndimage.sum_labels(np.ones_like(lab), lab, range(1, n + 1))
    ys, xs = np.nonzero(lab == int(np.argmax(sizes)) + 1)
    w = fr[ys, xs] - base
    if w.sum() <= 0:
        return None
    return {"z": z, "cx": float((xs * w).sum() / w.sum()),
            "cy": float((ys * w).sum() / w.sum()), "base": base, "thr": thr}


def master_cache_path(master):
    return os.path.join(MASTER_DIR, master + ".mastertrack.json")


def _stamp(master):
    """Identity of the master's inputs: the h5 itself plus its edit file."""
    ep = edits_path(master)
    return [os.path.getmtime(os.path.join(MASTER_DIR, master)),
            os.path.getmtime(ep) if os.path.exists(ep) else 0]


def master_points(master):
    """The master file's reviewed track and its intensity landmark.

    Returns ({z: (x, y)}, anchor).

    Tracking a master means pulling ~250 MB off disk and running the full
    detector, so the result is cached on disk next to it and only recomputed
    when the h5 or its edits change.
    """
    stamp = _stamp(master)
    with master_lock:
        # the master may be the file currently open in the viewer
        if state["dir"] == "master" and state["file"] == master and state["results"]:
            drop = set(state["deleted"])
            return {"points": curated_points(state["results"], state["edits"],
                                             state["deleted"]),
                    "anchor": anchor_of(state["arr"]),
                    "lines": {r["z"]: resolved_line(r, state["lines"],
                                                    state["auto_lines"])
                              for r in state["results"] if r["z"] not in drop}}
        cp = master_cache_path(master)
        if os.path.exists(cp):
            try:
                with open(cp) as fh:
                    c = json.load(fh)
                if c.get("stamp") == stamp and "anchor" in c and "lines" in c:
                    return {"points": {int(k): tuple(v)
                                       for k, v in c["points"].items()},
                            "anchor": c["anchor"],
                            "lines": {int(k): v for k, v in c["lines"].items()}}
            except Exception:
                pass

        arr = tracker.load_stack(os.path.join(MASTER_DIR, master))
        anc = anchor_of(arr)
        try:
            params = dict(state["params"])
            edits, deleted = {}, []
            mhand, mauto = {}, {}
            ep = edits_path(master)
            if os.path.exists(ep):
                try:
                    with open(ep) as fh:
                        d = json.load(fh)
                    edits = {int(k): v for k, v in d.get("edits", {}).items()}
                    deleted = d.get("deleted", [])
                    params = d.get("params", params)
                    mhand = {int(k): v for k, v in d.get("lines", {}).items()}
                    mauto = {int(k): v for k, v in d.get("auto_lines", {}).items()}
                except Exception:
                    pass
            exp, bidi, _ = file_physics(master)
            res, _ = tracker.track(arr, expected_px=exp, bidi=bidi, **params)
        finally:
            del arr
        pts = curated_points(res, edits, deleted)
        drop = set(deleted)
        mlines = {r["z"]: resolved_line(r, mhand, mauto)
                  for r in res if r["z"] not in drop}
        try:
            with open(cp, "w") as fh:
                json.dump({"stamp": stamp, "anchor": anc,
                           "points": {str(k): list(v) for k, v in pts.items()},
                           "lines": {str(k): v for k, v in mlines.items() if v}}, fh)
        except OSError:
            pass
        return {"points": pts, "anchor": anc, "lines": mlines}


MIN_PAIRS = 40
TOL = 3.0          # px; how close a point must sit to count as agreeing


def track_arrays(pts):
    z = np.array(sorted(pts), dtype=float)
    x = np.array([pts[int(k)][0] for k in z])
    y = np.array([pts[int(k)][1] for k in z])
    return z, x, y


def interp_master(mz, mx, my, tq):
    """Master position at fractional frame times.

    Only interpolates inside a run of consecutive frames — across the gap
    between two scan lines the spot jumps, so there is no position to give.
    """
    n = len(mz)
    ox = np.full(tq.shape, np.nan)
    oy = np.full(tq.shape, np.nan)
    i = np.searchsorted(mz, tq, side="right") - 1
    ok = i >= 0
    ii = np.clip(i, 0, n - 1)
    frac = tq - mz[ii]
    exact = ok & (np.abs(frac) < 1e-9)
    ox[exact] = mx[ii[exact]]
    oy[exact] = my[ii[exact]]
    nx = np.clip(ii + 1, 0, n - 1)
    cont = ok & (ii < n - 1) & (mz[nx] == mz[ii] + 1) & (frac > 0) & (frac < 1)
    f = frac[cont]
    ox[cont] = mx[ii[cont]] * (1 - f) + mx[nx[cont]] * f
    oy[cont] = my[ii[cont]] * (1 - f) + my[nx[cont]] * f
    return ox, oy


def master_runs(mz, mx, my):
    """The master track split into stretches of consecutive frames — one per
    scan line. The spot jumps between them, so nothing may be interpolated
    across a break."""
    brk = np.flatnonzero(np.diff(mz) > 1)
    return list(zip(np.split(mz, brk + 1), np.split(mx, brk + 1),
                    np.split(my, brk + 1)))


def resample(runs, dt, nz):
    """The master track shifted by `dt`, one frame per master point.

    Each master point is given the frame it falls closest to and the position
    it held at that frame, so the whole track carries over: no point is
    dropped and none is doubled up (consecutive master frames always land on
    consecutive frames here). The position comes from interpolating within the
    scan line, which at the two ends of a line means reaching at most half a
    frame past the last sample — far better than rounding the point onto the
    frame grid, which at 700 mm/s would move it up to 7 px.
    """
    pts, src = {}, {}
    for rz, rx, ry in runs:
        n = len(rz)
        for k in range(n):
            t = int(round(rz[k] + dt))
            if not (0 <= t < nz):
                continue
            src[t] = int(rz[k])            # the master frame this came from
            if n == 1:
                pts[t] = (float(rx[0]), float(ry[0]))
                continue
            tq = t - dt
            j = int(np.clip(np.searchsorted(rz, tq, side="right") - 1, 0, n - 2))
            f = tq - rz[j]                      # frames are consecutive here
            pts[t] = (float(rx[j] + f * (rx[j + 1] - rx[j])),
                      float(ry[j] + f * (ry[j + 1] - ry[j])))
    return pts, src


def onset_shift(mz, sz, nz):
    """Whole-frame shift that best overlaps the two laser-on windows."""
    mon = np.zeros(nz, bool)
    son = np.zeros(nz, bool)
    mon[mz[(mz >= 0) & (mz < nz)].astype(int)] = True
    son[sz[(sz >= 0) & (sz < nz)].astype(int)] = True
    coarse = int(round(np.median(sz) - np.median(mz)))
    best, bdz = -1, coarse
    for dz in range(coarse - 200, coarse + 201):
        a = np.roll(mon, dz)
        if dz > 0:
            a[:dz] = False
        elif dz < 0:
            a[dz:] = False
        ov = int((a & son).sum())
        if ov > best:
            best, bdz = ov, dz
    return bdz


def _fit_at(mz, mx, my, sz, sx, sy, dt):
    """Translation that best carries the master onto this file at time lag dt.

    The median is taken over agreeing points only: the sub-file's own track is
    what we are replacing, so a good fraction of it may be wrong, and those
    points must not drag the offset with them.
    """
    qx, qy = interp_master(mz, mx, my, sz - dt)
    ex = sx - qx
    ey = sy - qy
    g = ~np.isnan(ex)
    if int(g.sum()) < MIN_PAIRS:
        return None
    ex, ey = ex[g], ey[g]
    dx, dy = np.median(ex), np.median(ey)
    for _ in range(4):
        inl = np.hypot(ex - dx, ey - dy) < TOL
        if int(inl.sum()) < 20:
            break
        dx, dy = np.median(ex[inl]), np.median(ey[inl])
    d = np.hypot(ex - dx, ey - dy)
    inl = d < TOL
    return {"dt": float(dt), "dx": float(dx), "dy": float(dy),
            "n": int(g.sum()), "inliers": int(inl.sum()),
            "resid": float(np.median(d[inl])) if inl.any() else 9e9}


MIN_BRIGHT = 0.5   # of the frame's peak above background


def validate_points(arr, meta, pts, fmax=None):
    """Split imposed points by whether they land on the spot in *this* file.

    Nothing is discarded on this basis — every master point is imposed. The
    split picks between candidate alignments (see `align_tracks`) and gives the
    status line an honest count of how many points the image does not support.

    The first and last frame of a scan line are a partial exposure — the laser
    switches on or off part-way through — so their front edge depends on where
    within the frame that happened, which differs between two acquisitions.
    Those are the frames that usually land off the spot.
    """
    ny, nx, _ = arr.shape
    bg, thr = meta["bg"], meta["thr_on"]
    keep, drop = {}, []
    for t, (x, y) in pts.items():
        fr = arr[:, :, t]
        pk = float(fmax[t]) if fmax is not None else float(fr.max())
        if pk <= thr:                       # laser off here in this file
            drop.append(t)
            continue
        xi, yi = int(round(x)), int(round(y))
        if not (0 <= xi < nx and 0 <= yi < ny):
            drop.append(t)
            continue
        loc = float(fr[max(0, yi - 1):yi + 2, max(0, xi - 1):xi + 2].max())
        if (loc - bg) / (pk - bg) < MIN_BRIGHT:
            drop.append(t)
        else:
            keep[t] = (x, y)
    return keep, sorted(drop)


ANCHOR_WINDOW = 3.0   # frames either side of the landmark


def align_tracks(mpts, spts, nz, dz0=None):
    """Fit the time lag and translation that carry the master track onto this
    file, leaving the master's displacements untouched.

    Both files run the same scan, so only the trigger delay and the sample's
    placement differ. The lag is fitted to a fraction of a frame: at 500 mm/s
    the spot covers ~9 px per frame, and on a bidirectional scan half a frame
    of timing error throws alternate lines ~5 px in opposite directions, which
    no single translation can absorb.
    """
    if len(mpts) < MIN_PAIRS or len(spts) < MIN_PAIRS:
        return None
    mz, mx, my = track_arrays(mpts)
    sz, sx, sy = track_arrays(spts)
    if dz0 is None:
        dz0 = onset_shift(mz, sz, nz)
        span = 5.0
    else:
        # the landmark fixes the lag to within a frame or so; searching wider
        # lets a badly tracked file drag the fit a long way off (554 landed
        # 130 frames out before this)
        span = ANCHOR_WINDOW
    cands = [c for c in (_fit_at(mz, mx, my, sz, sx, sy, dt)
                         for dt in np.arange(dz0 - span, dz0 + span + 1e-9, 0.02)) if c]
    if not cands:
        return None
    cands.sort(key=lambda c: (-c["inliers"], c["resid"]))
    best = cands[0]

    # On a unidirectional scan a time shift and an along-scan translation are
    # interchangeable, so a whole valley of (dt, dx) fits the track equally
    # well. They are not equivalent in effect: each shifts the imposed points
    # onto different frames, and a branch a frame away runs off the end of
    # every scan line. Hand the near-ties back so the caller can pick the one
    # the images actually support.
    tol = max(3, int(0.02 * best["n"]))
    near = [c for c in cands
            if c["inliers"] >= best["inliers"] - tol and c["resid"] <= best["resid"] + 0.5]
    near.sort(key=lambda c: abs(c["dt"] - dz0))
    short = []
    for c in near:
        if all(abs(c["dt"] - s["dt"]) > 0.15 for s in short):
            short.append(c)
        if len(short) >= 12:
            break
    return best, short


@app.route("/")
def index():
    return send_from_directory("static", "index.html")


@app.route("/api/files")
def files():
    out = []
    for fn in sorted(os.listdir(MASTER_DIR)):
        if fn.lower().endswith((".h5", ".hdf5")):
            out.append({
                "name": fn,
                "size": os.path.getsize(os.path.join(MASTER_DIR, fn)),
                "tags": parse_tags(fn),
                "has_edits": os.path.exists(edits_path(fn)),
            })
    return jsonify(out)


@app.route("/api/family")
def family():
    """Every layer of the selected master file's parameter set: the master
    itself plus its siblings in FAMILY_DIR, ordered by layer index."""
    master = request.args.get("file", "")
    key = family_key(master) if master else None
    entries = [("master", MASTER_DIR, master)] if master else []
    entries += [("family", FAMILY_DIR, fn) for fn in family_index().get(key, [])]
    master_layer = layer_num(master) if master else None
    out = []
    for where, root, fn in entries:
        lay = layer_num(fn)
        # a share copy of the master's own layer would just duplicate it; two
        # different runs of the same layer (e.g. 528/529 L7) are both kept
        if where == "family" and lay is not None and lay == master_layer:
            continue
        try:
            size = os.path.getsize(os.path.join(root, fn))
        except OSError:
            continue
        out.append({"name": fn, "dir": where, "layer": lay, "size": size,
                    "run": run_num(fn), "master": where == "master",
                    "has_edits": os.path.exists(edits_path(fn))})
    out.sort(key=lambda e: (e["layer"] is None, e["layer"] or 0, e["name"]))
    return jsonify({"key": key, "files": out})


def run_track():
    exp, bidi, fps = file_physics(state["file"])
    res, meta = tracker.track(state["arr"], expected_px=exp, bidi=bidi,
                              **state["params"])
    meta["fps"] = fps
    meta["pixel_um"] = PIXEL_UM
    meta["bidi"] = bidi
    state["results"] = res
    state["meta"] = meta


def load_edits():
    p = edits_path(state["file"])
    state["edits"] = {}
    state["accepted"] = []
    state["deleted"] = []
    state["imposed"] = None
    state["lines"] = {}
    state["auto_lines"] = {}
    # condition defaults, so settings never leak in from the previous file
    state["params"] = tuned_params(state["file"])
    if os.path.exists(p):
        try:
            with open(p) as fh:
                data = json.load(fh)
            state["edits"] = {int(k): v for k, v in data.get("edits", {}).items()}
            state["accepted"] = data.get("accepted", [])
            state["deleted"] = data.get("deleted", [])
            state["imposed"] = data.get("imposed")
            state["lines"] = {int(k): v for k, v in data.get("lines", {}).items()}
            state["auto_lines"] = {int(k): v for k, v
                                   in data.get("auto_lines", {}).items()}
            if "params" in data:
                # a file that has been reviewed keeps the settings it was
                # reviewed with — retuning must not move points already checked
                state["params"] = data["params"]
        except Exception:
            pass


def save_edits():
    p = edits_path(state["file"])
    with open(p, "w") as fh:
        json.dump({"edits": state["edits"], "accepted": state["accepted"],
                   "deleted": state["deleted"], "params": state["params"],
                   "imposed": state["imposed"], "lines": state["lines"],
                   "auto_lines": state["auto_lines"]}, fh)


N_LINES = 57


def line_of(r):
    """The scan line a frame belongs to. What the user set wins; then anything
    ⟳ auto-assign filled in; then what the line fit found. A hand-set 0 means
    the point belongs to no line."""
    z = r["z"]
    v = state["lines"].get(z)
    if v is not None:
        return v or None
    return state["auto_lines"].get(z) or r.get("line")


def results_payload():
    """Compact per-frame arrays for the frontend."""
    res = state["results"]
    out = {
        "n": len(res),
        "on": [1 if r["on"] else 0 for r in res],
        "x": [round(r["x"], 2) if r.get("x") is not None and "x" in r else None for r in res],
        "y": [round(r["y"], 2) if r.get("y") is not None and "y" in r else None for r in res],
        "cx": [round(r["cx"], 2) if "cx" in r else None for r in res],
        "cy": [round(r["cy"], 2) if "cy" in r else None for r in res],
        "dirx": [round(r.get("dirx", 0), 3) if r["on"] else None for r in res],
        "diry": [round(r.get("diry", 0), 3) if r["on"] else None for r in res],
        "peak": [r.get("peak") for r in res],
        "area": [r.get("area") for r in res],
        "flags": [r["flags"] for r in res],
        "line": [line_of(r) for r in res],
        "hand_lines": {str(k): v for k, v in state["lines"].items()},
        "auto_lines": {str(k): v for k, v in state["auto_lines"].items()},
        "raw": {str(r["z"]): [round(r["x_raw"], 2), round(r["y_raw"], 2)]
                for r in res if "x_raw" in r},
        "edits": {str(k): v for k, v in state["edits"].items()},
        "accepted": state["accepted"],
        "deleted": state["deleted"],
        "imposed": state["imposed"],
        "master": master_for(state["file"]) if state["file"] else None,
        "meta": state["meta"],
        "params": state["params"],
    }
    return out


@app.route("/api/load", methods=["POST"])
def load():
    fname = request.json["file"]
    where = request.json.get("dir", "master")
    root = DIRS.get(where)
    if root is None:
        return jsonify({"error": "unknown dir"}), 400
    path = os.path.join(root, fname)
    if not os.path.exists(path):
        return jsonify({"error": "not found"}), 404
    fileid = where + "|" + fname
    with lock:
        if state["fileid"] != fileid or state["arr"] is None:
            state["arr"] = tracker.load_stack(path)
            state["file"] = fname
            state["dir"] = where
            state["fileid"] = fileid
            load_edits()
            run_track()
            state["ref"] = find_ref_csv(fname, root)
        payload = results_payload()
        payload["file"] = fname
        payload["dir"] = where
        payload["fileid"] = fileid
        payload["config"] = file_config(fname)
        payload["preheat_offset"] = preheat_offset(fname)
        _m = re.search(r"(\d+)mms", fname)
        payload["condition"] = "%s %s %s" % (file_config(fname) or "?",
                                             scan_of(fname),
                                             _m.group(1) if _m else "?")
        payload["complement"] = complement_master(fname)
        payload["shape"] = list(state["arr"].shape)
        payload["ref"] = state["ref"]
    return jsonify(payload)


@app.route("/api/retrack", methods=["POST"])
def retrack():
    with lock:
        for k in ("on_frac", "blob_frac"):
            if k in request.json:
                state["params"][k] = float(request.json[k])
        if "clean" in request.json:
            state["params"]["clean"] = bool(request.json["clean"])
        run_track()
        save_edits()
        return jsonify(results_payload())


@app.route("/api/frame/<int:z>")
def frame(z):
    arr = state["arr"]
    if arr is None or not (0 <= z < arr.shape[2]):
        return Response(status=404)
    # the f parameter carries the file identity: it keeps the browser HTTP
    # cache from serving another file's frame for the same z, and rejects
    # requests that race a file switch
    f = request.args.get("f")
    if f is not None and f != state["fileid"]:
        return Response(status=409)
    buf = np.ascontiguousarray(arr[:, :, z]).tobytes()
    return Response(buf, mimetype="application/octet-stream",
                    headers={"Cache-Control": "max-age=3600"})


@app.route("/api/point", methods=["POST"])
def point():
    d = request.json
    z = int(d["z"])
    with lock:
        if d.get("clear"):
            state["edits"].pop(z, None)
        else:
            state["edits"][z] = {"x": float(d["x"]), "y": float(d["y"])}
            state["deleted"] = [k for k in state["deleted"] if k != z]
        touch_imposed(z)
        save_edits()
    return jsonify({"ok": True})


@app.route("/api/delete", methods=["POST"])
def delete_points():
    """Remove auto-tracked points (e.g. cooling-phase frames where the
    tracker follows the fading hot spot). Reversible with clear:true."""
    d = request.json
    frames = [int(z) for z in d.get("frames", [])]
    if not frames and "z" in d:
        frames = [int(d["z"])]
    with lock:
        if d.get("clear"):
            drop = set(frames)
            state["deleted"] = [z for z in state["deleted"] if z not in drop]
        else:
            s = set(state["deleted"])
            s.update(frames)
            state["deleted"] = sorted(s)
            for z in frames:               # deletion replaces any manual point
                state["edits"].pop(z, None)
        for z in frames:
            touch_imposed(z)
        save_edits()
    return jsonify({"ok": True, "deleted": state["deleted"]})


@app.route("/api/accept", methods=["POST"])
def accept():
    d = request.json
    z = int(d["z"])
    with lock:
        if d.get("clear"):
            state["accepted"] = [a for a in state["accepted"] if a != z]
        elif z not in state["accepted"]:
            state["accepted"].append(z)
        save_edits()
    return jsonify({"ok": True})


@app.route("/api/impose", methods=["POST"])
def impose():
    """Copy the master file's reviewed track onto this file."""
    d = request.json or {}
    if state["file"] is None or state["results"] is None:
        return jsonify({"error": "no file loaded"}), 404

    if d.get("clear"):
        with lock:
            clear_imposed()
            save_edits()
            return jsonify(results_payload())

    master = master_for(state["file"])
    if master is None:
        return jsonify({"error": "no master file for this parameter set"}), 400
    if master == state["file"]:
        return jsonify({"error": "this is the master file"}), 400

    nz = state["arr"].shape[2]
    with lock:
        # the fit runs against this file's own auto track, so an imposed track
        # already in place is ignored rather than dropped — a failed alignment
        # must leave the current state untouched
        imp = state["imposed"] or {}
        removed = {int(z) for z in imp.get("removed", [])}
        deleted = [z for z in state["deleted"] if z not in removed]
        spts = curated_points(state["results"], {}, deleted)
    md = master_points(master)       # slow on a cold cache — not under `lock`
    mpts, manc, mlines = md["points"], md["anchor"], md["lines"]
    sanc = anchor_of(state["arr"])
    dz0 = anchor_dx = anchor_dy = None
    if manc and sanc:
        dz0 = sanc["z"] - manc["z"]
        anchor_dx = sanc["cx"] - manc["cx"]
        anchor_dy = sanc["cy"] - manc["cy"]
    aligned = align_tracks(mpts, spts, nz, dz0)
    if aligned is not None and dz0 is not None:
        # The refinement reads this file's own track, which is exactly what is
        # unreliable on a badly tracked file. Keep it only where it has real
        # support; otherwise the landmark stands on its own.
        f = aligned[0]
        if f["inliers"] < max(30, 0.2 * f["n"]):
            fit = {"dt": float(dz0), "dx": anchor_dx, "dy": anchor_dy,
                   "n": f["n"], "inliers": f["inliers"], "resid": f["resid"],
                   "from_anchor": True}
            aligned = (fit, [fit])
    if aligned is None:
        if dz0 is None:
            return jsonify({"error": "not enough tracked points to align"}), 400
        # nothing to refine against: take the landmark as it stands
        fit = {"dt": float(dz0), "dx": anchor_dx, "dy": anchor_dy,
               "n": 0, "inliers": 0, "resid": 0.0, "from_anchor": True}
        aligned = (fit, [fit])
    fit, shortlist = aligned
    mz, mx, my = track_arrays(mpts)
    runs = master_runs(mz, mx, my)

    def build(c):
        raw, src = resample(runs, c["dt"], nz)
        pts = {t: (x + c["dx"], y + c["dy"]) for t, (x, y) in raw.items()}
        return min(pts), max(pts), pts, src

    with lock:
        # one pass for the per-frame peaks, reused across every candidate
        fmax = state["arr"].max(axis=(0, 1))
        scored = []
        for c in shortlist:
            lo, hi, pts, src = build(c)
            kept, dropped = validate_points(state["arr"], state["meta"], pts, fmax)
            scored.append((len(kept), -len(dropped), c, lo, hi, pts, len(dropped), src))
        scored.sort(key=lambda s: (-s[0], -s[1]))
        _, _, fit, lo, hi, pts, offspot, src = scored[0]
        dt, dx, dy = fit["dt"], fit["dx"], fit["dy"]
        clear_imposed()
        frames, lineframes = [], []
        for t, (x, y) in sorted(pts.items()):
            state["edits"][t] = {"x": x, "y": y}
            frames.append(t)
            # the master's line number travels with its point
            ln = mlines.get(src.get(t))
            if ln:
                state["lines"][t] = int(ln)
                lineframes.append(t)
        got = set(frames)
        # An imposed track is the master's track and nothing else: every point
        # this file found for itself is dropped unless the master put one on
        # the same frame. That covers the frames inside the master's span it
        # holds no point for, everything past the end of the master's track,
        # and anything this file tracked before the master's track begins.
        # Points placed by hand are not touched — they are not tracking.
        gone = [z for z in spts if z not in got]
        state["deleted"] = sorted(set(state["deleted"]) | set(gone))
        state["accepted"] = [z for z in state["accepted"] if z not in got]
        state["imposed"] = {"master": master,
                            "anchor": None if dz0 is None else
                            {"master_frame": manc["z"], "file_frame": sanc["z"],
                             "dt": dz0, "dx": round(anchor_dx, 2),
                             "dy": round(anchor_dy, 2)},
                            "dt": round(dt, 2),
                            "dx": round(dx, 2), "dy": round(dy, 2),
                            "resid": round(fit["resid"], 2),
                            "pairs": fit["n"], "inliers": fit["inliers"],
                            "from_anchor": bool(fit.get("from_anchor")),
                            "frames": frames, "removed": gone,
                            "lineframes": lineframes,
                            "nlines": len(set(mlines.get(src.get(t))
                                              for t in lineframes)),
                            "offspot": offspot, "span": [lo, hi],
                            "stop": hi}
        save_edits()
        return jsonify(results_payload())


def clear_imposed():
    """Drop an imposed track, leaving this file's own tracking as it was."""
    imp = state["imposed"]
    if not imp:
        return
    for z in imp.get("frames", []):
        state["edits"].pop(int(z), None)
    for z in imp.get("lineframes", []):
        state["lines"].pop(int(z), None)
    gone = {int(z) for z in imp.get("removed", [])}
    state["deleted"] = [z for z in state["deleted"] if z not in gone]
    state["imposed"] = None


MAX_BRIDGE = 6      # frames; longer ambiguous gaps are left alone
MIN_RUN = 3         # points; a shorter stretch is a fragment, not a scan line


def uni_lines(pts):
    """Index the scan lines of a unidirectional file from the laser-off gaps.

    Unidirectional scanning leaves the laser off between lines, so the tracked
    frames already fall into one stretch per line — no velocity or geometry
    fitting needed. Two rules clean up the edges:

      * a stretch shorter than MIN_RUN, or one whose x rises overall, is not a
        scan line (a fragment, or the return sweep), and is dropped;
      * a stretch that resumes at a *lower* x is the same line continuing after
        a dropout, while a real new line restarts at a high x and works its way
        down — so only an upward jump in x opens the next line.

    On the eight reviewed unidirectional masters this returns exactly 57 lines
    each, splitting 19/19/19 across the three geometries.
    """
    zs = sorted(pts)
    if not zs:
        return []
    frags, cur = [], [zs[0]]
    for a, b in zip(zs, zs[1:]):
        if b - a == 1:
            cur.append(b)
        else:
            frags.append(cur)
            cur = [b]
    frags.append(cur)
    frags = [f for f in frags
             if len(f) >= MIN_RUN and pts[f[-1]][0] < pts[f[0]][0]]
    if not frags:
        return []
    lines, cur = [], list(frags[0])
    for f in frags[1:]:
        if pts[f[0]][0] > pts[cur[-1]][0]:
            lines.append(cur)
            cur = list(f)
        else:
            cur += f
    lines.append(cur)
    return lines


TURN_TOL = 1.0      # px; a backward step smaller than this is jitter, not a turn


def bidi_lines(pts):
    """Index the scan lines of a bidirectional file from the zig-zag in x.

    The laser stays on across a turnaround, so gaps do not separate the lines
    here — they separate the three samples. Within a sample the x position
    zig-zags: the first tracked frame starts line 1, the turning point where x
    stops rising (or stops falling) ends it, and the next frame starts the
    following line. A laser-off gap is the jump to the next sample and likewise
    ends a line, with the next tracked frame starting a new one.

    Nothing is merged, so a line can never contain both directions of travel.
    A backward step below TURN_TOL is measurement jitter and is not treated as
    a turn.
    """
    zs = sorted(pts)
    if not zs:
        return []
    lines, cur, d = [], [zs[0]], 0
    for prev, z in zip(zs, zs[1:]):
        if z - prev > 1:                       # laser off: new sample, new line
            lines.append(cur)
            cur = [z]
            d = 0
            continue
        dx = pts[z][0] - pts[prev][0]
        s = 0 if dx == 0 else (1 if dx > 0 else -1)
        if d and s and s != d and abs(dx) > TURN_TOL:
            lines.append(cur)                  # `prev` was the turning point
            cur = [z]
            d = s
        else:
            cur.append(z)
            if s and not d:
                d = s
    lines.append(cur)
    return lines


def auto_assign_lines():
    """Give a line to points the fit left out, guessing only where it is safe.

    Writes to its own store, so nothing set by hand is read back over, and the
    whole thing can be recomputed from scratch on every press.

    Both scan patterns are indexed from scratch, replacing the fit's numbering:
    `uni_lines` reads a unidirectional file straight off the laser-off gaps,
    `bidi_lines` cuts a bidirectional one at the turning points of its zig-zag.
    The gap-bridging below is the fallback for anything neither can segment — a gap bounded by the same line on both sides is a hole and gets
    filled; a gap between two different lines is split by which end each point
    is nearer to; anything longer than MAX_BRIDGE is too ambiguous to guess.
    Frames flagged `flyback` never get a line — the return sweep is not part of
    any scan line, and putting it in one would corrupt the per-line export.
    """
    res = state["results"]
    hand = state["lines"]
    deleted = set(state["deleted"])
    pts, cur, flags = {}, {}, {}
    for r in res:
        z = r["z"]
        if z in deleted:
            continue
        m = state["edits"].get(z)
        if m:
            pts[z] = (float(m["x"]), float(m["y"]))
        elif r.get("x") is not None and "x" in r:
            pts[z] = (float(r["x"]), float(r["y"]))
        else:
            continue
        v = hand.get(z)
        cur[z] = (v or None) if v is not None else r.get("line")
        flags[z] = r["flags"]

    # index every line from scratch, replacing the fit's numbering
    bidi = file_physics(state["file"])[1]
    lines = bidi_lines(pts) if bidi else uni_lines(pts)
    if lines:
        out = {}
        for k, line in enumerate(lines, 1):
            for z in line:
                if z not in hand:
                    out[z] = k
        return out

    zs = sorted(pts)
    n = len(zs)
    out = {}
    i = 0
    while i < n:
        if cur[zs[i]] or zs[i] in hand:
            i += 1
            continue
        j = i
        while j + 1 < n and not cur[zs[j + 1]] and zs[j + 1] not in hand:
            j += 1
        block = [zs[k] for k in range(i, j + 1) if "flyback" not in flags[zs[k]]]
        before = cur[zs[i - 1]] if i > 0 else None
        after = cur[zs[j + 1]] if j + 1 < n else None
        if block and len(block) <= MAX_BRIDGE:
            if before and before == after:
                for z in block:
                    out[z] = before
            elif before and after:
                pa, pb = pts[zs[i - 1]], pts[zs[j + 1]]
                for z in block:
                    x, y = pts[z]
                    da = (x - pa[0]) ** 2 + (y - pa[1]) ** 2
                    db = (x - pb[0]) ** 2 + (y - pb[1]) ** 2
                    out[z] = before if da <= db else after
            elif before or after:
                for z in block:
                    out[z] = before or after
        i = j + 1
    return out


@app.route("/api/autolines", methods=["POST"])
def autolines():
    """Recompute the automatic line filling. Hand assignments are untouched."""
    if state["results"] is None:
        return jsonify({"error": "no file loaded"}), 404
    with lock:
        state["auto_lines"] = auto_assign_lines()
        save_edits()
        payload = results_payload()
        payload["auto_mode"] = "bidi" if file_physics(state["file"])[1] else "uni"
        payload["auto_nlines"] = len(set(state["auto_lines"].values()))
        return jsonify(payload)


@app.route("/api/clearlines", methods=["POST"])
def clear_hand_lines():
    """Drop every line assignment set by hand on this file.

    Line indexing only. The tracked points, the manual point edits, the deleted
    frames, the accepted marks and the imposed-track record are all left
    exactly as they are — this cannot change the tracking.
    """
    if state["results"] is None:
        return jsonify({"error": "no file loaded"}), 404
    with lock:
        n = len(state["lines"])
        state["lines"] = {}
        save_edits()
        payload = results_payload()
        payload["cleared"] = n
        return jsonify(payload)


GLOBAL_VALID = 80.0       # % of the square's pixels that must be readable


def _align_to_master(arr, mpts, manc, nz, fname):
    """(dt, dx, dy) carrying the master track onto this file.

    Same rule as a single impose: the intensity landmark fixes the lag, and the
    file's own track refines it only where it has real support.
    """
    sanc = anchor_of(arr)
    if not (sanc and manc):
        return None
    dz0 = sanc["z"] - manc["z"]
    adx, ady = sanc["cx"] - manc["cx"], sanc["cy"] - manc["cy"]
    exp, bidi, _ = file_physics(fname)
    p = tuned_params(fname)
    try:
        res, _ = tracker.track(arr, expected_px=exp, bidi=bidi, **p)
    except Exception:
        return (float(dz0), adx, ady)
    spts = {r["z"]: (float(r["x"]), float(r["y"]))
            for r in res if r.get("x") is not None and "x" in r}
    aligned = align_tracks(mpts, spts, nz, dz0)
    if aligned is None:
        return (float(dz0), adx, ady)
    f = aligned[0]
    if f["inliers"] < max(30, 0.2 * f["n"]):
        return (float(dz0), adx, ady)
    return (f["dt"], f["dx"], f["dy"])


def global_preheat(master, offset, half=PREHEAT_HALF):
    """Pre-heat counts per master point, pooled over the whole parameter set.

    Every layer gets the master's track projected onto it, a square of
    `2*half+1` pixels is read `offset` frames before the laser reaches each
    point, and the layers that see it clearly are combined. Counts are kept,
    not temperatures, so changing the emissivity afterwards costs nothing.

    The width is recorded in the result, because it is the measurement's own
    footprint: a reading over 5 px and one over 11 px are different quantities,
    and whatever compares them with a simulated region needs to know which it
    has.
    """
    md = master_points(master)
    mpts, manc, mlines = md["points"], md["anchor"], md["lines"]
    if not mpts:
        return {"error": "the master file has no track"}
    mz, mx, my = track_arrays(mpts)
    runs = master_runs(mz, mx, my)
    cfg = file_config(master)
    cal = calibration(cfg)
    lo, hi = cal["lo"], cal["hi"]
    h = half

    key = family_key(master)
    sibs = [(fn, FAMILY_DIR) for fn in family_index().get(key, [])
            if layer_num(fn) != layer_num(master)]
    todo = [(master, MASTER_DIR)] + sorted(sibs)

    pool = {}          # master frame -> [count, ...] from layers that saw it
    seen = []
    mbase = manc["base"] if manc else None
    for fname, root in todo:
        path = os.path.join(root, fname)
        try:
            arr = tracker.load_stack(path)
        except OSError:
            continue
        try:
            ny, nx, nz = arr.shape
            # A layer recorded with different camera settings cannot be pooled:
            # the same count means a different temperature, so its readings are
            # not comparable with the master's. Spotted by the background level
            # (P22's L2 and L3 sit at ~710 against ~1525 for the rest).
            sa = anchor_of(arr)
            if mbase and sa and abs(np.log(max(sa["base"], 1) / max(mbase, 1))) > 0.2:
                seen.append({"file": fname, "dt": None, "points": 0,
                             "skipped": "different camera settings "
                                        "(background %.0f against %.0f)"
                                        % (sa["base"], mbase)})
                continue
            if fname == master:
                dt, dx, dy = 0.0, 0.0, 0.0
            else:
                fit = _align_to_master(arr, mpts, manc, nz, fname)
                if fit is None:
                    continue
                dt, dx, dy = fit
            raw, src = resample(runs, dt, nz)
            used = 0
            for t, (x, y) in raw.items():
                zread = t - offset
                if zread < 0 or zread >= nz:
                    continue
                xi, yi = int(round(x + dx)), int(round(y + dy))
                if not (h <= xi < nx - h and h <= yi < ny - h):
                    continue
                box = arr[yi-h:yi+h+1, xi-h:xi+h+1, zread]
                valid = float(((box >= lo) & (box <= hi)).mean()) * 100.0
                # every reading is kept with the share of pixels that were
                # readable, so the threshold can be moved afterwards without
                # reading the files again
                pool.setdefault(src[t], []).append([round(float(box.mean()), 1),
                                                    round(valid, 1)])
                used += 1
            seen.append({"file": fname, "dt": round(dt, 2), "points": used})
        finally:
            del arr

    # every master point is returned, pooled or not: the first line has to be
    # drawable even where no layer passed the validity test
    out = []
    for zm in sorted(mpts):
        out.append({"frame": int(zm), "x": round(float(mpts[zm][0]), 2),
                    "y": round(float(mpts[zm][1]), 2),
                    "line": mlines.get(zm),
                    "obs": pool.get(zm, [])})
    used = [L for L in seen if not L.get("skipped")]
    return {"master": master, "offset": offset, "config": cfg,
            "layers": seen, "min_valid": GLOBAL_VALID, "points": out,
            "n_layers": len(used), "n_skipped": len(seen) - len(used),
            "half": half, "width_px": 2 * half + 1,
            "format": 2, "stamp": _stamp(master),
            "computed": time.strftime("%Y-%m-%d %H:%M")}


def complement_master(fname):
    """The master of the same run recorded with the other camera setting.

    Same scan pattern, power and speed, HT against LT — `P15` bidi LT 150 W
    700 mm/s pairs with `P16` bidi HT 150 W 700 mm/s.
    """
    cfg = file_config(fname)
    if cfg not in ("HT", "LT"):
        return None
    want = "LT" if cfg == "HT" else "HT"
    scan = "bidi" if re.search(r"bidi", fname, re.I) else "uni"
    w = re.search(r"_(\d+)W_", fname)
    sp = re.search(r"(\d+)mms", fname)
    if not (w and sp):
        return None
    try:
        names = sorted(os.listdir(MASTER_DIR))
    except OSError:
        return None
    for fn in names:
        if not fn.lower().endswith((".h5", ".hdf5")):
            continue
        if file_config(fn) != want:
            continue
        if ("bidi" if re.search(r"bidi", fn, re.I) else "uni") != scan:
            continue
        w2 = re.search(r"_(\d+)W_", fn)
        s2 = re.search(r"(\d+)mms", fn)
        if w2 and s2 and w2.group(1) == w.group(1) and s2.group(1) == sp.group(1):
            return fn
    return None


def saved_widths(master):
    """Widths, in pixels, this master already has a computed set for."""
    out = []
    try:
        names = os.listdir(MASTER_DIR)
    except OSError:
        return out
    for n in names:
        if not n.startswith(master + ".globalpreheat") or not n.endswith(".json"):
            continue
        mid = n[len(master) + len(".globalpreheat"):-len(".json")]
        if mid == "":
            out.append(2 * PREHEAT_HALF + 1)
        elif re.fullmatch(r"\.w\d+", mid):
            out.append(int(mid[2:]))
    return sorted(set(out))


def global_path(master, half=PREHEAT_HALF):
    """Where a computed set is cached, one file per width.

    The width goes in the name because a set computed over a 5 px square and
    one over an 11 px square are different measurements and must not overwrite
    each other - a silent overwrite would leave the viewer plotting one width
    while the controls said another. The default width keeps the original name,
    so every result already on disk stays exactly where it is.
    """
    tag = "" if half == PREHEAT_HALF else ".w%d" % (2 * half + 1)
    return os.path.join(MASTER_DIR, master + ".globalpreheat%s.json" % tag)


@app.route("/api/globalpreheat", methods=["GET", "POST"])
def global_preheat_api():
    """GET returns what was saved for this master, POST computes it afresh.

    Computing reads every file of the parameter set, so the result is written
    next to the master as `<master>.h5.globalpreheat.json` and simply reloaded
    when the file is opened again. Pressing the button recomputes and replaces
    it. Nothing about the open file is touched either way.
    """
    fname = state["file"] or ""
    if request.method == "GET" and request.args.get("file"):
        # the complementary master's result, without opening it
        other = request.args.get("file")
        if other not in os.listdir(MASTER_DIR):
            return jsonify({"available": False})
        fname = other
    elif state["dir"] != "master":
        return jsonify({"error": "open the master file of a set first"}), 400
    if file_config(fname) not in CALIB_FILES:
        return jsonify({"error": "no HT/LT marker in the file name"}), 404
    try:
        half = preheat_half(request.args.get if request.method == "GET"
                            else (request.json or {}).get)
    except (TypeError, ValueError) as e:
        return jsonify({"error": "%s" % e}), 400
    p = global_path(fname, half)

    if request.method == "GET":
        # "nothing saved yet" is an ordinary answer, not a failure. Which
        # widths DO exist is part of the answer, so the page can offer them
        # instead of the user guessing and recomputing for minutes to find out.
        widths = saved_widths(fname)
        if not os.path.exists(p):
            return jsonify({"available": False, "width_px": 2 * half + 1,
                            "widths_px": widths})
        try:
            with open(p) as fh:
                res = json.load(fh)
        except (OSError, ValueError) as e:
            return jsonify({"available": False,
                            "error": "saved result unreadable: %s" % e})
        # the track it was built from may have moved on since
        res["stale"] = res.get("stamp") != _stamp(fname)
        # results written before the per-layer readings were stored cannot have
        # their threshold moved; say so rather than pretending
        res["legacy"] = res.get("format", 1) < 2
        # results written before the width was recorded were all 5 px
        res.setdefault("width_px", 2 * PREHEAT_HALF + 1)
        res["widths_px"] = widths
        return jsonify(res)

    offset = int((request.json or {}).get("offset", preheat_offset(fname)))
    # its own lock: global_preheat calls master_points, which takes master_lock
    # itself, and a plain Lock is not reentrant
    with global_lock:
        res = global_preheat(fname, offset, half)
    if "error" in res:
        return jsonify(res), 400
    try:
        with open(p, "w") as fh:
            json.dump(res, fh)
        res["saved"] = True
    except OSError as e:
        res["saved"] = False
        res["save_error"] = str(e)
    res["stale"] = False
    res["widths_px"] = saved_widths(fname)
    return jsonify(res)


@app.route("/api/preheat")
def preheat():
    """Temperature of the material just before the laser reaches it.

    The 5x5 square sits at the tracked position of frame n but is read out of
    frame n-offset, while the laser is still that many frames away. Raw counts
    throughout — this reads the image and changes nothing about the tracking.
    """
    if state["arr"] is None or state["results"] is None:
        return jsonify({"error": "no file loaded"}), 404
    fname = state["file"] or ""
    cfg = file_config(fname)
    if cfg not in CALIB_FILES:
        return jsonify({"error": "no HT/LT marker in the file name"}), 404
    try:
        off = int(request.args.get("offset", preheat_offset(fname)))
        em = float(request.args.get("em", 0.35))
        half = preheat_half(request.args.get)
        cal = calibration(cfg)
    except (OSError, ValueError) as e:
        return jsonify({"error": "%s" % e}), 404
    lo, hi = cal["lo"], cal["hi"]
    arr = state["arr"]
    ny, nx, nz = arr.shape
    h = half
    counts = [None] * nz
    valid = [None] * nz
    at = [None] * nz                      # where the square sat, for drawing
    drop = set(state["deleted"])
    for r in state["results"]:
        z = r["z"]
        if z in drop or z - off < 0:
            continue
        e = state["edits"].get(z)
        if e:
            x, y = e["x"], e["y"]
        elif r.get("x") is not None and "x" in r:
            x, y = r["x"], r["y"]
        else:
            continue
        xi, yi = int(round(x)), int(round(y))
        if not (h <= xi < nx - h and h <= yi < ny - h):
            continue
        box = arr[yi-h:yi+h+1, xi-h:xi+h+1, z - off]
        counts[z] = float(box.mean())
        valid[z] = round(float(((box >= lo) & (box <= hi)).mean()) * 100, 1)
        at[z] = [xi, yi]
    return jsonify({"offset": off, "em": em, "config": cfg, "half": h,
                    "width_px": 2 * h + 1,
                    "counts": [None if c is None else round(c, 1) for c in counts],
                    "temp": temp_of(cfg, em, counts),
                    "valid": valid, "at": at,
                    "default_offset": preheat_offset(fname)})


@app.route("/api/meltarea")
def melt_area():
    """Pixels above a temperature, per frame.

    The threshold is converted to raw counts once and the stack is compared
    against that, so this measures the image and never touches the tracking.
    """
    if state["arr"] is None:
        return jsonify({"error": "no file loaded"}), 404
    cfg = file_config(state["file"] or "")
    if cfg not in CALIB_FILES:
        return jsonify({"error": "no HT/LT marker in the file name"}), 404
    try:
        em = float(request.args.get("em", 0.35))
        temp = float(request.args.get("temp", 1620))
        thr = count_at_temp(cfg, em, temp)
    except (OSError, ValueError) as e:
        return jsonify({"error": "calibration unavailable: %s" % e}), 404
    mode, label = "melt", "> %.0f °C" % temp
    if thr is None:
        # LT tops out well below melting point — its table only reaches ~941 °C
        # at ε 0.35 — so there the meaningful count is the saturated one: the
        # ceiling of the calibration, above which no temperature can be read.
        cal = calibration(cfg)
        counts, curve = em_curve(cfg, em)
        if temp < curve[0]:
            return jsonify({"error": "%.0f °C is below the %s table (%.0f °C)"
                                     % (temp, cfg, curve[0])}), 400
        thr = cal["hi"]
        mode = "saturated"
        label = "saturated ≥ %.0f cts (%.0f °C, the top of the %s table)" % (
            thr, curve[-1], cfg)
    key = (state["fileid"], round(thr, 1))
    if key not in _melt_cache:
        arr = state["arr"]
        nz = arr.shape[2]
        area = np.empty(nz, dtype=np.int32)
        for a in range(0, nz, 256):          # in slabs, to keep the mask small
            b = min(a + 256, nz)
            area[a:b] = (arr[:, :, a:b] > thr).sum(axis=(0, 1))
        _melt_cache.clear()                  # only the open file is of interest
        _melt_cache[key] = area.tolist()
    return jsonify({"thr": round(thr, 1), "temp": temp, "em": em,
                    "mode": mode, "label": label, "config": cfg,
                    "area": _melt_cache[key]})


@app.route("/api/calibration")
def calibration_api():
    """The count-to-temperature curves for one camera configuration."""
    cfg = request.args.get("config") or file_config(state["file"] or "")
    if cfg not in CALIB_FILES:
        return jsonify({"error": "no HT/LT marker in the file name"}), 404
    try:
        return jsonify(calibration(cfg))
    except (OSError, ValueError) as e:
        return jsonify({"error": "calibration unavailable: %s" % e}), 404


@app.route("/api/line", methods=["POST"])
def set_line():
    """Attach frames to a scan line by hand — for points the line fit left out.

    Line 0 detaches them from every line. `detach` is a second list of frames
    to drop from every line in the same request, so redefining a line's extent
    lands as one atomic change.
    """
    d = request.json or {}
    frames = [int(z) for z in d.get("frames", [])]
    if state["results"] is None:
        return jsonify({"error": "no file loaded"}), 404
    ln = int(d.get("line") or 0)
    if not 0 <= ln <= N_LINES:
        return jsonify({"error": f"line must be 0-{N_LINES}"}), 400
    detach = [int(z) for z in d.get("detach", [])]
    with lock:
        imp = state["imposed"]
        if imp:      # these frames are now the user's, not the imposed track's
            touched = set(frames) | set(detach)
            imp["lineframes"] = [f for f in imp.get("lineframes", [])
                                 if f not in touched]
        for z in detach:                 # first, so a frame in both is kept
            state["lines"][z] = 0
        for z in frames:
            state["lines"][z] = ln
        save_edits()
        return jsonify(results_payload())


@app.route("/api/export")
def export():
    res = state["results"]
    if res is None:
        return Response(status=404)
    out = io.StringIO()
    w = csv.writer(out)
    em = request.args.get("em")
    cfg = file_config(state["file"] or "")
    temps = None
    if em and cfg in CALIB_FILES:
        try:
            temps = dict(zip((r["z"] for r in res),
                             temp_of(cfg, float(em), [r.get("peak") for r in res])))
        except (OSError, ValueError):
            temps = None
    head = ["frame", "slice", "line", "x_front", "y_front", "x_raw", "y_raw",
            "x_centroid", "y_centroid", "peak", "area", "dirx", "diry",
            "flags", "source", "accepted"]
    if temps is not None:
        head.insert(10, "peak_C_em%s" % em)
    w.writerow(head)
    deleted = set(state["deleted"])
    imposed = set((state["imposed"] or {}).get("frames", []))
    for r in res:
        z = r["z"]
        manual = state["edits"].get(z)
        x = manual["x"] if manual else r.get("x")
        y = manual["y"] if manual else r.get("y")
        if x is None and manual is None and not r["on"]:
            continue
        if z in deleted:
            x = y = None
        row_t = [] if temps is None else [temps.get(z, "")]
        w.writerow([z, z + 1, line_of(r) or "",
                    round(x, 2) if x is not None else "",
                    round(y, 2) if y is not None else "",
                    round(r["x_raw"], 2) if "x_raw" in r else "",
                    round(r["y_raw"], 2) if "y_raw" in r else "",
                    round(r["cx"], 2) if "cx" in r else "",
                    round(r["cy"], 2) if "cy" in r else "",
                    r.get("peak", "")] + row_t + [r.get("area", ""),
                    round(r["dirx"], 3) if "dirx" in r else "",
                    round(r["diry"], 3) if "diry" in r else "",
                    ";".join(r["flags"]),
                    "deleted" if z in deleted else "imposed" if z in imposed
                    else "manual" if manual else "auto",
                    1 if z in state["accepted"] else 0])
    name = os.path.splitext(state["file"])[0].replace(" ", "") + "_track.csv"
    return Response(out.getvalue(), mimetype="text/csv",
                    headers={"Content-Disposition": f"attachment; filename={name}"})


@app.route("/api/export_lines")
def export_lines():
    """57-column line array: columns 1-19 big (6 mm), 20-38 medium (4 mm),
    39-57 small (2 mm) geometry; NaN where a line could not be tracked."""
    res = state["results"]
    if res is None:
        return Response(status=404)
    cols = {c: [] for c in range(1, 58)}
    deleted = set(state["deleted"])
    for r in res:
        c = line_of(r)
        if not c or r["z"] in deleted:
            continue
        manual = state["edits"].get(r["z"])
        x = manual["x"] if manual else r.get("x")
        y = manual["y"] if manual else r.get("y")
        if x is not None:
            cols[c].append((x, y))
    nrow = max((len(v) for v in cols.values()), default=0)
    out = io.StringIO()
    w = csv.writer(out)
    w.writerow([f"L{c:02d}_{a}" for c in range(1, 58) for a in ("x", "y")])
    for i in range(nrow):
        row = []
        for c in range(1, 58):
            if i < len(cols[c]):
                row += [round(cols[c][i][0], 2), round(cols[c][i][1], 2)]
            else:
                row += ["NaN", "NaN"]
        w.writerow(row)
    name = os.path.splitext(state["file"])[0].replace(" ", "") + "_lines.csv"
    return Response(out.getvalue(), mimetype="text/csv",
                    headers={"Content-Disposition": f"attachment; filename={name}"})


if __name__ == "__main__":
    print(f"Master files: {MASTER_DIR}")
    print(f"Other layers: {FAMILY_DIR}")
    app.run(host="127.0.0.1", port=PORT, threaded=True)
