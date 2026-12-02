"""Pre-heat temperature viewer — Flask backend.

Usage:  python3 app.py [results_dir] [port]

This is the reading half of the laser spot tracker next door. It does no
tracking and opens no image file: everything comes from the
`<master>.h5.globalpreheat.json` results the tracker writes beside its master
files, plus the two calibration tables.

The menu is by **processing condition** — power, speed and scan pattern. Every
run was recorded twice, once with each camera preset (LT 200-600 °C at
2175 fps, HT 500-1200 °C at 1209 fps), so the HT and LT results of one
condition sit under the same entry and are drawn side by side.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..", "..")))
import lpbf_paths

import base64
import binascii
import json
import os
import re
import sys

import numpy as np
from flask import Flask, jsonify, request, send_from_directory, Response

RESULTS_DIR = sys.argv[1] if len(sys.argv) > 1 else lpbf_paths.DATA_DIR
PORT = int(sys.argv[2]) if len(sys.argv) > 2 else 8131

SUFFIX = ".globalpreheat.json"
# The tracker writes one result per pre-heat box width. The default 5 px box
# keeps the original name; any other width is tagged, ".globalpreheat.w11.json",
# so widths never overwrite each other and the viewer can offer whichever exist.
DEFAULT_WIDTH_PX = 5
_WRE = re.compile(r"\.globalpreheat(?:\.w(\d+))?\.json$")


def result_width(fn):
    """Box width in pixels a result was computed at, or None if not a result."""
    m = _WRE.search(fn)
    if not m:
        return None
    return DEFAULT_WIDTH_PX if m.group(1) is None else int(m.group(1))


def master_of(fn):
    m = _WRE.search(fn)
    return fn[:m.start()] if m else fn

app = Flask(__name__, static_folder="static")


# ---------------------------------------------------------------- conditions

def file_config(fname):
    """Which camera preset a file was recorded with."""
    return "HT" if "_HT_" in fname else "LT" if "_LT_" in fname else None


def condition_of(fname):
    """(power W, speed mm/s, scan) — the processing condition.

    Deliberately blind to the HT/LT marker: the preset is a property of the
    camera, not of the process, so both recordings of a run share one key.
    """
    w = re.search(r"_(\d+)W_", fname)
    sp = re.search(r"(\d+)mms", fname)
    if not (w and sp):
        return None
    scan = "bidi" if re.search(r"bidi", fname, re.I) else "uni"
    return int(w.group(1)), int(sp.group(1)), scan


def condition_key(cond):
    return "%dW_%dmms_%s" % cond


def condition_label(cond):
    return "%d W · %d mm/s · %s" % cond


def run_num(name):
    m = re.match(r"\s*(\d+)", name)
    return int(m.group(1)) if m else None


def sample_id(name):
    """The `P17` label of a run, used as a short handle in the header."""
    m = re.search(r"[_\s](P\d+)[_\s]", name)
    return m.group(1) if m else None


def stamp_of(master):
    """The tracker's identity for a master's inputs: the h5 plus its edits.

    Only usable where those files sit beside the results; a directory holding
    nothing but the JSON gets None, and staleness is then not reported rather
    than guessed at.
    """
    h5 = os.path.join(RESULTS_DIR, master)
    if not os.path.exists(h5):
        return None
    ep = h5 + ".track.json"
    return [os.path.getmtime(h5), os.path.getmtime(ep) if os.path.exists(ep) else 0]


# The listing needs a dozen numbers out of each result, but a result is 50-220
# KB of pooled readings. Parse once and keep the summary; the file's mtime and
# size decide when that has to be done again.
_summaries = {}


def summarize(fn):
    path = os.path.join(RESULTS_DIR, fn)
    try:
        st = os.stat(path)
    except OSError:
        return None
    hit = _summaries.get(fn)
    if hit and hit["_st"] == (st.st_mtime, st.st_size):
        return hit
    try:
        with open(path) as fh:
            d = json.load(fh)
    except (OSError, ValueError) as e:
        s = {"_st": (st.st_mtime, st.st_size), "error": str(e)}
        _summaries[fn] = s
        return s
    master = d.get("master") or master_of(fn)
    layers = d.get("layers") or []
    skipped = [L for L in layers if L.get("skipped")]
    s = {
        "_st": (st.st_mtime, st.st_size),
        "result": fn,
        "master": master,
        "run": run_num(master),
        "sample": sample_id(master),
        "config": d.get("config") or file_config(master),
        "offset": d.get("offset"),
        # results written before the width was recorded were all the 5 px box
        "width_px": d.get("width_px") or result_width(fn) or DEFAULT_WIDTH_PX,
        "n_layers": d.get("n_layers", len(layers) - len(skipped)),
        "n_points": len(d.get("points") or []),
        "min_valid": d.get("min_valid"),
        "computed": d.get("computed"),
        "legacy": d.get("format", 1) < 2,
        "size": st.st_size,
        "skipped": [{"file": L["file"], "why": L["skipped"]} for L in skipped],
    }
    stamp = stamp_of(master)
    s["stale"] = None if stamp is None else (d.get("stamp") != stamp)
    _summaries[fn] = s
    return s


def public(s):
    return {k: v for k, v in s.items() if k != "_st"}


def scan_results(width_px=None):
    """Every saved result at one box width, grouped by processing condition.

    A condition normally holds exactly one LT and one HT result. Where a preset
    has more than one — two runs of the same parameter set — the most recently
    computed is the one drawn and the others are listed beside it, so the
    duplicate is visible instead of silently dropped.

    Results computed at different pre-heat box widths are different
    measurements, so they are never mixed into one condition: `width_px` picks
    the set and every width found is reported alongside, so the page can offer
    the choice rather than silently showing one of them.
    """
    try:
        names = sorted(os.listdir(RESULTS_DIR))
    except OSError:
        names = []
    conds = {}
    loose = []
    widths = sorted({w for w in (result_width(fn) for fn in names)
                     if w is not None})
    want = width_px if width_px is not None else (
        DEFAULT_WIDTH_PX if DEFAULT_WIDTH_PX in widths
        else (widths[0] if widths else DEFAULT_WIDTH_PX))
    for fn in names:
        if result_width(fn) != want:
            continue
        s = summarize(fn)
        if s is None or s.get("error"):
            loose.append({"result": fn,
                          "error": (s or {}).get("error", "unreadable")})
            continue
        cond = condition_of(s["master"])
        cfg = s["config"]
        if cond is None or cfg not in ("HT", "LT"):
            loose.append({"result": fn, "master": s["master"],
                          "error": "no power, speed or preset in the name"})
            continue
        conds.setdefault(cond, {}).setdefault(cfg, []).append(s)
    out = []
    for cond in sorted(conds):
        presets, extra = {}, []
        for cfg in ("LT", "HT"):
            got = conds[cond].get(cfg) or []
            got.sort(key=lambda s: (s.get("computed") or "", s["run"] or 0),
                     reverse=True)
            if got:
                presets[cfg] = public(got[0])
                extra += [public(s) for s in got[1:]]
        out.append({"key": condition_key(cond), "label": condition_label(cond),
                    "power": cond[0], "speed": cond[1], "scan": cond[2],
                    "presets": presets, "extra": extra})
    return out, loose, widths, want


@app.route("/api/conditions")
def conditions():
    try:
        w = request.args.get("width_px")
        w = int(w) if w not in (None, "") else None
    except ValueError:
        return jsonify({"error": "width_px must be a whole number"}), 400
    out, loose, widths, used = scan_results(w)
    return jsonify({"dir": RESULTS_DIR, "conditions": out, "unreadable": loose,
                    "widths_px": widths, "width_px": used})


@app.route("/api/result")
def result():
    """One saved result, streamed through untouched.

    Nothing here needs the contents, so the bytes go out as they sit on disk —
    no parse, no re-encode. `name` is checked against the directory listing
    rather than sanitised, so only a file that actually is a result can be
    asked for.
    """
    name = request.args.get("name", "")
    try:
        names = os.listdir(RESULTS_DIR)
    except OSError:
        names = []
    if result_width(name) is None or name not in names:
        return jsonify({"error": "no such result"}), 404
    try:
        with open(os.path.join(RESULTS_DIR, name), "rb") as fh:
            return Response(fh.read(), mimetype="application/json")
    except OSError as e:
        return jsonify({"error": "unreadable: %s" % e}), 404


# --------------------------------------------------------------- calibration
# Same tables and same reduction as the tracker. The count -> temperature step
# itself happens in the browser, so changing the emissivity costs nothing.

CALIB_DIR = lpbf_paths.CALIB_DIR
CALIB_FILES = {"HT": "HighTemperatureCalibration.csv",
               "LT": "LowTemperatureCalibration.csv"}
# The fifth column is 0.6, not the 0.5 it was taken for; same note as in the tracker's
# app.py, and the evidence is in calib_check\README.md beside this file.
CALIB_EM = [0.1, 0.2, 0.3, 0.4, 0.6]
_calib = {}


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


@app.route("/api/calibration")
def calibration_api():
    """The count-to-temperature curves for one camera preset."""
    cfg = request.args.get("config")
    if cfg not in CALIB_FILES:
        return jsonify({"error": "config must be HT or LT"}), 404
    try:
        return jsonify(calibration(cfg))
    except (OSError, ValueError) as e:
        return jsonify({"error": "calibration unavailable: %s" % e}), 404


# ------------------------------------------------------------- simulation
# Figure 13 sets the measurement against the Abaqus runs. The converted top
# surface lives in the same local cache the sim viewer writes, so this reads it
# rather than the 16.6 GB export or the odb.

SIM_ROOT = lpbf_paths.SIM_DIR
SIM_CACHE = os.path.join(os.environ.get("LOCALAPPDATA", "."), "FlirSimCache")
_sim = {}


def sim_events(size, cond):
    """The heat source trajectory the job actually ran, from its own deck.

    Two loose event-series CSVs sit in these folders and only one matches what
    `Job-1.inp` embeds, so the deck is the source of truth. Reaching the block
    means streaming most of a 124 MB file, so the result is cached beside the
    converted field.
    """
    cdir = os.path.join(SIM_CACHE, "%s_%s" % (size, cond))
    cpath = os.path.join(cdir, "events.json")
    if os.path.exists(cpath):
        try:
            with open(cpath) as fh:
                return json.load(fh)
        except (OSError, ValueError):
            pass
    rows = []
    try:
        with open(os.path.join(SIM_ROOT, size, cond, "Job-1.inp"),
                  "r", errors="replace") as fh:
            on = False
            for line in fh:
                if line.startswith("*"):
                    if on:
                        break
                    on = bool(re.match(r"\*Event series,.*MaterialDeposition",
                                       line, re.I))
                    continue
                if on:
                    p = line.strip().split(",")
                    if len(p) >= 5:
                        rows.append([float(v) for v in p[:5]])
    except OSError:
        return []
    if rows:
        try:
            os.makedirs(cdir, exist_ok=True)
            with open(cpath, "w") as fh:
                json.dump(rows, fh)
        except OSError:
            pass
    return rows


def sim_load(size, cond):
    key = "%s_%s" % (size, cond)
    if key in _sim:
        return _sim[key]
    d = os.path.join(SIM_CACHE, key)
    with open(os.path.join(d, "meta.json")) as fh:
        meta = json.load(fh)
    e = {"meta": meta,
         "field": np.load(os.path.join(d, "top_NT11.npy"), mmap_mode="r"),
         "times": np.load(os.path.join(d, "times.npy")),
         "x": np.load(os.path.join(d, "x.npy")),
         "y": np.load(os.path.join(d, "y.npy")),
         "events": sim_events(size, cond)}
    _sim[key] = e
    return e


@app.route("/api/simconditions")
def sim_conditions():
    """Which simulations have been converted and can be read here."""
    out = []
    try:
        names = sorted(os.listdir(SIM_CACHE))
    except OSError:
        names = []
    for n in names:
        m = os.path.join(SIM_CACHE, n, "meta.json")
        if not os.path.exists(m):
            continue
        parts = n.split("_", 1)
        if len(parts) != 2:
            continue
        try:
            with open(m) as fh:
                meta = json.load(fh)
        except (OSError, ValueError):
            continue
        w = re.search(r"(\d+)W", parts[1])
        s = re.search(r"(\d+)mms", parts[1])
        out.append({"key": n, "size": parts[0], "cond": parts[1],
                    "power": int(w.group(1)) if w else None,
                    "speed": int(s.group(1)) if s else None,
                    "scan": "bidi" if re.search(r"bidi", parts[1], re.I) else "uni",
                    "meta": meta, "events": len(sim_events(parts[0], parts[1]))})
    return jsonify({"cache": SIM_CACHE, "sims": out})


@app.route("/api/simpreheat")
def sim_preheat():
    """Simulated pre-heat along each scan vector.

    The deck's trajectory says when the source reaches every point of a line,
    so the pre-heat of that point is the field `lead_ms` before that moment —
    the same quantity the camera measures by reading the square a few frames
    ahead of the laser. Distance is measured from where the line started, which
    for a bidirectional line is its turnaround, matching the experimental
    figures.
    """
    size = request.args.get("size", "Large")
    cond = request.args.get("cond", "")
    try:
        lead = float(request.args.get("lead_ms", "1.0")) / 1000.0
    except ValueError:
        return jsonify({"error": "lead_ms must be a number"}), 400
    try:
        e = sim_load(size, cond)
    except (OSError, ValueError) as ex:
        return jsonify({"error": "not converted: %s" % ex}), 404
    ev = e["events"]
    if not ev:
        return jsonify({"error": "no event series in the deck"}), 404

    F, ts, xs, ys = e["field"], e["times"], e["x"], e["y"]
    out, lines, speeds = [], 0, []
    for i in range(len(ev) - 1):
        t0, x0, y0, _z, P0 = ev[i]
        t1, x1, y1, _z1, _P1 = ev[i+1]
        if P0 <= 0 or t1 <= t0 or y1 == y0:
            continue                      # a jump between lines, not a line
        lines += 1
        speeds.append(abs(y1 - y0) / (t1 - t0))
        ix = int(np.argmin(np.abs(xs - x0)))
        lo, hi = (y0, y1) if y1 > y0 else (y1, y0)
        sel = np.flatnonzero((ys >= lo - 1e-9) & (ys <= hi + 1e-9))
        if not len(sel):
            continue
        yv = ys[sel].astype(float)
        # when the source reaches each of those nodes, and the frame before it
        tarr = t0 + (yv - y0) / (y1 - y0) * (t1 - t0)
        tread = tarr - lead
        col = np.asarray(F[:, ix, :], dtype=np.float64)     # (ntimes, ny)
        k = np.clip(np.searchsorted(ts, tread), 1, len(ts)-1)
        t_a, t_b = ts[k-1], ts[k]
        w = np.where(t_b > t_a, (tread - t_a) / np.maximum(t_b - t_a, 1e-12), 0.0)
        Ta = col[k-1, sel]
        Tb = col[k, sel]
        T = Ta + w * (Tb - Ta) - 273.15                     # K -> degC
        d = np.abs(yv - y0)
        ok = np.isfinite(T) & (tread > ts[0])
        out.append({"line": lines, "x": round(float(x0), 4),
                    "d": [round(float(v), 4) for v in d[ok]],
                    "T": [round(float(v), 2) for v in T[ok]]})
    # The deck's own traverse speed, not the folder name — for this set they
    # disagree by a factor of two, so the name cannot be trusted.
    v = float(np.median(speeds)) if speeds else None
    # A fixed read-ahead lands on the previous pass wherever the lead equals the
    # local hatch return time, 2d/V for a bidirectional line. That puts a
    # spurious peak at d = lead*V/2, and everything inside it is contaminated
    # by the approaching beam rather than being pre-heat.
    d_bad = (lead * v / 2.0) if v else None
    return jsonify({"size": size, "cond": cond, "lead_ms": lead*1000,
                    "n_lines": lines, "lines": out,
                    "v_mms": v, "d_contaminated_mm": d_bad,
                    "units": {"d": "mm", "T": "degC"}})


# -------------------------------------------------------- the simulation set
# 36 Abaqus runs under FlirSimulation. simset.py does the work; these are the
# thin routes over it.

import simset


@app.route("/api/sim2/list")
def sim2_list():
    """`rescan=1` re-walks the share; otherwise the run index is served from
    disk and only the converted-or-not half is recomputed."""
    force = request.args.get("rescan") in ("1", "true", "yes")
    return jsonify({"root": simset.ROOT, "cache": simset.CACHE,
                    "sims": simset.listing(force), "job": simset.job_status(),
                    "scanned": simset.share_index()["scanned"]})


@app.route("/api/sim2/convert", methods=["POST"])
def sim2_convert():
    """Queue conversions. Serial on a worker thread — the cost is the share's
    sequential throughput, so two readers would only make each other seek."""
    d = request.json or {}
    keys = d.get("keys")
    if not keys:
        keys = [s["key"] for s in simset.listing() if not s["ready"]]
    if not simset.start_jobs(keys):
        return jsonify({"error": "a conversion is already running",
                        "job": simset.job_status()}), 409
    return jsonify({"queued": len(keys), "job": simset.job_status()})


@app.route("/api/sim2/job")
def sim2_job():
    return jsonify(simset.job_status())


@app.route("/api/sim2/cancel", methods=["POST"])
def sim2_cancel():
    """Stop after the run in progress — killing mid-run would leave a partial
    array behind, and a run is only a few minutes."""
    return jsonify({"cancelled": simset.cancel_jobs(),
                    "job": simset.job_status()})


@app.route("/api/sim2/info")
def sim2_info():
    size, cond = simset.parts_of(request.args.get("key", ""))
    try:
        e = simset.load(size, cond)
    except (OSError, ValueError) as ex:
        return jsonify({"error": "not converted: %s" % ex}), 404
    return jsonify({"meta": e["meta"], "events": e["events"],
                    "times": e["times"].tolist(),
                    "x": e["x"].tolist(), "y": e["y"].tolist()})


@app.route("/api/sim2/frame")
def sim2_frame():
    """One increment of the top surface, raw little-endian float32 (nx, ny)."""
    size, cond = simset.parts_of(request.args.get("key", ""))
    try:
        e = simset.load(size, cond)
    except (OSError, ValueError) as ex:
        return jsonify({"error": str(ex)}), 404
    try:
        t = int(request.args.get("t", 0))
    except ValueError:
        return jsonify({"error": "t must be an integer"}), 400
    F = e["field"]
    if not 0 <= t < F.shape[0]:
        return jsonify({"error": "t out of range"}), 400
    return Response(np.ascontiguousarray(F[t], dtype="<f4").tobytes(),
                    mimetype="application/octet-stream")


@app.route("/api/sim2/preheat")
def sim2_preheat():
    size, cond = simset.parts_of(request.args.get("key", ""))
    try:
        inc = int(request.args.get("inc_front", 1))
        wid = float(request.args.get("width_um", 250))
        off = float(request.args.get("offset_um", 0))
        dep = float(request.args.get("depth_um", wid / 2.0))
        # Absent or zero means the old behaviour: the region runs to the end of
        # one increment of travel, so its length is 250 um minus the offset.
        lng = request.args.get("length_um", "")
        lng = float(lng) if lng not in ("", "0", "auto") else None
    except ValueError:
        return jsonify({"error": "bad hyper-parameter"}), 400
    stat = request.args.get("stat", "mean")
    fill = request.args.get("fill_300", "1") not in ("0", "false", "no")
    try:
        return jsonify(simset.preheat(size, cond, inc, wid, off, dep, stat,
                                      fill_300=fill, length_um=lng))
    except (OSError, ValueError) as ex:
        return jsonify({"error": "not converted: %s" % ex}), 404


@app.route("/api/sim2/lines")
def sim2_lines():
    """The companion simulation for one measured processing condition, per line.

    The condition view plots measurement against simulation, so this takes the
    measured condition's key - `150W_700mms_bidi` - plus the sample on screen,
    and resolves the simulation itself rather than making the page know that the
    same parameters are written 150 W on one side and 152 W on the other.

    `size` is the sample: a master holds three 19-line samples, big, medium and
    small, which are the 6, 4 and 2 mm vectors that Large, medium and Small
    simulate. Cycling the sample has to cycle the simulation with it.

    Each line comes back as distance from its own start against temperature,
    which for a bidirectional deck is distance from the turnaround: the same
    quantity the measured plots use, so the two overlay directly.
    """
    key = request.args.get("cond", "")
    m = re.match(r"^(\d+)W_(\d+)mms_(bidi|uni)$", key)
    if not m:
        return jsonify({"error": "not a condition key: %r" % key}), 400
    power, speed, scan = int(m.group(1)), int(m.group(2)), m.group(3)
    size = request.args.get("size", "Large")
    if size not in simset.SIZES:
        return jsonify({"error": "unknown sample %r" % size}), 400
    run = simset.companion(power, speed, scan, size)
    if not run:
        return jsonify({"error": "no %s simulation for %s" % (size, key),
                        "cond": key, "size": size}), 404
    if not run.get("ready"):
        return jsonify({"error": "%s is not converted yet" % run["key"],
                        "cond": key, "key": run["key"],
                        "ready": False}), 404
    try:
        inc = int(request.args.get("inc_front", 2))
        wid = float(request.args.get("width_um", 250))
        off = float(request.args.get("offset_um", 0))
        dep = float(request.args.get("depth_um", wid / 2.0))
        lng = request.args.get("length_um", "")
        lng = float(lng) if lng not in ("", "0", "auto") else None
    except ValueError:
        return jsonify({"error": "bad hyper-parameter"}), 400
    stat = request.args.get("stat", "mean")
    fill = request.args.get("fill_300", "1") not in ("0", "false", "no")
    _, cond = simset.parts_of(run["key"])
    try:
        r = simset.preheat(size, cond, inc, wid, off, dep, stat, fill_300=fill,
                           length_um=lng)
    except (OSError, ValueError) as ex:
        return jsonify({"error": str(ex), "cond": key}), 404
    # one entry per scan line, in scan order, each sorted along the line
    by = {}
    for q in r["points"]:
        by.setdefault(q["line"], []).append(q)
    lines = []
    for n in sorted(by):
        pts = sorted(by[n], key=lambda q: q["d_mm"])
        lines.append({"line": n,
                      "d": [q["d_mm"] for q in pts],
                      "T": [q["T"] for q in pts]})
    return jsonify({"cond": key, "key": run["key"], "ready": True,
                    "power": run["power"], "speed": run["speed"],
                    "scan": run["scan"], "size": size,
                    "n_lines": r["n_lines"], "n_points": r["n_points"],
                    "skipped": r["skipped"],
                    "inc_front": inc, "width_um": wid, "offset_um": off,
                    "depth_um": dep, "stat": stat, "length_um": lng,
                    "depth_clipped": r["depth_clipped"],
                    "layers_used": r["layers_used"],
                    "deepest_um": r["deepest_um"],
                    "has_bottom": r["has_bottom"],
                    "fill_300": r["fill_300"], "cold_frac": r["cold_frac"],
                    "fill_frac": r["fill_frac"],
                    "lines": lines})


@app.route("/api/sim2/pairs")
def sim2_pairs():
    """Which enlarged runs exist and whether both halves are converted."""
    return jsonify({"pairs": simset.enlarged_pairs()})


@app.route("/api/sim2/pair")
def sim2_pair():
    """One enlarged run and its ordinary counterpart, as per-line curves.

    Both are read with the same rule, because the comparison is about the
    domain and nothing else. They export the same node patch, so the per-line
    curves land on the same distances and subtract directly.
    """
    key = request.args.get("key", "")
    pair = next((p for p in simset.enlarged_pairs() if p["enlarged"] == key), None)
    if not pair:
        return jsonify({"error": "not an enlarged run: %r" % key}), 404
    if not pair["ready"]:
        return jsonify({"error": "one half is not converted yet",
                        "pair": pair, "ready": False}), 404
    try:
        inc = int(request.args.get("inc_front", 1))
        wid = float(request.args.get("width_um", 250))
        off = float(request.args.get("offset_um", 50))
        dep = float(request.args.get("depth_um", 125))
    except ValueError:
        return jsonify({"error": "bad hyper-parameter"}), 400
    stat = request.args.get("stat", "mean")
    fill = request.args.get("fill_300", "1") not in ("0", "false", "no")
    out = {"pair": pair, "ready": True, "inc_front": inc, "width_um": wid,
           "offset_um": off, "depth_um": dep, "stat": stat, "fill_300": fill}
    for which in ("normal", "enlarged"):
        size, cond = simset.parts_of(pair[which])
        try:
            r = simset.preheat(size, cond, inc, wid, off, dep, stat, fill_300=fill)
        except (OSError, ValueError) as ex:
            return jsonify({"error": "%s: %s" % (which, ex)}), 404
        by = {}
        for q in r["points"]:
            by.setdefault(q["line"], []).append(q)
        lines = []
        for n in sorted(by):
            pts = sorted(by[n], key=lambda q: q["d_mm"])
            lines.append({"line": n, "d": [q["d_mm"] for q in pts],
                          "T": [q["T"] for q in pts]})
        out[which] = {"key": pair[which], "lines": lines,
                      "n_points": r["n_points"], "skipped": r["skipped"],
                      "cold_frac": r["cold_frac"], "fill_frac": r["fill_frac"],
                      "deepest_um": r["deepest_um"],
                      "align": simset.scan_alignment(size, cond)}
    out["aligned"] = all(out[w]["align"].get("ok") for w in ("normal", "enlarged"))
    return jsonify(out)


SCRATCH_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "analysis")


@app.route("/api/bestrule")
def bestrule():
    """The fitted reading rule, as `optimise.py` last wrote it.

    Served rather than hard-coded in the page so that re-running the search
    changes what the button loads, instead of leaving the two to drift apart.
    """
    # Which rule, by name. Whitelisted rather than sanitised: these are the
    # only files this endpoint has any business reading, and a name reduced by
    # a regex would still be a name someone could aim somewhere.
    RULES = {"best": "best_rule.json",
             "matched": "best_rule_matched.json",
             "paper": "rule_paper.json",
             "614": "best_rule_614.json",
             "free": "best_rule_free.json"}
    which = request.args.get("name", "best")
    if which not in RULES:
        return jsonify({"error": "unknown rule %r; have %s"
                        % (which, ", ".join(sorted(RULES)))}), 400
    fp = os.path.join(SCRATCH_DIR, RULES[which])
    if not os.path.exists(fp):
        return jsonify({"error": "%s has not been written yet"
                        % RULES[which]}), 404
    with open(fp) as fh:
        d = json.load(fh)
    d["rule_file"] = RULES[which]
    return jsonify(d)


@app.route("/api/scratch", methods=["POST"])
def scratch():
    """Write one JSON blob into `analysis/` beside the app.

    The page computes the measured side - calibration, hand-over, the whole
    merge - so an analysis that needs those numbers has to get them out of the
    browser, and they are far too bulky to return through a console. The name is
    reduced to a bare stem so nothing can be written outside the folder.
    """
    d = request.get_json(silent=True) or {}
    stem = re.sub(r"[^A-Za-z0-9_-]", "", str(d.get("name", ""))) or "scratch"
    os.makedirs(SCRATCH_DIR, exist_ok=True)
    fp = os.path.join(SCRATCH_DIR, stem + ".json")
    with open(fp, "w") as fh:
        json.dump(d.get("data"), fh)
    return jsonify({"saved": fp, "bytes": os.path.getsize(fp)})


FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")


@app.route("/api/savefig", methods=["POST"])
def savefig():
    """Write one figure PNG into `figures/` beside the app.

    The browser cannot save a file by itself when the page is opened inside a
    sandboxed preview, and these are meant to end up in a manuscript, so the
    canvas is posted here as a data URL and written out. `name` is reduced to a
    bare stem, so nothing can be written outside that directory.
    """
    d = request.json or {}
    stem = re.sub(r"[^A-Za-z0-9_.-]", "", str(d.get("name", ""))) or "figure"
    url = str(d.get("png", ""))
    if not url.startswith("data:image/png;base64,"):
        return jsonify({"error": "expected a PNG data URL"}), 400
    try:
        raw = base64.b64decode(url.split(",", 1)[1], validate=True)
    except (ValueError, binascii.Error) as e:
        return jsonify({"error": "undecodable: %s" % e}), 400
    os.makedirs(FIG_DIR, exist_ok=True)
    path = os.path.join(FIG_DIR, stem + ".png")
    try:
        with open(path, "wb") as fh:
            fh.write(raw)
    except OSError as e:
        return jsonify({"error": str(e)}), 500
    return jsonify({"saved": path, "bytes": len(raw)})


@app.route("/api/savedata", methods=["POST"])
def savedata():
    """Write one figure's data into `figures/` beside its PNG.

    The numbers behind a figure are computed in the browser - the calibration,
    the LT/HT hand-over, the line window - so the only place they exist is the
    page. A figure that ends up in a paper needs its data to travel with it,
    and a canvas PNG cannot carry it. `name` is reduced to a bare stem and the
    extension is whitelisted, so nothing can be written outside the folder.
    """
    d = request.get_json(silent=True) or {}
    stem = re.sub(r"[^A-Za-z0-9_-]", "", str(d.get("name", ""))) or "data"
    ext = str(d.get("ext", "csv")).lower()
    if ext not in ("csv", "json", "txt", "md"):
        return jsonify({"error": "extension must be csv, json, txt or md"}), 400
    text = d.get("text")
    if not isinstance(text, str):
        return jsonify({"error": "expected text"}), 400
    os.makedirs(FIG_DIR, exist_ok=True)
    path = os.path.join(FIG_DIR, "%s.%s" % (stem, ext))
    try:
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
    except OSError as e:
        return jsonify({"error": str(e)}), 500
    return jsonify({"saved": path, "bytes": os.path.getsize(path)})


@app.route("/")
def index():
    return send_from_directory("static", "index.html")


if __name__ == "__main__":
    conds, bad, widths, used = scan_results()
    print("results   %s" % RESULTS_DIR)
    print("%d processing conditions, %d results, %d px pre-heat box%s"
          % (len(conds), sum(len(c["presets"]) + len(c["extra"]) for c in conds),
             used,
             (" (also saved at %s px)"
              % ", ".join(str(w) for w in widths if w != used))
             if len(widths) > 1 else ""))
    if bad:
        print("%d unreadable: %s" % (len(bad), ", ".join(b["result"] for b in bad)))
    print("open      http://127.0.0.1:%d" % PORT)
    app.run(host="127.0.0.1", port=PORT, debug=False, threaded=True)
