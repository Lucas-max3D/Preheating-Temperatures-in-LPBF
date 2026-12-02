"""FLIR ATS viewer -- Flask backend.

Usage:  python app.py [data_dir] [port]

Serves the .ats sequences in data_dir: a browsable metadata index built from
the file headers alone, and a frame viewer for whichever sequence is opened.

Opening a sequence reads the whole file into memory.  That is deliberate --
on the group share a straight read runs at ~130 MB/s (about 2 s for one of
these 258 MB files) while seeking to individual frames costs ~24 ms each,
which is far too slow to scrub through.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..", "..")))
import lpbf_paths

import csv
import hashlib
import io
import json
import os
import sys
import tempfile
import threading
from collections import OrderedDict

import numpy as np
from flask import Flask, Response, jsonify, request, send_from_directory
from PIL import Image

import atsfile

DATA_DIR = sys.argv[1] if len(sys.argv) > 1 else lpbf_paths.DATA_DIR
PORT = int(sys.argv[2]) if len(sys.argv) > 2 else 8130

# Each open sequence costs about 260 MB of RAM.
MAX_OPEN = int(os.environ.get("ATS_MAX_OPEN", "2"))

# Assumed camera pixel pitch on the sample, matching the laser spot tracker.
PIXEL_UM = 40.0

app = Flask(__name__, static_folder="static")


# ---------------------------------------------------------------------------
# colour maps
# ---------------------------------------------------------------------------

def _build_luts():
    names = ["inferno", "viridis", "magma", "plasma", "turbo", "gray", "hot"]
    luts = {}
    try:
        from matplotlib import colormaps
        for n in names:
            try:
                rgba = colormaps[n](np.linspace(0, 1, 256))
            except KeyError:
                continue
            luts[n] = (rgba[:, :3] * 255).astype(np.uint8)
    except ImportError:
        pass
    if "gray" not in luts:
        g = np.arange(256, dtype=np.uint8)
        luts["gray"] = np.stack([g, g, g], axis=1)
    if "hot" not in luts:
        x = np.linspace(0, 1, 256)
        luts["hot"] = (np.stack([np.clip(x * 3, 0, 1),
                                 np.clip(x * 3 - 1, 0, 1),
                                 np.clip(x * 3 - 2, 0, 1)], axis=1)
                       * 255).astype(np.uint8)
    return luts


LUTS = _build_luts()
DEFAULT_CMAP = "inferno" if "inferno" in LUTS else "gray"


def colorize(img, lo, hi, cmap):
    lut = LUTS.get(cmap, LUTS[DEFAULT_CMAP])
    span = max(float(hi) - float(lo), 1e-9)
    x = (img.astype(np.float32) - float(lo)) * (255.0 / span)
    idx = np.clip(x, 0, 255).astype(np.uint8)
    return lut[idx]


def robust_span(img):
    """Display span of one image, with outliers rejected.

    A few pixels in this data read 65535 on a corrupted readout line; a plain
    min/max would then map the whole real image to black.  The true maximum is
    kept unless it sits far above the 99.9th percentile.
    """
    p001, p999 = np.percentile(img, [0.1, 99.9])
    top = float(img.max())
    hi = float(p999) if (top > 3 * p999 and p999 > 0) else top
    lo = float(p001)
    return lo, max(hi, lo + 1)


def png_response(rgb, cache=True):
    buf = io.BytesIO()
    Image.fromarray(rgb, "RGB").save(buf, "PNG", compress_level=1)
    resp = Response(buf.getvalue(), mimetype="image/png")
    if cache:
        resp.headers["Cache-Control"] = "public, max-age=3600"
    return resp


# ---------------------------------------------------------------------------
# directory index (header reads only)
# ---------------------------------------------------------------------------

class Index:
    def __init__(self, directory):
        self.dir = directory
        self.files = []
        self.done = 0
        self.total = 0
        self.building = False
        self.error = None
        self.lock = threading.Lock()
        self.cache_path = os.path.join(
            tempfile.gettempdir(),
            "ats_viewer_index_%s.json"
            % hashlib.md5(os.path.abspath(directory).encode()).hexdigest()[:12])

    def _load_cache(self):
        try:
            with open(self.cache_path, "r", encoding="utf-8") as f:
                return {e["file"]: e for e in json.load(f)}
        except (OSError, ValueError, KeyError):
            return {}

    def _save_cache(self):
        try:
            with open(self.cache_path, "w", encoding="utf-8") as f:
                json.dump(self.files, f)
        except OSError:
            pass

    def build(self):
        with self.lock:
            if self.building:
                return
            self.building = True
        try:
            names = sorted(n for n in os.listdir(self.dir)
                           if n.lower().endswith(".ats")
                           and os.path.isfile(os.path.join(self.dir, n)))
        except OSError as exc:
            self.error = str(exc)
            self.building = False
            return

        cached = self._load_cache()
        self.total = len(names)
        self.done = 0
        out = []
        for name in names:
            full = os.path.join(self.dir, name)
            try:
                st = os.stat(full)
                hit = cached.get(name)
                if (hit and hit.get("size_bytes") == st.st_size
                        and abs(hit.get("modified", 0) - st.st_mtime) < 1):
                    out.append(hit)
                else:
                    out.append(atsfile.AtsFile(full).header_metadata())
            except (atsfile.AtsError, OSError) as exc:
                out.append({"file": name, "path": full, "error": str(exc),
                            "name_fields": atsfile.parse_name(name)})
            self.done += 1
            self.files = out[:]        # publish progressively
        self.files = out
        self._save_cache()
        self.building = False

    def start(self):
        threading.Thread(target=self.build, daemon=True).start()

    def get(self, name):
        for e in self.files:
            if e["file"] == name:
                return e
        return None


index = Index(DATA_DIR)


# ---------------------------------------------------------------------------
# open sequences
# ---------------------------------------------------------------------------

class Opened:
    """One sequence held in memory, plus everything derived from it."""

    def __init__(self, name, path):
        self.name = name
        self.path = path
        self.state = "loading"
        self.pct = 0.0
        self.error = None
        self.ats = None
        self.ceiling = []
        self.peak_frame = 0
        self.counts = (0, 0)
        self.timing = None
        self.trace = None
        self.auto = None
        self._proj = {}
        self.lock = threading.Lock()

    def load(self):
        try:
            a = atsfile.AtsFile(self.path)
            a.load(progress=lambda d, t: setattr(self, "pct", 100.0 * d / t))
            st = a.stats()
            tm = a.timing()

            # Contrast defaults from a sample of the stack: the low end sits
            # on the unlit plate, the high end just under the hottest pixels
            # so a single saturated speck cannot flatten the whole image.
            sample = a.frames[::max(1, a.n_frames // 128)]
            lo, hi = np.percentile(sample, [1.0, 99.9])
            top = float(st["max"].max())
            self.auto = {"lo": float(lo), "hi": float(max(hi, lo + 1)),
                         "full_lo": float(st["min"].min()), "full_hi": top}

            # Frames touching the 16-bit ceiling.  In this dataset that is a
            # corrupted readout line rather than a genuinely saturated scene,
            # so it is worth calling out separately from the peak counts --
            # and it must not be mistaken for the hottest frame, which is
            # where the viewer opens.
            ceiling = st["max"] >= 65535
            self.ceiling = np.where(ceiling)[0].tolist()
            ok = ~ceiling
            if ok.any():
                self.peak_frame = int(np.where(ceiling, -1, st["max"]).argmax())
                self.counts = (int(st["min"][ok].min()),
                               int(st["max"][ok].max()))
            else:
                self.peak_frame = int(st["max"].argmax())
                self.counts = (int(st["min"].min()), int(st["max"].max()))

            self.timing = tm
            self.trace = {
                "t": tm["times_s"].round(6).tolist(),
                "max": st["max"].tolist(),
                "mean": st["mean"].round(2).tolist(),
                "min": st["min"].tolist(),
            }
            self.ats = a
            self.state = "ready"
            self.pct = 100.0
        except Exception as exc:                    # noqa: BLE001 - report it
            self.error = "%s: %s" % (type(exc).__name__, exc)
            self.state = "error"

    def projection(self, kind):
        with self.lock:
            if kind not in self._proj:
                self._proj[kind] = self.ats.projection(kind)
            return self._proj[kind]

    def release(self):
        if self.ats:
            self.ats.release()
        self._proj = {}


_open = OrderedDict()
_open_lock = threading.Lock()


def get_open(name, create=False):
    with _open_lock:
        item = _open.get(name)
        if item is not None:
            _open.move_to_end(name)
            return item
        if not create:
            return None
        path = os.path.join(DATA_DIR, name)
        if not os.path.isfile(path):
            return None
        item = Opened(name, path)
        _open[name] = item
        while len(_open) > MAX_OPEN:
            _, victim = _open.popitem(last=False)
            victim.release()
    threading.Thread(target=item.load, daemon=True).start()
    return item


def ready(name):
    """The opened sequence, or an error response tuple."""
    item = get_open(name)
    if item is None:
        return None, (jsonify(error="not open: %s" % name), 409)
    if item.state == "error":
        return None, (jsonify(error=item.error), 500)
    if item.state != "ready":
        return None, (jsonify(error="still loading", pct=item.pct), 409)
    return item, None


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def jsonable(obj):
    if isinstance(obj, dict):
        return {k: jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def window(item):
    """Contrast window from the query string, falling back to the auto one."""
    lo = request.args.get("lo", type=float)
    hi = request.args.get("hi", type=float)
    if lo is None:
        lo = item.auto["lo"]
    if hi is None:
        hi = item.auto["hi"]
    return lo, hi


def derived(meta):
    """Numbers worth having that the header only implies."""
    out = {}
    nf = meta.get("name_fields") or {}
    rate = meta.get("nominal_frame_rate_hz")
    speed = nf.get("speed_mm_s")
    if rate and speed:
        out["spot_shift_px_per_frame"] = round(
            speed * 1000.0 / rate / PIXEL_UM, 3)
        out["assumed_pixel_um"] = PIXEL_UM
    if meta.get("width") and meta.get("height"):
        out["field_of_view_mm"] = [
            round(meta["width"] * PIXEL_UM / 1000.0, 2),
            round(meta["height"] * PIXEL_UM / 1000.0, 2)]
    return out


# ---------------------------------------------------------------------------
# routes
# ---------------------------------------------------------------------------

@app.route("/")
def home():
    return send_from_directory(app.static_folder, "index.html")


@app.route("/api/files")
def api_files():
    return jsonify(jsonable({
        "dir": DATA_DIR,
        "building": index.building,
        "done": index.done,
        "total": index.total,
        "error": index.error,
        "cmaps": sorted(LUTS),
        "default_cmap": DEFAULT_CMAP,
        "open": [{"file": k, "state": v.state, "pct": round(v.pct, 1)}
                 for k, v in _open.items()],
        "files": index.files,
    }))


@app.route("/api/rescan", methods=["POST"])
def api_rescan():
    try:
        os.remove(index.cache_path)
    except OSError:
        pass
    index.files = []
    index.start()
    return jsonify(ok=True)


@app.route("/api/meta")
def api_meta():
    name = request.args.get("file", "")
    path = os.path.join(DATA_DIR, name)
    if not os.path.isfile(path):
        return jsonify(error="no such file"), 404
    try:
        meta = atsfile.AtsFile(path).header_metadata()
    except atsfile.AtsError as exc:
        return jsonify(error=str(exc)), 400
    meta["derived"] = derived(meta)

    item = get_open(name)
    if item and item.state == "ready":
        tm = dict(item.timing)
        tm.pop("times_s", None)
        meta["measured"] = tm
        meta["measured"]["counts_min"] = item.counts[0]
        meta["measured"]["counts_max"] = item.counts[1]
        meta["measured"]["peak_frame"] = item.peak_frame
        meta["measured"]["ceiling_frames"] = item.ceiling
        meta["auto_window"] = item.auto
    return jsonify(jsonable(meta))


@app.route("/api/open", methods=["POST"])
def api_open():
    name = (request.get_json(silent=True) or {}).get("file", "")
    item = get_open(name, create=True)
    if item is None:
        return jsonify(error="no such file"), 404
    return jsonify(file=name, state=item.state, pct=round(item.pct, 1))


@app.route("/api/close", methods=["POST"])
def api_close():
    name = (request.get_json(silent=True) or {}).get("file", "")
    with _open_lock:
        item = _open.pop(name, None)
    if item:
        item.release()
    return jsonify(ok=True)


@app.route("/api/state")
def api_state():
    name = request.args.get("file", "")
    item = get_open(name)
    if item is None:
        return jsonify(state="idle")
    out = {"file": name, "state": item.state, "pct": round(item.pct, 1),
           "error": item.error}
    if item.state == "ready":
        a = item.ats
        out.update({
            "width": a.width, "height": a.height, "n_frames": a.n_frames,
            "auto": item.auto,
            "frame_rate_hz": item.timing["frame_rate_hz"],
            "duration_s": round(item.timing["duration_s"], 6),
            "peak_frame": item.peak_frame,
        })
    return jsonify(jsonable(out))


@app.route("/api/luts")
def api_luts():
    """Colour tables, so the browser can map counts to pixels itself."""
    return jsonify({k: v.ravel().tolist() for k, v in LUTS.items()})


def raw_response(arr):
    """Send an image as its raw little-endian buffer plus a shape header."""
    arr = np.ascontiguousarray(arr)
    resp = Response(arr.tobytes(), mimetype="application/octet-stream")
    resp.headers["X-Dtype"] = arr.dtype.name
    resp.headers["X-Shape"] = "%d,%d" % arr.shape
    resp.headers["Cache-Control"] = "public, max-age=3600"
    return resp


@app.route("/api/frame.bin")
def api_frame_bin():
    name = request.args.get("file", "")
    item, err = ready(name)
    if err:
        return err
    i = max(0, min(item.ats.n_frames - 1, request.args.get("i", 0, type=int)))
    return raw_response(item.ats.frame(i))


@app.route("/api/proj.bin")
def api_proj_bin():
    name = request.args.get("file", "")
    item, err = ready(name)
    if err:
        return err
    try:
        img = item.projection(request.args.get("kind", "max"))
    except ValueError as exc:
        return jsonify(error=str(exc)), 400
    return raw_response(img.astype(np.float32))


@app.route("/api/frame.png")
def api_frame_png():
    name = request.args.get("file", "")
    item, err = ready(name)
    if err:
        return err
    i = max(0, min(item.ats.n_frames - 1, request.args.get("i", 0, type=int)))
    lo, hi = window(item)
    cmap = request.args.get("cmap", DEFAULT_CMAP)
    return png_response(colorize(item.ats.frame(i), lo, hi, cmap))


@app.route("/api/proj.png")
def api_proj_png():
    name = request.args.get("file", "")
    item, err = ready(name)
    if err:
        return err
    kind = request.args.get("kind", "max")
    try:
        img = item.projection(kind)
    except ValueError as exc:
        return jsonify(error=str(exc)), 400
    lo = request.args.get("lo", type=float)
    hi = request.args.get("hi", type=float)
    if lo is None or hi is None:
        lo, hi = robust_span(img)
    cmap = request.args.get("cmap", DEFAULT_CMAP)
    return png_response(colorize(img, lo, hi, cmap))


@app.route("/api/trace")
def api_trace():
    name = request.args.get("file", "")
    item, err = ready(name)
    if err:
        return err
    return jsonify(jsonable({
        "trace": item.trace,
        "dropped": item.timing["dropped"],
        "frame_rate_hz": item.timing["frame_rate_hz"],
    }))


@app.route("/api/pixel")
def api_pixel():
    name = request.args.get("file", "")
    item, err = ready(name)
    if err:
        return err
    a = item.ats
    x = max(0, min(a.width - 1, request.args.get("x", 0, type=int)))
    y = max(0, min(a.height - 1, request.args.get("y", 0, type=int)))
    return jsonify(jsonable({
        "x": x, "y": y,
        "values": a.frames[:, y, x].tolist(),
        "t": item.trace["t"],
    }))


@app.route("/api/profile")
def api_profile():
    """Row or column of counts through one frame -- a line cut."""
    name = request.args.get("file", "")
    item, err = ready(name)
    if err:
        return err
    a = item.ats
    i = max(0, min(a.n_frames - 1, request.args.get("i", 0, type=int)))
    frame = a.frame(i)
    axis = request.args.get("axis", "row")
    if axis == "row":
        y = max(0, min(a.height - 1, request.args.get("y", 0, type=int)))
        return jsonify(jsonable({"axis": "row", "at": y,
                                 "values": frame[y, :].tolist()}))
    x = max(0, min(a.width - 1, request.args.get("x", 0, type=int)))
    return jsonify(jsonable({"axis": "col", "at": x,
                             "values": frame[:, x].tolist()}))


@app.route("/api/histogram")
def api_histogram():
    name = request.args.get("file", "")
    item, err = ready(name)
    if err:
        return err
    i = request.args.get("i", type=int)
    data = (item.ats.frame(i) if i is not None
            else item.ats.frames[::max(1, item.ats.n_frames // 64)])
    lo = float(item.auto["full_lo"])
    hi = float(item.auto["full_hi"])
    counts, edges = np.histogram(data, bins=128, range=(lo, max(hi, lo + 1)))
    return jsonify(jsonable({"counts": counts.tolist(),
                             "edges": edges.round(1).tolist()}))


# -- exports ----------------------------------------------------------------

CSV_COLUMNS = [
    ("file", lambda m: m.get("file")),
    ("run", lambda m: m["name_fields"].get("run")),
    ("set", lambda m: m["name_fields"].get("set")),
    ("layer", lambda m: m["name_fields"].get("layer")),
    ("scan", lambda m: m["name_fields"].get("scan")),
    ("range_tag", lambda m: m["name_fields"].get("range_tag")),
    ("power_w", lambda m: m["name_fields"].get("power_w")),
    ("speed_mm_s", lambda m: m["name_fields"].get("speed_mm_s")),
    ("width", lambda m: m.get("width")),
    ("height", lambda m: m.get("height")),
    ("n_frames", lambda m: m.get("n_frames")),
    ("frame_rate_hz", lambda m: m.get("nominal_frame_rate_hz")),
    ("duration_s", lambda m: m.get("nominal_duration_s")),
    ("cal_min_c", lambda m: (m.get("active_preset") or {}).get("t_min_c")),
    ("cal_max_c", lambda m: (m.get("active_preset") or {}).get("t_max_c")),
    ("preset_index", lambda m: (m.get("active_preset") or {}).get("index")),
    ("tag_matches_preset", lambda m: m.get("range_tag_matches_preset")),
    ("camera", lambda m: (m.get("camera") or {}).get("model")),
    ("serial", lambda m: (m.get("camera") or {}).get("serial")),
    ("band_um", lambda m: "-".join(
        str(v) for v in ((m.get("camera") or {}).get("spectral_band_um") or []))),
    ("emissivity", lambda m: (m.get("object_parameters") or {}).get("emissivity")),
    ("distance_m", lambda m: (m.get("object_parameters") or {}).get("distance_m")),
    ("ambient_c", lambda m: (m.get("object_parameters") or {}).get("ambient_c")),
    ("size_bytes", lambda m: m.get("size_bytes")),
    ("error", lambda m: m.get("error")),
]


@app.route("/api/export/metadata.csv")
def api_export_metadata():
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow([c[0] for c in CSV_COLUMNS])
    for meta in index.files:
        meta.setdefault("name_fields", {})
        row = []
        for _, fn in CSV_COLUMNS:
            try:
                row.append(fn(meta))
            except (KeyError, TypeError, AttributeError):
                row.append(None)
        w.writerow(row)
    return Response(buf.getvalue(), mimetype="text/csv", headers={
        "Content-Disposition": 'attachment; filename="ats_metadata.csv"'})


@app.route("/api/export/metadata.json")
def api_export_metadata_json():
    return Response(json.dumps(jsonable(index.files), indent=1),
                    mimetype="application/json", headers={
        "Content-Disposition": 'attachment; filename="ats_metadata.json"'})


@app.route("/api/export/frame.csv")
def api_export_frame():
    name = request.args.get("file", "")
    item, err = ready(name)
    if err:
        return err
    i = max(0, min(item.ats.n_frames - 1, request.args.get("i", 0, type=int)))
    buf = io.StringIO()
    np.savetxt(buf, item.ats.frame(i), fmt="%d", delimiter=",")
    stem = os.path.splitext(name)[0]
    return Response(buf.getvalue(), mimetype="text/csv", headers={
        "Content-Disposition":
            'attachment; filename="%s_frame%05d.csv"' % (stem, i)})


@app.route("/api/export/trace.csv")
def api_export_trace():
    name = request.args.get("file", "")
    item, err = ready(name)
    if err:
        return err
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["frame", "time_s", "min_counts", "mean_counts", "max_counts"])
    tr = item.trace
    for k in range(len(tr["t"])):
        w.writerow([k, tr["t"][k], tr["min"][k], tr["mean"][k], tr["max"][k]])
    stem = os.path.splitext(name)[0]
    return Response(buf.getvalue(), mimetype="text/csv", headers={
        "Content-Disposition": 'attachment; filename="%s_trace.csv"' % stem})


if __name__ == "__main__":
    print("FLIR ATS viewer")
    print("  data dir : %s" % DATA_DIR)
    print("  open at  : http://127.0.0.1:%d" % PORT)
    index.start()
    app.run(host="127.0.0.1", port=PORT, threaded=True, debug=False)
