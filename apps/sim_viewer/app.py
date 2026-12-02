"""Abaqus top-surface temperature viewer — Flask backend.

Usage:  python3 app.py [sim_root] [cache_root] [port]

Shows the NT11 field on the top surface of the AM simulations under
`FLIR_Imaging_preheating/Simulations/<size>/<condition>/`. The surface is a
regular grid of nodes, so one node is one pixel and the view is the direct
counterpart of a FLIR frame from the same condition.

The `.odb` is not read — that needs an Abaqus licence and none is installed
here. What is read is `nodes_top.csv`, the `writeXYReport` dump beside it, and
because that is 16.6 GB of text it is converted once by `convert_top.py` into

    top_NT11.npy   (ntimes, nx, ny) float32   the surface field
    times.npy      (ntimes,)        float64   output times, s
    x.npy y.npy    the grid axes, mm
    meta.json

which this app memory-maps. A frame is then a slice out of a local file, not a
pass over the share.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..", "..")))
import lpbf_paths

import json
import os
import re
import sys

import numpy as np
from flask import Flask, jsonify, request, send_from_directory, Response

SIM_ROOT = sys.argv[1] if len(sys.argv) > 1 else lpbf_paths.SIM_DIR
CACHE_ROOT = sys.argv[2] if len(sys.argv) > 2 else \
    os.path.join(os.environ.get("LOCALAPPDATA", "."), "FlirSimCache")
PORT = int(sys.argv[3]) if len(sys.argv) > 3 else 8132

SIZES = ["Large", "Medium", "Small"]

app = Flask(__name__, static_folder="static")

_open = {}          # cache key -> memmapped arrays, one entry per condition


def cache_key(size, cond):
    return "%s_%s" % (size, cond)


def cache_dir(size, cond):
    return os.path.join(CACHE_ROOT, cache_key(size, cond))


def sim_dir(size, cond):
    return os.path.join(SIM_ROOT, size, cond)


def event_series(size, cond):
    """The laser trajectory actually used by the job.

    Two event series sit in these folders, `ESL_*` and `ESR_*`, but the deck
    embeds only one under `*Event series, name="Event series-1"`. That copy is
    the one the solver saw, so it is the one read — the loose CSVs may or may
    not match it.
    """
    inp = os.path.join(sim_dir(size, cond), "Job-1.inp")
    rows = []
    try:
        with open(inp, "r", errors="replace") as fh:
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
    return rows


def load(size, cond):
    """Memory-map one converted condition. Nothing is read until a frame is."""
    key = cache_key(size, cond)
    if key in _open:
        return _open[key]
    d = cache_dir(size, cond)
    with open(os.path.join(d, "meta.json")) as fh:
        meta = json.load(fh)
    e = {
        "meta": meta,
        "field": np.load(os.path.join(d, "top_NT11.npy"), mmap_mode="r"),
        "times": np.load(os.path.join(d, "times.npy")),
        "x": np.load(os.path.join(d, "x.npy")),
        "y": np.load(os.path.join(d, "y.npy")),
        "laser": event_series(size, cond),
    }
    _open[key] = e
    return e


@app.route("/api/conditions")
def conditions():
    """Every condition folder found, and whether it has been converted."""
    out = []
    for size in SIZES:
        try:
            names = sorted(os.listdir(os.path.join(SIM_ROOT, size)))
        except OSError:
            continue
        for cond in names:
            sd = sim_dir(size, cond)
            if not os.path.isdir(sd):
                continue
            m = os.path.join(cache_dir(size, cond), "meta.json")
            ready, meta = os.path.exists(m), None
            if ready:
                try:
                    with open(m) as fh:
                        meta = json.load(fh)
                except (OSError, ValueError):
                    ready = False
            w = re.search(r"(\d+)W", cond)
            s = re.search(r"(\d+)mms", cond)
            out.append({
                "size": size, "cond": cond, "key": cache_key(size, cond),
                "label": "%s · %s" % (size, cond.replace("_", " ")),
                "power": int(w.group(1)) if w else None,
                "speed": int(s.group(1)) if s else None,
                "scan": "bidi" if re.search(r"bidi", cond, re.I) else "uni",
                "ready": ready, "meta": meta,
                "has_odb": os.path.exists(os.path.join(sd, "Job-1.odb")),
                "has_csv": os.path.exists(os.path.join(sd, "nodes_top.csv")),
            })
    return jsonify({"root": SIM_ROOT, "cache": CACHE_ROOT, "conditions": out})


@app.route("/api/info")
def info():
    size, cond = request.args.get("size", ""), request.args.get("cond", "")
    try:
        e = load(size, cond)
    except (OSError, ValueError) as ex:
        return jsonify({"error": "not converted: %s" % ex}), 404
    f = e["field"]
    return jsonify({
        "meta": e["meta"],
        "ntimes": int(f.shape[0]), "nx": int(f.shape[1]), "ny": int(f.shape[2]),
        "times": e["times"].tolist(),
        "x": e["x"].tolist(), "y": e["y"].tolist(),
        "laser": e["laser"],
    })


@app.route("/api/frame")
def frame():
    """One time slice as raw little-endian float32, (nx, ny) row-major.

    Raw rather than an image: the browser does the colour mapping, so moving
    the scale costs nothing and the same bytes answer a probe.
    """
    size, cond = request.args.get("size", ""), request.args.get("cond", "")
    try:
        e = load(size, cond)
    except (OSError, ValueError) as ex:
        return jsonify({"error": str(ex)}), 404
    t = int(request.args.get("t", 0))
    f = e["field"]
    if not 0 <= t < f.shape[0]:
        return jsonify({"error": "t out of range"}), 400
    a = np.ascontiguousarray(f[t], dtype="<f4")
    return Response(a.tobytes(), mimetype="application/octet-stream")


@app.route("/api/history")
def history():
    """The whole temperature history of one node — the trace behind a pixel."""
    size, cond = request.args.get("size", ""), request.args.get("cond", "")
    try:
        e = load(size, cond)
    except (OSError, ValueError) as ex:
        return jsonify({"error": str(ex)}), 404
    f = e["field"]
    ix = int(request.args.get("ix", 0))
    iy = int(request.args.get("iy", 0))
    if not (0 <= ix < f.shape[1] and 0 <= iy < f.shape[2]):
        return jsonify({"error": "node out of range"}), 400
    v = np.asarray(f[:, ix, iy], dtype=float)
    return jsonify({"ix": ix, "iy": iy,
                    "x": float(e["x"][ix]), "y": float(e["y"][iy]),
                    "T": [round(t, 2) for t in v.tolist()],
                    "peak": float(v.max()), "peak_t": float(e["times"][v.argmax()])})


@app.route("/api/stats")
def stats():
    """Per-frame min/mean/max, for the scrub bar. Computed once, then cached."""
    size, cond = request.args.get("size", ""), request.args.get("cond", "")
    try:
        e = load(size, cond)
    except (OSError, ValueError) as ex:
        return jsonify({"error": str(ex)}), 404
    if "stats" not in e:
        f = e["field"]
        p = os.path.join(cache_dir(size, cond), "framestats.npy")
        if os.path.exists(p):
            a = np.load(p)
        else:
            a = np.empty((f.shape[0], 3), np.float32)
            for i in range(f.shape[0]):
                fr = np.asarray(f[i])
                a[i] = (fr.min(), fr.mean(), fr.max())
            try:
                np.save(p, a)
            except OSError:
                pass
        e["stats"] = a
    a = e["stats"]
    return jsonify({"min": a[:, 0].tolist(), "mean": a[:, 1].tolist(),
                    "max": a[:, 2].tolist()})


@app.route("/")
def index():
    return send_from_directory("static", "index.html")


if __name__ == "__main__":
    print("simulations  %s" % SIM_ROOT)
    print("cache        %s" % CACHE_ROOT)
    print("open         http://127.0.0.1:%d" % PORT)
    app.run(host="127.0.0.1", port=PORT, debug=False, threaded=True)
