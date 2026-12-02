"""The pre-heat read-out: a square ahead of the laser, pooled over a parameter set.

This is the measurement the paper is built on. It was part of the tracker app until
December 2026; the app is a viewer and no longer offers it, so it lives here, beside
the scripts that use it.

The tracker module stays the reader and the track library underneath: this module
imports its stack loader, its family index and its master-track projection rather than
repeating them. `app` takes its two data directories from `sys.argv` when it is
imported, so argv is neutralised around the import - a caller that has already done
that (every script here does) is unaffected, because the module is then already
loaded.

Nothing here draws or converts to temperature. Counts are what is pooled and stored;
`app.temp_of` converts them afterwards, which is what makes the emissivity free to
change after the fact.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..")))
import lpbf_paths

import os
import sys
import time

import numpy as np

_argv = sys.argv
sys.argv = sys.argv[:1]
try:
    import app
    import tracker
finally:
    sys.argv = _argv

from app import (FAMILY_DIR, MASTER_DIR, align_tracks, anchor_of, calibration,
                 family_index, family_key, file_config, file_physics, layer_num,
                 master_points, master_runs, resample, track_arrays, tuned_params,
                 _stamp)

PREHEAT_HALF = 2          # a 5x5 square, the default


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
