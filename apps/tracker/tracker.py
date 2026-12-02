"""Laser spot tracking on thermography HDF5 stacks.

Dataset layout: Thermography (y, x, z) where z is the frame index.
The laser spot is a bright, mostly saturated blob with a thermal tail
behind it. We track the FRONT edge: the furthest point of the blob in
the direction of travel.
"""

import numpy as np
import h5py
from scipy import ndimage

SAT_VALUE = 65535


def load_stack(path):
    """Read the full Thermography dataset as uint16 (y, x, z).

    The dataset is contiguous float64; reading it in y-chunks keeps the
    temporary float64 buffer small (~130 MB) while the result is 256 MB.
    """
    with h5py.File(path, "r") as f:
        d = f["Thermography"]
        ny, nx, nz = d.shape
        out = np.empty((ny, nx, nz), dtype=np.uint16)
        step = 16
        for y0 in range(0, ny, step):
            y1 = min(y0 + step, ny)
            out[y0:y1] = np.clip(d[y0:y1, :, :], 0, 65535).astype(np.uint16)
    return out


def stack_summary(arr):
    """Per-frame max and global stats used for thresholds."""
    fmax = arr.max(axis=(0, 1)).astype(np.float64)
    # ignore fully-zero padding frames at the end
    valid = fmax > 0
    bg = float(np.percentile(fmax[valid], 10)) if valid.any() else 0.0
    high = float(np.percentile(fmax[valid], 98)) if valid.any() else 0.0
    return fmax, bg, high


def track(arr, on_frac=0.55, blob_frac=0.9, min_area=6, expected_px=None,
          bidi=False, clean=True, progress=None, axis_dir=False):
    """Auto-track the laser spot front edge in every frame.

    Returns a list of dicts, one per frame:
      z, on, x, y (front edge), cx, cy (centroid), area, peak,
      dirx, diry (unit travel direction), flags (list of str)
    Frames where the laser is off get on=False and no coordinates.
    """
    ny, nx, nz = arr.shape
    fmax, bg, high = stack_summary(arr)
    thr_on = bg + on_frac * (high - bg)

    results = []
    # ---- pass 1: blob detection + centroid per frame ----
    for z in range(nz):
        r = {"z": z, "on": False, "flags": []}
        results.append(r)
        pk = fmax[z]
        if pk <= thr_on:
            continue
        frame = arr[:, :, z].astype(np.float64)

        n_sat = int((frame == SAT_VALUE).sum())
        if n_sat:
            r["flags"].append("glitch")
            # dead/overflow pixels: remove so they don't hijack the blob
            frame[frame == SAT_VALUE] = 0
            pk = frame.max()
            if pk <= thr_on:
                r["flags"].append("no_spot")
                continue

        thr_blob = bg + blob_frac * (pk - bg)
        mask = frame > thr_blob
        lab, nlab = ndimage.label(mask)
        if nlab == 0:
            r["flags"].append("no_spot")
            continue
        sizes = ndimage.sum_labels(np.ones_like(lab), lab, range(1, nlab + 1))
        order = np.argsort(sizes)[::-1]
        main = order[0] + 1
        area = float(sizes[order[0]])
        if area < min_area:
            r["flags"].append("no_spot")
            continue
        if nlab > 1 and sizes[order[1]] > 0.4 * area and sizes[order[1]] >= min_area:
            r["flags"].append("multi")
        blob = lab == main
        ys, xs = np.nonzero(blob)
        w = frame[ys, xs] - bg
        cx = float((xs * w).sum() / w.sum())
        cy = float((ys * w).sum() / w.sum())
        if xs.min() == 0 or xs.max() == nx - 1 or ys.min() == 0 or ys.max() == ny - 1:
            r["flags"].append("edge")
        r.update(on=True, cx=cx, cy=cy, area=area, peak=float(pk),
                 _ys=ys, _xs=xs)
        if progress and z % 256 == 0:
            progress(z / nz * 0.8)

    # ---- pass 2: travel direction from smoothed centroid motion ----
    on_idx = [i for i, r in enumerate(results) if r["on"]]
    # split into contiguous segments (gap > 3 frames starts a new segment)
    segments = []
    for i in on_idx:
        if segments and i - segments[-1][-1] <= 3:
            segments[-1].append(i)
        else:
            segments.append([i])

    for seg in segments:
        pts = np.array([[results[i]["cx"], results[i]["cy"]] for i in seg])
        n = len(seg)
        vel = np.zeros((n, 2))
        for k in range(n):
            a, b = max(0, k - 2), min(n - 1, k + 2)
            dz = seg[b] - seg[a]
            if dz > 0:
                vel[k] = (pts[b] - pts[a]) / dz
        speed = np.linalg.norm(vel, axis=1)
        med_speed = np.median(speed[speed > 0]) if (speed > 0).any() else 0.0
        last_dir = None
        for k, i in enumerate(seg):
            r = results[i]
            if speed[k] >= max(0.75, 0.25 * med_speed):
                d = vel[k] / speed[k]
                if last_dir is not None and float(np.dot(d, last_dir)) < 0:
                    r["flags"].append("turn")
                last_dir = d
            else:
                d = last_dir
                r["flags"].append("slow")
            if d is None:
                r["flags"].append("no_dir")
                r.update(x=r["cx"], y=r["cy"], dirx=0.0, diry=0.0)
                continue
            if axis_dir:
                # the scan runs along x, so snap the direction to the axis: a
                # noisy y-component otherwise tilts the front edge, worst where
                # the centroid barely moves (the "slow" frames)
                d = np.array([1.0, 0.0]) if d[0] >= 0 else np.array([-1.0, 0.0])
            r["dirx"], r["diry"] = float(d[0]), float(d[1])
            # front edge: blob pixels furthest along the travel direction
            xs, ys = r["_xs"], r["_ys"]
            proj = xs * d[0] + ys * d[1]
            m = proj.max()
            sel = proj > m - 1.0
            r["x"] = float(xs[sel].mean())
            r["y"] = float(ys[sel].mean())
            r["_elong"] = float(m - proj.min())

        # jump flag: front point far from its neighbours' prediction
        fr = np.array([[results[i].get("x", np.nan), results[i].get("y", np.nan)]
                       for i in seg])
        for k in range(1, n):
            dz = seg[k] - seg[k - 1]
            if dz <= 3 and not np.isnan(fr[k]).any() and not np.isnan(fr[k - 1]).any():
                dist = float(np.linalg.norm(fr[k] - fr[k - 1]))
                if dist > max(12.0, 4.0 * med_speed) * dz:
                    results[seg[k]]["flags"].append("jump")

    # ---- pass 3: global-baseline flags (spot size/brightness are file-wide) ----
    elongs = np.array([results[i].get("_elong", np.nan) for i in on_idx])
    peaks = np.array([results[i]["peak"] for i in on_idx])
    med_elong = float(np.nanmedian(elongs)) if not np.all(np.isnan(elongs)) else 0.0
    med_peak = float(np.median(peaks)) if len(peaks) else 0.0
    for i in on_idx:
        r = results[i]
        e = r.get("_elong")
        # elongated: spot merged with still-hot material along the track
        if e is not None and med_elong > 0 and \
                e > max(1.8 * med_elong, med_elong + 7.0):
            r["flags"].append("elongated")
        if med_peak > 0 and r["peak"] < 0.85 * med_peak:
            r["flags"].append("dim")

    # ---- pass 4: scan-line runs, robust per-line fits, physics check ----
    lines_meta = _fit_lines(results, segments, expected_px, bidi, nx, ny)

    # ---- pass 5: geometric consistency cleanup per zone ----
    zone_models = _clean_lines(results, lines_meta, ny) if clean else {}
    for L in lines_meta:
        L.pop("frames", None)

    for r in results:
        r.pop("_ys", None)
        r.pop("_xs", None)
        r.pop("_elong", None)
    if progress:
        progress(1.0)
    meta = {"bg": bg, "high": high, "thr_on": thr_on,
            "n_on": len(on_idx), "n_frames": nz,
            "expected_px": expected_px, "lines": lines_meta,
            "zone_models": zone_models}
    return results, meta


def _split_runs(results, segments, expected_px):
    """Split on-segments into runs at x-direction reversals.

    This separates bidi lines from each other, and in uni files it separates
    lines from the partially-tracked flyback return sweeps. The magnitude
    threshold keeps the small backwards drift of a dimming spot at line ends
    from creating false splits.
    """
    min_step = max(1.5, 0.4 * expected_px) if expected_px else 1.5
    runs = []
    for seg in segments:
        tracked = [i for i in seg if results[i].get("x") is not None]
        if not tracked:
            continue
        xs = np.array([results[i]["x"] for i in tracked])
        cur = [tracked[0]]
        cur_sign = 0.0
        for k in range(1, len(tracked)):
            dx = xs[k] - xs[k - 1]
            s = float(np.sign(dx)) if abs(dx) > min_step else 0.0
            if s != 0 and cur_sign != 0 and s != cur_sign:
                nxt_dx = xs[k + 1] - xs[k] if k + 1 < len(tracked) else dx
                if np.sign(nxt_dx) == s or abs(dx) > 2 * min_step:
                    runs.append(cur)
                    cur = []
                    cur_sign = s
            elif s != 0 and cur_sign == 0:
                cur_sign = s
            cur.append(tracked[k])
        runs.append(cur)
    return runs


def _stitch_runs(results, runs, expected_px):
    """Re-join consecutive runs that belong to the same scan line: same
    direction and y, short gap, and x continues where the previous run ended
    (a mid-line tracking dropout otherwise creates two half-lines)."""
    if not runs:
        return runs
    out = [runs[0]]
    for run in runs[1:]:
        prev = out[-1]
        z_gap = results[run[0]]["z"] - results[prev[-1]]["z"]
        y_prev = np.median([results[i]["y"] for i in prev])
        y_cur = np.median([results[i]["y"] for i in run])
        dx_prev = results[prev[-1]]["x"] - results[prev[0]]["x"]
        dx_cur = results[run[-1]]["x"] - results[run[0]]["x"]
        same_dir = dx_prev * dx_cur >= 0 or len(run) < 3 or len(prev) < 3
        vx = expected_px if expected_px else 6.0
        x_pred = results[prev[-1]]["x"] + np.sign(dx_prev or -1) * vx * z_gap
        x_ok = abs(results[run[0]]["x"] - x_pred) < max(6.0, 1.0 * vx)
        if z_gap <= 8 and abs(y_cur - y_prev) < 2.5 and same_dir and x_ok:
            prev.extend(run)
        else:
            out.append(run)
    return out


def _robust_fit(t, v):
    """Iteratively reweighted linear fit; returns (coeffs, inlier mask)."""
    mask = np.ones(len(t), bool)
    co = np.polyfit(t, v, 1)
    for _ in range(3):
        res = np.abs(v - np.polyval(co, t))
        tol = max(2.5, 2.0 * float(np.median(res[mask])))
        new = res < tol
        if new.sum() < 2:
            break
        co = np.polyfit(t[new], v[new], 1)
        if (new == mask).all():
            mask = new
            break
        mask = new
    return co, mask


def _fit_lines(results, segments, expected_px, bidi, nx, ny):
    """Fit each scan line as constant-velocity motion; correct outlier frames;
    assign each line to one of 57 columns (19 per geometry, big/medium/small)."""
    runs = _split_runs(results, segments, expected_px)
    runs = _stitch_runs(results, runs, expected_px)
    cands = []
    for run in runs:
        if len(run) < 3:
            for i in run:
                results[i]["flags"].append("no_line")
            continue
        t = np.array([results[i]["z"] for i in run], float)
        X = np.array([results[i]["x"] for i in run])
        Y = np.array([results[i]["y"] for i in run])
        cox, mx = _robust_fit(t, X)
        coy, my_ = _robust_fit(t, Y)
        inl = mx & my_
        vx, vy = float(cox[0]), float(coy[0])
        spd = float(np.hypot(vx, vy))
        cands.append({
            "frames": run, "fit": (cox, coy, inl), "z0": int(results[run[0]]["z"]),
            "z1": int(results[run[-1]]["z"]), "n": len(run),
            "vx": round(vx, 3), "vy": round(vy, 3), "speed_px": round(spd, 3),
            "y_med": float(np.median(Y[inl] if inl.any() else Y)),
            "extent": float(X.max() - X.min()),
        })

    # separate real scan lines from flyback return sweeps: a real line moves
    # at roughly the programmed speed, and in uni files only in the dominant
    # scan direction (bidi alternates, so both directions are real there)
    dom = 0.0
    if not bidi:
        w = [c["n"] * c["vx"] for c in cands
             if not expected_px or abs(c["speed_px"] - expected_px) < 0.5 * expected_px]
        dom = float(np.sign(sum(w))) if w else 0.0
    for c in cands:
        c["status"] = "line"
        if expected_px:
            if c["speed_px"] < 0.5 * expected_px:
                c["status"] = "stuck"       # front barely moved: tracker lost it
            elif c["speed_px"] > 1.5 * expected_px:
                c["status"] = "flyback"
        if not bidi and dom != 0 and np.sign(c["vx"]) != dom:
            c["status"] = "flyback"

    good = [c for c in cands if c["status"] == "line"]
    med_speed = float(np.median([c["speed_px"] for c in good])) if good else expected_px
    med_vy = float(np.median([c["vy"] for c in good])) if good else 0.0

    # a "stuck" run whose duration matches its neighbouring lines is a real
    # scan line the tracker could not follow (spot merged with hot material):
    # reconstruct it from the expected scan speed, starting at its first point
    for ci, c in enumerate(cands):
        if c["status"] != "stuck" or not expected_px:
            continue
        neigh = sorted((d for d in cands if d["status"] == "line"),
                       key=lambda d: abs(d["z0"] - c["z0"]))[:4]
        med_n = float(np.median([d["n"] for d in neigh])) if neigh else None
        if med_n is None or abs(c["n"] - med_n) > max(2.0, 0.5 * med_n):
            c["status"] = "lost"
            continue
        if bidi:
            prev = next((d for d in reversed(cands[:ci]) if d["status"] == "line"), None)
            sgn = -np.sign(prev["vx"]) if prev is not None else (dom or -1.0)
        else:
            sgn = dom or -1.0
        spd = med_speed if med_speed else expected_px
        t = np.array([results[i]["z"] for i in c["frames"]], float)
        x0 = results[c["frames"][0]]["x"]
        y0 = results[c["frames"][0]]["y"]
        for k, i in enumerate(c["frames"]):
            r = results[i]
            r["x_raw"], r["y_raw"] = r["x"], r["y"]
            r["x"] = float(np.clip(x0 + sgn * spd * (t[k] - t[0]), 0, nx - 1))
            r["y"] = float(np.clip(y0 + med_vy * (t[k] - t[0]), 0, ny - 1))
            r["flags"] += ["speed", "corrected"]
        c.update(status="reconstructed", vx=round(float(sgn * spd), 3),
                 vy=round(med_vy, 3), speed_px=round(float(spd), 3))

    infos = []
    for c in cands:
        if c["status"] in ("flyback", "lost"):
            flag = "flyback" if c["status"] == "flyback" else "lost"
            for i in c["frames"]:
                results[i]["flags"].append(flag)
            continue
        cox, coy, inl = c.pop("fit")
        if c["status"] == "line":
            t = np.array([results[i]["z"] for i in c["frames"]], float)
            speed_bad = bool(expected_px) and \
                abs(c["speed_px"] - expected_px) > 0.35 * expected_px
            c["speed_bad"] = speed_bad
            for k, i in enumerate(c["frames"]):
                r = results[i]
                if speed_bad:
                    r["flags"].append("speed")
                if not inl[k]:
                    r["x_raw"], r["y_raw"] = r["x"], r["y"]
                    r["x"] = float(np.clip(np.polyval(cox, t[k]), 0, nx - 1))
                    r["y"] = float(np.clip(np.polyval(coy, t[k]), 0, ny - 1))
                    r["flags"].append("corrected")
        else:
            c["speed_bad"] = True
        infos.append(c)

    # zones: big -> medium -> small, separated by a large upward jump in y
    zone = 1
    prev_y = None
    for L in infos:
        if prev_y is not None and L["y_med"] - prev_y > 15:
            zone = min(zone + 1, 3)
        L["zone"] = zone
        prev_y = L["y_med"]

    # line index within a zone: line starts are periodic in time, so the
    # start-frame offset gives the index even when lines in between are
    # missing (a missed line then leaves a gap instead of shifting the rest)
    for z in (1, 2, 3):
        Ls = [L for L in infos if L["zone"] == z]
        if not Ls:
            continue
        z0s = np.array([L["z0"] for L in Ls], float)
        idxs = np.arange(len(Ls))
        if len(Ls) > 2:
            d = np.diff(z0s)
            period = float(np.median(d))
            if period > 1:
                # incremental rounding: a ~2x gap leaves a slot open for the
                # missed line without accumulating drift over the zone
                idxs = np.concatenate([[0], np.cumsum(np.round(d / period))]).astype(int)
        # a short fragment landing on the same slot as a much longer run is
        # a leftover of the same physical line: drop it rather than shift
        slot_owner = {}
        for L, ix in zip(Ls, idxs):
            L["_slot"] = int(ix)
            other = slot_owner.get(L["_slot"])
            if other is None:
                slot_owner[L["_slot"]] = L
            elif L["n"] > 2 * other["n"]:
                other["_drop"] = True
                slot_owner[L["_slot"]] = L
            elif other["n"] > 2 * L["n"]:
                L["_drop"] = True
        # remaining collisions are start-frame jitter between real lines:
        # assign slots monotonically so a duplicate bumps to the next slot
        prev = -1
        for L in Ls:
            if L.pop("_drop", False):
                L["col"] = None
            else:
                ix = max(prev + 1, L.pop("_slot"))
                L["col"] = (z - 1) * 19 + ix + 1 if ix < 19 else None
                prev = ix
            L.pop("_slot", None)
            for i in L["frames"]:
                results[i]["line"] = L["col"]
    for L in infos:
        L.setdefault("col", None)
    return infos


def _clean_lines(results, infos, ny):
    """Geometric consistency cleanup, per zone (sample):
    1. all scan vectors have the same length -> trim points outside the
       consensus x-range of the zone's lines,
    2. lines are parallel -> snap y onto the consensus spatial slope,
    3. subsequent lines step ~-1 px in y -> snap lines whose offset deviates
       from a robust hatch fit of offset vs line index.
    """
    zone_models = {}
    for zn in (1, 2, 3):
        Ls = [L for L in infos if L.get("zone") == zn and L.get("col")]
        if len(Ls) < 3:
            continue
        # 2) consensus spatial slope dy/dx (direction-invariant, so uni and
        # bidi lines can share it)
        slopes = [L["vy"] / L["vx"] for L in Ls if abs(L["vx"]) > 0.3]
        m = float(np.median(slopes)) if slopes else 0.0
        # 1) consensus scan-vector span
        lo = float(np.median([min(results[i]["x"] for i in L["frames"]) for L in Ls]))
        hi = float(np.median([max(results[i]["x"] for i in L["frames"]) for L in Ls]))
        xc = 0.5 * (lo + hi)
        tol = max(4.0, 0.05 * (hi - lo))
        # per-line y offset at the zone centre
        for L in Ls:
            y0s = [results[i]["y"] - m * (results[i]["x"] - xc) for i in L["frames"]]
            L["_y0"] = float(np.median(y0s))
        # 3) hatch model: offset vs line index, expected ~ -1 px per line
        ks = np.array([(L["col"] - 1) % 19 for L in Ls], float)
        y0s = np.array([L["_y0"] for L in Ls])
        difs = np.diff(y0s) / np.diff(ks)
        step = float(np.median(difs)) if len(difs) else -1.0
        if not -2.0 <= step <= -0.3:
            step = -1.0
        b = float(np.median(y0s - step * ks))
        zone_models[zn] = {"slope": round(m, 4), "hatch_step": round(step, 3),
                           "y0": round(b, 2), "x_lo": round(lo, 1),
                           "x_hi": round(hi, 1), "tol": round(tol, 1)}
        for L, k in zip(Ls, ks):
            y0_fit = b + step * k
            y_base = y0_fit if abs(L["_y0"] - y0_fit) > 1.5 else L["_y0"]
            n_trim = 0
            for i in L["frames"]:
                r = results[i]
                if r["x"] < lo - tol or r["x"] > hi + tol:
                    r["line"] = None
                    r["flags"].append("trim")
                    n_trim += 1
                    continue
                y_clean = y_base + m * (r["x"] - xc)
                if abs(r["y"] - y_clean) > 1.5:
                    r.setdefault("y_raw", r["y"])
                    r["y"] = float(np.clip(y_clean, 0, ny - 1))
                    r["flags"].append("align")
            L["n_trim"] = n_trim
            L["y0"] = round(float(y_base), 2)
            L.pop("_y0", None)
    return zone_models
