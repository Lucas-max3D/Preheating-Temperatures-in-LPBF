"""How much the pre-heat reading changes when it is taken one frame earlier.

    python preheat_lead.py                 every master, shifts -1, 0, +1 frames
    python preheat_lead.py --shifts -2,2   other shifts (reach permitting)
    python preheat_lead.py --width 9       box width in camera pixels (default 9)
    python preheat_lead.py --check         reproduce shift 0 and compare with the
                                           viewer's own export of the same readings

Why this exists
---------------
The window is read `dn` frames before the laser arrives, and `dn` is an integer in each
preset's own clock: 3 frames at 500 mm/s and 2 at 700 mm/s on LT (2175 Hz), 2 frames on
HT unidirectional and 1 at a bidirectional turnaround (1209 Hz). In time that is 1.38,
0.92, 1.65 and 0.83 ms - the same nominal quantity read at leads that differ by a factor
of two, and the differences line up with scan speed, which is also what sets the HRT. The
material is still cooling at the moment of reading, so a longer lead reads hotter, and the
question is by how much: that number decides whether the heterogeneous lead matters for
the comparison with the simulation and for the HRT relation.

The simulation answers it on its own side (export_sim_endmodes.py timed, 40 K/ms on
average over the 36 cases, 12 K/ms on 6 mm vectors and 79 K/ms on 2 mm ones). This script
answers it on the measurement's side, which is the independent check.

How a different lead is read without touching the share
-------------------------------------------------------
The box cache holds a 25x25 px square per tracked point, cut at that condition's own
read-out frame. The square wanted for a lead one frame longer is a square at the SAME
place one frame EARLIER - and that frame is the read-out frame of the previous tracked
point, whose cached square is centred one inter-frame step back along the track. So the
reading at a longer lead is a sub-square of a square already cached: it is exact, not
interpolated, and it costs no I/O.

The reach is the limit. The centre has to move by the inter-frame step, 5.5 px at 500
mm/s and 7.7 px at 700 mm/s on LT, and the 9x9 box needs 4 px of margin on top of that,
against the 12 px the cache holds. LT therefore reaches one frame either way; HT, whose
frames are 1.8x longer and whose step is 9.9 and 13.8 px, does not reach at all at this
width. HT carries 12 % of the readings of lines 6-14 - 26 % of the bidirectional ones and
1 % of the unidirectional - so this measures the lead sensitivity of the LT data, which is
where the speed-dependent part of the lead sits anyway.

What is written
---------------
analysis/lead_measured.json, with the per-point difference pooled per case the way the
measurement is pooled everywhere else: a layer counts only if at least 80 % of the box is
inside the calibrated range, the layers are pooled on counts by their median, the median
is converted at the adopted emissivity, and the points of lines 6-14 are pooled by their
median. Both leads are read over the same layers of the same points, so what comes out is
a paired difference and nothing else moves.
"""

import os as _os
import sys as _sys
_sys.path.insert(0, _os.path.abspath(_os.path.join(
    _os.path.dirname(_os.path.abspath(__file__)), "..")))
import lpbf_paths

import json
import os
import sys
import time

import numpy as np

# see preheat_boxes: `app` takes its directories from sys.argv at import time
ARGS = sys.argv[1:]
sys.argv = sys.argv[:1]

import app
import preheat
import preheat_boxes as pb

PX_UM = 42.0
EM = 0.35                      # the adopted emissivity
FPS = {"LT": 2175.0, "HT": 1209.0}
OUT = os.path.join(lpbf_paths.ANALYSIS_DIR, "lead_measured.json")
LINE_LO, LINE_HI = 6, 14       # within a sample, as everywhere else
CENTRAL = (0.25, 0.75)         # the central half of the vector


def arg(name, default):
    for i, a in enumerate(ARGS):
        if a == name and i + 1 < len(ARGS):
            return ARGS[i + 1]
    return default


def step_px(d):
    """Inter-frame step of the tracked front, in pixels, from the master track.

    Taken per scan line as the whole displacement over the whole frame span, not as a
    median of consecutive differences: the tracker occasionally reports the same position
    in two successive frames, and a median over single steps reads 5-10 % low because of
    it. The lines are constant-velocity by construction (Appendix B of the paper), so the
    span is the better estimate of the step that the cache reach depends on.
    """
    fr, mx, my, ln = d["frame"], d["mx"], d["my"], d["line"]
    by = {}
    for i in range(len(fr)):
        if int(ln[i]) > 0:
            by.setdefault(int(ln[i]), []).append(i)
    s = []
    for pts in by.values():
        if len(pts) < 4:
            continue
        a, b = pts[0], pts[-1]
        df = int(fr[b]) - int(fr[a])
        if df > 0:
            s.append(float(np.hypot(mx[b] - mx[a], my[b] - my[a])) / df)
    return float(np.median(s)) if s else float("nan")


def readings(d, half, shift, cal):
    """{point index: {layer: (box mean count, valid %)}} read `shift` frames earlier.

    shift > 0 is a longer lead, i.e. earlier in time and further from the laser.
    """
    lo, hi = cal["lo"], cal["hi"]
    c = pb.BOX_HALF
    ny, nx = d["meta"]["shape"][0], d["meta"]["shape"][1]
    fr, ln = d["frame"], d["line"]
    at = {int(fr[i]): i for i in range(len(fr))}
    nl, npts = d["used"].shape
    out = {}
    lost = {"no frame": 0, "reach": 0, "unused": 0, "edge": 0, "pad": 0}
    for i in range(npts):
        j = at.get(int(fr[i]) - int(shift))
        if j is None or int(ln[j]) != int(ln[i]) or int(ln[i]) <= 0:
            lost["no frame"] += 1
            continue
        per = {}
        for l in range(nl):
            if str(d["skip"][l]):
                continue
            if not (d["used"][l, i] and d["used"][l, j]):
                lost["unused"] += 1
                continue
            xi, yi = int(d["xi"][l, i]), int(d["yi"][l, i])
            if not (half <= xi < nx - half and half <= yi < ny - half):
                lost["edge"] += 1
                continue
            ox = xi - int(d["xi"][l, j])
            oy = yi - int(d["yi"][l, j])
            if abs(ox) + half > c or abs(oy) + half > c:
                lost["reach"] += 1
                continue
            box = d["boxes"][l, j][c + oy - half:c + oy + half + 1,
                                   c + ox - half:c + ox + half + 1]
            if box.size != (2 * half + 1) ** 2 or not box.all():
                lost["pad"] += 1          # a zero is cache padding, not a count
                continue
            per[l] = (float(box.mean()),
                      float(((box >= lo) & (box <= hi)).mean()) * 100.0)
        if per:
            out[i] = per
    return out, lost


def pooled(per, layers, cfg):
    """The measurement's own pooling: median over the retained layers, on counts."""
    v = sorted(per[l][0] for l in layers)
    if not v:
        return None
    med = v[len(v) >> 1]
    t = app.temp_of(cfg, EM, [med])[0]
    return None if t is None else (med, t)


def frac_along(d, idx):
    """Fractional position along its own scan line, per point index."""
    mx, my, ln = d["mx"], d["my"], d["line"]
    by = {}
    for i in idx:
        by.setdefault(int(ln[i]), []).append(i)
    out = {}
    for line, pts in by.items():
        x0, y0 = float(mx[pts[0]]), float(my[pts[0]])
        s = {i: float(np.hypot(mx[i] - x0, my[i] - y0)) for i in pts}
        lo, hi = min(s.values()), max(s.values())
        span = hi - lo
        for i in pts:
            out[i] = (s[i] - lo) / span if span > 1e-9 else 0.0
    return out


def main():
    width = int(arg("--width", 9))
    half = (width - 1) // 2
    shifts = [int(v) for v in arg("--shifts", "-1,0,1").split(",")]
    masters = [m for m, _ in pb.masters_with_results()
               if os.path.exists(pb.cache_path(m))]
    print("masters %d   box %d px   shifts %s   emissivity %.3f"
          % (len(masters), width, shifts, EM))
    print("")
    res = {"width_px": width, "emissivity": EM, "shifts": shifts,
           "line_window": [LINE_LO, LINE_HI], "central": list(CENTRAL),
           "frame_rate_hz": FPS, "masters": {}}
    t0 = time.time()
    for m in masters:
        d = pb.load_cache_for(m) if hasattr(pb, "load_cache_for") else load_cache(m)
        cfg = d["meta"]["config"]
        cal = app.calibration(cfg)
        ms = 1000.0 / FPS[cfg]
        stp = step_px(d)
        dn = d["meta"]["offset"]
        got = {}
        lost = {}
        for sh in shifts:
            got[sh], lost[sh] = readings(d, half, sh, cal)
        base = got[0]
        zones = {}
        fa = frac_along(d, list(base))
        for zi in range(3):
            lo_l, hi_l = zi * 19 + LINE_LO, zi * 19 + LINE_HI
            rows = {sh: [] for sh in shifts if sh != 0}
            n_pts = 0
            for i in base:
                line = int(d["line"][i])
                if not (lo_l <= line <= hi_l):
                    continue
                f = fa.get(i, -1.0)
                if not (CENTRAL[0] <= f <= CENTRAL[1]):
                    continue
                ok0 = {l for l, (_, v) in base[i].items() if v >= preheat.GLOBAL_VALID}
                if not ok0:
                    continue
                n_pts += 1
                for sh in rows:
                    if i not in got[sh]:
                        continue
                    ok1 = {l for l, (_, v) in got[sh][i].items()
                           if v >= preheat.GLOBAL_VALID}
                    both = ok0 & ok1
                    if not both:
                        continue
                    a = pooled(base[i], both, cfg)
                    b = pooled(got[sh][i], both, cfg)
                    if a and b:
                        rows[sh].append((b[1] - a[1], b[0] - a[0], len(both)))
            z = {"points": n_pts}
            for sh, v in rows.items():
                if not v:
                    z["shift%+d" % sh] = None
                    continue
                dT = np.array([q[0] for q in v])
                dC = np.array([q[1] for q in v])
                z["shift%+d" % sh] = {
                    "paired_points": len(v),
                    "dT_median": float(np.median(dT)),
                    "dT_mean": float(dT.mean()), "dT_sd": float(dT.std()),
                    "dcount_median": float(np.median(dC)),
                    "per_ms_median": float(np.median(dT) / (sh * ms)),
                    "layers_median": float(np.median([q[2] for q in v]))}
            zones[zi] = z
        res["masters"][m] = {"config": cfg, "dn": dn, "frame_ms": ms,
                             "step_px": stp,
                             "step_um": stp * PX_UM,
                             "lead_ms": dn * ms,
                             "lead_um": dn * stp * PX_UM,
                             "zones": zones,
                             "dropped": {str(k): v for k, v in lost.items()}}
        g = []
        for zi in range(3):
            q = zones[zi].get("shift+1")
            g.append("%+6.1f" % q["per_ms_median"] if q else "     -")
        print("  %-54s %s  %s  step %4.1f px  lead %.2f ms   K/ms 6mm %s 4mm %s 2mm %s"
              % (m[:54], cfg, "dn=%d" % dn, stp, dn * ms, g[0], g[1], g[2]), flush=True)
    with open(os.path.abspath(OUT), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(res, fh, indent=1)
    print("")
    print("wrote %s in %.0f s" % (os.path.abspath(OUT), time.time() - t0))


def load_cache(master):
    with np.load(pb.cache_path(master), allow_pickle=False) as z:
        d = {k: z[k] for k in z.files}
    d["meta"] = json.loads(str(d["meta"][0]))
    return d


if __name__ == "__main__":
    main()
