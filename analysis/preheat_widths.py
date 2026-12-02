"""Write a pre-heat result for every box width, out of the cached boxes.

    python preheat_widths.py --verify        reproduce 5 px and check it
    python preheat_widths.py                 write the whole width ladder
    python preheat_widths.py --widths 3,5,9  write only these

Reads `preheat_boxes.py`'s cache and writes exactly the files the tracker
writes - `<master>.globalpreheat.w<N>.json`, format 2 - so the viewer and the
optimiser cannot tell the two routes apart. The default 5 px width keeps the
plain `.globalpreheat.json` name and is therefore **never written here**: that
file is the measurement everything already fitted against, and rewriting it
from a different code path is not worth the risk. `--verify` reproduces it in
memory and compares instead, which is the real check that this route and the
tracker's agree.

The ladder is in camera pixels and must be odd, because the square centres on
the tracked pixel. At 42 um per pixel:

      1 px =   42 um    one pixel, the finest footprint the camera has
      3 px =  126 um    about 2.5 hatch spacings
      5 px =  210 um    the default, about 4 hatches
      7 px =  294 um
      9 px =  378 um    about the diffusion radius over a hatch return
     11 px =  462 um    the widest box that still fits inside the sample for
                        every line of the 6-14 window
     13 px =  546 um    starts to overhang the sample on the window edge lines
     15 px =  630 um    the width the unconstrained fit preferred
     19 px =  798 um
     25 px = 1050 um    wider than the 1 mm sample: both sides are reading
                        material that is not there

A point contributes to a width only where that width fits inside the frame -
`h <= xi < nx - h`, the same test the tracker applies - so a wide box does not
quietly read a clipped square.
"""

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

PX_UM = 42.0              # camera pixel on the sample, as instructed
LADDER = [1, 3, 5, 7, 9, 11, 13, 15, 19, 25]


def load_cache(master):
    with np.load(pb.cache_path(master), allow_pickle=False) as z:
        d = {k: z[k] for k in z.files}
    d["meta"] = json.loads(str(d["meta"][0]))
    return d


def result_for(d, half):
    """The tracker's own result structure, for one box width.

    The reduction is the tracker's, line for line: the mean count over the
    square, the share of its pixels inside the calibration window, both
    rounded the same way. Keeping counts rather than temperatures is what lets
    the emissivity move afterwards, and it is also what lets the width move
    here - the box is cut from the cached square, not from the stack.
    """
    master = d["meta"]["master"]
    cfg = d["meta"]["config"]
    cal = app.calibration(cfg)
    lo, hi = cal["lo"], cal["hi"]
    h = half
    c = pb.BOX_HALF
    sl = slice(c - h, c + h + 1)
    ny, nx = d["meta"]["shape"][0], d["meta"]["shape"][1]

    nl, npts = d["used"].shape
    obs = [[] for _ in range(npts)]
    layers = []
    for li in range(nl):
        fname = str(d["files"][li])
        why = str(d["skip"][li])
        if why:
            layers.append({"file": fname, "dt": None, "points": 0,
                           "skipped": why})
            continue
        got = 0
        for i in range(npts):
            if not d["used"][li, i]:
                continue
            xi, yi = int(d["xi"][li, i]), int(d["yi"][li, i])
            if not (h <= xi < nx - h and h <= yi < ny - h):
                continue
            box = d["boxes"][li, i][sl, sl]
            valid = float(((box >= lo) & (box <= hi)).mean()) * 100.0
            obs[i].append([round(float(box.mean()), 1), round(valid, 1)])
            got += 1
        layers.append({"file": fname, "dt": round(float(d["dt"][li]), 2),
                       "points": got})

    # Line labels come from the review as it stands now, not from the cache.
    # The boxes are raw pixel data and do not change once a run is recorded;
    # the label on a point is a review decision and does change. Freezing the
    # labels into the cache meant a re-review could only be picked up by
    # re-reading the whole parameter set from the share. The cached labels are
    # still used where the review has nothing to say about a point, so a cache
    # built against a track that has since been edited degrades to its own
    # labels rather than silently dropping points.
    live = app.master_points(master)["lines"]
    relabelled = 0
    points = []
    for i in range(npts):
        zi = int(d["frame"][i])
        ln = live.get(zi, live.get(str(zi)))
        if ln is None:
            ln = int(d["line"][i])
        elif int(ln) != int(d["line"][i]):
            relabelled += 1
        ln = int(ln)
        points.append({"frame": zi,
                       "x": round(float(d["mx"][i]), 2),
                       "y": round(float(d["my"][i]), 2),
                       "line": ln if ln > 0 else None,
                       "obs": obs[i]})
    used = [L for L in layers if not L.get("skipped")]
    return {"master": master, "offset": d["meta"]["offset"], "config": cfg,
            "layers": layers, "min_valid": preheat.GLOBAL_VALID, "points": points,
            "n_layers": len(used), "n_skipped": len(layers) - len(used),
            "half": half, "width_px": 2 * half + 1,
            "format": 2, "stamp": d["meta"]["stamp"],
            "computed": time.strftime("%Y-%m-%d %H:%M"),
            "from_box_cache": True, "box_half_cached": pb.BOX_HALF,
            "relabelled_since_cache": relabelled}


def verify(master):
    """Reproduce the saved 5 px result from the cache and diff the readings."""
    path = os.path.join(app.MASTER_DIR, master + ".globalpreheat.json")
    with open(path) as fh:
        old = json.load(fh)
    d = load_cache(master)
    new = result_for(d, 2)
    local = d["meta"]["local_only"]

    o = {p["frame"]: p["obs"] for p in old["points"]}
    n = {p["frame"]: p["obs"] for p in new["points"]}
    same = diff = 0
    worst = 0.0
    missing = 0
    for f, ov in o.items():
        nv = n.get(f)
        if nv is None:
            missing += 1
            continue
        # master first in both, so a local-only cache is a prefix of the saved
        # readings rather than a different set
        k = min(len(ov), len(nv)) if local else max(len(ov), len(nv))
        if not local and len(ov) != len(nv):
            diff += 1
            continue
        for j in range(min(k, len(ov), len(nv))):
            if ov[j] == nv[j]:
                same += 1
            else:
                diff += 1
                worst = max(worst, abs(ov[j][0] - nv[j][0]))
    return {"master": master, "same": same, "diff": diff, "missing": missing,
            "worst_count": worst, "local_only": local,
            "n_old": sum(len(v) for v in o.values()),
            "n_new": sum(len(v) for v in n.values())}


def main():
    args = ARGS
    masters = [m for m, _ in pb.masters_with_results()
               if os.path.exists(pb.cache_path(m))]
    if not masters:
        print("no cached boxes yet - run preheat_boxes.py first")
        return

    if "--verify" in args:
        print("VERIFY   the cached route against the saved 5 px results")
        print("")
        bad = 0
        for m in masters:
            r = verify(m)
            flag = "ok" if (r["diff"] == 0 and r["missing"] == 0) else "MISMATCH"
            if flag != "ok":
                bad += 1
            print("  %-58s %5d same  %4d differ  %3d missing  %s%s"
                  % (m[:58], r["same"], r["diff"], r["missing"], flag,
                     "   (master layer only)" if r["local_only"] else ""))
            if r["worst_count"]:
                print("      worst count difference %.1f" % r["worst_count"])
        print("")
        print("%d of %d masters reproduce the saved readings exactly"
              % (len(masters) - bad, len(masters)))
        return

    widths = LADDER
    for i, a in enumerate(args):
        if a == "--widths":
            widths = [int(v) for v in args[i + 1].split(",")]
    bad = [w for w in widths if w % 2 == 0 or w < 1 or w > 2 * pb.BOX_HALF + 1]
    if bad:
        print("widths must be odd and at most %d px: %s"
              % (2 * pb.BOX_HALF + 1, bad))
        return

    print("masters   %d" % len(masters))
    print("widths    %s px" % ", ".join(str(w) for w in widths))
    print("")
    for m in masters:
        d = load_cache(m)
        line = []
        for w in widths:
            if w == 2 * preheat.PREHEAT_HALF + 1:
                line.append("5 px kept")
                continue
            r = result_for(d, (w - 1) // 2)
            p = preheat.global_path(m, (w - 1) // 2)
            with open(p, "w") as fh:
                json.dump(r, fh)
            n = sum(len(q["obs"]) for q in r["points"])
            line.append("%d px:%d" % (w, n))
        print("  %-52s %s" % (m[:52], "  ".join(line)), flush=True)
    print("")
    print("written beside the masters in %s" % app.MASTER_DIR)


if __name__ == "__main__":
    main()
