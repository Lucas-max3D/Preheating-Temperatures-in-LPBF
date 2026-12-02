"""Cache the pre-heat boxes once so any box width can be read back for free.

    python preheat_boxes.py            every master, every layer of its family
    python preheat_boxes.py --local    the master layer only (no share needed)
    python preheat_boxes.py --master 344_ --master 355_

Why this exists
---------------
`preheat.global_preheat` reads one box width per pass, and a pass pulls the whole
parameter set off disk - ten 1 GB stacks per master, nine of them on the group
share. Asking for a second width would read all of it again, so comparing the
measurement against a simulated region of matched size would cost hours of I/O
for every point on the width axis.

The box itself is tiny. This reads each stack once, cuts a generous
`2*BOX_HALF+1` square around every tracked point at the pre-heat offset, and
keeps those squares. Every narrower box is a sub-square of one already cached,
so `preheat_widths.py` can write a result for any width in seconds and without
touching the share again.

Nothing is written to the share: the cache lives under %LOCALAPPDATA%.

What is kept, per master
------------------------
  boxes   uint16 (layer, point, B, B)   the raw counts, 0 where off-frame
  used    bool   (layer, point)         the point was read in that layer
  xi, yi  int16  (layer, point)         where the box was centred
  dt/dx/dy, the skip reasons, the frame size, and the master track.

Points whose box runs off the edge of the frame are kept, padded with zeros and
flagged by their centre, rather than dropped: a point that cannot carry a 25 px
box can still carry a 5 px one, and which widths it supports is a question for
the width, not for the cache. BOX_HALF is 12 - a 25 px box is 1050 um across,
wider than the 1 mm sample itself, so no usable width is left out.
"""

import json
import os
import sys
import time

import numpy as np

# `app` reads sys.argv at import time - argv[1] and argv[2] are its master and
# family directories - so this script's own flags have to be taken off the list
# before importing it, or they are read as paths.
ARGS = sys.argv[1:]
sys.argv = sys.argv[:1]

import app
import preheat
import tracker

BOX_HALF = 12
B = 2 * BOX_HALF + 1
CACHE = os.path.join(os.environ.get("LOCALAPPDATA", "."), "PreheatBoxCache")
FORMAT = 1


def cache_path(master):
    return os.path.join(CACHE, master + ".boxes.npz")


def claim(master, stale_h=3.0):
    """Take a master for this process, so several streams can share one list.

    `--skip-cached` filters the list once, at startup, which is no help while
    streams run side by side: a master cached by one of them an hour later is
    still in another's queue, and re-reading ten 1 GB layers off this share
    costs the better part of an hour. So the cache is re-checked immediately
    before each master, and a claim file is taken atomically so two streams
    cannot start the same one at the same moment.

    A claim left behind by a stream that died is not a claim; after `stale_h`
    it is taken over. The cache file is the real marker of completion, and it
    is checked first, so a stale claim can only ever delay a master, never
    lose one.
    """
    if os.path.exists(cache_path(master)):
        return False
    if not os.path.isdir(CACHE):
        os.makedirs(CACHE)
    cp = cache_path(master) + ".claim"
    try:
        fd = os.open(cp, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except OSError:
        try:
            if time.time() - os.path.getmtime(cp) < stale_h * 3600:
                return False
            os.remove(cp)
            fd = os.open(cp, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except OSError:
            return False
    try:
        os.write(fd, ("%d" % os.getpid()).encode())
    finally:
        os.close(fd)
    return True


def masters_with_results():
    """Masters that already have a computed pre-heat set, and its offset.

    The offset is the one the run was computed with rather than a fresh
    choice: it is part of the measurement - how far ahead of the laser the box
    is read - and re-picking it here would make the new widths incomparable
    with everything already fitted.
    """
    out = []
    for fn in sorted(os.listdir(app.MASTER_DIR)):
        if not fn.endswith(".globalpreheat.json"):
            continue
        master = fn[:-len(".globalpreheat.json")]
        if not os.path.exists(os.path.join(app.MASTER_DIR, master)):
            continue
        try:
            with open(os.path.join(app.MASTER_DIR, fn)) as fh:
                d = json.load(fh)
        except (OSError, ValueError):
            continue
        out.append((master, int(d.get("offset", 0))))
    return out


def build(master, offset, local_only=False):
    md = app.master_points(master)
    mpts, manc, mlines = md["points"], md["anchor"], md["lines"]
    if not mpts:
        return {"master": master, "error": "the master file has no track"}
    mz, mx, my = app.track_arrays(mpts)
    runs = app.master_runs(mz, mx, my)

    frames = sorted(mpts)
    index = {z: i for i, z in enumerate(frames)}
    npts = len(frames)

    key = app.family_key(master)
    sibs = [] if local_only else [
        (fn, app.FAMILY_DIR) for fn in app.family_index().get(key, [])
        if app.layer_num(fn) != app.layer_num(master)]
    todo = [(master, app.MASTER_DIR)] + sorted(sibs)

    nl = len(todo)
    boxes = np.zeros((nl, npts, B, B), np.uint16)
    used = np.zeros((nl, npts), bool)
    xim = np.zeros((nl, npts), np.int16)
    yim = np.zeros((nl, npts), np.int16)
    files, dts, dxs, dys, skips = [], [], [], [], []
    mbase = manc["base"] if manc else None
    shape = None

    for li, (fname, root) in enumerate(todo):
        files.append(fname)
        t0 = time.time()
        try:
            arr = tracker.load_stack(os.path.join(root, fname))
        except OSError as e:
            dts.append(np.nan)
            dxs.append(np.nan)
            dys.append(np.nan)
            skips.append("unreadable: %s" % e)
            print("    %-62s unreadable" % fname[:62], flush=True)
            continue
        try:
            ny, nx, nz = arr.shape
            shape = (ny, nx, nz)
            sa = app.anchor_of(arr)
            if mbase and sa and abs(np.log(max(sa["base"], 1) /
                                           max(mbase, 1))) > 0.2:
                dts.append(np.nan)
                dxs.append(np.nan)
                dys.append(np.nan)
                skips.append("different camera settings (background %.0f "
                             "against %.0f)" % (sa["base"], mbase))
                print("    %-62s skipped, camera settings" % fname[:62],
                      flush=True)
                continue
            if fname == master:
                dt, dx, dy = 0.0, 0.0, 0.0
            else:
                fit = preheat._align_to_master(arr, mpts, manc, nz, fname)
                if fit is None:
                    dts.append(np.nan)
                    dxs.append(np.nan)
                    dys.append(np.nan)
                    skips.append("no alignment landmark")
                    print("    %-62s no landmark" % fname[:62], flush=True)
                    continue
                dt, dx, dy = fit
            dts.append(float(dt))
            dxs.append(float(dx))
            dys.append(float(dy))
            skips.append("")
            raw, src = app.resample(runs, dt, nz)
            got = 0
            for t, (x, y) in raw.items():
                zread = t - offset
                if zread < 0 or zread >= nz:
                    continue
                i = index.get(src[t])
                if i is None:
                    continue
                xi, yi = int(round(x + dx)), int(round(y + dy))
                if not (0 <= xi < nx and 0 <= yi < ny):
                    continue
                x0, x1 = xi - BOX_HALF, xi + BOX_HALF + 1
                y0, y1 = yi - BOX_HALF, yi + BOX_HALF + 1
                cx0, cx1 = max(x0, 0), min(x1, nx)
                cy0, cy1 = max(y0, 0), min(y1, ny)
                boxes[li, i, cy0 - y0:cy1 - y0, cx0 - x0:cx1 - x0] = \
                    arr[cy0:cy1, cx0:cx1, zread]
                used[li, i] = True
                xim[li, i], yim[li, i] = xi, yi
                got += 1
            print("    %-62s dt %+6.1f  %4d points  %.0f s"
                  % (fname[:62], dt, got, time.time() - t0), flush=True)
        finally:
            del arr

    if not os.path.isdir(CACHE):
        os.makedirs(CACHE)
    np.savez_compressed(
        cache_path(master),
        boxes=boxes, used=used, xi=xim, yi=yim,
        frame=np.array(frames, np.int32),
        mx=np.array([mpts[z][0] for z in frames], np.float32),
        my=np.array([mpts[z][1] for z in frames], np.float32),
        line=np.array([mlines.get(z) if mlines.get(z) else -1
                       for z in frames], np.int32),
        files=np.array(files), dt=np.array(dts), dx=np.array(dxs),
        dy=np.array(dys), skip=np.array(skips),
        meta=np.array([json.dumps({
            "master": master, "offset": int(offset), "box_half": BOX_HALF,
            "format": FORMAT, "local_only": bool(local_only),
            "shape": shape, "config": app.file_config(master),
            "stamp": app._stamp(master),
            "built": time.strftime("%Y-%m-%d %H:%M")})]))
    return {"master": master, "layers": len(files),
            "points": npts, "read": int(used.any(axis=1).sum())}


def main():
    args = ARGS
    local = "--local" in args
    want = [args[i + 1] for i, a in enumerate(args) if a == "--master"]
    todo = masters_with_results()
    if want:
        todo = [(m, o) for m, o in todo
                if m in want or any(w in m for w in want)]
    # The share reads at about 5 MB/s per stream and a master is ten 1 GB
    # layers, so one process would take half a day for the set. `--slice i/n`
    # hands every n-th master to one process, which is enough to run several
    # at once; the limit is the share, and four streams is already most of
    # what it will give.
    # masters to leave out, so a second process can take the rest without
    # duplicating one that is already in flight
    skip = [args[i + 1] for i, a in enumerate(args) if a == "--not"]
    if skip:
        todo = [(m, o) for m, o in todo if not any(s in m for s in skip)]
    for i, a in enumerate(args):
        if a == "--slice":
            k, n = args[i + 1].split("/")
            todo = [t for j, t in enumerate(todo) if j % int(n) == int(k)]
    # A cache file is written only after a master finishes, so skipping the
    # ones that have one is a safe resume - which matters here, because this
    # share has dropped out twice mid-run.
    if "--skip-cached" in args:
        keep = [(m, o) for m, o in todo if not os.path.exists(cache_path(m))]
        print("skipping   %d master(s) already cached" % (len(todo) - len(keep)))
        todo = keep
    print("cache      %s" % CACHE)
    print("box        %d px (half %d)" % (B, BOX_HALF))
    print("layers     %s" % ("master only" if local else "whole family"))
    print("masters    %d" % len(todo))
    print("")
    t0 = time.time()
    for k, (master, offset) in enumerate(todo, 1):
        if not claim(master):
            print("[%2d/%2d] %s   already done or taken by another stream"
                  % (k, len(todo), master[:70]), flush=True)
            continue
        print("[%2d/%2d] %s   offset %d" % (k, len(todo), master[:70], offset),
              flush=True)
        r = build(master, offset, local)
        if r.get("error"):
            print("    ERROR %s" % r["error"], flush=True)
        else:
            print("    -> %d layers, %d points, %d layers read"
                  % (r["layers"], r["points"], r["read"]), flush=True)
    print("")
    print("%.1f min" % ((time.time() - t0) / 60.0))


if __name__ == "__main__":
    main()
