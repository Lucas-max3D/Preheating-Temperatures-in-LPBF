"""Convert the bottom part of FlirSimulation runs into the local cache.

    python convert_bottoms.py            every converted run that lacks it
    python convert_bottoms.py Small      only that sample length
    python convert_bottoms.py <key> ...  named runs

The export writes two part instances. `convert_sims.py` reads the top one, the
fine 10 um surface part; this reads the coarse one under it, which carries 10 to
50 um at twice the pitch in every direction. A run must have its top part
converted first, because the two are joined at a shared plane that is checked
against it.

Sizes are taken in the order given, as in `convert_sims.py`.
"""

import os
import sys
import time

import simset


def hms(s):
    h, m = divmod(int(s) // 60, 60)
    return "%d h %02d min" % (h, m) if h else "%d min" % m


def main():
    want = sys.argv[1:]
    # which deeper part: --part=below, default the bottom one
    part = "bottom"
    for a in list(want):
        if a.startswith("--part="):
            part = a.split("=", 1)[1]
            want.remove(a)
    if part not in simset.PARTS or part == "top":
        print("unknown part %r" % part)
        return
    pending = []
    for r in simset.listing():
        if not r["ready"] or simset.part_ready(r["size"], r["cond"], part):
            continue
        p = os.path.join(simset.sim_dir(r["size"], r["cond"]),
                         simset.PARTS[part][1])
        if not os.path.exists(p):
            print("no %s for %s" % (simset.PARTS[part][1], r["key"]))
            continue
        r = dict(r, bgb=os.path.getsize(p) / 1e9)
        pending.append(r)
    if want:
        todo = []
        for w in want:
            todo += [r for r in pending
                     if (r["size"] == w or r["key"] == w) and r not in todo]
    else:
        todo = pending
    if not todo:
        print("nothing to convert")
        return
    gb = sum(r["bgb"] for r in todo)
    print("%d runs, %.0f GB to read  (part: %s)" % (len(todo), gb, part))
    print("at 6 MB/s that is about %s\n" % hms(gb * 1e9 / 6e6), flush=True)
    t0 = time.time()
    done = 0
    read = 0.0
    for i, r in enumerate(todo, 1):
        print("[%d/%d] %s  (%.1f GB)" % (i, len(todo), r["key"], r["bgb"]),
              flush=True)
        mark = [0]

        def tick(a, b, rd, to, el, mark=mark):
            step = int(10.0 * a / max(b, 1))
            if step <= mark[0]:
                return
            mark[0] = step
            print("    %3d%%  %.1f of %.1f GB  %.0f s  %.1f MB/s"
                  % (10 * step, rd / 1e9, to / 1e9, el,
                     rd / 1e6 / max(el, 1e-9)), flush=True)

        try:
            m = simset.convert_bottom(r["size"], r["cond"], tick, part)
            read += m[part + "_bytes_read"] / 1e9
            done += 1
            el = time.time() - t0
            rate = read / el if el > 1 else 0
            print("    done in %.0f s · %dx%dx%d · depths %s µm · seam %.3g K"
                  % (m[part + "_seconds"], m[part + "_nz"], m[part + "_nx"],
                     m[part + "_ny"], m[part + "_depth_um"], m[part + "_seam_K"]))
            print("    overall %.0f of %.0f GB · %.1f MB/s · %s elapsed · %s left\n"
                  % (read, gb, rate * 1000, hms(el),
                     hms((gb - read) / rate) if rate > 1e-3 else "?"), flush=True)
        except Exception as ex:                    # noqa: BLE001 - reported
            print("    FAILED: %s\n" % ex, flush=True)
    print("%d/%d converted in %s" % (done, len(todo), hms(time.time() - t0)))


if __name__ == "__main__":
    main()
