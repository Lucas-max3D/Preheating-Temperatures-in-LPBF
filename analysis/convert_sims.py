"""Convert FlirSimulation runs into the local cache, outside the server.

    python convert_sims.py            every run that is not converted yet
    python convert_sims.py Small      only that sample length
    python convert_sims.py <key> ...  named runs

The server can do this too, but a run here survives restarting it, which is
what you want for a job measured in hours.
"""

import sys
import time

import simset


def hms(s):
    h, m = divmod(int(s) // 60, 60)
    return "%d h %02d min" % (h, m) if h else "%d min" % m


def main():
    want = sys.argv[1:]
    pending = [s for s in simset.listing() if not s["ready"]]
    if want:
        # argument order is the queue order, so asking for the smaller sample
        # lengths first gets usable runs out sooner
        todo = []
        for w in want:
            todo += [s for s in pending
                     if (s["size"] == w or s["key"] == w) and s not in todo]
    else:
        todo = pending
    if not todo:
        print("nothing to convert")
        return
    gb = sum(s["gb"] for s in todo)        # every layer is read, not a third
    print("%d runs, %.0f GB to read" % (len(todo), gb))
    print("at 4.5 MB/s that is about %s\n" % hms(gb * 1e9 / 4.5e6), flush=True)
    t0 = time.time()
    done = 0
    read = 0.0
    for i, s in enumerate(todo, 1):
        size, cond = s["size"], s["cond"]
        print("[%d/%d] %s  (%.1f GB)" % (i, len(todo), s["key"], s["gb"]), flush=True)
        mark = [0]

        def tick(a, b, rd, to, el, mark=mark):
            step = int(10.0 * a / max(b, 1))     # every tenth of the nodes
            if step <= mark[0]:
                return
            mark[0] = step
            print("    %3d%%  %.1f of %.1f GB  %.0f s  %.1f MB/s"
                  % (10 * step, rd / 1e9, to / 1e9, el,
                     rd / 1e6 / max(el, 1e-9)), flush=True)

        try:
            m = simset.convert(size, cond, tick)
            read += m["bytes_read"] / 1e9
            done += 1
            el = time.time() - t0
            left = gb - read
            rate = read / el if el > 1 else 0
            print("    done in %.0f s · %dx%dx%d · %d increments · %.0f-%.0f K"
                  % (m["seconds"], m["nz"], m["nx"], m["ny"], m["ntimes"],
                     m["T_K"][0], m["T_K"][1]))
            print("    overall %.0f of %.0f GB · %.1f MB/s · %s elapsed · %s left\n"
                  % (read, gb, rate * 1000, hms(el),
                     hms(left / rate) if rate > 1e-3 else "?"), flush=True)
        except Exception as ex:                    # noqa: BLE001 - reported
            print("    FAILED: %s\n" % ex, flush=True)
    print("%d/%d converted in %s" % (done, len(todo), hms(time.time() - t0)))


if __name__ == "__main__":
    main()
