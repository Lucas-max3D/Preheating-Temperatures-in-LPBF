# Pre-heat Temperature Viewer

Every condition at once, rather than one recording at a time. It reads the
`.globalpreheat*.json` files the tracker writes, so it needs no recordings:

```
python apps/preheat_viewer/app.py        # http://127.0.0.1:8131
```

Give it a different results directory as the first argument and a port as the second;
without arguments it reads `data/masters/` and the calibration tables in `calibration/`.

A note on where the work happens: the server hands the browser the pre-heat readings as
**pixel counts**, and the count-to-temperature step runs in the browser. Changing the
emissivity therefore costs nothing — no recomputation, no round trip.

## The menu is by processing condition

Not by file. The six power/speed combinations of Table 1 are the top level, each holding
the LT and HT recording of that condition and the three scan vector lengths. The sidebar's
first entry, **Figures**, is a view across all of them rather than one more condition.

Ten box widths are offered where the tracker computed them: 1, 3, 5, 7, 9, 11, 13, 15, 19
and 25 pixels. **The paper reads a 9 px box** (378 µm at 42 µm per pixel); 5 px is the
tracker's default and the one in the untagged `.globalpreheat.json`.

## The plots

Per condition, stacked on a shared x axis:

* the pre-heat temperature along the scan vector, line by line;
* the two reading boxes — the one ahead of the spot and the reference behind it;
* for bidirectional scans, the same against distance from the turnaround, which is the
  axis the hatch return time grows along;
* the measured curve against the simulated one, where a converted run is available.

A reading is kept only if at least 80 % of the pixels in the box are inside the calibrated
count window; layers are then pooled on counts by their median, and the median is
converted once. Pooling on counts rather than on temperatures matters — the conversion is
strongly curved, so the two differ.

## The combined plot, and the hand-over

Unidirectional and bidirectional scans see the laser return in different ways, so the two
have separate reading rules, and a bidirectional vector needs a hand-over point between
the rule that applies near the turnaround and the one that applies along the track.
`auto` places the switch where the two curves join most smoothly, and it is clamped per
line so one noisy line cannot drag it. The controls expose the switch, the minimum valid
fraction, and the treatment of hot line tails and cold line starts, so any of them can be
moved and the effect seen immediately.

## The Figures view

Reproduces the measurement figures of the paper from these results, recomputing everything
on each change rather than storing it. The controls that matter:

| control | what it does |
|---|---|
| `absorptivity α` | α of Eq. 1 and 2. Both NE and VED are linear in it, so it slides the x axis of the NE and VED figures and touches nothing else. The value that makes Table 1 reproduce is **0.5**, which is the default. |
| `emissivity` | the conversion point. The paper adopts **0.350**. Values above 0.4 depend on the fifth calibration column — read `calibration/README.md` first. |
| `lines` | which lines count as steady state. The paper takes **6–14** of 19. |
| box width | 9 px for the paper. |

The hatch return time is computed from Eq. 5 and 6, unidirectional and bidirectional
respectively, and the model fitted against it is `T = a·HRT^(−b)·exp(−c/HRT)`.

For the read-out lead — how far ahead of the laser a reading is actually taken, and what
follows from it — see [`../results/figures_15/HANDOFF.md`](../results/figures_15/HANDOFF.md),
which carries the definitions, the measured gradients and the data behind Figures 15a
and 15b as flat CSV.

## Saving

The view writes figures and data through `/api/savefig` and `/api/savedata`. Both reduce
whatever name they are given to a bare stem and allow only a known extension, so a request
cannot reach outside the output directory.
