# Laser Spot Tracker

Browser app for tracking the laser spot (front edge) in thermography HDF5 stacks
(`Thermography` dataset, shape y×x×frames).

## Run

```bash
python3 laser_spot_tracker/app.py
```

Then open http://localhost:8124. Optional arguments:
`app.py [master_dir] [family_dir] [port]` (port defaults to 8124).

### The two data directories

| menu | directory | contents |
|---|---|---|
| Master files (top) | `master_dir` | one master file per parameter set — the L6 layer |
| Layers (bottom) | `family_dir` | the other layers of the selected parameter set |

Defaults are `$LPBF_DATA` (`data/masters`) and
`$LPBF_DATA`.

Selecting a master file fills the second menu with every layer of the same
parameter set — normally 10, the master included. Files belong to the same set
when their names match after dropping the leading run number and the trailing
`_L<n>`, so `446_P11_Sep_bidi_LT_150W_500mms_L6` and
`445_ P11_Sep_bidi_LT_150W_500mms_L5` are siblings. Clicking any entry loads it
into the viewer; the tracker treats it exactly like a master file.

Edit files (`<name>.h5.track.json`) are always written next to the master
files, so the shared drive is only ever read from.

### Imposing the master track (`⇩ master track`)

Every layer of a parameter set runs the same scan, so the master's reviewed
track can simply be copied onto a sibling. The button fits the transform that
carries one onto the other and writes the result in as the sub-file's points;
`✕` removes it again and restores the file's own tracking.

Only two things are fitted — a time lag and a translation. The master's
displacements are used as they are, which is the point: the master's track is
the trusted one.

The lag is fitted to a **fraction of a frame**. At 500 mm/s the spot covers
~9 px per frame, and on a bidirectional scan half a frame of timing error
throws alternate lines ~5 px in opposite directions — no single translation
can absorb that, and a whole-frame fit ends up agreeing with only ~45 % of the
file's own points instead of ~85 %. The master trajectory is therefore
resampled at the fitted sub-frame lag, interpolating within a scan line but
never across the jump between lines.

Fitting is robust rather than least-squares: the offsets are medians over the
points that agree to within 3 px, re-fitted a few times. The sub-file's own
track is what is being replaced, so a large share of it may be wrong and must
not drag the fit along. The status line reports the lag, the translation, and
what fraction of the file's own points the imposed track agrees with — a low
fraction means either a bad fit or a badly tracked sibling, so it is worth a
look either way.

On a **unidirectional** scan a time lag and an along-scan translation are
interchangeable — a whole valley of `(dt, dx)` fits the track equally well, and
the fit alone cannot tell them apart. They are not equivalent in effect: each
branch puts the points on different frames, and a branch one frame away runs
off the end of every scan line. The near-tied branches are therefore all built
and the one the images support best is kept.

**The whole master track carries over — nothing is dropped.** Each master point
is given the frame it falls closest to and the position it held at that frame,
so the imposed track has exactly as many points as the master's. Consecutive
master frames always land on consecutive frames, so no point is doubled up
either. The position is interpolated within the scan line rather than rounded
onto the frame grid; at 700 mm/s rounding would move a point up to 7 px.

Each imposed point is also **checked against this file's own pixels** — whether
it sits above half the frame's peak over background. Nothing is dropped on that
basis; the check picks between the candidate alignments above, and the count is
reported in the status line as an honest measure of fit. Expect a handful: the
first and last frame of a scan line are a partial exposure — the laser switches
on or off part-way through — so their front edge depends on where within the
frame that happened, which differs between two acquisitions, and no rigid time
shift carries them across exactly.

**An imposed track is the master's track and nothing else.** Every point the
sibling found for itself is dropped unless the master put one on the same
frame — inside the master's span, past the end of it, and before it begins.
Points placed by hand are not touched; they are not tracking. Frames edited by
hand afterwards drop out of the imposed set and survive `✕`. Imposed points
export with `source=imposed`.

**The master's line numbers travel with its track.** Each imposed point is one
master point moved to one frame, so its scan line comes across with it: a
sibling ends up with the master's full 1–57 indexing without needing
`⟳ auto-assign` at all. The numbers land in the hand-set store, so auto-assign
cannot overwrite them, and `✕` removes them along with the points. A line you
set by hand after an impose is yours and survives `✕`.

A note on judging the result by eye: the front edge sits *behind* the brightest
pixel, by an amount that depends on how the master was reviewed — for `P9` the
master's own points sit ~7 px behind peak brightness, for `P12` ~0 px. An
imposed track inherits its master's convention, so compare it against the
master, not against the brightest pixel.

Tracking a master takes ~20 s (the stack has to be read and tracked); the
result is cached in `<master>.h5.mastertrack.json` and reused until the master
or its edits change, making later imposes on other layers near-instant.

## Temperature (`°C` toggle)

``calibration/` at the top of the repository` holds `HighTemperatureCalibration.csv` and
`LowTemperatureCalibration.csv`: pixel count in column 1, then temperature for
emissivity 0.1, 0.2, 0.3, 0.4 and 0.5. The table used is chosen from the
`HT`/`LT` marker in the file name.

**The tracking never sees this.** Detection, thresholds and every stored point
work on raw counts exactly as before; the toggle changes what is displayed and
adds a column to the export. Switching units re-renders the image but does not
re-track.

- **`°C` toggle** — the peak in the info panel and the min/max contrast fields
  switch to temperature. The image itself is still scaled by counts internally;
  the bounds are converted for you.
- **`ε`** — the assumed emissivity, 0.1 to 0.5.

**Between two tabulated emissivities, 1/T is interpolated against ln(ε)**, not
T against ε. For a pyrometer the two are related that way by Wien's law, and it
matters. Holding out a column of the LT table and predicting it from its
neighbours:

Holding one column out and predicting it from its two neighbours, as the mean
absolute error over the calibrated window:

| predict | linear in ε | 1/T against ln ε |
|---|---|---|
| LT, ε 0.2 from 0.1 and 0.3 | 88.9 K | **3.00 K** |
| LT, ε 0.3 from 0.2 and 0.4 | 26.4 K | **0.63 K** |
| LT, ε 0.4 from 0.3 and 0.6 | 20.4 K | **0.38 K** |
| HT, ε 0.4 from 0.3 and 0.6 | 77.4 K | **6.65 K** |
| HT, ε 0.3 from 0.1 and 0.4 | 422.3 K | **33.4 K** |

The law wins at every rung, by thirty to fifty times. What costs accuracy is not
the law but the width of the gap it spans: the two HT rows straddle wider
intervals than any LT row, and they are the two worst. At an exactly tabulated
emissivity the value is read straight from the table, unchanged.

**The fifth column is ε 0.6, not 0.5.** It is labelled 0.5 in the file; the
check in `results/calibration_check/` establishes that it holds 0.6, and the
code was corrected accordingly in December 2026. An earlier version of this
table reported the ε 0.4 row as 25 K, which was the mislabel showing through,
not a failure of the interpolation.

**HT has no ε 0.2 column** (it is all zeros). It is left out of the table and
interpolated from 0.1 and 0.3 when asked for, which spans the widest gap in
either table: against FLIR's own conversion that costs up to **17.9 K**, so an
HT reading between ε 0.1 and 0.3 should not be trusted to better than that. The
2.6 K once quoted here was measured on LT, whose 0.2 column exists, and does not
carry over. The toolbar says so when the HT table is loaded.

**Outside the calibrated window there is no temperature.** Both tables hold a
constant value beyond their ends — HT below 2589 counts and above 21845, LT
below 965 and above 14951 — so a count off the end is shown as
`15034 cts (off table)` rather than reading back the clamped endpoint. The
contrast bounds are display limits rather than measurements, so those are
clamped into the window instead; switching back to counts restores the original
values if you did not edit them. If a file's own peak runs past the top of its
table the toolbar warns — `426` P9 peaks at 15149 counts against the LT table's
14951.

**Export** — with the toggle on, `Export CSV` gains a `peak_C_em<ε>` column
next to `peak`, empty on frames whose count is off the table. With the toggle
off the export is byte-for-byte what it was.

### Melt pool area (third plot band)

Below the `x` and `y` traces the plot carries a third band: how many pixels are
above melting point in each frame. The temperature is converted to a count
threshold once and the raw stack is compared against it — one pass, ~0.25 s —
so this measures the image and changes nothing about the tracking. `melt`
defaults to 1620 °C and can be edited; the threshold moves with `ε`, and both
re-count after a short pause rather than on every keystroke.

**On LT it counts saturated pixels instead.** The LT table only reaches ~941 °C
at ε 0.35, so 1620 °C is nowhere on it and no count corresponds to melting.
There the threshold falls back to the top of the calibration, 14951 counts,
above which no temperature can be read at all — the band is labelled
`sat px` and says so. LT has no single saturation value to key on (`507` piles
up between 14850 and 15156, and the 65535 seen in some files is the overflow
marker the tracker already flags as `glitch`), so the calibration ceiling is
the meaningful line.

On HT, 1620 °C at ε 0.35 lands at 8680 counts, comfortably inside the table.
The current frame's count also appears in the info panel as `melt=… px` or
`saturated=… px`.

### Pre-heat temperature (fourth plot band)

The temperature of the material just before the laser reaches it. A 5×5 square
is placed at the tracked position of frame *n* but read out of frame
*n − offset*, while the laser is still that many frames away. Raw counts
throughout — this reads the image and changes nothing about the tracking.

**The offset was measured, not assumed.** At the tracked location of frame *n*
the 5×5 mean falls while the material cools from earlier passes, then rises as
the laser approaches; the offset is the last frame before that rise. Taken at
the 90th percentile over several hundred points per condition, on the reviewed
unidirectional masters, so it sits clear of the rise rather than on top of it:

| condition | offset | that far ahead | pixels inside the calibration | cooling before the turn |
|---|---|---|---|---|
| HT uni 500 mm/s | 2 fr | 20.7 px | 30 % | 253 cts / 10 fr |
| HT uni 700 mm/s | 2 fr | 29.0 px | 41 % | 584 cts / 10 fr |
| LT uni 500 mm/s | 3 fr | 17.2 px | 95 % | 980 cts / 10 fr |
| LT uni 700 mm/s | 2 fr | 16.1 px | 95 % | 1143 cts / 10 fr |

The table is keyed by configuration, **scan pattern** and speed. The
measurement above was made on the unidirectional data, and the bidirectional
files of each configuration inherit it — with one exception:

| exception | offset |
|---|---|
| HT bidi 500 mm/s | **1 fr** |
| HT bidi 700 mm/s | **1 fr** |

**HT bidirectional reads 1 frame ahead, not 2.** On a bidirectional run the
reading that matters most is at the turnaround, where the material has had the
least time to cool, and HT is the configuration that struggles to see that cold
at all. Reading one frame closer to the laser trades a little of the margin
against the rise for a warmer, more readable square. This is a set value rather
than a measured one.

The note beside the `pre` box names the condition — now including the scan
pattern, so `HT bidi 700` is distinguishable from `HT uni 700` — and its
default, and turns amber if the value has been changed by hand; its tooltip
carries the whole table.

The offsets are small because the criterion is *just* before the laser: one
frame earlier the spot is only 6–15 px away and its halo is already on the
square. Multiplying offset by the spot's travel gives 16–29 px in every
condition, which is the thermal reach ahead of the spot and is what makes the
four numbers hang together.

**On HT the reading is mostly not usable, and the plot says so.** HT cannot see
that cold: its table starts at 2589 counts while the pre-heat sits near the
1530-count background, so only 30–41 % of the 25 pixels fall inside the
calibration — against 95 % on LT. That is what the *valid %* trace drawn over
the temperature is for. On `426` (LT) 939 of 991 squares give a temperature,
328–940 °C at ε 0.35; on `558` (HT) only 183 of 425 do.

- **`pre`** sets the offset in frames, defaulting to the measured value for the
  file's condition. **`box`** draws the square.
- The square is drawn on the frame that *supplies* the reading, so it appears
  ahead of the spot on un-melted material — cyan when at least half its pixels
  are usable, grey when not.
- The band plots the mean of the 25 pixels as temperature, with the valid
  percentage (0–100) over it. The info panel repeats both for the current
  frame.

### Global pre-heat (`∑ global temperatures`)

Available on a master file. It projects the master's track onto every layer of
the parameter set, reads the 5×5 square in each, and pools them: for every
master point, the **median of the layer means, over the layers whose square has
≥ 80 % readable pixels**. Roughly 90–100 s for a ten-layer set.

**The result is saved and comes back on its own.** It is written next to the
master as `<master>.h5.globalpreheat.json` (~30 KB) and reloaded in about
40 ms whenever that master is opened, so the plot is simply there. Pressing the
button again recomputes and replaces the saved file. The header says when the
stored result was computed, and if the master's track has changed since, it
says that too rather than quietly showing a stale curve.

**Counts are pooled, not temperatures.** Every layer's reading is stored with
the share of its 25 pixels that were readable, and both the median and the
conversion happen when the plot is drawn. So the two boxes beside the plot —
`ε` and `min valid %` — re-render in about a millisecond and never re-read a
file.

`min valid %` sets how much of a layer's square has to be inside the
calibration for its reading to count towards a point. It defaults to 80. On
`497` P16 the effect of moving it:

| threshold | points with a value | mean layers per point |
|---|---|---|
| 0 % | 395 | 9.3 |
| 60 % | 318 | 6.9 |
| 80 % | 308 | 6.5 |
| 95 % | 293 | 6.2 |
| 100 % | 287 | 6.1 |

A result saved before the per-layer readings were kept cannot have its
threshold moved; the box is disabled and the header says to recompute.

#### The combined HT + LT plot

Below the pair sits the same plot built from **both** camera settings. Every run was
recorded twice, HT and LT — `P15` bidi LT 150 W 700 mm/s pairs with `P16` bidi
HT 150 W 700 mm/s — and the two see different parts of the same curve: HT reads
the hot end, LT the cool end.

**LT is the source everywhere it can read, and HT stands in only where LT has
saturated** — and then only where the HT point itself clears the validity
threshold. LT covers almost the whole range, so this keeps one calibration for
the bulk of every line and brings in the second only where the first has run
out of scale.

Saturation is read from the raw layer readings, *before* the validity filter,
because saturated readings are exactly the ones that filter throws away. A
reading counts as saturated when part of its 5×5 box is off the **top** of the
table; `valid %` alone cannot say which end a pixel fell off, so the box mean
settles it — the cold failures sit down near `lo` (~730 counts against
`lo` = 965), the saturated ones are pinned at the ceiling (~14 800 against
`hi` = 14 951). A point is saturated when most of its layers were. On `386` the
two groups are three orders of magnitude apart in count, so nothing sits near
the boundary.

How much of a set this touches varies a great deal with sample size: on `386`
+ `396`, the big samples (lines 1–19) never saturate at all and the combined
plot is pure LT, while the medium samples give 44 saturated points on 5 lines
and the small ones 50 on 11. Across six pairs LT saturates on 1.5 % (`426`) to
19 % (`446`) of points — the shorter the line, the less it cools between passes.
Every line that saturated had at least one usable HT point to put there.

Because the two masters have their own tracks, they do not share sample
positions; whether LT saturated at an HT point's distance is decided by the
nearest LT point on that line.

**The two calibrations do not agree perfectly where they meet.** At the joints
on `386` + `396` the step between the last LT point and the first HT one runs
17–94 °C, and some HT stand-ins read *below* the LT ceiling value they replace
(811 °C where LT was pinned at ~930). That is the HT/LT cross-calibration
showing, not an artefact of the rule — worth knowing before reading a small
difference off a joint.

Because both settings are read anyway, **the pair is always shown side by
side** — LT on the left, HT on the right, with the hand-over below them. Which
of the two happens to be the open file changes nothing about where each lands;
opening `376` P4 bidi HT fills the left plot from its partner `365` and the
right from `376` itself.

The partner is found by scan pattern, power and speed, and its saved result is
read without opening it. **If the partner's global temperatures have not been
calculated the plot stays empty** and says which file to run — it is never
filled in from one setting alone. Both plots use the same `ε` and
`min valid %` boxes, each configuration converted through its own calibration
table.

Each plot shows pre-heat for one sample at a time — big (lines 1–19), medium
(20–38) or small (39–57) — one trace per scan line, coloured by **a blue ramp
across the sample**: the first line is the palest and the nineteenth the most
saturated (`hsl(197 58% 78%)` to `hsl(220 95% 44%)`). The order is the point
here, so the ramp reads as one, unlike the scan-line plot below the raw frame,
where distinct hues are what let you tell neighbouring lines apart.

**The x axis is distance along the line, not image x.** Each line's origin is
where that line started, so a bidirectional file's left-to-right lines run the
same way on the plot as its right-to-left ones instead of mirroring them. On
`497` P16 the odd lines run 189 → 70 px in the image and the even ones 79 → 195,
and both come out as 0 → ~120 px along the line.

**The first line of the sample is drawn at 20 °C**, because nothing precedes
it — there has been no earlier pass to pre-heat it. It is the flat trace at the
pale end of the ramp, drawn slightly thicker.
Note that this stretches the y axis down to room temperature, so the range the
other lines actually occupy is compressed into the upper part of the plot.

**A layer recorded with different camera settings is left out.** The same count
means a different temperature there, so pooling it would be meaningless. The
check is the background level: on `P22`, layers `554` and `555` sit at ~710
counts against ~1525 for the rest, with their laser starting at frame 1301
instead of 1834 and staying active for 2139 frames instead of ~500. They are
excluded and named in the panel header. It matters — including them stretched
the pooled counts from 2657–4646 to 2657–14868, because their brightness sails
through the 80 % filter while meaning something else entirely.

Read the header before the curve: `7 layers · 262 points pooled` with
`2.9 layers per point (of 7)` means most points rest on three measurements, so
the median is not heavily averaged and the trace is correspondingly noisy.

## Tuned detector settings

The detector thresholds are set per processing condition rather than globally,
because the eight conditions behave quite differently. The settings were fitted
against the hand-edited master files, scoring three things:

| | meaning |
|---|---|
| **A** | of the frames the user *moved*, the share the tracker now lands on (≤ 2 px) |
| **B** | of the frames the user *deleted*, the share the tracker now leaves empty |
| **C** | of the frames the user *kept*, the share that still get a point |

A and B measure how much correcting the settings save. C is a constraint, not a
trade: dropping a point the user kept costs them a re-add, so the search was
restricted to settings that keep ≥ 95 % of them. Without that guard the search
pushes the laser-on threshold to 1.0 and "wins" by finding nothing.

Positions on untouched frames are deliberately **not** scored — they came from
the tracker itself at whatever settings the file was reviewed with, so scoring
them would only reward those settings.

| condition | on thr | blob thr | direction |
|---|---|---|---|
| HT uni 500 | 0.60 | 0.750 | axis |
| HT uni 700 | 0.60 | 0.650 | axis |
| HT bidi 500 | 0.60 | 0.650 | velocity |
| HT bidi 700 | 0.65 | 0.650 | axis |
| LT uni 500 | 0.98 | 0.980 | velocity |
| LT uni 700 | 0.98 | 0.965 | velocity |
| LT bidi 500 | 0.98 | 0.965 | axis |
| LT bidi 700 | 0.98 | 0.930 | axis |

The **LT/HT split dominates** and it is physical: LT records at 2175 fps, so a
cooling tail lasting a given time spans nearly twice as many frames as at HT's
1209, and the laser-on threshold has to be far higher to cut it off — 0.98
against 0.60. LT also wants a tight blob (0.93–0.98), HT a loose one
(0.65–0.75). Scan pattern and speed shift the numbers only slightly.

**`axis` direction** is the one added function: the scan runs along x, so the
travel direction is snapped to ±x instead of taken from the centroid velocity.
A noisy y-component otherwise tilts the front edge, worst on the `slow` frames
where the centroid barely moves. It helps in 5 of the 8 conditions and is off
in the other 3. With it off the tracker is bit-for-bit identical to before.

Measured over the 15 hand-edited masters:

| | old default | tuned |
|---|---|---|
| A — lands on a correction | 4 % | **28 %** |
| B — leaves a rejected frame empty | 2 % | **42 %** |
| C — keeps a point that was kept | 100 % | 98 % |

Per-file gains vary: `497` P16 goes 0 % → 48 % on A, `527` P19 goes 0 % → 64 %
on B. It is not close to perfect — most of the correcting work remains — but it
is a long way from where it started.

**A file that has already been reviewed keeps the settings it was reviewed
with.** The tuned values apply only where `<file>.h5.track.json` holds no
`params`, so re-tuning can never move points that have already been checked.
To pull a reviewed file onto the new settings, change the thresholds in the
toolbar and press **re-track** — manual points are kept either way.

## How tracking works (tracker.py)

1. **Laser-on detection** — per-frame max above `on thr` fraction between the
   background level (10th percentile of frame maxima) and the bright level
   (98th percentile). Flyback gaps between scan lines fall below it.
2. **Spot blob** — pixels above `blob thr` (default 0.9) of the frame's
   peak-over-background; largest connected component. The high threshold keeps
   the blob tight so the still-hot trail is mostly excluded.
3. **Travel direction** — smoothed centroid velocity over ±2 frames.
4. **Front edge** — mean of blob pixels within 1 px of the maximum projection
   onto the travel direction (sub-pixel x, y).

5. **Geometry cleanup** (toggleable in the UI) — per sample the 19 lines must
   share the same scan-vector length, be parallel, and step ~-1 px in y per
   line. Points outside the consensus x-range are excluded from the line
   (`trim`); y values off the parallel/hatch model are snapped onto it
   (`align`). The fitted zone models (slope, hatch step, span) are reported
   in the load response under `meta.zone_models`.
6. **Physics model** — pixel size 40 µm, frame rate 1209 Hz (HT) / 2175 Hz (LT),
   scan speed parsed from the filename (`…mms`) give the expected displacement
   per frame. Tracked runs are split into the 57 scan lines (3 geometries ×
   19 lines; flyback return sweeps are filtered out by speed/direction), each
   line is fit as constant-velocity motion, outlier frames are corrected from
   the fit, and "stuck" lines (spot merged with hot material) are
   reconstructed from the expected scan speed starting at their first point.

### Flags (frames where the tracker struggles)

| severity | flag | meaning |
|---|---|---|
| error | `no_spot` | laser considered on but no blob found |
| error | `glitch` | saturated/overflow pixels (65535) in frame |
| error | `jump` | front point moved implausibly far vs previous frame |
| error | `no_dir` | no travel direction could be established |
| error | `lost` | run moves far slower than the scan speed and can't be reconstructed |
| warning | `speed` | line speed differs >35 % from the programmed scan speed |
| warning | `corrected` | front replaced by the line-fit / reconstruction (raw kept) |
| warning | `elongated` | blob merged with still-hot previous track → front may overshoot |
| warning | `multi` | second comparable blob present |
| warning | `edge` | blob touches the image border |
| warning | `turn` | direction reversal (bidi turnaround) |
| info | `slow` | centroid velocity too low to give a direction — reuses last one |
| info | `dim` | peak well below the file's typical peak (line start/end) |
| info | `flyback` | run identified as the flyback return sweep, not a scan line |
| info | `no_line` | fragment too short to belong to a fitted line |
| info | `trim` | point outside the zone's consensus scan-vector range — excluded from the line |
| info | `align` | y snapped onto the zone's parallel/hatch model (raw kept) |

## UI

- **Scan-line plot** (right of the raw frame) — the whole track in sample
  coordinates, one colour per scan line. Hues step by the golden angle, because
  successive lines sit next to each other on the sample and consecutive hues
  would be impossible to tell apart. A white marker rides the plot at the
  current frame, filled with that line's colour; when the laser is off it stays
  at the last tracked position, hollow and dimmed. Click a point to jump to its
  frame, shift-click to load its line into the `line` box.
- **The line picked in the `line` box is highlighted** — drawn at twice the
  weight and full strength while every other line fades back to ~28 % opacity,
  so one line can be followed through the hatch. Points with no line stay
  bright: they are the to-do list, not background.
- **Counters above the plot** —
  `line N · k pts` names the highlighted line and how many points it holds;
  `k not in a line` counts points the line fit could not place (drawn white and
  larger); `k indexing mistakes` counts frames whose line number matches
  *neither* neighbour's. A scan line is traversed in one go, so a line number
  never legitimately appears alone between two others — every one of these is
  an indexing error. They are drawn in red on top of everything else.
- **Assigning lines** (`line N` · `⇢ assign`) — attaches points to a scan line
  by hand, for the ones the fit could not place. With **run** ticked (the
  default) it acts on the whole stretch of frames around the current one that
  share its present line, which is usually the entire orphaned fragment; untick
  it to act on the single frame. Seeking onto an unlined point pre-fills `line`
  with the line it sits closest to, so assigning is normally one click. Line `0`
  detaches points from every line. Assignments are saved in
  `<file>.h5.track.json`, survive **re-track**, clear the `no_line` flag, and
  feed both exports. There is no revert-to-the-automatic-fit button: an
  assignment is changed by assigning a different number.
- **Defining a line's extent** (`⇤ start` · `end ⇥`) — marks the current frame
  as the start or the end of the line in the `line` box. Nothing happens until
  both are marked (in either order; the pending half is shown next to the
  buttons in amber). With both set the line is redefined to span exactly them:
  every tracked frame in between joins it, and anything of that line outside
  the span is detached, landing in the *not in a line* count for reassignment.
  It is the fast way to repair a mis-indexed line — two clicks instead of
  hunting fragment by fragment — but note it takes frames from whatever line
  they were on, so a span reaching into a neighbour will shorten that
  neighbour.
- **Line ends are marked in the plot** by larger circles: a filled circle at
  each line's first point, a ring at its last, so where a line begins and ends
  — and which way it was scanned — is readable at a glance. They scale with
  the highlight like the rest of the line.
- **`✕ hand marks`** deletes every line assignment set by hand on this file, so
  `⟳ auto-assign` can run clean. It asks first, and reports how many it
  removed. **Line indexing only**: the tracked points, your manual points, your
  deletions, the accepted marks and the imposed-track record are all left
  exactly as they are — it cannot change the tracking.
- **`⟳ auto-assign`** gives a line to the points the fit left out, guessing
  only where it is safe. **Nothing set by hand is ever touched**: automatic
  results live in their own store (`auto_lines`) and hand assignments
  (`⇢ assign`, `⇤ start` / `end ⇥`) always win over them, so the button can be
  pressed at any time and as often as you like. It recomputes from scratch on
  every press, which means it also picks up whatever you have corrected since
  the last one. The header counts the two separately (`k auto-assigned ·
  k set by hand`).

  **On a unidirectional file it indexes every line from the laser-off gaps**
  and replaces the fit's numbering outright. The laser goes off between lines,
  so the tracked frames already fall into one stretch per line — no velocity or
  geometry fitting needed. Two rules clean the edges: a stretch shorter than 3
  points, or one whose x rises overall, is a fragment or the return sweep and
  is dropped; and since a new line restarts at a *high* x and works its way
  down, only an upward jump in x opens the next line — a stretch resuming at a
  lower x is the same line continuing after a dropout.

  On the eight reviewed unidirectional masters this gives **exactly 57 lines
  each, covering 100 % of the tracked points**, splitting 19/19/19 across the
  three geometries with clearly separated line lengths:

  | file | lines | zones (lines @ points per line) |
  |---|---|---|
  | `344` P1 | 57 | 19@18-19 \| 19@11-13 \| 19@5-7 |
  | `426` P9 | 57 | 19@26-27 \| 19@16-18 \| 19@7-10 |
  | `477` P14 | 57 | 19@10-11 \| 19@7-8 \| 19@3-4 |
  | `507` P17 | 57 | 19@26-28 \| 19@17-18 \| 19@8-10 |
  | `558` P22 | 57 | 19@10-12 \| 19@7-8 \| 19@3-5 |

  **On a bidirectional file** the laser stays on across a turnaround, so gaps
  alone do not separate the lines — there, gaps separate the three *samples*,
  and inside a sample the lines are split where the travel direction reverses.
  Two details matter. The direction is measured over a ±2-frame window, not
  between neighbouring frames: a single-frame estimate flips on tracking noise
  and produced 94 cuts instead of 57 on one file. And a piece far shorter in x
  than the lines around it is a wobble at a turnaround — or the front edge
  jumping back when the blob merges with the hot trail — so it is absorbed and
  the pieces left facing the same way are re-joined. "Far shorter" is judged
  against the neighbouring lines (35 % of the local median), because the three
  samples have quite different line lengths.

  **This works on reviewed files.** Where the laser-off and jump phases have
  been cleaned up by hand, 16 of the 17 reviewed masters index to exactly 57
  lines, 19/19/19 across the samples, covering 100 % of the tracked points —
  9 of 9 unidirectional and 7 of 8 bidirectional (`457` P12 gives 56, merging
  two lines in the small sample). On files that have **not** been reviewed the
  raw track still contains the cooling tails and return sweeps, and the
  segmentation has nothing clean to cut on: `386` P5 collapses to 5 "lines",
  `355` P2 and `396` P6 to 43. Review a file first, then index it.

  | file | not in a line | filled | indexing mistakes |
  |---|---|---|---|
  | `457` P12 | 47 → 16 | 31 | 0 → 0 |
  | `487` P15 | 230 → 69 | 161 | 0 → 0 |
  | `527` P19 | 328 → 181 | 147 | 0 → 0 |
  | `568` P23 | 260 → 128 | 132 | 0 → 0 |
- **Timeline** — one column per frame group: green tracked, red/orange/blue flagged
  (error/warning/info), purple manual, teal accepted, gray laser off. Click/drag to seek.
- **flag ⇤ / ⇥ buttons** (`n`/`p`) step through frames needing review; the
  checkboxes choose which severities count.
- **Click on the image** to set a manual front point for the current frame
  (purple crosshair, overrides auto). `c` clears it, `a` marks a flagged frame
  as reviewed-OK. Edits auto-save to `<file>.h5.track.json` next to the data.
- **Deleting points** — `d` (🗑 point) removes the tracked point of the current
  frame without replacing it; use it where the laser is off and the tracker
  follows the cooling hot spot. `⇧`+`D` deletes from the current frame to the
  end of the tracked run, which clears a whole cooling tail in one press.
  Deleted frames show a dim ✕ where the rejected point was and appear in
  mauve on the timeline; pressing `d` again restores them. They are excluded
  from the line export and appear in the per-frame CSV with empty coordinates
  and `source = deleted`.
- **reference** overlay shows the manual ImageJ CSV (matched by run number)
  as a cyan square — note the CSV marks the particle *center*, so the tracked
  front edge should lead it by roughly the spot radius.
- **re-track** re-runs with the chosen thresholds (manual points are kept).
- **Export CSV** → per-frame table: `frame, slice, line, x_front, y_front,
  x_raw, y_raw, x_centroid, y_centroid, peak, area, dirx, diry, flags,
  source, accepted` (`x_raw/y_raw` = measured value before correction).
- **Export lines** → 57-line array (`L01_x, L01_y … L57_x, L57_y`): columns
  1–19 big (6 mm), 20–38 medium (4 mm), 39–57 small (2 mm) geometry; each
  column holds the successive front points of that line, `NaN`-padded, and a
  line that could not be tracked at all is entirely `NaN`.
- Contrast is fixed across frames (no flicker during playback); adjust
  min/max or hit **reset** for the file's global range.

Keyboard: `←/→` step (±20 with Shift), `space` play, `n/p` next/prev flagged,
`a` accept, `c` clear manual point.

## Validation

Against the two manual ImageJ CSVs: lateral offset median ≈ 0 (σ < 5 px);
the front edge leads the manual center by ~9 px (uni, 500 mm/s) / ~12 px
(bidi, 700 mm/s), consistent with tracking the leading edge rather than the
spot center. ~93 % of frames with outlier deviations carry at least one flag.
