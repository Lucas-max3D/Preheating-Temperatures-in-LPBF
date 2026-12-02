# Calibration check — the count-to-temperature tables against FLIR's own conversion

What the paper's pipeline uses, checked against FLIR's own per-frame exports of the
same recordings. Those exports are a validation set rather than a result, and they are
bulky, so they are not redistributed here: set `LPBF_CONVERSION_VIDEOS` to a copy of
them to re-run the comparison end to end. Without them, `direct.npz` in this directory
still carries the recovered conversion, which is all `figures.py` and `verify_fix.py`
need. Everything here was computed from reads; no input was modified.

## What is under test

Both apps load the same two files and nothing else:

| | |
|---|---|
| table | `calibration/{Low,High}TemperatureCalibration.csv` |
| loaded by | `apps/tracker/app.py` (`CALIB_DIR`, `calibration`, `temp_of`) and `apps/analysis/app.py`, which carry the same code |
| layout | column 0 = pixel count, columns 1–5 = temperature in °C, one per emissivity |
| declared emissivities | `CALIB_EM = [0.1, 0.2, 0.3, 0.4, 0.5]` (HT's 0.2 column is all zeros and is dropped) |
| calibrated window | LT 965–14951 counts, HT 2589–21845; outside it both tables hold a constant and `temp_of` returns `None` rather than inventing a reading |
| the paper's working point | ε = 0.350, interpolated between the 0.3 and 0.4 columns with 1/T linear in ln ε |

## How the check was made

`Conversion_videos` holds four recordings exported frame by frame as CSV, each at
several emissivities, and two of them exported as **counts** and **radiance** as well:

| recording | preset | exports |
|---|---|---|
| 044 P1_uni_180W_500mms_L4 | LT (preset 1, 2175.62 Hz, 27.6 µs, filter 1) | T at 0.1 / 0.3 / 0.4 / 0.5, **counts** and **radiance** at 0.3 |
| 311 P10_bidi_213W_700mms_HT_L4 | HT (preset 2, 1209.02 Hz, 707 µs, filter 3) | T at 0.1 / 0.3 / 0.4 / 0.5, **counts** and **radiance** at 0.4 |
| 567 P23_Sep_bidi_LT_213W_700mms_L5 | LT | T at 0.1 / 0.2 / 0.3 / 0.4 / **0.6** |
| 581 P24_Sep_bidi_HT_213W_700mms_L9 | HT | T at 0.1 / 0.3 / 0.4 / **0.6** |

Three independent routes, deliberately overlapping:

1. **Direct, no interpolation at all.** Where a recording has both a counts export and a
   temperature export, FLIR's temperature is a measured number for each count that
   actually occurs. The table row at that count is compared to it. (It is single-valued:
   within one count the exported temperature never varies, worst spread 0.)
2. **FLIR's own chain.** From the counts/radiance/temperature triple, counts → apparent
   radiance → temperature is read off with no model. Emissivity enters as
   `L_obj = L_app / ε`, which the exports confirm to 1 part in 10⁴
   (ε implied by each export: 0.10002, 0.30002, 0.40000, 0.49996). This gives an exact
   conversion at emissivities that were never exported — 0.350 above all.
3. **Two recordings held back.** 567 and 581 have no counts export, so their ε = 0.3
   export is inverted through the column, which recovers the counts, and every other
   export is then predicted. These recordings were taken on different days and layers
   from the two used to build the chain.

## Verdict, column by column

Table minus FLIR's own export, over the calibrated window:

| column as labelled | LT | HT |
|---|---|---|
| 0.1 | **exact** (max 0.000 K, n = 12 662) | **exact** (max 0.001 K, n = 2 910) |
| 0.2 | **exact** (max 0.000 K, via 567) | all zeros — not measured, correctly dropped |
| 0.3 | **exact** (max 0.000 K) | **exact** (max 0.001 K) |
| 0.4 | **exact** (max 0.000 K, via 567) | **exact** (max 0.001 K) |
| **0.5** | **wrong label — the column is ε = 0.6**, mean −36.6 K, max 55.4 K | **wrong label — the column is ε = 0.6**, mean −56.6 K, max 101.1 K |

The fifth column is confirmed to be ε = 0.6 two ways that share nothing:

* against FLIR's own radiance chain it comes out at ε = 0.6000 (HT) and 0.5997 (LT),
  with the 5th and 95th percentiles over counts inside 0.0015 of that;
* the ε = 0.6 exports of 567 (LT) and 581 (HT) — different recordings — are reproduced
  by it to **0.000 K**.

So `CALIB_EM` should read `[0.1, 0.2, 0.3, 0.4, 0.6]`, not `[0.1, 0.2, 0.3, 0.4, 0.5]`.

### Fixed, 2026-12-02

`CALIB_EM` now ends in 0.6 in both `laser_spot_tracker_all_files\app.py` and
`preheat_viewer\app.py`, and the four emissivity inputs in the two `static\index.html`
files accept up to 0.6 instead of stopping at 0.5. `verify_fix.py` imports the tracker's
own `temp_of` — not a copy of it — and checks it against FLIR's conversion from 0.1 to
0.6; run it after any change to the tables or the interpolation:

| | LT | HT |
|---|---|---|
| 0.10 | 0.96 K | 0.18 K |
| 0.20 | 0.42 K | **17.90 K** — no 0.2 column, interpolated across 0.1 → 0.3 |
| 0.30 | 0.11 K | 0.09 K |
| **0.35** | **0.25 K** | **0.95 K** |
| 0.40 | 0.29 K | 0.08 K |
| 0.45 | 0.37 K | 0.99 K |
| 0.50 | 0.44 K | 1.04 K |
| 0.55 | 0.49 K | 0.70 K |
| 0.60 | 0.53 K | 0.11 K |

(worst departure over every count the exports cover). The one that remains is HT at
ε ≈ 0.2, and it is not the fix's doing: the HT table has no 0.2 column, so `temp_of`
interpolates across a gap three times as wide as any other. LT, whose 0.2 column exists,
is accurate to 0.42 K there, so the 1/T-against-ln ε scheme is sound — it is the missing
column that costs the 18 K. The docstring's "within 2.6 K" was measured by filling LT's
0.2 from its neighbours and holds for LT only; **do not read HT between 0.1 and 0.3**. The
calibration CSVs themselves were not touched.

## What this does and does not touch in the paper

**It does not touch the published numbers.** ε = 0.350 is interpolated between the 0.3
and 0.4 columns, both exact, and the fifth column never enters. Against FLIR's own chain
the interpolated 0.350 curve is accurate to

| | mean | rms | max |
|---|---|---|---|
| LT | −0.05 K | 0.09 K | 0.20 K |
| HT | −0.23 K | 0.27 K | 0.96 K |

and all **4350 readings of `readings_published.csv` lie inside the count range an actual
FLIR export covers** — LT 2500–13541 within 965–15133, HT 2741–5538 within 2589–7852.
The verification therefore covers the paper completely, not just in principle.

**It does touch the emissivity sweep.** In `analysis/measured_grid_w9.json` the rungs run
0.150 to 0.600 in steps of 0.025. Rungs 0.150–0.400 are right. Above that:

* 0.425–0.475 interpolate towards an upper anchor labelled 0.5 that is really 0.6, so they
  are too cold;
* `temp_of` clamps anything above the last declared emissivity, so **0.500, 0.525, 0.550,
  0.575 and 0.600 are byte-identical** (e.g. case `1|bidi|2`: 709.629 °C at every one of
  them). That is the "the sweep saturates at 0.500" note in `make_handover.py` — it is the
  clamp, not physics.
* The saturated value is the true ε = 0.600 reading, so the top rung is right by accident
  and the five rungs below it are mislabelled.

Anything that quotes the sweep above ε = 0.4 — including the statement that the fitted
emissivity "came out nearest 0.35" — should be re-derived after the fix. The fix itself is
one character in two files and leaves every number at 0.350 untouched.

## Other things the check turned up

* **044 has no `_LT_` or `_HT_` in its name**, so `app.file_config` returns `None` for it
  and the tracker cannot process it. Its headers say preset 1, 2175.62 Hz, 27.6 µs — it is
  LT. (Relevant to the two known mislabelled files.)
* **The 0.4 export of 044 alone sits ≈1.1 K off** both the table and FLIR's own chain
  (mean −1.06 K, max 1.64 K). The 0.4 export of 567 matches the column exactly, so this is
  one export of one recording, not a table error. No reading in the paper depends on it.
* **The HT table's slope breaks at count 8854 (1535 °C at ε = 0.4)**, where it drops from
  11.1 to 7.4 K per 100 counts. That is far above anything the paper reads (HT tops out at
  5538 counts, 1207 °C) and also above the highest count any export covers (7852), so the
  HT table is unverified above ≈7850 counts. Melt-pool work would need to check it.
* **The frame CSVs record no emissivity and no object distance.** The only record of either
  is the folder name. The headers do carry preset, frame rate, integration time, filter ID,
  saturation threshold (15000) and the FPA temperatures.
* **The export file names are off by one**: `..._2060.csv` holds `FrameNumber = 2061`. The
  convention is the same in every export, so frame-to-frame comparisons line up.

## Figures

| file | what it shows |
|---|---|
| `calib_curves` | count → temperature for every column of both tables, with the paper's 0.350 and the band of counts the readings occupy |
| `calib_curves_low` | the same over the reading band only |
| `calib_residual` | table minus FLIR's own export, per emissivity — flat at zero except where noted |
| `calib_fifth_column` | the column labelled 0.5 lying on FLIR's ε = 0.6 curve, not its ε = 0.5 curve |
| `calib_sensitivity` | what moving the adopted emissivity by ±0.02 / ±0.05 / ±0.10 is worth, in K, across the reading range |

Each is written as PNG and PDF.

## Rebuilding

`common.py` holds the table reader and the frame reader, `step*.py` the checks in order,
`figures.py` the plots. They read the share and the two CSVs and write nothing but the
figures:

```
python step8.py      # the strict comparison; writes direct.npz
python figures.py    # the five figures (CALIB_OUT picks the directory)
```

`step1`–`step3` are the first pass (end-to-end match, preset identification, effective
emissivity through the table), `step4` the Wien-law look at the columns — its residuals
are the band's real curvature, not a fault, which is why the radiance chain replaced it —
`step5`–`step6` the chain, `step7` the held-back recordings, `step9` where the paper's own
readings sit.
