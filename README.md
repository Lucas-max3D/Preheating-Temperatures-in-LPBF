# Preheating Temperatures in LPBF

Code and derived data for **"Unveiling Preheating Temperatures during LPBF"**.

Four small web apps and a set of analysis scripts turn high-speed infrared recordings of
laser powder bed fusion into pre-heat temperatures ahead of the laser, and set those
measurements against Abaqus simulations of the same builds. The recordings themselves are
far too large for a repository and live in a Zenodo deposit; everything needed to read
them, and every number derived from them, is here.

```
pip install -r requirements.txt
python apps/preheat_viewer/app.py        # http://127.0.0.1:8131 — works straight away
```

The pre-heat viewer needs no recordings at all: the per-recording results it reads are in
`data/masters/`, so the figures of the paper can be explored, and recomputed, on a fresh
clone.

## What is here

| | |
|---|---|
| `apps/tracker` | Tracks the laser spot frame by frame, lets the tracking be corrected by hand, and reads the pre-heat temperature in a box ahead of the spot. This is where the measurements come from. |
| `apps/preheat_viewer` | Every condition at once: the pre-heat curves, the hatch return time model, and the comparison against simulation. Reads the tracker's results. |
| `apps/sim_viewer` | The simulated top surface as a camera-like frame, so a run can be read the same way a recording is. |
| `apps/ats_viewer` | A reader and viewer for the raw FLIR `.ats` sequences, with a standalone `atsfile.py` to import from your own code. |
| `analysis/` | The scripts that produce the published numbers — the read-out lead study, the box-width study, the simulation exports. |
| `calibration/` | The two count-to-temperature tables and what is known about them. |
| `data/` | The hand-corrected tracking, the pre-heat results at ten box widths, and the derived tables. |
| `results/figures_15/` | A self-contained bundle that regenerates Figures 15a and 15b, with the data behind them as flat CSV. |
| `results/calibration_check/` | The calibration tables checked against FLIR's own conversion, with figures. |
| `docs/` | One document per app. |

Start with [`docs/tracker.md`](docs/tracker.md) for how a measurement is made, and
[`results/figures_15/HANDOFF.md`](results/figures_15/HANDOFF.md) for how the figures are
built from it.

## Getting the recordings

The 24 master recordings (about 25 GB) and one complete Abaqus simulation are deposited
separately on Zenodo — see `CITATION.cff` for the DOI once it is minted. Unpack the
recordings into `data/masters/`, beside the sidecar files already there, and the tracker
will find them. Unpack the simulation into `data/simulations/<size>/<condition>/`.

Every location can be moved with an environment variable instead; `lpbf_paths.py` lists
them and `python lpbf_paths.py` prints what they currently resolve to.

## How the paper maps onto this repository

Table 1 of the paper numbers six process parameter combinations, and they are exactly the
six conditions here. **The paper's 152 W is written 150 W in the file names** — this is a
naming difference only, the same material:

| PPC | paper | file names | NE | VED (J/mm³) |
|---|---|---|---|---|
| 1 | 128 W, 500 mm/s | `128W_500mms` | 20.8 | 61.4 |
| 2 | 152 W, 500 mm/s | `150W_500mms` | 24.7 | 73 |
| 3 | 152 W, 700 mm/s | `150W_700mms` | 20.8 | 52.1 |
| 4 | 180 W, 500 mm/s | `180W_500mms` | 29.2 | 86.2 |
| 5 | 180 W, 700 mm/s | `180W_700mms` | 24.7 | 61.4 |
| 6 | 213 W, 700 mm/s | `213W_700mms` | 29.2 | 73 |

`Large`, `medium` and `Small` are the 6, 4 and 2 mm scan vector lengths. Other constants:
50 µm hatch, 50 µm layer, 1000 mm/s jump speed, 19 lines per layer, 1 mm sample width,
emissivity 0.350, lines 6–14 taken as steady state, ten experimental layers per condition.
The absorptivity that makes Table 1's NE and VED reproduce is **α = 0.6**; it is not
printed in the paper, and both figures are linear in it.

The hatch return time is Eq. 5 and 6:

```
unidirectional   HRT = L/V + hypot(h, L)/v_jump      constant along a track
bidirectional    HRT = 2·ΔL/V + h/v_jump             grows from the turnaround
```

and the model fitted in Figures 15b and 16 is `T(HRT) = a·HRT^(−b)·exp(−c/HRT)` with HRT
in milliseconds. The PDF loses the superscripts when copied; this is the form that
reproduces the printed coefficients.

## What the data contains

`data/masters/` holds, for each recording, the files the tracker writes beside it:

| suffix | what it is | count |
|---|---|---|
| `.track.json` | the spot track, **including every hand correction** | 30 |
| `.mastertrack.json` | the reference track the corrections were imposed from | 24 |
| `.globalpreheat.json` | pre-heat readings, 5 px box (the default) | 24 |
| `.globalpreheat.wN.json` | the same at a box width of N pixels, N = 1, 3, 7, 9, 11, 13, 15, 19, 25 | 24 each |

Twenty-four recordings carry the full set and are the ones the paper analyses; six further
recordings carry a hand-corrected track only, from other layers of the same builds.

`data/analysis/` holds the derived tables: the pre-heat grid at each box width
(`measured_grid_w*.json`), the read-out lead study (`lead_*.json`), the reading rule the
paper uses (`rule_paper.json`), and the simulated readings the measurement is compared
against (`sim_points_paper.csv` — **filter `rule == 1`**, it holds a whole parameter grid).

### Known defects of the recordings

Documented here because nothing in the file names reveals them:

* **Two recordings are mislabelled.** `554_ P22_Sep_uni_HT_213W_700mms_L2` and
  `555_ P22_Sep_uni_HT_213W_700mms_L3` are named `HT` but were recorded with the LT
  preset, so they run at 2175.62 fps rather than 1209.02. Anything that infers the frame
  rate from the file name — the tracker does — is wrong by a factor 1.8 on those two.
  Neither contributes a pre-heat reading to the paper: both carry a hand-corrected track
  only. **Read the frame rate from the file header, not from the name.**
* Every recording drops roughly 49 ms of frames about once a second, so a frame index is
  not a uniform clock. Convert to time through the header timestamps.
* A few recordings contain a single frame with a corrupted read-out line, which reads
  65535.
* `LT` and `HT` are camera calibration presets, not a qualitative label: LT covers roughly
  200–600 °C at 2175.62 fps, HT roughly 500–1200 °C at 1209.02 fps.

## Calibration

`calibration/` holds the two count-to-temperature tables the whole pipeline uses:
pixel count in column 0, then temperature in °C at five emissivities. They were verified
against FLIR's own per-frame exports of the same recordings — see
[`results/calibration_check/README.md`](results/calibration_check/README.md), which
carries the method and the figures. The first four columns reproduce FLIR's conversion to
0.001 K.

**The fifth column is emissivity 0.6, not the 0.5 it is labelled.** This was found in
December 2026 and the code was corrected; the paper's working point, ε = 0.350, is
interpolated between the 0.3 and 0.4 columns and is unaffected, agreeing with FLIR's own
conversion to 0.09 K rms on LT and 0.27 K on HT. Anything quoting an emissivity above 0.4
from an earlier version of this code is wrong. `results/calibration_check/verify_fix.py`
re-checks the whole ladder against FLIR's conversion and should be re-run after any change
to the tables or the interpolation.

Between tabulated emissivities the interpolation is **1/T linear in ln ε**, which Wien's
law motivates and which beats interpolating T linearly in ε by thirty to fifty times; the
numbers are in [`docs/tracker.md`](docs/tracker.md).

## The camera pixel on the sample

**42 µm**, everywhere: `apps/tracker`, `apps/ats_viewer`, the browser UI of both viewers,
and the pre-heat analysis (`analysis/preheat_lead.py`, `preheat_widths.py`,
`lead_bundle.py`). It is the value every pre-heat geometry in the paper is quoted at — the
box sizes, the stand-off distances, the read-out leads. The paper's 9 px reading box is
378 µm.

Earlier versions of the two apps carried 40 µm, which entered only the spot-displacement
sanity check the tracker prints, never a temperature or a distance in the paper. If you
have results from such a version, the pre-heat numbers are unaffected.

## Licence

Code is MIT (`LICENSE`). The data and derived tables under `data/` and `results/`, and the
documents in `docs/`, are CC-BY-4.0 (`LICENSE-DATA`). The calibration tables in
`calibration/` are the camera manufacturer's conversion, reproduced here only so the
measurements can be checked; see `calibration/README.md`.

## Reproducing

```
python lpbf_paths.py                               # where everything resolves to
python apps/preheat_viewer/app.py                  # the figures, from the shipped results
cd results/figures_15     && python regenerate.py   # Figures 15a/b and the tables behind them
cd results/calibration_check && python verify_fix.py  # the calibration, against FLIR's own
```

The first and last need nothing but this repository. Re-running the tracker, or
recomputing the pre-heat results from scratch, needs the recordings from Zenodo.
