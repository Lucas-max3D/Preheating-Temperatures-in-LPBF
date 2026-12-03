# Hatch Return Time governs local preheating in laser powder bed fusion

Code and derived data for the paper of that name — Schlenger, DePond, Guss, Buttard
and Logé.

Three small web apps open the data this study is built on: the high-speed infrared
recordings of Ti-6Al-4V powder bed fusion, and the finite-element heat conduction
simulations of the same builds. Alongside them are the analysis scripts that turn the
recordings into the published preheating temperatures, and every number derived from
them. The recordings and the simulations themselves are far too large for a repository
and live in a Zenodo deposit.

```
pip install -r requirements.txt
python apps/tracker/app.py            # http://127.0.0.1:8124  a recording, and its track
python apps/sim_viewer/app.py         # http://127.0.0.1:8132  a simulated top surface
python apps/ats_viewer/app.py         # http://127.0.0.1:8130  a raw FLIR .ats sequence
```

The apps are viewers. They open a file, draw it, and in the tracker's case let the melt
pool front be tracked and corrected by hand; nothing in them fits, pools or plots the
published quantities. That work is in `analysis/` and `results/`, which run on the
shipped tables and need no recordings at all.

## What is here

| | |
|---|---|
| `apps/tracker` | Opens a recording frame by frame and tracks the melt pool front in it, with the track correctable by hand. This is where the measured positions come from. |
| `apps/sim_viewer` | Opens a simulation and draws its top surface as a camera-like frame, so a run can be read the same way a recording is. |
| `apps/ats_viewer` | Opens the raw FLIR `.ats` sequences, with a standalone `atsfile.py` to import from your own code. |
| `analysis/` | The scripts that produce the published numbers — `preheat.py`, the read-out itself, then the read-out lead study, the window-width study and the simulation exports. |
| `calibration/` | The two count-to-temperature tables and what is known about them. |
| `data/` | The hand-corrected tracking, the preheating results at ten window widths, and the derived tables. |
| `results/figures_15/` | A self-contained bundle that regenerates Figure 15 and the read-out lead tables, with the data behind them as flat CSV. |
| `results/calibration_check/` | The calibration tables checked against FLIR's own conversion, with figures. |
| `docs/` | One document per app. |

Start with [`docs/tracker.md`](docs/tracker.md) for how a measurement is made, and
[`results/figures_15/HANDOFF.md`](results/figures_15/HANDOFF.md) for how Figure 15 is
built from it.

## Getting the recordings

The recordings and one complete simulation are deposited separately on Zenodo, under
[10.5281/zenodo.24744841](https://doi.org/10.5281/zenodo.24744841) — 47.9 GB,
CC-BY-4.0. That is the concept DOI, which always resolves to the newest version of the
deposit.

Put the recordings in `data/masters/`, beside the sidecar files already there, and the
tracker will list them. **Keep the file names exactly as deposited**, with the one
exception below: the camera configuration, the scan speed and the direction are read out
of the name, and each recording's hand-corrected track and preheating readings are found
by appending to it, so a renamed file silently loses all of them.

**`344_ P1_Sep_uni_180W_700mms_L6.h5` has to be renamed.** It was deposited without the
`LT` in its name, but it is an LT recording. Rename it to
`344_ P1_Sep_uni_LT_180W_700mms_L6.h5` after downloading, or it opens without a
temperature axis, without its frame rate, and without the track and preheating readings
that are shipped here for it.

**Twenty of the twenty-four recordings are deposited**, for size. Not deposited:
`355_ P2_Sep_uni_HT_180W_700mms_L6`, `436_ P10_Sep_uni_HT_150W_500mms_L6`,
`446_ P11_Sep_bidi_LT_150W_500mms_L6` and `527_ P19_Sep_bidi_LT_128W_500mms_L6`, nor the
six further recordings from other layers. Their tracks and preheating readings are in
`data/masters/` all the same, so every published number can still be checked from the
shipped data; only those recordings themselves cannot be reopened.

The simulation is one condition of the `Large` geometry — 180 W, bidirectional, the
folder speed of 500 mm/s (the event series runs at twice it, see
[`docs/sim_viewer.md`](docs/sim_viewer.md)). Put its files in
`data/simulations/Large/180W_500mms_bidi/` and convert the 16.7 GB surface dump once:

```
python apps/sim_viewer/convert_top.py "data/simulations/Large/180W_500mms_bidi"
```

The condition then appears in the viewer. Only `nodes_top.csv` and `topNodes.txt` are
needed for that; the rest of the deposit's simulation files are the Abaqus input deck and
the other node sets, kept so the export can be repeated.

Every location can be moved with an environment variable instead; `lpbf_paths.py` lists
them and `python lpbf_paths.py` prints what they currently resolve to.

## How the paper maps onto this repository

Table 1 of the paper numbers six process parameter combinations, and they are exactly the
six conditions here. **The paper's 152 W is written 150 W in the file names** — this is a
naming difference only, the same recordings:

| PPC | power | speed | file names | NE | VED (J/mm³) |
|---|---|---|---|---|---|
| 1 | 128 W | 500 mm/s | `128W_500mms` | 17.3 | 51.2 |
| 2 | 152 W | 500 mm/s | `150W_500mms` | 20.6 | 60.8 |
| 3 | 152 W | 700 mm/s | `150W_700mms` | 17.3 | 43.4 |
| 4 | 180 W | 500 mm/s | `180W_500mms` | 24.3 | 72.0 |
| 5 | 180 W | 700 mm/s | `180W_700mms` | 20.6 | 51.4 |
| 6 | 213 W | 700 mm/s | `213W_700mms` | 24.3 | 60.9 |

Normalized Enthalpy and Volumetric Energy Density are evaluated at an absorptivity of
**A = 0.5**, printed in the caption of Table 1. Both are linear in it, so another value
slides the x axis of Figure 12 and changes nothing else.

`Large`, `medium` and `Small` in the file names are the 6, 4 and 2 mm scan vector lengths.
The other constants: 50 µm hatch, 50 µm layer thickness, 19 tracks per layer, 1 mm sample
width, 1000 mm/s jump speed, an 85 µm spot (d4σ), a 42 µm camera pixel on the build plate,
a 9 × 9 px read-out window (378 µm), emissivity 0.35, lines 6–14 taken as steady state,
and ten experimental layers per condition.

The hatch return time is Eq. 4 and 5:

```
unidirectional   HRT = L/V + sqrt(h² + L²)/V_jump     constant along a track
bidirectional    HRT = 2·ΔL/V + h/V_jump              grows from the turnaround
```

and the model of Eq. 6, with the HRT in milliseconds:

```
T(HRT) = a · HRT^(−b) · exp(−c/HRT)
```

| fit | a | b | c (ms) | R² |
|---|---|---|---|---|
| measurement (Figure 15b) | 1124 | 0.210 | 0.044 | 0.68 |
| simulation (Figure 16) | 1335 | 0.302 | 0.135 | 0.71 |

`results/figures_15/regenerate.py` reproduces the measurement row from the CSV files
beside it: a = 1123.5, b = 0.210, c = 0.0445, R² = 0.677, 59.3 K RMS over the 4350
readings of lines 6–14. A PDF loses the superscripts when copied; the form above is the
one that reproduces those coefficients.

## What the data contains

Twenty-four recordings: twelve scan configurations — six PPCs × unidirectional and
bidirectional — each recorded once at the low-temperature and once at the
high-temperature camera setting. Every recording holds the 2, 4 and 6 mm samples in one
field of view, which is how twenty-four recordings give the paper's 36 conditions and 72
data sets of ten layers. Twenty of them are in the Zenodo deposit — see above for which
four are not, and why.

`data/masters/` holds, for each recording, the files the tracker writes beside it:

| suffix | what it is | count |
|---|---|---|
| `.track.json` | the front track, **including every hand correction** | 30 |
| `.mastertrack.json` | the reference track the corrections were transferred from | 24 |
| `.globalpreheat.json` | preheating readings, 5 px window (the tracker's default) | 24 |
| `.globalpreheat.wN.json` | the same at a window width of N pixels, N = 1, 3, 7, 9, 11, 13, 15, 19, 25 | 24 each |

The paper reads the **9 px** window. Six further recordings, from other layers of the same
builds, carry a hand-corrected track only and contribute no preheating reading.

`data/figures/` holds the data behind Figures 9–13 and 15 as flat CSV, one file per
panel. `data/analysis/` holds the derived tables: the preheating grid at each window
width (`measured_grid_w*.json`), the read-out lead study (`lead_*.json`), the reading rule
the paper uses (`rule_paper.json`), and the simulated readings the measurement is compared
against (`sim_points_paper.csv` — **filter `rule == 1`**, it holds a whole parameter grid).

### Known defects of the recordings

Documented here because nothing in the file names reveals them:

* **Two recordings are mislabelled.** `554_ P22_Sep_uni_HT_213W_700mms_L2` and
  `555_ P22_Sep_uni_HT_213W_700mms_L3` are named `HT` but were recorded with the LT
  setting, so they run at 2175 fps rather than 1209. Anything that infers the frame rate
  from the file name — the tracker does — is wrong by a factor 1.8 on those two. Neither
  contributes a preheating reading: both carry a hand-corrected track only.
  **Read the frame rate from the file header, not from the name.**
* Every recording drops roughly 49 ms of frames about once a second, so a frame index is
  not a uniform clock. Convert to time through the header timestamps.
* A few recordings contain a single frame with a corrupted read-out line, which reads
  65535.
* `LT` and `HT` are camera settings, not a qualitative label: at emissivity 0.35 the
  factory-calibrated window is 262–941 °C at 2175 Hz for LT and 671–1641 °C at 1209 Hz for
  HT (Table 2).

## Calibration

`calibration/` holds the two count-to-temperature tables the whole pipeline uses: pixel
count in column 0, then temperature in °C at five emissivities. They were verified against
FLIR's own per-frame exports of the same recordings, which the first four columns reproduce
to 0.001 K.

**The fifth column is emissivity 0.6, not the 0.5 it is labelled.** This was found in
December 2026 and the code was corrected; the paper's working point, ε = 0.35, is
interpolated between the 0.3 and 0.4 columns and is unaffected, agreeing with FLIR's own
conversion to 0.09 K rms on LT and 0.27 K on HT. Anything quoting an emissivity above 0.4
from an earlier version of this code is wrong. Between tabulated emissivities the
interpolation is 1/T linear in ln ε, which Wien's law motivates; the numbers are in
[`docs/tracker.md`](docs/tracker.md).

[`results/calibration_check/`](results/calibration_check/) carries the method, the figures,
and `verify_fix.py`, which re-checks the whole ladder against FLIR's conversion and should
be re-run after any change to the tables or the interpolation.

## Licence

Code is MIT (`LICENSE`). The data and derived tables under `data/` and `results/`, and the
documents in `docs/`, are CC-BY-4.0 (`LICENSE-DATA`). The calibration tables in
`calibration/` are the camera manufacturer's conversion, reproduced here only so the
measurements can be checked; see `calibration/README.md`.

## Reproducing

```
python lpbf_paths.py                                  # where everything resolves to
cd results/figures_15        && python regenerate.py  # Figure 15 and the tables behind it
cd results/calibration_check && python verify_fix.py  # the calibration, against FLIR's own
```

Neither needs the recordings. Opening a recording in the tracker, or recomputing the
preheating results from scratch, needs the Zenodo deposit.
