# Simulation Top Surface Viewer

Shows the Abaqus AM simulations under
`data/simulations/<size>/<condition>/` — the NT11
temperature field on the **top surface**, the plane the laser runs on and the
one the FLIR camera sees.

The top surface is a regular grid of nodes, so **one node is one pixel** and a
simulated frame is the direct counterpart of a measured one.

## Run

```
python apps/sim_viewer/app.py        # http://127.0.0.1:8132
```

Port **8132** (tracker 8124, ATS viewer 8130). Needs
`flask` and `numpy`. A condition has to be converted once before it appears as
selectable — see below.

## The `.odb` is not read

`Job-1.odb` is 3.4 GB of proprietary binary. The only supported reader is
Abaqus's own `odbAccess` API, and **there is no Abaqus installation on this
machine** (no `SIMULIA`/`Dassault` directories, nothing on `PATH`, nothing in
the registry). No trustworthy third-party parser exists for it either.

That costs nothing here, because the field was already exported from the odb
by `AbaqusExportLarge.py`:

| file | what |
|---|---|
| `topNodes.txt` | 37 MB — `label, x, y, z` for the 724 203 nodes of `PART-6-1` |
| `nodes_top.csv` | 16.6 GB — `writeXYReport` of NT11 for those nodes |
| `bottomNodes.txt`, `nodes_bottom.csv` | the same for `PART-4-1` below it |

If you ever want a field the export did not cover (fluxes, the other parts, a
different variable), that does need Abaqus and has to be re-exported on a
machine that has it.

## Converting a condition

```
python apps/sim_viewer/convert_top.py "<the condition folder>" [cache dir]
```

With no arguments it takes the condition from `lpbf_paths.SIM_DIR` and writes the
cache under `LPBF_CACHE`.

Writes into `%LOCALAPPDATA%\FlirSimCache\<Size>_<condition>\`:

| file | size |
|---|---|
| `top_NT11.npy` | `(477, 201, 1201)` float32 — 461 MB |
| `times.npy`, `x.npy`, `y.npy` | the axes |
| `meta.json` | grid, ranges, units, provenance |

Kept out of the repository and out of any synced folder on purpose: 461 MB per
condition would sync forever, and the inputs are read-only by convention. The
cache location follows `LPBF_CACHE`.

### Why a conversion is needed at all

`nodes_top.csv` is `SEPARATE_TABLES` layout: one table per node, each repeating
the same 477 time points. Reading a single frame that way means touching all
16.6 GB. Converted, a frame is a 966 KB slice of a local file.

The conversion exploits two things about the dump:

**It is a fixed-record file in disguise.** Abaqus writes fixed-width records
with CRLF endings, so every table is exactly 23 000 bytes (the first is 22 996,
having two fewer leading blank lines) and every record is 48. Any node can be
reached by arithmetic. The predicted total, 16 656 668 996 bytes, matches the
file to within the 8 trailing bytes at EOF, and the `N: <label>` header of each
run is checked before its data is read — a wrong offset fails loudly instead of
silently returning the neighbouring node's history.

**Only a third of the file is wanted.** Node labels cycle z = 0.010, 0.005,
0.000 in blocks of 1201 (one y-column each), so the surface is 201 contiguous
runs of 1201 nodes. That is 5.5 GB read instead of 16.6 — about 5 minutes at
the ~20 MB/s the share sustains for this access pattern.

**Both columns are parsed and the time half thrown away.** Slicing the
temperature out by fixed column is tempting and wrong: Abaqus does not
right-align the field. Most values print as `1.03555E+03` starting at column 35,
but a round one prints as `1000.` starting at 32, so a fixed slice either clips
a digit or splits a number — silently, on roughly one record in a hundred
thousand. Parsing both columns costs one extra pass over 26 MB per run and
cannot go quietly wrong.

## The model, as the deck actually defines it

Read out of `Job-1.inp`, not assumed:

- **Units** mm, s, K; power in mW (the mm–tonne–s system), so the `128000.` in
  the event series is **128 W**.
- **Geometry** six part instances stacked in z. `PART-6-1` is the top layer,
  translated to global z −0.01…0, so its local z = 0.010 plane is **global
  z = 0** — exactly where the laser trajectory runs. `PART-4-1` sits directly
  below at −0.05…−0.01. The surface is 201 × 1201 nodes at **5 µm pitch**,
  spanning **1 mm (x) × 6 mm (y)**.
- **Heat source** Goldak, a = b = c_f = c_r = 0.05 mm, absorption 0.5.
- **Scan** 19 lines at x = 0.05…0.95 mm, 50 µm hatch, each traversing the full
  6 mm in y, alternating direction — bidirectional, matching the condition name.
- **Initial and boundary** 300 K throughout, `Set-6` held at 300 K.
- **Output** 477 time points: t = 0, then 475 points from 100 ms to 215.8 ms,
  then a single t = 400 s frame. The analysis itself ran to 400 s and completed.

The deck embeds its own copy of the trajectory under
`*Event series, name="Event series-1"`, and that is what the viewer overlays.
Two loose CSVs sit in the folder, `ESL_*` and `ESR_*`; `ESL` is identical to the
embedded series and **`ESR` is not referenced by the job at all** — it is a
shifted alternative (x = 0.15…1.05, partly off the domain) that was not used.

## ⚠ The scan speed is 1000 mm/s, not the 500 mm/s in the folder name

Every traverse in the event series covers 6 mm in 6.0 ms:

```
0.1000, 0.05, 0., 0., 128000.     <- source at y = 0
0.1060, 0.05, 6., 0., 0.          <- source at y = 6, 6 ms later
```

That is **1000 mm/s**. The whole 19-line scan takes 115.8 ms.

The experiment does not: on run `527` (`P19`, 128 W 500 mm/s bidi LT) the big
sample's lines are 26 frames long at 2175.62 fps — 11.95 ms for 6 mm, i.e.
**502 mm/s** — and the medium and small samples come out at 484 and 483 mm/s
over their 4 mm and 2 mm lines. So the measurement is at the nominal speed and
the simulation runs at twice it.

Either the event series was generated with the wrong speed, or the folder is
misnamed. **Worth settling before comparing simulated and measured pre-heat**,
because the inter-pass interval — the thing pre-heat actually depends on — is
halved by it.

## Checks on the converted field

The conversion is verified against the deck rather than eyeballed:

- **t = 0 is uniformly 300 K**, and the 400 s frame is back to 300.011 K.
- **The hot spot lands where the event series puts the laser.** Over frames
  spread through the scan, the peak node's **x matches the commanded x
  exactly** in every one — that is the node → grid mapping, the time axis and
  the parse all tested at once. In y the peak **trails the beam by a constant
  0.17 mm**, and the lag flips sign with the line direction, which is thermal
  lag (0.17 ms at the traverse speed, less than one 0.25 ms output step), not a
  coordinate flip. A flip would give an error growing with distance from the
  centre; a constant trailing offset is what a real lag looks like.
- **The laser-off frames are idle.** At t = 173.1 ms, mid-jump, the marker is
  hollow and the hot spot is the cooling end of the previous line.
- **A node sees 11 pass peaks spaced 5.85–6.6 ms** — the line period.
- The parser was checked byte-for-byte against an independent plain-text parse
  of the same records, on six runs spread across the file, including the one
  holding the `1000.` record that breaks a fixed-column slice.

At the node x = 0.50 mm, y = 3.00 mm the temperature 1.5 ms before each pass —
the simulated counterpart of the FLIR pre-heat reading — runs

```
300  830  848  870  873  862  858  865  853  845  843  K
```

ambient before the first pass, then a plateau near 850–870 K. That is the same
shape the measurement has, where the first line of a sample is drawn at room
temperature because nothing precedes it.

**Peak temperatures reach 5293 K** over the run, and 4000–4600 K is typical
directly under the beam. That is roughly 2–3× the melting point and past any
plausible boiling point, so the model has no latent-heat or vaporisation sink
capping the surface. Worth knowing before reading absolute peaks off it; the
pre-heat temperatures between passes, which is what this is for, are far from
that regime.

## Using the viewer

- **Playback** over the 477 frames, `←`/`→` to step, `space` to play. Playback
  loops within the scan; the final frame is the 400 s cool-down and is skipped
  and labelled, since including it would flatten every axis.
- **Colour scale** in K or °C, `fit` to the current frame, `reset` to 300 K …
  peak. The iron ramp is the tracker's, so a simulated frame and a measured one
  read the same way.
- **stretch** multiplies the across-lines direction on screen. The patch is
  6 mm × 1 mm, a 6:1 ribbon at true aspect, and the 19 lines are in the short
  direction — stretching is the only way to see them.
- **Laser marker** interpolated from the embedded event series; hollow grey
  while the source is off during a jump.
- **Click any node** for its full temperature history — the repeated pass peaks
  and the decay between them, which is the simulated counterpart of the
  pre-heat reading.

## Files

| | |
|---|---|
| `app.py` | Flask backend: lists conditions, memory-maps the cache, serves frames as raw float32 |
| `convert_top.py` | the one-time `nodes_top.csv` → `.npy` conversion |
| `static/index.html` | the whole UI |

## What is present

Only `Large/128W_500mms_bidi` has data. `Medium/` and `Small/` are empty, and
the other eleven conditions have no folder yet. The viewer lists whatever
appears and marks each as converted, not converted, or without an export.
