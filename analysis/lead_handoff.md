# The read-out lead — handoff

Everything needed to redraw the figures and write the text about the camera read-out
lead of the pre-heat measurement, in one folder, with no dependency on the group share,
the box cache, the viewer or the Abaqus export.

Built by `analysis/lead_bundle.py` on 2026-11-30. Reviewed against the manuscript
*Hatch Return Time: a unifying metric for intra-layer heat accumulation in
powder bed fusion*.

```
python regenerate.py            # all tables to stdout, all figures into figures/
python regenerate.py tables     # tables only, no matplotlib needed
```

`regenerate.py` reads only the CSV files beside it. The other scripts in the folder
(`preheat_lead.py`, `lead_profile.py`, `lead_study.py`, `lead_bundle.py`) are the
provenance of those CSV files; they need the share and the box cache and are copied here
to be read, not run.

---

## 1  The one-paragraph version

The camera reads its 9x9 px window `dn` frames before the laser arrives, and `dn` is a
whole number of frames **in each camera preset's own clock** — 2175 Hz on LT, 1209 Hz on
HT. The published read-out therefore happens at four different physical times, 0.827 to
1.654 ms, a factor of two, and the spread lines up with scan speed, which is also what
sets the hatch return time. The simulated region, by contrast, is read 0.27–0.48 ms
before the laser reaches its centre: the two sides share a footprint but not a clock.
This folder measures what that is worth (one LT frame = 4 K on a 6 mm vector, 20 K on a
2 mm one), shows that the lead can only be made *longer* (at `dn − 1` the 6 mm vectors
are already inside the rise), scores every homogenisation option, and recommends reading
every LT window at 3 frames = **1.379 ms**, which gives 87.8 % of the readings one
common lead for about 1 K of RMS and a better HRT fit.

## 2  Definitions, so the text uses one vocabulary

| term | meaning |
|---|---|
| `dn` | read-out offset in frames, per preset and scan speed (Table 2 of the paper) |
| **lead** | `dn` x frame period, in ms: the elapsed time between the reading and the laser arriving at that spot |
| **stand-off** | `V` x lead, in µm: how far ahead of the spot the window sits |
| **tau** | `HRT − lead`: the material's actual elapsed cooling time at the moment of reading |
| **knee** | the lead at which the window starts to warm as the laser approaches; `dn` was chosen to sit just outside it |
| `dT/dlead` | K per ms of lead: how much hotter the same window reads when read earlier (positive = cooling branch) |

Constants (also in `manifest.json → constants`):

- frame rates 2175 Hz (LT, 0.45977 ms) and 1209 Hz (HT, 0.82713 ms)
- pixel pitch 42 µm; window 9 px = 378 µm; emissivity 0.350; a layer counts when
  at least 80 % of its 81 pixels are inside the calibrated range
- pooling chain: layers pooled **on counts** by their median, converted at 0.350, then
  averaged over lines 6–14 and over the central half `0.25 ≤ ΔL/L ≤ 0.75`
- `HRT_uni = (L/V + hypot(h, L)/vj) * 1000`, `HRT_bidi = (2ΔL/V + h/vj) * 1000`,
  with `h = 0.05 mm`, `vj = 1000 mm/s`
- HRT model `T = a * x^(−b) * exp(−c/x)`
- simulated region 378 x 189 x 377.5 µm, placed 0 µm (uni) / 50 µm (bidi) ahead of the
  laser, so its effective lead is `(offset + 377.5/2)/V` = 0.270–0.477 ms

## 3  How `dn` was actually chosen — state this, do not re-derive it

`dn` was **not** fitted against the simulation and was **never expressed as a time**. It
was taken empirically as *the last frame before the rise*, at the 90th percentile over
several hundred positions of the reviewed unidirectional reference layers, separately per
camera preset and scan speed; HT bidirectional was then set to 1 frame by hand, because
the turnaround material falls outside the HT calibrated range at a longer lead. The
provenance comment lives in `analysis/app.py` at the `PREHEAT_OFFSET`
dict.

The simulated side's placement **was** fitted: offset 0–200 µm in steps of 50, both scan
patterns separately, plus current-or-next increment, minimising RMS over all 36 cases
(the selection is `rule == 1` in `analysis/sim_points_paper.csv`). That asymmetry — an
empirical rule on one side, a fitted placement on the other — is the origin of the ~1 ms
clock offset between the two sides, and Section 2.3.1 of the paper already admits the
footprint-not-clock part of it.

In distance the LT rule is nearly uniform (690 against 644 µm), which is what the rise
criterion enforces: the window starts to warm at a *distance* from the spot, not at a
time. That is the honest physical reading of Table 2 and it is worth one sentence.

## 4  The files

All temperatures in °C, all times in ms, all distances as named. `case` is
`ppc|scan|L_mm` throughout and is the join key.

### `lead_table.csv` (8 rows)
`preset, scan, V_mms, dn_frames, frame_ms, lead_ms, standoff_um, standoff_px,
sim_effective_lead_ms` — the augmented Table 2. The last column is the simulated
region's own lead, for the sentence about the two clocks.

### `readings_published.csv` (4350 rows) — what the paper did
Every reading of lines 6–14 that Figure 15a plots, with its provenance:
`case, ppc, P, V, scan, L_mm, line, idx, dL_mm, frac, src, lead_ms, lead_used_ms,
grad_K_per_ms, T_C_published, T_C, hrt_ms, tau_ms, central`.
`src` is the camera preset the reading came from (LT or HT, i.e. the hand-over);
`frac = dL/L`; `central = 1` inside the central half; `T_C == T_C_published` here.
**Validated: the central-half mean of this file reproduces `measured_grid_w9.json` to
0.00 K rms, and a fit over all of it reproduces the paper's a = 1123.5, b = 0.210,
c = 0.0445, R² = 0.677, 59.3 K.** Use that as the regression test after any change.

### `readings_recommended.csv` (4350 rows) — the recommended convention
Same rows, but every **LT** reading moved to the common lead 1.379 ms with its case's
measured gradient (`T_C = T_C_published + grad * (1.379 − lead_ms)`); the HT readings are
left where their calibrated range pins them, so `lead_used_ms` is 1.379 for LT and 0.827
or 1.654 for HT. No extrapolation anywhere: every LT shift is one measured frame.

### `readings_lt_common.csv` (4730 rows) — the LT-only variant
The same positions read from LT alone, all at 1.379 ms, with `sat = 1` where the LT
counts were at the top of its range (10.1 % of readings, 56–79 % on the 2 mm
bidirectional samples). Keep the saturated readings: dropping them costs R² (0.719 →
0.606) because it removes the hot end of the HRT axis, not noise.

### `cases.csv` (36 rows) — the case-wise table, every convention side by side
`meas_grid_published` (the paper's own number), `meas_published`, `meas_recommended`,
`meas_all_moved`, `meas_lt_own_leads`, `meas_lt_common`, against `sim_published` and
`sim_at_1379`, plus `mean_lead_ms`, `ht_share_pct`, `lt_sat_pct`, `grad_K_per_ms` and
`grad_source` (`own` where that case had reach, `length_mean` where it borrowed the mean
of its vector length). This is the file the parity plots are drawn from.

### `gradient_cases.csv` (33 rows) — the headline robustness result
Measured against simulated `dT/dlead`, each over **that case's own interval**
`[lead_a, lead_b] = [dn, dn+1]`. Mean measured **+20.4 K/ms**, mean simulated **+34.4**,
ratio of means **1.69**, median ratio 1.89, r = **0.839**; by vector length 2.00 (6 mm),
2.12 (4 mm), 1.39 (2 mm). Three cases have no reach and are absent.

### `gradient_knee.csv` (≈36 rows) — why the lead cannot be shortened
Per case, the measured gradient over `[dn−1, dn]` and over `[dn, dn+1]`. Over the earlier
interval it is **−19.0 K/ms at 6 mm, negative in 11 of 12 runs**, and −4.1 at 4 mm
(negative in 5 of 12); at 2 mm it is +32.0 and never negative. A negative value means the
frame *before* `dn` read hotter, i.e. `dn − 1` is already inside the rise. Over the later
interval every length is on a clean cooling branch: +7.9 / +16.1 / +42.9 K/ms at
6 / 4 / 2 mm. **Homogenise upward, never downward.**

### `gradient_profile.csv` (9 rows) and `gradient_profile_by_case.csv` (60 rows)
`dT/dlead` against distance from the turnaround, pooled over every bidirectional LT run,
and the same resolved per `L x V` in tenths of the vector. Median +4.3 K/ms within 0.2 mm
of the turnaround, peak +42 to +48 between 0.6 and 1.0 mm, decaying to +5.9 beyond 3 mm;
on the 2 mm 500 mm/s samples the first two bins are −109 and −29 K/ms. Negative at 221 of
2134 points. Physically: at the turnaround the heat of the pass just made is still
arriving, so the material is *heating* and an earlier reading is **colder**. This is why
HT bidirectional must keep `dn = 1`, and why a lead tilts a profile rather than
offsetting it.

### `options.csv` (9 rows) — the scored conventions
`rms_K, bias_K, r, slope_sim_vs_meas, r_hrt_sim, r_hrt_meas,
spread_2mm_minus_6mm_K, n_cases`, with `simulation` and `measurement` naming which side
was moved. Row 1 reproduces the published 92.2 / −18.5 / 0.892 / 1.59 exactly.

### `hrt_fits.csv` (9 rows) and `hrt_fit_recommended.csv`
The fitted model under each convention and each abscissa. **The axis matters and the two
are not interchangeable**: a fit on `x = HRT` is what Figure 15b draws; a fit on
`x = HRT − lead` is the physical cooling time. `hrt_fit_recommended.csv` holds the one
recommended for Figure 15b (the recommended convention, `x = HRT`).

### `manifest.json`
Constants, provenance, the column list of every file, and the headline numbers under
`numbers` — quote from there rather than retyping.

## 5  The numbers, with the sentence each one supports

**The lead is a time and it is not the same time.** 1.379 ms for 54.2 % of the readings,
0.920 for 33.6 %, 0.827 for 11.6 %, 1.654 for 0.7 %; sd 0.245 ms. Per case the mean lead
runs 0.827–1.403 ms and **correlates with the measured value itself, r = −0.411**: the
hottest cases (2 mm bidirectional, read entirely on HT) are read closest to the laser.
LT supplies 87.8 % of the readings, HT 12.3 % (26 % of the bidirectional ones, 1.2 % of
the unidirectional).

**What a frame is worth, measured, not modelled.** The box cache holds a 25x25 px square
per tracked point; the square wanted for a lead one frame longer is the same square one
frame earlier, which is the read-out frame of the *previous* tracked point — so it is a
sub-square of one already cached. Exact, not interpolated, and no I/O. The reach limit is
`step_px + 4 ≤ 12`: LT steps 5.06–5.54 px at 500 mm/s and 7.11–7.94 at 700, so it reaches
one frame either way; HT steps 9.11–9.40 and 12.39–13.34 px and does not reach at 9 px.
Paired over the same points and the same layers, a longer lead reads hotter by
**+7.9 K/ms (6 mm), +16.1 (4 mm), +42.9 (2 mm)** — one LT frame is 4 K on a 6 mm vector
and 20 K on a 2 mm one.

**The model is over-sensitive in time as well as in parameter.** Simulated +34.4 against
measured +20.4 K/ms, ratio 1.69, r = 0.839 over 33 cases. The parity plot's slope of 1.59
and this ratio are two independent measurements of the same deficiency: the first across
process parameters, the second *within* one condition, where no calibration offset,
emissivity or pooling choice can enter. **This is the strongest single result in the
folder** and it belongs in the discussion of Section 3.2.3.

**What a common lead costs** (simulation as published):

| id | convention | RMS | bias | slope | r(HRT) measured |
|---|---|---|---|---|---|
| 1 | as published | 92.2 | −18.5 | 1.59 | −0.922 |
| 2 | **LT readings moved to 1.379 ms, HT left** | **93.2** | −21.4 | **1.58** | **−0.932** |
| 3 | every reading moved to 1.379 ms | 90.8 | −26.5 | 1.46 | −0.922 |
| 4 | LT only, its own two leads | 102.4 | −18.7 | 1.64 | −0.934 |
| 5 | LT only, moved to 1.379 ms | 101.6 | −24.5 | 1.56 | −0.944 |
| 6 | LT only, saturated dropped | 106.9 | −10.5 | 1.83 | −0.955 |

And with the simulated side moved to the same 1.379 ms:

| id | convention | RMS | bias | slope | r |
|---|---|---|---|---|---|
| 7 | simulation moved, measurement published | 124.8 | −11.6 | 2.14 | 0.941 |
| 8 | both at 1.379 ms | 119.6 | −19.6 | 1.98 | 0.942 |
| 9 | both at 1.379 ms, LT only | 134.2 | −17.7 | 2.11 | 0.896 |

Rows 7–9 are the honest statement of what matching the clock costs: **the published 92 K
rests in part on the simulated region being read about 1 ms closer to the laser than the
camera reads.** At a matched clock the case-wise correlation improves (r 0.892 → 0.942)
and so does the simulated side's HRT correlation (−0.781 → −0.832, against the measured
−0.922), but the RMS rises to ~120 K and the slope to ~2.0 — which is consistent with the
independently measured ratio of 1.69.

**The HRT relation** (`T = a x^(−b) e^(−c/x)`):

| data | axis | a | b | c | R² | resid |
|---|---|---|---|---|---|---|
| published (Figure 15b) | HRT | 1123.5 | 0.210 | 0.0445 | 0.677 | 59.3 K |
| published | HRT − own lead | 1058.7 | 0.194 | 0.0541 | 0.679 | 58.3 K |
| **recommended (LT at 1.379, HT left)** | **HRT** | **1131.9** | **0.211** | **0.0457** | **0.690** | **58.3 K** |
| recommended | HRT − lead used | 1056.0 | 0.193 | 0.0535 | 0.683 | 58.1 K |
| every reading at 1.379 | HRT | 1150.0 | 0.217 | 0.0466 | 0.701 | 58.7 K |
| LT only at 1.379 | HRT | 1552.8 | 0.317 | 0.6124 | 0.719 | 56.3 K |
| LT only at 1.379 | HRT − 1.379 | 1119.7 | 0.212 | 0.1465 | 0.705 | 57.7 K |

Two things to say about this table and nothing more:

1. The recommended convention improves the fit on the **unchanged** Figure 15b axis,
   with the same 4350 readings, and leaves the coefficients where they were (a +0.7 %,
   b +0.5 %). That is the safe recommendation.
2. Subtracting each reading's own lead from the abscissa changes almost nothing
   (R² 0.677 → 0.679). **Figure 15 is robust to the lead**, which is itself worth a
   sentence — and the hypothesis that the τ axis would pull `b` toward the heat-kernel
   0.5 is *false*: it moves the other way, to 0.194.

**One bound to declare.** A lead longer than the HRT reads the material before the
neighbouring track was laid. As published that affects 16 of 1936 bidirectional readings
(0.8 %), at a common 1.379 ms 36 (1.9 %), and in the LT-only table 2 of 2298 — and never
a reading of the central half, so it is a criterion to state, not a problem to fix.

## 6  The recommendation for the paper

1. **Table 2: quote the lead as a time and a stand-off distance**, not only as `dn`
   frames, and state that `dn` is bounded below by the rise (measured: `dn − 1` is
   already inside it for the 6 mm vectors, 11 of 12 runs) and above by the HRT itself.
   That turns `dn` from a tuning choice into a derived quantity with two measured bounds.
2. **Read every LT window at 3 frames (1.379 ms)** so the lead stops depending on scan
   speed. 87.8 % of the readings then share one lead; it costs 1 K of RMS (92.2 → 93.2),
   leaves the slope at 1.58, and improves the measured HRT correlation to −0.932. It is a
   re-measurement, not a correction: every shift is one exact frame out of the cache. The
   remaining 12.3 % are HT readings at bidirectional turnarounds, pinned at 1 frame by
   the HT calibrated range *and* by the physics of Section 5 above.
3. **Draw Figures 15a and 15b from `readings_recommended.csv`** — same 4350 readings,
   same axis, coefficients unchanged, R² 0.677 → 0.690, residual 59.3 → 58.3 K. Report
   the LT-only variant (`readings_lt_common.csv`, 4730 readings, R² 0.719) as the
   robustness check and say plainly that its coefficients move (a 1553, b 0.317), because
   dropping the HT turnaround readings removes the hot, short-HRT end of the axis. Keep
   HT in charge of the turnaround region itself: that is where LT saturates (56–79 % of
   its readings flagged on the 2 mm bidirectional samples, and PPC 6 differs by 118 K
   there).
4. **Keep the published case-wise comparison as the primary one**, and add the
   matched-clock rows (7–9) and the gradient ratio as the robustness statement. Reporting
   *the model is 1.6–2.0x too sensitive, in its parameter dependence and in its time
   derivative alike* is a much stronger claim than the slope alone, and it points at the
   same cause the paper already names (absorptivity and losses, not geometry).

## 7  Traps

- **Do not shorten the lead to homogenise it.** `dn − 1` is inside the rise; the gradient
  there is negative. Only `dn → dn+1` is on a clean cooling branch.
- **Do not move the HT readings** by extrapolating the LT gradient from [1.38, 1.84] ms
  back across the knee to 0.827 ms. That is row 3 of the options table, it is worth
  ±10 K on six cases, and it is the one number in the folder that leans on
  extrapolation. Row 2 needs none.
- **Do not mix the two HRT abscissae.** `a`, `b` and `c` are only comparable within one
  axis; see §5.
- **Do not drop the saturated LT readings** to make the LT-only variant look cleaner. It
  lowers R² to 0.606 and biases the hot end.
- **Do not quote the simulated gradient as a validation of the simulation.** It is 1.7x
  the measured one; that is the finding.
- `sim_points_paper.csv` holds the whole offset x increment grid — **always filter
  `rule == 1`** or the published baseline comes out as 102 / −38 / 1.75 instead of
  92.2 / −18.5 / 1.59.
- The recordings and the Abaqus runs are read-only inputs. Nothing in this repository
  writes to them; converted simulation fields are cached under `LPBF_CACHE`
  (`%LOCALAPPDATA%\LpbfPreheatCache` by default).

The scripts that built this bundle are not duplicated here; they live in
`analysis/` at the top of the repository (`lead_study.py`, `lead_bundle.py`,
`lead_profile.py`, `preheat_lead.py`). `regenerate.py` beside this file needs none
of them: it reads only the CSVs in this directory.

## 8  How to rebuild from the raw data, if it ever has to be

1. `analysis/preheat_lead.py` — needs the box caches; writes
   `analysis/lead_measured.json` (the frame-shifted readings).
2. `analysis/lead_profile.py` — same caches; writes `analysis/lead_profile.json`.
3. `analysis/export_sim_endmodes.py timed` — writes `analysis/sim_points_timed.csv`
   (153 772 rows, 36 runs, ~1.6 min).
4. The two reading tables were exported from the viewer's own console, so that nothing
   about the measured side is reimplemented — the snippet is in the docstring of
   `lead_study.py`.
5. `analysis/lead_bundle.py` — rebuilds this folder. It deletes and rewrites
   `handoff_lead/` wholesale, including `figures/`, so run `regenerate.py` afterwards.
