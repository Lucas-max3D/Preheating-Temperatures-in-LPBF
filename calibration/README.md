# Calibration tables

`LowTemperatureCalibration.csv` and `HighTemperatureCalibration.csv` convert a pixel count
to a temperature for the two camera presets used in this work.

| column | contents |
|---|---|
| 0 | pixel count (digital levels) |
| 1 | temperature in °C at emissivity 0.1 |
| 2 | at 0.2 — **all zeros for HT**, that emissivity was not measured for this preset |
| 3 | at 0.3 |
| 4 | at 0.4 |
| 5 | at 0.6 — **the file labels this 0.5; it is 0.6** |

Each table holds a constant value beyond the ends of its calibrated window, so a count
outside it carries no temperature. The windows are 965–14951 counts for LT and
2589–21845 for HT, and the code reports a count outside them as out of range rather than
reading back the clamped endpoint.

## The fifth column

It is emissivity 0.6. Established two independent ways in
`../results/calibration_check/`: against FLIR's own counts/radiance/temperature exports of
the same recordings the column comes out at ε 0.6000 (HT) and 0.5997 (LT), and the ε 0.6
exports of two further recordings are reproduced by it to 0.000 K. Reading it as 0.5 is
55 K out on LT and 101 K on HT.

The paper's working point, ε = 0.350, is interpolated between the 0.3 and 0.4 columns and
is unaffected. Results produced before December 2026 that quote an emissivity above 0.4
are not.

## Provenance and reuse

These are the camera manufacturer's own conversion for the two presets, exported from the
camera software, not a calibration performed by the authors. They are reproduced here for
one purpose: so that the temperatures reported in the paper can be checked and recomputed
by anyone. They are **not** covered by the CC-BY licence of the rest of the data, and no
licence to redistribute them is claimed or granted. If you need them for other work, get
them from the camera vendor for your own instrument — a table from a different camera,
lens, filter or integration time will not match these.

`../results/calibration_check/` carries the full verification, the figures, and
`verify_fix.py`, which re-checks the conversion against FLIR's own from ε 0.1 to 0.6. Run
it after any change to these files or to the interpolation.
