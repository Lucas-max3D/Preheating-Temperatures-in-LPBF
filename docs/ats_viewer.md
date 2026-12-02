# FLIR ATS Viewer

Browse, view and inspect the `.ats` thermal sequences in
`$LPBF_DATA`.

No FLIR software required — the `.ats` container is read directly.

## Running it

Double-click **`run_app.bat`**, then open <http://127.0.0.1:8130>.

To point it somewhere else, or to move it off port 8130:

```bash
python app.py "\\some\other\folder" 8140
```

Needs `numpy`, `flask`, `pillow` and (for the colour maps) `matplotlib` —
all already present in the Anaconda install this machine uses.

## What you get

**Left — the sequence list.** Built from the file headers alone, so all 210
files are indexed in a few seconds and cached afterwards. Filter by
LT/HT, uni/bidi, parameter set and scan speed, or type in the search box.

**Middle — the viewer.**

- Scrub with the slider, play with space, step with the arrow keys.
- `max` / `mean` / `std` / `range` projections over the whole sequence.
- Seven colour maps; contrast is set in raw counts and applied in the
  browser, so it updates instantly.
  - **auto** — 1st–99.9th percentile of the stack (the default)
  - **frame** — min/max of what is on screen
  - **full** — the whole sequence's range
  - **track** — rescale on every frame; useful because the plate is cold
    for most of a run and a fixed window leaves early frames black
- Hover for the exact count and the position in mm; click to pin a pixel
  and get its whole time history.
- A line cut through the row under the cursor.
- Per-frame max/mean counts underneath, with acquisition gaps marked.
  Click it to jump.

**Right — the metadata**, everything the header carries plus what can be
measured from the data. Exports: metadata for all files as CSV or JSON,
the current frame as CSV or PNG, the per-frame trace as CSV.

## Pixel values

Counts (raw digital level), 16-bit. The file records **which** calibrated
temperature range was armed — 200–600 °C for the `LT` files, 500–1200 °C for
the `HT` ones — but not the counts→temperature polynomial, so the viewer does
not convert to temperature. The lab's own HDF5 exports of these recordings
hold the same raw counts.

## Memory

Opening a sequence reads the whole file into RAM (~260 MB each). That is
deliberate: on the group share a straight read runs at ~130 MB/s, about 2 s
per file, while seeking to individual frames costs ~24 ms each — far too slow
to scrub. Two sequences are kept open at a time; set `ATS_MAX_OPEN` to change
that.

## The file format

Reverse engineered from these recordings and checked against all 210 of
them. `atsfile.py` is standalone if you want it in a script.

```
0                        global header    file_size % frame_stride bytes
global_header            frame 0  header  frame_stride - w*h*2 bytes
                                  pixels  h*w uint16, little endian
global_header + stride   frame 1  ...
```

For these files: 5685-byte global header, 4096 frames of 66048 bytes each —
a 512-byte frame header followed by 256×128 uint16. Frame count and header
size fall straight out of the file size, so the layout is self-checking.

Header fields that are decoded, each at a fixed offset from the ASCII block
tag it belongs to:

| where | what |
|---|---|
| `Pixels` | frame width, height, stride |
| `SourceInfo` | camera model, serial, and the four acquisition presets |
| `NicevilleFactoryCal` | spectral band (3.05–4.97 µm) |
| `ObjectParameters` | emissivity, distance, ambient/reflected/window temperature |
| `AbateCfg` | which preset was armed |

Each preset pairs a frame rate with the temperature span it is calibrated
over. That is what `LT` and `HT` in the file names refer to, and the viewer
flags any file whose name disagrees with the preset that was actually armed.

Per frame the header carries a microsecond clock — split across three
uint16s at +4, +6 and +8 — and a free-running frame counter at +20.
Reassembling the clock reproduces the frame rate stored in the preset to
within 0.01 Hz, which is what makes the dropped-frame detection trustworthy.

### Reading it from your own code

```python
import atsfile

a = atsfile.AtsFile(r"$LPBF_DATA P1_Sep_uni_LT_180W_700mms_L1.ats")
print(a.width, a.height, a.n_frames)      # 256 128 4096
print(a.header_metadata())

a.load()                                   # ~2 s, ~260 MB
frame = a.frame(2074)                      # (128, 256) uint16
hottest = a.projection("max")
print(a.timing()["frame_rate_hz"])         # 2175.62
```

## Known quirks of this dataset

- Every recording drops a block of frames about once per second — roughly
  49 ms each time, so ~106 frames at 2175 Hz and ~59 at 1209 Hz. The gaps are
  listed in the metadata panel and marked on the trace plot; frame times
  account for them.
- A few files have one unreadable frame header. Those frames get the nominal
  period so the timeline stays monotone, and the count is reported.
- Some files contain a single frame with a corrupted readout line — a handful
  of pixels in row 0 reading 65535. `350_ P2_Sep_uni_HT_180W_700mms_L1.ats`
  has one at frame 507. The viewer flags those frames, keeps them out of the
  peak-frame and counts-range figures, and ignores them when choosing a
  contrast window, so six bad pixels cannot black out the image.
- Peak counts in the LT runs reach ~16300, close to the top of the window the
  header describes as the sensor's usable range, so the hottest pixels there
  may genuinely be clipped.
