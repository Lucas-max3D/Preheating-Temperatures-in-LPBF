"""Reader for FLIR ATS thermal sequences ("FLIR ATS-US File").

The layout below was reverse engineered from the X8501sc recordings in
FLIR_Imaging_preheating and checked against all 210 .ats files there::

    0                        global header   (file_size % frame_stride bytes)
    global_header            frame 0  header (frame_stride - w*h*2 bytes)
                                      pixels (h*w uint16, little endian)
    global_header + stride   frame 1  header
                                      pixels
    ...

For those files that works out to a 5685 byte global header and 4096 frames
of 66048 bytes each: a 512 byte frame header followed by 256x128 uint16.

Pixel values are raw detector counts (digital levels).  The file records the
calibration *range* that was armed during the recording, but not the
count -> temperature polynomial, so no radiometric conversion is applied
here; counts are what the lab's own HDF5 exports contain as well.
"""

import os
import re
import struct

import numpy as np

MAGIC = b"FLIR ATS-US File"

# Offsets of the fields we understand, relative to the ASCII block tag they
# belong to.  The header uses 1-byte alignment throughout, hence the odd
# looking values.
PIX_TAG = b"Pixels"
PIX_WIDTH = 0x6B            # uint16
PIX_HEIGHT = 0x6D           # uint16
PIX_STRIDE = 0x79           # uint32, bytes per frame including its header

SRC_TAG = b"SourceInfo"
SRC_MODEL = 0x59            # NUL terminated ASCII
SRC_MODEL2 = 0xDB           # repeated, followed by the serial number
SRC_SERIAL = 0x10B
SRC_PRESETS = 0x456         # first entry of the acquisition preset table
PRESET_STRIDE = 0x80
PRESET_MAX = 8

CAL_TAG = b"NicevilleFactoryCal"
CAL_BAND_HIGH = 0xD5        # float64, um
CAL_BAND_LOW = 0xDD         # float64, um

OBJ_TAG = b"ObjectParameters"
OBJ_FLOATS = 0x56           # emissivity, transmission, Tamb, Trefl, Twin, ...

ABATE_TAG = b"AbateCfg"
ABATE_SELECTED = 0x71       # uint8, index into the preset table

# Frame header fields (offsets within the 512 byte per-frame header).
FH_TICK_HI = 4              # uint16   |
FH_TICK_MID = 6             # uint16   |- 36 bit microsecond clock, see ticks()
FH_TICK_LO = 8              # uint16   |
FH_COUNTER = 20             # uint32, free running camera frame counter

KELVIN = 273.15

# Longest tick step still read as a genuine acquisition gap.  These sequences
# last a couple of seconds, so anything past 10 s is a broken frame header.
MAX_SANE_GAP_US = 1e7


class AtsError(Exception):
    """Raised when a file is not a readable FLIR ATS sequence."""


def _cstr(buf, off, limit=64):
    end = buf.find(b"\0", off, off + limit)
    if end < 0:
        end = off + limit
    return buf[off:end].decode("latin-1").strip()


def _u16(buf, off):
    return struct.unpack_from("<H", buf, off)[0]


def _u32(buf, off):
    return struct.unpack_from("<I", buf, off)[0]


def _f32(buf, off):
    return struct.unpack_from("<f", buf, off)[0]


def _f64(buf, off):
    return struct.unpack_from("<d", buf, off)[0]


def _clean(value, lo, hi):
    """Return value if it is finite and inside [lo, hi], else None.

    Every field here is read at a hard coded offset, so a file laid out
    differently would silently yield nonsense.  Range checking turns that
    into a missing field instead.
    """
    try:
        v = float(value)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(v) or not (lo <= v <= hi):
        return None
    return v


# --------------------------------------------------------------------------
# file name conventions used in FLIR_Imaging_preheating
# --------------------------------------------------------------------------

def parse_name(fname):
    """Pull the acquisition parameters the lab encodes in the file name.

    e.g. "338_ P1_Sep_uni_LT_180W_700mms_L1.ats" ->
         run 338, set P1, unidirectional, LT range, 180 W, 700 mm/s, layer 1
    """
    stem = os.path.splitext(os.path.basename(fname))[0]
    out = {"stem": stem, "run": None, "set": None, "layer": None,
           "power_w": None, "speed_mm_s": None, "scan": None,
           "range_tag": None}

    # Underscore is a word character, so \b never fires between "LT" and "_".
    # Splitting on the separator is both simpler and stricter.
    tokens = [t.strip() for t in stem.split("_")]
    tokens = [t for t in tokens if t]
    extra = []

    for i, tok in enumerate(tokens):
        if i == 0 and tok.isdigit():
            out["run"] = int(tok)
        elif re.fullmatch(r"P\d+", tok):
            out["set"] = tok
        elif re.fullmatch(r"L\d+", tok):
            out["layer"] = int(tok[1:])
        elif re.fullmatch(r"\d+(?:\.\d+)?W", tok, re.I):
            out["power_w"] = float(tok[:-1])
        elif re.fullmatch(r"\d+(?:\.\d+)?mms", tok, re.I):
            out["speed_mm_s"] = float(tok[:-3])
        elif tok.lower() in ("uni", "bidi"):
            out["scan"] = tok.lower()
        elif tok in ("LT", "HT"):
            out["range_tag"] = tok
        else:
            extra.append(tok)

    out["other_tokens"] = extra
    return out


# --------------------------------------------------------------------------

class AtsFile:
    """Random access to one .ats sequence.

    Header parsing only touches the first few kB.  Pixel access requires
    :meth:`load`, which pulls the whole file into memory -- on the group
    share a sequential read runs at ~130 MB/s while seeking to individual
    frames costs ~24 ms each, so streaming frame by frame is not viable.
    """

    HEAD_BYTES = 8192

    def __init__(self, path):
        self.path = str(path)
        self.name = os.path.basename(self.path)
        st = os.stat(self.path)
        self.size = st.st_size
        self.mtime = st.st_mtime

        with open(self.path, "rb") as f:
            head = f.read(self.HEAD_BYTES)
        if not head.startswith(MAGIC):
            raise AtsError("%s: not a FLIR ATS file (bad magic)" % self.name)
        self._head = head

        self._parse_geometry()
        self._body = None        # bytearray of the frame region once loaded
        self._frames = None      # (n, h, w) uint16 view into _body
        self._fhdr = None        # (n, frame_header) uint8 view into _body
        self._stats = None

    # -- geometry ----------------------------------------------------------

    def _parse_geometry(self):
        head = self._head
        tag = head.find(PIX_TAG)
        if tag < 0:
            raise AtsError("%s: no Pixels descriptor in header" % self.name)

        self.width = _u16(head, tag + PIX_WIDTH)
        self.height = _u16(head, tag + PIX_HEIGHT)
        self.frame_stride = _u32(head, tag + PIX_STRIDE)

        if not (0 < self.width <= 4096 and 0 < self.height <= 4096):
            raise AtsError("%s: implausible frame size %sx%s"
                           % (self.name, self.width, self.height))

        pixel_bytes = self.width * self.height * 2
        if not (pixel_bytes < self.frame_stride <= pixel_bytes + (1 << 16)):
            raise AtsError("%s: frame stride %d inconsistent with %dx%d"
                           % (self.name, self.frame_stride,
                              self.width, self.height))

        self.frame_header = self.frame_stride - pixel_bytes
        self.n_frames = self.size // self.frame_stride
        self.header_size = self.size % self.frame_stride

        if self.n_frames < 1:
            raise AtsError("%s: no complete frames" % self.name)
        if self.header_size < tag + 0x80:
            raise AtsError("%s: global header (%d B) overlaps the frame data"
                           % (self.name, self.header_size))
        # uint16 views need an even start; every file seen so far complies.
        if self.frame_stride % 2 or self.frame_header % 2:
            raise AtsError("%s: odd frame stride, cannot map as uint16"
                           % self.name)

    # -- header metadata ---------------------------------------------------

    def presets(self):
        """The camera's acquisition presets, and which one was recording.

        Each entry pairs a frame rate with the calibrated temperature span it
        is valid over -- that is what the LT / HT in the file names refers to.
        """
        head = self._head
        src = head.find(SRC_TAG)
        if src < 0:
            return []
        base = src + SRC_PRESETS
        out = []
        for k in range(PRESET_MAX):
            off = base + k * PRESET_STRIDE
            if off + 27 > len(head):
                break
            rate = _clean(_f32(head, off + 1), 0.01, 1e5)
            t_lo = _clean(_f64(head, off + 11), 1.0, 5000.0)
            t_hi = _clean(_f64(head, off + 19), 1.0, 5000.0)
            if rate is None and t_lo is None:
                continue
            out.append({
                "index": k,
                "active": bool(head[off]),
                "frame_rate_hz": rate,
                "t_min_c": None if t_lo is None else round(t_lo - KELVIN, 2),
                "t_max_c": None if t_hi is None else round(t_hi - KELVIN, 2),
            })
        return out

    def active_preset(self):
        for p in self.presets():
            if p["active"]:
                return p
        return None

    def object_parameters(self):
        """Emissivity / ambient corrections that were set in the recorder."""
        head = self._head
        tag = head.find(OBJ_TAG)
        if tag < 0:
            return {}
        b = tag + OBJ_FLOATS
        vals = [_f32(head, b + 4 * i) for i in range(10)]
        amb = _clean(vals[2], 1.0, 5000.0)
        refl = _clean(vals[3], 1.0, 5000.0)
        win = _clean(vals[4], 1.0, 5000.0)
        return {
            "emissivity": _clean(vals[0], 0.0, 1.0),
            "transmission": _clean(vals[1], 0.0, 1.0),
            "ambient_c": None if amb is None else round(amb - KELVIN, 2),
            "reflected_c": None if refl is None else round(refl - KELVIN, 2),
            "window_c": None if win is None else round(win - KELVIN, 2),
            "ext_optics_transmission": _clean(vals[5], 0.0, 1.0),
            "distance_m": _clean(vals[8], 0.0, 1e4),
        }

    def camera(self):
        head = self._head
        src = head.find(SRC_TAG)
        model = serial = None
        if src >= 0:
            model = _cstr(head, src + SRC_MODEL) or None
            serial = _cstr(head, src + SRC_SERIAL) or None
        cal = head.find(CAL_TAG)
        band = None
        if cal >= 0:
            hi = _clean(_f64(head, cal + CAL_BAND_HIGH), 0.1, 100.0)
            lo = _clean(_f64(head, cal + CAL_BAND_LOW), 0.1, 100.0)
            if lo is not None and hi is not None:
                band = [round(min(lo, hi), 3), round(max(lo, hi), 3)]
        ab = head.find(ABATE_TAG)
        sel = head[ab + ABATE_SELECTED] if ab >= 0 else None
        return {
            "model": model,
            "serial": serial,
            "calibration": _cstr(head, cal) if cal >= 0 else None,
            "spectral_band_um": band,
            "selected_preset": sel,
        }

    # -- pixel data --------------------------------------------------------

    @property
    def loaded(self):
        return self._frames is not None

    def load(self, progress=None):
        """Read the whole sequence into memory (~260 MB for these files)."""
        if self._frames is not None:
            return
        body = bytearray(self.n_frames * self.frame_stride)
        view = memoryview(body)
        chunk = 1 << 23
        done = 0
        with open(self.path, "rb") as f:
            f.seek(self.header_size)
            while done < len(body):
                n = f.readinto(view[done:done + chunk])
                if not n:
                    break
                done += n
                if progress:
                    progress(done, len(body))
        if done < len(body):
            raise AtsError("%s: truncated, got %d of %d frame bytes"
                           % (self.name, done, len(body)))

        u16 = np.frombuffer(body, "<u2").reshape(
            self.n_frames, self.frame_stride // 2)
        self._body = body
        self._frames = u16[:, self.frame_header // 2:].reshape(
            self.n_frames, self.height, self.width)
        self._fhdr = np.frombuffer(body, np.uint8).reshape(
            self.n_frames, self.frame_stride)[:, :self.frame_header]

    def release(self):
        self._frames = self._fhdr = self._body = None
        self._stats = None

    @property
    def frames(self):
        if self._frames is None:
            raise AtsError("%s: call load() first" % self.name)
        return self._frames

    def frame(self, i):
        return self.frames[int(i)]

    # -- timing ------------------------------------------------------------

    def ticks(self):
        """Per-frame camera clock in microseconds.

        The clock is split across three uint16s in the frame header: the low
        word at +8 wraps into a 4 bit field at +6, which in turn wraps into
        the word at +4.  Reassembled it reproduces the frame rate stored in
        the active preset to within 0.01 Hz.
        """
        h = self._fhdr
        if h is None:
            raise AtsError("%s: call load() first" % self.name)
        hi = h[:, FH_TICK_HI:FH_TICK_HI + 2].copy().view("<u2").ravel()
        mid = h[:, FH_TICK_MID:FH_TICK_MID + 2].copy().view("<u2").ravel()
        lo = h[:, FH_TICK_LO:FH_TICK_LO + 2].copy().view("<u2").ravel()
        return (hi.astype(np.int64) * 16 + mid) * 65536 + lo

    def counters(self):
        h = self._fhdr
        if h is None:
            raise AtsError("%s: call load() first" % self.name)
        return h[:, FH_COUNTER:FH_COUNTER + 4].copy().view("<u4").ravel()

    def timing(self):
        """Frame times plus the dropped-frame / bad-header bookkeeping."""
        t = self.ticks().astype(np.float64)
        dt = np.diff(t)
        good = dt[dt > 0]
        if good.size == 0:
            return {"times_s": np.zeros(self.n_frames), "frame_rate_hz": None,
                    "dropped": [], "bad_headers": 0, "duration_s": 0.0}
        med = float(np.median(good))
        sane = good[(good > 0.5 * med) & (good < 1.5 * med)]
        period = float(sane.mean()) if sane.size else med
        # A step backwards, or one longer than any recording could be, means
        # the header itself is unusable.  Anything else that overruns the
        # period is a real acquisition gap -- frames the camera dropped.
        bad = np.where((dt <= 0) | (dt > MAX_SANE_GAP_US))[0]
        gaps = np.where((dt > 1.5 * med) & (dt <= MAX_SANE_GAP_US))[0]

        # Rebuild a monotone timeline: keep measured steps where they are
        # sane, substitute the nominal period where the header is unusable.
        step = dt.copy()
        step[bad] = period
        times = np.concatenate([[0.0], np.cumsum(step)]) / 1e6

        return {
            "times_s": times,
            "frame_rate_hz": round(1e6 / period, 2) if period else None,
            "frame_period_us": round(period, 3),
            "dropped": [{"after_frame": int(i),
                         "gap_frames": int(round(dt[i] / period)) - 1}
                        for i in gaps],
            "bad_headers": int(bad.size),
            "duration_s": float(times[-1]),
        }

    # -- statistics --------------------------------------------------------

    def stats(self):
        """Per-frame min / max / mean of the raw counts."""
        if self._stats is None:
            fr = self.frames.reshape(self.n_frames, -1)
            self._stats = {
                "min": fr.min(axis=1).astype(np.int32),
                "max": fr.max(axis=1).astype(np.int32),
                "mean": fr.mean(axis=1, dtype=np.float64),
            }
        return self._stats

    def projection(self, kind="max"):
        fr = self.frames
        if kind == "max":
            return fr.max(axis=0)
        if kind == "min":
            return fr.min(axis=0)
        if kind == "mean":
            return fr.mean(axis=0, dtype=np.float32)
        if kind == "std":
            return fr.std(axis=0, dtype=np.float32)
        if kind == "range":
            return (fr.max(axis=0).astype(np.int32)
                    - fr.min(axis=0).astype(np.int32))
        raise ValueError("unknown projection %r" % kind)

    # -- summary -----------------------------------------------------------

    def header_metadata(self):
        """Everything that comes out of the header alone (no pixel read)."""
        preset = self.active_preset()
        cam = self.camera()
        name = parse_name(self.name)
        rate = preset["frame_rate_hz"] if preset else None
        meta = {
            "file": self.name,
            "path": self.path,
            "size_bytes": self.size,
            "modified": self.mtime,
            "format": MAGIC.decode(),
            "width": self.width,
            "height": self.height,
            "n_frames": self.n_frames,
            "bit_depth": 16,
            "pixel_unit": "counts (raw digital level)",
            "global_header_bytes": self.header_size,
            "frame_header_bytes": self.frame_header,
            "frame_stride_bytes": self.frame_stride,
            "nominal_frame_rate_hz": rate,
            "nominal_duration_s": (round(self.n_frames / rate, 4)
                                   if rate else None),
            "camera": cam,
            "active_preset": preset,
            "presets": self.presets(),
            "object_parameters": self.object_parameters(),
            "name_fields": name,
        }
        # The LT / HT in the file name should agree with the armed preset.
        if preset and name.get("range_tag") and preset.get("t_max_c"):
            hot = preset["t_max_c"] >= 1000
            meta["range_tag_matches_preset"] = (
                (name["range_tag"] == "HT") == hot)
        else:
            meta["range_tag_matches_preset"] = None
        return meta


def scan_directory(path, ext=".ats"):
    """Header-only metadata for every sequence in a directory."""
    out = []
    for entry in sorted(os.listdir(path)):
        if not entry.lower().endswith(ext):
            continue
        full = os.path.join(path, entry)
        if not os.path.isfile(full):
            continue
        try:
            out.append(AtsFile(full).header_metadata())
        except (AtsError, OSError, struct.error) as exc:
            out.append({"file": entry, "path": full, "error": str(exc),
                        "name_fields": parse_name(entry)})
    return out
