#!/usr/bin/env python
"""read_pattern.py -- read powder pattern files in Python, for looking at data.

    from read_pattern import read_pattern
    for r in read_pattern("d8_01612.raw"):      # one PatternRange per range (scan)
        print(r.number, len(r.x), r.meta.get("lambda1"))

    python read_pattern.py FILE [FILE ...]      # list the ranges found
    python read_pattern.py FILE -o OUT_DIR      # also write each range as .xy

Used by the plotter, peak_search.py and the search-match screen: what is drawn or screened.
Refinements never use it: a generated .inp keeps xdd "file.raw" on the original file and
TOPAS reads it. A file this module cannot read raises UnsupportedFormat, and callers fall back
to converting it through TOPAS (peak_search.convert_raw). Every format below was checked
against TOPAS's own reading of the same files; check a new format the same way before using it.

Formats
-------
- Bruker RAW v2 ('RAW2'), v3 ('RAW1.01', DIFFRAC plus) and v4 ('RAW4.00', DIFFRAC.SUITE),
  any number of ranges. Counts are float32. A range with fewer than 2 steps (an aborted scan)
  is skipped with a warning, as TOPAS cannot read it either; ranges keep their numbers in the
  file. v1 ('RAW ') is not read here (no file to test it on): UnsupportedFormat.
- Text columns (.xy, .xye, .xyd, .dat, ...): x y [esd]; lines that are not numbers (headers,
  '#' comments) are skipped.

Layouts (offsets in bytes, little-endian; checked against TOPAS):
  v2  file header 256: range count uint16 @4; Ka1 float @190, Ka2 @194, Ka2/Ka1 ratio @198.
      range header (length uint16 @0, normally 68): steps uint16 @2, time/step float @8,
      step float @12, 2theta start float @16. Data follows the range header.
  v3  file header 712: range count uint32 @12; Ka average, Ka1, Ka2, Kb doubles @616-@640.
      range header (length uint32 @0, 304): steps uint32 @4, 2theta start double @16,
      step double @176; supplementary length uint32 @256. Data after header + supplementary.
  v4  file header 61: range count uint32 @40, length of the (type uint32, length uint32)
      records that follow it uint32 @56; the type-30 record holds Ka average, Ka1, Ka2
      doubles @72, @80, @88. Range header 160: steps uint32 @4, scan type text @24, 2theta
      start double @72, step double @80, Ka average double @112, length of the records that
      follow uint32 @140. Data after those records.
"""
from __future__ import annotations

import argparse
import os
import struct
import sys
from dataclasses import dataclass, field

import numpy as np


class UnsupportedFormat(ValueError):
    """The file is not in a format this module reads (the caller may try TOPAS)."""


@dataclass
class PatternRange:
    """One range (scan) of a pattern file. number is 1-based, as TOPAS's xdd ... range #."""
    x: np.ndarray
    y: np.ndarray
    number: int = 1
    esd: np.ndarray | None = None
    meta: dict = field(default_factory=dict)    # format, scan, start, step, lambda1, lambda2, ...
    warnings: list = field(default_factory=list)


def read_pattern(path) -> list[PatternRange]:
    """Every readable range of a pattern file, in file order. Raises UnsupportedFormat for a
    format not read here, ValueError for a file that is damaged."""
    with open(path, "rb") as fh:
        head = fh.read(8)
    if head.startswith(b"RAW"):
        return read_bruker_raw(path)
    if head.startswith(b"\x00") or b"\x00" in head:
        raise UnsupportedFormat(f"{os.path.basename(path)}: binary file of an unknown format")
    return read_text_columns(path)


def header_wavelength(path):
    """Ka1 (A) from a pattern file's header, or None (text files, unreadable files, no value)."""
    try:
        with open(path, "rb") as fh:
            if not fh.read(3) == b"RAW":
                return None
        lam = read_pattern(path)[0].meta.get("lambda1")
    except Exception:                            # noqa: BLE001 - no header value
        return None
    return float(lam) if lam and 0.1 < lam < 5.0 else None


# ---- Bruker RAW --------------------------------------------------------------------------------
def _u16(b, o):
    """The little-endian uint16 at offset o of b."""
    return struct.unpack_from("<H", b, o)[0]


def _u32(b, o):
    """The little-endian uint32 at offset o of b."""
    return struct.unpack_from("<I", b, o)[0]


def _f32(b, o):
    """The little-endian float32 at offset o of b."""
    return struct.unpack_from("<f", b, o)[0]


def _f64(b, o):
    """The little-endian float64 at offset o of b."""
    return struct.unpack_from("<d", b, o)[0]


def _counts(b, off, steps, path, number):
    """(a range's steps float32 counts from offset off, the offset after them); ValueError past the end of the
    file."""
    end = off + 4 * steps
    if end > len(b):
        raise ValueError(f"{os.path.basename(path)}: range {number} runs past the end of the file")
    return np.frombuffer(b, dtype="<f4", count=steps, offset=off).astype(float), end


def _range(x0, step, y, number, meta, skipped):
    """A PatternRange with x from x0 in steps of step; skipped: empty range numbers to warn about."""
    x = x0 + step * np.arange(len(y))
    r = PatternRange(x=x, y=y, number=number, meta=meta)
    if skipped:
        r.warnings.append(f"range{'s' if len(skipped) > 1 else ''} {', '.join(map(str, skipped))} "
                          "empty (aborted scan), skipped")
    return r


def read_bruker_raw(path) -> list[PatternRange]:
    """Bruker RAW v2, v3 or v4 (see the module docstring for the layouts)."""
    with open(path, "rb") as fh:
        b = fh.read()
    if b.startswith(b"RAW2"):
        return _raw_v2(b, path)
    if b.startswith(b"RAW1.01"):
        return _raw_v3(b, path)
    if b.startswith(b"RAW4.00"):
        return _raw_v4(b, path)
    raise UnsupportedFormat(f"{os.path.basename(path)}: Bruker RAW version {b[:7]!r} is not read here")


def _finish(out, skipped, path):
    """The ranges read, a warning about skipped ones on the first; ValueError if there are none."""
    if not out:
        raise ValueError(f"{os.path.basename(path)}: no readable range")
    if skipped:                                   # the note goes on the first range returned
        out[0].warnings.append(f"range{'s' if len(skipped) > 1 else ''} {', '.join(map(str, skipped))} "
                               "empty (aborted scan), skipped")
    return out


def _raw_v2(b, path):
    """The ranges of a Bruker RAW v2 file (its bytes b)."""
    n = _u16(b, 4)
    common = {"format": "Bruker RAW v2", "lambda1": _f32(b, 190), "lambda2": _f32(b, 194),
              "ratio": _f32(b, 198)}
    off, out, skipped = 256, [], []
    for k in range(1, n + 1):
        hlen, steps = _u16(b, off), _u16(b, off + 2)
        meta = dict(common, time_per_step=_f32(b, off + 8), step=_f32(b, off + 12),
                    start=_f32(b, off + 16), range_count=n)
        if steps < 2:
            skipped.append(k)
            off += hlen + 4 * steps
            continue
        y, off = _counts(b, off + hlen, steps, path, k)
        out.append(_range(meta["start"], meta["step"], y, k, meta, []))
    return _finish(out, skipped, path)


def _raw_v3(b, path):
    """The ranges of a Bruker RAW v3 file (its bytes b)."""
    n = _u32(b, 12)
    common = {"format": "Bruker RAW v3", "lambda_avg": _f64(b, 616), "lambda1": _f64(b, 624),
              "lambda2": _f64(b, 632), "lambda_beta": _f64(b, 640)}
    off, out, skipped = 712, [], []
    for k in range(1, n + 1):
        hlen, steps = _u32(b, off), _u32(b, off + 4)
        meta = dict(common, start=_f64(b, off + 16), step=_f64(b, off + 176), range_count=n)
        data = off + hlen + _u32(b, off + 256)
        if steps < 2:
            skipped.append(k)
            off = data + 4 * steps
            continue
        y, off = _counts(b, data, steps, path, k)
        out.append(_range(meta["start"], meta["step"], y, k, meta, []))
    return _finish(out, skipped, path)


def _raw_v4(b, path):
    """The ranges of a Bruker RAW v4 file (its bytes b), read record by record."""
    n = _u32(b, 40)
    end = 61 + _u32(b, 56)                               # the file-level records end here
    lam = {}
    off = 61
    while off + 8 <= end:                                # (type, length) records
        typ, ln = _u32(b, off), _u32(b, off + 4)
        if ln < 8:
            break
        if typ == 30 and ln >= 96:                       # wavelengths
            lam = {"lambda_avg": _f64(b, off + 72), "lambda1": _f64(b, off + 80),
                   "lambda2": _f64(b, off + 88)}
        off += ln
    off = end
    out, skipped = [], []
    for k in range(1, n + 1):
        steps = _u32(b, off + 4)
        scan = b[off + 24: off + 56].split(b"\x00", 1)[0].decode("latin-1", "replace")
        meta = {"format": "Bruker RAW v4", "scan": scan, "start": _f64(b, off + 72),
                "step": _f64(b, off + 80), "lambda_avg": _f64(b, off + 112), "range_count": n}
        meta.update(lam)                                 # Ka1/Ka2 from the file header record
        data = off + 160 + _u32(b, off + 140)
        if steps < 2:
            skipped.append(k)
            off = data + 4 * steps
            continue
        y, off = _counts(b, data, steps, path, k)
        out.append(_range(meta["start"], meta["step"], y, k, meta, []))
    return _finish(out, skipped, path)


# ---- text columns ------------------------------------------------------------------------------
def _xdd_counts(lines):
    """TOPAS's XDD layout (also GSAS-style 'start step end' files): a first numeric line
    'start step end [...]', then the counts, any number a line. (x, y) when the counts are exactly
    the (end - start) / step + 1 points the header gives, else None (then read as columns)."""
    nums, head = [], None
    for line in lines:
        parts = line.replace(",", " ").split()
        if not parts or parts[0].startswith(("#", "'")):
            continue
        try:
            vals = [float(p) for p in parts]
        except ValueError:
            if head is None:
                continue                         # a text header line before the numbers
            return None
        if head is None:
            head = vals                          # x y [esd] columns fail here, on their first line
            if len(head) < 3 or not (head[1] > 0 and head[2] > head[0]):
                return None
            n_expected = int(round((head[2] - head[0]) / head[1])) + 1
        elif len(nums) + len(vals) > n_expected:
            return None                          # more numbers than the header's points: not XDD
        else:
            nums.extend(vals)
    if head is None:
        return None
    start, step, end = head[:3]
    if not (step > 0 and end > start):
        return None
    n = int(round((end - start) / step)) + 1
    if n < 2 or len(nums) != n or abs(start + (n - 1) * step - end) > step * 1e-3:
        return None
    return start + step * np.arange(n), np.array(nums)


def _plain_columns(lines):
    """The numbers of a clean column file by np.loadtxt, some ten times faster than line by line: text lines
    may come first, then every line must hold the same number (two or more) of plain numbers. None for
    anything else, which read_text_columns then reads line by line (the values are the same either way)."""
    for i, line in enumerate(lines):
        try:
            if len([float(p) for p in line.split()[:3]]) >= 2:
                break
        except ValueError:
            continue
    else:
        return None
    try:
        a = np.loadtxt(lines[i:], comments=None, ndmin=2)
    except ValueError:
        return None
    return a[:, :3] if a.shape[0] >= 2 and a.shape[1] >= 2 else None


def read_text_columns(path) -> list[PatternRange]:
    """x y [esd] columns; lines that do not start with two numbers are skipped. TOPAS's XDD layout
    (start step end, then the counts) is read too (_xdd_counts)."""
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        lines = fh.readlines()
    xdd = _xdd_counts(lines)
    if xdd is not None:
        return [PatternRange(x=xdd[0], y=xdd[1], esd=None, meta={"format": "xdd (start step end, counts)"})]
    a = _plain_columns(lines)
    if a is None:
        rows = []
        for line in lines:
            parts = line.replace(",", " ").split()
            try:
                vals = [float(p) for p in parts[:3]]
            except ValueError:
                continue
            if len(vals) >= 2:
                rows.append(vals if len(vals) == 3 else vals[:2] + [np.nan])
        if len(rows) < 2:
            raise UnsupportedFormat(f"{os.path.basename(path)}: no x y columns found")
        a = np.array(rows)
    esd = a[:, 2] if a.shape[1] > 2 and not np.isnan(a[:, 2]).any() else None
    return [PatternRange(x=a[:, 0], y=a[:, 1], esd=esd, meta={"format": "text columns"})]


# ---- command line ------------------------------------------------------------------------------
def main(argv=None):
    """The command line: print what each file holds and, with -o, write its ranges as .xy files."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+")
    ap.add_argument("-o", "--out", metavar="DIR", help="write each range as <stem>[_rNN].xy in DIR")
    a = ap.parse_args(argv)
    for f in a.files:
        try:
            ranges = read_pattern(f)
        except (UnsupportedFormat, ValueError, OSError) as e:
            print(f"{f}: {e}")
            continue
        print(f"{f}: {ranges[0].meta.get('format')}, {len(ranges)} range{'s' if len(ranges) > 1 else ''}")
        width = max(2, len(str(ranges[-1].number)))
        for r in ranges:
            lam = f", λ1 {r.meta['lambda1']:.5f}" if r.meta.get("lambda1") else ""
            scan = f", {r.meta['scan']}" if r.meta.get("scan") else ""
            print(f"  range {r.number}: {len(r.x)} pts, x {r.x[0]:.4f} to {r.x[-1]:.4f}{lam}{scan}"
                  + "".join(f"  [{w}]" for w in r.warnings))
            if a.out:
                os.makedirs(a.out, exist_ok=True)
                stem = os.path.splitext(os.path.basename(f))[0]
                name = stem if len(ranges) == 1 and ranges[0].number == 1 else f"{stem}_r{r.number:0{width}d}"
                cols = [r.x, r.y] + ([r.esd] if r.esd is not None else [])
                np.savetxt(os.path.join(a.out, name + ".xy"), np.column_stack(cols), fmt="%.6f")


if __name__ == "__main__":
    sys.exit(main())
