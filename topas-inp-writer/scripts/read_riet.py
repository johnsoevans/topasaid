#!/usr/bin/env python
"""read_riet.py -- read the .riet files written by the Rietveld_Plot_ macros of
topasaid_macros.inc (older names RP_Pattern, RP_Phase, RP_Cell, RP_Str still accepted).

A .riet file is plain text, one per xdd. Rietveld_Plot_Pattern("x.riet") in the xdd
starts it (the '# RP_...' block markers are the file format, whatever the macro name):

    # riet 1
    # RP_Pattern profile
    # r_wp, r_exp, r_p, gof, n_parameters, wavelength   (one '# key value' line each;
                                                          wavelength 0 for TOF)
    # X Yobs Ycalc weighting
    x yobs ycalc weighting                              (one row per data point)

then each phase appends a block. Rietveld_Plot_Phase (any phase type) writes

    # RP_Phase phase
    # phase_name, weight_percent, weight_percent_esd, scale
    # profile: X phase_ycalc            then rows where the phase contributes
    # reflections: H K L M D Xo I_after_scale_pks I_no_scale_pks   then rows

Rietveld_Plot_Str (str) and Rietveld_Plot_hkl (hkl_Is) add space_group, a .. ga with _esd, volume,
volume_esd, cell_mass, density and r_bragg to the header (cell_mass and density are 0
for hkl_Is). Files from the older RP_Cell have no cell_mass, density or r_bragg.

    read_riet(path)        -> the blocks, as text
    Pattern.from_riet(path) -> x, yobs, ycalc, weights, r_wp, gof, .info, .phases
    find_outputs(inp)      -> the .riet file each xdd of an .inp writes

Used by topasaid_plotter.py and by topas-search-match. Needs numpy only.
"""
from __future__ import annotations

import os
import re

import numpy as np


def fnum(v):
    """float(v), or None for blank/invalid input."""
    try:
        return float(v) if v not in (None, "") else None
    except (TypeError, ValueError):
        return None



# --------------------------------------------------------------------------
# The .inp: which .riet file each xdd writes
# --------------------------------------------------------------------------
FIT_EXT = ".riet"


def strip_comments(text):
    """Remove TOPAS ' line comments and /* */ blocks, leaving strings intact."""
    out, i, n, in_str = [], 0, len(text), False
    while i < n:
        c = text[i]
        if in_str:
            out.append(c)
            if c == '"' or c == "\n":
                in_str = False
            i += 1
            continue
        if c == '"':
            in_str = True
            out.append(c)
            i += 1
        elif text.startswith("/*", i):
            j = text.find("*/", i + 2)
            i = n if j < 0 else j + 2
            out.append(" ")
        elif c == "'":
            j = text.find("\n", i)
            i = n if j < 0 else j
        else:
            out.append(c)
            i += 1
    return "".join(out)


# The plot macros, new names and the older RP_ synonyms; group 'part' is Pattern/Phase/Cell/Str/hkl.
PLOT_MACRO = r'(?:Rietveld_Plot|RP)_(?P<part>Pattern|Phase|Cell|Str|hkl)'

_TOK = re.compile(
    r'\bmacro\s+(?:Rietveld_Plot|RP)_\w+'
    r'|\bxdd\b[ \t]*(?P<xfile>"[^"]*"|[^\s{]+)?'
    r'|\b(?P<kind>' + PLOT_MACRO + r')\s*\(\s*(?P<arg>"[^"]*"|[^)\s]*)\s*\)')


def find_outputs(inp_path):
    """The .riet file of each xdd, in .inp order: [{'name', 'file', 'warnings'}]."""
    from topas_install import read_topas_text      # UTF-8 or the Windows code page
    text = strip_comments(read_topas_text(inp_path))
    base = os.path.dirname(os.path.abspath(inp_path))
    pats, cur = [], None
    for m in _TOK.finditer(text):
        if m.group(0).startswith("macro"):
            continue
        if m.group("kind") is None:          # xdd
            name = (m.group("xfile") or "").strip('"') or f"pattern {len(pats) + 1}"
            cur = {"name": os.path.basename(name), "file": None, "warnings": []}
            pats.append(cur)
            continue
        if cur is None:
            cur = {"name": "pattern 1", "file": None, "warnings": []}
            pats.append(cur)
        path = os.path.normpath(os.path.join(base, m.group("arg").strip('"')))
        if m.group("part") == "Pattern":
            cur["file"] = path
        elif path != cur["file"]:
            cur["warnings"].append(f"{m.group('kind')}({os.path.basename(path)}) is not this xdd's "
                                   "Rietveld_Plot_Pattern file: give every plot-macro call of one xdd "
                                   "the same .riet")
    return [p for p in pats if p["file"]]


def xdd_files(inp_path):
    """The data file named after each xdd (the first word after it), in .inp order, as paths
    relative to the .inp's folder. An xdd with no file name is skipped."""
    from topas_install import read_topas_text      # UTF-8 or the Windows code page
    text = strip_comments(read_topas_text(inp_path))
    base = os.path.dirname(os.path.abspath(inp_path))
    return [os.path.normpath(os.path.join(base, m.group("xfile").strip('"')))
            for m in _TOK.finditer(text)
            if not m.group(0).startswith("macro") and m.group("kind") is None
            and (m.group("xfile") or "").strip('"')]


def read_riet(path):
    """A .riet file -> [block], one per RP_Pattern / RP_Phase section in file order; each block
    {'kind', 'meta': {key: text}, 'data' / 'profile' / 'reflections': rows}."""
    blocks, cur, sec = [], None, None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                body = s[1:].strip()
                key = body.split(":")[0] if ":" in body else ""
                if body.startswith(("RP_Pattern", "RP_Phase")):
                    cur = {"kind": body.split()[0], "meta": {}}
                    sec = "data"
                    blocks.append(cur)
                elif cur is not None and key in ("profile", "reflections"):
                    sec = key
                elif cur is not None:
                    parts = body.split(None, 1)
                    if len(parts) == 2:
                        cur["meta"][parts[0]] = parts[1]
                continue
            if cur is not None:
                cur.setdefault(sec, []).append(s.split())
    if not blocks or blocks[0]["kind"] != "RP_Pattern":
        raise ValueError(f"{path}: not a {FIT_EXT} file (no RP_Pattern block first)")
    return blocks


def _read_blocks(path):
    """read_riet's blocks with each table already an array: a run of number lines is read in one go
    by numpy (~5x quicker, a series of 80 files). A file it cannot read so (uneven rows, stray
    text) goes through read_riet."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    blocks, cur, sec, i, n = [], None, None, 0, len(text)
    try:
        while i < n:
            if text[i] == "#":
                j = text.find("\n", i)
                j = n if j < 0 else j
                body = text[i + 1:j].strip()
                key = body.split(":")[0] if ":" in body else ""
                if body.startswith(("RP_Pattern", "RP_Phase")):
                    cur = {"kind": body.split()[0], "meta": {}}
                    sec = "data"
                    blocks.append(cur)
                elif cur is not None and key in ("profile", "reflections"):
                    sec = key
                elif cur is not None:
                    parts = body.split(None, 1)
                    if len(parts) == 2:
                        cur["meta"][parts[0]] = parts[1]
                i = j + 1
                continue
            j = text.find("\n#", i)
            j = n if j < 0 else j + 1
            chunk = text[i:j]
            i = j
            if cur is None or not chunk.strip():
                if chunk.lstrip()[:1] == "#":
                    raise ValueError("indented # line")
                continue
            if sec in cur or "#" in chunk:                # split tables, indented # lines: the plain way
                raise ValueError("not one table")
            cur[sec] = np.loadtxt(chunk.splitlines(), dtype=float, ndmin=2)
    except ValueError:
        return read_riet(path)
    if not blocks or blocks[0]["kind"] != "RP_Pattern":
        raise ValueError(f"{path}: not a {FIT_EXT} file (no RP_Pattern block first)")
    return blocks


def _block_rows(block, key, ncol):
    """The block's rows under key as an array; an empty one with ncol columns if there are none."""
    v = block.get(key)
    if isinstance(v, np.ndarray):
        return v
    return np.array(v, dtype=float) if v else np.zeros((0, ncol))


def header_values(meta):
    """'# key value' header lines -> {key: float, or text where not a number}."""
    return {k: (fnum(v) if fnum(v) is not None else v) for k, v in meta.items() if k != "phase_name"}


def riet_header(path):
    """(r_wp, number of phases) from a .riet file's '#' lines, without parsing the numbers."""
    rwp, nph = None, 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("# r_wp ") and rwp is None:
                rwp = fnum(line.split()[2])
            elif line.startswith("# RP_Phase"):
                nph += 1
    return rwp, nph


class Phase:
    """A refined phase: its calculated curve on the pattern's x and its reflection list
    (h k l m d x I_after_scale_pks)."""

    def __init__(self, name, wt, wt_esd, y, refl, scale=None):
        self.name, self.scale, self.info = name, scale, {}
        ok = wt is not None and wt > 0                # hkl_Is etc. report 0
        self.wt, self.wt_esd = (wt, wt_esd) if ok else (None, None)
        self.y = np.asarray(y, dtype=float)
        r = np.asarray(refl, dtype=float)
        self.refl = r[:, :7] if r.size else np.zeros((0, 7))
        self.h, self.k, self.l, self.m = (self.refl[:, i].astype(int) for i in range(4))
        self.d, self.xo, self.I = self.refl[:, 4], self.refl[:, 5], self.refl[:, 6]

    @classmethod
    def from_block(cls, b, x):
        """A phase block (Rietveld_Plot_Phase or _Str), its profile (written only where the
        phase contributes) interpolated onto x. Header values such as space_group, a .. ga
        with _esd, volume, cell_mass, density and r_bragg go to .info."""
        prof = _block_rows(b, "profile", 2)
        if prof.size:
            o = np.argsort(prof[:, 0])
            y = np.interp(x, prof[o, 0], prof[o, 1], left=0.0, right=0.0)
        else:
            y = np.zeros_like(x)
        m = b["meta"]
        ph = cls(m.get("phase_name", "phase"), fnum(m.get("weight_percent")),
                 fnum(m.get("weight_percent_esd")), y, _block_rows(b, "reflections", 8), fnum(m.get("scale")))
        ph.info = header_values(m)
        return ph


NO_BKG_MARK = "' calculated pattern, no background"     # first line of entries_to_powder.py's files


def has_no_bkg(path):
    """Whether the pattern file path says in its first line that it has no background (NO_BKG_MARK)."""
    try:
        with open(path, "rb") as fh:
            return fh.read(len(NO_BKG_MARK)) == NO_BKG_MARK.encode()
    except OSError:
        return False


class Pattern:
    """One pattern: x, Yobs, Ycalc, weights and its refined phases. Background =
    Ycalc - sum of the phase curves. Also a plain pattern (from_xy) or none (empty)."""
    has_obs = True           # observed data present
    has_calc = True          # Ycalc and refined phases present (a refinement)

    def __init__(self, name, x, yobs, ycalc, w, rwp=None, gof=None, phases=(), file=None, warnings=(),
                 info=None):
        self.name, self.file, self.info = name, file, dict(info or {})
        self.x, self.yobs, self.ycalc, self.w = (np.asarray(v, dtype=float) for v in (x, yobs, ycalc, w))
        self.rwp, self.gof = rwp, gof
        self.phases, self.warnings = list(phases), list(warnings)
        self.bkg = self.ycalc - sum((p.y for p in self.phases), np.zeros_like(self.x))
        self._detect_axis()

    @classmethod
    def from_riet(cls, path, name=None, warnings=()):
        """A .riet file: the RP_Pattern block (X Yobs Ycalc weighting; r_exp, r_p, n_parameters,
        wavelength go to .info) and its phase blocks."""
        blocks = _read_blocks(path)
        data = _block_rows(blocks[0], "data", 4)
        if data.size == 0:
            raise ValueError(f"no data in {path}")
        x = data[:, 0]
        # weighting = 1/sigma^2 as used by TOPAS; without that column, counting statistics
        w = data[:, 3] if data.shape[1] >= 4 else 1.0 / np.maximum(data[:, 1], 1.0)
        meta = blocks[0]["meta"]
        phases = [Phase.from_block(b, x) for b in blocks[1:] if b["kind"] == "RP_Phase"]
        info = header_values(meta)
        if not info.get("wavelength"):            # TOF data write 0
            info.pop("wavelength", None)
        return cls(name or os.path.basename(path), x, data[:, 1], data[:, 2], w, fnum(meta.get("r_wp")),
                   fnum(meta.get("gof")), phases, path, warnings, info)

    @classmethod
    def _bare(cls, name, path, x, lam):
        """A pattern with x and an axis but no curves yet; lam None: the axis is not 2theta."""
        p = cls.__new__(cls)
        p.name, p.file, p.warnings, p.phases, p.info = name, path, [], [], {}
        p.x = np.asarray(x, dtype=float)
        p.rwp = p.gof = None
        p.axis, p.lam, p.tof = ("2theta", lam, None) if lam else ("other", None, None)
        p.has_calc = False
        return p

    @classmethod
    def from_xy_ranges(cls, path, wavelength, timeout=600):
        """A plain pattern file as a list of patterns: one for .xy/.xye or a one-range Bruker .raw,
        one per readable range for a multi-range .raw (read_pattern.py, else one tc.exe run,
        cached next to it). A range's pattern is named 'stem range k' and its file is
        <stem>_rNN (peak_search.range_name), so Find peaks writes <stem>_rNN_peaks.txt per range."""
        import peak_search
        path = os.path.abspath(path)
        got = peak_search.load_ranges(path, timeout=timeout, with_esd=True)
        if not peak_search.is_bruker_raw(path) or peak_search.raw_range_count(path) == 1:
            return [cls.from_xy(path, wavelength, data=got[0][1:3], esd=got[0][4])]
        stem = os.path.splitext(os.path.basename(path))[0]
        out = []
        for k, x, y, xy, esd in got:
            p = cls.from_xy(xy, wavelength, data=(x, y), esd=esd)
            p.name = f"{stem} range {k}"
            out.append(p)
        return out

    @classmethod
    def from_xy(cls, path, wavelength, data=None, esd=None):
        """A plain observed pattern (.xy/.xye, or Bruker .raw via tc.exe): X and Yobs only.
        The background is peak_search's rolling low percentile. data: (x, y) already read.
        Weights 1/esd^2 from esd (an .xye's third column) where it is positive, else counting
        statistics 1/max(y, 1)."""
        import peak_search
        x, y = data if data is not None else peak_search.load_pattern(os.path.abspath(path), timeout=120)
        o = np.argsort(x)
        p = cls._bare(os.path.basename(path), os.path.abspath(path), x[o], wavelength)
        p.yobs = np.asarray(y, dtype=float)[o]
        p.ycalc = None
        p.w = 1.0 / np.maximum(p.yobs, 1.0)
        if esd is not None and len(esd) == len(p.yobs):
            e = np.asarray(esd, dtype=float)[o]
            good = np.isfinite(e) & (e > 0)
            p.w[good] = 1.0 / e[good] ** 2
        step = float(np.median(np.diff(p.x))) if len(p.x) > 1 else 0.02
        p.no_bkg = has_no_bkg(path)                     # calculated without one: none is estimated
        p.bkg = np.zeros_like(p.yobs) if p.no_bkg else peak_search.rolling_percentile_bkg(p.yobs, step, 2.0)
        if not wavelength:
            p.warnings.append("no wavelength: give --wavelength to place library sticks")
        return p

    @classmethod
    def empty(cls, wavelength):
        """No data: a 2θ grid at the library wavelength, for sticks only."""
        x = np.linspace(1.0, 160.0, 15901)
        p = cls._bare("No file loaded", None, x, wavelength)
        p.has_obs = False
        p.yobs = p.ycalc = None
        p.w = np.ones_like(x)
        p.bkg = np.zeros_like(x)
        return p

    def _detect_axis(self):
        """2theta (fit lambda) or TOF (fit t = z + a d + b d^2) from the reflection lists."""
        d = np.concatenate([p.d for p in self.phases]) if self.phases else np.zeros(0)
        xo = np.concatenate([p.xo for p in self.phases]) if self.phases else np.zeros(0)
        ok = (d > 0) & np.isfinite(xo)
        d, xo = d[ok], xo[ok]
        self.axis, self.lam, self.tof = "other", None, None
        if len(d) < 2:
            lam = self.info.get("wavelength")      # .riet header; absent for TOF
            if isinstance(lam, float) and len(self.x) and 0 < self.x[0] and self.x[-1] < 180:
                self.axis, self.lam = "2theta", lam
            return
        if np.all((xo > 0) & (xo < 180)):
            lam = 2 * d * np.sin(np.radians(xo) / 2)
            if np.std(lam) / np.mean(lam) < 5e-3:
                self.axis, self.lam = "2theta", float(np.median(lam))
                return
        A = np.vstack([np.ones_like(d), d, d * d]).T
        coef, *_ = np.linalg.lstsq(A, xo, rcond=None)
        resid = xo - A @ coef
        if np.sqrt(np.mean(resid ** 2)) < 1e-3 * np.mean(np.abs(xo)):
            self.axis, self.tof = "tof", coef

    def x_to_d(self, x):
        """x on the pattern's own axis (2theta or time of flight) as d; unchanged on any other axis."""
        x = np.asarray(x, dtype=float)
        if self.axis == "2theta":
            with np.errstate(divide="ignore", invalid="ignore"):
                return self.lam / (2 * np.sin(np.radians(x) / 2))
        if self.axis == "tof":
            z, a, b = self.tof
            if abs(b) < 1e-12:
                return (x - z) / a
            with np.errstate(invalid="ignore"):
                return (-a + np.sqrt(a * a - 4 * b * (z - x))) / (2 * b)
        return x
