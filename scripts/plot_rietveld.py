#!/usr/bin/env python
"""Interactive multiphase Rietveld plotter for TOPAS (Dash + Plotly).

TOPAS writes the data with the RP_ macros in topasaid_macros.inc (installed into
TOPAS via local.inc): RP_Pattern("x.riet") in an xdd, and in each of its phases
RP_Str("x.riet") (str), RP_Cell (hkl_Is) or RP_Phase (any other), write one plain-text
file per xdd: R values, X Yobs Ycalc weighting, then each phase's wt%, cell, curve and
reflections. read_riet.py (next to this script) reads it; the format is in its docstring.
Give the .riet, or the .inp (its RP_Pattern calls name the .riet files, one per xdd).

    python plot_rietveld.py file.riet                  # live app in the browser
    python plot_rietveld.py file.inp                   # the same, via the .inp
    python plot_rietveld.py file.riet --export fig.pdf # headless export, saved settings
    python plot_rietveld.py file.riet --html fig.html  # static interactive HTML
    python plot_rietveld.py file.riet --list           # show what was found

In the app (Open / import): Open… (file dialog; several .riet files at once), Open folder…
(every .riet in a folder, optionally its subfolders) or a typed file or folder path; the
Model drop-down and ◀ ▶ (or ←/→) step through those files, else the .riet files in the
folder of the file shown.

PXRD library entries (topas-search-match entries or stick files; never part of Ycalc,
the background or the wt% pie), drawn as sticks, hkl tick lanes or both (lib_mode), solid or
dashed (lib_dash); their lanes follow tick_layout and never share one with a refined phase:

    python plot_rietveld.py fit.inp --lib cod_1010942 usr_3fa9c2
    python plot_rietveld.py data.xye --lib cod_1010942 --wavelength 1.5406
    python plot_rietveld.py --lib cod_1010942 cod_9008460          # sticks only
    python plot_rietveld.py --sticks a.txt b.txt                   # from stick files

The library folder (holding pxrd_library.sqlite) is --lib-dir, else $TOPAS_SEARCH_LIB. In the
app the PXRD library block searches it (id, formula, name, element symbols 'Ca F', or a chemical
system 'Ca-F'; non-ambient pressure or temperature is shown with an entry). The highlighted
entry, which ◀ ▶ (or Shift+←/→) move through the list, is drawn with its strongest stick in
view lib_view_pct % (default 50) of the way up the view. Ticked entries stay drawn at their
own scale (a linked refined phase's peaks, else the observed height at their strongest stick,
at least 5% of the strongest peak) times the factor in the box beside them (lib_scale).
Entries given with --lib/--sticks start ticked.

The app is RietApp: a sidebar (Open / import, Display, Phases, PXRD library, Style,
Save / export; all closed at start) and callbacks grouped by what they serve (files and
models, the view, the library list, save and export).

Settings (display + style) are saved to <stem>_rplot.json next to the file opened
(.inp, .riet or pattern) and reloaded automatically; ~/.topas_rplot_defaults.json holds
your own defaults. Background = Ycalc - sum(phase contributions).
Requires: numpy, plotly, dash. Export: in the app PNG/SVG/JPG are rendered by
the page itself; PDF and headless --export use headless Chrome/Edge
(--engine matplotlib is the fallback; --engine kaleido is opt-in).
Full guide: references/34-rietveld-plotting.md.
"""
import argparse
import copy
import json
import math
import os
import re
import socket
import threading
import time
import webbrowser

import numpy as np
try:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    import dash  # noqa: F401  (the app; checked here so a missing package fails at once)
except ImportError as _e:
    raise SystemExit(f"plot_rietveld.py needs plotly and dash ({_e.name} is missing): "
                     "python -m pip install plotly dash")

from read_riet import (FIT_EXT, Pattern, Phase, find_outputs, fnum, header_values,  # noqa: F401
                       read_riet, riet_header, strip_comments)

# --------------------------------------------------------------------------
# Colours (phase palette validated with the dataviz validator, light surface,
# all pairs incl. obs blue and calc red; slots 5+ are extras, not validated)
# --------------------------------------------------------------------------
OBS_COLOR = "#0000ff"          # TOPAS-style pure blue
CALC_COLOR = "#ec4647"
DIFF_COLOR = "#7f7f7f"
BKG_COLOR = "#444444"
INK = "#191919"
PHASE_COLORS = ["#008a17", "#a23bb8", "#f2a600", "#00b894",
                "#ee7fac", "#8c564b", "#f47230", "#6a4ce2"]
DARK_TEXT_ON = {"#f2a600", "#ee7fac", "#00b894"}   # pie labels in black on these

PT2PX = 96.0 / 72.0
MM2PX = 96.0 / 25.4

PRESETS = {
    "screen": dict(width_mm=260, height_mm=150, font_family="Arial", font_pt=12,
                   tick_pt=10, legend_pt=10, line_pt=1.0, marker_pt=3.0,
                   tickline_pt=1.0, stick_pt=2.0),
    "journal-single": dict(width_mm=85, height_mm=70, font_family="Arial", font_pt=8,
                           tick_pt=7, legend_pt=6.5, line_pt=0.6, marker_pt=0.9,
                           tickline_pt=0.6, stick_pt=0.6),
    "journal-double": dict(width_mm=175, height_mm=100, font_family="Arial", font_pt=9,
                           tick_pt=8, legend_pt=8, line_pt=0.75, marker_pt=1.2,
                           tickline_pt=0.75, stick_pt=0.75),
    "presentation": dict(width_mm=254, height_mm=143, font_family="Arial", font_pt=18,
                         tick_pt=15, legend_pt=14, line_pt=1.8, marker_pt=4.0,
                         tickline_pt=1.8, stick_pt=1.8),
}

DEFAULTS = dict(
    pattern=0,
    xunit="native",          # native | d | Q
    yscale="linear",         # linear | sqrt | log
    obs_mode="line",         # points | crosses | line | off
    show=["calc", "diff", "ticks", "legend", "legend_ocd", "stats", "subs"],   # also: bkg, sticks, pie, cumchi2
    bkg_mode="include",      # include | subtract
    tick_h=1.0,              # reflection-tick lane height (multiplier)
    diff_h=1.0,              # difference panel height (multiplier)
    tick_layout="lanes",     # hkl ticks: lanes (one per phase or library entry) | single (one lane for
                             # the refined phases, one for the library entries; never shared)
    stick_mode="peak",       # peak (calc profile top) | intensity (I_after_scale_pks, scaled)
    diff_mode="raw",         # raw (Yobs-Ycalc) | sigma ((Yobs-Ycalc)*sqrt(weighting))
    mag_x=None,              # magnify everything but Δ/σ by mag_f above this native x (None = off)
    mag_f=5,
    x_min=None, x_max=None,  # manual x range in the units shown (None = auto / mouse zoom)
    y_min=None, y_max=None,  # main-panel y limits in counts (None = auto)
    auto_y=["on"],           # ["on"]: Y max = Yobs max in view on every zoom (box-zoom y ignored)
    obs_color=OBS_COLOR, calc_color=CALC_COLOR, diff_color=DIFF_COLOR, bkg_color=BKG_COLOR,
    frame_color=INK,         # plot outline box (and axis tick marks)
    frame_pt=0.75,           # outline box line width
    phase_mode="none",       # none | lines | shaded | fill | stacked | stacked_fill
    fill_alpha=0.3,
    phases=None,             # None = all
    colors="",               # "name = #hex" lines
    preset="screen",
    dpi=600,
    legend_pos="top-right",  # top-right | top-left | outside-right | bottom
    legend_line_pt=1.0,     # legend line symbol thickness (pt; Plotly draws at most 7.5)
    legend_len_pt=24.0,      # legend line symbol length (pt; at least 22.5)
    pie_pos="auto",          # auto (under legend) | top-right | mid-right | top-left | mid-left
    pie_size=0.12,           # pie height as a fraction of the figure width
    title="", xlabel="", ylabel="",
    lib_ids="",              # library entry ids or stick-file paths, one per line
    lib_min_rel=1.0,         # library sticks below this % of the strongest are not drawn/exported
    lib_dir="",              # library folder (blank = $TOPAS_SEARCH_LIB)
    lib_show=["on"],         # ["on"]: draw the library entries
    lib_mode="sticks",       # sticks (main panel) | lanes (hkl tick lanes) | both
    lib_dash="solid",        # line style of the library sticks and lanes: solid | dash
    lib_on=[],               # ticked library entries (always drawn)
    lib_scale={},            # ticked entry -> height factor on its automatic scale (absent = 1)
    lib_pos=1,               # the current entry (1-based in the list), drawn ticked or not;
                             # 0 = none highlighted (only ticked entries drawn)
    lib_view_pct=50,         # an unticked current entry: strongest stick in view this % of the way
                             # from the baseline to the top of the view (0 = automatic scale)
    zoom=None,              # mouse zoom: {"unit": xunit, "x": [a, b], "y": [a, b]} in axis units
    **PRESETS["screen"],
)


def setting(st, key):
    """Numeric setting; blank or invalid -> the built-in default."""
    v = fnum(st.get(key))
    return DEFAULTS[key] if v is None else v


def is_on(v):
    """Checklist value (["on"] / []) or bool -> bool."""
    return v is True or (isinstance(v, (list, tuple)) and "on" in v)


# --------------------------------------------------------------------------
# File kinds (the .riet reader, Phase and Pattern are in read_riet.py)
# --------------------------------------------------------------------------
KINDS = {".inp": "inp", FIT_EXT: "fit"}              # anything else is a plain pattern
STICK_EXTS = (".txt", ".dat", ".hkl", ".tic")
MAX_MODELS = 300


def file_kind(path):
    return KINDS.get(os.path.splitext(path)[1].lower(), "xy") if path else "none"


# --------------------------------------------------------------------------
# The Model list: the .riet files in one folder
# --------------------------------------------------------------------------
def model_label(path, name=None):
    """'name  (n phases, Rwp x)' for a .riet file (name defaults to its file name), else None."""
    try:
        rwp, nph = riet_header(path)
    except OSError:
        return None
    return (f"{name or os.path.basename(path)}  ({nph} phase{'' if nph == 1 else 's'}"
            + (f", Rwp {rwp:.3f})" if rwp is not None else ")"))


def model_entries(paths):
    """[{'path', 'label'}] for the readable .riet files among paths (at most MAX_MODELS);
    labels are paths relative to the files' common folder."""
    paths = [os.path.abspath(p) for p in paths if file_kind(p) == "fit"][:MAX_MODELS]
    if not paths:
        return []
    try:
        base = os.path.commonpath([os.path.dirname(p) for p in paths])
    except ValueError:                                  # different drives
        base = None
    out = [{"path": p, "label": model_label(p, os.path.relpath(p, base) if base else p)} for p in paths]
    return [m for m in out if m["label"]]


def riet_files(folder, recursive=False):
    """The .riet files in folder (and, if recursive, its subfolders), sorted, at most MAX_MODELS."""
    if not recursive:
        try:
            return [os.path.join(folder, f) for f in sorted(os.listdir(folder))
                    if file_kind(f) == "fit"][:MAX_MODELS]
        except OSError:
            return []
    out = []
    for root, dirs, files in os.walk(folder):
        dirs.sort()
        out += [os.path.join(root, f) for f in sorted(files) if file_kind(f) == "fit"]
        if len(out) >= MAX_MODELS:
            break
    return out[:MAX_MODELS]


def find_models(path):
    """The .riet files in the folder of path, for the Model drop-down: [{'path', 'label'}]
    sorted by name; empty if fewer than two."""
    out = model_entries(riet_files(os.path.dirname(os.path.abspath(path))))
    return out if len(out) > 1 else []


# --------------------------------------------------------------------------
# Library sticks (topas-search-match library entries, or stick files)
# --------------------------------------------------------------------------
LIB_ENV = "TOPAS_SEARCH_LIB"
LIB_DB = "pxrd_library.sqlite"
NO_LP = dict(form="LP_Factor", mono_deg=0.0, slits="fixed")
LIB_MIN_FRAC = 0.05     # a library entry's strongest stick is at least this fraction of the strongest
                        # observed peak (above background), so an entry that does not match still shows


def lp_factor(tth, form="LP_Factor", mono_deg=0.0, slits="fixed"):
    """TOPAS LP_Factor(2θm): (1 + cos²2θm cos²2θ) / (sin²θ cosθ); × sin θ for variable
    slits. form "none" gives 1. NaN where 2θ is NaN."""
    tth = np.asarray(tth, dtype=float)
    if str(form or "").lower() == "none":
        return np.where(np.isfinite(tth), 1.0, np.nan)
    th = np.radians(tth / 2)
    c2m = math.cos(math.radians(float(mono_deg or 0.0))) ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        lp = (1 + c2m * np.cos(2 * th) ** 2) / (np.sin(th) ** 2 * np.cos(th))
        if slits == "variable":
            lp = lp * np.sin(th)
    return lp


def compact_formula(f):
    """'Ca1 Cu1 O10 Si4' -> 'CaCuO10Si4'."""
    return "".join(re.sub(r"(?<=[A-Za-z])1$", "", t) for t in (f or "").split())


def lib_dir_of(st):
    return (st.get("lib_dir") or "").strip() or os.environ.get(LIB_ENV, "")


def lib_specs(st):
    return [s.strip() for s in re.split(r"[\n,]", st.get("lib_ids") or "") if s.strip()]


def is_tick_file(spec):
    return os.path.isfile(spec) or spec.lower().endswith(STICK_EXTS)


def lib_pos_of(st):
    """lib_pos as an int: blank = 1; 0 or below = no highlighted entry."""
    v = fnum(st.get("lib_pos"))
    return 1 if v is None else int(v)


def lib_current(st):
    """The current library entry (number lib_pos, 1-based, wrapping), or None if the list is empty
    or lib_pos is 0 (no highlighted entry: only ticked entries are drawn)."""
    specs, pos = lib_specs(st), lib_pos_of(st)
    return specs[(pos - 1) % len(specs)] if specs and pos >= 1 else None


def lib_shown(libs, st):
    """The library phases drawn: the ticked entries (lib_on) and the current one."""
    on, cur = set(st.get("lib_on") or []), lib_current(st)
    return [lp for lp in libs if lp.spec in on or lp.spec == cur]


def _open_db(lib_dir):
    import pathlib
    import sqlite3
    db = os.path.join(lib_dir, LIB_DB)
    if not lib_dir or not os.path.exists(db):
        raise ValueError(f"no {LIB_DB} in {lib_dir or '(no library folder: --lib-dir or $' + LIB_ENV + ')'}")
    con = sqlite3.connect(pathlib.Path(db).resolve().as_uri() + "?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    return con


def lib_wavelength(lib_dir):
    """The library's simulation wavelength, or None."""
    try:
        con = _open_db(lib_dir)
    except Exception:                       # noqa: BLE001 - no library is fine here
        return None
    try:
        r = con.execute("SELECT wavelength FROM instrument WHERE id = 1").fetchone()
        return float(r[0]) if r and r[0] else None
    finally:
        con.close()


_CATALOG = {}
AMBIENT_KPA = 200.0             # pressures above this are shown with the entry
AMBIENT_K = (250.0, 350.0)      # temperatures outside this are shown with the entry


def conditions_text(temperature=None, pressure=None):
    """' (3.31 GPa)', ' (10 K)', ' (900 K, 2 GPa)' for a non-ambient entry, else ''
    (pressure in kPa as COD gives it, temperature in K)."""
    out = []
    t, p = fnum(temperature), fnum(pressure)
    if t is not None and not AMBIENT_K[0] <= t <= AMBIENT_K[1]:
        out.append(f"{t:g} K")
    if p is not None and p > AMBIENT_KPA:
        out.append(f"{p / 1e6:.3g} GPa" if p >= 1e5 else f"{p / 1e3:.3g} MPa")
    return f" ({', '.join(out)})" if out else ""


def lib_catalog(lib_dir):
    """[(entry_id, formula, sg, name, temperature, pressure)] of the usable library entries,
    cached per database version."""
    db = os.path.join(lib_dir or "", LIB_DB)
    key = (db, os.path.getmtime(db) if os.path.exists(db) else None)
    if key not in _CATALOG:
        con = _open_db(lib_dir)
        try:
            _CATALOG[key] = [tuple(r) for r in con.execute(
                "SELECT entry_id, formula, sg, name, temperature, pressure FROM entries "
                "WHERE status = 'ok' ORDER BY entry_id")]
        finally:
            con.close()
    return _CATALOG[key]


def _composition(f):
    """'ZnO', 'O1 Zn1', 'Al2O3' -> normalised {element: fraction}, or None if f is not a formula."""
    parts = re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", f.replace(" ", ""))
    if not parts or "".join(e + n for e, n in parts) != f.replace(" ", "") or \
            any(e not in ELEMENTS for e, _ in parts):
        return None
    c = {}
    for e, n in parts:
        c[e] = c.get(e, 0.0) + (float(n) if n else 1.0)
    tot = sum(c.values())
    return {e: v / tot for e, v in c.items()}


def search_library(lib_dir, query, limit=50):
    """Library entries matching query:
      'Ca F'   element symbols: contains all of them, other elements allowed (CaF2, Ca5(PO4)3F);
      'Ca-F'   a chemical system: made only of these elements, any of them (Ca, F, CaF2, CaF3);
      'CaF2'   a formula: the same composition;
      else     text in the id, formula, space group or name."""
    q = (query or "").strip()
    if not q:
        return []
    toks, parts = q.split(), [t.strip() for t in q.split("-")]
    system = set(parts) if len(parts) > 1 and all(t in ELEMENTS for t in parts) else None
    els = set(toks) if system is None and all(t in ELEMENTS for t in toks) else None
    comp = _composition(q) if els is None and system is None else None
    out = []
    for eid, formula, sg, name, temp, press in lib_catalog(lib_dir):
        ec = _composition(formula or "") or {}
        if system is not None:
            hit = bool(ec) and set(ec) <= system
        elif els is not None:
            hit = els <= set(ec)
        elif comp is not None:
            hit = set(comp) == set(ec) and all(abs(comp[e] - ec[e]) < 0.01 for e in comp)
        else:
            hit = q.lower() in f"{eid} {compact_formula(formula)} {sg or ''} {name or ''}".lower()
        if hit:
            out.append((eid, f"{eid}  {compact_formula(formula)}  {sg or ''}  {(name or '')[:40]}".strip()
                        + conditions_text(temp, press)))
            if len(out) >= limit:
                break
    return out


class LibPhase:
    """A library pattern, drawn as sticks and/or a tick lane. Never part of Ycalc,
    the background or the pie. Exposes what the drawing code reads from Phase:
    .name .xo .I .d .h .k .l .m .y .wt (positions and heights are set by placed())."""
    lib = True

    def __init__(self, ident, formula, d, hkl, m, i0, lam=None, lp=None, stem=None, source="",
                 temperature=None, pressure=None):
        o = np.argsort(-np.asarray(d, dtype=float))
        self.conditions = conditions_text(temperature, pressure)     # '' at ambient
        self.id = self.name = self.spec = ident        # spec: the lib_ids line (set by Dataset.library)
        self.formula = formula or ""
        self.stem = stem or ident
        self.source = source
        self.d = np.asarray(d, dtype=float)[o]
        self.hkl = [hkl[i] for i in o]                    # "h k l;h k l" (merged labels)
        self.m = np.asarray(m, dtype=int)[o]
        self.i0 = np.asarray(i0, dtype=float)[o]          # I_no_scale_pks
        first = [s.split(";")[0].split() for s in self.hkl]
        self.h, self.k, self.l = (np.array([int(float(f[i])) if len(f) == 3 else 0 for f in first], dtype=int)
                                  for i in range(3))
        self.lam = lam                                    # simulation wavelength, if known
        self.lp = dict(lp or NO_LP)
        self.wt = self.wt_esd = None
        self.xo = np.full(len(self.d), np.nan)
        self.I = np.zeros(len(self.d))
        self.rel = np.zeros(len(self.d))
        self.y = np.zeros(0)

    @property
    def label(self):
        return f"{self.id} {compact_formula(self.formula)}".strip() + self.conditions

    @classmethod
    def from_db(cls, lib_dir, eid):
        """Entry, its peaks rows and the instrument row, from library.sqlite (read-only)."""
        con = _open_db(lib_dir)
        try:
            e = con.execute("SELECT entry_id, formula, stem, source, status, temperature, pressure FROM entries "
                            "WHERE entry_id = ? OR stem = ?", (eid, eid)).fetchone()
            if e is None:
                raise ValueError(f"{eid}: not in the library {lib_dir}")
            if e["status"] != "ok":
                raise ValueError(f"{eid}: library status {e['status']}, no simulated peaks")
            rows = con.execute("SELECT d, hkl, m, i_no_scale_pks FROM peaks WHERE entry_id = ?",
                               (e["entry_id"],)).fetchall()
            ins = con.execute("SELECT wavelength, lp_form, mono_deg, slits FROM instrument WHERE id = 1").fetchone()
        finally:
            con.close()
        if not rows:
            raise ValueError(f"{eid}: no peaks in the library")
        lp = dict(form=ins["lp_form"], mono_deg=ins["mono_deg"], slits=ins["slits"]) if ins else None
        return cls(e["entry_id"], e["formula"], [r["d"] for r in rows], [r["hkl"] for r in rows],
                   [r["m"] for r in rows], [r["i_no_scale_pks"] for r in rows],
                   lam=ins["wavelength"] if ins else None, lp=lp, stem=e["stem"], source=e["source"] or "",
                   temperature=e["temperature"], pressure=e["pressure"])

    @classmethod
    def from_tick_file(cls, path):
        """h k l m d 2Th I rows (Create_hklm_d_Th2_Ip_file layout), with optional '# key value'
        headers: entry_id, formula, wavelength, lp_form, mono_deg, slits, temperature (K),
        pressure (kPa)."""
        meta, rows = {}, []
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                s = line.strip()
                if s.startswith("#"):
                    parts = s[1:].split(None, 1)
                    if len(parts) == 2:
                        meta[parts[0]] = parts[1].strip()
                    continue
                f = s.split()
                if len(f) >= 7:
                    try:
                        rows.append([float(v) for v in f[:7]])
                    except ValueError:
                        continue
        if not rows:
            raise ValueError(f"{path}: no 'h k l m d 2Th I' rows")
        a = np.array(rows)
        lam = fnum(meta.get("wavelength"))
        if lam is None:                                    # from d and 2Th
            ok = (a[:, 4] > 0) & (a[:, 5] > 0) & (a[:, 5] < 180)
            lam = float(np.median(2 * a[ok, 4] * np.sin(np.radians(a[ok, 5]) / 2))) if ok.any() else None
        lp = dict(form=meta.get("lp_form", NO_LP["form"]), mono_deg=fnum(meta.get("mono_deg")) or 0.0,
                  slits=meta.get("slits", "fixed"))
        stem = os.path.splitext(os.path.basename(path))[0]
        hkl = [f"{int(r[0])} {int(r[1])} {int(r[2])}" for r in a]
        return cls(meta.get("entry_id", stem), meta.get("formula", ""), a[:, 4], hkl, a[:, 3], a[:, 6],
                   lam=lam, lp=lp, stem=stem, source=os.path.abspath(path),
                   temperature=meta.get("temperature"), pressure=meta.get("pressure"))

    def placed(self, pat):
        """A copy with positions on pat's x axis and heights I_no_scale_pks × LP at pat's
        wavelength (lab 2θ: Kα1 only). rel = % of the strongest placed stick."""
        q = copy.copy(self)
        q.xo = np.full(len(self.d), np.nan)
        if pat.axis == "2theta" and pat.lam:
            s = pat.lam / (2 * self.d)
            ok = s < 1
            q.xo[ok] = np.degrees(2 * np.arcsin(s[ok]))
            fac = lp_factor(q.xo, **self.lp)
        elif pat.axis == "tof":
            z, a, b = pat.tof
            q.xo = z + a * self.d + b * self.d ** 2
            fac = np.ones(len(self.d))
        else:
            fac = np.full(len(self.d), np.nan)
        inside = np.isfinite(q.xo) & (q.xo >= pat.x[0]) & (q.xo <= pat.x[-1])
        q.I = np.where(inside & np.isfinite(fac), self.i0 * np.nan_to_num(fac), 0.0)
        mx = q.I.max() if q.I.size else 0.0
        q.rel = 100 * q.I / mx if mx > 0 else np.zeros_like(q.I)
        q.y = np.zeros_like(pat.x)
        return q


def link_phase(lp, phases):
    """The refined phase whose phase_name contains the library id (whole word), or None."""
    pat_ = re.compile(rf"(?<![A-Za-z0-9]){re.escape(lp.id)}(?![A-Za-z0-9])", re.I)
    return next((ph for ph in phases if pat_.search(ph.name)), None)


class Dataset:
    """What is plotted: a .riet file, the .inp that writes .riet files (one pattern each), a plain
    observed pattern (.xy/.xye/.raw), or nothing (library sticks only). Library phases are
    loaded on demand by library()."""

    def __init__(self, path=None, wavelength=None, lib_dir=""):
        self.wavelength, self.lib_dir = wavelength, lib_dir
        self._lib_cache, self.lib_errors = {}, []
        self.open(path)

    @property
    def inp(self):
        return self.source if self.kind == "inp" else None

    @property
    def home(self):
        """Folder for settings and exports."""
        return os.path.dirname(self.source) if self.source else os.getcwd()

    @property
    def label(self):
        return os.path.basename(self.source) if self.source else "PXRD library sticks"

    def pattern(self, st):
        return self.patterns[min(int(st.get("pattern") or 0), len(self.patterns) - 1)]

    def open(self, path):
        """Show path (None = library sticks only). On failure the current data are kept."""
        old = dict(self.__dict__)
        self.source, self.kind = (os.path.abspath(path) if path else None), file_kind(path)
        try:
            self.reload()
        except Exception:
            self.__dict__.update(old)
            raise

    def reload(self):
        self.errors = []
        if self.kind == "inp":
            specs = find_outputs(self.source)
            if not specs:
                raise ValueError("no RP_Pattern(...) call found in the .inp "
                                 "(add RP_Pattern in the xdd and RP_Str / RP_Cell / RP_Phase in each phase; "
                                 "the macros are in topasaid_macros.inc)")
            self.patterns = []
            for s in specs:
                try:
                    self.patterns.append(Pattern.from_riet(s["file"], s["name"], s["warnings"]))
                except OSError:
                    self.errors.append(f"missing {s['file']} (run TOPAS?)")
                except ValueError as e:
                    self.errors.append(str(e))
            if not self.patterns:
                raise ValueError("; ".join(self.errors))
        elif self.kind == "fit":
            self.patterns = [Pattern.from_riet(self.source)]
        else:
            lam = self.wavelength or lib_wavelength(self.lib_dir)
            if self.kind == "xy":
                self.patterns = [Pattern.from_xy(self.source, lam)]
                if lam and not self.wavelength:
                    self.patterns[0].warnings.append(f"wavelength {lam:g} Å from the library (give --wavelength)")
            else:
                self.patterns = [Pattern.empty(lam or 1.540596)]
        self.signature = self._signature()

    def _watched(self):
        if self.kind == "inp":
            return [s["file"] for s in find_outputs(self.source)]
        return [self.source] if self.source else []

    @property
    def riet(self):
        """The .riet file shown (for an .inp, that of its first readable pattern), else None."""
        return self.patterns[0].file if self.kind in ("inp", "fit") else None

    def _signature(self):
        sig = []
        for f in self._watched():
            try:
                sig.append((f, os.path.getmtime(f), os.path.getsize(f)))
            except OSError:
                sig.append((f, None, None))
        return sig

    def changed(self):
        """Data files changed since loading (the library is not watched)."""
        try:
            return self._signature() != self.signature
        except OSError:
            return False

    def library(self, st):
        """LibPhase objects for the ids/stick files in st['lib_ids'] (cached; errors in lib_errors)."""
        ldir = lib_dir_of(st) or self.lib_dir
        out, errs = [], []
        for spec in lib_specs(st):
            key = (ldir, spec)
            if key not in self._lib_cache:
                try:
                    self._lib_cache[key] = (LibPhase.from_tick_file(spec) if is_tick_file(spec)
                                            else LibPhase.from_db(ldir, spec))
                except (OSError, ValueError) as e:
                    self._lib_cache[key] = str(e)
                except Exception as e:                      # noqa: BLE001 - bad db etc.
                    self._lib_cache[key] = f"{spec}: {e}"
            v = self._lib_cache[key]
            if isinstance(v, str):
                errs.append(v)
            elif v.name not in [p.name for p in out]:
                v.spec = spec                               # the line in lib_ids it came from
                out.append(v)
        self.lib_errors = errs
        return out


# --------------------------------------------------------------------------
# Figure
# --------------------------------------------------------------------------
ELEMENTS = set("""H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn
Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd
Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf
Es Fm D""".split())
_FTOK = re.compile(r"[A-Z][a-z]?|\d+(?:\.\d+)?|[()\[\]{}·]")


def _formula_html(tok):
    """HTML for one word if it is entirely a chemical formula, else None.
    Digits after an element or closing bracket -> subscript; a '.', '*' or '·'
    before (n)H2O/D2O is a hydrate dot and its coefficient stays full size
    (CuSO4.5H2O -> CuSO<sub>4</sub>·5H<sub>2</sub>O; Mg0.5Fe1.5SiO4 keeps its decimals)."""
    t = re.sub(r"[.*·](\d*)(?=[HD]2O)", r"·\1", tok)
    out, pos, prev, n_el, changed = [], 0, "", 0, t != tok
    while pos < len(t):
        m = _FTOK.match(t, pos)
        if not m:
            return None
        s = m.group()
        if s[0].isalpha():
            if s not in ELEMENTS:
                return None
            n_el += 1
            out.append(s)
        elif s[0].isdigit():
            if prev and (prev[0].isalpha() or prev in ")]}"):
                out.append(f"<sub>{s}</sub>")
                changed = True
            else:
                out.append(s)
        else:
            out.append(s)
        prev, pos = s, m.end()
    return "".join(out) if (n_el and changed) else None


def format_formula(name):
    """Subscript the digits of chemical formulas inside a phase name, leaving other words alone."""
    parts = re.split(r"(\s+|-|,)", name)
    return "".join((_formula_html(p) or p) if p and not p.isspace() else p for p in parts)


def cell_text(ph):
    """'R_-3_c  a 4.7592(1) c 12.9924(5)  V 254.85(1)  R_Bragg 3.21' from an RP_Cell/RP_Str block,
    listing only the lengths and angles that differ; '' for a phase without a cell."""
    i = getattr(ph, "info", {})
    if "a" not in i:
        return ""
    parts = [str(i.get("space_group", ""))]
    shown = []
    for k in ("a", "b", "c", "al", "be", "ga"):
        v = i.get(k)
        if v is None or (k in ("al", "be", "ga") and abs(v - 90) < 1e-6 and not i.get(k + "_esd")):
            continue
        if k in "bc" and any(abs(v - s) < 1e-9 for s in shown):
            continue
        shown.append(v)
        parts.append(f"{k} {fmt_esd(v, i.get(k + '_esd'))}")
    if "volume" in i:
        parts.append(f"V {fmt_esd(i['volume'], i.get('volume_esd'))}")
    if "r_bragg" in i:
        parts.append(f"R_Bragg {i['r_bragg']:.2f}")
    return "  ".join(s for s in parts if s)


def fmt_esd(v, e):
    if v is None:
        return ""
    if not e or e <= 0 or not math.isfinite(e):
        return f"{v:.2f}"
    if e >= abs(v) and v:                 # undetermined (e.g. a phase refined to nothing)
        return f"{v:.4g}(?)"
    dec = -int(math.floor(math.log10(e)))
    if round(e * 10 ** dec) < 2:          # leading digit 1 -> two digits
        dec += 1
    dec = max(dec, 0)
    return f"{v:.{dec}f}({int(round(e * 10 ** dec))})"


def rgba(hexcol, a):
    h = hexcol.lstrip("#")
    return f"rgba({int(h[0:2], 16)},{int(h[2:4], 16)},{int(h[4:6], 16)},{a})"


def to_hex(v, default=None):
    """'#rrggbb', '#rgb' or a colour name ('blue', 'darkgreen', 'tab:orange') -> '#rrggbb'."""
    v = (v or "").strip()
    if re.fullmatch(r"#[0-9a-fA-F]{6}", v):
        return v.lower()
    try:
        from matplotlib.colors import to_hex as _mh
        return _mh(v)
    except (ImportError, ValueError):
        return default


def parse_colors(text):
    out = {}
    for line in (text or "").splitlines():
        if "=" in line:
            k, v = line.rsplit("=", 1)
            h = to_hex(v)
            if h:
                out[k.strip()] = h
    return out


def phase_color_map(ds, st, lib=()):
    """Refined phases first, then library entries (lib), continuing the palette."""
    names = []
    for p in ds.patterns:
        for ph in p.phases:
            if ph.name not in names:
                names.append(ph.name)
    names += [lp.name for lp in lib if lp.name not in names]
    user = parse_colors(st.get("colors", ""))
    return {n: user.get(n, PHASE_COLORS[i % len(PHASE_COLORS)]) for i, n in enumerate(names)}


def colors_text(cmap):
    return "\n".join(f"{n} = {c}" for n, c in cmap.items())


def ssqrt(y):
    y = np.asarray(y, dtype=float)
    return np.sign(y) * np.sqrt(np.abs(y))


def round_nice(v):
    """Round to the nearest 1, 2, 2.5 or 5 x 10^n."""
    if v == 0:
        return 0.0
    e = math.floor(math.log10(abs(v)))
    m = abs(v) / 10 ** e
    best = min((1, 2, 2.5, 5, 10), key=lambda c: abs(c - m))
    return math.copysign(best * 10 ** e, v)


def sqrt_ticks(lo, hi, n=6):
    """Tick values (original units) evenly spread in sqrt space, rounded."""
    vals = np.linspace(lo, hi, n)            # lo, hi are in sqrt space
    raw = np.sign(vals) * vals ** 2
    ticks = sorted({round_nice(v) for v in raw if abs(v) >= 0.02 * max(abs(raw[0]), abs(raw[-1]))}
                   | ({0.0} if lo <= 0 <= hi else set()))
    return [t for t in ticks if lo <= np.sign(t) * math.sqrt(abs(t)) <= hi]


def x_label(pat, unit):
    if unit == "d":
        return "d (Å)"
    if unit == "Q":
        return "Q (Å<sup>−1</sup>)"
    return {"2theta": "2θ (°)", "tof": "TOF (µs)"}.get(pat.axis, "X")


def legend_layout(pos, font, item_px=30):
    base = dict(font=font, bgcolor="rgba(255,255,255,0.85)", borderwidth=0, traceorder="normal",
                tracegroupgap=0, itemsizing="trace", itemwidth=max(30, item_px))
    if pos == "top-left":
        base.update(x=0.01, y=0.99, xanchor="left", yanchor="top")
    elif pos == "outside-right":
        base.update(x=1.01, y=1.0, xanchor="left", yanchor="top")
    elif pos == "bottom":
        base.update(orientation="h", x=0.5, y=-0.12, xanchor="center", yanchor="top")
    else:
        base.update(x=0.99, y=0.99, xanchor="right", yanchor="top")
    return base


def y_to_axis(v, ysc):
    """Counts -> y-axis coordinate (Plotly log-axis ranges are log10). None if not representable."""
    if ysc == "log":
        return math.log10(v) if v > 0 else None
    return float(ssqrt(v)) if ysc == "sqrt" else float(v)


def axis_to_y(v, ysc):
    """y-axis coordinate -> counts (inverse of y_to_axis)."""
    if ysc == "log":
        return 10 ** v
    return math.copysign(v * v, v) if ysc == "sqrt" else v


def stack_order(phases):
    """Bottom-to-top stacking order: largest wt% first (integrated intensity if any phase has no wt%)."""
    if all(p.wt is not None for p in phases):
        return sorted(phases, key=lambda p: -p.wt)
    return sorted(phases, key=lambda p: -p.y.sum())


def segments(x, y0, y1):
    """Vertical segments x[i]: y0[i] -> y1[i] as one None-separated line trace."""
    lx, ly = [], []
    for a, b, c in zip(x, y0, y1):
        lx += [a, a, None]
        ly += [b, c, None]
    return lx, ly


# legend order: observed/calculated/difference block first, then the phases
RANK = {"Observed": 10, "Calculated": 20, "Difference": 30, "Δ/σ": 30, "Cumulative χ²": 40,
        "Background": 50}
PHASE_RANK0 = 100


class FigureBuilder:
    """Builds the Plotly figure for one pattern from a settings dict.

    Every plotted trace has showlegend=False; the legend is made of legend-only
    traces (one per entry in self.legend) so that every phase is listed whether
    drawn or not, and legend symbols have their own size."""

    def __init__(self, ds, st):
        self.st = st
        self.pat = pat = ds.pattern(st)
        self.show = set(st.get("show") or [])
        self.unit = "native" if pat.axis == "other" else st.get("xunit", "native")
        self.ysc = st.get("yscale", "linear")
        self.sub = st.get("bkg_mode") == "subtract"
        self.lw = setting(st, "line_pt") * PT2PX
        self.ms = max(setting(st, "marker_pt") * PT2PX, 1.0)
        self.lib = ([lp.placed(pat) for lp in lib_shown(ds.library(st), st)]
                    if is_on(st.get("lib_show", ["on"])) and lib_specs(st) else [])
        on, by_view = set(st.get("lib_on") or []), pat.has_obs and setting(st, "lib_view_pct") > 0
        for lp in self.lib:
            lp.ticked = lp.spec in on
            lp.browse = by_view and not lp.ticked   # the unticked current entry: scaled to the view
        self.cmap = phase_color_map(ds, st, self.lib)
        self.xl = x_label(pat, self.unit)
        self.hov_x = re.sub("<[^>]+>", "", self.xl)
        ff = st["font_family"]
        self.font = dict(family=ff, size=setting(st, "tick_pt") * PT2PX, color=INK)
        self.tfont = dict(family=ff, size=setting(st, "font_pt") * PT2PX, color=INK)
        self.lfont = dict(family=ff, size=setting(st, "legend_pt") * PT2PX, color=INK)
        self.axw = max(setting(st, "frame_pt") * PT2PX, 0.5)
        self.c_frame = to_hex(st.get("frame_color"), INK)
        self.W = setting(st, "width_mm") * MM2PX
        self.H = setting(st, "height_mm") * MM2PX

        # x range: mouse zoom (stored with the units it was made in), then the X range boxes
        self.X = self.conv(pat.x)
        zoom = st.get("zoom") or {}
        self.zoom = zoom if zoom.get("unit") == self.unit else {}
        auto_x = [float(np.nanmin(self.X)), float(np.nanmax(self.X))]
        if not pat.has_obs:                     # sticks only: span the sticks
            xs = np.concatenate([self.conv_refl(lp)[lp.rel > 0] for lp in self.lib] or [np.zeros(0)])
            xs = xs[np.isfinite(xs)]
            if xs.size:
                pad = 0.03 * ((xs.max() - xs.min()) or 1.0)
                auto_x = [float(xs.min() - pad), float(xs.max() + pad)]
        xr = sorted(self.zoom.get("x") or auto_x)
        for i, key in enumerate(("x_min", "x_max")):
            v = fnum(st.get(key))
            if v is not None:
                xr[i] = v
        self.xr = sorted(xr)
        self.vis = (self.X >= self.xr[0]) & (self.X <= self.xr[1])

        sel = st.get("phases")
        self.phases = [p for p in pat.phases if sel is None or p.name in sel]

        # magnification by mag_f above native x = mag_x
        self.mag_x, self.mag_f = fnum(st.get("mag_x")), fnum(st.get("mag_f")) or 1.0
        self.mag_on = self.mag_x is not None and self.mag_f != 1.0
        self.mf = self.mag_at(pat.x)
        off = pat.bkg if self.sub else 0.0
        self.base = (np.zeros_like(pat.x) if self.sub else pat.bkg) * self.mf   # baseline of phases/sticks
        self.yobs = (pat.yobs - off) * self.mf if pat.has_obs else None
        self.ycalc = (pat.ycalc - off) * self.mf if pat.has_calc else None
        self._lib_scales()

        self.main_y = []        # visible, transformed values that set the automatic y range
        self.obs_y = None       # visible, transformed Yobs
        self.legend = []        # legend entries (see add_legend)
        self.drawn = {}         # phase name -> colour, for phases with something drawn
        self.shapes = [dict(type="rect", xref="paper", yref="paper", x0=0, x1=1, y0=0, y1=1,
                            line=dict(color=self.c_frame, width=self.axw),
                            fillcolor="rgba(0,0,0,0)", layer="above")]
        self.annotations = []

    # --- helpers -------------------------------------------------------------
    def _peak_top(self, y, xo):
        """Highest point of profile y within ±3 data points of each position xo."""
        j = np.searchsorted(self.pat.x, xo)
        return np.array([y[max(k - 3, 0):k + 4].max() for k in j]) if len(j) else np.zeros(0)

    def _peak_max(self, ph):
        """Strongest calculated peak of refined phase ph (peak tops at its reflections inside
        the pattern), or None. Used by stick_mode "intensity" and by linked library phases."""
        pat = self.pat
        ia = np.where((ph.xo >= pat.x[0]) & (ph.xo <= pat.x[-1]) & np.isfinite(ph.xo))[0]
        return float(self._peak_top(ph.y, ph.xo[ia]).max()) if len(ia) else None

    def _lib_scales(self):
        """One scale per library phase over the whole pattern (zooming does not rescale):
        linked refined phase -> its strongest calculated peak; observed data -> observed height
        above background at the phase's own strongest stick, but at least LIB_MIN_FRAC of the
        strongest observed peak (an entry that does not match still shows); no data ->
        strongest = 100. A ticked entry's scale is then multiplied by its lib_scale factor.
        (The unticked current entry is drawn by _browse_sticks, scaled to the view.)"""
        pat = self.pat
        factors = self.st.get("lib_scale") or {}
        for lp in self.lib:
            lp.linked = link_phase(lp, pat.phases) if pat.has_calc else None
            lp.scale = None
            pm = self._peak_max(lp.linked) if lp.linked is not None else None
            if pm is not None and lp.I.max() > 0:
                lp.scale = pm / lp.I.max()
            elif pat.has_obs and lp.I.max() > 0:
                j = int(np.argmax(lp.I))
                net = self._peak_top(pat.yobs - pat.bkg, lp.xo[j:j + 1])
                h = float(net[0]) if net.size else 0.0
                lp.scale = max(h, LIB_MIN_FRAC * max(float(np.max(pat.yobs - pat.bkg)), 1.0)) / lp.I[j]
            elif lp.I.max() > 0:
                lp.scale = 100.0 / lp.I.max()
            f = fnum(factors.get(lp.spec)) if isinstance(factors, dict) else None
            if lp.scale is not None and lp.ticked and f is not None and f > 0:
                lp.scale *= f

    def conv(self, x):
        """Native x -> the x units shown."""
        if self.unit == "d":
            return self.pat.x_to_d(x)
        if self.unit == "Q":
            return 2 * np.pi / self.pat.x_to_d(x)
        return np.asarray(x, dtype=float)

    def conv_refl(self, ph):
        """Reflection positions in the x units shown."""
        return {"d": ph.d, "Q": 2 * np.pi / ph.d}.get(self.unit, ph.xo)

    def T(self, y):
        """Counts -> plotted y (signed sqrt, or NaN for y <= 0 on a log axis)."""
        y = np.asarray(y, dtype=float)
        if self.ysc == "sqrt":
            return ssqrt(y)
        if self.ysc == "log":
            return np.where(y > 0, y, np.nan)
        return y

    def mag_at(self, x):
        """Magnification factor at native x."""
        x = np.asarray(x, dtype=float)
        return np.where(x > self.mag_x, self.mag_f, 1.0) if self.mag_on else np.ones_like(x)

    def pname(self, ph):
        """Display name: phase_name, or 'id formula' for a library entry; formulas subscripted."""
        name = ph.label if getattr(ph, "lib", False) else ph.name
        return format_formula(name) if "subs" in self.show else name

    @property
    def lib_drawn(self):
        """Library phases that have sticks in the pattern range."""
        return [lp for lp in self.lib if lp.scale is not None]

    @property
    def lib_mode(self):
        """How library phases are drawn: sticks (main panel), lanes (hkl tick lanes) or both."""
        m = self.st.get("lib_mode")
        return m if m in ("sticks", "lanes", "both") else DEFAULTS["lib_mode"]

    @property
    def lib_dash(self):
        """Plotly dash of the library sticks, lanes and legend lines (None = solid)."""
        return "dash" if self.st.get("lib_dash") == "dash" else None

    def lib_idx(self, lp, xs):
        """Indices of lp's sticks to draw: above lib_min_rel and inside the x range shown."""
        return np.where((lp.rel > 0) & (lp.rel >= setting(self.st, "lib_min_rel")) & np.isfinite(xs)
                        & (xs >= self.xr[0]) & (xs <= self.xr[1]))[0]

    def _lane(self, ph, idx, xs, lane, row, width, dash=None):
        """Reflection ticks of ph in tick lane number lane (0 = bottom)."""
        y0, y1 = np.full(len(idx), lane + 0.15), np.full(len(idx), lane + 0.85)
        self._refl_marks(ph, idx, xs[idx], y0, y1, width, row, hover_y=(y0 + y1) / 2, dash=dash)

    def plabel(self, ph):
        return self.pname(ph) if ph.wt is None else f"{self.pname(ph)}  {fmt_esd(ph.wt, ph.wt_esd)} wt%"

    def hover(self, label, value):
        return f"{label}<br>{self.hov_x} %{{x:.4f}}<br>{value}<extra></extra>"

    def add(self, row=1, **kw):
        """Add a plotted (non-legend) scatter trace."""
        self.fig.add_trace(go.Scatter(showlegend=False, **kw), row=row, col=1)

    def add_legend(self, name, rank, group=None, color=None, dash=None, marker=None):
        """Legend entry; color None = listed with no symbol. group links it to plotted traces."""
        self.legend.append(dict(name=name, rank=rank, group=group or name,
                                color=color, dash=dash, marker=marker))

    # --- build ---------------------------------------------------------------
    def build(self):
        self._rows()
        self._contributions()
        self._sticks()
        self._obs_calc_bkg()
        self._ticks()
        self._difference()
        self._legend()
        self._axes()
        self._pie()
        self._layout()
        return self.fig

    def _rows(self):
        single = self.st.get("tick_layout") == "single"
        n_ref = (1 if single else len(self.phases)) if ("ticks" in self.show and self.phases) else 0
        n_lib = ((1 if single else len(self.lib_drawn))
                 if self.lib_drawn and self.lib_mode in ("lanes", "both") else 0)   # below the refined lanes
        n = n_ref + n_lib
        self.ref_lanes, self.lib_lanes = n_ref, n_lib
        rows = (["main"] + (["ticks"] if n else [])
                + (["diff"] if "diff" in self.show and self.pat.has_calc else []))
        lane_h = (0.06 if single else 0.045) * setting(self.st, "tick_h")
        heights = {"main": 1.0, "ticks": lane_h * n, "diff": 0.22 * setting(self.st, "diff_h")}
        hs = [heights[r] for r in rows]
        self.fig = make_subplots(rows=len(rows), cols=1, shared_xaxes=True, vertical_spacing=0.0,
                                 row_heights=[h / sum(hs) for h in hs])
        self.rows, self.R = rows, {r: i + 1 for i, r in enumerate(rows)}
        self.single, self.tick_lanes = single, n

    def _contributions(self):
        mode = self.st.get("phase_mode", "none")
        if not self.phases or mode not in ("lines", "shaded", "fill", "stacked", "stacked_fill"):
            return
        X, alpha = self.X, setting(self.st, "fill_alpha")
        if mode in ("stacked", "stacked_fill"):
            cum = self.base.copy()
            self.add(x=X, y=self.T(cum), mode="lines", line=dict(width=0), hoverinfo="skip")
            for ph in stack_order(self.phases):
                col = self.cmap[ph.name]
                cum = cum + ph.y * self.mf
                self.add(x=X, y=self.T(cum), mode="lines", legendgroup=ph.name,
                         line=dict(color=col, width=0 if mode == "stacked_fill" else self.lw * 0.7),
                         fill="tonexty", fillcolor=rgba(col, max(alpha, 0.55)), customdata=ph.y,
                         hovertemplate=self.hover(ph.name, "I %{customdata:.4g}"))
                self.drawn[ph.name] = col
            self.main_y.append(self.T(cum)[self.vis])
            return
        shade = mode != "lines"
        for ph in self.phases:
            col = self.cmap[ph.name]
            top = self.base + ph.y * self.mf
            if shade:                       # fill from the baseline, not from the previous trace
                self.add(x=X, y=self.T(self.base), mode="lines", line=dict(width=0),
                         hoverinfo="skip", legendgroup=ph.name)
            self.add(x=X, y=self.T(top), mode="lines", legendgroup=ph.name,
                     line=dict(color=col, width=0 if mode == "fill" else self.lw),
                     fill="tonexty" if shade else None, fillcolor=rgba(col, alpha) if shade else None,
                     customdata=ph.y, hovertemplate=self.hover(ph.name, "I %{customdata:.4g}"))
            self.drawn[ph.name] = col
            # with the background subtracted, ignore the zero tails when autoscaling
            keep = (ph.y > 1e-9 * max(ph.y.max(), 1e-30)) | (not self.sub)
            self.main_y.append(self.T(top)[self.vis & keep])

    def refl_text(self, ph, idx):
        xname = "2θ" if self.pat.axis == "2theta" else "TOF"
        if getattr(ph, "lib", False):
            return [f"{self.pname(ph)} (PXRD library)<br>({') ('.join(ph.hkl[j].split(';'))})  M={ph.m[j]}"
                    f"<br>d = {ph.d[j]:.4f} Å<br>{xname} = {ph.xo[j]:.4f}<br>I = {ph.rel[j]:.1f}%" for j in idx]
        return [f"{self.pname(ph)}<br>({ph.h[j]} {ph.k[j]} {ph.l[j]})  m={ph.m[j]}<br>d = {ph.d[j]:.4f} Å"
                f"<br>{xname} = {ph.xo[j]:.4f}<br>I = {ph.I[j]:.4g}" for j in idx]

    def _refl_marks(self, ph, idx, x, y0, y1, width, row, hover_y, dash=None):
        """Vertical marks for reflections idx of ph, plus invisible markers carrying the hkl hover."""
        col = self.cmap[ph.name]
        lx, ly = segments(x, y0, y1)
        self.add(row=row, x=lx, y=ly, mode="lines", line=dict(color=col, width=width, dash=dash),
                 legendgroup=ph.name, hoverinfo="skip")
        self.add(row=row, x=x, y=hover_y, mode="markers", legendgroup=ph.name,
                 marker=dict(color=col, size=max(self.ms * 2, 6), opacity=0.0),
                 text=self.refl_text(ph, idx), hovertemplate="%{text}<extra></extra>")
        self.drawn[ph.name] = col

    def _sticks(self):
        """A line per reflection from the baseline up.

        stick_mode "peak": to the top of the phase's own calculated profile near Xo (what the
        eye sees; overlapping reflections share one height). "intensity": proportional to
        I_after_scale_pks (integrated intensity), scaled so the phase's strongest stick equals
        its strongest calculated peak; each reflection keeps its own value."""
        pat, w = self.pat, max(setting(self.st, "stick_pt") * PT2PX, 0.3)
        by_I = self.st.get("stick_mode") == "intensity"
        for ph in (self.phases if "sticks" in self.show else []):
            xs = self.conv_refl(ph)
            in_pat = (ph.xo >= pat.x[0]) & (ph.xo <= pat.x[-1]) & np.isfinite(ph.xo)
            ok = in_pat & (xs >= self.xr[0]) & (xs <= self.xr[1]) & np.isfinite(xs)
            if by_I:
                # scale from the whole pattern, not the view, so zooming doesn't rescale
                peak_max = self._peak_max(ph)
                if peak_max is None:
                    continue
                i_max = ph.I[in_pat].max()
                if not i_max > 0:
                    continue
                idx = np.where(ok & (ph.I > 1e-4 * i_max))[0]
                top = ph.I[idx] * (peak_max / i_max)
            else:
                idx = np.where(ok)[0]
                top = self._peak_top(ph.y, ph.xo[idx])     # peak top within ±3 points
                keep = top > 1e-4 * (ph.y.max() or 1.0)
                idx, top = idx[keep], top[keep]
            top = top * self.mag_at(ph.xo[idx])
            b = np.interp(ph.xo[idx], pat.x, self.base)
            y0, y1 = self.T(b), self.T(b + top)
            self._refl_marks(ph, idx, xs[idx], y0, y1, w, 1, hover_y=y1)
            self.main_y.append(y1[np.isfinite(y1)])
        for lp in self.lib_drawn if self.lib_mode in ("sticks", "both") else []:   # fixed scale
            if lp.browse:
                continue                                 # drawn by _browse_sticks once the view is known
            xs = self.conv_refl(lp)
            idx = self.lib_idx(lp, xs)
            top = lp.I[idx] * lp.scale * self.mag_at(lp.xo[idx])
            b = np.interp(lp.xo[idx], pat.x, self.base)
            y0, y1 = self.T(b), self.T(b + top)
            self._refl_marks(lp, idx, xs[idx], y0, y1, w, 1, hover_y=y1, dash=self.lib_dash)
            self.main_y.append(y1[np.isfinite(y1)])

    def _browse_sticks(self, yr):
        """The unticked current library entry: its strongest stick in view reaches lib_view_pct %
        of the way from the baseline to the top of the view yr (axis units), so it is visible
        whatever it matches; it rescales with the zoom."""
        if self.lib_mode not in ("sticks", "both"):
            return
        pat, frac = self.pat, setting(self.st, "lib_view_pct") / 100.0
        w = max(setting(self.st, "stick_pt") * PT2PX, 0.3)
        for lp in self.lib_drawn:
            if not lp.browse:
                continue
            xs = self.conv_refl(lp)
            idx = self.lib_idx(lp, xs)
            if not len(idx):
                continue
            mag = self.mag_at(lp.xo[idx])
            b = np.interp(lp.xo[idx], pat.x, self.base)
            j = int(np.argmax(lp.I[idx] * mag))
            tb = y_to_axis(float(b[j]), self.ysc)
            tb = yr[0] if tb is None or tb < yr[0] else tb
            target = axis_to_y(tb + frac * (yr[1] - tb), self.ysc)
            peak = lp.I[idx][j] * mag[j]
            if target > b[j] and peak > 0:
                lp.scale = (target - b[j]) / peak
            top = lp.I[idx] * lp.scale * mag
            y0, y1 = self.T(b), self.T(b + top)
            self._refl_marks(lp, idx, xs[idx], y0, y1, w, 1, hover_y=y1, dash=self.lib_dash)

    def _obs_calc_bkg(self):
        st, pat, X = self.st, self.pat, self.X
        listed = "legend_ocd" in self.show
        if not pat.has_obs:                         # sticks only
            return
        if "bkg" in self.show and not self.sub:
            c = to_hex(st.get("bkg_color"), BKG_COLOR)
            self.add(x=X, y=self.T(pat.bkg * self.mf), mode="lines", legendgroup="Background",
                     line=dict(color=c, width=self.lw, dash="dash"), customdata=pat.bkg,
                     hovertemplate=self.hover("Background", "%{customdata:.4g}"))
            if listed:
                self.add_legend("Background", RANK["Background"], color=c, dash="dash")
        om = st.get("obs_mode", "line")
        if om != "off":
            c = to_hex(st.get("obs_color"), OBS_COLOR)
            if om in ("points", "crosses"):
                kw = dict(mode="markers", marker=dict(
                    color=c, size=self.ms * 2, symbol="circle-open" if om == "points" else "x-thin-open",
                    line=dict(color=c, width=max(self.lw * (0.5 if om == "points" else 0.7), 0.4))))
            else:
                kw = dict(mode="lines", line=dict(color=c, width=self.lw))
            self.add(x=X, y=self.T(self.yobs), legendgroup="Observed", customdata=pat.yobs,
                     hovertemplate=self.hover("Yobs", "%{customdata:.4g}"), **kw)
            self.obs_y = self.T(self.yobs)[self.vis]
            self.main_y.append(self.obs_y)
            if listed:
                self.add_legend("Observed", RANK["Observed"], color=c, marker=kw.get("marker"))
        if "calc" in self.show and pat.has_calc:
            c = to_hex(st.get("calc_color"), CALC_COLOR)
            self.add(x=X, y=self.T(self.ycalc), mode="lines", legendgroup="Calculated",
                     line=dict(color=c, width=self.lw), customdata=pat.ycalc,
                     hovertemplate=self.hover("Ycalc", "%{customdata:.4g}"))
            self.main_y.append(self.T(self.ycalc)[self.vis])
            if listed:
                self.add_legend("Calculated", RANK["Calculated"], color=c)

    def _ticks(self):
        if not self.tick_lanes:
            return
        r, n = self.R["ticks"], self.tick_lanes
        w = max(setting(self.st, "tickline_pt") * PT2PX, 0.3)
        for i, ph in enumerate(self.phases if self.ref_lanes else []):
            xs = self.conv_refl(ph)
            idx = np.where((xs >= self.xr[0]) & (xs <= self.xr[1]) & np.isfinite(xs))[0]
            self._lane(ph, idx, xs, n - 1 if self.single else n - 1 - i, r, w)   # first phase on top
        for i, lp in enumerate(self.lib_drawn if self.lib_lanes else []):   # below the refined lanes
            xs = self.conv_refl(lp)
            lane = 0 if self.lib_lanes == 1 else self.lib_lanes - 1 - i      # one lane: all entries in it
            self._lane(lp, self.lib_idx(lp, xs), xs, lane, r, w, dash=self.lib_dash)
        self.fig.update_yaxes(range=[0, n], row=r, col=1)

    def _difference(self):
        if "diff" not in self.R:
            return
        st, pat, X = self.st, self.pat, self.X
        listed = "legend_ocd" in self.show
        rd = self.R["diff"]
        raw = pat.yobs - pat.ycalc
        sigma = st.get("diff_mode") == "sigma"
        if sigma:                                   # weighting = 1/sigma^2
            dy, name, hov = raw * np.sqrt(np.maximum(pat.w, 0.0)), "Δ/σ", "(Yobs−Ycalc)/σ"
        else:
            dy, name, hov = raw * self.mf, "Difference", "Yobs−Ycalc"
        c = to_hex(st.get("diff_color"), DIFF_COLOR)
        self.add(row=rd, x=X, y=dy, mode="lines", legendgroup=name, line=dict(color=c, width=self.lw),
                 customdata=raw, hovertemplate=self.hover(hov, "%{y:.4g}"))
        if listed:
            self.add_legend(name, RANK[name], color=c)
        dv = dy[self.vis]
        lo, hi = (float(np.nanmin(dv)), float(np.nanmax(dv))) if dv.size else (-1.0, 1.0)
        if sigma:
            lo, hi = min(lo, -3.5), max(hi, 3.5)
        pad = 0.04 * ((hi - lo) or 1.0)             # tight to the curve, so it sits just under the ticks
        drange = [lo - pad, hi + pad]
        self.fig.update_yaxes(range=drange, row=rd, col=1)
        if sigma:
            self.fig.update_yaxes(row=rd, col=1, showticklabels=True, tickvals=[-3, 0, 3], ticks="outside",
                                  tickfont=self.font, tickwidth=self.axw, tickcolor=self.c_frame,
                                  title=dict(text="Δ/σ", font=self.font))
            for v in (-3, 3):
                self.shapes.append(dict(type="line", xref="x", yref=f"y{rd}", x0=self.xr[0], x1=self.xr[1],
                                        y0=v, y1=v, line=dict(color="#9c9c9c", width=max(self.lw * 0.6, 0.5),
                                                              dash="dot")))
        if "cumchi2" in self.show:                  # running sum of w*(Yobs-Ycalc)^2, scaled to the panel
            cum = np.cumsum(np.maximum(pat.w, 0.0) * raw ** 2)
            tot = cum[-1] if cum.size and cum[-1] > 0 else 1.0
            self.add(row=rd, x=X, y=drange[0] + (drange[1] - drange[0]) * 0.96 * cum / tot, mode="lines",
                     legendgroup="Cumulative χ²", line=dict(color=INK, width=max(self.lw * 0.9, 0.6)),
                     customdata=100 * cum / tot,
                     hovertemplate=self.hover("cumulative χ²", "%{customdata:.1f}% of total"))
            if listed:
                self.add_legend("Cumulative χ²", RANK["Cumulative χ²"], color=INK)

    def _legend(self):
        """Phase entries (all phases of the pattern), then one legend-only trace per entry."""
        phases = self.pat.phases
        if self.st.get("phase_mode") in ("stacked", "stacked_fill"):
            phases = stack_order(phases)[::-1]         # top of the stack listed first
        for i, ph in enumerate(phases):
            self.add_legend(self.plabel(ph), PHASE_RANK0 + i, group=ph.name, color=self.drawn.get(ph.name))
        for i, lp in enumerate(self.lib):           # library entries after the refined phases
            lab = self.pname(lp) + (" (not in range)" if lp.scale is None else "")
            self.add_legend(lab, PHASE_RANK0 + 500 + i, group=lp.name, color=self.drawn.get(lp.name),
                            dash=self.lib_dash)
        w = max(setting(self.st, "legend_line_pt") * PT2PX, 0.5)
        for e in self.legend:
            if e["marker"]:
                kw = dict(mode="markers", marker=e["marker"])
            else:
                kw = dict(mode="lines", line=dict(color=e["color"] or "rgba(0,0,0,0)",
                                                  width=w if e["color"] else 0, dash=e["dash"]))
            self.fig.add_trace(go.Scatter(x=[None], y=[None], name=e["name"], legendgroup=e["group"],
                                          legendrank=e["rank"], showlegend=True, hoverinfo="skip", **kw),
                               row=1, col=1)

    def _y_range(self):
        """Main-panel y range in axis coordinates."""
        st, ysc = self.st, self.ysc
        obs_max = is_on(st.get("auto_y"))
        if obs_max and self.obs_y is not None and np.isfinite(self.obs_y).any():
            yv = self.obs_y[np.isfinite(self.obs_y)]          # scale to Yobs in view
            if ysc == "linear" and not self.sub:
                yv = np.append(yv, 0.0)
        else:
            yv = np.concatenate([v[np.isfinite(v)] for v in self.main_y]) if self.main_y else np.zeros(1)
        if ysc == "log":
            pos = yv[yv > 0]
            lo, hi = (math.log10(pos.min()), math.log10(pos.max())) if pos.size else (0.0, 1.0)
            yr = [lo - 0.05 * (hi - lo), hi + 0.08 * (hi - lo)]
        else:
            lo, hi = (float(yv.min()), float(yv.max())) if yv.size else (0.0, 1.0)
            if not self.sub:
                lo = min(lo, 0.0)
            if not hi > lo:
                hi = lo + 1.0
            yr = [lo - 0.03 * (hi - lo), hi + 0.06 * (hi - lo)]
        if self.zoom.get("y") and not obs_max:
            yr = list(self.zoom["y"])
        # Y range boxes (counts) override; on lin/sqrt the automatic end is re-padded to the new span
        tmin, tmax = (y_to_axis(v, ysc) if v is not None else None
                      for v in (fnum(st.get("y_min")), fnum(st.get("y_max"))))
        if tmin is None and tmax is None:
            return yr
        if ysc == "log":
            return [yr[0] if tmin is None else tmin, yr[1] if tmax is None else tmax]
        lo = lo if tmin is None else tmin
        hi = hi if tmax is None else tmax
        span = (hi - lo) or 1.0
        return [lo - 0.03 * span if tmin is None else tmin, hi + 0.06 * span if tmax is None else tmax]

    def _axes(self):
        st, ysc, fig = self.st, self.ysc, self.fig
        yr = self._y_range()
        self._browse_sticks(yr)
        unit = "counts" if self.pat.has_obs else "% of strongest"
        ylab = st.get("ylabel") or (f"Intensity ({unit}" + (", √ scale)" if ysc == "sqrt" else ")"))
        ykw = dict(title=dict(text=ylab, font=self.tfont), ticks="outside", showline=False,
                   tickfont=self.font, range=yr, showgrid=False, zeroline=False,
                   tickwidth=self.axw, tickcolor=self.c_frame)
        if ysc == "log":
            ykw.update(type="log", exponentformat="power")
        elif ysc == "sqrt":
            tv = sqrt_ticks(yr[0], yr[1])
            ykw.update(tickvals=[y_to_axis(t, ysc) for t in tv], ticktext=[f"{t:g}" for t in tv])
        fig.update_yaxes(row=1, col=1, **ykw)
        for name in self.rows[1:]:
            if not (name == "diff" and st.get("diff_mode") == "sigma"):   # Δ/σ keeps its labels
                fig.update_yaxes(row=self.R[name], col=1, showticklabels=False, ticks="", title=None)
            fig.update_yaxes(row=self.R[name], col=1, showline=False, showgrid=False, zeroline=False)
        n = len(self.rows)
        for i in range(1, n + 1):
            fig.update_xaxes(row=i, col=1, showline=False, showgrid=False, zeroline=False, range=self.xr,
                             ticks="outside" if i == n else "", tickfont=self.font, tickwidth=self.axw,
                             tickcolor=self.c_frame)
        fig.update_xaxes(row=n, col=1, title=dict(text=st.get("xlabel") or self.xl, font=self.tfont))
        if self.mag_on:                                   # dotted break line and "×N" label
            xb = float(self.conv(np.array([self.mag_x]))[0])
            if self.xr[0] < xb < self.xr[1]:
                self.shapes.append(dict(type="line", xref="x", yref="paper", x0=xb, x1=xb, y0=0, y1=1,
                                        line=dict(color=INK, width=max(self.lw * 1.2, 1.5), dash="dot")))
                right = self.unit in ("native", "Q")       # side that is magnified
                self.annotations.append(dict(
                    xref="x", yref="paper", x=xb, y=0.88 if "stats" in self.show else 0.97, showarrow=False,
                    xanchor="left" if right else "right", xshift=4 if right else -4,
                    text=f"×{self.mag_f:g}", font=self.tfont))
        pat = self.pat
        if "stats" in self.show and pat.rwp is not None:
            s = f"R<sub>wp</sub> = {pat.rwp:.2f}%" + (f",  GoF = {pat.gof:.2f}" if pat.gof is not None else "")
            self.annotations.append(dict(xref="paper", yref="paper", x=0.01, y=0.99, xanchor="left",
                                         yanchor="top", showarrow=False, text=s, font=self.lfont, align="left"))
        if pat.axis == "2theta" and pat.lam:        # library simulated at another wavelength
            far = sorted({f"{lp.lam:.4f}" for lp in self.lib if lp.lam and abs(lp.lam / pat.lam - 1) > 0.01})
            if far:
                self.annotations.append(dict(
                    xref="paper", yref="paper", x=0.01, y=0.92 if "stats" in self.show else 0.99,
                    xanchor="left", yanchor="top", showarrow=False, align="left",
                    font=dict(self.lfont, size=self.lfont["size"] * 0.85),
                    text=f"PXRD library simulated at λ = {', '.join(far)} Å, plotted at {pat.lam:.4f} Å: "
                         "intensities approximate"))
        if st.get("title"):
            self.annotations.append(dict(xref="paper", yref="paper", x=0.5, y=1.0, yanchor="bottom",
                                         xanchor="center", showarrow=False, text=st["title"],
                                         font=dict(self.tfont, size=self.tfont["size"] * 1.15), yshift=4))

    def _pie(self):
        """wt% pie of every phase of the pattern (independent of the phase selection)."""
        wt_ph = [p for p in self.pat.phases if p.wt is not None]
        if "pie" not in self.show or not wt_ph:
            return
        st, W, H = self.st, self.W, self.H
        main_dom = self.fig.layout.yaxis.domain
        s = setting(st, "pie_size")
        pos = st.get("pie_pos", "auto")
        leg = st.get("legend_pos", "top-right")
        leg_frac = 0.0
        if pos == "auto":                                 # under the legend, on its side
            if "legend" in self.show and leg in ("top-right", "top-left"):
                row_h = max(self.lfont["size"] * 1.47, 18.0)      # Plotly legend rows are >= ~18 px
                leg_frac = (len(self.legend) * row_h + 12) / (H - 70)   # H - 70: rough plot-area height
                pos = "below-" + leg.split("-")[1]
            else:
                pos = "top-right"
        side = "right" if pos.endswith("right") else "left"
        if pos.startswith("below"):
            top = 0.99 - leg_frac - 0.02
        elif pos.startswith("top"):
            top = main_dom[1] - 0.02
        else:                                             # mid-
            top = main_dom[0] + (main_dom[1] - main_dom[0]) * 0.40 + s * W / H / 2
        sh = min(s * W / H, top - main_dom[0] - 0.03)
        if pos.startswith("below") and sh < 0.6 * s * W / H:   # no room under the legend: other corner
            side = "left" if side == "right" else "right"
            top = main_dom[1] - 0.02 - (0.06 if ("stats" in self.show and side == "left") else 0.0)
            sh = min(s * W / H, top - main_dom[0] - 0.03)
        sh = max(sh, 0.05)
        sw = sh * H / W
        x0 = 0.98 - sw if side == "right" else 0.02
        tot = sum(p.wt for p in wt_ph)
        cols = [self.cmap[p.name] for p in wt_ph]
        self.fig.add_trace(go.Pie(
            values=[p.wt for p in wt_ph], labels=[self.pname(p) for p in wt_ph], sort=False,
            direction="clockwise", marker=dict(colors=cols, line=dict(color="#ffffff", width=1.5)),
            text=[f"{p.wt:.1f}%" if p.wt / tot >= 0.08 else "" for p in wt_ph],
            textinfo="text", textposition="inside", insidetextorientation="horizontal",
            insidetextfont=dict(family=st["font_family"], size=self.lfont["size"],
                                color=["#0b0b0b" if c in DARK_TEXT_ON else "#ffffff" for c in cols]),
            customdata=[fmt_esd(p.wt, p.wt_esd) for p in wt_ph],
            hovertemplate="%{label}<br>%{customdata} wt%<extra></extra>",
            showlegend=False, domain=dict(x=[x0, x0 + sw], y=[max(top - sh, 0), top])))

    def _layout(self):
        st = self.st
        self.fig.update_layout(
            template="simple_white", width=self.W, height=self.H, font=self.font,
            showlegend="legend" in self.show,
            legend=legend_layout(st.get("legend_pos", "top-right"), self.lfont,
                                 setting(st, "legend_len_pt") * PT2PX),
            margin=dict(l=10, r=10, t=10 + (self.tfont["size"] * 1.8 if st.get("title") else 0), b=10),
            hovermode="closest", shapes=self.shapes, annotations=self.annotations,
            plot_bgcolor="#ffffff", paper_bgcolor="#ffffff",
        )
        self.fig.update_xaxes(automargin=True)
        self.fig.update_yaxes(automargin=True)


def build_figure(ds, st):
    return FigureBuilder(ds, st).build()


# --------------------------------------------------------------------------
# Export
# --------------------------------------------------------------------------
IMG_FORMATS = ("png", "jpg", "jpeg", "webp", "svg")


def find_browser():
    """Chromium-family browser for headless rendering: $BROWSER_PATH, Chrome, Edge, Chromium."""
    import shutil
    env = os.environ.get("BROWSER_PATH")
    if env and os.path.exists(env):
        return env
    cands = []
    roots = [r for r in (os.environ.get("LOCALAPPDATA"), os.environ.get("PROGRAMFILES"),
                         os.environ.get("PROGRAMFILES(X86)")) if r]
    for rel in (r"Google\Chrome\Application\chrome.exe", r"Chromium\Application\chrome.exe",
                r"Microsoft\Edge\Application\msedge.exe"):      # Chrome preferred, Edge last
        cands += [os.path.join(root, rel) for root in roots]
    cands += ["/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
              "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge"]
    for c in cands:
        if os.path.exists(c):
            return c
    for n in ("google-chrome", "chromium", "chromium-browser", "microsoft-edge", "chrome", "msedge"):
        w = shutil.which(n)
        if w:
            return w
    return None


def _figure_page(fig, extra_js=""):
    W, H = fig.layout.width, fig.layout.height
    html = fig.to_html(full_html=True, include_plotlyjs=True, div_id="rpfig",
                       config={"staticPlot": True}, post_script=extra_js or None)
    css = (f"<style>@page {{ size: {W / 96:.4f}in {H / 96:.4f}in; margin: 0 }}"
           " html,body { margin:0; padding:0; overflow:hidden; background:#fff }</style>")
    return html.replace("<head>", "<head>" + css, 1)


def _run_browser(args, html, timeout=180):
    import subprocess
    import tempfile
    exe = find_browser()
    if not exe:
        raise RuntimeError("no Chrome/Edge/Chromium found (set BROWSER_PATH)")
    tmp = tempfile.mkdtemp(prefix="rplot_")
    page = os.path.join(tmp, "fig.html")
    with open(page, "w", encoding="utf-8") as fh:
        fh.write(html)
    cmd = [exe, "--headless", "--disable-gpu", "--no-first-run", "--disable-extensions",
           f"--user-data-dir={os.path.join(tmp, 'profile')}", "--virtual-time-budget=15000",
           *args, "file:///" + page.replace("\\", "/")]
    r = subprocess.run(cmd, capture_output=True, timeout=timeout)
    return r


def browser_export(fig, path, fmt, scale):
    """Render with a headless Chromium browser: PDF via print-to-pdf (vector);
    PNG/JPG/WEBP/SVG via Plotly.toImage inside the page, read back with --dump-dom."""
    if fmt == "pdf":
        r = _run_browser([f"--print-to-pdf={os.path.abspath(path)}", "--no-pdf-header-footer"],
                         _figure_page(fig))
        if not os.path.exists(path):
            raise RuntimeError(r.stderr.decode(errors="replace")[-300:])
        return
    js = ("Plotly.toImage(document.getElementById('rpfig'), {format: '%s', width: %d, height: %d, "
          "scale: %g}).then(function(u){var p=document.createElement('pre');p.id='rp_out';"
          "p.textContent=u;document.body.appendChild(p);});"
          % ("jpeg" if fmt == "jpg" else fmt, fig.layout.width, fig.layout.height, scale))
    r = _run_browser(["--dump-dom"], _figure_page(fig, js))
    dom = r.stdout.decode("utf-8", errors="replace")
    m = re.search(r'<pre id="rp_out">(data:[^<]+)</pre>', dom)
    if not m:
        raise RuntimeError("browser did not return an image " + r.stderr.decode(errors="replace")[-200:])
    write_data_url(m.group(1), path)


def write_data_url(url, path, dpi=None):
    """Write a data: URL (base64 or percent-encoded, as Plotly.toImage returns) to path."""
    import base64
    import html as htmlmod
    import urllib.parse
    url = htmlmod.unescape(url)
    head, _, data = url.partition(",")
    raw = base64.b64decode(data) if ";base64" in head else urllib.parse.unquote(data).encode("utf-8")
    with open(path, "wb") as fh:
        fh.write(raw)
    stamp_dpi(path, dpi)


def stamp_dpi(path, dpi):
    """Write the dpi into a PNG/JPG so Word/journals see the intended physical size."""
    if not dpi or not path.lower().endswith((".png", ".jpg", ".jpeg")):
        return
    try:
        from PIL import Image
        with Image.open(path) as im:
            im.load()
            im.save(path, dpi=(dpi, dpi))
    except Exception:                            # noqa: BLE001 - metadata only
        pass


def _patch_choreographer_kill():
    """kaleido 1.x kills its browser with `taskkill /T` and a hard 6 s timeout, which can
    expire on locked-down Windows machines and discard the image; ignore that timeout."""
    try:
        import subprocess
        import choreographer.utils._kill as kmod
        import choreographer.browser_async as bmod
    except ImportError:
        return
    orig = getattr(kmod, "_rp_orig_kill", kmod.kill)

    def kill(process):
        try:
            orig(process)
        except subprocess.TimeoutExpired:
            pass
    kmod._rp_orig_kill = orig
    kmod.kill = kill
    if hasattr(bmod, "kill"):
        bmod.kill = kill


def export_figure(fig, path, st, engine="browser"):
    """engine: browser (headless Chrome/Edge, default) | kaleido | matplotlib.
    Falls back to matplotlib if the chosen engine fails."""
    ext = os.path.splitext(path)[1].lower().lstrip(".")
    if ext not in IMG_FORMATS + ("pdf", "html"):
        raise ValueError(f"unsupported export format .{ext}")
    if ext == "html":
        fig.write_html(path, include_plotlyjs=True)
        return "plotly html"
    dpi = float(st.get("dpi") or 300)
    scale = dpi / 96.0 if ext not in ("svg", "pdf") else 1.0
    if engine == "matplotlib":
        mpl_export(fig, path, st)
        return "matplotlib"
    try:
        if engine == "kaleido":
            _patch_choreographer_kill()
            fig.write_image(path, width=fig.layout.width, height=fig.layout.height, scale=scale)
        else:
            browser_export(fig, path, "jpg" if ext == "jpeg" else ext, scale)
        stamp_dpi(path, dpi)
        return engine
    except Exception as e:                      # noqa: BLE001 - any engine failure -> fallback
        mpl_export(fig, path, st)
        return f"matplotlib fallback ({engine} failed: {str(e).strip().splitlines()[0][:120] if str(e).strip() else type(e).__name__})"


def _mpl_color(c):
    if c is None:
        return None
    m = re.match(r"rgba\((\d+),(\d+),(\d+),([\d.]+)\)", str(c).replace(" ", ""))
    if m:
        return tuple(int(m.group(i)) / 255 for i in (1, 2, 3)) + (float(m.group(4)),)
    return c


def mpl_export(fig, path, st):
    """Approximate re-draw of the Plotly figure with matplotlib (fallback exporter)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    L = fig.layout
    W, H = L.width / 96.0, L.height / 96.0
    px2pt = 72.0 / 96.0
    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": [st["font_family"], "Arial", "DejaVu Sans"],
                         "font.size": float(st["tick_pt"])})
    f = plt.figure(figsize=(W, H))
    fpt, tpt = float(st["font_pt"]), float(st["tick_pt"])
    lm = (tpt * 3.0 + fpt * 1.5 + 6) / 72 / W          # margins sized from the fonts (inches -> fraction)
    bm = (tpt * 1.5 + fpt * 1.5 + 6) / 72 / H
    tm = (6 + (fpt * 1.8 if st.get("title") else 0)) / 72 / H
    rm = 6 / 72 / W
    if st.get("legend_pos") == "outside-right":
        rm = 0.25
    axes, first = {}, None
    for key in sorted(k for k in L.to_plotly_json() if k.startswith("yaxis")):
        d0, d1 = getattr(L, key).domain
        ax = f.add_axes([lm, bm + (1 - bm - tm) * d0, 1 - lm - rm, (1 - bm - tm) * (d1 - d0)],
                        sharex=first)
        first = first or ax
        axes["y" + key[5:]] = ax
    prev, handles = {}, []
    for tr in fig.data:
        if tr.type == "pie":
            dom = tr.domain
            pa = f.add_axes([lm + (1 - lm - rm) * dom.x[0], bm + (1 - bm - tm) * dom.y[0],
                             (1 - lm - rm) * (dom.x[1] - dom.x[0]), (1 - bm - tm) * (dom.y[1] - dom.y[0])])
            wedges, texts = pa.pie(tr.values, colors=tr.marker.colors, labels=None, startangle=90,
                                   counterclock=False, wedgeprops=dict(edgecolor="white", linewidth=1))
            for w, t, c in zip(wedges, tr.text, tr.marker.colors):
                ang = math.radians((w.theta1 + w.theta2) / 2)
                pa.text(0.6 * math.cos(ang), 0.6 * math.sin(ang), t, ha="center", va="center",
                        fontsize=float(st["legend_pt"]) * 0.85,
                        color="#0b0b0b" if c in DARK_TEXT_ON else "white")
            pa.set_aspect("equal")
            continue
        ax = axes.get(tr.yaxis or "y", first)
        x = np.array([np.nan if v is None else v for v in tr.x], dtype=float)
        y = np.array([np.nan if v is None else v for v in tr.y], dtype=float)
        lab = (re.sub(r"<sub>(.*?)</sub>", r"$_{\1}$", tr.name)
               if (tr.showlegend is not False and tr.name) else None)
        if tr.fill == "tonexty" and ax in prev:
            ax.fill_between(x, prev[ax], y, color=_mpl_color(tr.fillcolor), linewidth=0)
        prev[ax] = y
        if "lines" in (tr.mode or "") and (tr.line.width or 0) > 0:
            h, = ax.plot(x, y, color=tr.line.color, lw=tr.line.width * px2pt,
                         ls="--" if tr.line.dash == "dash" else "-", label=lab)
            if lab:
                handles.append((tr.legendrank or 1000, h))
        elif "lines" in (tr.mode or "") and lab:          # legend entry with no symbol
            h, = ax.plot([], [], color="none", label=lab)
            handles.append((tr.legendrank or 1000, h))
        elif tr.mode == "markers" and (tr.marker.opacity is None or tr.marker.opacity > 0):
            open_ = "open" in str(tr.marker.symbol or "")
            h, = ax.plot(x, y, ls="", marker="x" if str(tr.marker.symbol).startswith("x") else "o",
                         ms=(tr.marker.size or 4) * px2pt,
                         mfc="none" if open_ else tr.marker.color, mec=tr.marker.color,
                         mew=0.5, label=lab)
            if lab:
                handles.append((tr.legendrank or 1000, h))
    for key, ax in axes.items():
        la = getattr(L, "yaxis" + key[1:])
        xa = getattr(L, "xaxis" + key[1:])
        if la.type == "log":
            ax.set_yscale("log")
            if la.range:
                ax.set_ylim(10 ** la.range[0], 10 ** la.range[1])
        elif la.range:
            ax.set_ylim(*la.range)
        if la.tickvals:
            ax.set_yticks(la.tickvals, la.ticktext)
        if la.showticklabels is False:
            ax.set_yticks([])
        if la.title and la.title.text:
            ax.set_ylabel(la.title.text, fontsize=float(st["font_pt"]))
        if xa.range:
            ax.set_xlim(*xa.range)
        if xa.title and xa.title.text:
            ax.set_xlabel(re.sub("<[^>]+>", "", xa.title.text).replace("−1", "$^{-1}$"),
                          fontsize=float(st["font_pt"]))
        if ax is not list(axes.values())[-1]:
            ax.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
        ax.spines["top"].set_visible(ax is first)
        ax.spines["bottom"].set_visible(ax is list(axes.values())[-1])
    handles = [h for _, h in sorted(handles, key=lambda rh: rh[0])]
    if handles and L.showlegend:
        loc = {"top-left": "upper left", "outside-right": "upper left"}.get(st.get("legend_pos"), "upper right")
        kw = dict(bbox_to_anchor=(1.01, 1)) if st.get("legend_pos") == "outside-right" else {}
        first.legend(handles=handles, loc=loc, fontsize=float(st["legend_pt"]), frameon=False,
                     handlelength=float(st.get("legend_len_pt") or 24.0) / float(st["legend_pt"]), **kw)
    from matplotlib.transforms import blended_transform_factory
    for sh in L.shapes or []:                    # dotted guides: ±3σ lines and the ×N break
        if sh.type != "line":
            continue
        kw = dict(color=sh.line.color, lw=(sh.line.width or 1) * px2pt, ls=":")
        if sh.x0 == sh.x1 and sh.yref == "paper":
            for ax in axes.values():
                ax.axvline(sh.x0, **kw)
        elif sh.yref in axes:
            axes[sh.yref].axhline(sh.y0, **kw)
    for an in L.annotations or []:
        if an.xref == "x":                       # data-x anchored label (×N)
            first.text(an.x, bm + (1 - bm - tm) * an.y, re.sub("<[^>]+>", "", an.text),
                       transform=blended_transform_factory(first.transData, f.transFigure),
                       ha="left" if an.xanchor == "left" else "right", va="top",
                       fontsize=float(st["font_pt"]))
            continue
        f.text(lm + (1 - lm - rm) * an.x, bm + (1 - bm - tm) * an.y - 0.01,
               re.sub("<sub>(.*?)</sub>", r"$_{\1}$", an.text), ha="left", va="top",
               fontsize=float(st["legend_pt"]))
    f.savefig(path, dpi=float(st.get("dpi") or 300))
    plt.close(f)


# --------------------------------------------------------------------------
# Settings
# --------------------------------------------------------------------------
def settings_path(inp):
    """<stem>_rplot.json next to the .inp or data file; library_sticks_rplot.json in the
    current folder when there is neither (sticks only)."""
    if not inp:
        return os.path.join(os.getcwd(), "library_sticks_rplot.json")
    return os.path.splitext(os.path.abspath(inp))[0] + "_rplot.json"


USER_DEFAULTS = os.path.join(os.path.expanduser("~"), ".topas_rplot_defaults.json")
# settings that belong to one refinement and never go into the user-wide defaults
INP_ONLY_KEYS = {"pattern", "phases", "colors", "zoom", "title", "xlabel", "ylabel",
                 "lib_ids", "lib_min_rel", "lib_dir", "lib_show", "lib_mode", "lib_dash", "lib_on", "lib_scale", "lib_pos"}


def load_settings(inp, extra=None):
    """Built-in DEFAULTS <- user defaults (~/.topas_rplot_defaults.json) <- the .inp's
    <stem>_rplot.json (or --settings FILE). --settings none = built-in defaults only."""
    st = copy.deepcopy(DEFAULTS)
    layers = [] if extra == "none" else [USER_DEFAULTS, extra or settings_path(inp)]
    for p in layers:
        if os.path.exists(p):
            with open(p, encoding="utf-8") as fh:
                st.update({k: v for k, v in json.load(fh).items() if k in DEFAULTS})
    return st


def save_user_defaults(st):
    with open(USER_DEFAULTS, "w", encoding="utf-8") as fh:
        json.dump({k: st.get(k) for k in DEFAULTS if k not in INP_ONLY_KEYS}, fh, indent=1)


def save_settings(inp, st):
    with open(settings_path(inp), "w", encoding="utf-8") as fh:
        json.dump({k: st.get(k) for k in DEFAULTS}, fh, indent=1)


def parse_set(items, st):
    for it in items or []:
        k, _, v = it.partition("=")
        if k not in DEFAULTS:
            raise SystemExit(f"--set: unknown key {k!r}; keys: {', '.join(DEFAULTS)}")
        try:
            st[k] = json.loads(v)
        except json.JSONDecodeError:
            st[k] = v.split(",") if k in ("show", "phases", "lib_on") else v


# --------------------------------------------------------------------------
# Dash app
# --------------------------------------------------------------------------
LIB_SEL_KEYS = ("lib_on", "lib_scale")              # set by the per-entry tick and scale boxes
CONTROLS = [k for k in DEFAULTS if k != "zoom" and k not in LIB_SEL_KEYS]   # one sidebar control each
STYLE_KEYS = list(PRESETS["screen"].keys())
FONTS = ["Arial", "Helvetica", "Calibri", "Segoe UI", "Times New Roman", "Georgia",
         "Courier New", "DejaVu Sans"]
OPEN_TYPES = [("Fits and patterns", "*.inp *" + FIT_EXT + " *.xy *.xye *.raw"),
              ("Stick files", " ".join("*" + e for e in STICK_EXTS)), ("All files", "*.*")]
_DIALOG = threading.Lock()
HITS_HINT = "type a search above, then pick a match here to add it"
CURRENT_STYLE = {"background": "#ffe8a3", "fontWeight": 600}    # the current library entry in the list

# ←/→ step through the models, Shift+←/→ through the library entries (not while typing)
KEYS_JS = """<script>
document.addEventListener('keydown', function (e) {
  var t = e.target, tag = ((t && t.tagName) || '').toLowerCase();
  if (tag === 'input' || tag === 'textarea' || tag === 'select' || (t && t.isContentEditable)) { return; }
  if (e.key !== 'ArrowLeft' && e.key !== 'ArrowRight') { return; }
  var b = document.getElementById((e.shiftKey ? 'lib_' : 'model_') + (e.key === 'ArrowLeft' ? 'prev' : 'next'));
  if (b && b.offsetParent !== null) { b.click(); e.preventDefault(); }
});
</script>"""


def ask_open_paths(initial_dir, folder=False):
    """The system's file-open dialog (the app runs on this machine): a list of the files picked
    (several allowed), or with folder=True [the folder picked]; [] if cancelled."""
    import tkinter
    from tkinter import filedialog
    with _DIALOG:
        root = tkinter.Tk()
        root.withdraw()
        root.attributes("-topmost", True)
        try:
            if folder:
                got = filedialog.askdirectory(parent=root, initialdir=initial_dir, mustexist=True,
                                              title="Open every " + FIT_EXT + " file in a folder")
                got = [got] if got else []
            else:
                got = filedialog.askopenfilenames(
                    parent=root, initialdir=initial_dir, filetypes=OPEN_TYPES,
                    title="Open a refinement (.inp or " + FIT_EXT + "), pattern or stick files "
                          "(several " + FIT_EXT + " or stick files at once)")
        finally:
            root.destroy()
    return list(got or [])


def step(values, current, delta):
    """The value delta places from current in values, wrapping (values[0] if current is absent)."""
    if not values:
        return None
    i = values.index(current) if current in values else -delta
    return values[(i + delta) % len(values)]


def add_lines(text, items):
    """Append items to a one-per-line text, skipping those already there."""
    have = lib_specs({"lib_ids": text})
    return "\n".join(have + [s for s in items if s not in have])


# --------------------------------------------------------------------------
# The live app (Dash). Sidebar widgets, then RietApp: the sidebar sections, the
# state shared by the callbacks (models opened, library ticks and factors), and
# the callbacks grouped by what they serve.
# --------------------------------------------------------------------------
HEAD = {"fontWeight": 600, "marginTop": "8px", "display": "block"}
SMALL = {"fontSize": "12px"}
GREY = {"color": "#666", **SMALL}
NARROW = "62px"                          # two number boxes on one row
WIDE = "178px"                           # a drop-down or text box beside a label
COLOUR_KEYS = ("obs_color", "calc_color", "diff_color", "bkg_color", "frame_color")


def _radio(id_, opts, val):
    from dash import dcc
    return dcc.RadioItems(id=id_, options=[{"label": l, "value": v} for v, l in opts], value=val,
                          inline=True, inputStyle={"marginRight": "3px", "marginLeft": "8px"})


def _num(id_, val, step=0.1, w="70px"):
    from dash import dcc
    return dcc.Input(id=id_, type="number", value=val, step=step, debounce=True, style={"width": w})


def _text(id_, val, w=WIDE, **kw):
    from dash import dcc
    return dcc.Input(id=id_, value=val, debounce=True, style={"width": w}, **kw)


def _dropdown(id_, val, options):
    from dash import dcc
    return dcc.Dropdown(id=id_, clearable=False, value=val, options=options,
                        style={"width": WIDE, "display": "inline-block"})


def _row(label, comp):
    from dash import html
    return html.Div([html.Span(label, style={"display": "inline-block", "width": "120px"}), comp],
                    style={"margin": "3px 0"})


def _sub(text):
    """A group heading inside a sidebar section."""
    from dash import html
    return html.Div(text, style={"margin": "7px 0 1px", "fontWeight": "600", "color": "#444"})


def _note(text):
    from dash import html
    return html.Div(text, style=GREY)


def _colour(id_, val):
    """A colour box (#hex or a name) and the browser's colour picker beside it, kept in step."""
    from dash import dcc, html
    return html.Div([_text(id_, val, "110px"),
                     dcc.Input(id=id_ + "_pick", type="color", value=to_hex(val, "#000000"), debounce=0.4,
                               style={"width": "34px", "height": "22px", "padding": "0", "marginLeft": "4px",
                                      "verticalAlign": "middle", "border": "none"})],
                    style={"display": "inline-block"})


def _arrow(id_, text, tip):
    from dash import html
    return html.Button(text, id=id_, title=tip, style={"padding": "0 7px"})


def _section(title, children, **kw):
    """A collapsible sidebar section, closed at start."""
    from dash import html
    return html.Details(open=False, children=[html.Summary(html.B(title))] + children, **kw)


def _checked(v):
    """A saved on/off setting as a Checklist value."""
    return v if isinstance(v, list) else (["on"] if v else [])


def _row_style(current):
    return dict({"display": "flex", "alignItems": "center", "gap": "4px", "padding": "1px 2px"},
                **(CURRENT_STYLE if current else {}))


def _fac_style(on):
    return {"width": "52px", "display": "inline-block" if on else "none"}


class RietApp:
    """The live plot: a sidebar of controls and the figure, for one Dataset (which a Model
    switch or an Open replaces in place)."""

    def __init__(self, ds, st):
        from dash import Dash, dcc, html
        self.ds, self.st = ds, st
        # files opened together (Open… with several, Open folder…, a folder path); None = the
        # folder of the file shown. folder: (path, recursive), rescanned on Refresh.
        # cleared: Clear all models, no list until the next open.
        self.picked = {"models": None, "folder": None, "cleared": False}
        # ticks and scale factors of the library entries, by entry; the rows are rebuilt from this
        self.lib_mem = {"on": set(st.get("lib_on") or []), "scale": dict(st.get("lib_scale") or {})}
        self.lib_keys = {}                          # component key -> entry (ids or paths as given)
        if not st.get("colors"):
            st["colors"] = colors_text(phase_color_map(ds, st))
        self.app = app = Dash(__name__, title="Rietveld plot")
        app.index_string = app.index_string.replace("</body>", KEYS_JS + "</body>")
        app.layout = html.Div(style={"display": "flex"}, children=[
            self.sidebar(),
            html.Div(style={"padding": "10px", "overflow": "auto", "flex": "1"}, children=[
                dcc.Graph(id="graph", config={"displaylogo": False, "responsive": False,
                                              "toImageButtonOptions": {"format": "svg"}})]),
            dcc.Store(id="version", data=0),
            dcc.Store(id="zoom", data=st.get("zoom")),
            dcc.Store(id="lib_add"),
            dcc.Store(id="open_req"),
            dcc.Store(id="reload_req"),
            dcc.Store(id="export_req"),
            dcc.Store(id="export_img"),
            dcc.Interval(id="tick", interval=2000),
        ])
        self.files_callbacks()
        self.view_callbacks()
        self.library_callbacks()
        self.save_callbacks()

    def run(self, port, open_browser):
        url = f"http://127.0.0.1:{port}/"
        print(f"Rietveld plot for {self.ds.source or 'library sticks'}\n  {url}   (Ctrl+C to stop)", flush=True)
        if open_browser:
            threading.Timer(1.0, lambda: open_in_browser(url)).start()
        self.app.run(host="127.0.0.1", port=port, debug=False)

    # ---- state shared by the callbacks ----------------------------------------------------------
    def models_now(self):
        """(the Model list, whether it is the files opened together)."""
        ds, picked = self.ds, self.picked
        if picked["cleared"]:
            return [], False
        own = os.path.normcase(os.path.abspath(ds.riet)) if ds.riet else None
        if picked["models"] and own in [os.path.normcase(m["path"]) for m in picked["models"]]:
            return picked["models"], True
        return (find_models(ds.riet) if ds.riet else []), False

    def model_note(self):
        models, mine = self.models_now()
        folder = self.picked["folder"]
        kept = "; ←/→ keys step. Zoom, phase choices and PXRD library entries are kept."
        if mine:
            where = (f" in {folder[0]}" + (" and its subfolders" if folder[1] else "")
                     if folder else " opened together")
            return f"{len(models)} {FIT_EXT} files{where}{kept}"
        return f"The {FIT_EXT} files in this folder{kept}"

    def model_state(self):
        """Model drop-down options, value, visibility and note for the file shown."""
        models, _ = self.models_now()
        own = os.path.normcase(os.path.abspath(self.ds.riet or ""))
        val = next((m["path"] for m in models if os.path.normcase(m["path"]) == own), None)
        return ([{"label": m["label"], "value": m["path"]} for m in models], val,
                {"display": "block" if len(models) > 1 else "none"}, self.model_note())

    def lib_key(self, spec):
        import hashlib
        k = hashlib.md5(spec.encode("utf-8")).hexdigest()[:12]
        self.lib_keys[k] = spec
        return k

    def lib_sel(self, ticks, facs):
        """The tick and scale boxes ([{'id', 'value'}] from a wildcard Input/State) -> lib_on, lib_scale."""
        mem = self.lib_mem
        for d in ticks or []:
            sp = self.lib_keys.get(d["id"]["key"])
            if sp is not None:
                (mem["on"].add if d.get("value") else mem["on"].discard)(sp)
        for d in facs or []:
            sp, f = self.lib_keys.get(d["id"]["key"]), fnum(d.get("value"))
            if sp is None:
                continue
            if f is None or f <= 0 or f == 1:
                mem["scale"].pop(sp, None)
            else:
                mem["scale"][sp] = f
        return sorted(mem["on"]), dict(mem["scale"])

    def gather(self, vals, zoom, ticks=None, facs=None):
        """Control values -> settings; a cleared box falls back to the starting value,
        except for keys whose default is blank (ranges, magnify, title, ...)."""
        s = dict(zip(CONTROLS, vals), zoom=zoom)
        s["lib_on"], s["lib_scale"] = self.lib_sel(ticks, facs)
        for k, v in s.items():
            if v in (None, "") and DEFAULTS.get(k) not in (None, ""):
                s[k] = self.st.get(k, DEFAULTS[k])
        return s

    # ---- sidebar --------------------------------------------------------------------------------
    def sidebar(self):
        from dash import html
        return html.Div(style={"width": "330px", "minWidth": "330px", "padding": "10px", "overflowY": "auto",
                               "height": "96vh", "fontFamily": "Segoe UI, Arial", "fontSize": "13px",
                               "borderRight": "1px solid #ddd"},
                        children=self.top() + [self.open_section(), self.display_section(),
                                               self.phases_section(), self.library_section(),
                                               self.style_section(), self.save_section()])

    def top(self):
        """File name and status line, Model list, Pattern."""
        from dash import dcc, html
        ds, st = self.ds, self.st
        pat_opts = [{"label": f"{i + 1}: {p.name}", "value": i} for i, p in enumerate(ds.patterns)]
        model_opts, model_val, model_style, note = self.model_state()
        return [
            html.Div([html.B("Rietveld plot", style={"fontSize": "16px"}),
                      html.Div(ds.label, id="ds_label", style={"color": "#666"}),
                      html.Div(id="status", style={"margin": "2px 0 4px", **GREY})]),
            html.Div(id="model_box", style=model_style, children=[
                html.Span("Model", style=HEAD),
                html.Div([_arrow("model_prev", "◀", "previous model (←)"),
                          html.Div(dcc.Dropdown(id="model", options=model_opts, value=model_val, clearable=False,
                                                optionHeight=40, style=SMALL), style={"flex": "1"}),
                          _arrow("model_next", "▶", "next model (→)")],
                         style={"display": "flex", "gap": "4px", "alignItems": "center"}),
                html.Div(id="model_note", children=note, style=GREY)]),
            html.Div([html.Span("Pattern", style=HEAD),
                      dcc.Dropdown(id="pattern", options=pat_opts, value=min(st["pattern"], len(pat_opts) - 1),
                                   clearable=False)], style={"display": "block" if len(pat_opts) > 1 else "none"}),
        ]

    def open_section(self):
        from dash import dcc, html
        inline = {"display": "inline-block"}
        return _section("Open / import", style={"marginTop": "6px"}, children=[
            html.Div([html.Button("Open…", id="open_btn", style={"marginRight": "6px"},
                                  title="a refinement (.inp or " + FIT_EXT + "), pattern or stick file; "
                                        "Ctrl/Shift-click to pick several " + FIT_EXT + " or stick files"),
                      dcc.Input(id="open_path", placeholder="or paste a file or folder path, Enter",
                                debounce=True, style={"width": "210px", **SMALL})], style={"marginTop": "6px"}),
            html.Div([html.Button("Open folder…", id="open_dir", style={"marginRight": "6px"},
                                  title="list every " + FIT_EXT + " file in a folder under Model"),
                      dcc.Checklist(id="open_sub", value=["on"], style=inline,
                                    options=[{"label": " include subfolders", "value": "on"}])],
                     style={"marginTop": "4px"}),
            html.Div(html.Button("Clear all models", id="model_clear",
                                 title="empty the Model list (the files are not changed); the next "
                                       "Open fills it again"), style={"marginTop": "4px"}),
            html.Div([html.Button("Refresh", id="refresh", style={"marginRight": "6px"}),
                      dcc.Checklist(id="watch", options=[{"label": " auto-reload on change", "value": "on"}],
                                    value=["on"], style=inline)], style={"marginTop": "4px"}),
            _note("Several " + FIT_EXT + " files (Open… with Ctrl/Shift-click, Open folder…, or a pasted "
                  "folder path) are listed under Model; step through them with ◀ ▶."),
        ])

    def display_section(self):
        from dash import dcc, html
        st = self.st
        show = [("calc", "calc"), ("diff", "diff"), ("bkg", "bkg"), ("ticks", "hkl ticks"), ("sticks", "sticks"),
                ("legend", "legend"), ("legend_ocd", "ob/ca/di in legend"), ("pie", "pie"), ("stats", "Rwp"),
                ("subs", "formula subscripts"), ("cumchi2", "cumulative χ²")]
        pair = lambda a, b, step: html.Div([_num(a, st[a], step, NARROW), html.Span(" to "),   # noqa: E731
                                            _num(b, st[b], step, NARROW)])
        return _section("Display", [
            _row("X axis", _radio("xunit", [("native", "native"), ("d", "d"), ("Q", "Q")], st["xunit"])),
            _row("Y scale", _radio("yscale", [("linear", "lin"), ("sqrt", "sqrt"), ("log", "log")], st["yscale"])),
            dcc.Checklist(id="auto_y", value=_checked(st["auto_y"]), style={"marginLeft": "116px"},
                          options=[{"label": " set Y max to Yobs max in view (zoom rescales)", "value": "on"}]),
            _row("Observed", _radio("obs_mode", [("points", "points"), ("crosses", "crosses"), ("line", "line"),
                                                 ("off", "off")], st["obs_mode"])),
            _row("Background", _radio("bkg_mode", [("include", "include"), ("subtract", "subtract")],
                                      st["bkg_mode"])),
            html.Div("Plot options", style={"margin": "3px 0 0"}),
            dcc.Checklist(id="show", value=st["show"], inline=True,
                          inputStyle={"marginRight": "3px", "marginLeft": "8px"},
                          options=[{"label": l, "value": v} for v, l in show]),
            _row("Difference", _radio("diff_mode", [("raw", "Yobs−Ycalc"), ("sigma", "Δ/σ")], st["diff_mode"])),
            _row("Magnify", html.Div([html.Span("× "), _num("mag_f", st["mag_f"], 1, NARROW),
                                      html.Span(" above x = "), _num("mag_x", st["mag_x"], 1, NARROW)])),
            _row("X range", pair("x_min", "x_max", 1)),
            _row("Y range", pair("y_min", "y_max", 10)),
            _note("X in the units shown, Y in counts; blank = automatic. Mouse zoom fills X; "
                  "double-click the plot (or blank both X boxes) to reset the zoom."),
            _row("Stick height", _radio("stick_mode", [("peak", "peak top"), ("intensity", "I_after_scale_pks")],
                                        st["stick_mode"])),
        ])

    def phases_section(self):
        from dash import dcc, html
        st = self.st
        modes = [("none", "none"), ("lines", "lines"), ("shaded", "lines + shading"), ("fill", "shading only"),
                 ("stacked", "stacked (by wt%)"), ("stacked_fill", "stacked, shading only")]
        return _section("Phases", [
            _row("Contribution", _dropdown("phase_mode", st["phase_mode"],
                                           [{"label": l, "value": v} for v, l in modes])),
            html.Span("Include", style=HEAD),
            dcc.Checklist(id="phases", options=[], value=[], labelStyle={"display": "block"}),
            html.Span("Colours (name = #hex)", style=HEAD),
            dcc.Textarea(id="colors", value=st["colors"], style={"width": "100%", "height": "80px", **SMALL}),
        ])

    def library_section(self):
        from dash import dcc, html
        st = self.st
        return _section("PXRD library", [
            html.Span("Search", style=HEAD),
            html.Div([dcc.Input(id="lib_query", debounce=True, placeholder="e.g. Al2O3, Zn O or Ca-F",
                                style={"width": "170px", **SMALL}),
                      html.Button("Add all", id="lib_add_all", style={"marginLeft": "6px"},
                                  title="add every match to the list"),
                      html.Button("Clear all", id="lib_clear", style={"marginLeft": "4px"},
                                  title="empty the list (the library itself is not changed)")]),
            _note("An id, formula (CaF2), name, elements contained (Ca F: CaF2, Ca5(PO4)3F, ...) or a "
                  "chemical system, only these elements (Ca-F: Ca, F, CaF2, ...)."),
            dcc.Dropdown(id="lib_hits", options=[], placeholder=HITS_HINT, optionHeight=36, style=SMALL),
            html.Span("Entries", style=HEAD),
            _note("The highlighted entry is drawn half-way up the view (◀ ▶ / Shift+←/→ move it; 0 = none "
                  "highlighted). Tick an entry to keep it drawn at its own scale; the box beside it scales "
                  "that (1 = automatic)."),
            html.Div([_arrow("lib_prev", "◀", "previous entry (Shift+←)"),
                      _num("lib_pos", lib_pos_of(st), 1, "48px"),
                      _arrow("lib_next", "▶", "next entry (Shift+→)"),
                      html.Button("Tick all", id="lib_tick_all", style={"marginLeft": "6px"}),
                      html.Button("Untick all", id="lib_untick_all"),
                      html.Button("Delete unticked", id="lib_keep",
                                  title="remove the unticked entries from this list (the library itself "
                                        "is not changed)")],
                     style={"display": "flex", "flexWrap": "wrap", "gap": "4px", "alignItems": "center",
                            "margin": "3px 0"}),
            html.Div(id="lib_rows", style={"maxHeight": "240px", "minHeight": "20px", "overflowY": "auto",
                                           "border": "1px solid #ddd", "padding": "2px 4px", **SMALL}),
            _row("Highlighted (%)", html.Div([_num("lib_view_pct", st.get("lib_view_pct"), 5, NARROW),
                                              html.Span(" of the view height (0 = own scale)", style=GREY)])),
            html.Details(style={"marginTop": "3px"}, children=[
                html.Summary("Edit the list as text", style=GREY),
                _note("Entry ids or stick-file paths, one per line"),
                dcc.Textarea(id="lib_ids", value=st.get("lib_ids") or "",
                             style={"width": "100%", "height": "70px", **SMALL})]),
            _row("Min rel. I (%)", _num("lib_min_rel", st.get("lib_min_rel"), 0.5)),
            _row("Library folder", _text("lib_dir", st.get("lib_dir") or "", placeholder="$" + LIB_ENV)),
            _row("Draw as", _radio("lib_mode", [("sticks", "sticks"), ("lanes", "hkl ticks"), ("both", "both")],
                                   st.get("lib_mode") or DEFAULTS["lib_mode"])),
            _row("Line", _radio("lib_dash", [("solid", "solid"), ("dash", "dashed")],
                                st.get("lib_dash") or DEFAULTS["lib_dash"])),
            dcc.Checklist(id="lib_show", value=_checked(st.get("lib_show")),
                          options=[{"label": " show PXRD library entries", "value": "on"}]),
            html.Div(id="lib_status", style={"marginTop": "4px", **GREY}),
        ])

    def style_section(self):
        from dash import html
        st = self.st
        return _section("Style", [
            _row("Preset", _dropdown("preset", st["preset"], [{"label": k, "value": k} for k in PRESETS])),
            _row("Width (mm)", _num("width_mm", st["width_mm"], 1)),
            _row("Height (mm)", _num("height_mm", st["height_mm"], 1)),
            _sub("Text"),
            _row("Font", _dropdown("font_family", st["font_family"], FONTS)),
            _row("Titles (pt)", _num("font_pt", st["font_pt"], 0.5)),
            _row("Axis numbers (pt)", _num("tick_pt", st["tick_pt"], 0.5)),
            _row("Legend (pt)", _num("legend_pt", st["legend_pt"], 0.5)),
            _row("Title", _text("title", st["title"])),
            _row("X label", _text("xlabel", st["xlabel"])),
            _row("Y label", _text("ylabel", st["ylabel"])),
            _sub("Lines and markers"),
            _row("Lines (pt)", _num("line_pt", st["line_pt"], 0.05)),
            _row("Markers (pt)", _num("marker_pt", st["marker_pt"], 0.1)),
            _row("Stick width (pt)", _num("stick_pt", st["stick_pt"], 0.1)),
            _row("Shade alpha", _num("fill_alpha", st["fill_alpha"], 0.05)),
            _row("Box width (pt)", _num("frame_pt", st["frame_pt"], 0.25)),
            _sub("Panels and hkl ticks"),
            _row("hkl ticks", _radio("tick_layout", [("lanes", "lane per phase"), ("single", "one lane")],
                                     st["tick_layout"])),
            _note("Refined phases and PXRD library entries always have lanes of their own."),
            _row("hkl tick height", _num("tick_h", st["tick_h"], 0.1)),
            _row("hkl tick width (pt)", _num("tickline_pt", st["tickline_pt"], 0.1)),
            _row("Diff height", _num("diff_h", st["diff_h"], 0.1)),
            _note("Heights are multipliers of the automatic lane and difference-panel sizes."),
            _sub("Legend and pie"),
            _row("Legend", _dropdown("legend_pos", st["legend_pos"],
                                     ["top-right", "top-left", "outside-right", "bottom"])),
            _row("Legend line", html.Div([_num("legend_len_pt", st["legend_len_pt"], 1, NARROW),
                                          html.Span(" long, "),
                                          _num("legend_line_pt", st["legend_line_pt"], 0.5, NARROW),
                                          html.Span(" pt thick")])),
            _row("Pie position", _dropdown("pie_pos", st["pie_pos"],
                                           ["auto", "top-right", "mid-right", "top-left", "mid-left"])),
            _row("Pie size", _num("pie_size", st["pie_size"], 0.02)),
            _sub("Colours"),
            _note("Type #hex or a name (blue, darkgreen, ...), or pick one. Phase colours are under Phases."),
            _row("Observed", _colour("obs_color", st["obs_color"])),
            _row("Calculated", _colour("calc_color", st["calc_color"])),
            _row("Difference", _colour("diff_color", st["diff_color"])),
            _row("Background", _colour("bkg_color", st["bkg_color"])),
            _row("Outline box", _colour("frame_color", st["frame_color"])),
        ])

    def save_section(self):
        from dash import html
        st = self.st
        return _section("Save / export", [
            html.Button("Save settings", id="save", style={"marginTop": "6px", "marginRight": "6px"},
                        title="for this file: <stem>_rplot.json next to it"),
            html.Button("Save as my defaults", id="save_defaults",
                        title="style and display choices used for every plot (~/.topas_rplot_defaults.json)"),
            _row("File", _text("export_name",
                               os.path.splitext(self.ds.label)[0].replace(" ", "_") + "_rietveld.png")),
            _row("PNG dpi", _num("dpi", st["dpi"], 50)),
            html.Button("Export", id="export"),
            _note("Extension sets the format: .png .svg .jpg (instant), .pdf (vector, via "
                  "headless Chrome/Edge, ~30 s), .html. Saved next to the data file."),
            html.Div(id="export_status", style={"marginTop": "4px", **GREY}),
        ])

    # ---- callbacks: files and models ------------------------------------------------------------
    def open_folder(self, folder, rec):
        """List the .riet files of folder under Model; returns the first one (None if there are none)."""
        models = model_entries(riet_files(folder, rec))
        if not models:
            return None
        self.picked.update(models=models, folder=(os.path.abspath(folder), rec))
        return models[0]["path"]

    def open_target(self, trig, req, typed, rec):
        """What an Open asks for: (path to open, None) or (None, (status message, stick files or None)).
        Several .riet files, or a folder, fill the Model list first."""
        none_in = lambda where: f"No {FIT_EXT} files in {where}" + (" or its subfolders" if rec else "")  # noqa: E731
        if trig == "open_path":
            target = (typed or "").strip().strip('"') or None
            if target and os.path.isdir(target):
                first = self.open_folder(target, rec)
                return (first, None) if first else (None, (none_in(target), None))
            return target, None
        if req.get("folder"):
            target = self.open_folder(req["paths"][0], rec)
            return (target, None) if target else (None, (none_in(req["paths"][0]), None))
        paths = req["paths"]
        sticks = [os.path.abspath(p) for p in paths if p.lower().endswith(STICK_EXTS)]
        rest = [p for p in paths if not p.lower().endswith(STICK_EXTS)]
        if sticks and not rest:                     # stick files join the library list
            return None, (f"Added {len(sticks)} stick file{'s' if len(sticks) > 1 else ''}", sticks)
        if len(rest) > 1:                           # several: the .riet files go under Model
            models = model_entries(rest)
            if not models:
                return None, (f"Pick one file, or several {FIT_EXT} files", None)
            self.picked.update(models=models, folder=None)
            return models[0]["path"], None
        return rest[0], None

    def files_callbacks(self):
        from dash import Input, Output, State, ctx, no_update
        app, ds, picked = self.app, self.ds, self.picked

        @app.callback(Output("version", "data"), Output("status", "children"), Output("pattern", "options"),
                      Output("ds_label", "children"), Output("model", "options"), Output("model", "value"),
                      Output("model_box", "style"), Output("model_note", "children"), Output("lib_add", "data"),
                      Input("refresh", "n_clicks"), Input("reload_req", "data"), Input("model", "value"),
                      Input("model_prev", "n_clicks"), Input("model_next", "n_clicks"),
                      Input("open_req", "data"), Input("open_path", "value"), Input("model_clear", "n_clicks"),
                      State("open_sub", "value"), State("version", "data"),
                      State("model", "options"), State("model", "value"))
        def navigate(_r, _rr, model, _p, _n, req, typed, _mc, sub, ver, opts, model_now):
            """Reload, switch model (drop-down, arrows), open files (dialog result, folder, typed path)
            or clear the Model list."""
            trig, target, keep = ctx.triggered_id, None, (no_update,) * 9

            def say(msg, sticks=None):
                """Only the status line changes (and stick files join the library list)."""
                add = {"items": sticks, "t": time.time()} if sticks else no_update
                return (no_update, msg) + keep[2:8] + (add,)

            if trig in ("open_req", "open_path"):
                picked["cleared"] = False
            if trig == "model_clear":
                picked.update(models=None, folder=None, cleared=True)
                return (no_update, "Model list cleared") + keep[2:4] + self.model_state() + (no_update,)
            if trig == "model" and model and \
                    os.path.normcase(model) != os.path.normcase(os.path.abspath(ds.riet or "")):
                target = model
            elif trig in ("model_prev", "model_next"):
                target = step([o["value"] for o in opts or []], model_now, -1 if trig == "model_prev" else 1)
            elif trig in ("open_req", "open_path"):
                if trig == "open_req" and (not req or req.get("error")):
                    return say(req["error"]) if req else keep
                if trig == "open_path" and not (typed or "").strip():
                    return keep
                target, said = self.open_target(trig, req or {}, typed, is_on(sub))
                if said:
                    return say(*said)
            elif trig == "refresh" and picked["folder"]:    # rescan the folder opened
                models = model_entries(riet_files(*picked["folder"]))
                if models:
                    picked["models"] = models
            if target and target.lower().endswith(STICK_EXTS):      # a stick file joins the library list
                return say(f"Added stick file {os.path.basename(target)}", [os.path.abspath(target)])
            try:
                if target and os.path.abspath(target) != ds.source:
                    ds.open(target)
                elif trig in ("reload_req", "refresh"):
                    ds.reload()
            except Exception as e:                      # noqa: BLE001 - shown in the status line
                return say(f"Could not open {os.path.basename(target or ds.label)}: {e}")
            msgs = [w for p in ds.patterns for w in p.warnings] + ds.errors
            status = f"Loaded {time.strftime('%H:%M:%S')}" + ("; " + "; ".join(msgs) if msgs else "")
            return ((ver or 0) + 1, status, [{"label": f"{i + 1}: {p.name}", "value": i}
                                             for i, p in enumerate(ds.patterns)], ds.label, *self.model_state(),
                    no_update)

        @app.callback(Output("open_req", "data"), Input("open_btn", "n_clicks"), Input("open_dir", "n_clicks"),
                      prevent_initial_call=True)
        def ask_dialog(_o, _d):
            """The file or folder dialog (blocks until closed); its answer goes to navigate."""
            folder = ctx.triggered_id == "open_dir"
            try:
                paths = ask_open_paths(ds.home, folder=folder)
            except Exception as e:                      # noqa: BLE001 - no Tk on this machine
                return {"error": f"No file dialog here ({e}); paste a path instead."}
            return {"paths": paths, "folder": folder, "t": time.time()} if paths else no_update

        @app.callback(Output("reload_req", "data"), Input("tick", "n_intervals"), State("watch", "value"),
                      prevent_initial_call=True)
        def watch_files(_t, watch):
            """Every 2 s: ask navigate to reload when the data files changed (auto-reload on)."""
            return time.time() if watch and ds.changed() else no_update

    # ---- callbacks: phases, style, zoom and the figure -------------------------------------------
    def view_callbacks(self):
        from dash import ALL, Input, Output, State, ctx, no_update
        app, ds, st = self.app, self.ds, self.st

        @app.callback(Output("phases", "options"), Output("phases", "value"), Output("colors", "value"),
                      Input("version", "data"), Input("pattern", "value"),
                      State("phases", "value"), State("phases", "options"), State("colors", "value"))
        def phase_list(_v, pidx, cur, cur_opts, colors):
            pat = ds.patterns[min(pidx or 0, len(ds.patterns) - 1)]
            names = [p.name for p in pat.phases]
            known = {o["value"] for o in (cur_opts or [])}
            if not cur_opts:                      # first call: saved selection or all
                val = [n for n in names if st.get("phases") is None or n in st["phases"]]
            else:
                val = [n for n in names if n in (cur or []) or n not in known]
            opts = [{"label": (f"{p.name}  ({fmt_esd(p.wt, p.wt_esd)} wt%)" if p.wt is not None else p.name),
                     "value": p.name} for p in pat.phases]
            return opts, val, colors_text(phase_color_map(ds, {"colors": colors}))

        @app.callback([Output(k, "value") for k in STYLE_KEYS], Input("preset", "value"),
                      prevent_initial_call=True)
        def apply_preset(name):
            p = PRESETS.get(name, PRESETS["screen"])
            return [p[k] for k in STYLE_KEYS]

        for key in COLOUR_KEYS:
            self.sync_colour(key)

        @app.callback(Output("zoom", "data"), Output("x_min", "value"), Output("x_max", "value"),
                      Output("y_min", "value"), Output("y_max", "value"),
                      Input("graph", "relayoutData"), Input("xunit", "value"),
                      Input("x_min", "value"), Input("x_max", "value"), State("zoom", "data"),
                      State("auto_y", "value"), State("yscale", "value"), prevent_initial_call=True)
        def on_zoom(rd, unit, xmin, xmax, zoom, auto_y, ysc):
            trig = ctx.triggered_id
            if trig == "xunit":                   # x boxes are in the old units: clear them
                return {"unit": unit}, None, None, no_update, no_update
            z = dict(zoom or {})
            if z.get("unit") != unit:
                z = {"unit": unit}
            if trig in ("x_min", "x_max"):        # typed: a box overrides the zoom; both blank = full range
                if fnum(xmin) is None and fnum(xmax) is None and "x" in z:
                    z.pop("x")
                    z.pop("y", None)
                    return (z,) + (no_update,) * 4
                return (no_update,) * 5
            z, boxes = zoom_from_relayout(rd, z, is_on(auto_y), ysc)
            return (z if z is not None else no_update,
                    *[no_update if b is KEEP else b for b in boxes])

        @app.callback(Output("graph", "figure"), Output("graph", "style"), Output("lib_status", "children"),
                      Input("version", "data"), Input("zoom", "data"),
                      Input({"type": "lib_tick", "key": ALL}, "value"),
                      Input({"type": "lib_fac", "key": ALL}, "value"),
                      *[Input(c, "value") for c in CONTROLS])
        def update(_v, zoom, _t, _f, *vals):
            s = self.gather(vals, zoom, ctx.inputs_list[2], ctx.inputs_list[3])
            fig = build_figure(ds, s)
            return (fig, {"width": f"{fig.layout.width}px", "height": f"{fig.layout.height}px"},
                    "; ".join(self.library_status(s)))

    def sync_colour(self, key):
        """The colour box and its picker follow each other; a typed name shows as its hex in the picker."""
        from dash import Input, Output, ctx, no_update

        @self.app.callback(Output(key, "value", allow_duplicate=True), Output(key + "_pick", "value"),
                           Input(key, "value"), Input(key + "_pick", "value"), prevent_initial_call=True)
        def _sync(text, picked):
            if ctx.triggered_id == key + "_pick":
                return (picked if picked and picked != to_hex(text) else no_update), no_update
            h = to_hex(text)
            return no_update, (h if h and h != picked else no_update)

    def library_status(self, s):
        """The PXRD library status line: the highlighted entry and the count ticked, then any errors."""
        ds = self.ds
        libs, specs = ds.library(s), lib_specs(s)
        msgs = list(ds.lib_errors)
        if libs and is_on(s.get("lib_show")):
            cur, on = lib_current(s), set(s.get("lib_on") or [])
            lp = next((p for p in libs if p.spec == cur), None)
            n_on = sum(1 for p in libs if p.spec in on)
            how = (f" (at {setting(s, 'lib_view_pct'):g}% of the view)"
                   if lp and lp.spec not in on and setting(s, "lib_view_pct") > 0 else "")
            msgs.insert(0, (f"Highlighted {specs.index(cur) + 1} of {len(specs)}: {lp.label}{how}, " if lp else "")
                        + f"{n_on} ticked")
        return msgs

    # ---- callbacks: the PXRD library list ------------------------------------------------------
    def library_rows(self, text, ldir, pos):
        """One row per entry: tick box and label (the current entry highlighted), and a scale box
        shown while ticked."""
        from dash import dcc, html
        s = {"lib_ids": text, "lib_pos": pos, "lib_dir": ldir}
        labels = {p.spec: p.label for p in self.ds.library(s)}
        cur, rows = lib_current(s), []
        for sp in lib_specs(s):
            k, on = self.lib_key(sp), sp in self.lib_mem["on"]
            rows.append(html.Div(id={"type": "lib_row", "key": k}, style=_row_style(sp == cur), children=[
                dcc.Checklist(id={"type": "lib_tick", "key": k}, value=["on"] if on else [],
                              options=[{"label": labels.get(sp, f"{os.path.basename(sp)} (not loaded)"),
                                        "value": "on"}],
                              style={"flex": "1"}, inputStyle={"marginRight": "4px"}),
                html.Span(title="height factor on the entry's own scale (1 = as found)", children=dcc.Input(
                    id={"type": "lib_fac", "key": k}, type="number", min=0, step=0.1, debounce=True,
                    value=self.lib_mem["scale"].get(sp, 1.0), style=_fac_style(on)))]))
        return rows or _note("No entries yet: search, then pick a match or Add all.")

    def library_callbacks(self):
        from dash import ALL, MATCH, Input, Output, State, ctx, no_update
        app, ds, mem = self.app, self.ds, self.lib_mem

        @app.callback(Output("lib_hits", "options"), Output("lib_hits", "placeholder"),
                      Input("lib_query", "value"), State("lib_dir", "value"))
        def lib_search(q, ldir):
            """Matches for the search box; the first one is shown in the closed drop-down."""
            if not (q or "").strip():
                return [], HITS_HINT
            try:
                hits = search_library(lib_dir_of({"lib_dir": ldir}) or ds.lib_dir, q)
            except Exception as e:                      # noqa: BLE001 - no library: no matches
                return [], f"No library: {e}"
            if not hits:
                return [], f"No matches for '{q.strip()}'"
            n = f"{len(hits)}+" if len(hits) >= 50 else str(len(hits))
            more = f"   (1 of {n}: open the list, or Add all)" if len(hits) > 1 else "   (pick it to add)"
            return [{"label": lab, "value": eid} for eid, lab in hits], hits[0][1] + more

        @app.callback(Output("lib_rows", "children"),
                      Input("lib_ids", "value"), Input("lib_dir", "value"), Input("version", "data"),
                      State("lib_pos", "value"))
        def lib_rows(text, ldir, _v, pos):
            return self.library_rows(text, ldir, pos)

        @app.callback(Output({"type": "lib_row", "key": ALL}, "style"), Input("lib_pos", "value"),
                      State("lib_ids", "value"))
        def lib_highlight(pos, text):
            cur = lib_current({"lib_ids": text, "lib_pos": pos})
            return [_row_style(self.lib_keys.get(o["id"]["key"]) == cur) for o in ctx.outputs_list]

        @app.callback(Output({"type": "lib_fac", "key": MATCH}, "style"),
                      Input({"type": "lib_tick", "key": MATCH}, "value"))
        def lib_fac_shown(v):
            return _fac_style(bool(v))

        @app.callback(Output("lib_ids", "value"), Output("lib_hits", "value"), Output("lib_pos", "value"),
                      Output({"type": "lib_tick", "key": ALL}, "value"),
                      Input("lib_hits", "value"), Input("lib_add_all", "n_clicks"), Input("lib_add", "data"),
                      Input("lib_clear", "n_clicks"), Input("lib_prev", "n_clicks"), Input("lib_next", "n_clicks"),
                      Input("lib_tick_all", "n_clicks"), Input("lib_untick_all", "n_clicks"),
                      Input("lib_keep", "n_clicks"),
                      State("lib_ids", "value"), State("lib_hits", "options"), State("lib_pos", "value"),
                      State({"type": "lib_tick", "key": ALL}, "value"), prevent_initial_call=True)
        def lib_edit(hit, _a, added, _c, _p, _n, _ta, _ua, _k, text, hits, pos, ticks):
            """Add a picked match, every match or opened stick files (the first one added becomes
            current, unticked); empty the list; keep only the ticked entries; step the current entry;
            tick or untick them all."""
            trig, keep = ctx.triggered_id, no_update
            specs = lib_specs({"lib_ids": text})
            n_rows = len(ctx.outputs_list[3])
            same = [no_update] * n_rows              # a wildcard output takes one value per row
            if trig == "lib_clear":
                mem["on"].clear()
                mem["scale"].clear()
                return "", None, 1, [[]] * n_rows
            if trig == "lib_keep":
                on = {self.lib_keys.get(s["id"]["key"]) for s, v in zip(ctx.states_list[3], ticks) if v}
                kept = [ln for ln in (text or "").splitlines() if ln.strip() in on]
                if len(kept) == len(specs):
                    return keep, keep, keep, same
                return "\n".join(kept), None, 1, same
            if trig in ("lib_prev", "lib_next"):
                n, p = max(len(specs), 1), lib_pos_of({"lib_pos": pos})
                if p < 1:                                # none highlighted: start at the first or last
                    return keep, keep, (n if trig == "lib_prev" else 1), same
                return keep, keep, ((p - 1 + (-1 if trig == "lib_prev" else 1)) % n) + 1, same
            if trig in ("lib_tick_all", "lib_untick_all"):
                return keep, keep, keep, [["on"] if trig == "lib_tick_all" else []] * n_rows
            items = {"lib_hits": [hit] if hit else [], "lib_add_all": [o["value"] for o in hits or []],
                     "lib_add": (added or {}).get("items", [])}.get(trig, [])
            if not items:
                return keep, (None if hit else keep), keep, same
            new = add_lines(text, items)
            return new, None, lib_specs({"lib_ids": new}).index(items[0]) + 1, same

    # ---- callbacks: save and export --------------------------------------------------------------
    def save_callbacks(self):
        from dash import ALL, Input, Output, State, ctx, no_update
        app, ds = self.app, self.ds

        @app.callback(Output("export_status", "children"), Output("export_req", "data"),
                      Input("save", "n_clicks"), Input("export", "n_clicks"), Input("save_defaults", "n_clicks"),
                      State("export_name", "value"), State("zoom", "data"),
                      State({"type": "lib_tick", "key": ALL}, "value"),
                      State({"type": "lib_fac", "key": ALL}, "value"),
                      *[State(c, "value") for c in CONTROLS], prevent_initial_call=True)
        def save_or_export(_s, n_exp, _d, fname, zoom, _t, _f, *vals):
            s = self.gather(vals, zoom, ctx.states_list[2], ctx.states_list[3])
            if ctx.triggered_id == "save_defaults":
                save_user_defaults(s)
                return f"Saved as your defaults ({USER_DEFAULTS})", no_update
            if ctx.triggered_id == "save":
                save_settings(ds.source, s)
                return f"Settings saved to {settings_path(ds.source)}", no_update
            fname = fname or "rietveld.png"
            ext = os.path.splitext(fname)[1].lower().lstrip(".")
            path = os.path.join(ds.home, fname)
            if ext in IMG_FORMATS:
                # rendered by the page's own Plotly (instant, exactly what is on screen)
                fmt = {"jpg": "jpeg"}.get(ext, ext)
                return "Rendering…", {"n": n_exp, "fmt": fmt, "path": path,
                                      "scale": 1.0 if ext == "svg" else float(s["dpi"]) / 96.0,
                                      "dpi": float(s["dpi"])}
            try:
                how = export_figure(build_figure(ds, s), path, s)
            except Exception as e:                # noqa: BLE001
                return f"Export failed: {e}", no_update
            return f"Wrote {fname} via {how}", no_update

        app.clientside_callback(
            """function(req) {
                if (!req) { return window.dash_clientside.no_update; }
                var gd = document.querySelector('#graph .js-plotly-plot');
                return Plotly.toImage(gd, {format: req.fmt, width: gd.layout.width,
                                           height: gd.layout.height, scale: req.scale})
                    .then(function(u) { return {req: req, url: u}; });
            }""",
            Output("export_img", "data"), Input("export_req", "data"), prevent_initial_call=True)

        @app.callback(Output("export_status", "children", allow_duplicate=True),
                      Input("export_img", "data"), prevent_initial_call=True)
        def write_client_image(d):
            if not d or not d.get("url"):
                return "Export failed: no image from the browser"
            try:
                write_data_url(d["url"], d["req"]["path"], d["req"].get("dpi"))
            except OSError as e:
                return f"Export failed: {e}"
            return f"Wrote {os.path.basename(d['req']['path'])} (browser render)"


KEEP = object()          # zoom_from_relayout: leave this range box as it is


def zoom_from_relayout(rd, z, obs_max, ysc):
    """A Plotly relayoutData -> (new zoom or None if unchanged, [x_min, x_max, y_min, y_max] box
    values, KEEP = unchanged). Double-click sends "xaxis.autorange" (autosize) or "xaxis.range":
    [a, b] (reset to the first range drawn) and clears the zoom and every box; a box zoom sends
    "xaxis.range[0]"/"[1]" (and "yaxis.range[0]"/"[1]") and fills the X boxes (Y too when Y max
    does not follow Yobs)."""
    boxes = [KEEP] * 4
    if not rd:
        return None, boxes
    changed = False
    for k, v in rd.items():
        if (re.fullmatch(r"xaxis\d*\.autorange", k) or k == "autosize"
                or (re.fullmatch(r"xaxis\d*\.range", k) and isinstance(v, list))):
            z.pop("x", None)
            z.pop("y", None)
            changed = True
            if k != "autosize":
                boxes = [None] * 4
        elif re.fullmatch(r"yaxis\.autorange", k) or (k == "yaxis.range" and isinstance(v, list)):
            z.pop("y", None)
            changed = True
            boxes[2:] = [None, None]
    k0 = next((k for k in rd if re.fullmatch(r"xaxis\d*\.range\[0\]", k)), None)
    if k0 and k0.replace("[0]", "[1]") in rd:
        z["x"] = [rd[k0], rd[k0.replace("[0]", "[1]")]]
        lo, hi = sorted(z["x"])
        boxes[0], boxes[1] = round(lo, 4), round(hi, 4)
        if obs_max:                               # Y follows Yobs max: drop the box's y extent
            z.pop("y", None)
        changed = True
    if "yaxis.range[0]" in rd:
        z["y"] = [rd["yaxis.range[0]"], rd["yaxis.range[1]"]]
        changed = True
        if not obs_max:                           # show the box's y extent in counts
            boxes[2], boxes[3] = [float(f"{axis_to_y(v, ysc):.4g}") for v in sorted(z["y"])]
    return (z if changed else None), boxes


def run_app(ds, st, port, open_browser):
    RietApp(ds, st).run(port, open_browser)


def open_in_browser(url):
    """Open url in Chrome if installed (else Chromium/Edge, else the system default)."""
    import subprocess
    exe = find_browser()
    if exe:
        try:
            subprocess.Popen([exe, url])
            return
        except OSError:
            pass
    webbrowser.open(url)


def free_port(start):
    for p in range(start, start + 50):
        with socket.socket() as s:
            try:
                s.bind(("127.0.0.1", p))
                return p
            except OSError:
                continue
    raise SystemExit("no free port found")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inp", nargs="?", help="a " + FIT_EXT + " file written by the RP_ macros, the .inp that "
                                           "calls them, or a plain .xy/.xye/.raw pattern; omit for library "
                                           "sticks only")
    ap.add_argument("--lib", nargs="+", metavar="ID", help="library entry ids to overlay as sticks")
    ap.add_argument("--sticks", nargs="+", metavar="FILE", help="stick files (h k l m d 2Th I) to overlay")
    ap.add_argument("--lib-dir", metavar="DIR", help=f"library folder (default ${LIB_ENV})")
    ap.add_argument("--wavelength", type=float, metavar="A",
                    help="wavelength of a plain .xy pattern, or for sticks only (Å)")
    ap.add_argument("--port", type=int, default=8050)
    ap.add_argument("--no-browser", action="store_true")
    ap.add_argument("--export", metavar="FILE", help="write FILE (.png/.svg/.pdf/.jpg/.html) and exit")
    ap.add_argument("--html", metavar="FILE", help="write a static interactive HTML and exit")
    ap.add_argument("--settings", metavar="JSON", help="settings file (default <stem>_rplot.json)")
    ap.add_argument("--preset", choices=list(PRESETS), help="style preset for --export/--html")
    ap.add_argument("--set", nargs="*", metavar="KEY=VALUE",
                    help="override settings, e.g. phase_mode=stacked show=calc,diff,ticks,pie")
    ap.add_argument("--engine", choices=["browser", "kaleido", "matplotlib"], default="browser",
                    help="renderer for --export (default: headless Chrome/Edge; matplotlib is the fallback)")
    ap.add_argument("--list", action="store_true", help="print what was found and exit")
    a = ap.parse_args()
    if not a.inp and not (a.lib or a.sticks):
        ap.error("give an .inp or data file, or --lib/--sticks for library sticks only")

    st = load_settings(a.inp, a.settings)
    if a.lib or a.sticks:
        st["lib_ids"] = "\n".join(list(a.lib or []) + [os.path.abspath(f) for f in a.sticks or []])
        st["lib_on"] = lib_specs(st)                     # given on the command line: all drawn
    if a.lib_dir:
        st["lib_dir"] = os.path.abspath(a.lib_dir)
    if a.preset:
        st.update(PRESETS[a.preset])
        st["preset"] = a.preset
    parse_set(a.set, st)
    wavelength = a.wavelength
    if wavelength is None and not a.inp and a.sticks and not a.lib:   # sticks only, from files
        wavelength = next((lp.lam for lp in (LibPhase.from_tick_file(f) for f in a.sticks) if lp.lam), None)
    try:
        ds = Dataset(a.inp, wavelength=wavelength, lib_dir=lib_dir_of(st))
    except (OSError, ValueError) as e:
        raise SystemExit(f"plot_rietveld: {e}")

    if a.list:
        for i, p in enumerate(ds.patterns):
            ax = {"2theta": f"2theta, lambda {p.lam:.5f} A" if p.lam else "2theta",
                  "tof": "TOF", "other": "unknown x"}[p.axis]
            stats = "".join(f", {k} {p.info[k]:g}" for k in ("r_exp", "r_p", "n_parameters") if k in p.info)
            print(f"{p.name}: {len(p.x)} points, {ax}, Rwp {p.rwp}, GoF {p.gof}{stats}")
            for ph in p.phases:
                print(f"   {ph.name:30s} wt% {fmt_esd(ph.wt, ph.wt_esd):>10s}  {len(ph.d)} reflections"
                      + (f"  {cell_text(ph)}" if cell_text(ph) else ""))
            fb = FigureBuilder(ds, dict(st, pattern=i)) if lib_specs(st) else None
            for lp in (fb.lib if fb else []):
                link = f", linked to {lp.linked.name}" if lp.linked is not None else ""
                n_in = int(((lp.rel > 0) & (lp.rel >= setting(st, "lib_min_rel"))).sum())
                lam = f", simulated at {lp.lam:.5f} A" if lp.lam else ""
                print(f"   library {lp.label:28s} {n_in} sticks in range{lam}{link}")
            for w in p.warnings:
                print("   WARNING", w)
        for e in ds.errors + ds.lib_errors:
            print("ERROR", e)
        return
    if a.export or a.html:
        for out in filter(None, [a.export, a.html]):
            how = export_figure(build_figure(ds, st), out, st, a.engine)
            print(f"wrote {out} ({how})")
        return
    run_app(ds, st, free_port(a.port), not a.no_browser)


if __name__ == "__main__":
    main()
