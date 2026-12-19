#!/usr/bin/env python
"""Interactive multiphase Rietveld plotter for TOPAS (Dash + Plotly).

TOPAS writes the data with the Rietveld_Plot_ macros in topasaid_macros.inc (installed
into TOPAS via local.inc): Rietveld_Plot_Pattern("x.riet") in an xdd, and in each of its
phases Rietveld_Plot_Str("x.riet") (str), Rietveld_Plot_hkl (hkl_Is) or Rietveld_Plot_Phase (any other), write
one plain-text file per xdd: R values, X Yobs Ycalc weighting, then each phase's wt%, cell,
curve and reflections. The older names RP_Pattern, RP_Str, RP_Cell and RP_Phase still work.
read_riet.py (next to this script) reads it; the format is in its docstring.
Give the .riet, or the .inp (its Rietveld_Plot_Pattern calls name the .riet files, one per xdd).

    python rietveld_plotter.py file.riet                  # live app in the browser
    python rietveld_plotter.py file.inp                   # the same, via the .inp
    python rietveld_plotter.py file.riet --export fig.pdf # headless export, saved settings
    python rietveld_plotter.py file.riet --html fig.html  # static interactive HTML
    python rietveld_plotter.py file.riet --list           # show what was found

In the app (Open / import): Open… (file dialog; several .riet files at once), Open folder…
(every .riet in a folder, optionally its subfolders) or a typed file or folder path; the
Model drop-down and ◀ ▶ (or ←/→) step through those files, else the .riet files in the
folder of the file shown.

PXRD library entries (topas-search-match entries or stick files; never part of Ycalc,
the background or the wt% pie), drawn as sticks, hkl tick lanes or both (lib_mode), solid or
dashed (lib_dash); their lanes follow tick_layout and never share one with a refined phase:

    python rietveld_plotter.py fit.inp --lib cod_1010942 usr_3fa9c2
    python rietveld_plotter.py data.xye --lib cod_1010942 --wavelength 1.5406
    python rietveld_plotter.py --lib cod_1010942 cod_9008460          # sticks only
    python rietveld_plotter.py --sticks a.txt b.txt                   # from stick files
    python rietveld_plotter.py fit.riet --peaks fit_peaks.txt         # peak lists

Peak lists (peak_search.py's <stem>_peaks.txt, or 2θ / 2θ I / d I columns with a '# d' line)
are entries of the same list, with no hkl and no LP: peaks found in the pattern shown (their
heights match Yobs) are drawn at their observed heights; others are scaled like library entries.
In the app, Read or find peaks adds files or every *_peaks.txt in a folder, and Find peaks
runs peak_search.py on the pattern shown and writes <stem>_peaks.txt next to it. With
topas-search-match installed, Score entries ranks the listed entries with its screen, and Score
search finds peaks, then scores every match of the library search and adds the best (one entry
per look-alike group, "list best" groups, default 50); both run in a thread (progress on the
button, Stop beside it), reorder the list best first and tick the entries that explain the
pattern. The list shows at most LIB_MAX_ROWS rows. Run Rietveld writes a /topasaid-build job for the ticked entries.

The library folder (holding pxrd_library.sqlite) is --lib-dir, else $TOPAS_SEARCH_LIB. In the
app, Search library (in the PXRD library or peaks block) searches it (id, formula, name, element
symbols 'Ca F', or a chemical system 'Ca-F'; several searches separated by ';'; non-ambient
pressure or temperature is shown with an entry). The highlighted
entry, which ◀ ▶ (or Shift+←/→) move through the list, is drawn with its strongest stick in
view lib_view_pct % (default 50) of the way up the view. Ticked entries stay drawn at their
own scale (a linked refined phase's peaks, else the observed height at their strongest stick,
at least 5% of the strongest peak) times the factor in the box beside them (lib_scale).
Entries given with --lib/--sticks/--peaks start ticked.

Modules: read_riet.py reads the .riet; plot_library.py holds the library entries, stick files
and peak lists (search, load, the entries list); plot_search_match.py the links to
topas-search-match (scoring, ScoreJob) and topasaid (the Run Rietveld job); this file the
figure (FigureBuilder), the settings and the app.

The app is RietApp: a sidebar (Open / import, Display, Rietveld phases (hkl ticks / sticks at the top,
then a tick box, colour box and picker per phase), PXRD library or peaks, Style, Save / export, Run Rietveld,
Help (the user manual, docs/rietveld_plotter_manual.md, shown beside the plot); all closed at
start) and callbacks grouped by what they serve: files and models, the view, the library
list (library_callbacks), peaks (peaks_callbacks), scoring (scoring_callbacks), save and
export, Run Rietveld (rietveld_callbacks).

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
    raise SystemExit(f"rietveld_plotter.py needs plotly and dash ({_e.name} is missing): "
                     "python -m pip install plotly dash")

from read_riet import FIT_EXT, Pattern, Phase, find_outputs, fnum, read_riet, riet_header
# The PXRD library entries and peak lists (plot_library) and the search-match links: Score
# entries, Score search and Write Rietveld job (plot_search_match). Names marked "tests" are not used here
# but are imported so tests can keep calling them as rietveld_plotter.<name>.
from plot_library import (STICK_EXTS, ELEMENTS, LIB_ENV, LIB_MIN_FRAC, LibPhase, PeakPhase,
                          PEAKS_SUFFIX, lib_dir_of, lib_specs, lib_pos_of, lib_current, lib_shown,
                          is_tick_file, is_peak_spec, without, lib_wavelength, search_library,
                          find_peaks_file, load_lib_file, peak_files,
                          conditions_text, lib_catalog, _composition)  # noqa: F401  (tests)
from plot_search_match import (ScoreJob, scorer_dir, instruments, search_match_instrument,
                               data_file_of, write_rietveld_job, lib_cifs)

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
    title_file=["on"],       # ["on"]: a blank Title shows the name of the file plotted (no extension)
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


def file_title(ds, st):
    """The plotted file's name without extension (the pattern's .riet, else the file opened), or ''."""
    if not ds.source:
        return ""
    f = getattr(ds.pattern(st), "file", None) or ds.source
    return os.path.splitext(os.path.basename(f))[0]


def with_title(ds, st):
    """st with the title to draw: the Title box, else (title_file on) the plotted file's name."""
    if st.get("title") or not is_on(st.get("title_file")):
        return st
    return dict(st, title=file_title(ds, st))


# --------------------------------------------------------------------------
# File kinds (the .riet reader, Phase and Pattern are in read_riet.py)
# --------------------------------------------------------------------------
KINDS = {".inp": "inp", FIT_EXT: "fit"}              # anything else is a plain pattern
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
                raise ValueError("no Rietveld_Plot_Pattern(...) call found in the .inp "
                                 "(add Rietveld_Plot_Pattern in the xdd and Rietveld_Plot_Str / Rietveld_Plot_hkl / "
                                 "Rietveld_Plot_Phase in each phase; "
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
        """LibPhase/PeakPhase objects for the ids, stick files and peak lists in st['lib_ids']
        (cached; a file is re-read when it changes; errors in lib_errors)."""
        ldir = lib_dir_of(st) or self.lib_dir
        out, errs, names = [], [], set()
        for spec in lib_specs(st):
            try:
                mtime = os.path.getmtime(spec) if os.path.isfile(spec) else None
            except OSError:
                mtime = None
            key = (ldir, spec, mtime)
            if key not in self._lib_cache:
                try:
                    self._lib_cache[key] = (load_lib_file(spec) if is_tick_file(spec)
                                            else LibPhase.from_db(ldir, spec))
                except (OSError, ValueError) as e:
                    self._lib_cache[key] = str(e)
                except Exception as e:                      # noqa: BLE001 - bad db etc.
                    self._lib_cache[key] = f"{spec}: {e}"
            v = self._lib_cache[key]
            if isinstance(v, str):
                errs.append(v)
            elif v.name not in names:
                v.spec = spec                               # the line in lib_ids it came from
                out.append(v)
                names.add(v.name)
        self.lib_errors = errs
        return out


# --------------------------------------------------------------------------
# Figure
# --------------------------------------------------------------------------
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
    """'R_-3_c  a 4.7592(1) c 12.9924(5)  V 254.85(1)  R_Bragg 3.21' from a Rietveld_Plot_Str block,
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
            if getattr(lp, "peaks", False) and lp.match_own(pat):
                # peaks found in this pattern: each stick reaches its observed height
                lp.own, lp.browse, lp.linked = True, False, None
                lp.I = np.where(lp.I > 0, np.clip(lp.height - np.interp(lp.xo, pat.x, pat.bkg), 0.0, None), 0.0)
                mx = lp.I.max() if lp.I.size else 0.0
                lp.rel = 100 * lp.I / mx if mx > 0 else np.zeros_like(lp.I)
                lp.scale = 1.0 if mx > 0 else None
                f = fnum(factors.get(lp.spec)) if isinstance(factors, dict) else None
                if lp.scale is not None and lp.ticked and f is not None and f > 0:
                    lp.scale *= f
                continue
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
        if getattr(ph, "peaks", False):
            src = "peak search of this pattern" if ph.own else "peak list"
            return [f"{self.pname(ph)} ({src})<br>{xname} = {ph.xo[j]:.4f}"
                    + (f"<br>d = {ph.d[j]:.4f} Å" if np.isfinite(ph.d[j]) else "")
                    + (f"<br>height = {ph.height[j]:.4g}" if ph.height is not None else
                       f"<br>I = {ph.i0[j]:.4g}") + f" ({ph.rel[j]:.1f}%)" for j in idx]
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
            far = sorted({f"{lp.lam:.4f}" for lp in self.lib if lp.lam and not getattr(lp, "peaks", False)
                          and abs(lp.lam / pat.lam - 1) > 0.01})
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
    return FigureBuilder(ds, with_title(ds, st)).build()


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
PHASE_SHOW = ("ticks", "sticks")                   # 'show' values set in the Rietveld phases section
HITS_LISTED = 50                                   # search matches in the drop-down (and Add all)
LIB_MAX_ROWS = 200                                 # entry rows shown (the page slows with thousands)
LIB_SEL_KEYS = ("lib_on", "lib_scale")              # set by the per-entry tick and scale boxes
CONTROLS = [k for k in DEFAULTS if k != "zoom" and k not in LIB_SEL_KEYS]   # one sidebar control each
STYLE_KEYS = list(PRESETS["screen"].keys())
FONTS = ["Arial", "Helvetica", "Calibri", "Segoe UI", "Times New Roman", "Georgia",
         "Courier New", "DejaVu Sans"]
OPEN_TYPES = [("Fits and patterns", "*.inp *" + FIT_EXT + " *.xy *.xye *.raw"),
              ("Peak lists", "*" + PEAKS_SUFFIX),
              ("Stick files", " ".join("*" + e for e in STICK_EXTS)), ("All files", "*.*")]
PEAK_TYPES = [("Peak lists", "*" + PEAKS_SUFFIX), ("Text files", "*.txt *.dat *.pks"), ("All files", "*.*")]
_DIALOG = threading.Lock()
HITS_HINT = "type a search above, then pick a match here to add it"
CURRENT_STYLE = {"background": "#ffe8a3", "fontWeight": 600}    # the current library entry in the list

# ←/→ step through the models, Shift+←/→ through the library entries (not while typing). With
# only one model (its arrows hidden) plain ←/→ step the entries too. A focused tick box or button
# does not block the keys; text boxes and radio buttons (which use the arrows themselves) do.
KEYS_JS = """<script>
document.addEventListener('keydown', function (e) {
  if (e.key !== 'ArrowLeft' && e.key !== 'ArrowRight') { return; }
  if (e.ctrlKey || e.altKey || e.metaKey) { return; }
  var t = e.target, tag = ((t && t.tagName) || '').toLowerCase();
  var typ = ((t && t.type) || '').toLowerCase();
  if (tag === 'textarea' || tag === 'select' || (t && t.isContentEditable)) { return; }
  if (tag === 'input' && typ !== 'checkbox' && typ !== 'button' && typ !== 'submit') { return; }
  var dir = (e.key === 'ArrowLeft' ? 'prev' : 'next');
  var shown = function (id) { var b = document.getElementById(id); return (b && b.offsetParent !== null) ? b : null; };
  var b = e.shiftKey ? shown('lib_' + dir) : (shown('model_' + dir) || shown('lib_' + dir));
  if (b) { b.click(); e.preventDefault(); }
});
</script>"""


# Dash 4 makes text and number boxes and closed drop-downs 34 px high; match the browser's
# buttons (about 24 px). The open drop-down lists keep Dash's own option heights.
INPUT_CSS = """<style>
.dash-input-container { height: 24px; vertical-align: middle; }
.dash-input-element { padding-top: 0; padding-bottom: 0; }
.dash-dropdown-trigger { min-height: 22px; padding: 0 8px; }
#help_panel table { border-collapse: collapse; margin: 6px 0; }
#help_panel th, #help_panel td { border-bottom: 1px solid #ddd; padding: 3px 6px; text-align: left;
                                 vertical-align: top; }
#help_panel pre { overflow-x: auto; }
</style>"""


def ask_open_paths(initial_dir, folder=False, title=None, filetypes=None):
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
                                              title=title or "Open every " + FIT_EXT + " file in a folder")
                got = [got] if got else []
            else:
                got = filedialog.askopenfilenames(
                    parent=root, initialdir=initial_dir, filetypes=filetypes or OPEN_TYPES,
                    title=title or "Open a refinement (.inp or " + FIT_EXT + "), pattern, stick files or "
                                   "peak lists (several " + FIT_EXT + ", stick or peak files at once)")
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


MANUAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "docs",
                      "rietveld_plotter_manual.md")
HELP_STYLE = {"display": "block", "width": "460px", "minWidth": "460px", "padding": "10px 14px",
              "overflowY": "auto", "height": "96vh", "borderLeft": "1px solid #ddd",
              "fontFamily": "Segoe UI, Arial", "fontSize": "13px"}
HELP_STYLE_HIDDEN = dict(HELP_STYLE, display="none")


def manual_text():
    """The user manual (docs/rietveld_plotter_manual.md in the skill), or a note if it is missing."""
    try:
        with open(MANUAL, encoding="utf-8") as f:
            return f.read()
    except OSError:
        return (f"The manual was not found ({os.path.normpath(MANUAL)}). It is part of the "
                "topas-inp-writer skill; reinstall the skill, or ask Claude about the Rietveld plotter.")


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
        self.lib_scores = {}                        # entry -> (score text, hover text) from Score
        self.lib_alts = set()                       # look-alikes (slot alternatives) from Score
        self.job = None                             # the scoring thread and its progress
        if not st.get("colors"):
            st["colors"] = colors_text(phase_color_map(ds, st))
        self.app = app = Dash(__name__, title="Rietveld plot")
        app.index_string = (app.index_string.replace("</body>", KEYS_JS + "</body>")
                            .replace("</head>", INPUT_CSS + "</head>"))
        app.layout = html.Div(style={"display": "flex"}, children=[
            self.sidebar(),
            html.Div(style={"padding": "10px", "overflow": "auto", "flex": "1"}, children=[
                dcc.Graph(id="graph", config={"displaylogo": False, "responsive": False,
                                              "toImageButtonOptions": {"format": "svg"}})]),
            self.help_panel(),
            dcc.Store(id="version", data=0),
            dcc.Store(id="zoom", data=st.get("zoom")),
            dcc.Store(id="lib_add"),
            dcc.Store(id="lib_scored"),
            dcc.Interval(id="lib_job_tick", interval=1000, disabled=True),
            dcc.Store(id="open_req"),
            dcc.Store(id="reload_req"),
            dcc.Store(id="export_req"),
            dcc.Store(id="export_img"),
            dcc.Store(id="export_all_req"),
            dcc.Store(id="export_all_img"),
            dcc.Interval(id="tick", interval=2000),
        ])
        self.files_callbacks()
        self.view_callbacks()
        self.library_callbacks()
        self.peaks_callbacks()
        self.scoring_callbacks()
        self.save_callbacks()
        self.rietveld_callbacks()
        self.help_callbacks()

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

    def lib_sel(self, ticks, facs, changed=()):
        """The tick and scale boxes ([{'id', 'value'}] from a wildcard Input/State) -> lib_on, lib_scale.
        lib_mem['on'] is the record of the ticked entries: a tick box changes it only when it is one
        of `changed` (the boxes that triggered the callback), so boxes the page has not redrawn yet
        (a long list, a slow browser) cannot untick what scoring or Tick all just ticked."""
        mem = self.lib_mem
        for d in ticks or []:
            sp = self.lib_keys.get(d["id"]["key"])
            if sp is not None and d["id"]["key"] in changed:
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

    def gather(self, vals, zoom, ticks=None, facs=None, changed=(), show_ph=None):
        """Control values -> settings; a cleared box falls back to the starting value,
        except for keys whose default is blank (ranges, magnify, title, ...). changed: the
        tick boxes that triggered the callback (lib_sel). show_ph: the Rietveld phases section's
        hkl ticks / sticks boxes, part of the 'show' setting."""
        s = dict(zip(CONTROLS, vals), zoom=zoom)
        s["show"] = [v for v in (s.get("show") or []) if v not in PHASE_SHOW] + list(show_ph or [])
        s["lib_on"], s["lib_scale"] = self.lib_sel(ticks, facs, changed)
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
                                               self.style_section(), self.save_section(),
                                               self.rietveld_section(), self.help_section()])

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
                                 title="empty the Model list and the plot (the files are not changed); "
                                       "the next Open fills them again"), style={"marginTop": "4px"}),
            html.Div([html.Button("Refresh", id="refresh", style={"marginRight": "6px"}),
                      dcc.Checklist(id="watch", options=[{"label": " auto-reload on change", "value": "on"}],
                                    value=["on"], style=inline)], style={"marginTop": "4px"}),
        ])

    def display_section(self):
        from dash import dcc, html
        st = self.st
        show = [("calc", "calc"), ("diff", "diff"), ("bkg", "bkg"),    # hkl ticks, sticks: Rietveld phases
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
            dcc.Checklist(id="show", value=[v for v in st["show"] if v not in PHASE_SHOW], inline=True,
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
        return _section("Rietveld phases", [
            _row("Show", dcc.Checklist(id="show_ph", value=[v for v in st["show"] if v in PHASE_SHOW], inline=True,
                                       inputStyle={"marginRight": "3px", "marginLeft": "8px"},
                                       options=[{"label": "hkl ticks", "value": "ticks"},
                                                {"label": "sticks", "value": "sticks"}])),
            _row("Contribution", _dropdown("phase_mode", st["phase_mode"],
                                           [{"label": l, "value": v} for v, l in modes])),
            html.Span("Include and colour", style=HEAD),
            html.Div(id="phase_rows"),
            # the settings themselves, filled from the rows above
            dcc.Checklist(id="phases", options=[], value=[], style={"display": "none"}),
            dcc.Textarea(id="colors", value=st["colors"], style={"display": "none"}),
        ])

    @staticmethod
    def phase_rows(pat, val, cmap):
        """One row per phase: Include tick box and name, then its colour box and picker (wrapping
        onto a second line when the name is long)."""
        from dash import dcc, html
        rows = []
        for p in pat.phases:
            col = cmap.get(p.name, "#000000")
            label = f"{p.name}  ({fmt_esd(p.wt, p.wt_esd)} wt%)" if p.wt is not None else p.name
            rows.append(html.Div(style={"display": "flex", "flexWrap": "wrap", "alignItems": "center",
                                        "gap": "1px 6px", "margin": "2px 0"}, children=[
                dcc.Checklist(id={"type": "ph_tick", "key": p.name}, value=["on"] if p.name in val else [],
                              options=[{"label": label, "value": "on"}], inputStyle={"marginRight": "4px"},
                              style={"flex": "1 1 150px"}),
                html.Div(style={"display": "flex", "gap": "3px", "marginLeft": "auto"}, children=[
                    dcc.Input(id={"type": "ph_hex", "key": p.name}, value=col, debounce=True,
                              style={"width": "70px", **SMALL}),
                    dcc.Input(id={"type": "ph_pick", "key": p.name}, type="color", value=to_hex(col, "#000000"),
                              debounce=0.4, style={"width": "30px", "height": "20px", "padding": "0",
                                                   "border": "none"})])]))
        return rows or _note("No refined phases.")

    def library_section(self):
        from dash import dcc, html
        st = self.st
        return _section("PXRD library or peaks", [
            html.Div([html.Button("Clear peaks", id="lib_clear_peaks",
                                  title="remove the peak lists from the list (their files are kept)"),
                      html.Button("Clear entries", id="lib_clear",
                                  title="remove the library entries and stick files from the list, keeping "
                                        "the peak lists (the library itself is not changed)")],
                     style={"display": "flex", "gap": "4px", "margin": "4px 0 0"}),
            dcc.Checklist(id="lib_show", value=_checked(st.get("lib_show")), style={"marginTop": "4px"},
                          options=[{"label": " show PXRD library entries and peaks", "value": "on"}]),
            html.Span("Read or find peaks", style=HEAD),
            html.Div([html.Button("File…", id="pk_file", title="one or more peak lists"),
                      html.Button("Folder…", id="pk_dir",
                                  title="every *" + PEAKS_SUFFIX + " file in a folder"),
                      dcc.Checklist(id="pk_sub", value=["on"], style={"display": "inline-block"},
                                    options=[{"label": " include subfolders", "value": "on"}])],
                     style={"display": "flex", "flexWrap": "wrap", "gap": "4px", "alignItems": "center",
                            "margin": "3px 0"}),
            html.Div([html.Button("Find peaks", id="pk_find",
                                  title="peak search of the pattern shown (peak_search.py); writes <stem>"
                                        + PEAKS_SUFFIX + " next to it, overwriting an older one"),
                      html.Span("threshold (σ)", style={"marginLeft": "6px", **GREY}),
                      _num("pk_sig", 5.0, 0.5, "52px")],
                     style={"display": "flex", "gap": "4px", "alignItems": "center", "margin": "3px 0"}),
            html.Div(id="pk_status", style={"marginTop": "2px", **GREY}),
            html.Span("Search library", style=HEAD),
            html.Div([dcc.Input(id="lib_query", debounce=0.5, placeholder="e.g. Al2O3, Zn O or Al-O; Ca-F",
                                style={"width": "150px", **SMALL}),
                      html.Button("Add all", id="lib_add_all", title="add every match to the list", disabled=True),
                      html.Button("Score search", id="lib_score_add", disabled=True,
                                  style={} if scorer_dir() else {"display": "none"},
                                  title="About 5-30 s per 1000 matches; the button shows the progress and Stop "
                                        "ends it. Find peaks in the pattern shown (threshold above), then score "
                                        "every match of the search (all of them, not only the first 50) with "
                                        "topas-search-match's screen (Python only, no TOPAS) and add the best to "
                                        "the list, best first, with the entries that explain the pattern ticked: "
                                        "one entry per group of look-alikes (the others are named in its score's "
                                        "hover), the number of groups in 'list best'."),
                      html.Span(title="Score search lists the best this many look-alike groups (the phases "
                                      "that explain the pattern always, even weak ones)",
                                children=[html.Span("list best", style=GREY),
                                          _num("lib_best", 50, 10, "52px")]),
                      html.Span(title="rounds of the screen for Score search and Score entries: each round "
                                      "picks (ticks) the entry that best explains the peaks still unexplained. "
                                      "More rounds can find weaker phases but also pick chance matches",
                                children=[html.Span("rounds", style=GREY),
                                          _num("lib_rounds", 3, 1, "40px")]),
                      html.Button("Stop", id="lib_stop_add", style={"display": "none"},
                                  title="stop scoring (the list is left as it was)")],
                     style={"display": "flex", "flexWrap": "wrap", "gap": "4px", "alignItems": "center"}),
            html.Div("An id, formula, name or chemistry.\n"
                     "Ca+F: CaF2 only; Ca F: CaF2, Ca5(PO4)3F, ...; Ca-F: Ca, CaF2, F2, ...\n"
                     "Wildcards * and ?: icsd_1*, *fluorite*, La?O3; * alone: everything\n"
                     "Several searches separated by ; e.g. Al-O; Zn+O; CaF2",
                     style={**GREY, "whiteSpace": "pre-line"}),
            dcc.Dropdown(id="lib_hits", options=[], placeholder=HITS_HINT, optionHeight=36, style=SMALL),
            html.Span("Entries", style=HEAD),
            html.Div([_arrow("lib_prev", "◀", "previous entry (Shift+←; ← alone with one model). "
                                             "The highlighted entry is drawn part-way up the view"),
                      _num("lib_pos", lib_pos_of(st), 1, "48px"),
                      _arrow("lib_next", "▶", "next entry (Shift+→; → alone with one model). "
                                              "Tick an entry to keep it drawn; the box beside it scales it "
                                              "(1 = automatic)"),
                      html.Button("Tick all", id="lib_tick_all", style={"marginLeft": "6px"}),
                      html.Button("Untick all", id="lib_untick_all"),
                      html.Button("Delete unticked", id="lib_keep",
                                  title="remove the unticked entries from this list (the library itself "
                                        "is not changed)"),
                      html.Button("Score entries", id="lib_score",
                                  style={} if scorer_dir() else {"display": "none"},
                                  title="About 5-30 s per 1000 entries; the button shows the progress "
                                        "and Stop ends it. Runs topas-search-match's screen (Python only, no TOPAS) on "
                                        "the pattern shown with just these library entries: reorders the list "
                                        "best first, ticks the entries that explain the pattern, and shows each "
                                        "entry's score (– = no match). Stick and peak files are not scored."),
                      html.Button("Stop", id="lib_stop", style={"display": "none"},
                                  title="stop scoring (the list is left as it was)"),
                      html.Span(id="lib_score_extras", style={"display": "none"}, children=[
                          html.Button("Clear scores", id="lib_unscore",
                                      title="remove the scores from the list (the order and ticks stay)"),
                          html.Button("Delete look-alikes", id="lib_dedupe",
                                      title="keep the best entry of each group of look-alikes the scoring found "
                                            "(same structure, same lines: shown as 'alternative' in a score's "
                                            "hover) and remove the rest; ticked entries are kept")])],
                     style={"display": "flex", "flexWrap": "wrap", "gap": "4px", "alignItems": "center",
                            "margin": "3px 0"}),
            html.Div(id="lib_rows", style={"maxHeight": "240px", "minHeight": "20px", "overflowY": "auto",
                                           "border": "1px solid #ddd", "padding": "2px 4px", **SMALL}),
            _row("Highlighted (%)", html.Div([_num("lib_view_pct", st.get("lib_view_pct"), 5, NARROW),
                                              html.Span(" of the view height (0 = own scale)", style=GREY)])),
            html.Details(style={"marginTop": "3px"}, children=[
                html.Summary("Edit the list as text", style=GREY),
                _note("Entry ids, or stick-file or peak-list paths, one per line"),
                dcc.Textarea(id="lib_ids", value=st.get("lib_ids") or "",
                             style={"width": "100%", "height": "70px", **SMALL})]),
            _row("Min rel. I (%)", _num("lib_min_rel", st.get("lib_min_rel"), 0.5)),
            _row("Library folder", _text("lib_dir", st.get("lib_dir") or "", placeholder="$" + LIB_ENV)),
            _row("Draw as", _radio("lib_mode", [("sticks", "sticks"), ("lanes", "hkl ticks"), ("both", "both")],
                                   st.get("lib_mode") or DEFAULTS["lib_mode"])),
            _row("Line", _radio("lib_dash", [("solid", "solid"), ("dash", "dashed")],
                                st.get("lib_dash") or DEFAULTS["lib_dash"])),
            html.Div(id="lib_status", style={"marginTop": "4px", **GREY}),
        ])

    def style_section(self):
        from dash import dcc, html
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
            _row("Title", _text("title", st["title"],
                                placeholder=file_title(self.ds, st) if is_on(st.get("title_file")) else "")),
            html.Div(title="a blank Title shows the name of the .riet (or pattern) file plotted",
                     style={"marginLeft": "116px"},
                     children=dcc.Checklist(id="title_file", value=_checked(st.get("title_file")),
                                            options=[{"label": " file name as title when blank", "value": "on"}])),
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
            _sub("Plot Colours"),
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
            html.Button("Export", id="export", style={"marginRight": "6px"}),
            html.Button("Export all models as PNG", id="export_all",
                        title="one PNG per model in the Model list (or the file shown), named after its "
                              ".riet file and saved next to it; current style, zoom and dpi"),
            _note("Extension sets the format: .png .svg .jpg (instant), .pdf (vector, via "
                  "headless Chrome/Edge, ~30 s), .html. Saved next to the data file. "
                  "Export all models: <name>.png next to each .riet of the Model list "
                  "(an existing PNG of that name is replaced)."),
            html.Div(id="export_status", style={"marginTop": "4px", **GREY}),
        ])

    def rietveld_section(self):
        """Run Rietveld: a topasaid job for the ticked library entries; Claude runs it."""
        from dash import dcc, html
        names = instruments()
        inst, slits = search_match_instrument()
        return _section("Run Rietveld", [
            _row("Instrument", _dropdown("rr_inst", inst if inst in [n for n, _ in names] else None,
                                         [{"label": n, "value": n} for n, _ in names])),
            _row("Slits", _radio("rr_slits", [("fixed", "fixed"), ("variable", "variable")], slits)),
            _row("Data file", _text("rr_data", "", placeholder="the pattern's own file")),
            html.Button("Write Rietveld job", id="rr_write", style={"marginTop": "4px"},
                        title="a job for /topasaid-build: Rietveld refinement (quantitative rules) of the "
                              "pattern shown with the ticked library entries; written as "
                              "<data stem>_rietveld_job.json next to the opened file"),
            html.Div(id="rr_status", style={"marginTop": "4px", **GREY}),
            html.Div(id="rr_cmd_row", style={"display": "none"}, children=[
                html.Code(id="rr_cmd", style={"fontSize": "11px", "wordBreak": "break-all"}),
                dcc.Clipboard(target_id="rr_cmd", title="copy the command",
                              style={"display": "inline-block", "marginLeft": "4px", "cursor": "pointer"})]),
        ])

    def help_section(self):
        """Help: the user manual (docs/rietveld_plotter_manual.md), shown beside the plot."""
        from dash import html
        return _section("Help", [
            _note("The user manual: starting the plotter, every control, library search, scoring and "
                  "search-match, saving and exporting, problems. It opens beside the plot."),
            html.Button("Show the manual", id="help_btn", style={"marginTop": "4px"}),
            _note("Claude can explain anything here too: ask it about the Rietveld plotter."),
        ])

    @staticmethod
    def help_panel():
        """The manual, hidden until Help → Show the manual."""
        from dash import dcc, html
        return html.Div(id="help_panel", style=HELP_STYLE_HIDDEN, children=[
            html.Div([html.B("Rietveld plotter manual"),
                      html.Button("Close", id="help_close", style={"float": "right"})],
                     style={"marginBottom": "6px"}),
            dcc.Markdown(manual_text(), link_target="_blank", style={"fontSize": "13px"})])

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
            return None, (f"Added {len(sticks)} file{'s' if len(sticks) > 1 else ''} to the PXRD library or peaks list", sticks)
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
            if trig == "model_clear":                   # empty list and an empty plot
                picked.update(models=None, folder=None, cleared=True)
                try:
                    ds.open(None)
                except Exception as e:                  # noqa: BLE001 - shown in the status line
                    return say(f"Model list cleared; could not close {ds.label}: {e}")
                return ((ver or 0) + 1, "Model list cleared",
                        [{"label": f"{i + 1}: {p.name}", "value": i} for i, p in enumerate(ds.patterns)],
                        ds.label, *self.model_state(), no_update)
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
                return say(f"Added {os.path.basename(target)} to the PXRD library or peaks list", [os.path.abspath(target)])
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
        from dash import ALL, MATCH, Input, Output, State, ctx, no_update
        app, ds, st = self.app, self.ds, self.st

        @app.callback(Output("phases", "options"), Output("phases", "value"), Output("colors", "value"),
                      Output("phase_rows", "children"),
                      Input("version", "data"), Input("pattern", "value"),
                      State("phases", "value"), State("phases", "options"), State("colors", "value"))
        def phase_list(_v, pidx, cur, cur_opts, colors):
            pat = self.pattern_at(pidx)
            names = [p.name for p in pat.phases]
            known = {o["value"] for o in (cur_opts or [])}
            if not cur_opts:                      # first call: saved selection or all
                val = [n for n in names if st.get("phases") is None or n in st["phases"]]
            else:
                val = [n for n in names if n in (cur or []) or n not in known]
            opts = [{"label": p.name, "value": p.name} for p in pat.phases]
            cmap = phase_color_map(ds, {"colors": colors})
            return opts, val, colors_text(cmap), self.phase_rows(pat, val, cmap)

        @app.callback(Output({"type": "ph_hex", "key": MATCH}, "value", allow_duplicate=True),
                      Output({"type": "ph_pick", "key": MATCH}, "value"),
                      Input({"type": "ph_hex", "key": MATCH}, "value"),
                      Input({"type": "ph_pick", "key": MATCH}, "value"), prevent_initial_call=True)
        def phase_colour_sync(text, picked):
            """A phase's colour box and picker follow each other."""
            if isinstance(ctx.triggered_id, dict) and ctx.triggered_id.get("type") == "ph_pick":
                return (picked if picked and picked != to_hex(text) else no_update), no_update
            h = to_hex(text)
            return no_update, (h if h and h != picked else no_update)

        @app.callback(Output("phases", "value", allow_duplicate=True),
                      Output("colors", "value", allow_duplicate=True),
                      Input({"type": "ph_tick", "key": ALL}, "value"),
                      Input({"type": "ph_hex", "key": ALL}, "value"),
                      State("colors", "value"), prevent_initial_call=True)
        def phase_rows_changed(ticks, hexes, colors):
            """The rows' tick boxes and colour boxes -> the phases and colors settings."""
            names = [o["id"]["key"] for o in ctx.inputs_list[0]]
            if not names:
                return no_update, no_update
            cmap = parse_colors(colors)
            for o, h in zip(ctx.inputs_list[1], hexes):
                c = to_hex(h)
                if c:
                    cmap[o["id"]["key"]] = c
            return [n for n, t in zip(names, ticks) if t], colors_text(cmap)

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
                      Input({"type": "lib_fac", "key": ALL}, "value"), Input("show_ph", "value"),
                      *[Input(c, "value") for c in CONTROLS])
        def update(_v, zoom, _t, _f, show_ph, *vals):
            changed = {i["key"] for i in ctx.triggered_prop_ids.values()
                       if isinstance(i, dict) and i.get("type") == "lib_tick"}
            s = self.gather(vals, zoom, ctx.inputs_list[2], ctx.inputs_list[3], changed, show_ph)
            fig = build_figure(ds, s)
            return (fig, {"width": f"{fig.layout.width}px", "height": f"{fig.layout.height}px"},
                    "; ".join(self.library_status(s)))

        @app.callback(Output("title", "placeholder"), Input("version", "data"), Input("pattern", "value"),
                      Input("title_file", "value"))
        def title_hint(_v, pattern, title_file):
            """The Title box shows the file name it stands for while it is blank."""
            return file_title(ds, {"pattern": pattern}) if is_on(title_file) else ""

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
        """The PXRD library status line: only problems (entries that could not be loaded)."""
        ds = self.ds
        ds.library(s)
        return list(ds.lib_errors)

    # ---- callbacks: the PXRD library list ------------------------------------------------------
    def pattern_at(self, pidx):
        """Pattern number pidx of the file shown (the first if blank; the last if past the end),
        or None if it has none."""
        pats = self.ds.patterns
        return pats[min(pidx or 0, len(pats) - 1)] if pats else None

    def lib_folder(self, ldir):
        """The library folder: the one typed in the sidebar, else the one the plotter was opened with."""
        return lib_dir_of({"lib_dir": ldir}) or self.ds.lib_dir

    def library_rows(self, text, ldir, pos):
        """One row per entry: tick box and label (the current entry highlighted), and a scale box
        shown while ticked."""
        from dash import dcc, html
        s = {"lib_ids": text, "lib_pos": pos, "lib_dir": ldir}
        labels = {p.spec: p.label for p in self.ds.library(s)}
        cur, rows, specs = lib_current(s), [], lib_specs(s)
        shown = specs[:LIB_MAX_ROWS] + ([cur] if cur in specs[LIB_MAX_ROWS:] else [])
        for sp in shown:
            k, on = self.lib_key(sp), sp in self.lib_mem["on"]
            rows.append(html.Div(id={"type": "lib_row", "key": k}, style=_row_style(sp == cur), children=[
                dcc.Checklist(id={"type": "lib_tick", "key": k}, value=["on"] if on else [],
                              options=[{"label": labels.get(sp, f"{os.path.basename(sp)} (not loaded)"),
                                        "value": "on"}],
                              style={"flex": "1"}, inputStyle={"marginRight": "4px"}),
                *([html.Span(self.lib_scores[sp][0], title=self.lib_scores[sp][1],
                             style={"margin": "0 4px", **GREY})] if sp in self.lib_scores else []),
                html.Span(title="height factor on the entry's own scale (1 = as found)", children=dcc.Input(
                    id={"type": "lib_fac", "key": k}, type="number", min=0, step=0.1, debounce=True,
                    value=self.lib_mem["scale"].get(sp, 1.0), style=_fac_style(on)))]))
        if len(specs) > len(shown):
            rows.append(_note(f"... and {len(specs) - len(shown)} more entries, not shown (at most "
                              f"{LIB_MAX_ROWS} rows): ◀ ▶ still step through them; Delete unticked or "
                              f"Delete look-alikes shortens the list."))
        return rows or _note("No entries yet: search the library and pick a match or Add all, "
                             "or read or find peaks.")

    def library_callbacks(self):
        """The entries list: search matches, its rows, the highlighted entry, and every edit of it
        (add, clear, keep ticked, delete look-alikes, step, tick all)."""
        from dash import ALL, MATCH, Input, Output, State, ctx, no_update
        app, mem = self.app, self.lib_mem

        @app.callback(Output("lib_hits", "options"), Output("lib_hits", "placeholder"),
                      Input("lib_query", "value"), State("lib_dir", "value"))
        def lib_search(q, ldir):
            """Matches for the search box; the first one is shown in the closed drop-down."""
            if not (q or "").strip():
                return [], HITS_HINT
            try:
                hits = search_library(self.lib_folder(ldir), q, limit=None)   # all: counted once
            except Exception as e:                      # noqa: BLE001 - no library: no matches
                return [], f"No library: {e}"
            if not hits:
                return [], f"No matches for '{q.strip()}'"
            total, hits = len(hits), hits[:HITS_LISTED]
            if total > HITS_LISTED:
                more = f"   (1 of {total}; the first {HITS_LISTED} are listed and added by Add all)"
            else:
                more = f"   (1 of {total}: open the list, or Add all)" if total > 1 else "   (pick it to add)"
            return [{"label": lab, "value": eid} for eid, lab in hits], hits[0][1] + more

        @app.callback(Output("lib_add_all", "disabled"),
                      Output("lib_score_add", "disabled", allow_duplicate=True),
                      Input("lib_query", "value"), prevent_initial_call="initial_duplicate")
        def lib_search_buttons(q):
            """Add all and Score search are greyed out until there is a search."""
            off = not (q or "").strip()
            busy = self.job is not None and self.job.alive
            return off, off or busy

        @app.callback(Output("lib_rows", "children"),
                      Input("lib_ids", "value"), Input("lib_dir", "value"), Input("version", "data"),
                      Input("lib_scored", "data"), State("lib_pos", "value"))
        def lib_rows(text, ldir, _v, _s, pos):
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
                      Input("lib_keep", "n_clicks"), Input("lib_clear_peaks", "n_clicks"),
                      Input("lib_dedupe", "n_clicks"),
                      State("lib_ids", "value"), State("lib_hits", "options"), State("lib_pos", "value"),
                      State({"type": "lib_tick", "key": ALL}, "value"), prevent_initial_call=True)
        def lib_edit(hit, _a, added, _c, _p, _n, _ta, _ua, _k, _cp, _dd, text, hits, pos, ticks):
            """Add a picked match, every match, or files read (the first one added becomes the
            current entry, unticked); Clear entries / Clear peaks; Delete unticked; Delete
            look-alikes (the scoring's alternatives, unless ticked); step the current entry; tick or
            untick them all."""
            trig, keep = ctx.triggered_id, no_update
            specs = lib_specs({"lib_ids": text})
            same = [no_update] * len(ctx.outputs_list[3])     # a wildcard output takes one value per row

            def drop(gone):
                if not gone:
                    return keep, keep, keep, same
                mem["on"] -= gone
                for s in gone:
                    mem["scale"].pop(s, None)
                return without(specs, gone), None, 1, same

            if trig == "lib_clear":                     # Clear entries: the peak lists stay
                return drop({s for s in specs if not is_peak_spec(s)})
            if trig == "lib_clear_peaks":
                return drop({s for s in specs if is_peak_spec(s)})
            if trig == "lib_dedupe":
                return drop({s for s in specs if s in self.lib_alts and s not in mem["on"]})
            if trig == "lib_keep":                      # the record, not the boxes: rows past
                return drop({s for s in specs if s not in mem["on"]})   # LIB_MAX_ROWS have none
            if trig in ("lib_prev", "lib_next"):
                n, p = max(len(specs), 1), lib_pos_of({"lib_pos": pos})
                if p < 1:                                # none highlighted: start at the first or last
                    return keep, keep, (n if trig == "lib_prev" else 1), same
                return keep, keep, ((p - 1 + (-1 if trig == "lib_prev" else 1)) % n) + 1, same
            if trig in ("lib_tick_all", "lib_untick_all"):
                if trig == "lib_tick_all":
                    mem["on"] |= set(specs)
                else:
                    mem["on"] -= set(specs)
                return keep, keep, keep, [["on"] if trig == "lib_tick_all" else []] * len(same)
            items = {"lib_hits": [hit] if hit else [], "lib_add_all": [o["value"] for o in hits or []],
                     "lib_add": (added or {}).get("items", [])}.get(trig, [])
            if not items:
                return keep, (None if hit else keep), keep, same
            new = add_lines(text, items)
            return new, None, lib_specs({"lib_ids": new}).index(items[0]) + 1, same

    def peaks_callbacks(self):
        """Read or find peaks: the peak lists found join the entries list (through lib_add)."""
        from dash import Input, Output, State, ctx, no_update
        ds = self.ds

        @self.app.callback(Output("lib_add", "data", allow_duplicate=True), Output("pk_status", "children"),
                           Input("pk_file", "n_clicks"), Input("pk_dir", "n_clicks"), Input("pk_find", "n_clicks"),
                           State("pk_sub", "value"), State("pk_sig", "value"), State("pattern", "value"),
                           prevent_initial_call=True)
        def read_peaks(_f, _d, _p, sub, sig, pidx):
            """Read or find peaks: read files (or every *_peaks.txt in a folder) or Find peaks in the pattern shown;
            the files join the entries list (the first becomes the highlighted entry)."""
            trig = ctx.triggered_id
            if trig == "pk_find":
                try:
                    path, n = find_peaks_file(self.pattern_at(pidx), fnum(sig) or 5.0)
                except Exception as e:                  # noqa: BLE001 - shown in the status line
                    return no_update, f"Find peaks failed: {e}"
                return {"items": [path], "t": time.time()}, f"Found {n} peaks: wrote {path}"
            try:
                got = ask_open_paths(ds.home, folder=trig == "pk_dir", filetypes=PEAK_TYPES,
                                     title=("Read every *" + PEAKS_SUFFIX + " file in a folder" if trig == "pk_dir"
                                            else "Read peak lists"))
            except Exception as e:                      # noqa: BLE001 - no Tk on this machine
                return no_update, f"No file dialog here ({e}); paste paths under 'Edit the list as text'."
            if not got:
                return no_update, no_update
            if trig == "pk_dir":
                files = peak_files(got[0], is_on(sub))
                if not files:
                    return no_update, (f"No *{PEAKS_SUFFIX} files in {got[0]}"
                                       + (" or its subfolders" if is_on(sub) else ""))
            else:
                files = [os.path.abspath(p) for p in got]
            return ({"items": files, "t": time.time()},
                    f"Added {len(files)} peak list{'s' if len(files) > 1 else ''}")

    def scoring_callbacks(self):
        """Score entries and Score search (a ScoreJob thread; a 1 s timer shows its progress on the button
        pressed and puts the result in the list when it is done), Stop, and Clear scores."""
        from dash import ALL, Input, Output, State, ctx, no_update
        app, mem = self.app, self.lib_mem
        hide = {"display": "none"}

        @app.callback(Output("lib_job_tick", "disabled"),
                      Output("lib_score", "disabled", allow_duplicate=True),
                      Output("lib_score_add", "disabled", allow_duplicate=True),
                      Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_score", "n_clicks"), Input("lib_score_add", "n_clicks"),
                      State("lib_query", "value"), State("lib_ids", "value"), State("lib_dir", "value"),
                      State("pattern", "value"), State("pk_sig", "value"), State("lib_best", "value"),
                      State("lib_rounds", "value"), prevent_initial_call=True)
        def lib_score_start(_s, _a, q, text, ldir, pidx, sig, best, rounds):
            """Score entries: the listed entries. Score search: Find peaks with the threshold given,
            then every match of the search with the listed entries (the screen uses the same
            threshold); the peaks join the list at the top, unticked; of the matches only the
            best `best` look-alike groups are listed (one entry each)."""
            refuse = lambda msg: (no_update, no_update, no_update, msg)      # noqa: E731
            if self.job and self.job.alive:
                return refuse("Scoring is already running.")
            pat, lib = self.pattern_at(pidx), self.lib_folder(ldir)
            specs, first, note, sig_mult = lib_specs({"lib_ids": text}), [], "", None
            keep, nbest = list(specs), None
            if ctx.triggered_id == "lib_score_add":
                if not (q or "").strip():
                    return refuse("Score search: type a search (e.g. Zr-Mo-O, or Al-O; Zn-O) under "
                                  "Search library first.")
                try:
                    hits = search_library(lib, q, limit=None)
                except Exception as e:                  # noqa: BLE001 - no library
                    return refuse(f"Score search: no library: {e}")
                if not hits:
                    return refuse(f"Score search: no matches for '{q.strip()}'")
                nbest = max(1, int(fnum(best) or 50))
                sig_mult = fnum(sig) or 5.0
                try:
                    path, n = find_peaks_file(pat, sig_mult)
                    first, note = [os.path.abspath(path)], f" Found {n} peaks ({sig_mult:g} σ)."
                except Exception as e:                  # noqa: BLE001 - scoring goes on without the list
                    note = f" (Find peaks failed: {e})"
                specs = lib_specs({"lib_ids": add_lines(text, first + [eid for eid, _ in hits])})
            self.job = ScoreJob(pat, lib, specs, sig_mult, first, note,
                                button="add" if ctx.triggered_id == "lib_score_add" else "score",
                                best=nbest, keep=keep + first,
                                rounds=min(max(int(fnum(rounds) or 3), 1), 20)).start()
            return False, True, True, ""

        @app.callback(Output("lib_ids", "value", allow_duplicate=True),
                      Output("lib_pos", "value", allow_duplicate=True),
                      Output("lib_scored", "data"), Output("pk_status", "children", allow_duplicate=True),
                      Output({"type": "lib_tick", "key": ALL}, "value", allow_duplicate=True),
                      Output("lib_score_extras", "style"),
                      Output("lib_job_tick", "disabled", allow_duplicate=True),
                      Output("lib_score", "disabled", allow_duplicate=True),
                      Output("lib_score_add", "disabled", allow_duplicate=True),
                      Output("lib_score", "children"), Output("lib_score_add", "children"),
                      Output("lib_stop", "style"), Output("lib_stop_add", "style"),
                      Input("lib_job_tick", "n_intervals"), State("lib_query", "value"), prevent_initial_call=True)
        def lib_score_tick(_n, q):
            """While the job runs: its progress (stage: done/total and seconds) on the button
            pressed, and Stop beside it. When it is done: the list reordered best first, the picks
            ticked (the tick boxes are set here too, so the redraw that the reorder triggers sees
            them), the scores shown."""
            job, keep = self.job, [no_update] * len(ctx.outputs_list[4])
            idle = (True, False, not (q or "").strip(), "Score entries", "Score search", hide, hide)
            if job is None:
                return (no_update,) * 4 + (keep, no_update) + idle
            if job.alive:
                lab = f"{job.label or 'starting'} ({job.elapsed})"
                buttons = ("Score entries", lab, hide, {}) if job.button == "add" else (lab, "Score search", {}, hide)
                return (no_update,) * 4 + (keep, no_update, False, True, True) + buttons
            self.job = None
            if job.error:
                return (no_update,) * 3 + (job.error, keep, no_update) + idle
            _, ticked, info, note, alts = job.result
            self.lib_scores, self.lib_alts = info, set(alts)
            mem["on"] = set(ticked)
            rows = [self.lib_keys.get(o["id"]["key"]) for o in ctx.outputs_list[4]]
            return (("\n".join(job.order()), 1, time.time(),
                     f"{note} ({job.elapsed}). Hover a score for its details.{job.note}",
                     [["on"] if sp in mem["on"] else [] for sp in rows], {"display": "inline-flex", "gap": "4px"})
                    + idle)

        @app.callback(Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_stop", "n_clicks"), Input("lib_stop_add", "n_clicks"), prevent_initial_call=True)
        def lib_score_stop(_s, _a):
            if self.job:
                self.job.stop()
                return "Stopping…"
            return no_update

        @app.callback(Output("lib_scored", "data", allow_duplicate=True),
                      Output("lib_score_extras", "style", allow_duplicate=True),
                      Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_unscore", "n_clicks"), prevent_initial_call=True)
        def lib_unscore(_n):
            self.lib_scores, self.lib_alts = {}, set()
            return time.time(), hide, ""

    # ---- callbacks: Run Rietveld --------------------------------------------------------------------
    def rietveld_callbacks(self):
        """Write Rietveld job: a /topasaid-build job for the ticked library entries."""
        from dash import Input, Output, State
        ds, mem = self.ds, self.lib_mem

        @self.app.callback(Output("rr_status", "children"), Output("rr_cmd", "children"),
                           Output("rr_cmd_row", "style"),
                           Input("rr_write", "n_clicks"), State("rr_inst", "value"), State("rr_slits", "value"),
                           State("rr_data", "value"), State("lib_ids", "value"), State("lib_dir", "value"),
                           State("pattern", "value"), prevent_initial_call=True)
        def rr_write(_n, inst, slits, data, text, ldir, pidx):
            refuse = lambda msg: (msg, "", {"display": "none"})                 # noqa: E731
            pat = self.pattern_at(pidx)
            data = (data or "").strip().strip('"') or (data_file_of(pat, ds.inp) if pat else None)
            if not data or not os.path.isfile(data):
                return refuse("No data file: type its path under Data file." if not data
                              else f"No such data file: {data}")
            if not inst:
                return refuse("Pick the instrument.")
            ids = [s for s in lib_specs({"lib_ids": text}) if s in mem["on"] and not is_tick_file(s)]
            if not ids:
                return refuse("Tick the library entries to refine first (stick and peak files cannot be refined).")
            try:
                cifs = lib_cifs(self.lib_folder(ldir), ids)
            except Exception as e:                      # noqa: BLE001 - no library
                return refuse(f"No library: {e}")
            missing = [i for i in ids if i not in cifs]
            if missing:
                return refuse(f"No CIF in the library for {', '.join(missing)}")
            needs = dict(instruments()).get(inst)
            lam = getattr(pat, "lam", None) if needs else None
            if needs and not lam:
                return refuse(f"{inst} needs a wavelength, and the pattern shown has none.")
            path = write_rietveld_job(ds.home, os.path.abspath(data), inst, slits, [cifs[i] for i in ids], lam)
            return (f"Wrote {path} ({len(ids)} phase{'s' if len(ids) > 1 else ''}). Paste this into "
                    "Claude to build and run the refinement:", f'/topasaid-build "{path}"', {"marginTop": "2px"})

    def help_callbacks(self):
        """Show the manual beside the plot, or hide it."""
        from dash import Input, Output, State, ctx

        @self.app.callback(Output("help_panel", "style"), Output("help_btn", "children"),
                           Input("help_btn", "n_clicks"), Input("help_close", "n_clicks"),
                           State("help_panel", "style"), prevent_initial_call=True)
        def help_toggle(_n, _c, style):
            show = ctx.triggered_id == "help_btn" and (style or {}).get("display") == "none"
            return (HELP_STYLE if show else HELP_STYLE_HIDDEN), ("Hide the manual" if show else "Show the manual")

    # ---- callbacks: save and export --------------------------------------------------------------
    def save_callbacks(self):
        from dash import ALL, Input, Output, State, ctx, no_update
        app, ds = self.app, self.ds

        @app.callback(Output("export_status", "children"), Output("export_req", "data"),
                      Input("save", "n_clicks"), Input("export", "n_clicks"), Input("save_defaults", "n_clicks"),
                      State("export_name", "value"), State("zoom", "data"),
                      State({"type": "lib_tick", "key": ALL}, "value"),
                      State({"type": "lib_fac", "key": ALL}, "value"), State("show_ph", "value"),
                      *[State(c, "value") for c in CONTROLS], prevent_initial_call=True)
        def save_or_export(_s, n_exp, _d, fname, zoom, _t, _f, show_ph, *vals):
            s = self.gather(vals, zoom, ctx.states_list[2], ctx.states_list[3], show_ph=show_ph)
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
                how = export_figure(build_figure(ds, s), path, with_title(ds, s))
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

        @app.callback(Output("export_status", "children", allow_duplicate=True),
                      Output("export_all_req", "data"),
                      Input("export_all", "n_clicks"), State("zoom", "data"),
                      State({"type": "lib_tick", "key": ALL}, "value"),
                      State({"type": "lib_fac", "key": ALL}, "value"), State("show_ph", "value"),
                      State("phases", "options"),
                      *[State(c, "value") for c in CONTROLS], prevent_initial_call=True)
        def export_all(n, zoom, _t, _f, show_ph, ph_opts, *vals):
            """Every model of the Model list (else the file shown) -> one figure each, with the
            current settings, rendered to PNG by the page (export_all_img)."""
            s = self.gather(vals, zoom, ctx.states_list[1], ctx.states_list[2], show_ph=show_ph)
            try:
                jobs = self.all_model_figures(s, ph_opts)
            except Exception as e:                # noqa: BLE001 - shown in the status line
                return f"Export all failed: {e}", no_update
            if not jobs:
                return "Export all: no .riet file shown or in the Model list", no_update
            return (f"Rendering {len(jobs)} PNG{'s' if len(jobs) > 1 else ''}…",
                    {"n": n, "scale": float(s["dpi"]) / 96.0, "dpi": float(s["dpi"]), "jobs": jobs})

        app.clientside_callback(
            """async function(req) {
                if (!req || !req.jobs) { return window.dash_clientside.no_update; }
                var out = [];
                var div = document.createElement('div');
                div.style.position = 'absolute'; div.style.left = '-10000px'; div.style.top = '0';
                document.body.appendChild(div);
                try {
                    for (var i = 0; i < req.jobs.length; i++) {
                        var j = req.jobs[i], L = j.fig.layout;
                        try {
                            await Plotly.newPlot(div, j.fig.data, L, {staticPlot: true});
                            var u = await Plotly.toImage(div, {format: 'png', width: L.width,
                                                               height: L.height, scale: req.scale});
                            out.push({path: j.path, url: u});
                        } catch (e) { out.push({path: j.path, error: String(e)}); }
                        Plotly.purge(div);
                    }
                } finally { document.body.removeChild(div); }
                return {n: req.n, dpi: req.dpi, images: out};
            }""",
            Output("export_all_img", "data"), Input("export_all_req", "data"), prevent_initial_call=True)

        @app.callback(Output("export_status", "children", allow_duplicate=True),
                      Input("export_all_img", "data"), prevent_initial_call=True)
        def write_all_images(d):
            if not d or not d.get("images"):
                return "Export all failed: no images from the browser"
            done, bad = [], []
            for im in d["images"]:
                try:
                    if im.get("error"):
                        raise RuntimeError(im["error"])
                    write_data_url(im["url"], im["path"], d.get("dpi"))
                    done.append(im["path"])
                except Exception as e:            # noqa: BLE001 - reported per file
                    bad.append(f"{os.path.basename(im['path'])}: {e}")
            where = os.path.dirname(done[0]) if done and len({os.path.dirname(p) for p in done}) == 1 \
                else "next to each .riet"
            msg = f"Wrote {len(done)} PNG{'s' if len(done) != 1 else ''} ({where})"
            return msg + ("; failed: " + "; ".join(bad) if bad else "")

    def all_model_figures(self, s, ph_opts):
        """[{'path': <riet folder>/<riet stem>.png, 'fig': plotly JSON}] for every model of the Model
        list, or the file shown when there is no list. Settings s as on screen; a phase unticked on
        screen stays off in every model that has it, other phases are drawn; each title (when the
        Title box is blank) is the model's own file name."""
        import copy
        import json
        import plotly.io as pio
        models, _ = self.models_now()
        paths = [m["path"] for m in models] or ([self.ds.riet] if self.ds.riet else [])
        shown = {o["value"] for o in (ph_opts or [])}
        off = shown - set(s.get("phases") or shown)
        own = os.path.normcase(os.path.abspath(self.ds.source or ""))
        jobs = []
        for p in paths:
            if os.path.normcase(os.path.abspath(p)) == own:
                d = self.ds
            else:
                d = copy.copy(self.ds)                # shares the library cache; own patterns
                d.open(p)
            names = [ph.name for pat in d.patterns for ph in pat.phases]
            st = dict(s, phases=[n for n in names if n not in off])
            fig = build_figure(d, with_title(d, st))
            jobs.append({"path": os.path.splitext(os.path.abspath(p))[0] + ".png",
                         "fig": json.loads(pio.to_json(fig, validate=False))})
        return jobs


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
    ap.add_argument("inp", nargs="?", help="a " + FIT_EXT + " file written by the Rietveld_Plot_ macros, the .inp that "
                                           "calls them, or a plain .xy/.xye/.raw pattern; omit for library "
                                           "sticks only")
    ap.add_argument("--lib", nargs="+", metavar="ID", help="library entry ids to overlay as sticks")
    ap.add_argument("--sticks", nargs="+", metavar="FILE", help="stick files (h k l m d 2Th I) to overlay")
    ap.add_argument("--peaks", nargs="+", metavar="FILE",
                    help="peak lists to overlay: peak_search.py's <stem>" + PEAKS_SUFFIX + ", or 2θ / 2θ I / "
                         "d I columns (with a '# d' line)")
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
    a.sticks = (a.sticks or []) + (a.peaks or []) or None     # both kinds are files in the library list
    if not a.inp and not (a.lib or a.sticks):
        ap.error("give an .inp or data file, or --lib/--sticks/--peaks for sticks only")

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
        wavelength = next((lp.lam for lp in (load_lib_file(f) for f in a.sticks) if lp.lam), None)
    try:
        ds = Dataset(a.inp, wavelength=wavelength, lib_dir=lib_dir_of(st))
    except (OSError, ValueError) as e:
        raise SystemExit(f"rietveld_plotter: {e}")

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
                if getattr(lp, "peaks", False):
                    src = "peak search of this pattern" if lp.own else "peak list"
                    print(f"   peaks   {lp.label:28s} {n_in} peaks in range ({src})")
                    continue
                lam = f", simulated at {lp.lam:.5f} A" if lp.lam else ""
                print(f"   library {lp.label:28s} {n_in} sticks in range{lam}{link}")
            for w in p.warnings:
                print("   WARNING", w)
        for e in ds.errors + ds.lib_errors:
            print("ERROR", e)
        return
    if a.export or a.html:
        for out in filter(None, [a.export, a.html]):
            how = export_figure(build_figure(ds, st), out, with_title(ds, st), a.engine)
            print(f"wrote {out} ({how})")
        return
    run_app(ds, st, free_port(a.port), not a.no_browser)


if __name__ == "__main__":
    main()
