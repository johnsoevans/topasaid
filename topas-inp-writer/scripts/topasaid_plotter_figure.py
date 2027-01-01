#!/usr/bin/env python
"""Part of topasaid_plotter.py: what the plot draws, without the app (no Dash here).

- The settings every plot reads: DEFAULTS (one entry per panel control, with its meaning) and
  the style PRESETS; setting() and is_on() read them.
- The colours, and text helpers (chemical formula subscripts, value(esd)).
- FigureBuilder: one pattern with its fit, difference, phases, hkl ticks, PXRD library entries,
  peak lists and wt% pie (build_figure).
- MultiFigureBuilder: several patterns as an overlay, a waterfall or a surface (2D map)
  (build_multi_figure); screen_points thins each curve to what the screen can show. The Trends
  grid (topasaid_plotter_trends.TrendsFigure) builds on it.

The maths on a pattern (background, shift, scale) is in pattern_ops.py.
Import from here, not from topasaid_plotter.py, to avoid loading Dash."""
import functools
import math
import os
import re

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from pattern_ops import BKG_P, BKG_WIDTH, conv_x, scaled, set_bkg_estimate
from read_riet import fnum
from plot_library import ELEMENTS, LIB_MIN_FRAC, lib_shown, lib_specs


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
TUBE_COLORS = {"Cu Kβ": "#d1006c", "W Lα": "#0093b8"}   # lines Find peaks leaves out (pink, teal: in no palette above)
DARK_TEXT_ON = {"#f2a600", "#ee7fac", "#00b894"}   # pie labels in black on these

# Dark theme (theme = dark; the light theme above is untouched): background and text, and the
# built-in colours that vanish on a dark background swapped for lighter ones. A colour the user
# typed is kept as it is.
DARK_BG = "#1b1d21"
DARK_INK = "#e4e4e4"
DARK_SWAP = {OBS_COLOR: "#6ea8ff", CALC_COLOR: "#ff6464", DIFF_COLOR: "#a0a0a0", BKG_COLOR: "#b4b4b4",
             INK: DARK_INK, "#008a17": "#3cc45a", "#a23bb8": "#cf86e3", "#8c564b": "#c9907f",
             "#6a4ce2": "#9d8bf5", "#000000": DARK_INK, "black": DARK_INK}


def is_dark(st):
    """Whether settings st ask for the dark theme."""
    return (st or {}).get("theme") == "dark"


def export_settings(st):
    """The settings an export is drawn with: light, unless the theme is dark and export_dark is on."""
    return dict(st, theme="light") if is_dark(st) and not is_on(st.get("export_dark")) else st


def theme_color(c, dark):
    """A colour as drawn in the theme: in dark, built-in colours too dark to see are swapped."""
    if not dark or not isinstance(c, str):
        return c
    return DARK_SWAP.get(c.strip().lower(), c)

PT2PX = 96.0 / 72.0
MM2PX = 96.0 / 25.4

PRESETS = {
    "screen": dict(width_mm=260, height_mm=150, font_family="Arial", font_pt=12,
                   tick_pt=10, legend_pt=10, label_pt=10, line_pt=1.0, marker_pt=3.0,
                   tickline_pt=1.0, stick_pt=2.0),
    "journal-single": dict(width_mm=85, height_mm=70, font_family="Arial", font_pt=8,
                           tick_pt=7, legend_pt=6.5, label_pt=6.5, line_pt=0.6, marker_pt=0.9,
                           tickline_pt=0.6, stick_pt=0.6),
    "journal-double": dict(width_mm=175, height_mm=100, font_family="Arial", font_pt=9,
                           tick_pt=8, legend_pt=8, label_pt=8, line_pt=0.75, marker_pt=1.2,
                           tickline_pt=0.75, stick_pt=0.75),
    "presentation": dict(width_mm=254, height_mm=143, font_family="Arial", font_pt=18,
                         tick_pt=15, legend_pt=14, label_pt=14, line_pt=1.8, marker_pt=4.0,
                         tickline_pt=1.8, stick_pt=1.8),
}

TREND_MAX = 24           # most plots in the trends grid (topasaid_plotter_trends.py)

DEFAULTS = dict(
    pattern=0,
    xunit="native",          # native | d | Q
    yscale="linear",         # linear | sqrt | log
    obs_mode="line",         # points | crosses | line | off
    show=["calc", "diff", "ticks", "legend", "legend_ocd", "stats", "subs"],   # also: bkg, sticks, pie, cumchi2
    bkg_mode="include",      # include | subtract
    bkg_est="asls",          # background of a plain pattern (a fit has TOPAS's refined one): asls
                             # (asymmetric least squares, stays under the peaks) | rolling (10th
                             # percentile in a 2° window, as the peak search uses)
    bkg_width=BKG_WIDTH,     # AsLS smoothness: the shortest wiggle (degrees of x) it can follow
    bkg_p=BKG_P,             # AsLS asymmetry: weight of points above the curve (smaller = lower)
    mn_geom="bb",            # Manipulate's sample height: bb (Bragg-Brentano) | cap (capillary)
    mn_radius=217.5,         # ... and the goniometer radius in mm (Bruker D8: 217.5, some 280)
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
    # on/off settings: True / False from the app's switches (older files' ["on"] / []: read with is_on)
    auto_y=False,            # True: Y max = Yobs max in view on every zoom (box-zoom y ignored)
    obs_color=OBS_COLOR, calc_color=CALC_COLOR, diff_color=DIFF_COLOR, bkg_color=BKG_COLOR,
    frame_color=INK,         # plot outline box (and axis tick marks)
    frame_pt=0.75,           # outline box line width
    phase_mode="none",       # none | lines | shaded | fill | stacked | stacked_fill
    fill_alpha=0.3,
    phases=None,             # None = all
    colors="",               # "name = #hex" lines
    preset="screen",
    theme="light",           # light | dark (the plot and the app on screen)
    export_size=False,       # True: the screen plot is drawn at width_mm x height_mm (as exported);
                             # False: at the size of the app's plot area (the app only)
    export_dark=[],          # ["on"]: with theme dark, exports are dark too (else exports are light)
    dpi=600,
    legend_pos="top-right",  # top-right | top-left | outside-right | bottom
    legend_line_pt=1.0,     # legend line symbol thickness (pt; Plotly draws at most 7.5)
    legend_len_pt=24.0,      # legend line symbol length (pt; at least 22.5)
    pie_pos="auto",          # auto (under legend) | top-right | mid-right | top-left | mid-left
    pie_size=0.12,           # pie height as a fraction of the figure width
    title="", xlabel="", ylabel="",
    title_file=True,         # a blank Title shows the name of the file plotted (no extension)
    lib_ids="",              # library entry ids or stick-file paths, one per line
    lib_min_rel=1.0,         # library sticks below this % of the strongest are not drawn/exported
    lib_dir="",              # the library: its file, full or compressed, or folder (blank = the default, else $TOPAS_SEARCH_LIB, else ~/topasaid/pxrd_library)
    lib_show=True,           # draw the library entries and stick files (Search match)
    pk_labels=True,          # write each peak list's positions at the top of its sticks
    label_font="same",       # font of the labels put on the plot by hand (same: font_family; size: label_pt)
    lb_xy=False,             # their text when none is typed: x, y (else x)
    lb_circle=False,         # a filled circle at each labelled point ...
    lb_circle_pt=4.0, lb_circle_color=INK,   # ... its diameter and colour
    lib_mode="sticks",       # sticks (main panel) | lanes (hkl tick lanes) | both
    lib_dash="solid",        # line style of the library sticks (not lanes): solid | dash
    lib_on=[],               # ticked library entries (always drawn)
    lib_scale={},            # ticked entry -> height factor on its automatic scale (absent = 1)
    lib_color={},            # entry -> colour picked in the entries list (absent = lib_colors' palette)
    lib_pos=1,               # the current entry (1-based in the list), drawn ticked or not;
                             # 0 = none highlighted (only ticked entries drawn)
    lib_view_pct=50,         # an unticked current entry: strongest stick in view this % of the way
                             # from the baseline to the top of the view (0 = automatic scale)
    zoom=None,              # mouse zoom: {"unit": xunit, "x": [a, b], "y": [a, b]} in axis units
    # several patterns in one plot (the Multiple patterns section; the app only)
    view="single",           # single | overlay | waterfall | surface (a 2D map: x across, one row each)
                             # | trends (a grid of refined values: the tr_* keys, topasaid_plotter_trends.py)
    mp_var="order",          # what orders and spaces the patterns (waterfall, surface):
                             # order (list order) | first | last (that number in the file name)
    mp_var_label="",         # its axis title, e.g. "T (K)" (blank: "number in file name"; also the
                             # trends x title for the first / last number)
    tr_common=True,          # trends: every plot uses plot 1's x
    tr_file_on=False,        # trends: True = from a results file, else from the .riet files
    tr_file="",              # trends: that file (blank: results.txt beside the .inp)
    tr_n=4,                  # trends: number of plots
    tr_cols=2,               # trends: plots per row
    **{f"tr_{k}_{i}": None for i in range(1, TREND_MAX + 1) for k in ("x", "y1", "y2")},   # per plot (None: default)
    **{f"tr_esd_{i}": False for i in range(1, TREND_MAX + 1)},                               # per plot: esd bars
    **{f"tr_norm_{i}": False for i in range(1, TREND_MAX + 1)},                              # per plot: ÷ first value
    mp_show="calc",          # obs | calc (Yobs as Observed in Display and style says, + Ycalc as a solid line;
                             # a plain pattern has no Ycalc, so it shows Yobs only either way)
    mp_calc="red",           # Ycalc colour: red (the Calculated colour; red left out of the
                             # distinct colours) | same (the pattern's colour)
    mp_palette="auto",       # auto (distinct while they last, then viridis) | categorical | a series
                             # palette of MP_SERIES: viridis | cividis | plasma | blues | greys
    mp_colour_by="auto",     # what colours the patterns (topasaid_plotter_colours.COLOUR_BY): auto (the palette in
                             # list order) | wt_mixed | wt_main | rwp | gof | nmf_mixed | nmf_main | nmf_rp | clusters
    mp_cmin=None, mp_cmax=None,   # rwp, gof, nmf_rp: the values of the palette's two ends (None: the data's own)
    mp_worst=False, mp_worst_n=5,   # ... only the n patterns with the highest values coloured, over their own range
    mp_cbar=False,           # ... and a colour bar at the right of the plot
    mp_focus=False,          # "grey all but shown and selected": overlay / waterfall: the shown pattern and
                             # the rows selected in the list (2+) in the Observed and Calculated
                             # colours, none thicker, the rest pale grey (MP_FOCUS); surface: the shown
                             # and selected rows in the palette, the rest on a dull grey scale
    mp_ticks="off",          # hkl ticks: off | auto (each in waterfall, off in overlay / surface) |
                             # current (the shown pattern's phases, lanes under the plot) |
                             # each (waterfall: every pattern's, under its own baseline)
    mp_shade="off",          # surface: off | on (a see-through band over each row coloured by mp_colour_by or
                             # in the pattern list; overlay and waterfall draw those colours as lines)
    mp_shade_alpha=0.45,      # its opacity, 0-1
    mp_norm="none",          # none | max (same maximum) | area (same mean intensity)
    mp_offset=10,            # waterfall: % of the tallest pattern between neighbours
    mp_xoffset=0,            # waterfall: % of the x range each pattern sits right of the one below
                             # (negative: left), for a pseudo-3D look; a middle-button drag on the plot
                             # sets both
    mp_labels="auto",        # auto (legend in overlay, end labels in waterfall) | legend | end | off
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
# Text, colours and scales
# --------------------------------------------------------------------------
def link_phase(lp, phases):
    """The refined phase whose phase_name contains the library id (whole word), or None."""
    pat_ = re.compile(rf"(?<![A-Za-z0-9]){re.escape(lp.id)}(?![A-Za-z0-9])", re.I)
    return next((ph for ph in phases if pat_.search(ph.name)), None)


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


@functools.lru_cache(maxsize=4096)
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
    """Value v with its esd e as text, '12.3(4)': two digits when the esd starts with 1; '(?)' when the esd is
    as large as the value; no brackets without an esd."""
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
    """'#rrggbb' with opacity a, as 'rgba(r,g,b,a)'."""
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
    """The colors setting ('name = colour' lines) as {name: '#rrggbb'}; lines without a valid colour are left
    out."""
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


def lib_colors(ds, st, libs):
    """{entry (spec): colour} for the entries list libs (ds.library(st), in list order): the colour
    picked in the list (lib_color), else one set by name in the colors text, else the phase
    palette continued after the refined phases, by list position, so an entry keeps its colour
    whichever others are ticked."""
    nref = len({ph.name for p in ds.patterns for ph in p.phases})
    picked, user = st.get("lib_color") or {}, parse_colors(st.get("colors", ""))
    order = {s: i for i, s in enumerate(lib_specs(st))}
    return {lp.spec: picked.get(lp.spec) or user.get(lp.name)
            or PHASE_COLORS[(nref + order.get(lp.spec, i)) % len(PHASE_COLORS)]
            for i, lp in enumerate(libs)}


def colors_text(cmap):
    """{name: colour} as the colors setting's text (parse_colors reads it)."""
    return "\n".join(f"{n} = {c}" for n, c in cmap.items())


def ssqrt(y):
    """Signed square root: sign(y) √|y|."""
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
    """The x axis title for unit ('native', 'd' or 'Q') and the pattern's own axis."""
    if unit == "d":
        return "d (Å)"
    if unit == "Q":
        return "Q (Å<sup>−1</sup>)"
    return {"2theta": "2θ (°)", "tof": "TOF (µs)"}.get(pat.axis, "X")


def legend_layout(pos, font, item_px=30, dark=False):
    """Plotly's legend settings for the Legend position pos."""
    base = dict(font=font, bgcolor="rgba(27,29,33,0.85)" if dark else "rgba(255,255,255,0.85)", borderwidth=0, traceorder="normal",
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
    """Vertical segments x[i]: y0[i] -> y1[i] as one line trace with gaps (NaN) between them. Arrays, which
    Plotly takes as they are: with hundreds of entries, checking lists value by value took most of a draw."""
    lx, ly = np.full((2, 3 * len(x)), np.nan)
    lx[0::3] = lx[1::3] = x
    ly[0::3], ly[1::3] = y0, y1
    return lx, ly


# --------------------------------------------------------------------------
# What both figures share
# --------------------------------------------------------------------------
def screen_points(X, y, xr, bins):
    """Indices of the points to draw: those in the x range xr (and one beyond each end, so the line
    reaches the frame), reduced to the lowest and highest point of each of `bins` equal x columns
    when there are many more points than columns. The line then looks the same as with every point
    (peak tops and troughs kept) at a size set by the plot width, not by the data."""
    ok = np.isfinite(X)
    inside = np.where(ok & (X >= xr[0]) & (X <= xr[1]))[0]
    if inside.size == 0:
        return inside
    idx = np.arange(max(inside.min() - 1, 0), min(inside.max() + 1, len(X) - 1) + 1)
    idx = idx[ok[idx]]
    if idx.size <= 4 * bins:
        return idx
    span = (xr[1] - xr[0]) or 1.0
    b = np.clip(((X[idx] - xr[0]) / span * bins).astype(int), -1, bins)
    order = np.lexsort((np.nan_to_num(y[idx], nan=-np.inf), b))      # by column, then by y
    bs = b[order]
    edge = bs[1:] != bs[:-1]
    keep = np.concatenate([order[np.r_[True, edge]], order[np.r_[edge, True]], [0, idx.size - 1]])
    return idx[np.unique(keep)]


def x_shifted(pat, x):
    """x as in pat's file -> where Manipulate's shift puts it now."""
    raw = pat._raw["x"] if hasattr(pat, "_raw") else None
    return x if raw is None else x + np.interp(x, raw, pat.x - raw)


def x_in_file(pat, x):
    """x as pat is shown (its own units) -> x in its file, before Manipulate's shift."""
    raw = pat._raw["x"] if hasattr(pat, "_raw") else None
    return x if raw is None else x - np.interp(x, pat.x, pat.x - raw)


def label_text(lb, x, unit, xy):
    """A label's text: its own, else its x (in the units shown; with xy also its counts)."""
    if lb.get("text"):
        return lb["text"]
    y, text = lb["y"], f"{x:.2f}" if unit == "native" else f"{x:.3f}"
    if xy:
        text += f", {y:.0f}" if abs(y) >= 10 else f", {y:.3g}"
    return text


STICK_NEAR = 0.08        # deg 2θ: a library stick's peak is looked for this near its matched place ...
STICK_REACH = 0.2        # ... or this near the stick, for an entry that was not scored


class PlotBase:
    """What FigureBuilder and MultiFigureBuilder share: the style read from the settings (fonts,
    size, line width, outline box), the y transform T, the x units, the x range (mouse zoom, then
    the X range boxes), the ×N magnify marker, the title and the layout.

    thin: send only the points the screen can show (screen_points, one pair per pixel column); off
    for files written by the server (PDF, HTML, --export), which keep every point."""

    def __init__(self, st, unit, thin=True):
        self.st, self.unit = st, unit
        self.ysc = st.get("yscale", "linear")
        self.sub = st.get("bkg_mode") == "subtract"
        self.lw = setting(st, "line_pt") * PT2PX
        self.ms = max(setting(st, "marker_pt") * PT2PX, 1.0)
        self.dark = is_dark(st)
        self.ink = DARK_INK if self.dark else INK
        self.bg = DARK_BG if self.dark else "#ffffff"
        ff = st["font_family"]
        self.font = dict(family=ff, size=setting(st, "tick_pt") * PT2PX, color=self.ink)
        self.tfont = dict(family=ff, size=setting(st, "font_pt") * PT2PX, color=self.ink)
        self.lfont = dict(family=ff, size=setting(st, "legend_pt") * PT2PX, color=self.ink)
        self.axw = max(setting(st, "frame_pt") * PT2PX, 0.5)
        self.c_frame = self.tc(to_hex(st.get("frame_color"), INK))
        self.W = setting(st, "width_mm") * MM2PX
        self.H = setting(st, "height_mm") * MM2PX
        self.bins = int(min(max(self.W * 0.9, 200), 3000)) if thin else 0   # columns for screen_points
        # magnification by mag_f above native x = mag_x
        self.mag_x, self.mag_f = fnum(st.get("mag_x")), fnum(st.get("mag_f")) or 1.0
        self.mag_on = self.mag_x is not None and self.mag_f != 1.0
        self.shapes = [dict(type="rect", xref="paper", yref="paper", x0=0, x1=1, y0=0, y1=1,
                            line=dict(color=self.c_frame, width=self.axw),
                            fillcolor="rgba(0,0,0,0)", layer="above")]
        self.annotations = []
        self.zoom = {}
        # labels put on the plot: where each pattern's points are drawn (lb_place), {key: (pattern as
        # shifted, counts taken off, factor, x step, y step)}, and the labels drawn [(label, x, y, text, y of the text)]
        self.lb_geo, self.lb_drawn = {}, []

    def tc(self, c):
        """A colour as drawn in this theme (theme_color)."""
        return theme_color(c, self.dark)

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

    def conv_refl(self, ph):
        """Reflection positions in the x units shown."""
        return {"d": ph.d, "Q": 2 * np.pi / ph.d}.get(self.unit, ph.xo)

    def x_range(self, auto_x):
        """The x range shown: the mouse zoom (kept only in the units it was made in), else auto_x;
        then the X range boxes."""
        zoom = self.st.get("zoom") or {}
        self.zoom = zoom if zoom.get("unit") == self.unit else {}
        xr = sorted(self.zoom.get("x") or auto_x)
        for i, key in enumerate(("x_min", "x_max")):
            v = fnum(self.st.get(key))
            if v is not None:
                xr[i] = v
        return sorted(xr)

    def mag_marker(self, xb, y):
        """The dotted break line at x = xb (units shown) and its '×N' label at paper height y."""
        if not self.xr[0] < xb < self.xr[1]:
            return
        self.shapes.append(dict(type="line", xref="x", yref="paper", x0=xb, x1=xb, y0=0, y1=1,
                                line=dict(color=self.ink, width=max(self.lw * 1.2, 1.5), dash="dot")))
        right = self.unit in ("native", "Q")       # side that is magnified
        self.annotations.append(dict(xref="x", yref="paper", x=xb, y=y, showarrow=False,
                                     xanchor="left" if right else "right", xshift=4 if right else -4,
                                     text=f"×{self.mag_f:g}", font=self.tfont))

    # ---- labels put on the plot by hand (topasaid_plotter_labels.py)
    def lb_place(self, key, x, y):
        """(x, y) on the axes of counts y at x (pattern key's own, shifted) in the pattern as drawn."""
        pat, off, f, xs, ys = self.lb_geo[key]
        o = np.interp(x, pat.x, off) if np.ndim(off) else off
        v = self.T((y - o) * f * self.mag_at(x))
        return conv_x(pat, x, self.unit) + xs, v * 10 ** ys if self.ysc == "log" else v + ys

    def lb_point(self, key, X, Y):
        """The reverse of lb_place for one point, Y as on the axis (log10 on a log axis): (x, counts)."""
        pat, off, f, xs, ys = self.lb_geo[key]
        shown = conv_x(pat, pat.x, self.unit)
        ok = np.isfinite(shown)
        o = np.argsort(shown[ok])
        x = float(np.interp(X - xs, shown[ok][o], pat.x[ok][o]))
        return x, float(axis_to_y(Y - ys, self.ysc) / float(self.mag_at(x)) / f
                        + (np.interp(x, pat.x, off) if np.ndim(off) else off))

    def lb_room(self, yr):
        """The labels in the x range placed (lb_drawn), and the y range yr (axis units) with its top raised to
        hold them, unless the range was zoomed or typed."""
        size = setting(self.st, "label_pt") * PT2PX
        r = setting(self.st, "lb_circle_pt") * PT2PX / 2 if is_on(self.st.get("lb_circle")) else 0.0
        h = max(self.H * 0.8 * getattr(self, "main_frac", 1.0), 60.0)
        fixed = (self.zoom.get("y") and not is_on(self.st.get("auto_y"))) or fnum(self.st.get("y_max")) is not None
        lo, hi = yr
        for key, labs in (self.st.get("_labels") or {}).items():
            if key not in self.lb_geo:
                continue
            pat = self.lb_geo[key][0]
            for lb in labs:
                x = x_shifted(pat, np.array([lb["x"]]))
                X, Y = (float(v[0]) for v in self.lb_place(key, x, np.array([lb["y"]])))
                if self.ysc == "log":
                    Y = math.log10(Y) if Y > 0 else float("nan")
                if not (np.isfinite(X) and np.isfinite(Y) and self.xr[0] <= X <= self.xr[1]):
                    continue
                text = label_text(lb, X - self.lb_geo[key][3], self.unit, is_on(self.st.get("lb_xy")))
                over = Y if lb.get("exact") else self.lb_over(key, X, Y)
                self.lb_drawn.append((lb, X, Y, text, over))
                tall = (len(re.sub("<[^>]+>", "", text)) * 0.58 * size if lb["rot"] else 1.3 * size) + r + 6
                if not fixed:
                    hi = max(hi, lo + (over - lo) / (1 - min(tall / h, 0.6)))
        return [lo, hi]

    def lb_over(self, key, X, Y):
        """The height (axis units) for the text of a label at (X, Y): above Yobs and Ycalc within a few px of it."""
        pat = self.lb_geo[key][0]
        near = np.abs(conv_x(pat, pat.x, self.unit) + self.lb_geo[key][3] - X) <= (
            6 * (self.xr[1] - self.xr[0]) / max(self.W * 0.85, 200.0))
        calc = getattr(pat, "has_calc", False) and (self.st.get("mp_show") == "calc" if isinstance(self, MultiFigureBuilder)
                                                    else "calc" in self.show)
        for y in [pat.yobs] * bool(pat.has_obs) + [pat.ycalc] * bool(calc):
            top = self.lb_place(key, pat.x[near], y[near])[1]
            top = top[np.isfinite(top)]
            if top.size:
                top = float(top.max())
                Y = max(Y, top if self.ysc != "log" else math.log10(top))
        return Y

    def draw_labels(self, yr):
        """The labels placed by lb_room that lie in the y range yr, and their circles."""
        st = self.st
        shown = [d for d in self.lb_drawn if yr[0] <= d[2] <= yr[1]]
        if not shown:
            return
        r = 0.0
        if is_on(st.get("lb_circle")):
            r = setting(st, "lb_circle_pt") * PT2PX / 2
            Y = np.array([d[2] for d in shown])
            self.fig.add_trace(go.Scatter(
                x=[d[1] for d in shown], y=10 ** Y if self.ysc == "log" else Y, mode="markers", showlegend=False,
                hoverinfo="skip", marker=dict(size=2 * r, symbol="circle",
                                              color=self.tc(to_hex(st.get("lb_circle_color"), INK)))), row=1, col=1)
        family = st.get("label_font")
        font = dict(family=st["font_family"] if family in (None, "", "same") else family,
                    size=setting(st, "label_pt") * PT2PX)
        for lb, x, y, text, over in shown:
            side = {"left": 1, "right": -1}.get(lb["align"], 0)
            beside = r and side and not lb["rot"]       # next to its circle; else above the point
            self.annotations.append(dict(
                xref="x", yref="y", x=x, y=y if beside else min(over, yr[1]), text=text, showarrow=False,
                textangle=-90 if lb["rot"] else 0, font=dict(font, color=self.tc(lb["color"] or INK)), borderpad=0, xanchor=lb["align"],
                yanchor="middle" if beside else "bottom", xshift=side * (r + 2) if beside else 0,
                yshift=0 if beside else r + 2))

    def add_title(self):
        """The Title above the plot, if there is one."""
        if self.st.get("title"):
            self.annotations.append(dict(xref="paper", yref="paper", x=0.5, y=1.0, yanchor="bottom",
                                         xanchor="center", showarrow=False, text=self.st["title"],
                                         font=dict(self.tfont, size=self.tfont["size"] * 1.15), yshift=4))

    def _layout(self, showlegend, right=0.0):
        """Size, fonts, legend, margins (right: extra px, e.g. waterfall names), shapes, annotations."""
        st = self.st
        self.fig.update_layout(
            template="simple_white", width=self.W, height=self.H, font=self.font, showlegend=showlegend,
            legend=legend_layout(st.get("legend_pos", "top-right"), self.lfont,
                                 setting(st, "legend_len_pt") * PT2PX, self.dark),
            margin=dict(l=10, r=10 + right, t=10 + (self.tfont["size"] * 1.8 if st.get("title") else 0), b=10),
            # bars: the sticks' hover areas (_refl_marks); a curve's points win the hover over a bar
            # within hoverdistance, and a stick under a matched peak has the peak's flanks a few px
            # away, so the distance is small (20, Plotly's default: the curve won along the whole stick)
            hovermode="closest", barmode="overlay", hoverdistance=HOVER_PX,
            shapes=self.shapes, annotations=self.annotations,
            plot_bgcolor=self.bg, paper_bgcolor=self.bg,
        )
        if self.dark:       # simple_white's axis lines and hover boxes are dark-on-white
            self.fig.update_xaxes(linecolor=self.ink, zerolinecolor="#555555")
            self.fig.update_yaxes(linecolor=self.ink, zerolinecolor="#555555")
        self.fig.update_xaxes(automargin=True)
        self.fig.update_yaxes(automargin=True)


# legend order: observed/calculated/difference block first, then the phases
RANK = {"Observed": 10, "Calculated": 20, "Difference": 30, "Δ/σ": 30, "Cumulative χ²": 40,
        "Background": 50}
PHASE_RANK0 = 100


class FigureBuilder(PlotBase):
    """Builds the Plotly figure for one pattern from a settings dict.

    Every plotted trace has showlegend=False; the legend is made of legend-only
    traces (one per entry in self.legend) so that every phase is listed whether
    drawn or not, and legend symbols have their own size."""

    def __init__(self, ds, st, thin=True):
        self.ds = ds
        self.pat = pat = ds.pattern(st)
        # Manipulate's subtract and scale (Manipulate.mn_view); the shift is in the pattern already
        self.y_sub, self.y_fac = st.get("_sub", 0.0), st.get("_fac", 1.0)
        super().__init__(st, "native" if pat.axis == "other" else st.get("xunit", "native"), thin)
        set_bkg_estimate(pat, st)
        self.raw, self.pat = pat, scaled(pat, self.y_sub, self.y_fac)
        pat = self.pat
        self.show = set(st.get("show") or [])
        # the entries list's ticked rows and its highlighted one (peak lists too); 'show the entries'
        # hides them all
        self.lib = ([lp.placed(pat) for lp in lib_shown(ds.library(st), st)]
                    if is_on(st.get("lib_show", ["on"])) and lib_specs(st) else [])
        on, by_view = set(st.get("lib_on") or []), pat.has_obs and setting(st, "lib_view_pct") > 0
        for lp in self.lib:
            lp.ticked = lp.spec in on
            lp.browse = by_view and not lp.ticked   # the unticked current entry: scaled to the view
        self.cmap = {k: self.tc(v) for k, v in phase_color_map(ds, st).items()}
        libc = lib_colors(ds, st, self.lib)                 # entries: by list position (or picked)
        for lp in self.lib:
            self.cmap.setdefault(lp.name, self.tc(libc[lp.spec]))
        self.xl = x_label(pat, self.unit)
        self.hov_x = re.sub("<[^>]+>", "", self.xl)
        self.lb_geo[st.get("_lb_key")] = (self.raw, self.raw.bkg if self.sub else self.y_sub, self.y_fac, 0.0, 0.0)

        # x range: mouse zoom (stored with the units it was made in), then the X range boxes
        self.X = self.conv(pat.x)
        # d of each point, for the hover text, when x is 2θ with a known wavelength (d / Q axes show
        # it themselves or convert simply)
        self.d_hover = None
        if self.unit == "native" and pat.axis == "2theta" and pat.lam:
            with np.errstate(divide="ignore", invalid="ignore"):
                self.d_hover = pat.lam / (2 * np.sin(np.radians(pat.x) / 2))
        auto_x = [float(np.nanmin(self.X)), float(np.nanmax(self.X))]
        if not pat.has_obs:                     # sticks only: span the sticks
            xs = np.concatenate([self.conv_refl(lp)[lp.rel > 0] for lp in self.lib] or [np.zeros(0)])
            xs = xs[np.isfinite(xs)]
            if xs.size:
                pad = 0.03 * ((xs.max() - xs.min()) or 1.0)
                auto_x = [float(xs.min() - pad), float(xs.max() + pad)]
        self.xr = self.x_range(auto_x)
        self.vis = (self.X >= self.xr[0]) & (self.X <= self.xr[1])

        sel = st.get("phases")
        self.phases = [p for p in pat.phases if sel is None or p.name in sel]

        self.mf = self.mag_at(pat.x)
        off = pat.bkg if self.sub else 0.0
        self.base = (np.zeros_like(pat.x) if self.sub else pat.bkg) * self.mf   # baseline of phases/sticks
        self.yobs = (pat.yobs - off) * self.mf if pat.has_obs else None
        self.ycalc = (pat.ycalc - off) * self.mf if pat.has_calc else None
        self._lib_scales()

        self.main_y = []        # visible, transformed values that set the automatic y range
        self.pk_cands = []      # peak-list sticks to label (pk_labels): (x, top y, colour) arrays
        self.obs_y = None       # visible, transformed Yobs
        self.legend = []        # legend entries (see add_legend)
        self.drawn = {}         # phase name -> colour, for phases with something drawn

    # --- helpers -------------------------------------------------------------
    def _peak_top(self, y, xo):
        """Highest point of profile y within ±3 data points of each position xo."""
        j = np.searchsorted(self.pat.x, xo)
        return np.array([y[max(k - 3, 0):k + 4].max() for k in j]) if len(j) else np.zeros(0)

    def _matched_top(self, lp, j):
        """Observed height (above background) of the peak that stick j of library entry lp matches.
        The stick stands at the library's position, but the sample's peak can be off it (another
        cell, sample height): with Score's cell scale and displacement for the entry, the highest
        point within STICK_NEAR of where Score matched it, else within STICK_REACH of the stick."""
        pat = self.pat
        x0, reach = float(lp.xo[j]), None
        if pat.axis == "2theta" and pat.lam:
            reach, fit = STICK_REACH, (self.st.get("lib_fit") or {}).get(lp.spec)
            s = pat.lam / (2 * lp.d[j] * (1 + fit[0])) if fit else 2.0
            if s < 1:
                t = np.degrees(np.arcsin(s))
                x0, reach = 2 * t + fit[1] * math.cos(math.radians(t)), STICK_NEAR
        net = pat.yobs - pat.bkg
        if reach is None:                           # not 2θ: the points at the stick
            top = self._peak_top(net, np.array([x0]))
            return float(top[0]) if top.size else 0.0
        a, b = np.searchsorted(pat.x, [x0 - reach, x0 + reach])
        return float(net[a:b].max()) if b > a else 0.0

    def _peak_max(self, ph):
        """Strongest calculated peak of refined phase ph (peak tops at its reflections inside
        the pattern), or None. Used by stick_mode "intensity" and by linked library phases."""
        pat = self.pat
        ia = np.where((ph.xo >= pat.x[0]) & (ph.xo <= pat.x[-1]) & np.isfinite(ph.xo))[0]
        return float(self._peak_top(ph.y, ph.xo[ia]).max()) if len(ia) else None

    def _lib_scales(self):
        """One scale per library phase over the whole pattern (zooming does not rescale):
        linked refined phase -> its strongest calculated peak; observed data -> observed height
        above background of the peak its strongest stick matches (_matched_top), but at least LIB_MIN_FRAC of the
        strongest observed peak (an entry that does not match still shows); no data ->
        strongest = 100. A ticked entry's scale is then multiplied by its lib_scale factor.
        (The unticked current entry is drawn by _browse_sticks, scaled to the view.)"""
        pat = self.pat
        factors, tube = self.st.get("lib_scale") or {}, []
        for lp in self.lib:
            lp.linked = link_phase(lp, pat.phases) if pat.has_calc else None
            lp.scale = None
            own = getattr(lp, "peaks", False) and lp.match_own(self.raw)
            pm = self._peak_max(lp.linked) if lp.linked is not None and not own else None
            if own:
                # peaks found in this pattern: each stick reaches its observed height
                lp.own, lp.browse, lp.linked = True, False, None
                height = (lp.height - self.y_sub) * self.y_fac
                lp.I = np.where(lp.I > 0, np.clip(height - np.interp(lp.xo, pat.x, pat.bkg), 0.0, None), 0.0)
                mx = lp.I.max() if lp.I.size else 0.0
                lp.rel = 100 * lp.I / mx if mx > 0 else np.zeros_like(lp.I)
                lp.scale = 1.0 if mx > 0 else None
                tube += [(lp, q) for q in lp.tube_lists()] if lp.scale else []
            elif pm is not None and lp.I.max() > 0:
                lp.scale = pm / lp.I.max()
            elif pat.has_obs and lp.I.max() > 0:
                j = int(np.argmax(lp.I))
                h = self._matched_top(lp, j)
                lp.scale = max(h, LIB_MIN_FRAC * max(float(np.max(pat.yobs - pat.bkg)), 1.0)) / lp.I[j]
            elif lp.I.max() > 0:
                lp.scale = 100.0 / lp.I.max()
            f = fnum(factors.get(lp.spec)) if isinstance(factors, dict) else None
            if lp.scale is not None and lp.ticked and f is not None and f > 0:
                lp.scale *= f
        for lp, q in tube:                          # the Cu Kβ / W Lα lines left out of a list found here
            q = q.placed(pat)
            q.own, q.browse, q.ticked, q.linked, q.scale = True, False, lp.ticked, None, lp.scale
            height = (q.height - self.y_sub) * self.y_fac
            q.I = np.where(q.I > 0, np.clip(height - np.interp(q.xo, pat.x, pat.bkg), 0.0, None), 0.0)
            q.rel = np.where(q.I > 0, 100.0, 0.0)   # each is drawn, however weak
            self.cmap[q.name] = self.tc(TUBE_COLORS.get(q.tube, INK))
            self.lib.append(q)

    def conv(self, x):
        """Native x -> the x units shown."""
        return conv_x(self.pat, x, self.unit)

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
        """Plotly dash of the library sticks and legend lines (None = solid); lanes stay solid."""
        return LIB_DASH if self.st.get("lib_dash") == "dash" else None

    def lib_idx(self, lp, xs):
        """Indices of lp's sticks to draw: above lib_min_rel and inside the x range shown."""
        return np.where((lp.rel > 0) & (lp.rel >= setting(self.st, "lib_min_rel")) & np.isfinite(xs)
                        & (xs >= self.xr[0]) & (xs <= self.xr[1]))[0]

    def _lane(self, ph, idx, xs, lane, row, width, dash=None):
        """Reflection ticks of ph in tick lane number lane (0 = bottom)."""
        y0, y1 = np.full(len(idx), lane + 0.15), np.full(len(idx), lane + 0.85)
        self._refl_marks(ph, idx, xs[idx], y0, y1, width, row, hover_y=(y0 + y1) / 2, dash=dash)

    def plabel(self, ph):
        """A phase's legend text: its name, and its wt% where there is one."""
        return self.pname(ph) if ph.wt is None else f"{self.pname(ph)}  {fmt_esd(ph.wt, ph.wt_esd)} wt%"

    def hover(self, label, value, d=None):
        """Hover text: the curve, x, (d: its customdata reference, when x is 2θ) and the value."""
        dline = f"<br>d %{{{d}:.5f}} Å" if d else ""
        return f"{label}<br>{self.hov_x} %{{x:.4f}}{dline}<br>{value}<extra></extra>"

    def add(self, row=1, fit=False, **kw):
        """Add a plotted (non-legend) scatter trace. A line over the whole pattern (x is self.X) is
        cut to the points the screen can show (screen_points; its customdata too) unless thin is
        off; markers (Observed points / crosses) and sticks keep every point. fit: a calculated
        curve, drawn only over the points fitted (pat.fit_span, if the pattern has one)."""
        span = getattr(self.pat, "fit_span", None) if fit else None
        if kw.get("x") is self.X and kw.get("mode") == "lines" and (self.bins or span):
            y = np.asarray(kw["y"], dtype=float)
            a, b = span or (0, len(y))
            k = a + (screen_points(self.X[a:b], y[a:b], self.xr, self.bins) if self.bins else np.arange(b - a))
            kw["x"], kw["y"] = self.X[k], y[k]
            if kw.get("customdata") is not None:
                kw["customdata"] = np.asarray(kw["customdata"])[k]
        self.fig.add_trace(go.Scatter(showlegend=False, **kw), row=row, col=1)

    def counts_hover(self, label, counts):
        """(customdata, hovertemplate) showing counts for a curve: none needed when the plotted y
        already is the counts (linear scale, nothing subtracted or magnified)."""
        d = self.d_hover
        if self.ysc == "linear" and not self.sub and not self.mag_on:
            if d is None:
                return None, self.hover(label, "%{y:.4g}")
            return d, self.hover(label, "%{y:.4g}", "customdata")
        if d is None:
            return counts, self.hover(label, "%{customdata:.4g}")
        return (np.column_stack([np.asarray(counts, dtype=float), d]),
                self.hover(label, "%{customdata[0]:.4g}", "customdata[1]"))

    def add_legend(self, name, rank, group=None, color=None, dash=None, marker=None):
        """Legend entry; color None = listed with no symbol. group links it to plotted traces."""
        self.legend.append(dict(name=name, rank=rank, group=group or name,
                                color=color, dash=dash, marker=marker))

    # --- build ---------------------------------------------------------------
    def build(self):
        """Draw every part, in the order they lie on each other, and return the figure."""
        self._rows()
        self._contributions()
        self._sticks()
        self._obs_calc_bkg()
        self._ticks()
        self._difference()
        self._legend()
        self._axes()
        self._pie()
        self._layout("legend" in self.show)
        off = set(self.st.get("_leg_off") or ())    # clicked off in the legend: still listed there, greyed
        if off:
            self.fig.for_each_trace(lambda t: t.update(visible="legendonly") if t.legendgroup in off else None)
        return self.fig

    def _rows(self):
        """Make the figure's panels: main, the hkl lanes (refined phases, then library entries) and the
        difference."""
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
        self.main_frac = 1.0 / sum(hs)              # the main panel's share of the plot height
        self.fig = make_subplots(rows=len(rows), cols=1, shared_xaxes=True, vertical_spacing=0.0,
                                 row_heights=[h / sum(hs) for h in hs])
        self.rows, self.R = rows, {r: i + 1 for i, r in enumerate(rows)}
        self.single, self.tick_lanes = single, n

    def _contributions(self):
        """The phases' calculated curves (phase_mode: lines, shaded, or stacked by wt%)."""
        mode = self.st.get("phase_mode", "none")
        if not self.phases or mode not in ("lines", "shaded", "fill", "stacked", "stacked_fill"):
            return
        X, alpha = self.X, setting(self.st, "fill_alpha")
        if mode in ("stacked", "stacked_fill"):
            cum = self.base.copy()
            self.add(fit=True, x=X, y=self.T(cum), mode="lines", line=dict(width=0), hoverinfo="skip")
            for ph in stack_order(self.phases):
                col = self.cmap[ph.name]
                cum = cum + ph.y * self.mf
                self.add(fit=True, x=X, y=self.T(cum), mode="lines", legendgroup=ph.name,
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
                self.add(fit=True, x=X, y=self.T(self.base), mode="lines", line=dict(width=0),
                         hoverinfo="skip", legendgroup=ph.name)
            self.add(fit=True, x=X, y=self.T(top), mode="lines", legendgroup=ph.name,
                     line=dict(color=col, width=0 if mode == "fill" else self.lw),
                     fill="tonexty" if shade else None, fillcolor=rgba(col, alpha) if shade else None,
                     customdata=ph.y, hovertemplate=self.hover(ph.name, "I %{customdata:.4g}"))
            self.drawn[ph.name] = col
            # with the background subtracted, ignore the zero tails when autoscaling
            keep = (ph.y > 1e-9 * max(ph.y.max(), 1e-30)) | (not self.sub)
            self.main_y.append(self.T(top)[self.vis & keep])

    def refl_text(self, ph, idx):
        """The hover texts of reflections idx of ph (a refined phase, a library entry or a peak list)."""
        xname, name = "2θ" if self.pat.axis == "2theta" else "TOF", self.pname(ph)
        if getattr(ph, "tube", ""):
            return [f"{ph.tube} of the peak at {ph.ka[j]:.4f}: not in the peak list<br>{xname} = {ph.xo[j]:.4f}"
                    f"<br>height = {ph.height[j]:.4g}" for j in idx]
        if getattr(ph, "peaks", False):
            src = "peak search of this pattern" if ph.own else "peak list"
            return [f"{name} ({src})<br>{xname} = {ph.xo[j]:.4f}"
                    + (f"<br>d = {ph.d[j]:.4f} Å" if np.isfinite(ph.d[j]) else "")
                    + (f"<br>height = {ph.height[j]:.4g}" if ph.height is not None else
                       f"<br>I = {ph.i0[j]:.4g}") + f" ({ph.rel[j]:.1f}%)" for j in idx]
        if getattr(ph, "lib", False):
            return [f"{name} (PXRD library)<br>({') ('.join(ph.hkl[j].split(';'))})  M={ph.m[j]}"
                    f"<br>d = {ph.d[j]:.4f} Å<br>{xname} = {ph.xo[j]:.4f}<br>I = {ph.rel[j]:.1f}%" for j in idx]
        return [f"{name}<br>({ph.h[j]} {ph.k[j]} {ph.l[j]})  m={ph.m[j]}<br>d = {ph.d[j]:.4f} Å"
                f"<br>{xname} = {ph.xo[j]:.4f}<br>I = {ph.I[j]:.4g}" for j in idx]

    def _refl_marks(self, ph, idx, x, y0, y1, width, row, hover_y, dash=None):
        """Vertical marks for reflections idx of ph, carrying the hkl hover along their whole
        length: an invisible bar under each mark, STICK_HOVER_PX wide (hovermode 'closest' hovers
        a bar anywhere inside it; a line only at its points). A mark with no foot (y0 not finite:
        zero counts on a log axis) has its hover at hover_y, an invisible marker."""
        col = self.cmap[ph.name]
        lx, ly = segments(x, y0, y1)
        self.add(row=row, x=lx, y=ly, mode="lines", line=dict(color=col, width=width, dash=dash),
                 legendgroup=ph.name, hoverinfo="skip")
        text = np.array(self.refl_text(ph, idx), dtype=object)
        x, y0, y1, hover_y = (np.asarray(v, dtype=float) for v in (x, y0, y1, hover_y))
        bar = np.isfinite(y0) & np.isfinite(y1)
        if bar.any():
            span = abs(self.xr[1] - self.xr[0]) or 1.0
            self.fig.add_trace(go.Bar(
                x=x[bar], y=(y1 - y0)[bar], base=y0[bar], width=STICK_HOVER_PX * span / max(self.W * 0.85, 200.0),
                marker=dict(color=col, opacity=0.0, line=dict(width=0)), showlegend=False,
                legendgroup=ph.name, text=text[bar], textposition="none",
                hovertemplate="%{text}<extra></extra>"), row=row, col=1)
        tip = ~bar & np.isfinite(hover_y)
        if tip.any():
            self.add(row=row, x=x[tip], y=hover_y[tip], mode="markers", legendgroup=ph.name,
                     marker=dict(color=col, size=max(self.ms * 2, 6), opacity=0.0),
                     text=text[tip], hovertemplate="%{text}<extra></extra>")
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
            self._label_cand(lp, xs[idx], y1)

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
            self._label_cand(lp, xs[idx], y1)

    def _label_cand(self, lp, x, y1):
        """Keep a peak list's drawn sticks (x, top) for _peak_labels, when pk_labels is on; Cu Kβ and W Lα
        always, labelled with their names."""
        tube = getattr(lp, "tube", "")
        if (getattr(lp, "peaks", False) and (tube or is_on(self.st.get("pk_labels", ["on"]))) and len(x)
                and lp.name not in (self.st.get("_leg_off") or ())):
            self.pk_cands.append((np.asarray(x, float), np.asarray(y1, float), self.cmap[lp.name], tube))

    def _peak_labels(self, yr):
        """Each peak list's positions, written vertically at the top of its sticks in the stick's
        colour. A label that would overlap a stronger one's is left out (the stick's hover still
        gives the position); one that would run past the top of the view hangs down beside its
        stick instead. Sizes in pixels are estimated from the figure size (width_mm, height_mm)."""
        if not self.pk_cands:
            return
        x = np.concatenate([c[0] for c in self.pk_cands])
        y = np.concatenate([c[1] for c in self.pk_cands])
        col = np.concatenate([[c[2]] * len(c[0]) for c in self.pk_cands])
        tube = np.concatenate([[c[3]] * len(c[0]) for c in self.pk_cands])
        if self.ysc == "log":
            with np.errstate(divide="ignore", invalid="ignore"):
                y = np.log10(y)
        ok = np.isfinite(x) & np.isfinite(y)
        fpx = self.font["size"] * 0.85
        plot_w = max(self.W * 0.85, 200.0)
        for _, lx, *_ in self.lb_drawn:                           # a label put there by hand comes first
            ok &= (tube != "") | (np.abs(x - lx) >= (self.xr[1] - self.xr[0]) * 1.3 * fpx / plot_w)
        x, y, col, tube = x[ok], y[ok], col[ok], tube[ok]
        if not len(x):
            return
        plot_h = max(self.H * 0.8 * getattr(self, "main_frac", 1.0), 100.0)
        dx_min = (self.xr[1] - self.xr[0]) * 1.3 * fpx / plot_w     # one label's width, in x units
        span = (yr[1] - yr[0]) or 1.0
        # start each label above the highest curve drawn near its stick (Yobs, Ycalc), not only
        # above the stick, so the peak's own profile does not cross it
        curves = [self.T(c) for c in (self.yobs, self.ycalc if "calc" in self.show else None) if c is not None]
        if curves:
            cx = np.asarray(self.X, float)
            for i in range(len(x)):
                near = np.abs(cx - x[i]) <= dx_min / 2
                if near.any():
                    top = max(np.nanmax(np.where(near, c, np.nan)) for c in curves)
                    if self.ysc == "log":
                        top = np.log10(top) if top > 0 else np.nan
                    if np.isfinite(top) and top > y[i]:
                        y[i] = top
        kept = []                                                   # Cu Kβ and W Lα, then strongest first
        for i in np.lexsort((-y, tube == "")):
            if all(abs(x[i] - x[j]) >= dx_min for j in kept):
                kept.append(i)
                if len(kept) >= 200:
                    break
        for i in kept:
            text = str(tube[i]) or (f"{x[i]:.3f}" if abs(x[i]) < 10 else f"{x[i]:.2f}")
            h = (len(text) * 0.6 * fpx + 4) / plot_h * span        # the label's height, in y units
            hang = y[i] + h > yr[1]
            self.annotations.append(dict(
                xref="x", yref="y", x=float(x[i]), y=float(min(y[i], yr[1])), text=text, textangle=-90,
                showarrow=False, font=dict(family=self.font["family"], size=fpx, color=col[i]),
                xanchor="left" if hang else "center", yanchor="top" if hang else "bottom",
                xshift=0.3 * fpx if hang else 0, yshift=0 if hang else 4))

    def _obs_calc_bkg(self):
        """The background, observed and calculated curves."""
        st, pat, X = self.st, self.pat, self.X
        listed = "legend_ocd" in self.show
        if not pat.has_obs:                         # sticks only
            return
        if "bkg" in self.show and not self.sub:
            c = self.tc(to_hex(st.get("bkg_color"), BKG_COLOR))
            cd, ht = self.counts_hover("Background", pat.bkg)
            self.add(x=X, y=self.T(pat.bkg * self.mf), mode="lines", legendgroup="Background",
                     line=dict(color=c, width=self.lw), customdata=cd, hovertemplate=ht)
            if listed:
                self.add_legend("Background", RANK["Background"], color=c)
        om = st.get("obs_mode", "line")
        if om != "off":
            c = self.tc(to_hex(st.get("obs_color"), OBS_COLOR))
            if om in ("points", "crosses"):
                kw = dict(mode="markers", marker=dict(
                    color=c, size=self.ms * 2, symbol="circle-open" if om == "points" else "x-thin-open",
                    line=dict(color=c, width=max(self.lw * (0.5 if om == "points" else 0.7), 0.4))))
            else:
                kw = dict(mode="lines", line=dict(color=c, width=self.lw))
            cd, ht = self.counts_hover("Yobs", pat.yobs)
            self.add(x=X, y=self.T(self.yobs), legendgroup="Observed", customdata=cd, hovertemplate=ht, **kw)
            self.obs_y = self.T(self.yobs)[self.vis]
            self.main_y.append(self.obs_y)
            if listed:
                self.add_legend("Observed", RANK["Observed"], color=c, marker=kw.get("marker"))
        if "calc" in self.show and pat.has_calc:
            c = self.tc(to_hex(st.get("calc_color"), CALC_COLOR))
            cd, ht = self.counts_hover("Ycalc", pat.ycalc)
            self.add(fit=True, x=X, y=self.T(self.ycalc), mode="lines", legendgroup="Calculated",
                     line=dict(color=c, width=self.lw), customdata=cd, hovertemplate=ht)
            self.main_y.append(self.T(self.ycalc)[self.vis])
            if listed:
                self.add_legend("Calculated", RANK["Calculated"], color=c)

    def _ticks(self):
        """The hkl marks in the lanes under the plot: refined phases above, library entries below."""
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
            self._lane(lp, self.lib_idx(lp, xs), xs, lane, r, w)     # lanes stay solid
        self.fig.update_yaxes(range=[0, n], row=r, col=1)

    def _difference(self):
        """The difference panel: Yobs−Ycalc or (Yobs−Ycalc)/σ, and the cumulative χ² if shown."""
        if "diff" not in self.R:
            return
        st, pat, X = self.st, self.pat, self.X
        listed = "legend_ocd" in self.show
        rd = self.R["diff"]
        raw = pat.yobs - pat.ycalc
        if getattr(pat, "fit_span", None):          # outside it there is no Ycalc to compare with
            raw[:pat.fit_span[0]] = raw[pat.fit_span[1]:] = 0.0
        sigma = st.get("diff_mode") == "sigma"
        if sigma:                                   # weighting = 1/sigma^2
            dy, name, hov = raw * np.sqrt(np.maximum(pat.w, 0.0)), "Δ/σ", "(Yobs−Ycalc)/σ"
        else:
            dy, name, hov = raw * self.mf, "Difference", "Yobs−Ycalc"
        c = self.tc(to_hex(st.get("diff_color"), DIFF_COLOR))
        self.add(row=rd, fit=True, x=X, y=dy, mode="lines", legendgroup=name, line=dict(color=c, width=self.lw),
                 hovertemplate=self.hover(hov, "%{y:.4g}"))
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
            self.add(row=rd, fit=True, x=X, y=drange[0] + (drange[1] - drange[0]) * 0.96 * cum / tot, mode="lines",
                     legendgroup="Cumulative χ²", line=dict(color=self.ink, width=max(self.lw * 0.9, 0.6)),
                     customdata=100 * cum / tot,
                     hovertemplate=self.hover("cumulative χ²", "%{customdata:.1f}% of total"))
            if listed:
                self.add_legend("Cumulative χ²", RANK["Cumulative χ²"], color=self.ink)

    def _legend(self):
        """Phase entries (all phases of the pattern), then one legend-only trace per entry."""
        phases = self.phases if self.st.get("_kept_only") else self.pat.phases     # (NMF: only components above ..)
        if self.st.get("phase_mode") in ("stacked", "stacked_fill"):
            phases = stack_order(phases)[::-1]         # top of the stack listed first
        for i, ph in enumerate(phases):
            self.add_legend(self.plabel(ph), PHASE_RANK0 + i, group=ph.name, color=self.drawn.get(ph.name))
        for i, lp in enumerate(self.lib):           # library entries after the refined phases
            lab = self.pname(lp) + (" (not in range)" if lp.scale is None else "")
            # the highlighted, unticked entry is drawn after the legend (_browse_sticks): coloured too
            later = (lp.browse and lp.scale is not None and self.lib_mode in ("sticks", "both")
                     and len(self.lib_idx(lp, self.conv_refl(lp))))
            self.add_legend(lab, PHASE_RANK0 + 500 + i, group=lp.name,
                            color=self.drawn.get(lp.name) or (self.cmap[lp.name] if later else None),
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
        """Ranges, titles and ticks of every panel's axes, and what depends on them (the highlighted entry's
        sticks, the peak labels, the magnify marker)."""
        st, ysc, fig = self.st, self.ysc, self.fig
        yr = self.lb_room(self._y_range())
        self._browse_sticks(yr)
        self._peak_labels(yr)
        self.draw_labels(yr)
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
            self.mag_marker(float(self.conv(np.array([self.mag_x]))[0]), 0.88 if "stats" in self.show else 0.97)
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
        self.add_title()

    def _pie(self):
        """wt% pie of every phase of the pattern (independent of the phase selection)."""
        wt_ph = [p for p in self.pat.phases if p.wt is not None]
        if "pie" in self.show and wt_ph:
            cols = [self.cmap[p.name] for p in wt_ph]
            self._draw_pie([p.wt for p in wt_ph], [self.pname(p) for p in wt_ph], cols, [f"{p.wt:.1f}%" for p in wt_ph],
                           [fmt_esd(p.wt, p.wt_esd) for p in wt_ph])
        elif self.st.get("_sq"):                    # semi-quant: the estimate of topasaid_plotter_semiquant
            from semiquant import wt_text
            (rows, old), libc = self.st["_sq"], lib_colors(self.ds, self.st, self.ds.library(self.st))
            rows = [r for r in rows if r[1] >= 0.05]
            self._draw_pie([w for _, w, _ in rows], [n for n, _, _ in rows], [self.tc(libc.get(e, "#888888")) for _, _, e in rows],
                           [wt_text(w) + "%" for _, w, _ in rows], [wt_text(w) for _, w, _ in rows],
                           "Estimate (out of date)" if old else "Estimate", 0.4 if old else 1.0)

    def _draw_pie(self, wts, names, cols, texts, hover, title="", opacity=1.0):
        """A pie in its corner (pie_pos, pie_size): the weights, names, colours, the texts on slices of 8% or more,
        the hover texts; title: a word above it."""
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
        head = self.lfont["size"] * 1.6 / H if title else 0.0           # the title's line
        top -= head
        sh = min(s * W / H, top - main_dom[0] - 0.03)
        if pos.startswith("below") and sh < 0.6 * s * W / H:   # no room under the legend: other corner
            side = "left" if side == "right" else "right"
            top = main_dom[1] - 0.02 - (0.06 if ("stats" in self.show and side == "left") else 0.0) - head
            sh = min(s * W / H, top - main_dom[0] - 0.03)
        sh = max(sh, 0.05)
        sw = sh * H / W
        x0 = 0.98 - sw if side == "right" else 0.02
        tot = sum(wts)
        if title:
            self.annotations.append(dict(x=x0 + sw / 2, y=top, xref="paper", yref="paper", xanchor="center",
                                         yanchor="bottom", showarrow=False, text=title, font=self.lfont))
        self.fig.add_trace(go.Pie(
            values=wts, labels=names, sort=False, opacity=opacity,
            direction="clockwise", marker=dict(colors=cols, line=dict(color=self.bg, width=1.5)),
            text=[t if w / tot >= 0.08 else "" for w, t in zip(wts, texts)],
            textinfo="text", textposition="inside", insidetextorientation="horizontal",
            insidetextfont=dict(family=st["font_family"], size=self.lfont["size"],
                                color=["#0b0b0b" if c in DARK_TEXT_ON or (self.dark and c in DARK_SWAP.values())
                                       else "#ffffff" for c in cols]),
            customdata=hover,
            hovertemplate="%{label}<br>%{customdata} wt%<extra></extra>",
            showlegend=False, domain=dict(x=[x0, x0 + sw], y=[max(top - sh, 0), top])))


def build_figure(ds, st, thin=True):
    """The single-pattern figure, titled with the file name when the Title is blank (with_title).
    thin=False keeps every point (files written by the server: PDF, HTML, --export)."""
    return FigureBuilder(ds, with_title(ds, st), thin).build()


# dashed library sticks (lib_dash): short dashes, small gaps (Plotly's "dash" is 9px,9px)
STICK_HOVER_PX = 6             # width of a stick's (invisible) hover area, px (_refl_marks)
HOVER_PX = 5                   # layout hoverdistance: how near a curve's point the mouse must be
LIB_DASH_PX = (4, 2)
LIB_DASH = f"{LIB_DASH_PX[0]}px,{LIB_DASH_PX[1]}px"


# --------------------------------------------------------------------------
# Several patterns in one plot (view = overlay | waterfall | surface; the app's Multiple pattern
# options section)
# --------------------------------------------------------------------------
MP_SOFT_CAP = 100              # patterns ticked when a list is filled; more draw, with a warning
                               # (82 lab patterns draw quickly)
MP_COLORS = [OBS_COLOR, CALC_COLOR] + PHASE_COLORS     # the validated plot colours (10)
# series palettes: plotly colour scale, start, end (the pale ends left out: they vanish on white)
MP_SERIES = {"viridis": ("Viridis", 0.0, 0.85), "cividis": ("Cividis", 0.0, 0.9),
             "plasma": ("Plasma", 0.0, 0.85), "blues": ("Blues", 1.0, 0.4), "greys": ("Greys", 1.0, 0.4)}


def outline_for(scale):
    """Surface view: the current row's outline colour, read against the map's low end (most of a
    diffraction map): white on a dark low end (viridis, cividis, plasma), near-black on a pale one
    (blues, greys)."""
    import plotly.colors as pc
    try:
        c = pc.get_colorscale(scale)[0][1]
        r, g, b = pc.unlabel_rgb(pc.convert_colors_to_same_type(c, "rgb")[0][0])
    except Exception:                                   # noqa: BLE001 - unknown scale: assume dark
        return "#ffffff"
    return "#ffffff" if 0.299 * r + 0.587 * g + 0.114 * b < 128 else "#1a1a1a"


# dark theme: the dark ends vanish on a dark background, so each series runs from its light end
MP_SERIES_DARK = {"viridis": ("Viridis", 0.2, 1.0), "cividis": ("Cividis", 0.25, 1.0),
                  "plasma": ("Plasma", 0.2, 1.0), "blues": ("Blues", 0.25, 0.7), "greys": ("Greys", 0.0, 0.55)}
# "grey all but shown and selected" (mp_focus): the other patterns in pale greys, so the shown and
# selected ones stand out (overlay, waterfall; surface uses a dull grey scale of its own)
MP_FOCUS = {"greys": ("Greys", 0.6, 0.35)}
MP_FOCUS_DARK = {"greys": ("Greys", 0.45, 0.65)}
MP_PALETTES = [("auto", "auto: distinct, a series above 9-10"), ("categorical", "distinct"),
               ("viridis", "series: viridis (purple-green)"),
               ("cividis", "series: cividis (blue-yellow, colour-blind safe)"),
               ("plasma", "series: plasma (blue-orange; has reds)"),
               ("blues", "series: blues (dark-light)"), ("greys", "series: greys (black-grey)")]


def mp_colors(n, mode, no_red=False, dark=False, focus=False):
    """n line colours: the plot's own distinct colours (without red when Ycalc is drawn red), or a
    series palette (MP_SERIES; auto: distinct while they last, then viridis). dark: the dark theme's
    versions (theme_color, MP_SERIES_DARK). focus: greys run paler (MP_FOCUS: the patterns "grey all
    but shown and selected" greys)."""
    if n <= 0:
        return []
    cats = [c for c in MP_COLORS if not (no_red and c == CALC_COLOR)]
    if mode == "categorical" or (mode not in MP_SERIES and n <= len(cats)):
        return [theme_color(cats[i % len(cats)], dark) for i in range(n)]
    from plotly.colors import sample_colorscale
    series = MP_SERIES_DARK if dark else MP_SERIES
    if focus:
        series = dict(series, **(MP_FOCUS_DARK if dark else MP_FOCUS))
    scale, a, b = series.get(mode, series["viridis"])          # 'sequential' (old) = viridis
    return sample_colorscale(scale, [a + (b - a) * i / max(n - 1, 1) for i in range(n)])


# a number in a file name; a sign counts only where it cannot be a separator: at the start of the
# name or after a space ('scan-01' is 1, 'T_-20C' and 'x -0.5' are negative)
_NUM = re.compile(r"(?:(?<=[\s_])|^)[-+]?\d+(?:\.\d+)?|\d+(?:\.\d+)?")


def name_number(name, which):
    """The first or last number in a file name (its folder and extension left out), or None:
    'run_300K_0012.xye' -> 300 (first), 12 (last); 'scan-01' -> 1 (a hyphen joins, it is not a
    minus sign); 'T_-20C' -> -20."""
    stem = os.path.splitext(os.path.basename(name or ""))[0]
    nums = _NUM.findall(stem)
    if not nums:
        return None
    return float(nums[0] if which == "first" else nums[-1])


def multi_phase_colors(pats, st):
    """Phase name -> colour over the patterns pats: the Colours box's own, else the phase palette in order
    of first appearance (the same name keeps its colour in every file)."""
    user, out = parse_colors(st.get("colors", "")), {}
    for p in pats:
        for ph in p.phases:
            if ph.name not in out:
                out[ph.name] = theme_color(user.get(ph.name, PHASE_COLORS[len(out) % len(PHASE_COLORS)]), is_dark(st))
    return out


class MultiFigureBuilder(PlotBase):
    """One plot of several patterns (items: [{'pat', 'label', 'scale', 'current'}], in list order):
    overlay, waterfall or surface (first item at the bottom), one colour each, the current item
    drawn thicker and on top. Each curve is Yobs (and Ycalc with mp_show = calc) after background
    subtraction, the row's scale, mp_norm and magnify; waterfall offsets are in the y scale shown.
    Phase curves, difference, library entries and the pie are single-view only."""

    def __init__(self, items, st, thin=True):
        items = [it for it in items if it["pat"].has_obs]
        pats = [it["pat"] for it in items]
        super().__init__(st, "native" if any(p.axis == "other" for p in pats) or not pats
                         else st.get("xunit", "native"), thin)
        # mp_var: patterns ordered (and in waterfall / surface spaced) by a number from each file
        # name (item 'v'); list order when off or when any pattern has no number
        vals = [it.get("v") for it in items]
        self.var, self.var_missing = None, False
        if st.get("mp_var", "order") != "order" and items:
            if all(v is not None and math.isfinite(v) for v in vals):
                o = sorted(range(len(items)), key=lambda k: vals[k])
                items = [items[k] for k in o]
                self.var = np.array([vals[k] for k in o], dtype=float)
            else:
                self.var_missing = True
        n = len(items)
        span = float(self.var[-1] - self.var[0]) if self.var is not None and n > 1 else 0.0
        self.pos = ((self.var - self.var[0]) / span * (n - 1)) if span > 0 else np.arange(n, dtype=float)
        self.var_title = st.get("mp_var_label") or "number in file name"
        self.items = items
        self.waterfall = st.get("view") == "waterfall"
        self.xl = x_label(pats[0], self.unit) if pats else "X"
        self.hov_x = re.sub("<[^>]+>", "", self.xl)
        lab = st.get("mp_labels", "auto")
        self.labels = ("end" if self.waterfall else "legend") if lab == "auto" else lab
        self.label_px = 0.0                     # right margin for the waterfall names
        self.wf_info = None                     # waterfall steps, for the middle-button drag in the app
        # phases unticked under Rietveld phases' Include (the list is the shown pattern's phases):
        # left out of every pattern's ticks and of trends; a phase the shown pattern lacks stays in
        sel, cur = st.get("phases"), next((it for it in items if it.get("current")), None)
        self.ph_off = (set() if sel is None or cur is None
                       else {ph.name for ph in cur["pat"].phases} - set(sel))
        self.trace_keys = {}                    # figure trace index -> item 'key' (click to pick)
        self.order_like = None                  # item keys: add the traces in this order (style_step)
        self.order_keys = []                    # item keys in the order their traces were added
        self.raised = [[], []]                  # traces to lie on top: the highlighted, the current's
        self.lie = []                           # every pattern's traces, the lowest first
        self.cbar = None                        # the colour bar: {title, lo, hi, scale} (Colours.apply)
        self.map_n = 1                          # surface: map traces (2: grey, then the coloured rows)

    def curves(self):
        """Per item: X shown, Yobs (and Ycalc) in counts after subtraction, normalisation, scale and
        magnification; 'factor' = normalisation x row scale (Write patterns as shown uses it)."""
        st, out = self.st, []
        show_calc = st.get("mp_show") == "calc"
        for it in self.items:
            p = it["pat"]
            if self.sub:                            # not needed otherwise (slow for many patterns)
                set_bkg_estimate(p, st)
            off = p.bkg if self.sub else fnum(it.get("sub")) or 0.0
            mf = self.mag_at(p.x) if self.mag_on else 1.0
            obs = np.asarray(p.yobs - off, dtype=float)
            calc = np.asarray(p.ycalc - off, dtype=float) if show_calc and p.has_calc else None
            out.append(dict(it, X=conv_x(p, p.x, self.unit), obs=obs, calc=calc, mf=mf, off=off))
        norm = st.get("mp_norm", "none")
        if norm in ("max", "area") and out:
            stat = (lambda y: np.nanmax(y)) if norm == "max" else (lambda y: np.nanmean(y))  # noqa: E731
            vals = [stat(c["obs"]) for c in out]
            good = [v for v in vals if np.isfinite(v) and v > 0]
            ref = max(good) if norm == "max" and good else (float(np.mean(good)) if good else 1.0)
            for c, v in zip(out, vals):
                c["norm"] = ref / v if np.isfinite(v) and v > 0 else 1.0
        for c in out:
            f = c["factor"] = c.get("norm", 1.0) * (fnum(c.get("scale")) or 1.0)
            c["obs"] = c["obs"] * f * c["mf"]
            if c["calc"] is not None:
                c["calc"] = c["calc"] * f * c["mf"]
        return out

    def _x_range(self, curves):
        """The x range: every pattern's whole range, unless zoomed or set (PlotBase.x_range)."""
        xs = [c["X"][np.isfinite(c["X"])] for c in curves]
        xs = [x for x in xs if x.size]
        return self.x_range([float(min(x.min() for x in xs)), float(max(x.max() for x in xs))]
                            if xs else [0.0, 1.0])

    def phase_colors(self):
        """Phase name -> colour over every pattern drawn (multi_phase_colors)."""
        return multi_phase_colors([it["pat"] for it in self.items], self.st)

    def _colour_bar(self, row=1, beside=0.0):
        """The bar of what the patterns are coloured by (self.cbar), at the figure's right edge. Returns the right
        margin it needs, px; beside: that of a bar between it and the plot."""
        if not self.cbar:
            return 0.0
        b, fs = self.cbar, self.lfont["size"]
        self.fig.add_trace(go.Scatter(
            x=[None], y=[None], mode="markers", showlegend=False, hoverinfo="skip",
            marker=dict(color=[b["lo"]], cmin=b["lo"], cmax=b["hi"], colorscale=b["scale"], showscale=True,
                        colorbar=dict(title=dict(text=b["title"], font=self.lfont, side="right"), tickfont=self.font,
                                      thickness=max(fs, 10), outlinewidth=0, xref="container", x=1, xanchor="right",
                                      xpad=6, len=1.0, y=0.5))), row=row, col=1)
        return max(fs, 10) + 3.4 * self.font["size"] + 1.8 * fs + 14 + beside

    def _tick_trace(self, ph, label, y0, y1, row, xs, idx, width, shift=0.0):
        """Reflection marks of ph (indices idx, x in units shown xs) from y0 to y1, with hkl hover;
        drawn shift to the right (a waterfall's x step), the hover giving the true x."""
        col = self.pcol[ph.name]
        lx, ly = segments(xs[idx] + shift, y0, y1)
        self.fig.add_trace(go.Scatter(x=lx, y=ly, mode="lines", showlegend=False, hoverinfo="skip",
                                      line=dict(color=col, width=width)), row=row, col=1)
        text = [f"{label}<br>{ph.name}<br>({ph.h[j]} {ph.k[j]} {ph.l[j]})  {self.hov_x} {xs[j]:.4f}" for j in idx]
        ym = (np.asarray(y0) + np.asarray(y1)) / 2
        self.fig.add_trace(go.Scatter(x=xs[idx] + shift, y=ym, mode="markers", showlegend=False, text=text,
                                      **({"customdata": xs[idx]} if shift else {}),
                                      marker=dict(color=col, size=6, opacity=0.0),
                                      hovertemplate="%{text}<extra></extra>"), row=row, col=1)

    def _in_view(self, ph, shift=0.0):
        """(x of every reflection of ph in the units shown, the indices of those inside the x range), drawn
        shift to the right."""
        xs = self.conv_refl(ph)
        return xs, np.where(np.isfinite(xs) & (xs + shift >= self.xr[0]) & (xs + shift <= self.xr[1]))[0]

    def build(self):
        """The overlay or waterfall (or build_surface's map) as a Plotly figure; sets colors, trace_keys and
        wf_info for the page."""
        if self.st.get("view") == "surface":
            return self.build_surface()
        st = self.st
        curves = self.curves()
        self.xr = xr = self._x_range(curves)
        self.pcol = self.phase_colors()
        n = len(curves)
        calc_red = st.get("mp_calc", "red") == "red"
        shows_calc = any(c["calc"] is not None for c in curves)
        focus = is_on(st.get("mp_focus")) and n > 1
        c_calc = self.tc(to_hex(st.get("calc_color"), CALC_COLOR))
        hi = set()
        if focus:
            # "grey all but shown and selected" (mp_focus): the shown pattern and the rows selected in
            # the list (two or more; one is just the row clicked) drawn as in the single view: Yobs in
            # the Observed colour (or the colour picked for the row), Ycalc in its Calculated colour;
            # every other pattern pale grey (or its picked colour), Ycalc too. No thicker line: the
            # colours mark them
            picked = [i for i, c in enumerate(curves) if c.get("picked")]
            hi = set(picked if len(picked) > 1 else []) | {i for i, c in enumerate(curves) if c["current"]}
            colors = mp_colors(n, "greys", dark=self.dark, focus=True)
            c_obs = self.tc(to_hex(st.get("obs_color"), OBS_COLOR))
            for i in hi:
                colors[i] = c_obs
        else:
            colors = mp_colors(n, st.get("mp_palette", "auto"), no_red=calc_red and shows_calc, dark=self.dark)
        self.colors = colors
        for i, c in enumerate(curves):              # a colour picked in the pattern list wins
            if c.get("color") and not (focus and c.get("by") and i not in hi):     # (Colour by: the greyed stay grey)
                colors[i] = c["color"]
        # hkl ticks: 'current' = lanes under the plot for the current pattern; 'each' = waterfall only
        tick_mode = st.get("mp_ticks", "auto")
        if tick_mode == "auto":
            tick_mode = "each" if self.waterfall else "off"
        if tick_mode == "each" and not self.waterfall:
            tick_mode = "current"
        cur = next((c for c in curves if c["current"]), None)
        sel = st.get("phases")
        lane_ph = ([ph for ph in cur["pat"].phases if sel is None or ph.name in sel]
                   if tick_mode == "current" and cur is not None else [])
        single = st.get("tick_layout") == "single"
        n_lanes = (1 if single else len(lane_ph)) if lane_ph else 0
        if n_lanes:
            lane_h = (0.06 if single else 0.045) * setting(st, "tick_h") * n_lanes
            self.fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.0,
                                     row_heights=[1 / (1 + lane_h), lane_h / (1 + lane_h)])
        else:
            self.fig = make_subplots(rows=1, cols=1)
        fig, self.n_lanes = self.fig, n_lanes
        bins = self.bins
        # waterfall step, in the y scale shown, from the tallest pattern over its whole range
        step = 0.0
        if self.waterfall and n > 1:
            pct = (fnum(st.get("mp_offset")) or 0.0) / 100.0
            if self.ysc == "log":
                spans = []
                for c in curves:
                    pos = c["obs"][c["obs"] > 0]
                    if pos.size:
                        spans.append(math.log10(pos.max()) - math.log10(max(pos.min(), pos.max() * 1e-6)))
                tall = max(spans) if spans else 1.0
                step = pct * tall                                    # decades
                self.span_est = (n - 1) * step + tall
            else:
                tops = [np.nanmax(self.T(c["obs"])) for c in curves if np.isfinite(c["obs"]).any()]
                tall = max(tops) if tops else 1.0
                step = pct * tall
                self.span_est = (n - 1) * step + tall
        # waterfall x step (pseudo 3D): % of the x range; the range widens to keep every pattern
        # whole unless it is zoomed or typed
        xstep = 0.0
        if self.waterfall and n > 1:
            xs = [c["X"][np.isfinite(c["X"])] for c in curves]
            xs = [x for x in xs if x.size]          # % of the whole data range, so zooming keeps the step
            xbase = float(max(x.max() for x in xs) - min(x.min() for x in xs)) if xs else xr[1] - xr[0]
            xstep = (fnum(st.get("mp_xoffset")) or 0.0) / 100.0 * xbase
            top = float(self.pos.max())
            self.wf_info = {"top": top, "tall": float(tall), "xstep": xstep, "xbase": xbase,
                            "yoff": fnum(st.get("mp_offset")) or 0.0, "xoff": fnum(st.get("mp_xoffset")) or 0.0}
            if xstep and not self.zoom.get("x") and fnum(st.get("x_min")) is None and fnum(st.get("x_max")) is None:
                self.xr = xr = [xr[0] + min(0.0, top * xstep), xr[1] + max(0.0, top * xstep)]
        om, ms = st.get("obs_mode", "line"), self.ms
        self.view_y, legend = [], []
        # drawn last, on top: the highlighted patterns (mp_focus), then the current one
        rank = lambda i: (2 if curves[i]["current"] else 1 if i in hi or curves[i].get("front") else 0)          # noqa: E731
        order = sorted(range(n), key=rank)
        keys = [c.get("key") for c in curves]
        if self.order_like and sorted(self.order_like) == sorted(map(str, keys)):   # a step: as in the drawing it changes
            order = sorted(range(n), key=lambda i: self.order_like.index(keys[i]))
        self.order_keys = [keys[i] for i in order]
        spans = {}                                  # item -> its traces
        levels = {}                                 # trace index -> waterfall level (the drag moves it)
        for i in order:
            n0 = len(fig.data)
            c, col = curves[i], colors[i]
            thick = 2.2 if c["current"] and n > 1 and not focus else 1.0
            width = self.lw * thick
            hov = f"{c['label']}<br>{self.hov_x} %{{x:.4f}}<extra></extra>"
            parts = []
            if om != "off":
                if om in ("points", "crosses"):
                    kw = dict(mode="markers", marker=dict(
                        color=col, size=ms * 2 * (1.25 if thick > 1 else 1.0),
                        symbol="circle-open" if om == "points" else "x-thin-open",
                        line=dict(color=col, width=max(self.lw * (0.5 if om == "points" else 0.7), 0.4))))
                else:
                    kw = dict(mode="lines", line=dict(color=col, width=width))
                parts.append((c["obs"], kw))
            if c["calc"] is not None:
                red = i in hi if focus else calc_red
                parts.append((c["calc"], dict(mode="lines", line=dict(color=c_calc if red else col,
                                                                      width=width))))
            sh = self.pos[i] * xstep
            self.lb_geo[c.get("key")] = (c["pat"], c["off"], c["factor"], sh, self.pos[i] * step)
            X = c["X"] + sh if sh else c["X"]
            for y, kw in parts:
                a, b = (getattr(c["pat"], "fit_span", None) if y is c["calc"] else None) or (0, len(y))
                keep = a + (screen_points(X[a:b], y[a:b], xr, bins) if bins else np.arange(b - a))
                if self.ysc == "log":
                    yp = self.T(y[keep]) * (10 ** (self.pos[i] * step))
                else:
                    yp = self.T(y[keep]) + self.pos[i] * step
                if sh:                              # hover and cursor readout: the true x
                    kw = dict(kw, customdata=c["X"][keep],
                              hovertemplate=hov.replace("%{x:.4f}", "%{customdata:.4f}"))
                else:
                    kw = dict(kw, hovertemplate=hov)
                px, py = (X[keep].astype(np.float32), yp.astype(np.float32)) if bins else (X[keep], yp)
                fig.add_trace(go.Scatter(x=px, y=py, showlegend=False, **kw), row=1, col=1)
                if c.get("key") is not None:
                    self.trace_keys[len(fig.data) - 1] = c["key"]
                vis = (X[keep] >= xr[0]) & (X[keep] <= xr[1])
                self.view_y.append(yp[vis])
                c.setdefault("end", (X[keep][vis], yp[vis]))
            legend.append((i, c, col))
            if tick_mode == "each" and step > 0 and c["pat"].phases:
                self._ticks_under(c, i, step, width=max(setting(st, "tickline_pt") * PT2PX, 0.3), shift=sh)
            for t in range(n0, len(fig.data)):
                levels[t] = float(self.pos[i])
                spans.setdefault(i, []).append(t)
                if rank(i):
                    self.raised[rank(i) - 1].append(t)
        self.lie = [t for i in sorted(range(n), key=rank) for t in spans.get(i, [])]
        bar_px = self._colour_bar()
        if self.wf_info is not None:
            # per trace (by index; None = stays put): the browser slides each trace by its level times
            # the change of step while the middle button drags (callbacks.js), then asks for a redraw
            self.wf_info["levels"] = [levels.get(t) for t in range(len(fig.data))]
        if n_lanes:
            w = max(setting(st, "tickline_pt") * PT2PX, 0.3)
            csh = self.pos[curves.index(cur)] * xstep                    # under the shown pattern
            for k, ph in enumerate(lane_ph):
                lane = 0 if single else n_lanes - 1 - k                  # first phase on top
                xs, idx = self._in_view(ph, csh)
                self._tick_trace(ph, cur["label"], np.full(len(idx), lane + 0.15), np.full(len(idx), lane + 0.85),
                                 2, xs, idx, w, csh)
            fig.update_yaxes(range=[0, n_lanes], row=2, col=1)
        legend.sort(key=lambda t: t[0])
        if self.labels == "legend":
            w = max(setting(st, "legend_line_pt") * PT2PX, 0.5)
            for i, c, col in legend:
                fig.add_trace(go.Scatter(x=[None], y=[None], name=c["label"], legendrank=1000 - i if self.waterfall
                                         else i, showlegend=True, hoverinfo="skip", mode="lines",
                                         line=dict(color=col, width=w * (2.2 if c["current"] and n > 1
                                                                         and not focus else 1))),
                              row=1, col=1)
        elif self.labels == "end":                  # in the right margin, level with each baseline
            for i, c, col in legend:
                _, yv = c.get("end", (np.zeros(0), np.zeros(0)))
                yv = yv[np.isfinite(yv)]
                if not yv.size:
                    continue
                ybase = float(np.percentile(yv, 30))
                self.annotations.append(dict(
                    xref="paper", yref="y", x=1.0, y=math.log10(ybase) if self.ysc == "log" else ybase,
                    xanchor="left", yanchor="middle", showarrow=False, text=c["label"],
                    font=dict(self.lfont, color=col), xshift=4))
                self.label_px = max(self.label_px, len(c["label"]) * self.lfont["size"] * 0.58 + 8)
        self._axes(curves)
        self._layout(self.labels == "legend", self.label_px + bar_px)
        return fig

    def _ticks_under(self, c, i, step, width, shift=0.0):
        """Waterfall, ticks 'each': pattern i's reflections in one short lane per phase just under its
        own baseline (in the gap down to the pattern below), as TOPAS draws them."""
        _, yv = c.get("end", (np.zeros(0), np.zeros(0)))
        yv = yv[np.isfinite(yv) & (yv > 0)] if self.ysc == "log" else yv[np.isfinite(yv)]
        if not yv.size:
            return
        base = float(np.percentile(yv, 5))
        if self.ysc == "log":
            base = math.log10(base)
        phases = [ph for ph in c["pat"].phases if ph.refl.size and ph.name not in self.ph_off]
        nph = max(len(phases), 1)
        # lane height (axis units): 30% of the step shared by the phases, but at least ~7 px (as far
        # as the step allows), times the hkl tick height set
        per_px = getattr(self, "span_est", step) / max(self.H * 0.8, 1.0)
        hh = min(max(0.3 * step / nph, 7 * per_px), 0.8 * step / nph) * setting(self.st, "tick_h")
        top = base - 0.05 * step
        for k, ph in enumerate(phases):
            xs, idx = self._in_view(ph, shift)
            if not idx.size:
                continue
            a0, a1 = top - (k + 1) * hh + 0.15 * hh, top - k * hh - 0.15 * hh
            y0, y1 = ((10 ** a0, 10 ** a1) if self.ysc == "log" else (a0, a1))
            self._tick_trace(ph, c["label"], np.full(len(idx), y0), np.full(len(idx), y1), 1, xs, idx, width,
                             shift)
            self.view_y.append(np.array([y0]))

    def _y_range(self):
        """The y range drawn (in axis units): what is in view with a margin, then a zoom, then the Y range
        boxes."""
        st, ysc = self.st, self.ysc
        yv = np.concatenate([v[np.isfinite(v)] for v in self.view_y]) if self.view_y else np.zeros(0)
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
            yr = [lo - 0.03 * (hi - lo), hi + (0.10 if self.labels == "end" else 0.06) * (hi - lo)]
        if self.zoom.get("y") and not is_on(st.get("auto_y")):
            yr = list(self.zoom["y"])
        tmin, tmax = (y_to_axis(v, ysc) if v is not None else None
                      for v in (fnum(st.get("y_min")), fnum(st.get("y_max"))))
        return [yr[0] if tmin is None else tmin, yr[1] if tmax is None else tmax]

    def _axes(self, curves):
        """Ranges, titles and ticks of the axes, the magnify marker, the wavelength warning and the title."""
        st, ysc, fig = self.st, self.ysc, self.fig
        yr = self.lb_room(self._y_range())
        self.draw_labels(yr)
        if self.waterfall:                          # counts are not readable across offset patterns
            ylab = st.get("ylabel") or ("Intensity (offset" + (", √ scale)" if ysc == "sqrt" else
                                                                ", log scale)" if ysc == "log" else ")"))
        else:
            ylab = st.get("ylabel") or ("Intensity (counts" + (", √ scale)" if ysc == "sqrt" else ")"))
        ykw = dict(title=dict(text=ylab, font=self.tfont), ticks="outside", showline=False,
                   tickfont=self.font, range=yr, showgrid=False, zeroline=False,
                   tickwidth=self.axw, tickcolor=self.c_frame)
        if self.waterfall:
            ykw.update(showticklabels=False, ticks="")
            if ysc == "log":
                ykw.update(type="log")
        elif ysc == "log":
            ykw.update(type="log", exponentformat="power")
        elif ysc == "sqrt":
            tv = sqrt_ticks(yr[0], yr[1])
            ykw.update(tickvals=[y_to_axis(t, ysc) for t in tv], ticktext=[f"{t:g}" for t in tv])
        fig.update_yaxes(row=1, col=1, **ykw)
        rows = 2 if self.n_lanes else 1
        if self.n_lanes:                            # the hkl lanes under the plot
            fig.update_yaxes(row=2, col=1, showticklabels=False, ticks="", title=None, showline=False,
                             showgrid=False, zeroline=False)
        for r in range(1, rows + 1):
            fig.update_xaxes(row=r, col=1, showline=False, showgrid=False, zeroline=False, range=self.xr,
                             ticks="outside" if r == rows else "", showticklabels=r == rows,
                             tickfont=self.font, tickwidth=self.axw, tickcolor=self.c_frame)
        fig.update_xaxes(row=rows, col=1, title=dict(text=st.get("xlabel") or self.xl, font=self.tfont))
        note_y = 0.99
        if self.mag_on and curves:
            self.mag_marker(float(conv_x(curves[0]["pat"], np.array([self.mag_x]), self.unit)[0]), 0.97)
        lams = sorted({round(c["pat"].lam, 4) for c in curves if c["pat"].axis == "2theta" and c["pat"].lam})
        if self.unit == "native" and len(lams) > 1 and lams[-1] / lams[0] - 1 > 1e-3:
            self.annotations.append(dict(
                xref="paper", yref="paper", x=0.01, y=note_y, xanchor="left", yanchor="top", showarrow=False,
                align="left", font=dict(self.lfont, size=self.lfont["size"] * 0.85),
                text=f"Different wavelengths ({', '.join(f'{v:g}' for v in lams)} Å): "
                     "use X axis d or Q to compare peak positions"))
        self.add_title()


    # ---- surface: a 2D intensity map --------------------------------------------------------------
    def _surface_rows(self, curves, grid):
        """Each pattern's Yobs (y scale shown) on the x grid (bin centres): the highest point in
        each bin, so narrow peaks survive; empty bins interpolated; NaN outside the pattern's range."""
        x0, x1, nb = grid[0], grid[-1], grid.size
        dx = (x1 - x0) / max(nb - 1, 1)
        z = np.full((len(curves), nb), np.nan, dtype=np.float32)
        for r, c in enumerate(curves):
            X, y = c["X"], self.T(c["obs"])
            if self.ysc == "log":
                y = np.log10(y)
            ok = np.isfinite(X) & np.isfinite(y)
            X, y = X[ok], y[ok]
            if X.size < 2:
                continue
            o = np.argsort(X)
            X, y = X[o], y[o]
            b = np.rint((X - x0) / dx).astype(int) if dx > 0 else np.zeros(X.size, int)
            inb = (b >= 0) & (b < nb)
            row = np.full(nb, -np.inf)
            np.maximum.at(row, b[inb], y[inb])
            filled = np.isfinite(row)
            inside = (grid >= X[0]) & (grid <= X[-1])
            row[~filled] = np.interp(grid[~filled], X, y)
            row[~inside] = np.nan
            z[r] = row
        return z

    def build_surface(self):
        """view = surface: x across, one row per ticked pattern (the first at the bottom), Yobs as
        colour (after background subtraction, normalisation, scale and magnify, in the Y scale
        shown); the current pattern's row outlined; with hkl ticks on, its phases in lanes on top.
        Colours: the series palette chosen (viridis unless a series is picked)."""
        st = self.st
        curves = self.curves()
        n = len(curves)
        self.xr = xr = self._x_range(curves)
        self.pcol = self.phase_colors()
        if self.bins:
            nb = self.bins
        else:                                       # files: the finest pattern's own step
            dens = [int(np.count_nonzero((c["X"] >= xr[0]) & (c["X"] <= xr[1]))) for c in curves]
            nb = int(min(max(max(dens, default=0), 200), 8000))
        grid = np.linspace(xr[0], xr[1], nb)
        z = self._surface_rows(curves, grid)
        cur_i = next((i for i, c in enumerate(curves) if c["current"]), None)
        sel = st.get("phases")
        lane_ph = ([ph for ph in curves[cur_i]["pat"].phases if sel is None or ph.name in sel]
                   if st.get("mp_ticks", "auto") not in ("off", "auto") and cur_i is not None else [])
        single = st.get("tick_layout") == "single"
        n_lanes = (1 if single else len(lane_ph)) if lane_ph else 0
        if n_lanes:                                 # lanes on top (row 1), the map below (row 2)
            lane_h = (0.06 if single else 0.045) * setting(st, "tick_h") * n_lanes
            self.fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.0,
                                     row_heights=[lane_h / (1 + lane_h), 1 / (1 + lane_h)])
        else:
            self.fig = make_subplots(rows=1, cols=1)
        fig, mrow = self.fig, 2 if n_lanes else 1
        pal = st.get("mp_palette", "auto")
        scale = MP_SERIES.get(pal, MP_SERIES["viridis"])[0]
        ysc = self.ysc
        ctitle = {"sqrt": "Intensity (√ scale)", "log": "Intensity (log)"}.get(ysc, "Intensity")
        cb = dict(title=dict(text=ctitle, font=self.lfont, side="right"), tickfont=self.font,
                  thickness=max(self.lfont["size"], 10), outlinewidth=0, len=1.0 / (1 + (lane_h if n_lanes else 0)),
                  y=0, yanchor="bottom")
        fin = z[np.isfinite(z)]
        if fin.size and ysc in ("sqrt", "log"):
            lo, hi = float(fin.min()), float(fin.max())
            if ysc == "sqrt":
                tv = sqrt_ticks(lo, hi)
                cb.update(tickvals=[y_to_axis(t, ysc) for t in tv], ticktext=[f"{t:g}" for t in tv])
            else:
                dec = list(range(math.ceil(lo), math.floor(hi) + 1))
                cb.update(tickvals=dec, ticktext=[f"10<sup>{d}</sup>" for d in dec])
        names = [c["label"] for c in curves]
        # rows at the variable's values (mp_var) when they are all different, else 0, 1, 2, ...
        by_var = self.var is not None and n > 1 and np.all(np.diff(self.var) > 0)
        ys = self.var if by_var else np.arange(n, dtype=float)
        mids = (ys[1:] + ys[:-1]) / 2 if n > 1 else np.zeros(0)
        if n:
            lo_e = np.r_[ys[0] - (mids[0] - ys[0] if n > 1 else 0.5), mids]
            hi_e = np.r_[mids, ys[-1] + (ys[-1] - mids[-1] if n > 1 else 0.5)]
        else:                                       # nothing ticked: an empty map, not an error
            lo_e, hi_e = np.array([-0.5]), np.array([0.5])
        self.row_y = ys                              # the app's zoom picks rows by these
        what = self.var_title if by_var else "pattern"
        hov = f"{what} %{{y:.4g}}<br>{self.hov_x} %{{x:.4f}}<br>%{{z:.4g}}<extra></extra>"
        # "grey all but shown" (mp_focus): every row on a dull grey scale, then the shown row and the
        # rows selected in the list (two or more) drawn again on top in the palette, on the same z range.
        # The second map holds only those rows (bounds given as edges, one blank row per gap), so it
        # costs their size, not the map's
        hi = []
        shade = st.get("mp_shade", "off") == "on"
        alpha = min(max(fnum(st.get("mp_shade_alpha")) or 0.0, 0.0), 1.0)
        tints = shade and any(c.get("tint") for c in curves)
        if is_on(st.get("mp_focus")) and n > 1:
            picked = [i for i, c in enumerate(curves) if c.get("picked")]
            hi = sorted(set((picked if len(picked) > 1 else []) + ([cur_i] if cur_i is not None else [])))
        if hi:
            zr = [float(np.nanmin(fin)), float(np.nanmax(fin))] if fin.size else [0.0, 1.0]
            dull = ([[0, "#26282c"], [1, "#a8a8a8"]] if self.dark else [[0, "#f4f4f4"], [1, "#5a5a5a"]])
            fig.add_trace(go.Heatmap(x=grid, y=ys, z=z, colorscale=dull, showscale=False, zmin=zr[0], zmax=zr[1],
                                     zsmooth=False, hoverongaps=False, hovertemplate=hov), row=mrow, col=1)
            edges, rows, prev = [float(lo_e[hi[0]])], [], None
            for i in hi:
                if prev is not None and i != prev + 1:       # a gap: one blank row from the last edge to this row
                    rows.append(np.full(len(grid), np.nan))
                    edges.append(float(lo_e[i]))
                rows.append(z[i])
                edges.append(float(hi_e[i]))
                prev = i
            fig.add_trace(go.Heatmap(x=grid, y=edges, z=np.array(rows), colorscale=scale, colorbar=cb,
                                     zmin=zr[0], zmax=zr[1], zsmooth=False, hoverongaps=False, hovertemplate=hov),
                          row=mrow, col=1)
            self.map_n = 2
        else:
            if tints:
                scale = [[0, "#1c1e22"], [1, "#ffffff"]] if self.dark else [[0, "#ffffff"], [1, "#202020"]]
            fig.add_trace(go.Heatmap(x=grid, y=ys, z=z, colorscale=scale, colorbar=cb,
                                     zsmooth=False, hoverongaps=False, customdata=None, hovertemplate=hov),
                          row=mrow, col=1)
        if tints and not hi:
            # the colours of Colour by: one see-through map of a flat colour per row (cheaper than a shape a row)
            cs = [[(i + e) / n, to_hex(c["color"], "#888888") if c.get("tint") and c.get("color") else "rgba(0,0,0,0)"]
                  for i, c in enumerate(curves) for e in (0, 1)]
            fig.add_trace(go.Heatmap(x=[float(grid[0]), float(grid[-1])], y=np.r_[lo_e, hi_e[-1]],
                                     z=[[i + 0.5] * 2 for i in range(n)], zmin=0, zmax=n, colorscale=cs,
                                     showscale=False, opacity=alpha, zsmooth=False, hoverinfo="skip"), row=mrow, col=1)
            self.map_n += 1
        yref = "y2" if n_lanes else "y"
        if shade:                                   # rows with a picked colour: a see-through band
            for i, c in enumerate(curves):
                if c.get("color") and not c.get("tint"):
                    h = to_hex(c["color"], "#888888").lstrip("#")
                    r, g, b = (int(h[k:k + 2], 16) for k in (0, 2, 4))
                    self.shapes.append(dict(type="rect", xref="paper", yref=yref, x0=0, x1=1, y0=lo_e[i],
                                            y1=hi_e[i], line=dict(width=0), layer="above",
                                            fillcolor=f"rgba({r},{g},{b},{alpha:g})"))
        i = 0                                       # rows selected in the list: a dashed box per block
        while i < n:
            if curves[i].get("selected"):
                j = i
                while j + 1 < n and curves[j + 1].get("selected"):
                    j += 1
                self.shapes.append(dict(type="rect", xref="paper", yref=yref, x0=0.002, x1=0.998, y0=lo_e[i],
                                        y1=hi_e[j], fillcolor="rgba(0,0,0,0)", layer="above",
                                        line=dict(color=outline_for(scale), width=max(self.lw, 1.0), dash="dash")))
                i = j
            i += 1
        if cur_i is not None and n > 1:             # outline the current pattern's row
            self.shapes.append(dict(type="rect", xref="paper", yref=yref, x0=0, x1=1, y0=lo_e[cur_i],
                                    y1=hi_e[cur_i], line=dict(color=outline_for(scale), width=max(self.lw, 1.0)),
                                    fillcolor="rgba(0,0,0,0)", layer="above"))
        if n_lanes:
            w = max(setting(st, "tickline_pt") * PT2PX, 0.3)
            for k, ph in enumerate(lane_ph):
                lane = 0 if single else n_lanes - 1 - k
                xs, idx = self._in_view(ph)
                self._tick_trace(ph, names[cur_i], np.full(len(idx), lane + 0.15),
                                 np.full(len(idx), lane + 0.85), 1, xs, idx, w)
            fig.update_yaxes(row=1, col=1, range=[0, n_lanes], showticklabels=False, ticks="",
                             showline=False, showgrid=False, zeroline=False)
        # rows: names when they fit (about one per 14 px), else pattern numbers
        fit = self.H * 0.75 / max(n, 1) >= self.font["size"] * 1.1 and not by_var
        ykw = dict(range=[float(lo_e[0]), float(hi_e[-1])], showgrid=False, zeroline=False, showline=False,
                   ticks="outside", tickfont=self.font, tickwidth=self.axw, tickcolor=self.c_frame,
                   title=dict(text=st.get("ylabel") or (self.var_title if by_var else "" if fit else "Pattern"),
                              font=self.tfont))
        if fit:
            ykw.update(tickvals=list(range(n)), ticktext=names)
        fig.update_yaxes(row=mrow, col=1, **ykw)
        for r in range(1, mrow + 1):
            fig.update_xaxes(row=r, col=1, showline=False, showgrid=False, zeroline=False, range=xr,
                             ticks="outside" if r == mrow else "", showticklabels=r == mrow,
                             tickfont=self.font, tickwidth=self.axw, tickcolor=self.c_frame)
        fig.update_xaxes(row=mrow, col=1, title=dict(text=st.get("xlabel") or self.xl, font=self.tfont))
        if self.mag_on and curves:
            self.mag_marker(float(conv_x(curves[0]["pat"], np.array([self.mag_x]), self.unit)[0]), 0.97)
        self.n_lanes = n_lanes
        self.colors = [c.get("color") for c in curves]   # the list's swatches: no colour for a row without one
        self.add_title()
        if not (tints and not hi):                  # the rows are not shaded: nothing for the bar to explain
            self.cbar = None
        self._layout(False, self._colour_bar(mrow, max(self.lfont["size"], 10) + 4.5 * self.font["size"]
                                             + 1.8 * self.lfont["size"] + 24))
        return fig


STEP_PROPS = {f"{p}.{q}" for p, q in (("line", "width"), ("line", "color"), ("marker", "size"), ("marker", "color"),
                                      ("marker.line", "width"), ("marker.line", "color"))}


def _same(a, b):
    """Whether two pieces of a figure (dicts, lists, arrays, values) are equal, NaN equal to NaN."""
    if a is b:
        return True
    if isinstance(a, dict) and isinstance(b, dict):
        return a.keys() == b.keys() and all(_same(v, b[k]) for k, v in a.items())
    if isinstance(a, np.ndarray) or isinstance(b, np.ndarray):
        a, b = np.asarray(a), np.asarray(b)
        return a.shape == b.shape and bool(np.array_equal(a, b, equal_nan=a.dtype.kind == "f" and b.dtype.kind == "f"))
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(_same(v, w) for v, w in zip(a, b))
    return a == b


def _style_changes(a, b, at=""):
    """{'line.width': b's value ...} where trace b differs from trace a in STEP_PROPS alone; None if it
    differs in anything else."""
    out = {}
    if a.keys() != b.keys():
        return None
    for k, v in a.items():
        w, name = b[k], at + k
        if name in STEP_PROPS:
            if not _same(v, w):
                out[name] = w
        elif isinstance(v, dict) and isinstance(w, dict):
            sub = _style_changes(v, w, name + ".")
            if sub is None:
                return None
            out.update(sub)
        elif not _same(v, w):
            return None
    return out


def figure_parts(fig):
    """(traces, layout, annotations) of a figure as plain dicts, for style_step."""
    lay = fig.layout.to_plotly_json()
    return [t.to_plotly_json() for t in fig.data], lay, lay.pop("annotations", None)


def style_step(old, new):
    """What turns the drawing old into new (both figure_parts) when only line and marker styles and the
    annotations differ: {'set': {trace index: {property: value}}, 'ann': the annotations, or None if they
    are old's}. None when anything else differs: the figure must then be sent whole."""
    if len(old[0]) != len(new[0]) or not _same(old[1], new[1]):
        return None
    changed = {}
    for i, (a, b) in enumerate(zip(old[0], new[0])):
        c = _style_changes(a, b)
        if c is None:
            return None
        if c:
            changed[str(i)] = c
    return {"set": changed, "ann": None if _same(old[2], new[2]) else new[2] or []}


def build_multi_figure(items, st, thin=True):
    """The figure of several patterns (MultiFigureBuilder) for settings st."""
    return MultiFigureBuilder(items, st, thin).build()
