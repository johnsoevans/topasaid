"""The Trends view of topasaid_plotter.py: a grid of small plots (up to TREND_MAX), each of
refined values against a common or own x axis, from the ticked .riet files (per pattern and
per phase) or from a results file (ResultsTable).

Here: the side panel (trends_section), its callbacks (register_trends) and the figure
(build_trends_figure). Settings: the tr_* keys of DEFAULTS; per plot i tr_x_i, tr_y1_i, tr_y2_i
(None: the source's default), tr_esd_i, tr_norm_i.
"""
import math
import os
import re

import numpy as np
import plotly.graph_objects as go
import dash_bootstrap_components as dbc
from dash import Input, Output, State, ctx, dcc, html, no_update
from plotly.colors import qualitative
from plotly.subplots import make_subplots

from topasaid_plotter_figure import PHASE_COLORS, TREND_MAX, MultiFigureBuilder, is_on, name_number
from read_riet import FIT_EXT
from topasaid_plotter_ui import _dim, _fold, _tick, _tip

# ---- what can be plotted ----------------------------------------------------------------------
# .riet values: key -> (label, unit, where); where 'pat' = the pattern's own value, else a phase's
RIET_VALUES = {
    "rwp": ("Rwp", "%", "pat"), "gof": ("GoF", "", "pat"), "r_exp": ("Rexp", "%", "pat"),
    "r_p": ("Rp", "%", "pat"), "n_parameters": ("Parameters", "", "pat"),
    "wt": ("wt%", "", "phase"), "a": ("a", "Å", "phase"), "b": ("b", "Å", "phase"),
    "c": ("c", "Å", "phase"), "al": ("α", "°", "phase"), "be": ("β", "°", "phase"),
    "ga": ("γ", "°", "phase"), "volume": ("Volume", "Å³", "phase"),
    "r_bragg": ("R_Bragg", "%", "phase"), "density": ("Density", "g/cm³", "phase"),
}
RIET_X = [("order", "data set order"), ("first", "first number in file name"),
          ("last", "last number in file name"), ("rwp", "Rwp"), ("gof", "GoF")]
# series colours: the phase palette, then more distinct ones, so many lines rarely share a colour
PALETTE = PHASE_COLORS + [c for c in qualitative.Dark24 if c not in PHASE_COLORS]
RIET_DEFAULT_Y = ["rwp", "r_bragg", "volume", "wt", "gof", "a", "c", "b", "r_exp", "r_p"]
ORDER_LABEL = {"riet": "data set order", "file": "row order"}


def riet_label(key):
    """The label of a .riet value, with its unit."""
    lab, unit, _w = RIET_VALUES.get(key, (key, "", "pat"))
    return f"{lab} ({unit})" if unit else lab


# ---- results file -----------------------------------------------------------------------------
class ResultsTable:
    """A whitespace-separated table: first non-blank line = column names, then rows. Columns are
    read by position; a heading with no data under it (a trailing name) is dropped, a value with
    no heading gets 'col<N>'. A column is numeric when every value in it reads as a number."""

    def __init__(self, path):
        self.path = path
        with open(path, encoding="utf-8", errors="replace") as fh:
            lines = [ln.split() for ln in fh if ln.strip() and not ln.lstrip().startswith(("#", "'"))]
        head, rows = (lines[0], lines[1:]) if lines else ([], [])
        ncol = max((len(r) for r in rows), default=0)
        self.dropped = head[ncol:]
        self.cols, self.num, self.text, seen = [], {}, {}, {}
        for c in range(ncol):
            name = head[c] if c < len(head) else f"col{c + 1}"
            if name in seen:
                seen[name] += 1
                name = f"{name}_{seen[name]}"
            else:
                seen[name] = 1
            vals = [r[c] if c < len(r) else "" for r in rows]
            self.cols.append(name)
            self.text[name] = vals
            try:
                self.num[name] = np.array([float(v) if v != "" else np.nan for v in vals], dtype=float)
            except ValueError:
                pass
        self.n = len(rows)

    def esd_of(self, col):
        """The column to the right of col when its name contains 'esd', else None."""
        i = self.cols.index(col) if col in self.cols else -1
        if 0 <= i < len(self.cols) - 1 and "esd" in self.cols[i + 1].lower() and self.cols[i + 1] in self.num:
            return self.cols[i + 1]
        return None

    def values(self):
        """Numeric columns offered for plotting (no esd columns)."""
        return [c for c in self.cols if c in self.num and "esd" not in c.lower()]


_TABLES = {}


def read_table(path):
    """ResultsTable of path, read again only when the file changes; None if it cannot be read."""
    if not path or not os.path.isfile(path):
        return None
    key = os.path.normcase(os.path.abspath(path))
    mt = os.path.getmtime(path)
    hit = _TABLES.get(key)
    if hit and hit[0] == mt:
        return hit[1]
    try:
        t = ResultsTable(path)
    except OSError:
        return None
    _TABLES[key] = (mt, t)
    return t


def results_path(st, ds, model_paths=()):
    """The results file to plot: tr_file when given, else results.txt in the folder of the .inp,
    of the file shown or of the Model list's files, or in the folder above each (a folder of .riet
    files often sits beside the .inp). None if there is none."""
    typed = (st.get("tr_file") or "").strip().strip('"')
    if typed:
        return typed
    dirs = []
    for p in [getattr(ds, "inp", None), getattr(ds, "source", None), *list(model_paths)[:1]]:
        if p:
            d = os.path.dirname(os.path.abspath(p))
            dirs += [d, os.path.dirname(d)]
    for d in dict.fromkeys(dirs):
        f = os.path.join(d, "results.txt")
        if os.path.isfile(f):
            return f
    return None


# ---- choices and defaults ---------------------------------------------------------------------
def source_of(st, n_items=None):
    """'file' (a results file) when 'plot from a file' is ticked or no patterns are listed
    (n_items 0: nothing open), else 'riet'. n_items None: the tick alone."""
    return "file" if is_on(st.get("tr_file_on")) or n_items == 0 else "riet"


def choices(src, table):
    """(x options, y options) as [(value, label)]."""
    if src == "riet":
        return RIET_X, [(k, riet_label(k)) for k in RIET_VALUES]
    cols = table.values() if table else []
    return [("order", ORDER_LABEL["file"])] + [(c, c) for c in cols], [(c, c) for c in cols]


def default_y(src, table, i):
    """Plot i's (1-based) default y1: .riet: Rwp, R_Bragg, volume, wt%, then others; results file:
    Temperature, r_wp, gof, every perc* column, then columns not used yet."""
    if src == "riet":
        return [RIET_DEFAULT_Y[(i - 1) % len(RIET_DEFAULT_Y)]]
    cols = table.values() if table else []
    low = {c.lower(): c for c in cols}
    picks = [
        [next((c for c in cols if c.lower().startswith("temp")), None)],
        [low.get("r_wp") or low.get("rwp")],
        [low.get("gof")],
        [c for c in cols if c.lower().startswith("perc")],
    ]
    used = {c for p in picks for c in p if c}
    spare = [c for c in cols if c not in used and c.lower() not in ("run_number",)]
    out = []
    for k in range(TREND_MAX):
        got = [c for c in (picks[k] if k < len(picks) else []) if c]
        out.append(got or ([spare.pop(0)] if spare else []))
    return out[i - 1]


def resolve(st, table, reset=False, src=None):
    """[{x, y1, y2, esd}] for every plot (TREND_MAX), from the settings with values the source
    (src, else source_of(st)) does not offer dropped and blanks (or all, when reset) set to the
    source's defaults."""
    src = src or source_of(st)
    xo, yo = choices(src, table)
    xv, yv = {v for v, _ in xo}, {v for v, _ in yo}
    common = is_on(st.get("tr_common"))
    out = []
    for i in range(1, TREND_MAX + 1):
        x = st.get(f"tr_x_{i}")
        y1, y2 = st.get(f"tr_y1_{i}"), st.get(f"tr_y2_{i}")
        if reset or x not in xv:
            x = "order"
        if reset or y1 is None:
            y1 = default_y(src, table, i)
        else:
            keep = [v for v in (y1 or []) if v in yv]
            y1 = keep if keep or not y1 else default_y(src, table, i)
        y2 = [] if reset or not y2 else [v for v in y2 if v in yv]
        out.append({"x": x, "y1": y1, "y2": y2, "esd": is_on(st.get(f"tr_esd_{i}")),
                    "norm": is_on(st.get(f"tr_norm_{i}"))})
    if common:
        for p in out[1:]:
            p["x"] = out[0]["x"]
    return out


def uses_phases(st):
    """Whether the trends shown draw per-phase .riet values (Rietveld phases' ticks apply)."""
    if source_of(st) != "riet":
        return False
    n = int(st.get("tr_n") or 4)
    for p in resolve(st, None)[:n]:
        if any(RIET_VALUES.get(k, ("", "", ""))[2] == "phase" for k in p["y1"] + p["y2"]):
            return True
    return False


# ---- the figure -------------------------------------------------------------------------------
# an NMF run's columns (nmf_results.txt): a pattern of names -> their axis title
NMF_TITLES = [(r"C\d+_pc", "Fraction (%)"), (r"C\d+_w", "Net intensity"), (r"Rp(_k\d+)?", "Rp (%)"),
              (r"error_pc", "Error (%)"), (r"singular_value", "Singular value"), (r"dominant", "Dominant component")]


def axis_title(names, room, nmf=False):
    """The title of an axis with these values. The legend names each line, so where they are of one kind (nmf: an
    NMF run's columns) it says that, and a list longer than room (characters) is cut to 'first … last'."""
    if nmf and names:
        kind = next((t for pat, t in NMF_TITLES if all(re.fullmatch(pat, n) for n in names)), None)
        if kind:
            return kind
    text = ", ".join(names)
    return f"{names[0]} … {names[-1]}" if len(names) > 2 and len(text) > room else text


class TrendsFigure(MultiFigureBuilder):
    """The grid: plot i at row (i-1)//cols + 1, column (i-1)%cols + 1 (cols = tr_cols). items: the ticked .riet patterns
    [{'pat', 'label', 'current', 'path'}] in list order; table: the ResultsTable (file source)."""

    def __init__(self, items, st, table, thin=True, src=None):
        super().__init__([dict(it, v=None) for it in items], dict(st, mp_var="order"), thin)
        self.table, self.src = table, src or source_of(st)
        self.shapes = []                    # each plot gets its own box (mirrored axes)
        self.notes = []
        self.cmap = {}

    def color(self, name):
        """A phase keeps its phase colour; other series take the palette after the phases' colours,
        so Rwp never looks like a phase. The same name has the same colour in every plot."""
        if name not in self.cmap:
            if name in self.pcol:
                self.cmap[name] = self.pcol[name]
            else:
                k = len(self.pcol) + sum(1 for n in self.cmap if n not in self.pcol)
                self.cmap[name] = self.tc(PALETTE[k % len(PALETTE)])
        return self.cmap[name]

    def x_values(self, key):
        """(x array, axis title) for x key."""
        n = self.table.n if self.src == "file" and self.table else len(self.items)
        if key == "order":
            return np.arange(1, n + 1, dtype=float), ORDER_LABEL[self.src].capitalize()
        if self.src == "file":
            return self.table.num[key], key
        if key in ("first", "last"):
            v = [name_number(it.get("path") or it["label"], key) for it in self.items]
            if any(x is None for x in v):
                self.notes.append(f"some file names have no {key} number")
            return (np.array([np.nan if x is None else x for x in v], dtype=float),
                    self.st.get("mp_var_label") or f"{key} number in file name")
        return self.y_series(key)[0][1], riet_label(key)

    def y_series(self, key):
        """[(name, values, esds)] for y key: one per phase for a per-phase .riet value."""
        if self.src == "file":
            t = self.table
            e = t.esd_of(key)
            return [(key, t.num[key], t.num[e] if e else np.full(t.n, np.nan))]
        n = len(self.items)
        lab, _u, where = RIET_VALUES[key]
        if where == "pat":
            v = [getattr(it["pat"], key, None) if key in ("rwp", "gof") else it["pat"].info.get(key)
                 for it in self.items]
            return [(lab, np.array([np.nan if x is None else float(x) for x in v], dtype=float),
                     np.full(n, np.nan))]
        series = {}
        for j, it in enumerate(self.items):
            for ph in it["pat"].phases:
                if ph.name in self.ph_off:
                    continue
                if key == "wt":
                    val, esd = ph.wt, ph.wt_esd
                else:
                    val, esd = ph.info.get(key), ph.info.get(key + "_esd")
                if val is None:
                    continue
                vals, esds = series.setdefault(ph.name, (np.full(n, np.nan), np.full(n, np.nan)))
                vals[j] = float(val)
                esds[j] = float(esd) if esd is not None else np.nan
        return [(name, v, e) for name, (v, e) in series.items()]

    def hover_names(self):
        """Each point's name in the hover: the results file's first text column (else 'row n'), or the patterns'
        labels."""
        if self.src == "file":
            t = self.table
            if not t:                               # no results file yet (TOPAS has not written it)
                return []
            col = next((c for c in t.cols if c not in t.num), None)
            return t.text[col] if col else [f"row {j + 1}" for j in range(t.n)]
        return [it["label"] for it in self.items]

    def point_paths(self):
        """The file behind each point (clicking it shows that Model): the .riet file, or for a results
        file the listed .riet whose name appears in the row ('' when none does)."""
        if self.src == "riet":
            return [it.get("path") or "" for it in self.items]
        t = self.table
        stems = {os.path.splitext(os.path.basename(it.get("path") or ""))[0]: it.get("path") or ""
                 for it in self.items}
        texts = [c for c in t.cols if c not in t.num]
        return [next((stems[t.text[c][j]] for c in texts if t.text[c][j] in stems), "") for j in range(t.n)]

    def current_index(self):
        """The point of the pattern shown (in a results file: the row that names its file), or None."""
        cur = next((j for j, it in enumerate(self.items) if it.get("current")), None)
        if self.src == "riet" or cur is None or not self.table:
            return cur
        stem = os.path.splitext(os.path.basename(self.items[cur].get("path") or ""))[0]
        for col in self.table.cols:                 # the row naming the pattern shown
            if col not in self.table.num and stem in self.table.text[col]:
                return self.table.text[col].index(stem)
        return None

    def build(self):
        """The grid of trend plots (tr_n plots in tr_cols columns), as a Plotly figure."""
        st = self.st
        self.pcol = self.phase_colors()
        n_plots = max(1, min(int(st.get("tr_n") or 4), TREND_MAX))
        cols = max(1, min(int(st.get("tr_cols") or 2), 6, n_plots))
        rows = math.ceil(n_plots / cols)
        common = is_on(st.get("tr_common"))
        plots = resolve(st, self.table, src=self.src)[:n_plots]
        # gaps as a fraction of the figure: room for the next plot's y title (and this one's y2)
        right2 = any(p["y2"] for k, p in enumerate(plots) if (k + 1) % cols)
        hgap = min((210 if right2 else 130) / self.W, 0.9 / max(cols - 1, 1))
        self.fig = fig = make_subplots(rows=rows, cols=cols, specs=[[{"secondary_y": True}] * cols] * rows,
                                       shared_xaxes="all" if common else False,
                                       horizontal_spacing=hgap, vertical_spacing=min(0.12, 0.3 / rows))
        names, cur = self.hover_names(), self.current_index()
        paths = np.asarray(self.point_paths() if not (self.src == "file" and not self.table) else [], dtype=object)
        ms = max(self.ms * 1.6, 4)
        shown = set()
        ax = dict(showgrid=False, zeroline=False, showline=True, mirror=True, ticks="outside",
                  tickfont=self.font, linecolor=self.c_frame, linewidth=self.axw, tickwidth=self.axw,
                  tickcolor=self.c_frame)
        nothing = self.src == "file" and not self.table
        nmf = self.src == "file" and not nothing and {"dominant", "Rp", "C1_pc"} <= set(self.table.cols)
        # characters that fit along a plot's height (each row half the Size's; a character ~0.55 of its size)
        room = 0.75 * self.H * max(rows, 2) / 2 / rows / (0.55 * float(self.tfont.get("size") or 14))
        for i, p in enumerate(plots):
            r, c = i // cols + 1, i % cols + 1
            sub = fig.get_subplot(r, c)
            xref = sub.xaxis.plotly_name.replace("axis", "")
            yref = sub.yaxis.plotly_name.replace("axis", "")
            xs, xt = (np.array([]), "") if nothing else self.x_values(p["x"])
            titles = {False: [], True: []}
            drew = False
            for right, keys in ((False, p["y1"]), (True, p["y2"])):
                for key in ([] if nothing else keys):
                    for name, vals, esds in self.y_series(key):
                        ok = np.isfinite(xs) & np.isfinite(vals)
                        if not ok.any():
                            continue
                        o = np.argsort(xs[ok], kind="stable")
                        idx = np.where(ok)[0][o]
                        col = self.color(name)
                        y, e = vals[idx], esds[idx]
                        if p["norm"]:                   # ÷ the first value along x (esds too)
                            first = y[0]
                            if first == 0 or not np.isfinite(first):
                                self.notes.append(f"plot {i + 1}: {name} starts at 0, not normalised")
                            else:
                                y, e = y / first, e / abs(first)
                        show_e = p["esd"] and bool(np.isfinite(e).any())
                        lname = name + (" (right)" if right else "")
                        fig.add_trace(go.Scatter(
                            x=xs[idx], y=y, mode="lines+markers", name=lname, legendgroup=lname,
                            showlegend=lname not in shown,
                            line=dict(color=col, width=self.lw, dash="dash" if right else "solid"),
                            marker=dict(color=col, size=ms, symbol="circle-open" if right else "circle"),
                            error_y=dict(type="data", array=np.nan_to_num(e), visible=show_e, color=col,
                                         thickness=max(self.lw * 0.8, 0.5), width=3),
                            customdata=np.stack([np.asarray(names, dtype=object)[idx],
                                                 [f" ± {v:.4g}" if np.isfinite(v) else "" for v in e],
                                                 paths[idx]], axis=-1),
                            hovertemplate=f"%{{customdata[0]}}<br>{lname}: %{{y:.6g}}%{{customdata[1]}}"
                                          f"<br>{xt}: %{{x:.6g}}<extra></extra>"),
                            row=r, col=c, secondary_y=right)
                        shown.add(lname)
                        drew = True
                    titles[right].append(riet_label(key) if self.src == "riet" else key)
            for right in (False, True):
                titles[right] = axis_title(titles[right], room, nmf) + (" ÷ first" if p["norm"] and titles[right] else "")
            if cur is not None and len(xs) > cur and np.isfinite(xs[cur]):
                self.shapes.append(dict(type="line", xref=xref, yref=f"{yref} domain", x0=xs[cur], x1=xs[cur],
                                        y0=0, y1=1, line=dict(color=self.ink, width=max(self.lw * 0.8, 0.8),
                                                              dash="dot")))
            self.annotations.append(dict(xref=f"{xref} domain", yref=f"{yref} domain", x=0.01, y=0.99,
                                         xanchor="left", yanchor="top", showarrow=False, text=str(i + 1),
                                         font=dict(self.font, color="#999999")))
            if not drew:
                self.annotations.append(dict(xref=f"{xref} domain", yref=f"{yref} domain", x=0.5, y=0.5,
                                             showarrow=False, text="nothing to plot", font=self.font))
            fig.update_yaxes(title=dict(text=titles[False], font=self.tfont), row=r, col=c,
                             secondary_y=False, **ax)
            fig.update_yaxes(title=dict(text=titles[True], font=self.tfont), row=r, col=c,
                             secondary_y=True, visible=bool(titles[True]), tickmode="auto",
                             **dict(ax, mirror=False))
            bottom = i + cols >= n_plots
            show_xt = (not common) or bottom
            fig.update_xaxes(title=dict(text=xt if show_xt else "", font=self.tfont), row=r, col=c,
                             showticklabels=True, **ax)
            if p["x"] == "order" and len(xs) <= 40:
                fig.update_xaxes(tickvals=list(xs), ticktext=[str(int(v)) for v in xs], row=r, col=c)
        self.n_lanes = 0
        self.colors = [None] * len(self.items)
        self.H = self.H * max(rows, 2) / 2         # each row half the Size's height, as in 2 x 2
        self.add_title()
        self._layout(True)
        if st.get("legend_pos", "top-right") in ("top-right", "top-left"):     # inside would cover a plot
            fig.update_layout(legend=dict(x=1.02, y=1, xanchor="left", yanchor="top"))
        fig.update_layout(uirevision="trends")
        return fig


def build_trends_figure(items, st, ds, thin=True, n_listed=None):
    """(figure, note) for the Trends view. n_listed: the patterns listed (ticked or not); 0 = nothing
    open, so a results file is read (source_of)."""
    model_paths = [it.get("path") for it in items if it.get("path")]
    table, note = None, ""
    src = source_of(st, n_listed)
    if src == "file":
        path = results_path(st, ds, model_paths)
        table = read_table(path)
        none_open = n_listed == 0 and not is_on(st.get("tr_file_on"))
        note = (f"Trends from {path} ({table.n} rows)" if table
                else f"Trends: no results file found ({path or 'results.txt'}); "
                     + ("Browse… for one under Trends" if none_open
                        else "tick off 'plot from a file' or Browse… for one"))
    else:
        note = f"Trends of {len(items)} ticked patterns"
    tf = TrendsFigure(items, st, table, thin, src)
    fig = tf.build()
    if tf.notes:
        note += "; " + "; ".join(dict.fromkeys(tf.notes))
    return fig, note


# ---- side panel ---------------------------------------------------------------------------------
def _opts(pairs):
    """Drop-down options from (value, label) pairs."""
    return [{"label": l, "value": v} for v, l in pairs]


def trends_section(st):
    """The Trends side panel's body, greyed out outside the trends view (dim rule 'tr')."""
    small = {"fontSize": "12px"}
    rows = []
    for i in range(1, TREND_MAX + 1):
        dd = lambda key, ph, multi: dcc.Dropdown(                                      # noqa: E731
            id=f"tr_{key}_{i}", value=st.get(f"tr_{key}_{i}"), multi=multi, placeholder=ph,
            clearable=multi, options=[], optionHeight=28, className="rp-dd", style=small)
        line = lambda label, comp: html.Div(                                           # noqa: E731
            [html.Span(label, style={"display": "inline-block", "width": "24px", "flex": "none"}),
             html.Div(comp, style={"flex": "1", "minWidth": 0})],
            style={"display": "flex", "alignItems": "center", "margin": "2px 0"})
        rows.append(html.Div(id=f"tr_row_{i}", style={"margin": "10px 0 2px", "display": "block" if i <= 4 else "none"},
                             children=[
            html.Div([html.Span(f"Plot {i}"),
                      html.Span(_tick(f"tr_norm_{i}", "÷ first", st.get(f"tr_norm_{i}")), id=f"tr_norm_box_{i}",
                                style={"marginLeft": "auto"}),
                      html.Span(_tick(f"tr_esd_{i}", "esds", st.get(f"tr_esd_{i}")), id=f"tr_esd_box_{i}",
                                style={"marginLeft": "10px"})],
                     style={"display": "flex", "alignItems": "center"}),
            _tip(f"tr_norm_box_{i}", "Divide each line (and its esds) by its first value along x."),
            _tip(f"tr_esd_box_{i}", "Error bars where the value has an esd (results file: the column to the right, "
                                    "when its name contains 'esd')."),
            line("X", dd("x", "x axis", False)),
            line("y1", dd("y1", "left axis: one or more", True)),
            line("y2", dd("y2", "right axis (optional)", True))]))
    return html.Div(children=[_dim(
        "tr",
            html.Div(_tick("tr_common", "common x axis (set by plot 1)", st.get("tr_common")), id="tr_common_box"),
            _tip("tr_common_box", "Every plot uses plot 1's X, and zooming x in one zooms them all."),
            html.Div(_tick("tr_file_on", "plot from a file (e.g. results.txt)", st.get("tr_file_on")), id="tr_file_on_box"),
            _tip("tr_file_on_box", "Off: plot any values in the ticked .riet files.\n"
                                   "On: plot columns from a results.txt file.\n"
                                   "With no .riet files open, the results file is used either way."),
            html.Div(id="tr_file_box", style={"display": "none"}, children=[
                dbc.InputGroup([dbc.Input(id="tr_file", value=st.get("tr_file") or "", debounce=True, size="sm",
                                          placeholder="blank: results.txt beside the .inp"),
                                dbc.Button("Browse…", id="tr_browse", size="sm", color="secondary", outline=True)],
                               size="sm", className="rp-ig")]),
            _fold("tr_plots", "Plots", [
            html.Div([dbc.InputGroup([dbc.InputGroupText("plots"),
                                      dbc.Input(id="tr_n", type="number", min=1, max=TREND_MAX, step=1,
                                                value=st.get("tr_n") or 4, debounce=True, size="sm")],
                                     size="sm", className="rp-ig", style={"width": "112px"}),
                      dbc.InputGroup([dbc.InputGroupText("per row"),
                                      dbc.Input(id="tr_cols", type="number", min=1, max=6, step=1,
                                                value=st.get("tr_cols") or 2, debounce=True, size="sm")],
                                     size="sm", className="rp-ig", style={"width": "124px"})],
                     id="tr_grid", className="rp-bar"),
            _tip("tr_grid", f"Up to {TREND_MAX} plots, 1-6 per row."),
            *rows]))])


def register_trends(rapp, ask_open_paths):
    """The section's callbacks: options and values of the drop-downs for the source, the common-x
    greying, the rows shown, and Browse…. rapp: the RietApp (ds, mp_items)."""
    app = rapp.app
    mem = {"src": None, "table": False}
    ids = [(f"tr_x_{i}", f"tr_y1_{i}", f"tr_y2_{i}") for i in range(1, TREND_MAX + 1)]
    outs = []
    for x, y1, y2 in ids:
        outs += [Output(x, "options"), Output(x, "value", allow_duplicate=True), Output(x, "disabled"),
                 Output(y1, "options"), Output(y1, "value", allow_duplicate=True),
                 Output(y2, "options"), Output(y2, "value", allow_duplicate=True)]

    @app.callback(*outs, *[Output(f"tr_row_{i}", "style") for i in range(1, TREND_MAX + 1)],
                  Output("tr_file_box", "style"), Output("tr_status", "children"),
                  Input("version", "data"), Input("tr_file_on", "value"), Input("tr_file", "value"),
                  Input("tr_n", "value"), Input("tr_common", "value"), Input("tr_x_1", "value"),
                  Input("view", "value"), *[State(k, "value") for trio in ids for k in trio],
                  prevent_initial_call="initial_duplicate")
    def trend_controls(_v, file_on, path, n, common, _x1, view, *vals):
        st = {"tr_file_on": file_on, "tr_file": path, "tr_common": common}
        for (x, y1, y2), k in zip(ids, range(0, len(vals), 3)):
            st[x], st[y1], st[y2] = vals[k], vals[k + 1], vals[k + 2]
        items = rapp.mp_items()
        src = source_of(st, len(items))
        table, status = None, ""
        if src == "riet":
            status = f"From the {len(items)} files listed under Multiple patterns (ticked ones)"
            if items and not any(it["path"].lower().endswith(FIT_EXT) for it in items):
                status += ". None is a Rietveld fit, so there are no refined values to plot"
        else:
            f = results_path(st, rapp.ds, [it["path"] for it in items])
            table = read_table(f)
            status = (f"{os.path.basename(f)}: {table.n} rows, {len(table.values())} columns to plot"
                      + (f" (heading {', '.join(table.dropped)} has no data)" if table.dropped else "")
                      if table else f"No results file: {f or 'results.txt not found beside the .inp'}")
            if not items and not is_on(file_on):
                status = "Nothing open: from a results file. " + (status if table or f else
                                                                  "Browse… for one (e.g. results.txt)")
        # a results file that has just appeared (e.g. started with --trends before TOPAS wrote it)
        # gets the defaults: with no file every plot was set to nothing, which would otherwise stick
        appeared = src == "file" and table is not None and mem["src"] == "file" and not mem["table"]
        reset = (mem["src"] is not None and mem["src"] != src or (src == "file" and ctx.triggered_id == "tr_file")
                 or appeared)
        mem["src"], mem["table"] = src, table is not None
        plots = resolve(st, table, reset=reset, src=src)
        xo, yo = choices(src, table)
        res = []
        on = is_on(common)
        for i, p in enumerate(plots):
            # only values that change: each one sent has the plot drawn again
            x, y1, y2 = [no_update if (v or None) == (st[k] or None) else v
                         for v, k in zip((p["x"], p["y1"], p["y2"]), ids[i])]
            res += [_opts(xo), x, on and i > 0, _opts(yo), y1, _opts(yo), y2]
        n = max(1, min(int(n or 4), TREND_MAX))
        res += [{"margin": "10px 0 2px", "display": "block" if i < n else "none"} for i in range(TREND_MAX)]
        # the status line only in Trends, or when a results file is being set up (it says what was read)
        tree = getattr(rapp, "nmf", None) and rapp.nmf.clusters.tree_on()       # (the clusters' tree is drawn instead)
        quiet = (view != "trends" or tree) and ctx.triggered_id not in ("tr_file", "tr_file_on")
        res += [{"display": "block" if src == "file" else "none"}, no_update if quiet else status]
        return res

    @app.callback(Output("model", "value", allow_duplicate=True), Input("graph", "clickData"),
                  State("view", "value"), State("model", "options"), prevent_initial_call=True)
    def pick_model(click, view, opts):
        """Trends: a click on a point makes its file the Model shown (single view then shows it)."""
        pts = (click or {}).get("points") or []
        cd = pts[0].get("customdata") if pts else None
        if view != "trends" or not cd or len(cd) < 3 or not cd[2]:
            return no_update
        want = os.path.normcase(os.path.abspath(cd[2]))
        return next((o["value"] for o in opts or [] if os.path.normcase(os.path.abspath(o["value"])) == want),
                    no_update)

    @app.callback(Output("tr_file", "value"), Output("tr_file_on", "value"), Input("tr_browse", "n_clicks"),
                  State("tr_file", "value"), prevent_initial_call=True, locked=False)
    def browse(_n, cur):
        start = os.path.dirname(cur) if cur else rapp.open_home()     # else where Open… last went
        try:
            got = ask_open_paths(start, title="Results file to plot trends from",
                                 filetypes=[("Results", "*.txt *.dat *.csv *.tsv"), ("All files", "*.*")])
        except Exception:                       # noqa: BLE001 - no file dialog here: type the path
            return no_update, no_update
        if not got:
            return no_update, no_update
        return got[0], True
