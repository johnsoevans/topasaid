"""Sidebar building blocks and small helpers of topasaid_plotter.py's app (no app state here).

- Constants the sections share: CONTROLS (one sidebar control per DEFAULTS key), file types for
  the dialogs, styles (HEAD, GREY, SMALL, WIDE), ASSETS (the page's JavaScript and CSS).
- The file dialogs (ask_open_paths, ask_save_path): Tk in a child process.
- Widgets (_radio, _num, _text, _dropdown, _row, _dim, _section, _note, _colour, ...) and row
  helpers for the two lists with tick and scale boxes (short_key, read_row_boxes, _row_style).
- The user manual for the Help panel (manual_text).
"""

import json
import os
import sys
import threading
import time

from dash import dcc, html, no_update

from read_riet import FIT_EXT, fnum
from topasaid_plotter_figure import DEFAULTS, PRESETS, to_hex
from topasaid_plotter_trends import uses_phases
from plot_library import lib_specs, PEAKS_SUFFIX, STICK_EXTS


PHASE_SHOW = ("ticks", "sticks")                   # 'show' values set in the Rietveld phases section
HITS_LISTED = 50                                   # search matches in the drop-down (and Add all)
LIB_MAX_ROWS = 200                                 # entry rows shown (the page slows with thousands)
IDLE_EXIT_MIN = 3          # the server stops this many minutes after its last browser tab closes
IDLE_POLL_S = 10           # how often it checks
RESCAN_S = 5               # Rescan folder: seconds between looks at the folder (on the 2 s timer)
RESCAN_SETTLE_S = 2        # ... and a new file joins once unchanged this long (TOPAS done writing)
# The page's own JavaScript and CSS (arrow keys, row selection, the clientside callbacks as
# ClientsideFunction("tplot", name), the dark theme): Dash serves every file in this folder.
ASSETS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "topasaid_plotter_assets")
MULTI_VIEWS = ("overlay", "waterfall", "surface", "trends")   # views drawn by MultiFigureBuilder
LIB_SEL_KEYS = ("lib_on", "lib_scale", "lib_color")   # set by the per-entry tick, scale and colour boxes
CONTROLS = [k for k in DEFAULTS if k != "zoom" and k not in LIB_SEL_KEYS]   # one sidebar control each
STYLE_KEYS = list(PRESETS["screen"].keys())
FONTS = ["Arial", "Helvetica", "Calibri", "Segoe UI", "Times New Roman", "Georgia",
         "Courier New", "DejaVu Sans"]
OPEN_TYPES = [("Fits and patterns", "*.inp *" + FIT_EXT + " *.xy *.xye *.raw"),
              ("Peak lists", "*" + PEAKS_SUFFIX),
              ("Stick files", " ".join("*" + e for e in STICK_EXTS)), ("All files", "*.*")]
PEAK_TYPES = [("Peak lists", "*" + PEAKS_SUFFIX), ("Text files", "*.txt *.dat *.pks"), ("All files", "*.*")]
_DIALOG = threading.Lock()
HITS_HINT = "search above then pick match here to add"
CURRENT_STYLE = {"background": "var(--rp-current, #ffe8a3)", "fontWeight": 600}    # the current library entry in the list




# The file dialogs run in a child Python process: Tk must own the main thread of its process
# (macOS refuses otherwise) and the app calls them from Dash's worker threads. The child gets its
# arguments as JSON and prints its answer as JSON.
DIALOG_SCRIPT = r"""
import json, sys, tkinter
from tkinter import filedialog
a = json.loads(sys.argv[1])
kind, types = a.pop("kind"), [tuple(t) for t in a.pop("filetypes", None) or []]
root = tkinter.Tk()
root.withdraw()
root.attributes("-topmost", True)
try:
    if kind == "folder":
        got = filedialog.askdirectory(parent=root, mustexist=True, **a)
        got = [got] if got else []
    elif kind == "open":
        got = list(filedialog.askopenfilenames(parent=root, filetypes=types, **a) or [])
    else:
        got = filedialog.asksaveasfilename(parent=root, filetypes=types, **a) or ""
finally:
    root.destroy()
sys.stdout.write(json.dumps(got))
"""


def _dialog(kind, **kw):
    """Run one file dialog (kind folder | open | save) in a child process; its answer. Raises
    RuntimeError when no dialog can be shown here (no Tk, no display): the callers then say
    to type the path."""
    import subprocess
    with _DIALOG:
        r = subprocess.run([sys.executable, "-c", DIALOG_SCRIPT, json.dumps(dict(kw, kind=kind))],
                           capture_output=True, text=True)
    if r.returncode != 0:
        err = (r.stderr.strip().splitlines() or ["the dialog failed"])[-1]
        raise RuntimeError(err)
    return json.loads(r.stdout or "null")


def ask_open_paths(initial_dir, folder=False, title=None, filetypes=None):
    """The system's file-open dialog (the app runs on this machine): a list of the files picked
    (several allowed), or with folder=True [the folder picked]; [] if cancelled."""
    if folder:
        got = _dialog("folder", initialdir=initial_dir,
                      title=title or f"Open every {FIT_EXT} file (else every pattern) in a folder")
    else:
        got = _dialog("open", initialdir=initial_dir, filetypes=filetypes or OPEN_TYPES,
                      title=title or "Open a refinement (.inp or " + FIT_EXT + "), pattern, stick files or "
                                     "peak lists (several " + FIT_EXT + ", pattern, stick or peak files at once)")
    return list(got or [])


SAVE_TYPES = [("PNG image", "*.png"), ("SVG (vector)", "*.svg"), ("JPEG image", "*.jpg"),
              ("PDF (vector)", "*.pdf"), ("Interactive HTML", "*.html"), ("All files", "*.*")]


def ask_save_path(initial_dir, initial_name):
    """The system's save-as dialog for an export: the path chosen ('' if cancelled). A name typed
    without an extension keeps initial_name's (the format)."""
    ext = os.path.splitext(initial_name)[1] or ".png"
    types = sorted(SAVE_TYPES, key=lambda t: t[1] != "*" + ext.lower())   # current format first
    got = _dialog("save", initialdir=initial_dir, title="Export the plot as",
                  initialfile=os.path.basename(initial_name), filetypes=types, defaultextension=ext)
    if got and not os.path.splitext(got)[1]:
        got += ext
    return os.path.normpath(got) if got else ""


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


def short_key(text, table):
    """A short, id-safe key for a list row standing for text (a library entry, a pattern), noted in
    table (key -> text) so the callbacks can find the text again."""
    import hashlib
    k = hashlib.md5(text.encode("utf-8")).hexdigest()[:12]
    table[k] = text
    return k


def read_row_boxes(ticks, facs, changed, table, scale, ticked, unticked):
    """A list's row tick and scale boxes ([{'id', 'value'}] from wildcard Inputs or States).
    A tick box counts only when it is one of `changed` (the boxes that triggered the callback), so
    boxes the page has not redrawn yet (a long list, a slow browser) cannot undo what scoring or
    Tick all just set: ticked(text) / unticked(text) record it. A scale box sets scale[text]
    (blank, 0 or 1 = no factor)."""
    for d in ticks or []:
        text = table.get(d["id"]["key"])
        if text is not None and d["id"]["key"] in changed:
            (ticked if d.get("value") else unticked)(text)
    for d in facs or []:
        text, f = table.get(d["id"]["key"]), fnum(d.get("value"))
        if text is None:
            continue
        if f is None or f <= 0 or f == 1:
            scale.pop(text, None)
        else:
            scale[text] = f


def colour_pair(text, picked, from_picker):
    """A colour text box and its colour picker kept in step: (new text, new picker value), no_update
    where nothing changes; a typed name shows as its hex in the picker."""
    if from_picker:
        return (picked if picked and picked != to_hex(text) else no_update), no_update
    h = to_hex(text)
    return no_update, (h if h and h != picked else no_update)


# --------------------------------------------------------------------------
# Sidebar widgets
# --------------------------------------------------------------------------
HEAD = {"fontWeight": 600, "marginTop": "8px", "display": "block"}
SMALL = {"fontSize": "12px"}
GREY = {"color": "var(--rp-grey, #666)", **SMALL}
NARROW = "62px"                          # two number boxes on one row
WIDE = "178px"                           # a drop-down or text box beside a label
COLOUR_KEYS = ("obs_color", "calc_color", "diff_color", "bkg_color", "frame_color")


def _radio(id_, opts, val):
    return dcc.RadioItems(id=id_, options=[{"label": l, "value": v} for v, l in opts], value=val,
                          inline=True, inputStyle={"marginRight": "3px", "marginLeft": "8px"})


def _num(id_, val, step=0.1, w="70px"):
    return dcc.Input(id=id_, type="number", value=val, step=step, debounce=True, style={"width": w})


def _text(id_, val, w=WIDE, **kw):
    return dcc.Input(id=id_, value=val, debounce=True, style={"width": w}, **kw)


def _dropdown(id_, val, options):
    return dcc.Dropdown(id=id_, clearable=False, value=val, options=options,
                        style={"width": WIDE, "display": "inline-block"})


def _row(label, comp):
    return html.Div([html.Span(label, style={"display": "inline-block", "width": "120px"}), comp],
                    style={"margin": "3px 0"})


def _dim(key, *children):
    """A wrapper the view greys out (dim_state) when its controls do nothing there; they stay
    clickable and keep their values. key 'name:n' shares the rule of 'name' (ACTIVE_IN)."""
    return html.Div(id={"type": "dim", "key": key}, children=list(children))


def active_in(s, view):
    """{rule: whether those controls change the plot} for settings s and the view drawn (single
    when overlay / waterfall / surface / trends has fewer than two patterns)."""
    S, O, W, F, T = (view == v for v in ("single", "overlay", "waterfall", "surface", "trends"))
    mt = s.get("mp_ticks", "auto")
    ticks = (O or W or F) and mt != "off" and (mt != "auto" or W)
    lab = s.get("mp_labels", "auto")
    calc = (O or W) and s.get("mp_show") == "calc"
    phase_trend = T and uses_phases(s)
    return {
        "xunit": not T, "yscale": not T, "auto_y": S or O or W, "obs": S or O or W, "bkg": not T,
        "show": S, "diff": S, "mag": not T, "xrange": not T, "yrange": S or O or W, "stick": S,
        "ph_show": S, "ph_mode": S, "ph_rows": S or ticks or phase_trend,
        "pk_show": S, "lib_show": S, "lib_draw": S,
        "st_stick": S, "st_alpha": S, "st_ticks": S or ticks, "st_diffh": S, "st_pie": S,
        "st_legend": S or T or (O and lab in ("auto", "legend")) or (W and lab == "legend"),
        "c_obs": S, "c_calc": S or (calc and s.get("mp_calc", "red") == "red"), "c_diff": S, "c_bkg": S,
        "m_show": O or W, "m_calc": calc, "m_pal": O or W or F, "m_ticks": O or W or F,
        "m_norm": O or W or F, "m_step": W, "m_names": O or W, "m_order": O or W or F, "m_varname": F or T,
        "m_shade": F, "tr": T,
    }


# where a greyed-out control does its job instead (dim_state's hover text)
DIM_HINT = {
    "ph_show": "; in overlay, waterfall and surface use hkl ticks under Multiple pattern options",
    "ph_rows": "; set hkl ticks under Multiple pattern options to use them here",
    "st_ticks": "; set hkl ticks under Multiple pattern options to use them here",
    "show": "; Multiple pattern options set what overlay and waterfall draw",
    "c_obs": "; Multiple pattern options' Colours set the pattern colours",
    "tr": "; pick trends under View (top) to use them",
}


def _sub(text):
    """A group heading inside a sidebar section."""
    return html.Div(text, style={"margin": "7px 0 1px", "fontWeight": "600", "color": "var(--rp-sub, #444)"})


def _note(text):
    return html.Div(text, style=GREY)


def _colour(id_, val):
    """A colour box (#hex or a name) and the browser's colour picker beside it, kept in step."""
    return html.Div([_text(id_, val, "110px"),
                     dcc.Input(id=id_ + "_pick", type="color", value=to_hex(val, "#000000"), debounce=0.4,
                               style={"width": "34px", "height": "22px", "padding": "0", "marginLeft": "4px",
                                      "verticalAlign": "middle", "border": "none"})],
                    style={"display": "inline-block"})


def pattern_box_style(n):
    """The Pattern list (with its ◀ ▶) is shown only when there is more than one pattern."""
    return {"display": "block" if n > 1 else "none"}


def load_status(msgs):
    """The status line after a load: one line, each message once; the full list on hover."""
    uniq = list(dict.fromkeys(msgs))
    text = f"Last load {time.strftime('%H:%M:%S')}"
    if uniq:
        text += "; " + uniq[0] + (f" (+{len(uniq) - 1} more: hover)" if len(uniq) > 1 else "")
    return html.Span(text, title="\n".join(uniq),
                     style={"display": "block", "whiteSpace": "nowrap", "overflow": "hidden",
                            "textOverflow": "ellipsis"})


def _arrow(id_, text, tip):
    return html.Button(text, id=id_, title=tip, style={"padding": "0 7px"})


def _section(title, children, open=False, **kw):     # noqa: A002 - Details' own name
    """A collapsible sidebar section, closed at start unless open."""
    return html.Details(open=open, children=[html.Summary(html.B(title))] + children, **kw)


def _checked(v):
    """A saved on/off setting as a Checklist value."""
    return v if isinstance(v, list) else (["on"] if v else [])


def _row_style(current):
    return dict({"display": "flex", "alignItems": "center", "gap": "4px", "padding": "1px 2px"},
                **(CURRENT_STYLE if current else {}))


def _fac_style(on):
    return {"width": "52px", "display": "inline-block" if on else "none"}


def _swatch(colour):
    """A list row's colour square (an empty outline when the row is not drawn)."""
    return {"display": "inline-block", "width": "18px", "height": "8px", "margin": "0 3px", "borderRadius": "2px",
            "cursor": "pointer", "background": colour or "transparent",
            "border": "none" if colour else "1px solid #bbb"}


DEL_TIP = "remove from this list (the file is not changed); with this row selected, every selected row"


def list_row(kind, key, label, on, current, colour=None, scale=1.0, extra=(), title=None, row_id=False,
             sw_title="colour: click to pick one (for every selected row when this one is selected)",
             fac_title="scale factor (1 = as measured)", fac=True, delete=True):
    """One row of the pattern list (kind 'mp'), the entries list ('lib') or the Rietveld phases
    list ('ph', fac=False, delete=False), built the same way for all: tick box, colour swatch,
    label, extra (e.g. a score), scale box, delete ✕. Component ids are {'type': kind + '_tick' |
    '_sw' | '_fac', 'key': key}; the row carries data-key (rows.js: selection, colour picker, ✕)
    and, with row_id, the id {'type': kind + '_row', 'key': key}."""
    kw = {"id": {"type": kind + "_row", "key": key}} if row_id else {}
    return html.Div(style=_row_style(current), title=title, **{"data-key": key}, **kw, children=[
        dcc.Checklist(id={"type": kind + "_tick", "key": key}, value=["on"] if on else [],
                      options=[{"label": "", "value": "on"}], inputStyle={"marginRight": "2px"}),
        html.Span(id={"type": kind + "_sw", "key": key}, style=_swatch(colour), title=sw_title),
        html.Span(label, style={"flex": "1", "overflow": "hidden", "textOverflow": "ellipsis",
                                "whiteSpace": "nowrap"}),
        *extra,
        *([html.Span(title=fac_title, children=dcc.Input(
            id={"type": kind + "_fac", "key": key}, type="number", min=0, step=0.1, debounce=True,
            value=scale, style=_fac_style(True)))] if fac else []),
        *([html.Span("✕", className="rp-del", title=DEL_TIP)] if delete else [])])


LIST_BOX = {"maxHeight": "240px", "minHeight": "20px", "overflowY": "auto", "margin": "2px 0 6px",
            "border": "1px solid var(--rp-line, #ddd)", "padding": "2px 4px", "fontSize": "12px"}


def theme_class(st):
    """The app root's class: 'dark' for the dark theme (plotter.css), else none."""
    return "dark" if st.get("theme") == "dark" else ""


def show_box_style(view, n):
    """Show first / Show last: in the single view with two or more patterns in the list."""
    on = (view or "single") == "single" and n > 1
    return {"display": "flex" if on else "none", "gap": "4px", "marginTop": "4px"}


def view_box_style(n):
    """The View row is shown when there are two or more patterns to compare, or none (nothing open:
    trends from a results file); hidden with a single pattern."""
    return {"display": "none" if n == 1 else "block"}


MANUAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "docs",
                      "topasaid_plotter_manual.md")
HELP_STYLE = {"display": "block", "width": "460px", "minWidth": "460px", "padding": "10px 14px",
              "overflowY": "auto", "height": "96vh", "borderLeft": "1px solid var(--rp-line, #ddd)",
              "fontFamily": "Segoe UI, Arial", "fontSize": "13px"}
HELP_STYLE_HIDDEN = dict(HELP_STYLE, display="none")


def manual_text():
    """The user manual (docs/topasaid_plotter_manual.md in the skill), or a note if it is missing."""
    try:
        with open(MANUAL, encoding="utf-8") as f:
            return f.read()
    except OSError:
        return (f"The manual was not found ({os.path.normpath(MANUAL)}). It is part of the "
                "topas-inp-writer skill; reinstall the skill, or ask Claude about the TopasAId plotter.")
