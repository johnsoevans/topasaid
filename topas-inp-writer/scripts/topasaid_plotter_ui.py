"""Side-panel building blocks and small helpers of topasaid_plotter.py's app (no app state here).

- Constants the sections share: CONTROLS (one panel control per DEFAULTS key), file types for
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

import dash_bootstrap_components as dbc
from dash import dcc, html, no_update

from read_riet import FIT_EXT, fnum
from topasaid_plotter_figure import DEFAULTS, is_on, PRESETS, to_hex
from plot_library import lib_specs, PEAKS_SUFFIX, STICK_EXTS


PHASE_SHOW = ("ticks", "sticks")                   # 'show' values set in the Rietveld phases section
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
CONTROLS = [k for k in DEFAULTS if k != "zoom" and k not in LIB_SEL_KEYS]   # one panel control each
STYLE_KEYS = list(PRESETS["screen"].keys())
FONTS = ["Arial", "Helvetica", "Calibri", "Segoe UI", "Times New Roman", "Georgia",
         "Courier New", "DejaVu Sans"]
OPEN_TYPES = [("Fits and patterns", "*.inp *" + FIT_EXT + " *.xy *.xye *.raw"),
              ("Peak lists", "*" + PEAKS_SUFFIX),
              ("Stick files", " ".join("*" + e for e in STICK_EXTS)), ("TopasAId sessions", "*.zip"),
              ("All files", "*.*")]
PEAK_TYPES = [("Peak lists", "*" + PEAKS_SUFFIX), ("Text files", "*.txt *.dat *.pks"), ("All files", "*.*")]
_DIALOG = threading.Lock()
HITS_HINT = "set chemistry above then select here"
# the current pattern / library entry in its list; rows.js finds it by the bold (fontWeight 600)
# to scroll it into view
CURRENT_STYLE = {"background": "var(--rp-current, #ffe8a3)", "fontWeight": 600}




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
# Panel widgets (Dash Bootstrap Components; their look is in plotter.css)
# --------------------------------------------------------------------------
HEAD = {"fontWeight": 600, "marginTop": "8px", "display": "block"}
SMALL = {"fontSize": "12px"}
GREY = {"color": "var(--rp-grey, #666)", **SMALL}
NARROW = "62px"                          # two number boxes on one row
WIDE = "100%"                            # a drop-down or text box beside a label: the rest of the row
COLOUR_KEYS = ("obs_color", "calc_color", "diff_color", "bkg_color", "frame_color")
TIP_DELAY = {"show": 500, "hide": 0}


def _radio(id_, opts, val):
    """A choice of a few: a small segmented button group (dbc.RadioItems; the value as before)."""
    return dbc.RadioItems(id=id_, options=[{"label": l, "value": v} for v, l in opts], value=val,
                          className="btn-group btn-group-sm rp-seg", inputClassName="btn-check",
                          labelClassName="btn btn-outline-secondary", labelCheckedClassName="active")


def _num(id_, val, step=0.1, w="70px", unit=None, before=None, **kw):
    """A number box; with unit (after) or before (a word in front): a dbc.InputGroup."""
    box = dbc.Input(id=id_, type="number", value=val, step=step, debounce=True, size="sm",
                    style=None if unit or before else {"width": w}, **kw)
    if not (unit or before):
        return box
    return dbc.InputGroup(([dbc.InputGroupText(before)] if before else []) + [box]
                          + ([dbc.InputGroupText(unit)] if unit else []), size="sm", className="rp-ig",
                          style={"width": w})


def _text(id_, val, w=WIDE, **kw):
    return dbc.Input(id=id_, value=val, debounce=kw.pop("debounce", True), size="sm", style={"width": w}, **kw)


def _dropdown(id_, val, options):
    return dcc.Dropdown(id=id_, clearable=False, value=val, options=options, className="rp-dd")


def _row(label, comp, stack=False):
    """A labelled row: the label in a narrow column and the control beside it, or (stack) above it."""
    return html.Div([html.Label(label, className="rp-lab"), comp], className="rp-row rp-stack" if stack else "rp-row")


def _tick(id_, label, value):
    """An on/off setting: a tick box, value True/False (is_on reads old ["on"] values too)."""
    return dbc.Checkbox(id=id_, label=label, value=is_on(value), className="rp-tick")


def _check(id_, label, value):
    """A tick box for an option a button uses: value ["on"] / [] as before."""
    return dbc.Checklist(id=id_, options=[{"label": label, "value": "on"}], value=_checked(value),
                         className="rp-check")


def _btn(text, id_, primary=False, **kw):
    """A small button: the panel's main one solid (primary), the others outlined."""
    return dbc.Button(text, id=id_, size="sm", color="primary" if primary else "secondary",
                      outline=not primary, **kw)


def _tip(target, text):
    """A hover text for the control with id target (a long one, beside it)."""
    return dbc.Tooltip(text, target=target, placement="right", delay=TIP_DELAY, className="rp-tip")


def _bar(*children, cls="", **kw):
    """Controls side by side on one line, wrapping when the panel is too narrow."""
    return html.Div(list(children), className=("rp-bar " + cls).strip(), **kw)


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
    focus = (O or W) and is_on(s.get("mp_focus"))         # "grey all but shown and selected": sets the colours
    from topasaid_plotter_trends import uses_phases     # here: that module imports this one
    phase_trend = T and uses_phases(s)
    return {
        "xunit": not T, "yscale": not T, "auto_y": S or O or W, "obs": S or O or W, "bkg": not T,
        "show": S, "diff": S, "mag": not T, "xrange": not T, "yrange": S or O or W,
        "stick": S and "sticks" in (s.get("show") or []),
        "ph_show": S, "ph_mode": S, "ph_rows": S or ticks or phase_trend,
        "lib_show": S, "lib_draw": S,
        "st_stick": S, "st_alpha": S, "st_ticks": S or ticks, "st_diffh": S, "st_pie": S,
        "st_legend": S or T or (O and lab in ("auto", "legend")) or (W and lab == "legend"),
        "c_obs": S or focus, "c_calc": S or (calc and (focus or s.get("mp_calc", "red") == "red")), "c_diff": S,
        "c_bkg": S, "m_show": O or W, "m_calc": calc and not focus, "m_focus": O or W or F,
        "m_pal": ((O or W) and not focus) or F, "m_ticks": O or W or F,
        "m_norm": O or W or F, "m_step": W, "m_names": O or W, "m_order": O or W or F, "m_varname": F or T,
        "m_shade": F, "tr": T,
    }


def _sub(text, step=None):
    """A group heading inside a panel: small capitals over a line; step: a number in a circle in
    front, for a panel whose groups are steps done in turn (Search match)."""
    return html.Div(([html.Span(str(step), className="rp-step-no")] if step else []) + [text], className="rp-sub")


def _note(text, **kw):
    return html.Div(text, className="rp-note", **kw)


def _colour(id_, val):
    """A colour box (#hex or a name) and the browser's colour picker beside it, kept in step."""
    return dbc.InputGroup([dbc.Input(id=id_, value=val, debounce=True, size="sm"),
                           dcc.Input(id=id_ + "_pick", type="color", value=to_hex(val, "#000000"), debounce=0.4,
                                     className="rp-pick")], size="sm", className="rp-ig", style={"width": "150px"})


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
    """A step button (◀ ▶ |◀ ▶|): a chevron icon."""
    icon = {"◀": "chevron-left", "▶": "chevron-right", "|◀": "chevron-bar-left", "▶|": "chevron-bar-right"}[text]
    return dbc.Button(html.I(className="bi bi-" + icon), id=id_, title=tip, size="sm", color="secondary",
                      outline=True, className="rp-arrow")


def _section(children, **kw):
    """A side panel's body (its title and place come from PANELS)."""
    return html.Div(children=children, **kw)


# The side panels, in the rail's order: (key, title, Bootstrap icon, pinned to the bottom). The
# panel's div is panel_<key>, its rail button rail_<key>; RietApp.page() builds them all at start
# and tplot.panel (callbacks.js) shows one at a time.
PANELS = [("files", "Open / import", "folder2-open", False), ("display", "Display", "sliders", False),
          ("multi", "Multiple patterns", "water", False), ("peaks", "Peak search", "activity", False),
          ("search", "Search match", "search", False), ("phases", "Rietveld phases", "gem", False),
          ("trends", "Trends", "graph-up-arrow", False), ("save", "Save / Export", "floppy", False),
          ("rietveld", "Run Rietveld", "play-circle", True), ("style", "Style settings", "palette", True)]
PANEL_KEYS = [k for k, *_ in PANELS]
# the message elements the status area shows (newest first; each keeps its own latest message)
STATUS_SOURCES = ["status", "lib_status", "pk_status", "export_status", "write_status", "rr_status", "tr_status"]
STOP_ROUND_T = ("end after the round going on: the phases picked so far are kept (ticked, best first, with "
                "scores) as if Rounds had been that number; the wide-cell pass is skipped")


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


def ends_style(n):
    """The |◀ ▶| buttons (show_first, show_last: the ends of the pattern list): shown when the list
    has two or more patterns."""
    return {} if n > 1 else {"display": "none"}


VIEWS = [("single", "Single"), ("overlay", "Overlay"), ("waterfall", "Waterfall"), ("surface", "Surface"),
         ("trends", "Trends")]


def view_options(n):
    """The View buttons. With a single pattern Overlay, Waterfall and Surface are greyed out
    (there is nothing to compare)."""
    return [{"label": label, "value": v, "disabled": n == 1 and v in ("overlay", "waterfall", "surface")}
            for v, label in VIEWS]


MANUAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "docs",
                      "topasaid_plotter_manual.md")
def manual_text():
    """The user manual (docs/topasaid_plotter_manual.md in the skill), or a note if it is missing."""
    try:
        with open(MANUAL, encoding="utf-8") as f:
            return f.read()
    except OSError:
        return (f"The manual was not found ({os.path.normpath(MANUAL)}). It is part of the "
                "topas-inp-writer skill; reinstall the skill, or ask Claude about the TopasAId plotter.")
