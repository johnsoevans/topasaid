"""Side-panel building blocks and small helpers of topasaid_plotter.py's app (no app state here).

- Constants the sections share: CONTROLS (one panel control per DEFAULTS key), file types for
  the dialogs, styles (HEAD, GREY, SMALL, WIDE), ASSETS (the page's JavaScript and CSS).
- The file dialogs (ask_open_paths, ask_save_path): Tk in a child process.
- Widgets (_radio, _num, _text, _dropdown, _row, _dim, _section, _note, _colour, ...) and row
  helpers for the two lists with tick and scale boxes (short_key, read_row_boxes, _row_style).
- The user manual for the Help panel (manual_text; manual_sections: its parts by panel).
"""

import json
import os
import re
import sys
import threading
import time

import dash_bootstrap_components as dbc
from dash import dcc, html, no_update

from read_riet import FIT_EXT, fnum
from topasaid_plotter_figure import DEFAULTS, is_on, PRESETS, to_hex
from plot_library import lib_specs, PEAKS_SUFFIX, STICK_EXTS, USER_DEFAULTS


def nmf_on():
    """Whether the Multivariate panel (clusters and NMF) is shown: yes, unless "nmf": false is in the user
    defaults file (~/.topas_rplot_defaults.json) or one of its four modules is missing (then nothing of it
    exists in the app). TOPASAID_NMF=0 or 1 in the environment overrides the file (tests)."""
    import importlib.util
    if any(importlib.util.find_spec(m) is None for m in
           ("topasaid_plotter_nmf", "topasaid_plotter_clusters", "nmf_patterns", "cluster_patterns")):
        return False
    env = os.environ.get("TOPASAID_NMF", "").strip()
    if env in ("0", "1"):
        return env == "1"
    try:
        with open(USER_DEFAULTS, encoding="utf-8") as fh:
            return json.load(fh).get("nmf") is not False
    except (OSError, ValueError, AttributeError):
        return True


NMF_ON = nmf_on()


PHASE_SHOW = ("ticks", "sticks")                   # 'show' values set in the Rietveld phases section
ASK_ABOVE = 1000                                   # opening more patterns than this asks first (navigate)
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
              *([("Ordered file lists", "*.list")] if NMF_ON else []),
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
# hover texts: shown only after the mouse rests on a control for a second, and never on a click
# (Bootstrap's default trigger "hover focus" also opens one when a click focuses the button)
TIP_DELAY = {"show": 1000, "hide": 0}
RAIL_DELAY = {"show": 300, "hide": 0}          # the rail's icons: their names, wanted at once
TIP_TRIGGER = "hover"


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
    """A text box, w wide; it fires on Enter or on leaving it unless debounce says otherwise."""
    return dbc.Input(id=id_, value=val, debounce=kw.pop("debounce", True), size="sm", style={"width": w}, **kw)


def _dropdown(id_, val, options):
    """A drop-down list that always has a value."""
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
    return dbc.Tooltip(text, target=target, placement="right", delay=TIP_DELAY, trigger=TIP_TRIGGER,
                       className="rp-tip")


def _bar(*children, cls="", **kw):
    """Controls side by side on one line, wrapping when the panel is too narrow."""
    return html.Div(list(children), className=("rp-bar " + cls).strip(), **kw)


def _dim(key, *children):
    """A wrapper the view greys out (dim_state) when its controls do nothing there; they stay
    clickable and keep their values. key 'name:n' shares the rule of 'name' (active_in)."""
    return html.Div(id={"type": "dim", "key": key}, children=list(children))


NUMERIC_BY = ("rwp", "gof", "nmf_rp")      # the values of mp_colour_by that are numbers: a range and a colour bar


def active_in(s, view):
    """{rule: whether those controls change the plot} for settings s and the view drawn (single
    when overlay / waterfall / surface / trends has fewer than two patterns)."""
    S, O, W, F, T = (view == v for v in ("single", "overlay", "waterfall", "surface", "trends"))
    mt = s.get("mp_ticks", "auto")
    ticks = (O or W or F) and mt != "off" and (mt != "auto" or W)
    lab = s.get("mp_labels", "auto")
    calc = (O or W) and s.get("mp_show") == "calc"
    focus = (O or W) and is_on(s.get("mp_focus"))         # "grey all but shown and selected": sets the colours
    by = s.get("mp_colour_by") or "auto"
    shaded = s.get("mp_shade") == "on" and not is_on(s.get("mp_focus"))      # surface: the rows show Colour by
    number = by in NUMERIC_BY and (O or W or F and shaded)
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
        "m_by": O or W or F, "m_worst": number, "m_range": number and not is_on(s.get("mp_worst")),
        "m_pal": ((O or W) and not focus and by == "auto") or number or (F and not (shaded and by != "auto")), "m_ticks": O or W or F,
        "mn": not T, "m_norm": O or W or F, "m_step": W, "m_names": O or W, "m_order": O or W or F, "m_varname": F or T,
        "m_shade": F, "tr": T,
    }


def _sub(text, step=None):
    """A group heading inside a panel: small capitals over a line; step: a number in a circle in
    front, for a panel whose groups are steps done in turn (Search match)."""
    return html.Div(([html.Span(str(step), className="rp-step-no")] if step else []) + [text], className="rp-sub")


def _fold(key, text, children):
    """A group heading that opens and closes its controls: the browser's own <details>, so no
    server call. fold_<key>: closed each time the page opens;
    folddot_<key>: a dot, shown when a setting inside is not the preset's or default (tplot.fold_dots)."""
    return html.Details(id="fold_" + key, className="rp-fold", open=False, children=[
        html.Summary([text, html.Span("●", id="folddot_" + key, className="rp-dot", style={"display": "none"},
                                      title="A setting in here differs from the preset or the default.")],
                     className="rp-sub"),
        *children])


# Display and style' pull-down groups: the settings in each
FOLDS = {"text": ("font_family", "font_pt", "tick_pt", "legend_pt", "label_font", "label_pt"),
         "lines": ("line_pt", "marker_pt", "stick_pt", "fill_alpha", "frame_pt"),
         "hkl": ("tick_layout", "tick_h", "tickline_pt", "diff_h"),
         "legend": ("legend_pos", "legend_len_pt", "legend_line_pt", "pie_pos", "pie_size"),
         "colours": COLOUR_KEYS}


def _note(text, **kw):
    """A small grey note."""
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


# The side panels, in the rail's order: (key, title, Bootstrap icon (rp-…: plotter.css's), pinned to the bottom). The
# panel's div is panel_<key>, its rail button rail_<key>; RietApp.page() builds them all at start
# and tplot.panel (callbacks.js) shows one at a time.
PANELS = [("files", "Open / import", "folder2-open", False), ("display", "Display and style", "sliders", False),
          ("manip", "Manipulate pattern", "plus-slash-minus", False),
          ("multi", "Multiple patterns", "rp-multi", False), ("peaks", "Peak search and labels", "rp-peaks", False),
          ("search", "Search Match and Entries", "rp-search", False),
          ("trends", "Trends", "graph-up-arrow", False), ("save", "Save / Export", "floppy", False),
          ("rietveld", "Rietveld set up", "play-circle", True), ("settings", "Settings", "gear", True)]
# each panel title's hover text
PANEL_TIPS = {
    "files": "Open fits (.riet, .inp) or files to fill the Model list in the top bar.",
    "display": "Plot and style settings",
    "manip": "Shift, scale, normalise or align patterns, and remove backgrounds.",
    "multi": "Select patterns and colours in multiple pattern plots.",
    "peaks": "Find or import peaks, and add labels.",
    "search": "Find phases in a pattern.",
    "trends": "Plot refined values from Rietveld fits or a results.txt file.",
    "save": "Save plots, manipulated patterns or a session.",
    "rietveld": "Create a Rietveld fit with TopasAId.",
    "settings": "Save the settings, for this file or as your defaults, and download a search-match database.",
}
# the line of text under each panel title
PANEL_TEXT = {
    "files": "Open files, folders and sessions",
    "display": "Change plot views",
    "manip": "Change patterns",
    "multi": "Options for multiple pattern views",
    "peaks": "Read or find peaks and label",
    "search": "Identify and view phases",
    "trends": "Plot trends in refined parameters; click to jump to that model",
    "save": "Save plots, patterns and sessions",
    "rietveld": "Create Rietveld INP files for refinement from search-match results",
    "settings": "Save settings and download databases",
}
if NMF_ON:                                          # after Trends (topasaid_plotter_nmf.py)
    PANELS.insert(PANELS.index(next(p for p in PANELS if p[0] == "trends")) + 1,
                  ("nmf", "Multivariate analysis", "diagram-3", False))
    PANEL_TIPS["nmf"] = "Sort patterns into clusters of similar ones, or split them into components (NMF)."
    PANEL_TEXT["nmf"] = "Find groups or components in a series of patterns"
PANEL_KEYS = [k for k, *_ in PANELS]
# the message elements the status area shows (newest first; each keeps its own latest message)
STATUS_SOURCES = ["status", "lib_status", "pk_status", "export_status", "write_status", "rr_status", "tr_status",
                  "mn_status", "db_status", "lb_status"]
if NMF_ON:
    STATUS_SOURCES.append("nmf_status")
STOP_ROUND_T = ("Stop at the end of the round now running. The phases picked so far are kept. The wide-cell pass is"
                " skipped.")


def _checked(v):
    """A saved on/off setting as a Checklist value."""
    return v if isinstance(v, list) else (["on"] if v else [])


def _row_style(current):
    """The style of a list row; current: the highlighted one."""
    return dict({"display": "flex", "alignItems": "center", "gap": "4px", "padding": "1px 2px"},
                **(CURRENT_STYLE if current else {}))


def _fac_style(on):
    """The style of a row's scale box, shown only while the row is ticked."""
    return {"width": "52px", "display": "inline-block" if on else "none"}


def _swatch(colour):
    """A list row's colour square (an empty outline when the row is not drawn)."""
    return {"display": "inline-block", "width": "18px", "height": "8px", "margin": "0 3px", "borderRadius": "2px",
            "cursor": "pointer", "background": colour or "transparent",
            "border": "none" if colour else "1px solid #bbb"}


DEL_TIP = ("Remove from this list. When this row is selected, every selected row is removed.")


def list_row(kind, key, label, on, current, colour=None, scale=1.0, extra=(), title=None, row_id=False,
             sw_title="Colour: click to pick one (for every selected row).",
             fac_title="Scale factor (1 = as measured).", fac=True, delete=True):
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
    off = lambda v: n == 1 and v in ("overlay", "waterfall", "surface")       # noqa: E731
    # each name is a link (viewtabs.js): a plain click switches the view; the browser's right-click menu,
    # Ctrl-click or the middle button opens it in a new tab (Page.view_tab_routes)
    return [{"label": label if off(v) else html.A(label, href="_tplot/view/" + v, tabIndex=-1, draggable="false",
                                                  className="rp-tab-link"),
             "value": v, "disabled": off(v)} for v, label in VIEWS]


MANUAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "docs",
                      "topasaid_plotter_manual.md")
MANUAL_NMF = os.path.join(os.path.dirname(MANUAL), "topasaid_plotter_multivariate.md")


def manual_text():
    """The user manual (docs/topasaid_plotter_manual.md in the skill), or a note if it is missing.
    With the Multivariate panel on (nmf_on), its own manual (MANUAL_NMF) follows as the last section."""
    try:
        with open(MANUAL, encoding="utf-8") as f:
            text = f.read()
    except OSError:
        return (f"The manual was not found ({os.path.normpath(MANUAL)}). It is part of the "
                "topas-inp-writer skill; reinstall the skill, or ask Claude about the TopasAId plotter.")
    if NMF_ON and os.path.isfile(MANUAL_NMF):
        with open(MANUAL_NMF, encoding="utf-8") as f:
            text = text.rstrip() + "\n\n" + f.read()
    return text


_PANEL_MARK = re.compile(r"^<!-- panel: (\w+) -->[ \t]*$", re.M)


def manual_sections():
    """The manual in parts, [(panel key or None, markdown)]: split at each '<!-- panel: KEY -->'
    line (a comment, so the file reads the same anywhere), the part from it on being that panel's
    section; the part before the first is the general one (None). The Help pane gives each part
    the id man_<key>, and opening Help scrolls to the part of the panel showing (tplot.help)."""
    text = manual_text()
    marks = list(_PANEL_MARK.finditer(text))
    if not marks:
        return [(None, text)]
    parts = [(None, text[:marks[0].start()])]
    for m, nxt in zip(marks, marks[1:] + [None]):
        parts.append((m.group(1), text[m.end():nxt.start() if nxt else len(text)]))
    return parts
