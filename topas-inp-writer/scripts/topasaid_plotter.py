#!/usr/bin/env python
"""The TopasAId plotter: TOPAS Rietveld, Pawley and Le Bail fits, powder patterns and search-match
in the browser (Dash + Plotly), and figures to files.

Give a .riet file (written by the Rietveld_Plot_ macros of topasaid_macros.inc), the .inp that
writes them, a plain .xy/.xye/.raw pattern, a folder of these, or several .riet/pattern files.

    python topasaid_plotter.py fit.riet                     # live app in the browser
    python topasaid_plotter.py fit.inp                      # the same, via the .inp
    python topasaid_plotter.py best.riet a.riet b.riet      # the Model list, in this order; best shown
    python topasaid_plotter.py                              # empty app: Open / import in it
    python topasaid_plotter.py fit.riet --export fig.pdf    # a figure, with the saved settings
    python topasaid_plotter.py fit.riet --html fig.html     # static interactive HTML
    python topasaid_plotter.py fit.riet --list              # what was found
    python topasaid_plotter.py fit.inp --lib cod_1010942    # + PXRD library entries as sticks
    python topasaid_plotter.py data.raw --set view=surface  # a multi-range .raw as a 2D map
    python topasaid_plotter.py riet_files --rescan --set view=waterfall   # fits join as written
    python topasaid_plotter.py --trends results.txt         # trends of a results file, row by row

Settings are saved to <stem>_rplot.json beside the file opened (~/.topas_rplot_defaults.json
holds your own defaults); --set KEY=VALUE overrides them (the keys: DEFAULTS in
topasaid_plotter_figure.py). Needs Python 3.11+ (3.10 with tomli), numpy, scipy, plotly and
dash; Pillow and matplotlib are optional.
Manual: docs/topasaid_plotter_manual.md (also Help in the app). Claude's guide:
references/34-rietveld-plotting.md; the modules: references/scripts.md.
"""
import argparse
import functools
import os
import re
import socket
import sys
import threading
import time
import webbrowser

try:
    import plotly  # noqa: F401
    from dash import ALL, ClientsideFunction, ctx, Dash, dcc, html, Input, no_update, Output, State
    from dash.exceptions import PreventUpdate
except ImportError as _e:
    raise SystemExit(f"topasaid_plotter.py needs plotly and dash ({_e.name} is missing): "
                     "python -m pip install plotly dash")

from read_riet import FIT_EXT, fnum
from topasaid_plotter_figure import (axis_to_y, build_figure, cell_text, colors_text, DEFAULTS,
                                     export_settings, FigureBuilder, file_title, fmt_esd, is_on, lib_colors,
                                     MP_SOFT_CAP,
                                     MultiFigureBuilder, name_number, parse_colors, phase_color_map, PRESETS,
                                     setting, with_title)
from topasaid_plotter_export import export_figure, find_browser
from topasaid_plotter_trends import build_trends_figure, register_trends, results_path, source_of, trends_section
from plot_library import lib_dir_of, LIB_ENV, lib_specs, load_lib_file, PEAKS_SUFFIX, STICK_EXTS
from topasaid_plotter_data import (choose_input, Dataset, extend_models, find_models, folder_files,
                                   load_settings, model_entries, parse_set)
from topasaid_plotter_ui import (_arrow, _checked, _colour, _dim, _dropdown, _note, _num, _radio, _row,
                                 _section, _sub, _swatch, _text, active_in, ask_open_paths, ASSETS,
                                 COLOUR_KEYS, colour_pair, CONTROLS, DIM_HINT, FONTS, GREY, HEAD, HELP_STYLE,
                                 HELP_STYLE_HIDDEN, IDLE_EXIT_MIN, IDLE_POLL_S, list_row, LIST_BOX, load_status,
                                 manual_text, MULTI_VIEWS, NARROW, pattern_box_style, PHASE_SHOW, read_row_boxes,
                                 RESCAN_S, RESCAN_SETTLE_S, short_key, show_box_style, SMALL, step, STYLE_KEYS,
                                 theme_class,
                                 view_box_style)
from topasaid_plotter_multi import MultiPatterns
from topasaid_plotter_searchmatch import SearchMatch
from topasaid_plotter_save import SaveExport
# not used here: imported so tests can keep calling them as topasaid_plotter.<name>
from read_riet import find_outputs, Pattern, riet_header  # noqa: F401
from plot_library import (_composition, conditions_text, lib_catalog, lib_current, LIB_MIN_FRAC, lib_shown,
                          search_library)  # noqa: F401
from topasaid_plotter_data import DATA_EXTS, MAX_MODELS, riet_files, save_settings  # noqa: F401


class RietApp(MultiPatterns, SearchMatch, SaveExport):
    """The live plot: a sidebar of controls and the figure, for one Dataset (which a Model
    switch or an Open replaces in place). The mixins hold the Multiple patterns, Search match /
    Peak search / Run Rietveld and Save / export sections; this class the rest. Callbacks run
    one at a time (self.lock), except those that wait for a file dialog or a PDF render."""

    def __init__(self, ds, st, folder=None, rescan=False, files=None):
        """folder: (path, recursive) opened at start as Open folder… does (the command line's folder;
        ds is its first file, or no file when it has none yet); rescan: auto-rescan on change ticked
        at start; files: several files from the command line, the Model list in that order (ds is
        the first), as Open… with several."""
        self.ds, self.st = ds, st
        # files opened together (Open… with several, Open folder…, a folder path); None = the
        # folder of the file shown. folder: (path, recursive) of the last Open folder, rescanned on
        # Refresh and by Rescan folder (its top level). gone: files deleted from the list (normcase
        # paths), never listed again by a rescan. cleared: Clear all patterns, no list until the next open.
        # waiting: Open folder found nothing there yet; the first files a rescan finds become the list
        self.picked = {"models": None, "folder": None, "cleared": False, "gone": set(), "waiting": False}
        self.rescan_t = 0.0                         # when Rescan folder last looked (RESCAN_S apart)
        self.tr_seen = None                         # trends: (results file, mtime, size) last drawn
        # where the Open… / Open folder… dialogs (and Plot trends' Browse…) start: the last folder
        # picked or opened, kept when Clear all patterns closes the file
        self.last_dir = ds.home if ds.source else None
        # the command line's start: the boxes ticked in Open / import, and a note for the status line
        self.start = {"rescan": bool(rescan), "sub": bool(folder and folder[1]), "note": None}
        if folder:
            self.start_folder(*folder)
        elif files:
            models = model_entries(files)
            self.picked["models"] = models or None
            self.start["note"] = f"{len(models)} files opened together (◀ ▶ under Model)" if models else None
        # ticks, scale factors and picked colours of the library entries, by entry; the rows are
        # rebuilt from this
        self.lib_mem = {"on": set(st.get("lib_on") or []), "scale": dict(st.get("lib_scale") or {}),
                        "color": dict(st.get("lib_color") or {})}
        self.lib_keys = {}                          # component key -> entry (ids or paths as given)
        self.ph_keys = {}                           # component key -> refined phase name (phase rows)
        self.lib_scores = {}                        # entry -> (score text, hover text) from Score
        self.lib_alts = set()                       # look-alikes (slot alternatives) from Score
        self.job = None                             # the scoring thread and its progress
        # Multiple patterns: item key ('<file>|<pattern number>') -> unticked, scale; hidden = deleted
        # patterns of a file that stays listed; seen = keys met before (new ones are ticked up to
        # MP_SOFT_CAP); the other files' patterns are loaded once into mp_cache (reloaded on change)
        # color: item key -> colour picked in the list (overlay, waterfall, surface shading); selected:
        # the rows selected in the list (rows.js), drawn in surface as dashed boxes (screen only)
        self.multi = {"off": set(), "hidden": set(), "scale": {}, "seen": set(), "color": {}}
        self.mp_selected = set()
        self.mp_keys, self.mp_cache, self.mp_errors = {}, {}, []
        # surface view: the pattern of each row drawn, the map's y axis, and the ticks as they were
        # before a box zoom picked rows (restored when the zoom is undone)
        self.surface = {"rows": [], "y": [], "axis": "yaxis", "before": None}
        self.exports = {}                           # export jobs the page renders (export_routes)
        if not st.get("colors"):
            st["colors"] = colors_text(phase_color_map(ds, st))
        self.app = app = Dash(__name__, title="TopasAId plotter", assets_folder=ASSETS)
        # Dash runs callbacks in parallel threads and they share this object's state and the
        # Dataset: every callback holds self.lock, except those registered with locked=False
        # (the ones that wait on a file dialog, which would freeze the rest while it is open).
        self.lock = threading.RLock()
        register = app.callback

        def callback(*args, locked=True, **kw):
            deco = register(*args, **kw)
            if not locked:
                return deco

            def wrap(f):
                @functools.wraps(f)
                def run(*a, **k):
                    with self.lock:
                        return f(*a, **k)
                return deco(run)
            return wrap
        app.callback = callback
        app.layout = html.Div(id="app_root", className=theme_class(st), style={"display": "flex"}, children=[
            self.sidebar(),
            html.Div(style={"padding": "10px", "overflow": "auto", "flex": "1"}, children=[
                html.Div(id="cursor_readout", style={"minHeight": "16px", "whiteSpace": "nowrap", **GREY,
                                                     "fontFamily": "Arial, Helvetica, sans-serif"},
                         title="the point under the mouse in 2θ, d and Q; click two points to measure "
                               "between them (a third click starts again). Overlay and waterfall: Shift-click a pattern "
                               "to show it, Ctrl-click to select it in the list. Surface: click a row to show it, "
                               "Shift-click / Ctrl-click to select more. Right-click a pattern to untick it. The wheel pans x "
                               "(away: to the left) and Shift + wheel zooms x (away: narrower)"),
                dcc.Store(id="cursor_info"),
                dcc.Store(id="drag_hook"),
                dcc.Store(id="mp_click"),
                dcc.Store(id="tick_range"),
                dcc.Store(id="row_pick"),
                dcc.Store(id="row_delete"),
                dcc.Store(id="colour_range"),
                dcc.Store(id="mp_selection"),
                dcc.Store(id="dim_state"),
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
        self.multi_callbacks()
        self.library_callbacks()
        self.peaks_callbacks()
        self.scoring_callbacks()
        self.save_callbacks()
        self.rietveld_callbacks()
        self.help_callbacks()
        self.export_routes()
        register_trends(self, ask_open_paths)

    def run(self, port, open_browser, idle_exit=IDLE_EXIT_MIN, url_file=None):
        url = f"http://127.0.0.1:{port}/"
        if url_file:                                # for a caller that started us in the background
            with open(url_file, "w", encoding="utf-8") as f:
                f.write(url + "\n")
        stop = (f"; stops {idle_exit:g} min after its last browser tab closes" if idle_exit > 0 else "")
        print(f"TopasAId plotter for {self.ds.source or 'no file (Open / import in the app)'}\n  {url}   "
              f"(Ctrl+C to stop{stop})", flush=True)
        if idle_exit > 0:
            self.watch_idle(idle_exit)
        if open_browser:
            threading.Timer(1.0, lambda: open_in_browser(url)).start()
        self.app.run(host="127.0.0.1", port=port, debug=False)

    def watch_idle(self, minutes):
        """Stop the server when no browser tab has been in touch for `minutes` (an open tab calls
        every 2 s, a hidden one at least once a minute), or none has connected within
        max(minutes, 10) of starting. A gap in the watch loop itself (the computer slept) counts
        as contact, so a plot left open overnight is still there."""
        seen = {"t": None}

        @self.app.server.before_request
        def _contact():
            from flask import request
            if request.path.startswith("/_dash-update-component"):
                seen["t"] = time.monotonic()

        def loop():
            start = prev = time.monotonic()
            while True:
                time.sleep(IDLE_POLL_S)
                now = time.monotonic()
                if now - prev > 6 * IDLE_POLL_S:          # slept or suspended: start counting again
                    start = now
                    if seen["t"] is not None:
                        seen["t"] = now
                prev = now
                last = seen["t"]
                idle = (now - last) if last is not None else (now - start)
                limit = minutes * 60 if last is not None else max(minutes, 10) * 60
                if idle > limit:
                    print(f"No browser tab for {idle / 60:.0f} min: the plotter stops "
                          f"(run with --idle-exit 0 to keep it running).", flush=True)
                    os._exit(0)

        threading.Thread(target=loop, daemon=True, name="idle-exit").start()

    def start_folder(self, folder, rec):
        """The command line's folder: its files are the Model list (ds shows the first), as after
        Open folder…; with none yet it is watched (waiting), as an empty folder opened in the app."""
        folder = os.path.abspath(folder)
        models = model_entries(folder_files(folder, rec))
        self.picked.update(models=models or None, folder=(folder, rec), waiting=not models)
        self.last_dir = folder
        watch = ("auto-rescan on change adds new files as they appear" if self.start["rescan"]
                 else "Rescan folder (or auto-rescan on change) adds new files")
        self.start["note"] = (f"{len(models)} files in {folder}; {watch}" if models
                              else f"No {FIT_EXT} or pattern files in {folder} yet: {watch}")

    # ---- state shared by the callbacks ----------------------------------------------------------
    def models_now(self):
        """(the Model list, whether it is the files opened together)."""
        ds, picked = self.ds, self.picked
        if picked["cleared"]:
            return [], False
        own = os.path.normcase(os.path.abspath(ds.model_file)) if ds.model_file else None
        if picked["models"] and own in [os.path.normcase(m["path"]) for m in picked["models"]]:
            return picked["models"], True
        return (find_models(ds.riet) if ds.riet else []), False

    def open_home(self):
        """Where the open dialogs start: the last folder opened from, else the file shown's folder
        (else the working folder)."""
        return self.last_dir if self.last_dir and os.path.isdir(self.last_dir) else self.ds.home

    def remember_dir(self, path):
        """Note where an open came from (a folder, or a file's folder) for the next dialog."""
        path = os.path.abspath(path)
        d = path if os.path.isdir(path) else os.path.dirname(path)
        if os.path.isdir(d):
            self.last_dir = d

    def take_new(self, new):
        """New files a rescan found join the Model list; when Open folder found the folder empty
        (waiting) they become the list, and the first is returned to be shown (else None)."""
        picked = self.picked
        if picked["waiting"]:                       # a new list: the old one's ticks etc. go
            picked.update(models=model_entries(new), cleared=False, waiting=False, gone=set())
            self.mp_reset()
            return picked["models"][0]["path"] if picked["models"] else None
        picked["models"] = extend_models(self.models_now()[0], new)
        return None

    def model_note(self):
        models, mine = self.models_now()
        folder = self.picked["folder"]
        kept = "; ←/→ keys step. Zoom, phase choices and PXRD library entries are kept."
        if mine:
            where = (f" in {folder[0]}" + (" and its subfolders" if folder[1] else "")
                     if folder else " opened together")
            return f"{len(models)} files{where}{kept}"
        return f"The {FIT_EXT} files in this folder{kept}"

    def model_state(self):
        """Model drop-down options, value, visibility and note for the file shown."""
        models, _ = self.models_now()
        own = os.path.normcase(os.path.abspath(self.ds.model_file or ""))
        val = next((m["path"] for m in models if os.path.normcase(m["path"]) == own), None)
        return ([{"label": m["label"], "value": m["path"]} for m in models], val,
                {"display": "block" if len(models) > 1 else "none"}, self.model_note())

    def lib_key(self, spec):
        """The component key of a library-list row (lib_tick, lib_fac, lib_row)."""
        return short_key(spec, self.lib_keys)

    def lib_sel(self, ticks, facs, changed=()):
        """The tick and scale boxes ([{'id', 'value'}] from a wildcard Input/State) -> lib_on, lib_scale.
        lib_mem['on'] is the record of the ticked entries (read_row_boxes)."""
        mem = self.lib_mem
        read_row_boxes(ticks, facs, changed, self.lib_keys, mem["scale"], mem["on"].add, mem["on"].discard)
        return sorted(mem["on"]), dict(mem["scale"])

    def gather(self, vals, zoom, ticks=None, facs=None, changed=(), show_ph=None):
        """Control values -> settings; a cleared box falls back to the starting value,
        except for keys whose default is blank (ranges, magnify, title, ...). changed: the
        tick boxes that triggered the callback (lib_sel). show_ph: the Rietveld phases section's
        hkl ticks / sticks boxes, part of the 'show' setting."""
        s = dict(zip(CONTROLS, vals), zoom=zoom)
        s["show"] = [v for v in (s.get("show") or []) if v not in PHASE_SHOW] + list(show_ph or [])
        s["lib_on"], s["lib_scale"] = self.lib_sel(ticks, facs, changed)
        s["lib_color"] = dict(self.lib_mem["color"])
        for k, v in s.items():
            if v in (None, "") and DEFAULTS.get(k) not in (None, ""):
                s[k] = self.st.get(k, DEFAULTS[k])
        return s

    def figure(self, s, thin=True, show_sel=True):
        """(figure, {item key: colour}, note) for settings s: overlay / waterfall of the ticked
        patterns when view asks for it and there are two or more, else the single plot.
        thin=False: every point (a file the server writes: PDF, HTML). show_sel: the surface's
        dashed boxes round the rows selected in the list (screen only, never exported)."""
        if thin:
            self.wf = None                      # waterfall steps for the middle-button drag (cursor_info)
            self.mp_trace_keys = {}             # overlay / waterfall: trace -> pattern key (click to pick)
            self.eff_view = "single"            # the view drawn (dim_state, cursor_info)
        if s.get("view") == "trends":             # a grid of values: the .riet files or a results file
            cur = self.mp_current(s.get("pattern"))
            listed = self.mp_items(load=True)       # none (nothing open): from a results file
            items = [{"pat": it["pat"], "label": it["label"], "current": it["key"] == cur, "path": it["path"]}
                     for it in listed if it["key"] not in self.multi["off"] and it["pat"] is not None]
            fig, note = build_trends_figure(items, s, self.ds, thin, n_listed=len(listed))
            if thin:
                self.eff_view = "trends"
            return fig, {}, note
        if s.get("view") in MULTI_VIEWS:
            items = self.mp_items(load=True)
            if len(items) > 1:
                cur = self.mp_current(s.get("pattern"))
                on = [it for it in items if it["key"] not in self.multi["off"] and it["pat"] is not None]
                var = s.get("mp_var", "order")
                drawn = [{"pat": it["pat"], "label": it["label"], "current": it["key"] == cur,
                          "scale": self.multi["scale"].get(it["key"], 1.0), "key": it["key"],
                          "color": self.multi["color"].get(it["key"]),
                          "selected": thin and show_sel and it["key"] in self.mp_selected,
                          "v": name_number(it["path"], var) if var != "order" else None} for it in on]
                mb = MultiFigureBuilder(drawn, s, thin)
                fig = mb.build()
                if thin:
                    self.wf = mb.wf_info
                    self.eff_view = s.get("view")
                    if s.get("view") in ("overlay", "waterfall"):
                        self.mp_trace_keys = dict(mb.trace_keys)
                drawn_keys = [it["key"] for it in mb.items]          # in the order drawn
                if s.get("view") == "surface" and thin:     # the screen's map: row i -> pattern
                    self.surface["rows"] = drawn_keys
                    self.surface["y"] = list(map(float, mb.row_y))
                    self.surface["axis"] = "yaxis2" if mb.n_lanes else "yaxis"
                cols = dict(zip(drawn_keys, mb.colors))
                note = f"{len(on)} of {len(items)} patterns ticked"
                if len(on) > MP_SOFT_CAP:
                    note += f": more than {MP_SOFT_CAP} may be slow"
                if mb.var_missing:
                    note += "; some file names have no number, so list order is used"
                if self.mp_errors:
                    note += "; could not read " + "; ".join(self.mp_errors)
                return fig, cols, note
        n = len(self.mp_items()) if self.mp_files() or len(self.ds.patterns) > 1 else 0
        note = (f"{n} patterns; choose overlay, waterfall or surface under View (top)" if n > 1
                else "One pattern: open several files or a folder to compare them")
        return build_figure(self.ds, self.picked_obs(s, self.mp_current(s.get("pattern"))), thin), {}, note

    def picked_obs(self, s, key):
        """Single view: settings s with the observed colour picked for this pattern in the pattern
        list (item key), if one was; else s (Style's Observed colour). Ycalc keeps its own colour."""
        c = self.multi["color"].get(key)
        return dict(s, obs_color=c) if c else s

    # ---- sidebar --------------------------------------------------------------------------------
    def sidebar(self):
        return html.Div(style={"width": "330px", "minWidth": "330px", "padding": "10px", "overflowY": "auto",
                               "height": "96vh", "fontFamily": "Segoe UI, Arial", "fontSize": "13px",
                               "borderRight": "1px solid var(--rp-line, #ddd)"},
                        children=self.top() + [self.open_section(), self.display_section(),
                                               self.multi_section(),
                                               self.phases_section(), self.library_section(),
                                               self.peaks_section(), trends_section(self.st),
                                               self.style_section(), self.save_section(),
                                               self.rietveld_section(), self.help_section()])

    def top(self):
        """File name and status line, Model list, Pattern."""
        ds, st = self.ds, self.st
        pat_opts = self.pattern_options()
        model_opts, model_val, model_style, note = self.model_state()
        return [
            html.Div([html.B("TopasAId plotter", style={"fontSize": "16px"}),
                      html.Div(ds.label, id="ds_label", style={"color": "var(--rp-grey, #666)"}),
                      html.Div(id="status", style={"margin": "2px 0 4px", **GREY})]),
            html.Div(id="model_box", style=model_style, children=[
                html.Span("Model", style=HEAD),
                html.Div([_arrow("model_prev", "◀", "previous model (←)"),
                          html.Div(dcc.Dropdown(id="model", options=model_opts, value=model_val, clearable=False,
                                                optionHeight=40, style=SMALL), style={"flex": "1"}),
                          _arrow("model_next", "▶", "next model (→)")],
                         style={"display": "flex", "gap": "4px", "alignItems": "center"}),
                html.Div(id="model_note", children=note, style=GREY)]),
            html.Div(id="pattern_box", style=pattern_box_style(len(pat_opts)), children=[
                html.Span("Pattern", style=HEAD),
                html.Div([_arrow("pattern_prev", "◀", "previous pattern (← when only one model is open)"),
                          html.Div(dcc.Dropdown(id="pattern", options=pat_opts,
                                                value=min(st["pattern"], len(pat_opts) - 1), clearable=False),
                                   style={"flex": "1"}),
                          _arrow("pattern_next", "▶", "next pattern (→ when only one model is open)")],
                         style={"display": "flex", "gap": "4px", "alignItems": "center"})]),
            # single view, two or more patterns: jump to the ends of the pattern list (show_box_style)
            html.Div(id="show_box", style=show_box_style(st.get("view"), len(self.mp_items())), children=[
                html.Button("Show first", id="show_first", style={"flex": "1"},
                            title="show the first pattern of the list (Multiple pattern options)"),
                html.Button("Show last", id="show_last", style={"flex": "1"},
                            title="show the last pattern of the list")]),
            # on a line of their own, not in the View row: that row is hidden with only one pattern
            html.Div([html.Button("Clear this pattern", id="model_clear_one", style={"flex": "1"},
                                  title="remove the pattern shown from the Model and pattern lists (the file is "
                                        "not changed); the next one is shown"),
                      html.Button("Clear all patterns", id="model_clear", style={"flex": "1"},
                                  title="empty the Model list and the plot (the files are not changed); "
                                        "the next Open fills them again")],
                     style={"display": "flex", "gap": "4px", "marginTop": "4px"}),
            html.Div(id="view_box", style=view_box_style(len(self.mp_items())),
                     title="single: the pattern Model / Pattern show, with its phases; overlay / waterfall: "
                           "the ticked patterns of Multiple pattern options, the one shown above drawn thicker; "
                           "surface: the ticked patterns as a 2D map (x across, one row each, intensity as "
                           "colour), the one shown above outlined; trends: a grid of refined values (wt%, cell, "
                           "Rwp, ...) of the ticked fits or a results file (with nothing open: a results "
                           "file), set up under Plot trends",
                     children=[html.Span("View", style=HEAD),
                               _radio("view", [("single", "single"), ("overlay", "overlay"),
                                               ("waterfall", "waterfall"), ("surface", "surface"),
                                               ("trends", "trends")],
                                      st.get("view") or "single")]),
        ]

    def open_section(self):
        inline = {"display": "inline-block"}
        # open at launch when no file was given (nothing to plot yet), else closed
        return _section("Open / import", style={"marginTop": "6px"}, open=not self.ds.source, children=[
            html.Div([html.Button("Open…", id="open_btn", style={"marginRight": "6px"},
                                  title="a refinement (.inp or " + FIT_EXT + "), pattern or stick file; "
                                        "Ctrl/Shift-click to pick several " + FIT_EXT + " or stick files"),
                      dcc.Input(id="open_path", placeholder="or paste a file or folder path, Enter",
                                debounce=True, style={"width": "210px", **SMALL})], style={"marginTop": "6px"}),
            html.Div([html.Button("Open folder…", id="open_dir", style={"marginRight": "6px"},
                                  title="list every " + FIT_EXT + " file in a folder under Model (no " + FIT_EXT + " files there: its .xy, .xye and .raw patterns)"),
                      dcc.Checklist(id="open_sub", value=["on"] if self.start["sub"] else [], style=inline,
                                    options=[{"label": " include subfolders", "value": "on"}])],
                     style={"marginTop": "4px"}),
            html.Div(dcc.Checklist(id="open_add", value=[],
                                   options=[{"label": " add to the Model list (don't replace it)", "value": "on"}]),
                     title="ticked: Open, Open folder and a pasted path add their files to the Model list "
                           "already there, so fits from different folders can be stepped through and "
                           "compared together; unticked: they replace it",
                     style={"marginTop": "4px"}),
            html.Div([html.Button("Refresh", id="refresh", style={"marginRight": "6px"}),
                      dcc.Checklist(id="watch", options=[{"label": " auto-reload on change", "value": "on"}],
                                    value=["on"], style=inline)], style={"marginTop": "4px"}),
            html.Div([html.Button("Rescan folder", id="rescan_btn", style={"marginRight": "6px"},
                                  title=f"after Open folder…: add the new {FIT_EXT} (or pattern) files in that folder "
                                        "(its top level only) to the end of the Model list; the file shown stays. "
                                        "Patterns you deleted are not listed again"),
                      dcc.Checklist(id="rescan", value=["on"] if self.start["rescan"] else [], style=inline,
                                    options=[{"label": " auto-rescan on change", "value": "on"}])],
                     title=f"auto-rescan: every {RESCAN_S:g} s, as Rescan folder, a file joining once TOPAS has "
                           f"finished writing it (unchanged for {RESCAN_SETTLE_S:g} s), e.g. during a sequential "
                           "refinement",
                     style={"marginTop": "4px"}),
        ])

    def display_section(self):
        st = self.st
        show = [("calc", "calc"), ("diff", "diff"), ("bkg", "bkg"),    # hkl ticks, sticks: Rietveld phases
                ("legend", "legend"), ("legend_ocd", "ob/ca/di in legend"), ("pie", "pie"), ("stats", "Rwp"),
                ("subs", "formula subscripts"), ("cumchi2", "cumulative χ²")]
        pair = lambda a, b, step: html.Div([_num(a, st[a], step, NARROW), html.Span(" to "),   # noqa: E731
                                            _num(b, st[b], step, NARROW)])
        return _section("Display options", [
            _dim("xunit", _row("X axis", _radio("xunit", [("native", "native"), ("d", "d"), ("Q", "Q")],
                                                st["xunit"]))),
            _dim("yscale", _row("Y scale", _radio("yscale", [("linear", "lin"), ("sqrt", "sqrt"), ("log", "log")],
                                                  st["yscale"]))),
            _dim("auto_y", dcc.Checklist(id="auto_y", value=_checked(st["auto_y"]),
                                         options=[{"label": " set Y max to Yobs max in view (zoom rescales)",
                                                   "value": "on"}])),
            _dim("obs", _row("Observed", _radio("obs_mode", [("points", "points"), ("crosses", "crosses"),
                                                             ("line", "line"), ("off", "off")], st["obs_mode"]))),
            _dim("bkg", _row("Background", _radio("bkg_mode", [("include", "include"), ("subtract", "subtract")],
                                                  st["bkg_mode"]))),
            _dim("bkg:2", html.Div(title="Background of plain data files (.xy, .xye, .raw); a Rietveld fit uses TOPAS's "
                           "refined background. AsLS: a smooth curve kept under the peaks; smoothness = the "
                           "shortest wiggle it can follow (larger = stiffer), p = how far it is kept under "
                           "(0.001 lower, 0.1 follows peaks). Rolling: 10th percentile in a 2° window. "
                           "Tick bkg under Plot options to see it.",
                     children=[_row("Bkg of data files", _radio("bkg_est", [("asls", "AsLS"), ("rolling", "rolling")],
                                                               st["bkg_est"])),
                               _row("AsLS", html.Div([_num("bkg_width", st["bkg_width"], 0.5, NARROW),
                                                      html.Span("° smooth  p "),
                                                      _num("bkg_p", st["bkg_p"], 0.005, NARROW)],
                                                     style={"display": "inline-block"}))])),
            _dim("show", html.Div("Plot options", style={"margin": "3px 0 0"}),
                 dcc.Checklist(id="show", value=[v for v in st["show"] if v not in PHASE_SHOW], inline=True,
                               inputStyle={"marginRight": "3px", "marginLeft": "8px"},
                               options=[{"label": l, "value": v} for v, l in show])),
            _dim("diff", _row("Difference", _radio("diff_mode", [("raw", "Yobs−Ycalc"), ("sigma", "Δ/σ")],
                                                   st["diff_mode"]))),
            _dim("mag", _row("Magnify", html.Div([html.Span("× "), _num("mag_f", st["mag_f"], 1, NARROW),
                                                  html.Span(" above native x = "),
                                                  _num("mag_x", st["mag_x"], 1, NARROW)]))),
            _dim("xrange", _row("X range", pair("x_min", "x_max", 1))),
            _dim("yrange", _row("Y range", pair("y_min", "y_max", 10))),
            _note("X in the units shown, Y in counts; blank = automatic. Mouse zoom fills X; "
                  "double-click the plot (or blank both X boxes) to reset the zoom."),
            _dim("stick", _row("Stick height", _radio("stick_mode", [("peak", "peak top"),
                                                                     ("intensity", "I_after_scale_pks")],
                                                      st["stick_mode"]))),
        ])

    def phases_section(self):
        st = self.st
        modes = [("none", "none"), ("lines", "lines"), ("shaded", "lines + shading"), ("fill", "shading only"),
                 ("stacked", "stacked (by wt%)"), ("stacked_fill", "stacked, shading only")]
        return _section("Rietveld phases", [
            _dim("ph_show", _row("Show", dcc.Checklist(id="show_ph", value=[v for v in st["show"] if v in PHASE_SHOW],
                                                       inline=True, inputStyle={"marginRight": "3px", "marginLeft": "8px"},
                                                       options=[{"label": "hkl ticks", "value": "ticks"},
                                                                {"label": "sticks", "value": "sticks"}]))),
            _dim("ph_mode", _row("Show phases as", _dropdown("phase_mode", st["phase_mode"],
                                                           [{"label": l, "value": v} for v, l in modes]))),
            _dim("ph_rows", html.Span("Include and colour", style=HEAD),
                 html.Div(id="phase_rows", style=LIST_BOX,
                          title="tick a phase to draw it; click its colour box to pick a colour. Click a name to "
                                "select it, Shift-click a block, Ctrl-click one more: ticking or colouring a "
                                "selected row sets them all")),
            # the settings themselves, filled from the rows above
            dcc.Checklist(id="phases", options=[], value=[], style={"display": "none"}),
            dcc.Textarea(id="colors", value=st["colors"], style={"display": "none"}),
        ])

    def phase_rows(self, pat, val, cmap):
        """One row per phase, built as the pattern and entries lists' rows (list_row) without the
        scale box and ✕: Include tick box, colour box (rows.js's picker), name and wt%."""
        rows = []
        for p in pat.phases:
            label = f"{p.name}  ({fmt_esd(p.wt, p.wt_esd)} wt%)" if p.wt is not None else p.name
            rows.append(list_row("ph", short_key(p.name, self.ph_keys), label, p.name in val, False,
                                 colour=cmap.get(p.name, "#000000"), title=label, fac=False, delete=False))
        return rows or _note("No refined phases.")

    @staticmethod
    def show_bar(check_id, value, label, button):
        """A section's top line: its show tick box on the left, its clear button on the right."""
        return html.Div([dcc.Checklist(id=check_id, value=_checked(value),
                                       options=[{"label": " " + label, "value": "on"}]),
                         html.Div(button, style={"marginLeft": "auto"})],
                        style={"display": "flex", "alignItems": "center", "margin": "4px 0 0"})

    def style_section(self):
        st = self.st
        return _section("Style settings", [
            html.Div(_row("Theme", _radio("theme", [("light", "light"), ("dark", "dark")], st.get("theme") or "light")),
                     title="light (the default) or dark, for the plot and this page. Exports stay light "
                           "unless 'export dark' (Save / export) is ticked. Saved with Save as my defaults."),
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
            _dim("st_stick", _row("Stick width (pt)", _num("stick_pt", st["stick_pt"], 0.1))),
            _dim("st_alpha", _row("Shade alpha", _num("fill_alpha", st["fill_alpha"], 0.05))),
            _row("Box width (pt)", _num("frame_pt", st["frame_pt"], 0.25)),
            _sub("Panels and hkl ticks"),
            _dim("st_ticks",
                 _row("hkl ticks", _radio("tick_layout", [("lanes", "lane per phase"), ("single", "one lane")],
                                          st["tick_layout"])),
                 _note("Refined phases and PXRD library entries always have lanes of their own."),
                 _row("hkl tick height", _num("tick_h", st["tick_h"], 0.1)),
                 _row("hkl tick width (pt)", _num("tickline_pt", st["tickline_pt"], 0.1))),
            _dim("st_diffh", _row("Diff height", _num("diff_h", st["diff_h"], 0.1))),
            _note("Heights are multipliers of the automatic lane and difference-panel sizes."),
            _sub("Legend and pie"),
            _dim("st_legend",
                 _row("Legend", _dropdown("legend_pos", st["legend_pos"],
                                          ["top-right", "top-left", "outside-right", "bottom"])),
                 _row("Legend line", html.Div([_num("legend_len_pt", st["legend_len_pt"], 1, NARROW),
                                               html.Span(" long, "),
                                               _num("legend_line_pt", st["legend_line_pt"], 0.5, NARROW),
                                               html.Span(" pt thick")]))),
            _dim("st_pie",
                 _row("Pie position", _dropdown("pie_pos", st["pie_pos"],
                                                ["auto", "top-right", "mid-right", "top-left", "mid-left"])),
                 _row("Pie size", _num("pie_size", st["pie_size"], 0.02))),
            _sub("Plot Colours"),
            _dim("c_obs", _row("Observed", _colour("obs_color", st["obs_color"]))),
            _dim("c_calc", _row("Calculated", _colour("calc_color", st["calc_color"]))),
            _dim("c_diff", _row("Difference", _colour("diff_color", st["diff_color"]))),
            _dim("c_bkg", _row("Background", _colour("bkg_color", st["bkg_color"]))),
            _row("Outline box", _colour("frame_color", st["frame_color"])),
        ])

    def help_section(self):
        """Help: the user manual (docs/topasaid_plotter_manual.md), shown beside the plot."""
        return _section("Help", [
            _note("The user manual: starting the plotter, every control, library search, scoring and "
                  "search-match, saving and exporting, problems. It opens beside the plot."),
            html.Button("Show the manual", id="help_btn", style={"marginTop": "4px"}),
            _note("Claude can explain anything here too: ask it about the TopasAId plotter."),
        ])

    @staticmethod
    def help_panel():
        """The manual, hidden until Help → Show the manual."""
        return html.Div(id="help_panel", style=HELP_STYLE_HIDDEN, children=[
            html.Div([html.B("TopasAId plotter manual"),
                      html.Button("Close", id="help_close", style={"float": "right"})],
                     style={"marginBottom": "6px"}),
            dcc.Markdown(manual_text(), link_target="_blank", style={"fontSize": "13px"})])

    # ---- callbacks: files and models ------------------------------------------------------------
    def open_folder(self, folder, rec):
        """List the .riet files of folder (else its plain patterns, folder_files) under Model; returns
        the first one (None if there are none)."""
        models = model_entries(folder_files(folder, rec))
        if not models:
            return None
        self.picked.update(models=models, folder=(os.path.abspath(folder), rec))
        return models[0]["path"]

    def open_target(self, trig, req, typed, rec):
        """What an Open asks for: (path to open, None) or (None, (status message, stick files or None)).
        Several .riet files, or a folder, fill the Model list first."""
        none_in = lambda where: f"No {FIT_EXT} or pattern files in {where}" + (" or its subfolders" if rec else "")  # noqa: E731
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
            return None, (f"Added {len(sticks)} file{'s' if len(sticks) > 1 else ''} to the Search match and view list", sticks)
        if len(rest) > 1:                           # several: the .riet files go under Model
            models = model_entries(rest)
            if not models:
                return None, (f"Pick one file, or several {FIT_EXT} or pattern files", None)
            self.picked.update(models=models, folder=None)
            return models[0]["path"], None
        return rest[0], None

    def files_callbacks(self):
        app, ds, picked = self.app, self.ds, self.picked

        @app.callback(Output("version", "data"), Output("status", "children"), Output("pattern", "options"),
                      Output("ds_label", "children"), Output("model", "options"), Output("model", "value"),
                      Output("model_box", "style"), Output("model_note", "children"), Output("lib_add", "data"),
                      Output("pattern_box", "style"), Output("pattern", "value", allow_duplicate=True),
                      Input("refresh", "n_clicks"), Input("reload_req", "data"), Input("model", "value"),
                      Input("model_prev", "n_clicks"), Input("model_next", "n_clicks"),
                      Input("open_req", "data"), Input("open_path", "value"), Input("model_clear", "n_clicks"),
                      Input("mp_del", "n_clicks"), Input("model_clear_one", "n_clicks"), Input("row_delete", "data"),
                      Input("rescan_btn", "n_clicks"),
                      State("open_sub", "value"), State("open_add", "value"),
                      State("version", "data"), State("model", "options"), State("model", "value"),
                      State("pattern", "value"), prevent_initial_call="initial_duplicate")
        def navigate(_r, rr, model, _p, _n, req, typed, _mc, _md, _mo, rdel, _rs, sub, add_v, ver, opts,
                     model_now, pidx):
            """Reload, switch model (drop-down, arrows), open files (dialog result, folder, typed path),
            take patterns off the list (Delete unticked, a row's ✕, Clear this pattern), list the new
            files of the folder (Rescan folder, or auto-rescan: watch_files), or clear the Model list. With 'add to the Model
            list' ticked, an open adds to it."""
            trig, target, keep = ctx.triggered_id, None, (no_update,) * 11
            adding = is_on(add_v) and trig in ("open_req", "open_path")
            before = [m["path"] for m in self.models_now()[0]] if adding else []
            snap, fold0, wait0 = picked["models"], picked["folder"], picked["waiting"]

            def say(msg, sticks=None):
                """Only the status line changes (and stick files join the library list)."""
                add = {"items": sticks, "t": time.time()} if sticks else no_update
                return (no_update, msg) + keep[2:8] + (add, no_update, no_update)

            def shown(status):
                """Everything follows the file shown; the Pattern value moves on if its pattern was deleted."""
                p_opts = self.pattern_options()
                vals, pv = [o["value"] for o in p_opts], no_update
                if vals and pidx is not None and pidx not in vals:
                    pv = next((v for v in vals if v > pidx), vals[-1])
                return ((ver or 0) + 1, status, p_opts, ds.label, *self.model_state(), no_update,
                        pattern_box_style(len(p_opts)), pv)

            def clear_all():                            # empty list and an empty plot
                picked.update(models=None, folder=None, cleared=True, gone=set(), waiting=False)
                self.mp_reset()
                try:
                    ds.open(None)
                except Exception as e:                  # noqa: BLE001 - shown in the status line
                    return say(f"Model list cleared; could not close {ds.label}: {e}")
                return shown("Model list cleared")

            if trig in ("open_req", "open_path"):
                picked["cleared"] = picked["waiting"] = False
                asked = ((typed or "").strip().strip('"') if trig == "open_path"
                         else ((req or {}).get("paths") or [None])[0])
                if asked:
                    self.remember_dir(asked)
            if trig == "model_clear":
                return clear_all()
            if trig in ("mp_del", "model_clear_one", "row_delete"):
                if trig == "row_delete":                # a row's ✕ (rows.js): that row or the selected ones
                    if not rdel or rdel.get("list") != "mp":
                        raise PreventUpdate             # the entries list's: lib_edit
                    keys = [self.mp_keys[h] for h in rdel.get("keys") or () if h in self.mp_keys]
                elif trig == "model_clear_one":         # Clear this pattern
                    if len(self.mp_items()) <= 1:
                        return clear_all()
                    keys = [self.mp_current(pidx)]
                else:                                   # Delete unticked
                    keys = None
                target, said = self.mp_delete(keys)
                if said:
                    return say(said)
            elif trig == "model" and model and \
                    os.path.normcase(model) != os.path.normcase(os.path.abspath(ds.model_file or "")):
                target = model
            elif trig in ("model_prev", "model_next"):
                target = step([o["value"] for o in opts or []], model_now, -1 if trig == "model_prev" else 1)
            elif trig in ("open_req", "open_path"):
                if trig == "open_req" and (not req or req.get("error")):
                    return say(req["error"]) if req else keep
                if trig == "open_path" and not (typed or "").strip():
                    return keep
                if not adding:                          # only Open folder sets a folder to rescan
                    picked["folder"] = None
                target, said = self.open_target(trig, req or {}, typed, is_on(sub))
                if said and asked and os.path.isdir(asked):
                    # an empty folder (e.g. a refinement about to write there): the plot and list
                    # stay; Rescan folder / auto-rescan watch it, and its first files replace the
                    # list (added to it with 'add to the Model list')
                    picked.update(folder=(os.path.abspath(asked), is_on(sub)), waiting=not adding or wait0)
                    return say(f"{said[0]} yet: Rescan folder (or auto-rescan on change) lists them "
                               "as they appear")
                if said:
                    picked.update(folder=fold0, waiting=wait0)
                    return say(*said)
                if adding and picked["folder"] is None:  # several files added: keep watching the folder
                    picked["folder"] = fold0
                if not adding:                          # a new list: what was deleted can come back
                    picked["gone"] = set()
                    self.mp_reset()
            elif trig == "refresh" and picked["folder"]:    # rescan the folder opened
                models = model_entries([f for f in folder_files(*picked["folder"])
                                        if os.path.normcase(os.path.abspath(f)) not in picked["gone"]])
                if models and picked["waiting"]:        # the empty folder opened has files now
                    target = self.take_new([m["path"] for m in models])
                elif models:
                    picked["models"] = models
            elif trig == "rescan_btn":                  # Rescan folder: the new files now
                if not (picked["folder"] and (picked["waiting"] or self.models_now()[1])):
                    return say("Nothing to rescan: Open folder… first")
                rr = {"new": self.rescan_folder(settle=0)}
                if not rr["new"]:
                    return say(f"No new files in {picked['folder'][0]}")
                target = self.take_new(rr["new"])
            elif trig == "reload_req" and isinstance(rr, dict) and rr.get("new"):     # auto-rescan
                target = self.take_new(rr["new"])
            if target and target.lower().endswith(STICK_EXTS):      # a stick file joins the library list
                return say(f"Added {os.path.basename(target)} to the Search match and view list", [os.path.abspath(target)])
            try:
                if target and os.path.abspath(target) != ds.source:
                    ds.open(target)
                elif trig in ("reload_req", "refresh") and (trig == "refresh" or ds.changed()):
                    ds.reload()
            except Exception as e:                      # noqa: BLE001 - shown in the status line
                return say(f"Could not open {os.path.basename(target or ds.label)}: {e}")
            if adding and target:                       # the list there + what this open listed + the file shown
                new = [m["path"] for m in picked["models"]] if picked["models"] is not snap and picked["models"] else []
                seen, paths = set(), []
                for p in before + new + ([ds.model_file] if ds.model_file else []):
                    k = os.path.normcase(os.path.abspath(p))
                    if k not in seen:
                        seen.add(k)
                        paths.append(p)
                merged = model_entries(paths)
                if merged:
                    picked["models"] = merged           # the folder stays: Rescan folder goes on
            msgs = [w for p in ds.patterns for w in p.warnings] + ds.errors
            if trig in ("reload_req", "rescan_btn") and isinstance(rr, dict) and rr.get("new"):
                n = len(rr["new"])
                msgs.insert(0, f"{n} new file{'s' if n > 1 else ''} listed")
            if trig is None and self.start["note"]:     # the page's first call: what the command line opened
                msgs.insert(0, self.start["note"])
            return shown(load_status(msgs))

        @app.callback(Output("pattern", "value"), Input("pattern_prev", "n_clicks"),
                      Input("pattern_next", "n_clicks"), State("pattern", "options"), State("pattern", "value"),
                      prevent_initial_call=True)
        def step_pattern(_p, _n, opts, now):
            """◀ ▶ beside Pattern (and ←/→ when only one model is open): the previous / next pattern."""
            return step([o["value"] for o in opts or []], now, -1 if ctx.triggered_id == "pattern_prev" else 1)

        @app.callback(Output("open_req", "data"), Input("open_btn", "n_clicks"), Input("open_dir", "n_clicks"),
                      prevent_initial_call=True, locked=False)
        def ask_dialog(_o, _d):
            """The file or folder dialog (blocks until closed); its answer goes to navigate."""
            folder = ctx.triggered_id == "open_dir"
            try:
                paths = ask_open_paths(self.open_home(), folder=folder)
            except Exception as e:                      # noqa: BLE001 - no Tk on this machine
                return {"error": f"No file dialog here ({e}); paste a path instead."}
            return {"paths": paths, "folder": folder, "t": time.time()} if paths else no_update

        @app.callback(Output("reload_req", "data"), Input("tick", "n_intervals"), State("watch", "value"),
                      State("rescan", "value"), State("view", "value"), State("tr_file_on", "value"),
                      State("tr_file", "value"), prevent_initial_call=True)
        def watch_files(_t, watch, rescan, view, tr_on, tr_file):
            """Every 2 s: ask navigate to reload when the data files changed (auto-reload on); with
            auto-rescan on, every RESCAN_S also to list the folder's new files (rescan_folder); in the
            trends view from a results file (auto-reload on), to redraw when that file changed (a
            sequential run appends a row per data set). Nothing is sent, so nothing is redrawn,
            while nothing changed."""
            if is_on(rescan) and time.monotonic() - self.rescan_t >= RESCAN_S - 0.5:
                self.rescan_t = time.monotonic()
                new = self.rescan_folder()
                if new:
                    return {"t": time.time(), "new": new}
            if watch and view == "trends" and self.results_changed(tr_on, tr_file):
                return time.time()
            return time.time() if watch and ds.changed() else no_update

    def results_changed(self, tr_on, tr_file):
        """Trends from a results file: whether it changed (or appeared, or went) since last asked.
        The first look only notes it (the page has just drawn it)."""
        items = self.mp_items()
        st = {"tr_file_on": tr_on, "tr_file": tr_file}
        sig = None
        if source_of(st, len(items)) == "file":
            path = results_path(st, self.ds, [it["path"] for it in items])
            try:
                fs = os.stat(path) if path else None
            except OSError:
                fs = None
            sig = (os.path.normcase(os.path.abspath(path)), fs.st_mtime, fs.st_size) if fs else (path, None, None)
        before, self.tr_seen = self.tr_seen, sig
        return before is not None and sig is not None and sig != before

    def rescan_folder(self, settle=RESCAN_SETTLE_S):
        """Rescan folder: the files of the folder Open folder listed (top level only, folder_files)
        that are not in the Model list yet and were not deleted from it, once TOPAS has finished
        writing them (auto-rescan: unchanged for settle s, as a half-written .riet would not read;
        the button: settle 0). [] when the list is not that folder's (a single file opened, or
        Clear all patterns). An empty folder opened (waiting) is looked at too."""
        picked = self.picked
        models, mine = self.models_now()
        if not (picked["folder"] and (mine or picked["waiting"])):
            return []
        have = {os.path.normcase(m["path"]) for m in models} | picked["gone"]
        now, new = time.time(), []
        for f in folder_files(picked["folder"][0], False):
            if os.path.normcase(os.path.abspath(f)) in have:
                continue
            try:
                fs = os.stat(f)
            except OSError:
                continue
            if fs.st_size > 0 and now - fs.st_mtime >= settle:
                new.append(os.path.abspath(f))
        return new

    # ---- callbacks: phases, style, zoom and the figure -------------------------------------------
    def view_callbacks(self):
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

        @app.callback(Output("phases", "value", allow_duplicate=True),
                      Output("colors", "value", allow_duplicate=True),
                      Output({"type": "ph_sw", "key": ALL}, "style"),
                      Input({"type": "ph_tick", "key": ALL}, "value"), Input("colour_range", "data"),
                      State("colors", "value"), prevent_initial_call=True)
        def phase_rows_changed(ticks, colour, colors):
            """The rows' tick boxes -> the phases setting; a colour picked in a row (rows.js,
            colour_range with list 'ph': that row or every selected one) -> the colors setting and
            the rows' colour boxes."""
            sws = ctx.outputs_list[2]
            if ctx.triggered_id == "colour_range":
                if not colour or colour.get("list") != "ph" or not colour.get("colour"):
                    raise PreventUpdate
                cmap = parse_colors(colors)
                for h in colour.get("keys") or ():
                    if h in self.ph_keys:
                        cmap[self.ph_keys[h]] = colour["colour"]
                return (no_update, colors_text(cmap),
                        [_swatch(cmap.get(self.ph_keys.get(o["id"]["key"]))) for o in sws])
            names = [self.ph_keys.get(o["id"]["key"]) for o in ctx.inputs_list[0]]
            if not names:
                raise PreventUpdate
            return [n for n, t in zip(names, ticks) if n and t], no_update, [no_update] * len(sws)

        @app.callback(Output({"type": "ph_tick", "key": ALL}, "value", allow_duplicate=True),
                      Input("tick_range", "data"), prevent_initial_call=True)
        def phase_tick_range(r):
            """Ticking a box of a selected phase row: every selected row (rows.js)."""
            outs = ctx.outputs_list
            if not r or r.get("list") != "ph":
                return [no_update] * len(outs)
            sel, on = set(r.get("keys") or ()), bool(r.get("on"))
            return [(["on"] if on else []) if o["id"]["key"] in sel else no_update for o in outs]

        @app.callback(Output("app_root", "className"), Input("theme", "value"), prevent_initial_call=True)
        def set_theme(theme):
            return theme_class({"theme": theme})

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
                      State("auto_y", "value"), State("yscale", "value"), State("view", "value"),
                      prevent_initial_call=True)
        def on_zoom(rd, unit, xmin, xmax, zoom, auto_y, ysc, view):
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
            if view == "surface":                 # its y zoom picks rows (surface_rows), not counts
                if z is not None:
                    z.pop("y", None)
                boxes[2:] = [KEEP, KEEP]
            return (z if z is not None else no_update,
                    *[no_update if b is KEEP else b for b in boxes])

        @app.callback(Output("zoom", "data", allow_duplicate=True),
                      *[Output(k, "value", allow_duplicate=True) for k in ("x_min", "x_max", "y_min", "y_max")],
                      Output("mp_offset", "value", allow_duplicate=True),
                      Output("mp_xoffset", "value", allow_duplicate=True),
                      Input("model_clear", "n_clicks"), State("xunit", "value"), prevent_initial_call=True)
        def clear_zoom(_n, unit):
            """Clear all patterns also undoes the zoom (and the range boxes) and the waterfall step."""
            return {"unit": unit}, None, None, None, None, DEFAULTS["mp_offset"], DEFAULTS["mp_xoffset"]

        @app.callback(Output("graph", "figure"), Output("graph", "style"), Output("lib_status", "children"),
                      Output({"type": "mp_sw", "key": ALL}, "style"), Output("mp_note", "children"),
                      Output("cursor_info", "data"), Output("dim_state", "data"),
                      Output({"type": "lib_sw", "key": ALL}, "style"),
                      Input("version", "data"), Input("zoom", "data"),
                      Input({"type": "lib_tick", "key": ALL}, "value"),
                      Input({"type": "lib_fac", "key": ALL}, "value"), Input("show_ph", "value"),
                      Input({"type": "mp_tick", "key": ALL}, "value"),
                      Input({"type": "mp_fac", "key": ALL}, "value"),
                      Input("colour_range", "data"), Input("mp_selection", "data"),
                      *[Input(c, "value") for c in CONTROLS])
        def update(_v, zoom, _t, _f, show_ph, _mt, _mf, colour, selection, *vals):
            fired = set(ctx.triggered_prop_ids)
            if "mp_selection.data" in fired:        # the list's selection: drawn by surface only
                self.mp_selected = {self.mp_keys[h] for h in (selection or {}).get("keys") or ()
                                    if h in self.mp_keys}
                if fired == {"mp_selection.data"} and vals[CONTROLS.index("view")] != "surface":
                    raise PreventUpdate
            if "colour_range.data" in fired and colour and colour.get("list") != "ph":   # (phases: colors)
                lib = colour.get("list") == "lib"           # the entries list (else the pattern list)
                cmap, table = (self.lib_mem["color"], self.lib_keys) if lib else (self.multi["color"], self.mp_keys)
                keys = colour.get("keys")
                full = ([table[h] for h in keys if h in table] if keys is not None
                        else list(cmap))
                for k in full:
                    if colour.get("colour"):
                        cmap[k] = colour["colour"]
                    else:
                        cmap.pop(k, None)
            trig = [i for i in ctx.triggered_prop_ids.values() if isinstance(i, dict)]
            changed = {i["key"] for i in trig if i.get("type") == "lib_tick"}
            s = self.gather(vals, zoom, ctx.inputs_list[2], ctx.inputs_list[3], changed, show_ph)
            self.mp_sel(ctx.inputs_list[5], ctx.inputs_list[6], {i["key"] for i in trig if i.get("type") == "mp_tick"})
            fig, cols, note = self.figure(s)
            swatches = [_swatch(cols.get(self.mp_keys.get(o["id"]["key"]))) for o in ctx.outputs_list[3]]
            libc = lib_colors(self.ds, s, self.ds.library(s)) if ctx.outputs_list[7] else {}
            lib_sw = [_swatch(libc.get(self.lib_keys.get(o["id"]["key"]))) for o in ctx.outputs_list[7]]
            return (fig, {"width": f"{fig.layout.width}px", "height": f"{fig.layout.height}px"},
                    "; ".join(self.library_status(s)), swatches, note, self.cursor_info(s),
                    {"view": self.eff_view, "on": active_in(s, self.eff_view)}, lib_sw)

        app.clientside_callback(ClientsideFunction("tplot", "cursor"), Output("cursor_readout", "children"),
                                Input("graph", "hoverData"), Input("graph", "clickData"),
                                Input("cursor_info", "data"))
        app.clientside_callback(ClientsideFunction("tplot", "drag"), Output("drag_hook", "data"), Input("cursor_info", "data"))
        app.clientside_callback(ClientsideFunction("tplot", "click"), Output("mp_click", "data"), Input("graph", "clickData"),
                                State("cursor_info", "data"))

        @app.callback(Output({"type": "dim", "key": ALL}, "style"), Output({"type": "dim", "key": ALL}, "title"),
                      Input("dim_state", "data"))
        def dim(state):
            """Grey out the controls that do nothing in the view drawn (they stay usable and keep
            their values for the views where they apply)."""
            outs = ctx.outputs_list[0]
            if not state:
                return [None] * len(outs), [None] * len(outs)
            on, view = state["on"], state["view"]
            styles, titles = [], []
            for o in outs:
                rule = o["id"]["key"].split(":")[0]
                live = on.get(rule, True)
                styles.append(None if live else {"opacity": 0.45})
                titles.append(None if live else f"No effect in the {view} view (kept for the views where it "
                                                f"applies){DIM_HINT.get(rule, '')}")
            return styles, titles

        @app.callback(Output("title", "placeholder"), Input("version", "data"), Input("pattern", "value"),
                      Input("title_file", "value"))
        def title_hint(_v, pattern, title_file):
            """The Title box shows the file name it stands for while it is blank."""
            return file_title(ds, {"pattern": pattern}) if is_on(title_file) else ""

    def cursor_info(self, s):
        """What the cursor readout needs (tplot.cursor in callbacks.js): the x units shown, the pattern's axis and
        wavelength; None in trends (its x is not a diffraction axis)."""
        p = self.pattern_at(s.get("pattern"))
        if p is None or s.get("view") == "trends":
            return None
        return {"axis": p.axis, "unit": s.get("xunit", "native") if p.axis != "other" else "native",
                "lam": p.lam or None, "wf": getattr(self, "wf", None),
                "multi": getattr(self, "eff_view", "single") in ("overlay", "waterfall", "surface"),
                "view": getattr(self, "eff_view", "single"),
                "traces": {str(i): self.mp_key(k) for i, k in getattr(self, "mp_trace_keys", {}).items()},
                # surface: the list keys of the map's rows (bottom up) and their y, for row clicks (tplot.click in callbacks.js)
                "rows": [self.mp_key(k) for k in self.surface["rows"]] if self.eff_view == "surface" else None,
                "rows_y": self.surface["y"] if self.eff_view == "surface" else None}
        # (eff_view is set by figure(), which the update callback runs before this)

    def sync_colour(self, key):
        """The colour box and its picker follow each other; a typed name shows as its hex in the picker."""

        @self.app.callback(Output(key, "value", allow_duplicate=True), Output(key + "_pick", "value"),
                           Input(key, "value"), Input(key + "_pick", "value"), prevent_initial_call=True)
        def _sync(text, picked):
            return colour_pair(text, picked, ctx.triggered_id == key + "_pick")

    def help_callbacks(self):
        """Show the manual beside the plot, or hide it."""

        @self.app.callback(Output("help_panel", "style"), Output("help_btn", "children"),
                           Input("help_btn", "n_clicks"), Input("help_close", "n_clicks"),
                           State("help_panel", "style"), prevent_initial_call=True)
        def help_toggle(_n, _c, style):
            show = ctx.triggered_id == "help_btn" and (style or {}).get("display") == "none"
            return (HELP_STYLE if show else HELP_STYLE_HIDDEN), ("Hide the manual" if show else "Show the manual")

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


def run_app(ds, st, port, open_browser, idle_exit=IDLE_EXIT_MIN, folder=None, rescan=False, files=None,
            url_file=None):
    RietApp(ds, st, folder=folder, rescan=rescan, files=files).run(port, open_browser, idle_exit, url_file)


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
    # a console or pipe that cannot show a character (cp1252 and the ◀ ▶ or Å of the help) gets '?'
    # rather than a crash
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inp", nargs="*", help="a " + FIT_EXT + " file, the .inp that writes them, a .xy/.xye/.raw "
                                           "pattern, or a folder of these (as Open folder…; an empty one is "
                                           "watched); several " + FIT_EXT + "/pattern files: the Model list in "
                                           "that order, the first shown (as Open… with several); none: an "
                                           "empty app, or sticks only with --lib/--sticks/--peaks")
    ap.add_argument("--subfolders", action="store_true",
                    help="with a folder: its subfolders' files too (include subfolders)")
    ap.add_argument("--rescan", action="store_true",
                    help="tick 'auto-rescan on change': new files in the folder join the plot as TOPAS "
                         "writes them (e.g. a sequential refinement)")
    ap.add_argument("--trends", nargs="?", const="", metavar="FILE",
                    help="start in the trends view: of the " + FIT_EXT + " files opened, or with FILE "
                         "(e.g. results.txt) of that results file; redrawn as the files change")
    ap.add_argument("--lib", nargs="+", metavar="ID", help="library entry ids to overlay as sticks")
    ap.add_argument("--sticks", nargs="+", metavar="FILE", help="stick files (h k l m d 2Th I) to overlay")
    ap.add_argument("--peaks", nargs="+", metavar="FILE",
                    help="peak lists to overlay: peak_search.py's <stem>" + PEAKS_SUFFIX + ", or 2θ / 2θ I / "
                         "d I columns (with a '# d' line)")
    ap.add_argument("--lib-dir", metavar="DIR", help=f"library folder (default ${LIB_ENV}, else ~/topasaid/pxrd_library)")
    ap.add_argument("--wavelength", type=float, metavar="A",
                    help="wavelength of a plain .xy pattern, or for sticks only (Å)")
    ap.add_argument("--port", type=int, default=8050,
                    help="first port tried (default 8050); a busy one steps on to the next free one")
    ap.add_argument("--url-file", metavar="FILE",
                    help="write the app's URL to FILE as soon as its port is chosen (for a plotter "
                         "started in the background)")
    ap.add_argument("--no-browser", action="store_true")
    ap.add_argument("--idle-exit", type=float, default=IDLE_EXIT_MIN, metavar="MIN",
                    help=f"stop the server MIN minutes after its last browser tab closes (default "
                         f"{IDLE_EXIT_MIN}; 0 = keep running until Ctrl+C)")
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
    files = None                                                # several files: the Model list
    if len(a.inp) > 1:
        if any(os.path.isdir(p) for p in a.inp):
            ap.error("give one folder, or several files")
        missing = [p for p in a.inp if not os.path.isfile(p)]
        if missing:
            ap.error("not found: " + ", ".join(missing))
        files = [m["path"] for m in model_entries(a.inp)]
        if not files:
            ap.error(f"several files: give {FIT_EXT} or pattern files (.xy, .xye, .raw ...)")
        skipped = len(a.inp) - len(files)
        if skipped:
            print(f"topasaid_plotter: {skipped} of the files given are not {FIT_EXT} or pattern files "
                  f"(or more than the Model list holds); left out")
        a.inp = files[0]
    else:
        a.inp = a.inp[0] if a.inp else None
    a.sticks = (a.sticks or []) + (a.peaks or []) or None     # both kinds are files in the library list
    if a.trends and os.path.isdir(a.trends) and not a.inp:      # "--trends folder": the folder was meant
        a.inp, a.trends = a.trends, ""
    folder = None
    if a.inp and os.path.isdir(a.inp):                          # a folder: as Open folder… in the app
        folder = (os.path.abspath(a.inp), a.subfolders)
        files = [m["path"] for m in model_entries(folder_files(*folder))]
        a.inp = files[0] if files else None
        if not files and (a.export or a.html or a.list):
            ap.error(f"no {FIT_EXT} or pattern files in {folder[0]}")
    elif a.subfolders:
        ap.error("--subfolders goes with a folder")
    if a.trends and not os.path.isfile(a.trends):
        print(f"topasaid_plotter: {a.trends} does not exist yet; the trends view shows it once it does")
    if not a.inp and not (a.lib or a.sticks) and not folder:
        if a.export or a.html or a.list:
            ap.error("give an .inp or data file, or --lib/--sticks/--peaks for sticks only")
        print("topasaid_plotter: no file given; use Open / import in the app to open one")
    a.inp, note = choose_input(a.inp)
    if note:
        print(f"topasaid_plotter: {note}")

    st = load_settings(a.inp, a.settings)
    if a.lib or a.sticks:
        st["lib_ids"] = "\n".join(list(a.lib or []) + [os.path.abspath(f) for f in a.sticks or []])
        st["lib_on"] = lib_specs(st)                     # given on the command line: all drawn
    if a.lib_dir:
        st["lib_dir"] = os.path.abspath(a.lib_dir)
    if a.preset:
        st.update(PRESETS[a.preset])
        st["preset"] = a.preset
    if a.trends is not None:                         # before --set, which can still change them
        st["view"] = "trends"
        if a.trends:
            st["tr_file"], st["tr_file_on"] = os.path.abspath(a.trends), ["on"]
    parse_set(a.set, st)
    wavelength = a.wavelength
    if wavelength is None and not a.inp and a.sticks and not a.lib:   # sticks only, from files
        wavelength = next((lp.lam for lp in (load_lib_file(f) for f in a.sticks) if lp.lam), None)
    try:
        ds = Dataset(a.inp, wavelength=wavelength, lib_dir=lib_dir_of(st))
    except (OSError, ValueError) as e:
        raise SystemExit(f"topasaid_plotter: {e}")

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
            es = export_settings(st)
            how = export_figure(build_figure(ds, es, thin=False), out, with_title(ds, es), a.engine)
            print(f"wrote {out} ({how})")
        return
    run_app(ds, st, free_port(a.port), not a.no_browser, a.idle_exit, folder=folder, rescan=a.rescan,
            files=files, url_file=a.url_file)


if __name__ == "__main__":
    main()
