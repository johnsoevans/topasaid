#!/usr/bin/env python
"""The TopasAId plotter: TOPAS Rietveld, Pawley and Le Bail fits, powder patterns and search-match
in the browser (Dash + Plotly), and figures to files.

Give a .riet file (written by the Rietveld_Plot_ macros of topasaid_macros.inc), the .inp that
writes them, a plain .xy/.xye/.raw pattern, a folder of these, or several .riet/pattern files.

    python topasaid_plotter.py fit.riet                     # live app in the browser
    python topasaid_plotter.py fit.inp                      # the same, via the .inp
    python topasaid_plotter.py best.riet a.riet b.riet      # the Model list, in this order; best shown
    python topasaid_plotter.py                              # empty app: Open / import in it
    python topasaid_plotter.py fit_topasaid.zip             # a session saved with Save session…
    python topasaid_plotter.py fit.riet --export fig.pdf    # a figure, with the saved settings
    python topasaid_plotter.py fit.riet --html fig.html     # static interactive HTML
    python topasaid_plotter.py fit.riet --list              # what was found
    python topasaid_plotter.py fit.inp --lib cod_1010942    # + PXRD library entries as sticks
    python topasaid_plotter.py data.raw --set view=surface  # a multi-range .raw as a 2D map
    python topasaid_plotter.py riet_files --rescan --set view=waterfall   # fits join as written
    python topasaid_plotter.py --trends results.txt         # trends of a results file, row by row

Settings are saved to <stem>_rplot.json beside the file opened (~/.topas_rplot_defaults.json
holds your own defaults); --set KEY=VALUE overrides them (the keys: DEFAULTS in
topasaid_plotter_figure.py). Needs Python 3.11+ (3.10 with tomli), numpy, scipy, plotly, dash
and dash-bootstrap-components; Pillow and matplotlib are optional.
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
    from dash import ALL, ClientsideFunction, ctx, Dash, Input, no_update, Output, set_props, State
    from dash.exceptions import PreventUpdate
    import dash_bootstrap_components  # noqa: F401
except ImportError as _e:
    raise SystemExit(f"topasaid_plotter.py needs plotly, dash and dash-bootstrap-components ({_e.name} is "
                     "missing): python -m pip install plotly dash dash-bootstrap-components")

from read_riet import FIT_EXT, fnum
from topasaid_plotter_figure import (axis_to_y, build_figure, cell_text, colors_text, DEFAULTS,
                                     export_settings, figure_parts, FigureBuilder, file_title, fmt_esd, is_on, lib_colors,
                                     MM2PX, MP_SOFT_CAP,
                                     MultiFigureBuilder, name_number, parse_colors, phase_color_map, PRESETS,
                                     setting, style_step, with_title)
from topasaid_plotter_export import export_figure, find_browser
from topasaid_plotter_trends import build_trends_figure, register_trends, results_path, source_of
from plot_library import (is_tick_file, last_folder, lib_current, lib_dir_of, LIB_ENV, lib_specs, load_lib_file, PEAKS_SUFFIX, save_last_folder,
                          STICK_EXTS)
from topasaid_plotter_data import (choose_input, copy_to_list, Dataset, extend_models, FileList, find_models, folder_files,
                                   is_model_file, left_count, left_text, load_settings, model_entries, parse_set)
from topasaid_plotter_ui import (_swatch, active_in, ASK_ABOVE, ask_open_paths, ASSETS, COLOUR_KEYS, colour_pair, CONTROLS,
                                 IDLE_EXIT_MIN, IDLE_POLL_S, load_status, MULTI_VIEWS, NMF_ON, pattern_box_style, PHASE_SHOW,
                                 read_row_boxes, RESCAN_S, RESCAN_SETTLE_S, short_key, step, STYLE_KEYS)
from topasaid_plotter_page import Page
from topasaid_plotter_manipulate import Manipulate
from topasaid_plotter_colours import Colours
from topasaid_plotter_multi import MultiPatterns
from topasaid_plotter_searchmatch import SearchMatch
from topasaid_plotter_semiquant import SemiQuant, SQ_ON
from topasaid_plotter_save import SaveExport
from topasaid_plotter_session import is_session, Session
from topasaid_plotter_database import Database
from topasaid_plotter_labels import Labels
# not used here: imported so tests can keep calling them as topasaid_plotter.<name>
from read_riet import find_outputs, Pattern, riet_header  # noqa: F401
from plot_library import (_composition, conditions_text, lib_catalog, lib_current, LIB_MIN_FRAC, lib_shown,
                          search_library)  # noqa: F401
from topasaid_plotter_data import DATA_EXTS, MAX_MODELS, riet_files, save_settings  # noqa: F401
from topasaid_plotter_ui import manual_text  # noqa: F401


class RietApp(Page, Manipulate, MultiPatterns, SearchMatch, SemiQuant, SaveExport, Session, Database, Labels):
    """The live plot: the side panels of controls and the figure, for one Dataset (which a Model
    switch or an Open replaces in place). The mixins hold the page (layout, Open / import, Display
    and settings and Phases panels), the Manipulate, Multiple patterns, Search match / Peak search / Rietveld set up,
    Save / export and session parts; this class the state, files, models and figure. Callbacks run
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
        # paths), never listed again by a rescan. cleared: New, no list until the next open.
        # waiting: Open folder found nothing there yet; the first files a rescan finds become the list
        self.picked = {"models": None, "folder": None, "cleared": False, "gone": set(), "waiting": False}
        self.rescan_t = 0.0                         # when Rescan folder last looked (RESCAN_S apart)
        self.tr_seen = None                         # trends: (results file, mtime, size) last drawn
        # where the Open… / Open folder… dialogs (and the Trends panel's Browse…) start: the last folder
        # picked or opened, kept when New closes the file
        self.last_dir = ds.home if ds.source else None
        # the command line's start: the boxes ticked in Open / import, and a note for the status line
        self.start = {"rescan": bool(rescan), "sub": bool(folder and folder[1]), "note": None}
        if folder:
            self.start_folder(*folder)
        elif files:
            models = model_entries(files)
            models.left += left_count(files)
            self.picked["models"] = models or None
            self.start["note"] = f"{len(models)} files opened together (◀ ▶ under Model)" if models else None
        # ticks, scale factors and picked colours of the library entries, by entry; the rows are
        # rebuilt from this
        self.lib_mem = {"on": set(st.get("lib_on") or []), "scale": dict(st.get("lib_scale") or {}),
                        "color": dict(st.get("lib_color") or {})}
        self.lib_keys = {}                          # component key -> entry (ids or paths as given)
        self.hits_all = []                          # the search's matches: [(entry id, label)], all of them
        self.hits = []                              # ... those listed ('exclude organics' applied)
        self.hit_keys = {}                          # component key -> entry id (the matches list's rows)
        self.lib_warmed = set()                     # library folders whose search caches are being / were filled
        self.ph_keys = {}                           # component key -> refined phase name (phase rows)
        self.lib_scores = {}                        # entry -> (score text, hover text) from Score
        self.lib_alts = set()                       # look-alikes (slot alternatives) from Score
        self.lib_fits = {}                          # entry -> (cell scale, displacement) from Score ...
        self.lib_fits_for = None                    # ... of this pattern: (item key, its shift: mn_sig)
        # the displacement Score found for each pattern: item key -> {"h": the height with it, "base": the kind and
        # height without it, "best": its phase}; use_off: 'apply the best phase's offset to the data' is ticked
        self.lib_offs, self.use_off = {}, False
        # legend entries clicked off (single view): legend group -> its library entry, or None for a curve or a
        # refined phase
        self.leg_off = {}
        self.job = None                             # the scoring thread and its progress
        self.last_run = None                        # the last finished scoring run, for More rounds
        self.pk_found = set()                       # the peak files Find peaks wrote
        self.rows_sent = None                       # (lib_ids, lib_dir) whose rows the scoring tick sent
        self.drawn_key = None                       # the settings last drawn on screen (update)
        # Multiple patterns: item key ('<file>|<pattern number>') -> unticked, scale; hidden = deleted
        # patterns of a file that stays listed; seen = keys met before (new ones are ticked up to
        # MP_SOFT_CAP); the other files' patterns are loaded once into mp_cache (reloaded on change)
        # color: item key -> colour picked in the list (overlay, waterfall, surface shading)
        self.multi = {"off": set(), "hidden": set(), "scale": {}, "seen": set(), "color": {}}
        # Manipulate: item key -> its shift and subtract (its scale is multi["scale"]); the geometry and
        # radius of a sample height
        self.manip, self.mn_geo = {}, (st.get("mn_geom") or "bb", setting(st, "mn_radius"))
        # the rows selected in the list (rows.js → mp_selection): surface's dashed boxes (screen only)
        # and, with mp_focus, the patterns drawn in colour (two or more)
        self.mp_selected = set()
        self.mp_keys, self.mp_cache, self.mp_errors = {}, {}, []
        self.model_ids = {}                         # the Models box's value -> path (model_id)
        self.mp_sent = None                         # the rows the page has (mp_list)
        self.mp_cur = None                          # the pattern shown (its row is the bold one)
        self.mp_ack = {}                            # page -> its last edit of the list counted (mp_edit)
        # surface view: the pattern of each row drawn, their y, the map's y axis, the number of map
        # traces (2 with mp_focus: grey, then the coloured rows) and the ticks as they were before a
        # box zoom picked rows (restored when the zoom is undone)
        self.surface = {"rows": [], "y": [], "axis": "yaxis", "map_n": 1, "before": None}
        self.big_req = None                         # an Open of a great many files, until it is confirmed
        self.sent_sig = None                        # draw_sig of the last drawing sent to the page
        # overlay / waterfall: the last figure sent whole (figure_step): its id, the settings it was drawn
        # with (step_key), its parts (figure_parts) and the order of its patterns' traces
        self.base, self.base_n = None, 0
        self.mp_order, self.mp_raised, self.mp_lie = [], [[], []], []
        self.mp_cols = {}                           # item key -> colour in the last drawing (its rows' boxes)
        self.preloading = None                      # the thread reading the listed files ahead (preload)
        self.fit_wait = []                          # fits Run in Claude will write (await_fit)
        self.view_s = None                          # the settings last drawn, for a view in a new tab
        self.view_ver = None                        # ... the data's version then
        self.page_n = 0                             # ... the loads of the plotter's page
        self.view_n = 0                             # ... up at each update: such a tab asks for it (viewrev)
        # labels put on the plot (topasaid_plotter_labels.py): the labels; what a new one looks like (as the last
        # one set); the drawing on screen they are clicked on; the rows the page has
        self.labels, self.lb_count = [], 0
        self.lb_new = {"color": None, "align": "center", "rot": False}
        self.lb_view, self.lb_sent = None, None
        self.tab_file = None                        # ... the results file a Trends tab shows
        self.exports = {}                           # export jobs the page renders (export_routes)
        self.nmf = None
        self.colours = Colours(self)                # what the multi views' patterns are coloured by
        # Clusters and NMF: the panel and hooks; None when its files are missing or it is switched
        # off (topasaid_plotter_ui.nmf_on)
        if NMF_ON:
            from topasaid_plotter_nmf import NmfPanel
            self.nmf = NmfPanel(self)
        if not st.get("colors"):
            st["colors"] = colors_text(phase_color_map(ds, st))
        self.app = app = _new_dash(title="TopasAId plotter", assets_folder=ASSETS)
        # the page opens in the saved theme (Bootstrap's colour modes: data-bs-theme on <html>);
        # tplot.theme_page (callbacks.js) follows the Theme setting from then on
        app.index_string = app.index_string.replace(
            "<html>", f'<html data-bs-theme="{"dark" if st.get("theme") == "dark" else "light"}">', 1)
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
        self.fitted = False                         # the screen plot was drawn for the plot area's size
        app.layout = self.page_now                  # built on every page load, from the state now
        self.files_callbacks()
        self.view_callbacks()
        self.page_callbacks()
        self.manipulate_callbacks()
        self.multi_callbacks()
        self.colours.callbacks()
        self.library_callbacks()
        self.peaks_callbacks()
        self.labels_callbacks()
        self.powder_callbacks()
        self.scoring_callbacks()
        self.semiquant_callbacks()
        self.save_callbacks()
        self.session_callbacks()
        self.rietveld_callbacks()
        self.database_callbacks()
        self.export_routes()
        self.view_tab_routes()
        register_trends(self, ask_open_paths)
        if self.nmf:
            self.nmf.callbacks()

    def run(self, port, open_browser, idle_exit=IDLE_EXIT_MIN, url_file=None):
        """Start the server at port, with the idle-exit watch, the warm-up and the browser window; url_file: a
        file the URL is written to. Returns when the server stops."""
        url = f"http://127.0.0.1:{port}/"
        if url_file:                                # for a caller that started us in the background
            with open(url_file, "w", encoding="utf-8") as f:
                f.write(url + "\n")
        stop = (f"; stops {idle_exit:g} min after its last browser tab closes" if idle_exit > 0 else "")
        print(f"TopasAId plotter for {self.ds.source or 'no file (Open / import in the app)'}\n  {url}   "
              f"(Ctrl+C to stop{stop})", flush=True)
        if idle_exit > 0:
            self.watch_idle(idle_exit)
        threading.Thread(target=warm_up, daemon=True, name="warm-up").start()
        if open_browser:
            threading.Thread(target=open_when_up, args=(url, port), daemon=True, name="open-browser").start()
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
        """Where the open dialogs start: the last folder opened from, else the file shown's folder, else
        the folder last picked in an earlier session (else the working folder)."""
        if self.last_dir and os.path.isdir(self.last_dir):
            return self.last_dir
        return self.ds.home if self.ds.source else last_folder() or self.ds.home

    def remember_dir(self, path, keep=False):
        """Note where an open came from (a folder, or a file's folder) for the next dialog; keep: and
        for the next session (picked in a dialog)."""
        path = os.path.abspath(path)
        d = path if os.path.isdir(path) else os.path.dirname(path)
        if os.path.isdir(d):
            self.last_dir = d
            if keep:
                save_last_folder(d)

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
        """The note about the Model list: how many files, and from where."""
        models, mine = self.models_now()
        folder = self.picked["folder"]
        left = left_text(models)
        kept = (f" ({left})" if left else "") + "; ←/→ keys step. Zoom, phase choices and PXRD library entries are kept."
        if mine:
            where = (f" in {folder[0]}" + (" and its subfolders" if folder[1] else "")
                     if folder else " opened together")
            return f"{len(models)} files{where}{kept}"
        return f"The {FIT_EXT} files in this folder{kept}"

    def model_id(self, path):
        """The Models box's value for a file. Not its path: Dash's drop-down makes an index of every piece
        of every value on each new list (7 s for 1000 paths), and typing in the box searches it. So six
        characters nobody types, always the same ones for a path."""
        import hashlib
        k = "".join(chr(0xE000 + b) for b in hashlib.md5(path.encode("utf-8")).digest()[:6])
        self.model_ids[k] = path
        return k

    def model_state(self):
        """Model drop-down options, value, visibility and note for the file shown."""
        models, _ = self.models_now()
        own = os.path.normcase(os.path.abspath(self.ds.model_file or ""))
        val = next((self.model_id(m["path"]) for m in models if os.path.normcase(m["path"]) == own), None)
        return ([{"label": m["label"], "value": self.model_id(m["path"]), "title": m["path"]} for m in models], val,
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
        self.colours.settings(s)
        # (not a setting:) where Score matched each entry, for the pattern scored, as shifted then
        at = self.mp_current(s.get("pattern")) if self.lib_fits else None
        s["lib_fit"] = dict(self.lib_fits) if at and self.lib_fits_for == (at, self.mn_sig(at)) else {}
        # (nor this:) the legend entries clicked off; a library entry's is forgotten once it is not drawn at all
        if self.leg_off:
            drawn = (set(s["lib_on"]) | {lib_current(s)}) & set(lib_specs(s))
            self.leg_off = {g: sp for g, sp in self.leg_off.items() if sp is None or sp in drawn}
        s["_leg_off"] = sorted(self.leg_off)
        s["_sq"] = self.sq_drawn(s)                 # (nor this:) semi-quant, the estimate's pie
        for k, v in s.items():
            if v in (None, "") and DEFAULTS.get(k) not in (None, ""):
                s[k] = self.st.get(k, DEFAULTS[k])
        return s

    def figure(self, s, thin=True, show_sel=True, order=None):
        """(figure, {item key: colour}, note) for settings s: overlay / waterfall of the ticked
        patterns when view asks for it and there are two or more, else the single plot.
        thin=False: every point (a file the server writes: PDF, HTML). show_sel=False: an export
        (save.py): no dashed boxes round the surface rows selected in the list (the selection's
        colours, mp_focus, are drawn), and the screen's state (the click maps, wf, eff_view) is
        left as the screen drew it. order: overlay / waterfall, the pattern keys in the order to add
        their traces (a step from a drawing already on the page: figure_step)."""
        screen = thin and show_sel
        if screen:
            self.wf = None                      # waterfall steps for the middle-button drag (cursor_info)
            self.mp_trace_keys = {}             # overlay / waterfall: trace -> pattern key (click to pick)
            self.mp_drawn = []                  # overlay / waterfall: pattern keys in the order drawn (Shift-click)
            self.eff_view = "single"            # the view drawn (dim_state, cursor_info)
            self.lb_view = None                 # single, overlay, waterfall: what a click is placed on (lb_find)
        if s.get("view") == "trends":             # a grid of values: the .riet files or a results file
            cur = self.mp_current(s.get("pattern"))
            if self.nmf and self.nmf.clusters.tree_on():        # the clusters' tree and map
                if screen:
                    self.eff_view = "trends"
                fig, note = self.nmf.clusters.trends_figure(s, thin, cur)
                return fig, {}, note
            listed = self.mp_items(load=True)       # none (nothing open): from a results file
            items = [{"pat": it["pat"], "label": it["label"], "current": it["key"] == cur, "path": it["path"]}
                     for it in listed if it["key"] not in self.multi["off"] and it["pat"] is not None]
            fig, note = build_trends_figure(items, s, self.ds, thin, n_listed=len(listed))
            if screen:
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
                          "sub": self.mn_get(it["key"])["sub"],
                          "color": self.multi["color"].get(it["key"]),
                          "selected": screen and it["key"] in self.mp_selected,
                          "picked": it["key"] in self.mp_selected,
                          "v": name_number(it["path"], var) if var != "order" else None} for it in on]
                drawn, bar = self.colours.apply(drawn, s)
                if self.nmf:                    # NMF fits, sorted by component or cluster
                    drawn = self.nmf.adjust(drawn, s)
                mb = MultiFigureBuilder(drawn, dict(s, _labels=self.lb_of()), thin)
                mb.order_like, mb.cbar = order, bar
                fig = mb.build()
                if self.nmf:                    # the waterfall's proportion bars
                    self.nmf.decorate(fig, mb, s)
                if screen:
                    self.wf = mb.wf_info
                    self.eff_view = s.get("view")
                drawn_keys = [it["key"] for it in mb.items]          # in the order drawn
                if screen and s.get("view") in ("overlay", "waterfall"):
                    self.mp_trace_keys = dict(mb.trace_keys)
                    self.lb_view = mb
                    self.mp_drawn = drawn_keys
                    self.mp_order, self.mp_raised, self.mp_lie = mb.order_keys, mb.raised, mb.lie
                if screen and s.get("view") == "surface":     # the screen's map: row i -> pattern
                    self.surface["rows"] = drawn_keys
                    self.surface["y"] = list(map(float, mb.row_y))
                    self.surface["axis"] = "yaxis2" if mb.n_lanes else "yaxis"
                    self.surface["map_n"] = mb.map_n          # map traces first: grey, then the coloured rows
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
        note = (f"{n} patterns; choose Overlay, Waterfall or Surface in the top bar" if n > 1
                else "One pattern: open several files or a folder to compare them")
        key = self.mp_current(s.get("pattern"))
        self.pattern_at(s.get("pattern"))           # its shift applied
        fig = self.nmf.single_figure(key, self.picked_obs(s, key), thin) if self.nmf else None
        if fig is not None:                         # the pattern's NMF fit
            return fig, {}, note
        fb = FigureBuilder(self.ds, with_title(self.ds, self.picked_obs(s, key)), thin)
        if screen:
            self.lb_view = fb
        return fb.build(), {}, note

    def picked_obs(self, s, key):
        """Single view: settings s with the pattern's labels, its subtract and scale (mn_view), and the observed colour
        picked for it in the pattern list (item key), if one was; else the Observed colour set. Ycalc
        keeps its own colour."""
        s = dict(self.mn_view(s, key), _lb_key=key, _labels=self.lb_of(key))
        c = self.multi["color"].get(key)
        return dict(s, obs_color=c) if c else s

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
        listed = self.nmf.list_paths(typed if trig == "open_path" else None, req) if self.nmf else None
        if listed is not None:                      # an ordered file list (.list): its files, in its order
            if not listed:
                return None, ("No pattern files found from the list", None)
            trig, req = "open_req", {"paths": listed}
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
            return None, (f"Added {len(sticks)} file{'s' if len(sticks) > 1 else ''} to the Search match list", sticks)
        if len(rest) > 1:                           # several: the .riet files go under Model
            models = model_entries(rest)
            if not models:
                return None, (f"Pick one file, or several {FIT_EXT} or pattern files", None)
            self.picked.update(models=models, folder=None)
            return models[0]["path"], None
        return rest[0], None

    def files_callbacks(self):
        """Open / import and the top bar: opening, stepping through and deleting files (navigate), the Pattern
        arrows, the file dialogs, and the 2 s look for changed and new files (watch_files)."""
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
            take patterns off the list (Delete unticked, a row's ✕, Delete this), list the new files of
            the folder (Rescan folder, or auto-rescan: watch_files), or clear everything (New). With
            'add to the Model list' ticked, an open adds to it."""
            trig, target, keep, fit_note, copied = ctx.triggered_id, None, (no_update,) * 11, None, None
            model = self.model_ids.get(model)
            adding = is_on(add_v) and trig in ("open_req", "open_path")
            before = [m["path"] for m in self.models_now()[0]] if adding else []
            if adding and not before and ds.model_file:     # one pattern on its own is no list yet
                before = [ds.model_file]
            left0 = left_count(self.models_now()[0]) if adding else 0
            snap, fold0, wait0, clear0 = (picked[k] for k in ("models", "folder", "waiting", "cleared"))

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
                self.lb_restore()
                self.fit_wait.clear()
                self.leg_off.clear()
                self.drop_job()
                if self.nmf:
                    self.nmf.clear()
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
                if asked and is_session(asked):          # a session zip: restore it, the page reloads
                    msg, reload = self.open_session_now(asked)
                    if reload is not no_update:
                        set_props("session_reload", {"data": reload})
                    return say(msg)
            if trig == "model_clear":
                return clear_all()
            if trig in ("mp_del", "model_clear_one", "row_delete"):
                if trig == "row_delete":                # a row's ✕ (rows.js): that row or the selected ones
                    if not rdel or rdel.get("list") != "mp":
                        raise PreventUpdate             # the entries list's: lib_edit
                    keys = [self.mp_keys[h] for h in rdel.get("keys") or () if h in self.mp_keys]
                elif trig == "model_clear_one":         # Delete this (the top bar's ✕)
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
                target = self.model_ids.get(step([o["value"] for o in opts or []], model_now, -1 if trig == "model_prev" else 1))
            elif trig in ("open_req", "open_path"):
                if trig == "open_req" and (not req or req.get("error")):
                    return say(req["error"]) if req else keep
                if trig == "open_path" and not (typed or "").strip():
                    return keep
                if not adding:                          # only Open folder sets a folder to rescan
                    picked["folder"] = None
                target, said = self.open_target(trig, req or {}, typed, is_on(sub))
                n_new = len(picked["models"] or []) if picked["models"] is not snap else 0
                if n_new > ASK_ABOVE and not (trig == "open_req" and req.get("sure")):
                    # a great many: ask first (OK comes back through open_sure as the same request, sure)
                    picked.update(models=snap, folder=fold0, waiting=wait0, cleared=clear0)
                    self.big_req = (req if trig == "open_req" else
                                    {"paths": [asked], "folder": os.path.isdir(asked)})
                    set_props("open_ask", {"displayed": True, "message":
                              f"{n_new} patterns. With this many, reading and drawing them take longer.\n\n"
                              f"About {MP_SOFT_CAP} at most will be ticked, spread evenly over the list. "
                              "Surface is the quickest view of a large set.\n\nOpen them all?"})
                    return say(f"{n_new} patterns: waiting for your answer")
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
                norm = lambda p: os.path.normcase(os.path.abspath(p))                    # noqa: E731
                if (adding and is_model_file(target) and norm(target) == norm(asked)
                        and (trig == "open_path" or len(req["paths"]) == 1)):
                    # one file picked: listed already, a copy of it joins the list; taken off before, it is back
                    if norm(target) in map(norm, before):
                        try:
                            target = copy_to_list(target, set(map(norm, before)))
                        except OSError as e:
                            return say(f"{os.path.basename(target)} is listed already, and could not be copied: {e}")
                        copied = f"{os.path.basename(asked)} was listed already: added again as {os.path.basename(target)}, a copy beside it"
                    picked["gone"].discard(norm(target))
                    for k in ("hidden", "off"):
                        self.multi[k] -= {key for key in self.multi[k] if key.rsplit("|", 1)[0] == norm(target)}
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
                    left = left_text(self.models_now()[0])
                    return say(f"No new files in {picked['folder'][0]}" + (f" ({left})" if left else ""))
                target = self.take_new(rr["new"])
            elif trig == "reload_req" and isinstance(rr, dict) and rr.get("new"):     # auto-rescan
                target = self.take_new(rr["new"])
            elif trig == "reload_req" and isinstance(rr, dict) and rr.get("fit"):     # Run in Claude's fit
                wait = next((w for w in self.fit_wait if w["out"] == rr["out"]), None)
                if wait is None:                        # shown already
                    raise PreventUpdate
                # listed after the files there; shown unless another file was picked meanwhile
                old = [m["path"] for m in self.models_now()[0]] or ([ds.model_file] if ds.model_file else [])
                have = {os.path.normcase(os.path.abspath(p)) for p in old}
                target = rr["fit"] if ds.source == wait["shown"] else None
                if target:
                    try:
                        ds.open(target)
                    except Exception as e:              # noqa: BLE001 - half written: the next tick tries again
                        return say(f"Could not open {os.path.basename(target)} yet: {e}")
                self.fit_wait.remove(wait)
                left = left_count(self.models_now()[0])
                picked["models"] = model_entries(old + ([] if os.path.normcase(rr["fit"]) in have else [rr["fit"]]))
                picked["models"].left += left
                fit_note = f"{os.path.basename(rr['fit'])} written by the run in Claude" + ("" if target else ": added to Models")
            if target and target.lower().endswith(STICK_EXTS):      # a stick file joins the library list
                return say(f"Added {os.path.basename(target)} to the Search match list", [os.path.abspath(target)])
            try:
                if target and os.path.abspath(target) != ds.source:
                    ds.open(target)
                elif trig in ("reload_req", "refresh") and (trig == "refresh" or ds.changed()):
                    ds.reload()
            except Exception as e:                      # noqa: BLE001 - shown in the status line
                return say(f"Could not open {os.path.basename(target or ds.label)}: {e}")
            if adding and target:                       # the list there + what this open listed + the file shown
                new = [m["path"] for m in picked["models"]] if picked["models"] is not snap and picked["models"] else []
                left0 += left_count(picked["models"]) if new else 0
                seen, paths = set(), []
                for p in before + new + ([ds.model_file] if ds.model_file else []):
                    k = os.path.normcase(os.path.abspath(p))
                    if k not in seen:
                        seen.add(k)
                        paths.append(p)
                merged = model_entries(paths)
                merged.left += left0
                if merged:
                    picked["models"] = merged           # the folder stays: Rescan folder goes on
            msgs = [w for p in ds.patterns for w in p.warnings] + ds.errors
            if trig in ("reload_req", "rescan_btn") and isinstance(rr, dict) and rr.get("new"):
                n = len(rr["new"])
                msgs.insert(0, f"{n} new file{'s' if n > 1 else ''} listed")
            if fit_note or copied:
                msgs.insert(0, fit_note or copied)
            if trig is None and self.start["note"]:     # the page's first call: what the command line opened
                msgs.insert(0, self.start["note"])
            left = left_text(self.models_now()[0])      # first: the line shows one, the rest on hover
            if left and (trig in (None, "open_req", "open_path") or picked["models"] is not snap):
                msgs.insert(0, left)
            return shown(load_status(msgs))

        @app.callback(Output("pattern", "value"), Input("pattern_prev", "n_clicks"),
                      Input("pattern_next", "n_clicks"), State("pattern", "options"), State("pattern", "value"),
                      prevent_initial_call=True)
        def step_pattern(_p, _n, opts, now):
            """◀ ▶ beside Pattern (and ←/→ when only one model is open): the previous / next pattern."""
            return step([o["value"] for o in opts or []], now, -1 if ctx.triggered_id == "pattern_prev" else 1)

        @app.callback(Output("open_req", "data", allow_duplicate=True), Input("open_ask", "submit_n_clicks"),
                      prevent_initial_call=True)
        def open_sure(_n):
            """OK to opening a great many patterns: the request that asked, again."""
            req, self.big_req = self.big_req, None
            return dict(req, sure=True, t=time.time()) if req else no_update

        @app.callback(Output("open_req", "data"), Input("open_btn", "n_clicks"), Input("open_dir", "n_clicks"),
                      prevent_initial_call=True, locked=False)
        def ask_dialog(_o, _d):
            """The file or folder dialog (blocks until closed); its answer goes to navigate."""
            folder = ctx.triggered_id == "open_dir"
            try:
                paths = ask_open_paths(self.open_home(), folder=folder)
            except Exception as e:                      # noqa: BLE001 - no Tk on this machine
                return {"error": f"No file dialog here ({e}); paste a path instead."}
            if not paths:
                return no_update
            self.remember_dir(paths[0], keep=True)
            return {"paths": paths, "folder": folder, "t": time.time()}

        @app.callback(Output("reload_req", "data"), Input("tick", "n_intervals"), State("watch", "value"),
                      State("rescan", "value"), State("view", "value"), State("tr_file_on", "value"),
                      State("tr_file", "value"), prevent_initial_call=True)
        def watch_files(_t, watch, rescan, view, tr_on, tr_file):
            """Every 2 s: ask navigate to reload when the data files changed (auto-reload on); with
            auto-rescan on, every RESCAN_S also to list the folder's new files (rescan_folder); in the
            trends view from a results file (auto-reload on), to redraw when that file changed (a
            sequential run appends a row per data set). Nothing is sent, so nothing is redrawn,
            while nothing changed."""
            fit = self.fit_written() if self.fit_wait else None
            if fit:                                 # the fit of a run started by Run in Claude
                return {"t": time.time(), "fit": fit[1], "out": fit[0]["out"]}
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
        New). An empty folder opened (waiting) is looked at too. Those a full list has no room for are
        counted in it (FileList.left), not returned."""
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
        if picked["waiting"]:                       # they become the list: model_entries counts
            return new
        room = max(MAX_MODELS - len(models), 0)
        over = max(len(new) - room, 0)
        if isinstance(models, FileList):            # with subfolders, theirs are not looked at here
            models.left = max(models.left, over) if picked["folder"][1] else over
        return new[:room]

    # ---- callbacks: phases, style, zoom and the figure -------------------------------------------
    def view_callbacks(self):
        """The figure (update) and what sets it: the phase rows, the style preset, the colour boxes, the zoom
        and range boxes, and the page's own scripts for the readout, clicks, drags and greyed controls."""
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
                      State("colors", "value"), State("phases", "value"), prevent_initial_call=True)
        def phase_rows_changed(ticks, colour, colors, now):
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
            new = [n for n, t in zip(names, ticks) if n and t]
            if new == list(now or []):              # new rows (another pattern): their boxes say what is set
                raise PreventUpdate
            return new, no_update, [no_update] * len(sws)

        @app.callback(Output({"type": "ph_tick", "key": ALL}, "value", allow_duplicate=True),
                      Input("tick_range", "data"), prevent_initial_call=True)
        def phase_tick_range(r):
            """Ticking a box of a selected phase row: every selected row (rows.js)."""
            outs = ctx.outputs_list
            if not r or r.get("list") != "ph":
                return [no_update] * len(outs)
            sel, on = set(r.get("keys") or ()), bool(r.get("on"))
            return [(["on"] if on else []) if o["id"]["key"] in sel else no_update for o in outs]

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
                      Input("x_min", "value"), Input("x_max", "value"), Input("auto_y", "value"),
                      Input("view", "value"), State("zoom", "data"), State("yscale", "value"),
                      prevent_initial_call=True)
        def on_zoom(rd, unit, xmin, xmax, auto_y, view, zoom, ysc):
            """The zoom and the range boxes, from a zoom on the plot, the X boxes, the X axis' unit, Y max
            switched on (a zoomed y would hide it) or a change of view."""
            trig = ctx.triggered_id
            if trig in ("auto_y", "view"):
                z = dict(zoom or {})
                # a y zoomed in the waterfall means nothing in the other views, nor theirs in it
                if (is_on(auto_y) if trig == "auto_y" else
                        "y" in z and view != "trends" and (z.get("y_view") == "waterfall") != (view == "waterfall")):
                    z.pop("y", None)
                    return z, no_update, no_update, None, None
                return (no_update,) * 5
            if trig == "xunit":                   # x boxes are in the old units: clear them
                return {"unit": unit}, None, None, no_update, no_update
            if view == "trends":                  # its x is not the patterns': the page keeps the zoom
                return (no_update,) * 5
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
            if z is not None and "yaxis.range[0]" in (rd or {}):
                z["y_view"] = view
            if view == "surface":                 # its y zoom picks rows (surface_pick), not counts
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
            """New also undoes the zoom (and the range boxes) and the waterfall step."""
            return {"unit": unit}, None, None, None, None, DEFAULTS["mp_offset"], DEFAULTS["mp_xoffset"]

        @app.callback(Output("graph", "figure"), Output("graph", "style"), Output("lib_status", "children"),
                      Output("mp_note", "children"), Output("cursor_info", "data"), Output("dim_state", "data"),
                      Output("row_colours", "data"), Output("fig_step", "data"),
                      Input("version", "data"), Input("zoom", "data"),
                      Input({"type": "lib_tick", "key": ALL}, "value"),
                      Input({"type": "lib_fac", "key": ALL}, "value"), Input("show_ph", "value"),
                      Input("mp_rev", "data"),
                      Input("colour_range", "data"), Input("mp_selection", "data"), Input("plot_size", "data"),
                      Input("mn_rev", "data"), Input("lb_rev", "data"), *([Input("sq_rev", "data")] if SQ_ON else []),      # semi-quant
                      *[Input(c, "value") for c in CONTROLS], State("cursor_info", "data"))
        def update(ver, zoom, _t, _f, show_ph, _mr, colour, selection, size, _mn, _lb, *vals):
            """The plot, and with it the rows' colours (row_colours: painted by rows.js). No Output here
            is one per row: the tick boxes are Inputs, one per row, and before a callback that can set
            them runs, Dash's page code follows every tick box through this callback to every Output
            of it without merging repeats: rows x rows x rows steps (12 s a click with 200 entries)."""
            *vals, shown = vals[1:] if SQ_ON else vals      # semi-quant: sq_rev
            fired = set(ctx.triggered_prop_ids)
            if fired == {"plot_size.data"} and is_on(vals[CONTROLS.index("export_size")]):
                raise PreventUpdate                 # drawn at the export size: the window does not matter
            if size is None and not is_on(vals[CONTROLS.index("export_size")]):
                # the page's first calls, before layout.js has sent the plot area's size (it sends
                # one at once): drawn once, at that size, rather than at the default size and again
                raise PreventUpdate
            if "mp_selection.data" in fired:
                # the list's selection: surface draws it (dashed boxes); with "grey all but shown"
                # (mp_focus) overlay / waterfall colour it, but only two or more rows (one selected row
                # is the one a plain click shows: no redraw for it, the pattern change redraws)
                before = self.mp_selected
                self.mp_selected = {self.mp_keys[h] for h in (selection or {}).get("keys") or ()
                                    if h in self.mp_keys}
                view = vals[CONTROLS.index("view")]
                focus = is_on(vals[CONTROLS.index("mp_focus")]) and view in ("overlay", "waterfall")
                if fired == {"mp_selection.data"} and view != "surface" and not (
                        focus and (len(before) > 1 or len(self.mp_selected) > 1)):
                    raise PreventUpdate
            if "colour_range.data" in fired and colour and colour.get("list") in ("mp", "lib"):   # (phases: colors)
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
            self.mn_geo = (s.get("mn_geom") or "bb", setting(s, "mn_radius"))
            self.view_s, self.view_ver = s, ver
            self.view_n += 1
            sw = self.fit_window(s, size)
            key = repr(sorted((k, repr(v)) for k, v in sw.items()))
            if (fired and all('"lib_tick"' in f or '"lib_fac"' in f for f in fired)
                    and key == self.drawn_key and shown and shown.get("sig") == self.sent_sig):
                # Only boxes of the entries list fired and nothing drawn changed: new rows have
                # arrived (their boxes fire as new inputs, e.g. after a scoring run, whose list
                # change was drawn already). Keep the figure; send the entries' colours.
                # (Not when the page has yet to show that drawing: this call makes it drop the reply that brings it.)
                return (no_update,) * 6 + (self.row_colours(s), no_update)
            sig = self.draw_sig(sw, ver)
            if (shown and shown.get("sig") == sig == self.sent_sig and "colour_range.data" not in fired
                    and not any('"lib_' in f for f in fired)):
                # the page shows this very drawing (its cursor_info says so) and none was sent since
                # (another may be on its way to the page): the boxes of new rows, or
                # Trends' defaults, fired. Keep it (rows.js paints the new rows' colour boxes)
                raise PreventUpdate
            fig, cols, note, step = self.figure_step(sw, shown)
            self.drawn_key, self.mp_cols, self.sent_sig = key, cols, sig
            self.preload()
            size_px = {"width": f"{fig.layout.width}px", "height": f"{fig.layout.height}px"}
            return (no_update if step else fig, no_update if step else size_px,
                    "; ".join(self.library_status(s)), note, self.cursor_info(s, sig),
                    {"view": self.eff_view, "on": {**active_in(s, self.eff_view), **self.rietveld_dims()}}, self.row_colours(s),
                    step or no_update)

        app.clientside_callback(ClientsideFunction("tplot", "step"), Output("fig_step_done", "data"),
                                Input("fig_step", "data"))
        app.clientside_callback(ClientsideFunction("tplot", "row_colours"), Output("row_colours_done", "data"),
                                Input("row_colours", "data"))

        app.clientside_callback(ClientsideFunction("tplot", "cursor"), Output("cursor_readout", "children"),
                                Input("graph", "hoverData"), Input("graph", "clickData"),
                                Input("cursor_info", "data"))
        app.clientside_callback(ClientsideFunction("tplot", "drag"), Output("drag_hook", "data"), Input("cursor_info", "data"))
        app.clientside_callback(ClientsideFunction("tplot", "click"), Output("mp_click", "data"), Input("graph", "clickData"),
                                State("cursor_info", "data"))

        app.clientside_callback(ClientsideFunction("tplot", "legend"), Output("leg_click", "data"),
                                Input("graph", "restyleData"), prevent_initial_call=True)

        @app.callback(Input("leg_click", "data"), prevent_initial_call=True)
        def legend_click(r):
            """A legend entry clicked on or off: kept for the drawings to come (the page shows this one so)."""
            specs = {lp.name: lp.spec for lp in ds.library(self.view_s)} if self.view_s else {}
            for g in (r or {}).get("on") or ():
                self.leg_off.pop(g, None)
            for g in (r or {}).get("off") or ():
                self.leg_off[g] = specs.get(g)

        # grey out the controls that do nothing in the view drawn (they stay usable and keep their
        # values for the views where they apply). No hover text of their own: the controls' own
        # hover texts say where they work.
        app.clientside_callback(ClientsideFunction("tplot", "dim"), Output("dim_done", "data"), Input("dim_state", "data"))

        @app.callback(Output("title", "placeholder"), Input("version", "data"), Input("pattern", "value"),
                      Input("title_file", "value"))
        def title_hint(_v, pattern, title_file):
            """The Title box shows the file name it stands for while it is blank."""
            return file_title(ds, {"pattern": pattern}) if is_on(title_file) else ""

    def row_colours(self, s):
        """The colours of the rows' colour boxes, {'mp' | 'lib': {row key: colour}}: the pattern list as last
        drawn, the entries list by lib_colors."""
        libc = lib_colors(self.ds, s, self.ds.library(s)) if lib_specs(s) else {}
        cols, tags = self.nmf.clusters.colours_and_tags(s) if self.nmf else ({}, {})
        return {"mp": {self.mp_key(k): c for k, c in {**cols, **self.mp_cols}.items()},
                "tag": {self.mp_key(k): t for k, t in tags.items()},
                "lib": {self.lib_key(sp): c for sp, c in libc.items()}}

    def fit_window(self, s, size):
        """The screen plot drawn for its real size: settings s with width_mm and height_mm set from
        the plot area's size in px (plot_size, sent by layout.js once a resize has settled), so
        fonts, lanes and peak labels are worked out for the size shown. Not with Show at export
        size, nor before the page has sent a size; exports never come through here."""
        self.fitted = bool(size and size.get("w") and size.get("h") and not is_on(s.get("export_size")))
        if not self.fitted:
            return s
        return dict(s, width_mm=max(size["w"], 200) / MM2PX, height_mm=max(size["h"], 150) / MM2PX)

    def figure_step(self, s, shown):
        """The drawing for the page: figure(s), and what to change in the figure the page has, or None
        when the page needs the new one whole: (figure, colours, note, step).
        Overlay and waterfall: showing another pattern changes only a few line widths or colours (and
        which curve lies on top), so just those are sent and tplot.step (callbacks.js) applies them;
        sending and drawing 80 patterns again takes a second or two. The step is worked out from the
        figure last sent whole (self.base), whatever steps came between; the page must still have that
        one (shown, its cursor_info, names it)."""
        multi, base = s.get("view") in ("overlay", "waterfall"), self.base
        key = self.draw_sig(s, None, step=True) if multi else None
        if multi and base and shown and shown.get("base") == base["id"] and key == base["key"]:
            fig, cols, note = self.figure(s, order=base["order"])
            step = style_step(base["parts"], figure_parts(fig)) if self.eff_view == s["view"] else None
            if step is not None:
                return fig, cols, note, dict(step, base=base["id"], top=self.mp_raised, lie=self.mp_lie, t=time.time())
        fig, cols, note = self.figure(s)
        self.base = None
        if multi and self.eff_view == s["view"]:
            self.base_n += 1
            self.base = {"id": f"{os.getpid()}-{self.base_n}", "key": key, "order": self.mp_order,
                         "parts": figure_parts(fig)}
        return fig, cols, note, None

    def draw_sig(self, s, ver, step=False):
        """What a drawing depends on, as a short text: the settings (Trends' own only in Trends), the
        data (version), and the pattern list's and Manipulate's state. step: without what changes when
        another pattern is shown (figure_step)."""
        import hashlib
        s = {k: v for k, v in s.items() if (s.get("view") == "trends" or not k.startswith("tr_"))
             and not (step and k in ("pattern", "phases", "colors"))}
        m, view = self.multi, s.get("view")
        files = [(f, os.path.getmtime(f)) for f in lib_specs(s) if is_tick_file(f) and os.path.isfile(f)]  # (Find peaks again)
        sel = self.mp_selected if not step and (view == "surface" or is_on(s.get("mp_focus"))) else ()
        what = (ver, sorted((k, repr(v)) for k, v in s.items()), sorted(m["off"]), sorted(m["hidden"]),
                sorted(m["scale"].items()), sorted(m["color"].items()), sorted(sel), self.mn_geo,
                sorted((k, sorted(v.items())) for k, v in self.manip.items()),
                self.nmf.sig() if self.nmf else None, files, None if step else self.labels)
        return hashlib.md5(repr(what).encode("utf-8")).hexdigest()

    def cursor_info(self, s, sig=None):
        """What the page's scripts need about the plot drawn (tplot.cursor, tplot.click and
        tplot.drag in callbacks.js): the x units shown, the pattern's axis and wavelength, the view,
        the waterfall steps and which pattern each trace or surface row is; None in trends (its x
        is not a diffraction axis)."""
        p = self.pattern_at(s.get("pattern"))
        if p is None or s.get("view") == "trends":
            return None
        key = self.mp_current(s.get("pattern"))
        m = self.mn_get(key)
        return {"sig": sig, "axis": p.axis, "base": self.base["id"] if self.base else None,
                # the move button (move.js): the shown pattern's list key, its shift and scale, and the
                # library entries' trace groups, which stay where they are
                "cur": self.mp_key(key), "still": [lp.name for lp in self.ds.library(s)],
                "mn": {"kind": m["kind"], "value": m[m["kind"]], "scale": self.multi["scale"].get(key, 1.0),
                       "geom": self.mn_geo[0], "radius": self.mn_geo[1], "ysc": s.get("yscale", "linear")}, "unit": s.get("xunit", "native") if p.axis != "other" else "native",
                "lam": p.lam or None, "wf": getattr(self, "wf", None),
                "multi": getattr(self, "eff_view", "single") in ("overlay", "waterfall", "surface"),
                "view": getattr(self, "eff_view", "single"),
                "traces": {str(i): self.mp_key(k) for i, k in getattr(self, "mp_trace_keys", {}).items()},
                # the list keys of the patterns drawn, in order (surface: the map's rows, bottom up), for
                # Shift-click blocks; surface: the rows' y and the number of map traces, for row clicks
                # (tplot.click in callbacks.js)
                "rows": ([self.mp_key(k) for k in self.surface["rows"]] if self.eff_view == "surface"
                         else [self.mp_key(k) for k in getattr(self, "mp_drawn", [])] or None),
                "rows_y": self.surface["y"] if self.eff_view == "surface" else None,
                "map_n": self.surface.get("map_n", 1) if self.eff_view == "surface" else None}
        # (eff_view is set by figure(), which the update callback runs before this)

    def sync_colour(self, key):
        """The colour box and its picker follow each other; a typed name shows as its hex in the picker."""

        @self.app.callback(Output(key, "value", allow_duplicate=True), Output(key + "_pick", "value"),
                           Input(key, "value"), Input(key + "_pick", "value"), prevent_initial_call=True)
        def _sync(text, picked):
            return colour_pair(text, picked, ctx.triggered_id == key + "_pick")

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


def _new_dash(**kw):
    """Dash(__name__, **kw), without dash's inspect.stack() (dash 4.5 calls it for the module that
    runs: it reads the source file of every frame, ~0.3-0.5 s at start on Windows): a frame walk
    giving the same name (the first module-level frame's __name__), while the app is made."""
    import dash.dash as dd
    old = getattr(dd, "get_caller_name", None)

    def caller_name():
        f = sys._getframe(1)
        while f is not None:
            if f.f_code.co_name == "<module>":
                return f.f_locals.get("__name__", "__main__")
            f = f.f_back
        return "__main__"
    if old is not None:
        dd.get_caller_name = caller_name
    try:
        return Dash(__name__, **kw)
    finally:
        if old is not None:
            dd.get_caller_name = old


def run_app(ds, st, port, open_browser, idle_exit=IDLE_EXIT_MIN, folder=None, rescan=False, files=None,
            url_file=None, session=None):
    """Make the app for ds with settings st, open the session zip if one was given, and serve it until it is
    stopped."""
    app = RietApp(ds, st, folder=folder, rescan=rescan, files=files)
    if session:                                   # a session zip on the command line
        print("topasaid_plotter: " + app.open_session(session))
    app.run(port, open_browser, idle_exit, url_file)


WARM_SCIPY_S = 4.0       # warm_up loads scipy this long after its figure (the page loads first)


def warm_up():
    """Run once in a background thread as the server starts: open a small made-up pattern and
    draw it, so the first file the user opens does not wait for what is loaded on first use
    (plotly's figure classes, then scipy for Find peaks and the backgrounds): 1-4 s on Windows,
    most of it opening ~1400 module files. Touches no app state; any failure only costs speed."""
    import tempfile
    try:
        import numpy as np
        with tempfile.TemporaryDirectory(prefix="tplot_warm_") as d:
            path = os.path.join(d, "warm_up.xy")
            x = np.arange(10.0, 30.0, 0.05)
            np.savetxt(path, np.column_stack([x, 100 + 50 * np.exp(-((x - 20) / 0.1) ** 2)]), fmt="%.4f")
            build_figure(Dataset(path, wavelength=1.5406), dict(DEFAULTS)).to_json()
        # then scipy, once the page has loaded: Find peaks needs it, and with it loaded each later
        # pattern's background is scipy's filter (0.6 ms for 5000 points, numpy's 12 ms: a folder
        # of many files); a file opened at start does not wait for it (peak_search)
        time.sleep(WARM_SCIPY_S)
        import scipy.signal  # noqa: F401  (loads scipy.ndimage too)
    except Exception:                                   # noqa: BLE001 - a warm-up only
        pass


def open_when_up(url, port, wait=60):
    """Open url in the browser once the server answers on port. Opened before that (a slow or busy
    computer), Chrome shows 'refused to connect' and retries only after 1, 5, then 30 s."""
    end = time.monotonic() + wait
    while time.monotonic() < end:
        try:
            socket.create_connection(("127.0.0.1", port), timeout=1).close()
            break
        except OSError:
            time.sleep(0.05)
    open_in_browser(url)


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
    """The first free port from start on (50 tried); SystemExit if none is."""
    for p in range(start, start + 50):
        with socket.socket() as s:
            try:
                s.bind(("127.0.0.1", p))
                return p
            except OSError:
                continue
    raise SystemExit("no free port found")


def main():
    """The command line: list, export, or start the app (the module's docstring has examples)."""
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
    ap.add_argument("--lib-dir", metavar="FILE", help=f"library file, full (pxrd_library.sqlite) or compressed (or its folder; default ${LIB_ENV}, else ~/topasaid/pxrd_library)")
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
        models = model_entries(a.inp)
        files = FileList([m["path"] for m in models], models.left)
        if not files:
            ap.error(f"several files: give {FIT_EXT} or pattern files (.xy, .xye, .raw ...)")
        skipped = len(a.inp) - len(files) - files.left
        if skipped:
            print(f"topasaid_plotter: {skipped} of the files given are not {FIT_EXT} or pattern files; left out")
        if files.left:
            print(f"topasaid_plotter: {left_text(files)}")
        a.inp = files[0]
    else:
        a.inp = a.inp[0] if a.inp else None
    session = None
    if a.inp and is_session(a.inp):                             # a session zip: opened once the app runs
        if a.export or a.html or a.list:
            ap.error("a session opens in the app only (no --export, --html or --list)")
        session, a.inp = os.path.abspath(a.inp), None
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
    if not a.inp and not (a.lib or a.sticks) and not folder and not session:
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
            st["tr_file"], st["tr_file_on"] = os.path.abspath(a.trends), True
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
            files=files, url_file=a.url_file, session=session)


if __name__ == "__main__":
    main()
