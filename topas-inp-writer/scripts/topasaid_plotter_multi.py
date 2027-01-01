"""RietApp's Multiple patterns part (a mixin of topasaid_plotter.RietApp): the pattern list of
the multi views (overlay, waterfall, surface, trends), its rows, ticks, scale boxes and colours,
the Multiple patterns panel and its callbacks, and right-clicks on the plot (untick).

Uses RietApp's state: self.multi (ticks, factors, colours), self.mp_keys, self.mp_cache,
self.mp_selected, self.picked (the Model list), self.ds, self.app.
"""

import math
import os
import re
import threading
import time

import dash_bootstrap_components as dbc
from dash import ClientsideFunction, ctx, html, Input, no_update, Output, set_props, State
from dash.exceptions import PreventUpdate

from topasaid_plotter_figure import MP_SOFT_CAP
from topasaid_plotter_data import Dataset, file_kind, FileList, left_count
from read_riet import fnum
from topasaid_plotter_ui import (_bar, _btn, _dim, _fold, _num, _radio, _row, _section, _text, _tick, _tip,
                                 LIST_BOX, short_key, ends_style, view_options)

# the Outputs of a callback that changes the pattern list's ticks or scales: it returns mp_changed()
MP_OUT = [Output("mp_state", "data", allow_duplicate=True), Output("mp_rev", "data", allow_duplicate=True)]


class MultiPatterns:
    """The Multiple patterns part of RietApp: the pattern list (ticks, scales, colours, deleting), the patterns
    read for overlay, waterfall and surface, and the panel's callbacks. State: self.multi, self.mp_cache,
    self.mp_keys."""
    # ---- Multiple patterns ----------------------------------------------------------------------
    def mp_files(self):
        """The Model list's files when it has two or more, else [] (the file shown is the list)."""
        models, _ = self.models_now()
        return [m["path"] for m in models] if len(models) > 1 else []

    def mp_load(self, path):
        """The patterns of a listed file: the file shown's own, else read once and kept (re-read when
        it changes)."""
        ds = self.ds
        if ds.kind != "inp" and ds.source and os.path.normcase(ds.source) == os.path.normcase(os.path.abspath(path)):
            return ds.patterns
        key = os.path.normcase(os.path.abspath(path))
        d = self.mp_cache.get(key)
        if d is None:
            d = self.mp_cache[key] = Dataset(path, ds.wavelength, ds.lib_dir)
        elif d.changed():
            d.reload()
        return d.patterns

    def preload(self):
        """Read the Model list's other files in a thread, so the first Overlay, Waterfall or Surface
        does not wait for them. Each file is read without the app's lock (held only to keep it).
        Not .raw: one read_pattern cannot read goes through tc.exe."""
        if self.preloading is not None and self.preloading.is_alive():
            return
        norm = lambda p: os.path.normcase(os.path.abspath(p))      # noqa: E731
        want = lambda: [p for p in self.mp_files() if norm(p) not in self.mp_cache                    # noqa: E731
                        and (file_kind(p) == "fit" or os.path.splitext(p)[1].lower() in (".xy", ".xye"))]
        todo, ds = want(), self.ds
        if not todo:
            return

        def work():
            if len(todo) > 50:                          # its filter makes each file's background ~10x faster
                try:                                    # (peak_search uses it once it is loaded)
                    import scipy.ndimage  # noqa: F401
                except ImportError:
                    pass
            for path in todo:
                time.sleep(0.005)                       # the page's own calls go first
                try:
                    d = Dataset(path, ds.wavelength, ds.lib_dir)
                except Exception:                       # noqa: BLE001 - mp_items says so when it is needed
                    continue
                with self.lock:
                    if path not in self.mp_files():     # another list has been opened
                        return
                    self.mp_cache.setdefault(norm(path), d)
        self.preloading = threading.Thread(target=work, daemon=True, name="preload")
        self.preloading.start()

    def mp_items(self, load=False):
        """The pattern list: [{'key', 'path', 'label', 'pat'}], deleted ones left out. One item per
        pattern of each Model file (a .riet has one; a multi-range .raw one per range), or of the
        file shown when there is no list. load: read the patterns ('pat'; None for a file not
        needed yet: a .riet, .xy or .xye, which hold one pattern each; a .raw is read to count its
        ranges). Unreadable files are left out (mp_errors)."""
        ds, out, errs = self.ds, [], []
        files = self.mp_files()
        norm = lambda p: os.path.normcase(os.path.abspath(p))      # noqa: E731
        shown = norm(ds.source) if ds.source and ds.kind != "inp" else None
        if not files:
            if ds.source:
                for k, p in enumerate(ds.patterns):
                    out.append({"key": f"{norm(ds.source)}|{k}", "path": ds.source, "label": p.name, "pat": p})
        else:
            for path in files:
                stem = os.path.splitext(os.path.basename(path))[0]
                one = file_kind(path) == "fit" or os.path.splitext(path)[1].lower() in (".xy", ".xye")
                if one and not load and norm(path) != shown:       # as read last: no look at the file (100 ms for 1000)
                    d = self.mp_cache.get(norm(path))
                    pats = d.patterns if d is not None else [None]
                    out.append({"key": f"{norm(path)}|0", "path": path, "label": stem, "pat": pats[0] if pats else None})
                    continue
                try:
                    pats = self.mp_load(path)
                except Exception as e:                  # noqa: BLE001 - listed in the note
                    errs.append(f"{os.path.basename(path)}: {e}")
                    continue
                for k, p in enumerate(pats):
                    out.append({"key": f"{norm(path)}|{k}", "path": path, "pat": p,
                                "label": stem if len(pats) == 1 else f"{stem} · {p.name}"})
        self.mp_errors = errs
        hidden = self.multi["hidden"]
        out = [it for it in out if it["key"] not in hidden]
        for it in out:
            self.mn_apply(it["pat"], it["key"])           # Manipulate's shift
        # new items ticked up to the soft cap: a new list evenly (1 in n), files added later in order
        mem, cap = self.multi, MP_SOFT_CAP
        every = 1 if mem["seen"] else max(math.ceil(len(out) / cap), 1)
        ticked = sum(1 for it in out if it["key"] in mem["seen"] and it["key"] not in mem["off"])
        for i, it in enumerate(out):
            if it["key"] not in mem["seen"]:
                mem["seen"].add(it["key"])
                if ticked >= cap or i % every:
                    mem["off"].add(it["key"])
                else:
                    ticked += 1
        return out

    def mp_delete(self, keys=None):
        """Drop patterns from the list: keys (a row's ✕, Delete this), else the unticked ones
        (Delete unticked). A file with none left leaves the Model list and is not listed again by
        Rescan folder; the file shown, if it goes, is replaced by the next one left. Returns (file to
        open or None, status message or None)."""
        mem, items = self.multi, self.mp_items()
        gone_keys = set(keys) if keys is not None else mem["off"]
        gone = [it for it in items if it["key"] in gone_keys]
        if not gone:
            return None, ("No unticked patterns to delete" if keys is None else None)
        if len(gone) == len(items):
            return None, ("Every pattern is unticked: tick the ones to keep first" if keys is None
                          else "That would empty the list: use New (the page icon in the top bar)")
        for it in gone:
            mem["hidden"].add(it["key"])
            mem["scale"].pop(it["key"], None)
            mem["color"].pop(it["key"], None)
            self.manip.pop(it["key"], None)
            self.lib_offs.pop(it["key"], None)
        self.labels[:] = [lb for lb in self.labels if lb["key"] not in mem["hidden"]]
        files = self.mp_files()
        if not files:
            return None, None
        norm = lambda p: os.path.normcase(os.path.abspath(p))      # noqa: E731
        left = {norm(it["path"]) for it in items if it["key"] not in gone_keys}
        models, _ = self.models_now()
        kept = FileList([m for m in models if norm(m["path"]) in left], left_count(models))
        self.picked["gone"] |= {norm(m["path"]) for m in models if norm(m["path"]) not in left}
        self.picked["models"] = kept                # the folder is kept: Rescan folder goes on
        own = norm(self.ds.model_file or "")
        if own not in left:                         # the next file left after the one shown
            paths = [norm(m["path"]) for m in models]
            i = paths.index(own) if own in paths else 0
            after = [m for m in models[i:] + models[:i] if norm(m["path"]) in left]
            return after[0]["path"], None
        return None, None

    def mp_reset(self):
        """A new list (New, an open that replaces the list): forget the old list's
        ticks, scales, colours and deletions, which are kept by file path and would otherwise
        come back on files of the same name (a sequential run writing its .riet files again)."""
        m = self.multi
        for k in ("off", "hidden", "seen"):
            m[k].clear()
        m["scale"].clear()
        m["color"].clear()
        self.manip.clear()
        self.lib_offs.clear()
        self.labels.clear()
        self.mp_sent = None
        self.colours.unticked, self.colours.new_list = set(), True
        self.mp_selected = set()
        self.surface["before"] = None

    def pattern_key(self, i, listed=None):
        """The list key of pattern i of the file shown (as mp_current gives it). listed: whether
        the Model list has two or more files (mp_files), when the caller knows it already."""
        ds = self.ds
        p = ds.patterns[i] if 0 <= i < len(ds.patterns) else None
        if ds.kind == "inp" and p is not None and p.file and (bool(self.mp_files()) if listed is None else listed):
            return f"{os.path.normcase(os.path.abspath(p.file))}|0"
        return f"{os.path.normcase(os.path.abspath(ds.source or ''))}|{i}"

    def pattern_options(self):
        """The Pattern drop-down: the file shown's patterns, less those deleted from the list."""
        hidden, listed = self.multi["hidden"], bool(self.mp_files())
        return [{"label": f"{i + 1}: {p.name}", "value": i} for i, p in enumerate(self.ds.patterns)
                if self.pattern_key(i, listed) not in hidden]

    def mp_current(self, pidx):
        """Key of the pattern Model / Pattern show (drawn thicker in overlay and waterfall)."""
        ds = self.ds
        p = self.pattern_at(pidx)
        return self.pattern_key(ds.patterns.index(p) if p in ds.patterns else 0)

    def mp_key(self, key):
        """The page's key of a pattern-list row (its data-key)."""
        return short_key(key, self.mp_keys)

    def mp_state(self):
        """The rows' state for the page (patterns.js): the keys ticked, the scales, the pattern shown, and
        the last edit counted from each open page (mp_edited). n: the later of two is the one that holds."""
        mem, key = self.multi, self.mp_key
        return {"n": time.time(), "on": [key(it["key"]) for it in self.mp_items() if it["key"] not in mem["off"]],
                "scale": {key(k): f for k, f in mem["scale"].items()}, "cur": self.mp_cur and key(self.mp_cur),
                "ack": dict(self.mp_ack)}

    def mp_changed(self):
        """After a callback changed ticks or scales: (mp_state, mp_rev), for its Outputs MP_OUT. mp_rev
        makes what depends on them (the plot, NMF's notes, Manipulate's boxes) run again."""
        return self.mp_state(), time.time()

    def mp_edit(self, page, edits):
        """The page's edits ([{'seq', 'keys', 'on' or 'scale'}]; those counted already are skipped) into
        self.multi: 'off' holds the unticked, 'scale' the factors other than 1."""
        mem, done = self.multi, self.mp_ack.get(page, 0)
        for e in edits:
            if e["seq"] <= done:
                continue
            done = e["seq"]
            keys = [self.mp_keys[h] for h in e["keys"] if h in self.mp_keys]
            if "on" in e:
                (mem["off"].difference_update if e["on"] else mem["off"].update)(keys)
                if len(keys) > 1:
                    self.surface["before"] = None       # a surface zoom's picks are no longer undone
            f = fnum(e.get("scale"))
            for k in keys if "scale" in e else ():
                if f is None or f <= 0 or f == 1:
                    mem["scale"].pop(k, None)
                else:
                    mem["scale"][k] = f
        self.mp_ack[page] = done

    def multi_section(self):
        """Multiple patterns: the pattern list and how overlay / waterfall / surface draw it."""
        st = self.st
        tip = lambda key, text, row: html.Div([row, _tip(key + "_box", text)], id=key + "_box")    # noqa: E731
        return _section(children=[
            _fold("mp_select", "Select patterns", children=[
            _bar(_btn("Tick all", "mp_tick_all"), _btn("Tick 1 in", "mp_tick_nth"),
                 dbc.Input(id="mp_nth", type="number", min=1, step=1, value=2, debounce=True, size="sm",
                           style={"width": "48px"}),
                 _btn("Untick all", "mp_untick_all"), cls="rp-fill"),
            html.Div(className="rp-grid2", children=[_btn("Tick names", "mp_tick_names"),
                 dbc.Input(id="mp_names", type="text", placeholder="e.g. bank5 or *_300K_*", size="sm",
                           style={"minWidth": "0"})]),
            _tip("mp_tick_names", "Tick the patterns whose name holds the text in the box, and untick the rest "
                 "(Enter in the box does the same).\n"
                 "bank5 or *bank5*: every name with bank5 in it. bank5*: names that start with it. "
                 "* is any text and ? any one character; capitals do not matter.\n"
                 "Several, separated by commas: names that match any of them."),
            _tip("mp_invert", "Swap the selection: the selected rows become unselected and the others selected. "
                 "Shortcut: Ctrl+I (Cmd+I on a Mac) with the mouse over the list.\n"
                 "e.g. select the few to keep, invert, then untick or delete the rest."),
            _tip("mp_tick_nth", "Tick the first row and every nth row after it (n: the box beside), and untick the "
                                "rows between. Works on the whole list, or only on the selected rows when two or "
                                "more are selected (Shift-click to select a block). Speeds up waterfall plots."),
            html.Div(className="rp-grid2", children=[
                _btn("Invert selection", "mp_invert"), _btn("Delete unticked", "mp_del"),
                _btn("Colour selected…", "mp_colour_sel"), _btn("Auto colours", "mp_colour_auto")]),
            _tip("mp_del", "Remove the unticked patterns from this list and from the Model list. The files are "
                 "not changed."),
            _tip("mp_colour_sel", "Give every selected row one colour (click a name, then Shift-click or "
                 "Ctrl-click for more). Used by overlay and waterfall, and by Surface shading."),
            _tip("mp_colour_auto", "Clear the colours picked by hand, for the selected rows (every row when none is "
                                   "selected). They go back to those set under Colours and shading."),
            html.Div(id="mp_note", className="rp-note"),
            html.Div(id="mp_rows", style=LIST_BOX,
                     title="Click a name to show that pattern. Shift-click selects a block, Ctrl-click adds one "
                           "more, Esc clears the selection.\n"
                           "Ticking a selected row's box, or picking a selected row's colour, applies to every "
                           "selected row.")]),
            _fold("mp_display", "Display choices", children=[
            _dim("m_show", tip("mp_show", "What is shown in overlay and waterfall for fits: Yobs only, or Yobs with"
                                          " its Ycalc as a solid line.",
                _row("Show", _radio("mp_show", [("obs", "Yobs"), ("calc", "Yobs + Ycalc")], st["mp_show"])))),
            _dim("m_ticks", tip("mp_ticks", "off: no hkl ticks (quicker).\n"
                                            "auto: each pattern's ticks in waterfall; none in overlay and surface.\n"
                                            "shown pattern: the phases of the pattern shown, in lanes under the "
                                            "plot (choose the phases in Rietveld phases).\n"
                                            "each (waterfall): every pattern's ticks under its own baseline "
                                            "(height: hkl tick height in Display and style).",
                _row("hkl ticks", _radio("mp_ticks", [("auto", "auto"), ("off", "off"), ("current", "shown pattern"),
                                                      ("each", "each (waterfall)")], st["mp_ticks"]), stack=True))),
            _dim("m_step", tip("mp_offset", "The waterfall's spacing.\n"
                "y: the gap between neighbours, as % of the tallest pattern.\n"
                "x: how far each pattern sits to the right of the one below, as % of the x range (negative: to "
                "the left), for a pseudo-3D look.\n"
                "Or drag on the plot with the middle mouse button (the wheel) held down: the top pattern follows "
                "the mouse.",
                _row("Waterfall step", _bar(_num("mp_offset", st["mp_offset"], 1, "88px", before="y", unit="%"),
                                            _num("mp_xoffset", st["mp_xoffset"], 0.5, "88px", before="x", unit="%"))))),
            _dim("m_names", tip("mp_labels", "Where the pattern names go. auto: a legend in overlay; at the "
                                "right-hand end of each pattern in waterfall.",
                _row("Names", _radio("mp_labels", [("auto", "auto"), ("legend", "legend"), ("end", "at right"),
                                                   ("off", "off")], st["mp_labels"]))))]),
            self.colours.section(),
            _fold("mp_order", "Series order", children=[
            _dim("m_order", tip("mp_var", "list order: as in the pattern list box.\n"
                                          "first / last number: a number in each file name (e.g. run_300K_0012: 300"
                                          " is the first, 12 the last) orders the patterns and spaces the waterfall"
                                          " and surface rows.",
                _row("Order by", _radio("mp_var", [("order", "list order"), ("first", "first number"),
                                                   ("last", "last number")], st.get("mp_var") or "order"), stack=True))),
            _dim("m_varname", _row("Its name", _text("mp_var_label", st.get("mp_var_label") or "",
                                                     placeholder="e.g. T (K)")))]),
        ])

    def multi_callbacks(self):
        """Multiple patterns: the rows, Tick all / Untick all, and which views can be picked.
        (Delete unticked is in navigate: it can change the Model list and the file shown; the
        ticks and scales reach the figure in update.)"""
        app = self.app

        @app.callback(Output("mp_data", "data"), Output("mp_state", "data"), Output("view", "options"),
                      Input("version", "data"), Input("pattern", "value"))
        def mp_list(_v, pidx):
            """The rows' names, sent when the list has changed, and their state. The page draws them
            (patterns.js): nothing here is a Dash component per row, which costs the page seconds."""
            items, self.mp_cur = self.mp_items(), self.mp_current(pidx)
            sig = [(it["key"], it["label"]) for it in items]
            if sig == self.mp_sent:             # the page has these very rows
                return no_update, self.mp_state(), no_update
            self.mp_sent = sig
            return {"rev": time.time(), "rows": [[self.mp_key(it["key"]), it["label"], it["path"]] for it in items],
                    "empty": "Open several files (Open… with Ctrl/Shift, or Open folder…), or a file "
                             "with several patterns (xdd or ranges)."}, self.mp_state(), view_options(len(items))

        app.clientside_callback(ClientsideFunction("tplot", "pattern_list"), Output("mp_done", "data"),
                                Input("mp_data", "data"), Input("mp_state", "data"))

        @app.callback(*MP_OUT, Input("mp_edit", "data"), prevent_initial_call=True)
        def mp_edited(e):
            """Tick and scale boxes changed on the page (patterns.js)."""
            if not e:
                raise PreventUpdate
            self.mp_edit(e["page"], e["edits"])
            return self.mp_changed()

        @app.callback(*MP_OUT, Input("graph", "relayoutData"), State("view", "value"), prevent_initial_call=True)
        def mp_surface_zoom(rd, view):
            """Surface view: a box zoom over rows ticks just those patterns; double-click restores."""
            off = self.surface_pick(rd, view)
            if off is None:
                raise PreventUpdate
            self.multi["off"] = off
            return self.mp_changed()

        @app.callback(Output("model", "value", allow_duplicate=True),
                      Output("pattern", "value", allow_duplicate=True),
                      *MP_OUT, Input("mp_click", "data"), State("view", "value"), prevent_initial_call=True)
        def mp_click(c, view):
            """A right-click on the plot (rows.js; ctrl: true) unticks the pattern under the mouse
            (surface: the row). Other clicks select in the list (callbacks.js's click calls rows.js's
            _rpPick; a plain click shows through row_pick) and do not come here; a message without
            ctrl still shows the pattern."""
            key = self.mp_trace_keys.get(c.get("curve")) if c else None
            sf = self.surface
            if c and view == "surface" and self.eff_view == "surface" \
                    and isinstance(c.get("curve"), int) and c["curve"] < sf.get("map_n", 1) \
                    and sf["rows"] and isinstance(c.get("y"), (int, float)):   # the map (its traces first): nearest row
                key = sf["rows"][min(range(len(sf["y"])), key=lambda i: abs(sf["y"][i] - c["y"]))]
            if not key:
                raise PreventUpdate
            if c.get("ctrl"):
                self.multi["off"].add(key)
                self.surface["before"] = None
                return no_update, no_update, *self.mp_changed()
            it = next((i for i in self.mp_items() if i["key"] == key), None)
            if it is None:
                raise PreventUpdate
            k = int(key.rsplit("|", 1)[1])
            model = self.model_id(it["path"]) if self.mp_files() else no_update
            return model, k, no_update, no_update

        @app.callback(Output("model", "value", allow_duplicate=True),
                      Output("pattern", "value", allow_duplicate=True),
                      Input("row_pick", "data"), prevent_initial_call=True)
        def mp_row_pick(r):
            """A click on a row of the pattern list shows that pattern (rows.js)."""
            key = self.mp_keys.get(r.get("key")) if r and r.get("list") == "mp" else None
            it = next((i for i in self.mp_items() if i["key"] == key), None) if key else None
            if it is None:
                return no_update, no_update
            return (self.model_id(it["path"]) if self.mp_files() else no_update), int(key.rsplit("|", 1)[1])

        @app.callback(Output("model", "value", allow_duplicate=True),
                      Output("pattern", "value", allow_duplicate=True),
                      Input("show_first", "n_clicks"), Input("show_last", "n_clicks"), prevent_initial_call=True)
        def mp_show_end(_f, _l):
            """|◀ / ▶| (show_first / show_last): the first or last pattern of the list, as a click on its row."""
            items = self.mp_items()
            if not items:
                return no_update, no_update
            it = items[0] if ctx.triggered_id == "show_first" else items[-1]
            return (self.model_id(it["path"]) if self.mp_files() else no_update), int(it["key"].rsplit("|", 1)[1])

        @app.callback(Output("show_first_box", "style"), Output("show_last_box", "style"), Input("version", "data"))
        def mp_show_box(_v):
            style = ends_style(len(self.mp_items()))
            return style, style

        @app.callback(*MP_OUT, Input("mp_tick_all", "n_clicks"), Input("mp_untick_all", "n_clicks"),
                      Input("mp_tick_nth", "n_clicks"), Input("mp_tick_names", "n_clicks"),
                      Input("mp_names", "n_submit"), Input("tool_tick_all", "n_clicks"), State("mp_nth", "value"), State("mp_names", "value"),
                      prevent_initial_call=True)
        def mp_tick_all(_a, _u, _n, _b, _e, _t, nth, names):
            """Tick all (the button, or the icon above the plot), Untick all, Tick 1 in n (mp_nth_ticks) and Tick names (mp_name_ticks)."""
            trig = ctx.triggered_id
            if trig in ("mp_tick_names", "mp_names"):
                items = self.mp_items()
                on = self.mp_name_ticks(items, names)
                set_props("mn_status", {"children": f"{len(on)} of {len(items)} patterns ticked (names with {names.strip()})"
                                        if on else f"No pattern's name matches {names.strip()}: ticks not changed"
                                        if (names or "").strip(" ,") else "Type part of a name in the box first"})
                if not on:
                    raise PreventUpdate
            self.surface["before"] = None           # a surface zoom's picks are no longer undone
            keys = [it["key"] for it in self.mp_items()]
            if trig in ("mp_tick_names", "mp_names"):
                off = set(keys) - on
            elif trig == "mp_tick_nth":
                on, off = self.mp_nth_ticks(keys, nth)
            else:
                on, off = (set(keys), set()) if trig in ("mp_tick_all", "tool_tick_all") else (set(), set(keys))
            self.multi["off"] = (self.multi["off"] - on) | off
            return self.mp_changed()

    @staticmethod
    def mp_name_ticks(items, names):
        """Tick names: the keys of the patterns whose list name matches any of the comma-separated
        names (* and ? as wildcards; without them, any name holding the text); capitals ignored."""
        pats = [p.strip().lower() for p in (names or "").split(",") if p.strip()]
        pats = [p if "*" in p or "?" in p else f"*{p}*" for p in pats]
        pats = [re.compile(".*".join(".".join(map(re.escape, q.split("?"))) for q in p.split("*")), re.S) for p in pats]
        return {it["key"] for it in items if any(p.fullmatch(it["label"].lower()) for p in pats)}

    def mp_nth_ticks(self, keys, nth):
        """Tick 1 in n: (keys to tick, keys to untick). The rows are the selected ones when two or
        more are selected (the others are left as they are), else the whole list, in list order;
        the first of them is ticked, then every nth, the rest unticked."""
        try:
            n = max(int(nth or 2), 1)
        except (TypeError, ValueError):
            n = 2
        sel = [k for k in keys if k in self.mp_selected]
        rows = sel if len(sel) > 1 else keys
        on = {k for i, k in enumerate(rows) if i % n == 0}
        return on, set(rows) - on

    def surface_pick(self, rd, view):
        """Surface view: a box zoom ticks the patterns whose rows it covers (and unticks the others);
        undoing the zoom (double-click) ticks again the ones it unticked. Returns the new 'off' set,
        or None for no change. Overlay and waterfall then show the same patterns."""
        sf = self.surface
        if view != "surface" or not rd or not sf["rows"]:
            return None
        ax = sf["axis"]
        if any(k == "autosize" or k.endswith(".autorange") or
               (k.endswith(".range") and isinstance(v, list)) for k, v in rd.items()):
            if sf["before"] is None:
                return None
            off, sf["before"] = sf["before"], None
            return off
        if ax + ".range[0]" not in rd:
            return None
        a, b = sorted((rd[ax + ".range[0]"], rd[ax + ".range[1]"]))
        ys = sf["y"] or list(range(len(sf["rows"])))
        rows = ([i for i, y in enumerate(ys) if a <= y <= b]
                or [min(range(len(ys)), key=lambda i: abs(ys[i] - (a + b) / 2))])
        if sf["before"] is None:
            sf["before"] = set(self.multi["off"])
        keep = {sf["rows"][i] for i in rows}
        return (set(self.multi["off"]) | set(sf["rows"])) - keep
