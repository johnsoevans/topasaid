"""RietApp's Multiple patterns part (a mixin of topasaid_plotter.RietApp): the pattern list of
the multi views (overlay, waterfall, surface, trends), its rows, ticks, scale boxes and colours,
the Multiple patterns panel and its callbacks, and right-clicks on the plot (untick).

Uses RietApp's state: self.multi (ticks, factors, colours), self.mp_keys, self.mp_cache,
self.mp_selected, self.picked (the Model list), self.ds, self.app.
"""

import os

import dash_bootstrap_components as dbc
from dash import ALL, ctx, html, Input, no_update, Output, State

from topasaid_plotter_figure import MP_PALETTES, MP_SOFT_CAP
from topasaid_plotter_data import Dataset, file_kind
from topasaid_plotter_ui import (_bar, _btn, _dim, _dropdown, _note, _num, _radio, _row, _section, _sub, _text, _tick, _tip,
                                 list_row, LIST_BOX, read_row_boxes, short_key, ends_style, view_options)


class MultiPatterns:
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

    def mp_items(self, load=False):
        """The pattern list: [{'key', 'path', 'label', 'pat'}], deleted ones left out. One item per
        pattern of each Model file (a .riet has one; a multi-range .raw one per range), or of the
        file shown when there is no list. load: read the patterns ('pat'; None for a file not
        needed yet: a .riet, .xy or .xye, which hold one pattern each; a .raw is read to count its
        ranges). Unreadable files are left out (mp_errors)."""
        ds, out, errs = self.ds, [], []
        files = self.mp_files()
        norm = lambda p: os.path.normcase(os.path.abspath(p))      # noqa: E731
        if not files:
            if ds.source:
                for k, p in enumerate(ds.patterns):
                    out.append({"key": f"{norm(ds.source)}|{k}", "path": ds.source, "label": p.name, "pat": p})
        else:
            for path in files:
                stem = os.path.splitext(os.path.basename(path))[0]
                one = file_kind(path) == "fit" or os.path.splitext(path)[1].lower() in (".xy", ".xye")
                if one and not load and norm(path) not in self.mp_cache:
                    out.append({"key": f"{norm(path)}|0", "path": path, "label": stem, "pat": None})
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
        mem, cap = self.multi, MP_SOFT_CAP                # new items ticked up to the soft cap
        ticked = sum(1 for it in out if it["key"] in mem["seen"] and it["key"] not in mem["off"])
        for it in out:
            if it["key"] not in mem["seen"]:
                mem["seen"].add(it["key"])
                if ticked >= cap:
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
        files = self.mp_files()
        if not files:
            return None, None
        norm = lambda p: os.path.normcase(os.path.abspath(p))      # noqa: E731
        left = {norm(it["path"]) for it in items if it["key"] not in gone_keys}
        models, _ = self.models_now()
        kept = [m for m in models if norm(m["path"]) in left]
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
        """The component key of a pattern-list row (mp_tick, mp_fac, mp_sw)."""
        return short_key(key, self.mp_keys)

    def mp_sel(self, ticks, facs, changed=()):
        """The rows' tick and scale boxes -> self.multi (read_row_boxes; 'off' holds the unticked)."""
        mem = self.multi
        read_row_boxes(ticks, facs, changed, self.mp_keys, mem["scale"], mem["off"].discard, mem["off"].add)

    def mp_rows(self, items, cur):
        """One row per pattern: tick box, colour swatch (set by the figure callback), name, scale."""
        rows = [list_row("mp", self.mp_key(it["key"]), it["label"], it["key"] not in self.multi["off"],
                         it["key"] == cur, scale=self.multi["scale"].get(it["key"], 1.0), title=it["path"])
                for it in items]
        return rows or _note("Open several files (Open… with Ctrl/Shift, or Open folder…), or a file "
                             "with several patterns (xdd or ranges).")

    def multi_section(self):
        """Multiple patterns: the pattern list and how overlay / waterfall / surface draw it."""
        st = self.st
        tip = lambda key, text, row: html.Div([row, _tip(key + "_box", text)], id=key + "_box")    # noqa: E731
        return _section(children=[
            _bar(_btn("Tick all", "mp_tick_all"), _btn("Tick 1 in", "mp_tick_nth"),
                 dbc.Input(id="mp_nth", type="number", min=1, step=1, value=2, debounce=True, size="sm",
                           style={"width": "48px"}),
                 _btn("Untick all", "mp_untick_all")),
            _tip("mp_invert", "select the rows that are not selected, and unselect the others (Ctrl+I, "
                 "Cmd+I on a Mac, with the mouse over the list): e.g. select the few to keep, invert, "
                 "then untick or delete the rest"),
            _tip("mp_tick_nth", "tick the first row and every nth after it (n: the box), untick the rows between: "
                 "the whole list, or only the selected rows when two or more are selected (Shift-click a block)"),
            html.Div(className="rp-grid2", children=[
                _btn("Invert selection", "mp_invert"), _btn("Delete unticked", "mp_del"),
                _btn("Colour selected…", "mp_colour_sel"), _btn("Auto colours", "mp_colour_auto")]),
            _dim("m_focus", html.Div(_tick("mp_focus", "grey all but shown and selected", st["mp_focus"]),
                                     id="mp_focus_box")),
            _tip("mp_focus_box", "every pattern pale grey except the one shown and the rows selected (Shift-click, "
                 "Ctrl-click, here or on the plot): overlay and waterfall draw those in Style's Observed and "
                 "Calculated colours (blue and red), none thicker; surface in the Colour palette, the rest on a "
                 "grey scale. Colours picked in the list still apply"),
            _tip("mp_del", "remove the unticked patterns from this list and the Model list (the files are not changed)"),
            _tip("mp_colour_sel", "one colour for every selected row (click a name, Shift-click or Ctrl-click more); "
                 "used by overlay and waterfall, and by Surface shading"),
            _tip("mp_colour_auto", "back to the Colour palette: the selected rows, or every row when none is selected"),
            html.Div(id="mp_note", className="rp-note"),
            html.Div(id="mp_rows", style=LIST_BOX,
                     title="click a name to show it; Shift-click selects a block, Ctrl-click one more; Esc clears. "
                           "Ticking a selected row's box, or picking a selected row's colour, sets them all"),
            _dim("m_show", tip("mp_show", "what each ticked pattern draws in Overlay and Waterfall: its Yobs "
                               "only, or its Yobs with its Ycalc as a solid line (fits only)",
                _row("Show", _radio("mp_show", [("obs", "Yobs"), ("calc", "Yobs + Ycalc")], st["mp_show"])))),
            _dim("m_calc", tip("mp_calc", "the colour of the Ycalc lines in Overlay and Waterfall (Show: Yobs + "
                               "Ycalc): red for all of them (red is then left out of the patterns' colours), or "
                               "each pattern's own colour",
                _row("Ycalc colour", _radio("mp_calc", [("red", "red"), ("same", "pattern's colour")],
                                            st["mp_calc"])))),
            _dim("m_pal", tip("mp_palette", "auto: distinct colours up to 9 patterns (10 when Ycalc is not red), "
                              "viridis above; surface: viridis unless a series is picked. With 'grey all but shown and "
                              "selected' ticked: not used in overlay and waterfall; in surface, the shown and selected rows",
                _row("Colour palette", _dropdown("mp_palette", st["mp_palette"] if st["mp_palette"] in dict(MP_PALETTES)
                                                 else "viridis", [{"label": l, "value": v} for v, l in MP_PALETTES])))),
            _dim("m_ticks", tip("mp_ticks", "off at start (quicker with many patterns); auto: each in waterfall, off in "
                "overlay and surface; shown pattern: its phases in lanes under the plot (choose them in Rietveld "
                "phases); each: every pattern's under its own baseline, waterfall only (height: Style's tick height)",
                _row("hkl ticks", _radio("mp_ticks", [("auto", "auto"), ("off", "off"), ("current", "shown pattern"),
                                                      ("each", "each (waterfall)")], st["mp_ticks"]), stack=True))),
            _dim("m_shade", tip("mp_shade", "surface: a see-through band in each row's picked colour (Colour "
                "selected… or the row's colour box); rows on auto colours are not shaded. Opacity 0-1",
                _row("Surface shading", _bar(_radio("mp_shade", [("off", "off"), ("on", "picked colours")], st["mp_shade"]),
                                     _num("mp_shade_alpha", st["mp_shade_alpha"], 0.05, "84px", before="α")),
                     stack=True))),
            _dim("m_norm", tip("mp_norm", "max: the same highest point; mean: the same mean intensity",
                _row("Normalise", _radio("mp_norm", [("none", "none"), ("max", "max"), ("area", "mean")],
                                         st["mp_norm"])))),
            _dim("m_step", tip("mp_offset", "y: % of the tallest pattern between neighbours; x: % of the x range each "
                "pattern sits right of the one below (negative: left), for a pseudo-3D look. Or drag on the plot "
                "with the middle mouse button (wheel) held down: the top pattern follows the mouse",
                _row("Waterfall step", _bar(_num("mp_offset", st["mp_offset"], 1, "88px", before="y", unit="%"),
                                            _num("mp_xoffset", st["mp_xoffset"], 0.5, "88px", before="x", unit="%"))))),
            _dim("m_names", tip("mp_labels", "auto: legend in overlay, at the right-hand end in waterfall",
                _row("Names", _radio("mp_labels", [("auto", "auto"), ("legend", "legend"), ("end", "at right"),
                                                   ("off", "off")], st["mp_labels"])))),
            _sub("Series"),
            _dim("m_order", tip("mp_var", "list order: as listed above. first / last number: a number in each file name "
                "(e.g. run_300K_0012: 300 first, 12 last) orders the patterns, spaces the waterfall and the surface "
                "rows by it",
                _row("Order by", _radio("mp_var", [("order", "list order"), ("first", "first number"),
                                                   ("last", "last number")], st.get("mp_var") or "order"), stack=True))),
            _dim("m_varname", _row("Its name", _text("mp_var_label", st.get("mp_var_label") or "",
                                                     placeholder="e.g. T (K)"))),
        ])

    def multi_callbacks(self):
        """Multiple patterns: the rows, Tick all / Untick all, and which views can be picked.
        (Delete unticked is in navigate: it can change the Model list and the file shown; the
        ticks and scales reach the figure in update.)"""
        app = self.app

        @app.callback(Output("mp_rows", "children"), Output("view", "options"),
                      Input("version", "data"), Input("pattern", "value"))
        def mp_list(_v, pidx):
            items = self.mp_items()
            return self.mp_rows(items, self.mp_current(pidx)), view_options(len(items))

        @app.callback(Output({"type": "mp_tick", "key": ALL}, "value", allow_duplicate=True),
                      Input("graph", "relayoutData"), State("view", "value"), prevent_initial_call=True)
        def mp_surface_zoom(rd, view):
            """Surface view: a box zoom over rows ticks just those patterns; double-click restores."""
            off = self.surface_pick(rd, view)
            if off is None:
                return [no_update] * len(ctx.outputs_list)
            self.multi["off"] = off
            return [[] if self.mp_keys.get(o["id"]["key"]) in off else ["on"] for o in ctx.outputs_list]

        @app.callback(Output("model", "value", allow_duplicate=True),
                      Output("pattern", "value", allow_duplicate=True),
                      Output({"type": "mp_tick", "key": ALL}, "value", allow_duplicate=True),
                      Input("mp_click", "data"), State("view", "value"), prevent_initial_call=True)
        def mp_click(c, view):
            """A right-click on the plot (rows.js; ctrl: true) unticks the pattern under the mouse
            (surface: the row). Other clicks select in the list (callbacks.js's click calls rows.js's
            _rpPick; a plain click shows through row_pick) and do not come here; a message without
            ctrl still shows the pattern."""
            ticks = ctx.outputs_list[2]
            key = self.mp_trace_keys.get(c.get("curve")) if c else None
            sf = self.surface
            if c and view == "surface" and self.eff_view == "surface" \
                    and isinstance(c.get("curve"), int) and c["curve"] < sf.get("map_n", 1) \
                    and sf["rows"] and isinstance(c.get("y"), (int, float)):   # the map (its traces first): nearest row
                key = sf["rows"][min(range(len(sf["y"])), key=lambda i: abs(sf["y"][i] - c["y"]))]
            if not key:
                return no_update, no_update, [no_update] * len(ticks)
            if c.get("ctrl"):
                self.multi["off"].add(key)
                self.surface["before"] = None
                return no_update, no_update, [[] if self.mp_keys.get(o["id"]["key"]) == key else no_update
                                              for o in ticks]
            it = next((i for i in self.mp_items() if i["key"] == key), None)
            if it is None:
                return no_update, no_update, [no_update] * len(ticks)
            k = int(key.rsplit("|", 1)[1])
            model = it["path"] if self.mp_files() else no_update
            return model, k, [no_update] * len(ticks)

        @app.callback(Output("model", "value", allow_duplicate=True),
                      Output("pattern", "value", allow_duplicate=True),
                      Input("row_pick", "data"), prevent_initial_call=True)
        def mp_row_pick(r):
            """A click on a row of the pattern list shows that pattern (rows.js)."""
            key = self.mp_keys.get(r.get("key")) if r and r.get("list") == "mp" else None
            it = next((i for i in self.mp_items() if i["key"] == key), None) if key else None
            if it is None:
                return no_update, no_update
            return (it["path"] if self.mp_files() else no_update), int(key.rsplit("|", 1)[1])

        @app.callback(Output("model", "value", allow_duplicate=True),
                      Output("pattern", "value", allow_duplicate=True),
                      Input("show_first", "n_clicks"), Input("show_last", "n_clicks"), prevent_initial_call=True)
        def mp_show_end(_f, _l):
            """|◀ / ▶| (show_first / show_last): the first or last pattern of the list, as a click on its row."""
            items = self.mp_items()
            if not items:
                return no_update, no_update
            it = items[0] if ctx.triggered_id == "show_first" else items[-1]
            return (it["path"] if self.mp_files() else no_update), int(it["key"].rsplit("|", 1)[1])

        @app.callback(Output("show_first_box", "style"), Output("show_last_box", "style"), Input("version", "data"))
        def mp_show_box(_v):
            style = ends_style(len(self.mp_items()))
            return style, style

        @app.callback(Output({"type": "mp_tick", "key": ALL}, "value", allow_duplicate=True),
                      Input("tick_range", "data"), prevent_initial_call=True)
        def mp_tick_range(r):
            """Ticking a box of a selected row in the pattern list: every selected row (rows.js)."""
            outs = ctx.outputs_list
            if not r or r.get("list") != "mp":
                return [no_update] * len(outs)
            sel, on = set(r.get("keys") or ()), bool(r.get("on"))
            self.surface["before"] = None
            for h in sel:
                key = self.mp_keys.get(h)
                if key:
                    (self.multi["off"].discard if on else self.multi["off"].add)(key)
            return [(["on"] if on else []) if o["id"]["key"] in sel else no_update for o in outs]

        @app.callback(Output({"type": "mp_tick", "key": ALL}, "value"),
                      Input("mp_tick_all", "n_clicks"), Input("mp_untick_all", "n_clicks"),
                      Input("mp_tick_nth", "n_clicks"), State("mp_nth", "value"),
                      prevent_initial_call=True)
        def mp_tick_all(_a, _u, _n, nth):
            """Tick all, Untick all, and Tick 1 in n (mp_nth_ticks)."""
            trig = ctx.triggered_id
            self.surface["before"] = None           # a surface zoom's picks are no longer undone
            keys = [it["key"] for it in self.mp_items()]
            if trig == "mp_tick_nth":
                on, off = self.mp_nth_ticks(keys, nth)
            else:
                on, off = (set(keys), set()) if trig == "mp_tick_all" else (set(), set(keys))
            self.multi["off"] = (self.multi["off"] - on) | off
            out = []
            for o in ctx.outputs_list:
                k = self.mp_keys.get(o["id"]["key"])
                out.append(["on"] if k in on else [] if k in off else no_update)
            return out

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
