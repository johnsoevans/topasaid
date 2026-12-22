"""The TopasAId plotter's page (a mixin of RietApp): the layout (top bar, icon rail, side panels,
status area, plot, manual), the Open / import, Display, Phases and Style panels, and the page's
own callbacks (mostly clientside: tplot.* in topasaid_plotter_assets/callbacks.js)."""
from dash import ClientsideFunction, dcc, html, Input, Output, State
import dash_bootstrap_components as dbc

from read_riet import FIT_EXT
from topasaid_plotter_figure import file_title, fmt_esd, is_on, PRESETS
from topasaid_plotter_trends import trends_section
from topasaid_plotter_ui import (_arrow, _bar, _btn, _check, _colour, _dim, _dropdown, _note, _num, _radio, _row,
                                 _section, _sub, _text, _tick, _tip, FONTS, list_row, LIST_BOX, manual_text, NARROW,
                                 PANEL_KEYS, PANELS, pattern_box_style, PHASE_SHOW, RESCAN_S, RESCAN_SETTLE_S,
                                 short_key, ends_style, SMALL, STATUS_SOURCES, STOP_ROUND_T, view_options)


class Page:
    """The page and its core panels; the other panels come from the mixins' *_section methods."""

    def page_now(self):
        """The layout for a page load (Dash calls this each time), under the lock."""
        with self.lock:
            return self.page()

    def page(self):
        """The page: the top bar; the icon rail, one side panel at a time (with the status area
        under it), the plot filling the rest, the manual beside it when open; the stores."""
        # nothing open: Open / import; a session opened: its panel
        first = self.start.get("panel") or ("display" if self.ds.source else "files")
        return html.Div(id="app_root", className="rp-app", children=[
            self.top_bar(),
            html.Div(className="rp-main", children=[
                self.rail(first),
                html.Div(id="side_panel", className="rp-side", children=[
                    html.Div(className="rp-panels", children=self.panels(first)),
                    self.status_area()]),
                html.Div(id="plot_area", className="rp-plot", children=[
                    html.Div(id="cursor_readout", className="rp-readout",
                             title="the point under the mouse in 2θ, d and Q; click two points to measure "
                                   "between them (a third click starts again). Overlay and waterfall: Shift-click a pattern "
                                   "to show it, Ctrl-click to select it in the list. Surface: click a row to show it, "
                                   "Shift-click / Ctrl-click to select more. Right-click a pattern to untick it. The wheel pans x "
                                   "(away: to the left) and Shift + wheel zooms x (away: narrower)"),
                    dcc.Graph(id="graph", config={"displaylogo": False, "responsive": False,
                                                  "toImageButtonOptions": {"format": "svg"}}),
                    # nothing open (and nothing else to draw): where to start
                    html.Div(id="empty_card", className="rp-empty", style=self.empty_style(self.st.get("view"), self.st.get("lib_ids")),
                             children=[html.I(className="bi bi-folder2-open"),
                                       html.Div("Open a file or folder", className="rp-empty-title"),
                                       html.Div("a refinement (.inp, .riet), a pattern (.xy, .xye, .raw), a "
                                                "folder of them, or a saved session (.zip)", className="rp-note"),
                                       _bar(_btn("Open…", "empty_open", primary=True),
                                            _btn("Open folder…", "empty_open_dir"),
                                            _btn("Open session…", "empty_open_session"))])]),
                self.help_panel()]),
            dcc.Store(id="cursor_info"),
            dcc.Store(id="drag_hook"),
            dcc.Store(id="mp_click"),
            dcc.Store(id="tick_range"),
            dcc.Store(id="row_pick"),
            dcc.Store(id="row_delete"),
            dcc.Store(id="colour_range"),
            dcc.Store(id="mp_selection"),
            dcc.Store(id="dim_state"),
            dcc.Store(id="plot_size"),                  # the plot area's size in px (layout.js)
            dcc.Store(id="panel_state", data={"keys": PANEL_KEYS, "active": first, "open": True}),
            dcc.Store(id="theme_done"),
            dcc.Store(id="session_reload"),             # a session opened: the page reloads to show it
            dcc.Store(id="session_reload_done"),
            dcc.Store(id="version", data=0),
            dcc.Store(id="zoom", data=self.st.get("zoom")),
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

    def top_bar(self):
        """One row: the name and 'Models:' over the rail and panel (the colon at the plot's left
        edge); the Model stepper (|◀ ◀ model ▶ ▶|; one file open: its name) with the Pattern
        stepper; Delete this (✕) and New; the View buttons on the right."""
        ds, st = self.ds, self.st
        pat_opts = self.pattern_options()
        n_items = len(self.mp_items())
        model_opts, model_val, model_style, note = self.model_state()
        step_box = lambda *c: html.Div(list(c), className="rp-step")      # noqa: E731
        ends = ends_style(n_items)
        return html.Div(id="topbar", className="rp-top", children=[
            # the name over the rail and the side panel, a line where the panel ends; 'Models:'
            # starts at the plot's left edge
            html.Div(className="rp-lead", children=html.Span(
                [html.Span("TopasAId", className="rp-brand-main"), html.Span("Plotter", className="rp-brand-sub")],
                className="rp-brand")),
            html.Span("Models:" if model_style.get("display") != "none" else "File:", id="nav_label",
                      className="rp-navlab"),
            html.Div(className="rp-nav", children=[
                html.Span(_arrow("show_first", "|◀", "first pattern of the list (Multiple patterns)"),
                          id="show_first_box", style=ends),
                html.Div(id="model_box", style=model_style, children=step_box(
                    _arrow("model_prev", "◀", "previous model (←)"),
                    html.Div(dcc.Dropdown(id="model", options=model_opts, value=model_val, clearable=False,
                                          optionHeight=40, style=SMALL), className="rp-model-dd"),
                    _arrow("model_next", "▶", "next model (→)"))),
                # one file open: its name, where the Model drop-down would be (plotter.css hides it beside one)
                html.Span(ds.label, id="ds_label", className="rp-file"),
                html.Div(id="pattern_box", style=pattern_box_style(len(pat_opts)), children=step_box(
                    _arrow("pattern_prev", "◀", "previous pattern (← when only one model is open)"),
                    html.Div(dcc.Dropdown(id="pattern", options=pat_opts,
                                          value=min(st["pattern"], len(pat_opts) - 1),
                                          clearable=False, style=SMALL), className="rp-pattern-dd"),
                    _arrow("pattern_next", "▶", "next pattern (→ when only one model is open)"))),
                html.Span(_arrow("show_last", "▶|", "last pattern of the list"), id="show_last_box",
                          style=ends)]),
            html.Div(id="model_note", children=note, style={"display": "none"}),    # model_box's hover text
            html.Div(className="rp-clear", children=[
                dbc.Button(html.I(className="bi bi-x-lg"), id="model_clear_one", size="sm", color="secondary",
                           outline=True, className="rp-icon-btn"),
                dbc.Tooltip("Delete this: take the pattern shown off the Model and pattern lists (the file is not "
                            "changed); the next one is shown", target="model_clear_one", placement="bottom",
                            delay={"show": 300, "hide": 0}, className="rp-tip"),
                dbc.Button(html.I(className="bi bi-file-earmark"), id="model_clear", size="sm",
                           color="secondary", outline=True, className="rp-icon-btn"),
                dbc.Tooltip("New: clear all patterns, the library entries, peak lists and search, and start "
                            "again from Open / import (the files are not changed)", target="model_clear",
                            placement="bottom", delay={"show": 300, "hide": 0}, className="rp-tip")]),
            html.Div(className="rp-grow"),
            html.Span("Views:", className="rp-navlab"),
            html.Div(id="view_box",
                     title="Single: the pattern shown, with its phases; Overlay / Waterfall: the ticked "
                           "patterns of Multiple patterns, the one shown drawn thicker; Surface: the ticked "
                           "patterns as a 2D map (x across, one row each, intensity as colour), the one shown "
                           "outlined; Trends: a grid of refined values (wt%, cell, Rwp, ...) of the ticked fits "
                           "or a results file (with nothing open: a results file), set up under Trends",
                     children=dbc.RadioItems(
                         id="view", value=st.get("view") or "single", className="btn-group btn-group-sm rp-seg",
                         inputClassName="btn-check", labelClassName="btn btn-outline-secondary",
                         labelCheckedClassName="active", options=view_options(n_items))),
        ])

    def empty_style(self, view, lib_ids):
        """The empty-plot card: shown with no file open, no library entries listed and not Trends
        (which can plot a results file with nothing open)."""
        show = not self.ds.source and view != "trends" and not (lib_ids or "").strip()
        return {} if show else {"display": "none"}

    def rail(self, first):
        """The icon rail: a button per panel (the working ones at the top, the occasional ones at the
        bottom), the light / dark toggle and Help (the manual beside the plot)."""
        def btn(key, icon, tip, on=False):
            return [html.Button(html.I(className="bi bi-" + icon), id="rail_" + key,
                                className="rp-rail-btn" + (" active" if on else "")),
                    dbc.Tooltip(tip, target="rail_" + key, placement="right", delay={"show": 300, "hide": 0})]
        top = [c for k, t, i, low in PANELS if not low for c in btn(k, i, t, k == first)]
        low = [c for k, t, i, low in PANELS if low for c in btn(k, i, t, k == first)]
        return html.Div(id="rail", className="rp-rail", children=[
            *top, html.Div(className="rp-grow"), *low,
            *btn("theme", "circle-half", "Switch light/dark"),
            *btn("help", "question-circle", "Help: the manual, beside the plot"),
            # the status line while the panel is hidden: busy while a job runs (status.js); opens the panel
            html.Button(html.I(className="bi bi-chat-left-text"), id="rail_status", className="rp-rail-btn",
                        style={"display": "none"}),
            dbc.Tooltip(id="rail_status_tip", children="Status: open the panel", target="rail_status",
                        placement="right", delay={"show": 300, "hide": 0})])

    def status_area(self):
        """Under the side panel: a running scoring job (its progress, Stop and Stop after this round)
        and one status line, the newest message of any source; a click on the line lists the
        messages so far (status.js). Each source keeps its own element (STATUS_SOURCES, hidden
        here), so one job's message never wipes out another's."""
        return html.Div(id="status_area", className="rp-status", children=[
            html.Div(id="job_box", className="rp-job", style={"display": "none"}, children=[
                html.Div(id="job_label", className="rp-job-label"),
                dbc.Progress(id="job_prog", value=0, striped=True, animated=True, className="rp-prog"),
                _bar(_btn("Stop", "lib_stop"), _btn("Stop after this round", "lib_stop_round"))]),
            _tip("lib_stop", "stop scoring (the list is left as it was)"),
            _tip("lib_stop_round", STOP_ROUND_T),
            html.Div(id="status_line", className="rp-status-line", title="click: the messages so far"),
            html.Div(id="status_hist", className="rp-status-hist"),
            html.Div(className="rp-status-src", children=[html.Div(id=i) for i in STATUS_SOURCES])])

    def panels(self, first):
        """Every side panel, built once (the inactive ones hidden): its title and its section."""
        body = {"files": self.open_section, "display": self.display_section, "multi": self.multi_section,
                "peaks": self.peaks_section, "search": self.library_section, "phases": self.phases_section,
                "trends": lambda: trends_section(self.st), "save": self.save_section,
                "rietveld": self.rietveld_section, "style": self.style_section}
        return [html.Div(id="panel_" + k, className="rp-panel", style=None if k == first else {"display": "none"},
                         children=[html.Div(title, className="rp-panel-title"), body[k]()])
                for k, title, _, _ in PANELS]

    def page_callbacks(self):
        """What the page does by itself, in the browser (callbacks.js): one panel at a time (a
        click on the active icon hides the panel; a view change or New picks one), the manual,
        light / dark, the top bar's label and hover text, AsLS greying, the empty-plot card's
        buttons; and, on the server, whether that card shows."""
        app, keys = self.app, PANEL_KEYS
        app.clientside_callback(ClientsideFunction("tplot", "panel"),
                                *[Output("panel_" + k, "style") for k in keys],
                                *[Output("rail_" + k, "className") for k in keys],
                                Output("side_panel", "className"), Output("panel_state", "data"),
                                Output("rail_status", "style"),
                                *[Input("rail_" + k, "n_clicks") for k in keys], Input("rail_status", "n_clicks"),
                                Input("view", "value"), Input("model_clear", "n_clicks"), State("panel_state", "data"),
                                prevent_initial_call=True)
        app.clientside_callback(ClientsideFunction("tplot", "clear_text"), Output("lib_query", "value"),
                                Input("model_clear", "n_clicks"), prevent_initial_call=True)   # New: the search too
        app.clientside_callback(ClientsideFunction("tplot", "help"), Output("help_panel", "style"),
                                Output("rail_help", "className"), Input("rail_help", "n_clicks"),
                                Input("help_close", "n_clicks"), State("help_panel", "style"),
                                prevent_initial_call=True)
        app.clientside_callback(ClientsideFunction("tplot", "theme_sync"), Output("theme", "value"),
                                Output("theme_sw", "value"), Input("rail_theme", "n_clicks"), Input("theme_sw", "value"),
                                State("theme", "value"), prevent_initial_call=True)
        app.clientside_callback(ClientsideFunction("tplot", "theme_page"), Output("theme_done", "data"),
                                Input("theme", "value"))
        app.clientside_callback(ClientsideFunction("tplot", "model_title"), Output("model_box", "title"),
                                Input("model_note", "children"))
        app.clientside_callback(ClientsideFunction("tplot", "nav_label"), Output("nav_label", "children"),
                                Input("model_box", "style"), prevent_initial_call=True)
        app.clientside_callback(ClientsideFunction("tplot", "asls_dim"), Output("asls_row", "className"),
                                Input("bkg_est", "value"))

        app.clientside_callback(ClientsideFunction("tplot", "click_other"), Output("empty_card", "title"),
                                Input("empty_open", "n_clicks"), Input("empty_open_dir", "n_clicks"),
                                Input("empty_open_session", "n_clicks"), prevent_initial_call=True)

        @app.callback(Output("empty_card", "style"), Input("version", "data"), Input("view", "value"),
                      Input("lib_ids", "value"))
        def empty_card(_v, view, lib_ids):
            return self.empty_style(view, lib_ids)

    def open_section(self):
        return _section([
            _bar(_btn("Open…", "open_btn", primary=True),
                 _text("open_path", None, placeholder="or paste a file or folder path, Enter", w="auto",
                       className="flex-grow-1")),
            _tip("open_btn", "a refinement (.inp or " + FIT_EXT + "), pattern or stick file; Ctrl/Shift-click to "
                 "pick several " + FIT_EXT + " or stick files"),
            _bar(_btn("Open folder…", "open_dir"), _check("open_sub", "include subfolders", self.start["sub"])),
            _tip("open_dir", "list every " + FIT_EXT + " file in a folder in the Model list (no " + FIT_EXT
                 + " files there: its .xy, .xye and .raw patterns)"),
            html.Div(_check("open_add", "add to the Model list (don't replace it)", False), id="open_add_box"),
            _tip("open_add_box", "ticked: Open, Open folder and a pasted path add their files to the Model list "
                 "already there, so fits from different folders can be stepped through and compared "
                 "together; unticked: they replace it"),
            _sub("Keep up to date"),
            _bar(_btn("Refresh", "refresh"), _tick("watch", "auto-reload on change", True)),
            _tip("refresh", "read the file shown again (and, after Open folder…, list the folder again)"),
            _bar(_btn("Rescan folder", "rescan_btn"), _tick("rescan", "auto-rescan on change", self.start["rescan"])),
            _tip("rescan_btn", f"after Open folder…: add the new {FIT_EXT} (or pattern) files in that folder (its "
                 "top level only) to the end of the Model list; the file shown stays. Patterns you deleted are "
                 f"not listed again. Auto-rescan: every {RESCAN_S:g} s, a file joining once TOPAS has finished "
                 f"writing it (unchanged for {RESCAN_SETTLE_S:g} s), e.g. during a sequential refinement"),
            self.session_open_section(),
        ])

    def display_section(self):
        st = self.st
        show = [("calc", "calc"), ("diff", "diff"), ("bkg", "bkg"),    # hkl ticks, sticks: Rietveld phases
                ("legend", "legend"), ("legend_ocd", "ob/ca/di in legend"), ("pie", "pie"), ("stats", "Rwp"),
                ("subs", "formula subscripts"), ("cumchi2", "cumulative χ²")]
        pair = lambda a, b, step: _bar(_num(a, st[a], step, NARROW), html.Span("to"),   # noqa: E731
                                       _num(b, st[b], step, NARROW))
        return _section([
            _dim("xunit", _row("X axis", _radio("xunit", [("native", "native"), ("d", "d"), ("Q", "Q")],
                                                st["xunit"]))),
            _dim("yscale", _row("Y scale", _radio("yscale", [("linear", "lin"), ("sqrt", "sqrt"), ("log", "log")],
                                                  st["yscale"]))),
            _dim("auto_y", _tick("auto_y", "Y max = Yobs max in view (zoom rescales)", st["auto_y"])),
            _dim("obs", _row("Observed", _radio("obs_mode", [("points", "points"), ("crosses", "crosses"),
                                                             ("line", "line"), ("off", "off")], st["obs_mode"]))),
            _dim("show", _row("Plot options", dbc.Checklist(
                id="show", value=[v for v in st["show"] if v not in PHASE_SHOW], inline=True, className="rp-checks",
                options=[{"label": l, "value": v} for v, l in show]), stack=True)),
            _dim("diff", _row("Difference", _radio("diff_mode", [("raw", "Yobs−Ycalc"), ("sigma", "Δ/σ")],
                                                   st["diff_mode"]))),
            _dim("bkg", _row("Background", _radio("bkg_mode", [("include", "include"), ("subtract", "subtract")],
                                                  st["bkg_mode"]))),
            _dim("bkg:2", html.Div(id="bkg_est_box", children=[
                _row("Bkg model", _radio("bkg_est", [("asls", "AsLS"), ("rolling", "rolling")], st["bkg_est"])),
                html.Div(id="asls_row", children=_row("AsLS", _bar(
                    _num("bkg_width", st["bkg_width"], 0.5, "96px", before="smooth"),
                    _num("bkg_p", st["bkg_p"], 0.005, "84px", before="p"), cls="rp-nowrap")))])),
            _tip("bkg_est_box", "the background of plain data files (.xy, .xye, .raw); a Rietveld fit uses TOPAS's "
                 "refined background. AsLS: a smooth curve kept under the peaks; smooth = the shortest "
                 "wiggle it can follow, in degrees (larger = stiffer), p = how far it is kept under (0.001 lower, 0.1 "
                 "follows peaks). Rolling: 10th percentile in a 2° window. Tick bkg under Plot options to see it."),
            _dim("stick", _row("Stick height", _radio("stick_mode", [("peak", "peak top"),
                                                                     ("intensity", "I_after_scale_pks")],
                                                      st["stick_mode"]))),
            _dim("mag", _row("Magnify", _bar(_num("mag_f", st["mag_f"], 1, "70px", before="×"),
                                             _num("mag_x", st["mag_x"], 1, "104px", before="above x")))),
            _dim("xrange", _row("X range", pair("x_min", "x_max", 1))),
            _dim("yrange", _row("Y range", pair("y_min", "y_max", 10))),
        ])

    def phases_section(self):
        st = self.st
        modes = [("none", "none"), ("lines", "lines"), ("shaded", "lines + shading"), ("fill", "shading only"),
                 ("stacked", "stacked (by wt%)"), ("stacked_fill", "stacked, shading only")]
        return _section([
            _dim("ph_show", _row("Show", dbc.Checklist(id="show_ph", value=[v for v in st["show"] if v in PHASE_SHOW],
                                                       inline=True, className="rp-checks",
                                                       options=[{"label": "hkl ticks", "value": "ticks"},
                                                                {"label": "sticks", "value": "sticks"}]))),
            _dim("ph_mode", _row("Phases as", _dropdown("phase_mode", st["phase_mode"],
                                                      [{"label": l, "value": v} for v, l in modes]))),
            _dim("ph_rows", _sub("Include and colour"),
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

    def style_section(self):
        st = self.st
        dark = st.get("theme") == "dark"
        pt = lambda key, step, w="92px": _num(key, st[key], step, w, unit="pt")      # noqa: E731
        return _section([
            # the Theme setting (light | dark) is the hidden box; the switch and the rail's toggle set it
            html.Div(id="theme_box", children=[_tick("theme_sw", "Dark theme", dark),
                                               dcc.Input(id="theme", type="hidden", value="dark" if dark else "light")]),
            _tip("theme_box", "light (the default) or dark, for the plot and this page (also the rail's ◐ "
                 "icon). Exports stay light unless 'export dark' (Save / Export) is ticked. Saved with Save as "
                 "my defaults."),
            html.Div(_tick("export_size", "Show at export size", st.get("export_size")), id="export_size_box"),
            _tip("export_size_box", "on: the plot is drawn at Width × Height below, as it is exported (scroll to "
                 "see it all); off: drawn to fill the space beside the panel, redrawn when the window changes. "
                 "Exports always use Width × Height."),
            _row("Preset", _dropdown("preset", st["preset"], [{"label": k, "value": k} for k in PRESETS])),
            _row("Size", _bar(_num("width_mm", st["width_mm"], 1, "86px", unit="mm"), html.Span("×"),
                              _num("height_mm", st["height_mm"], 1, "86px", unit="mm"))),
            _sub("Text"),
            _row("Font", _dropdown("font_family", st["font_family"], FONTS)),
            _row("Titles", pt("font_pt", 0.5)),
            _row("Axis numbers", pt("tick_pt", 0.5)),
            _row("Legend", pt("legend_pt", 0.5)),
            _row("Title", _text("title", st["title"],
                                placeholder=file_title(self.ds, st) if is_on(st.get("title_file")) else "")),
            html.Div(_tick("title_file", "file name as title when blank", st.get("title_file")),
                     id="title_file_box", className="rp-indent"),
            _tip("title_file_box", "a blank Title shows the name of the .riet (or pattern) file plotted"),
            _row("X label", _text("xlabel", st["xlabel"])),
            _row("Y label", _text("ylabel", st["ylabel"])),
            _sub("Lines and markers"),
            _row("Lines", pt("line_pt", 0.05)),
            _row("Markers", pt("marker_pt", 0.1)),
            _dim("st_stick", _row("Stick width", pt("stick_pt", 0.1))),
            _dim("st_alpha", _row("Shade alpha", _num("fill_alpha", st["fill_alpha"], 0.05))),
            _row("Box width", pt("frame_pt", 0.25)),
            _sub("Panels and hkl ticks"),
            _dim("st_ticks",
                 _row("hkl ticks", _radio("tick_layout", [("lanes", "lane per phase"), ("single", "one lane")],
                                          st["tick_layout"])),
                 _note("Refined phases and PXRD library entries always have lanes of their own."),
                 _row("hkl tick height", _num("tick_h", st["tick_h"], 0.1, "92px", unit="×")),
                 _row("hkl tick width", pt("tickline_pt", 0.1))),
            _dim("st_diffh", _row("Diff height", _num("diff_h", st["diff_h"], 0.1, "92px", unit="×"))),
            _note("Heights are multipliers of the automatic lane and difference-panel sizes."),
            _sub("Legend and pie"),
            _dim("st_legend",
                 _row("Legend", _dropdown("legend_pos", st["legend_pos"],
                                          ["top-right", "top-left", "outside-right", "bottom"])),
                 _row("Legend line", _bar(_num("legend_len_pt", st["legend_len_pt"], 1, "118px", unit="pt long"),
                                          _num("legend_line_pt", st["legend_line_pt"], 0.5, "122px", unit="pt thick")),
                      stack=True)),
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

    @staticmethod
    def help_panel():
        """The manual (docs/topasaid_plotter_manual.md), beside the plot; the rail's Help icon
        shows and hides it (tplot.help)."""
        return html.Div(id="help_panel", className="rp-help", style={"display": "none"}, children=[
            html.Div([html.B("TopasAId plotter manual"),
                      html.Button("Close", id="help_close", className="btn btn-sm btn-outline-secondary")],
                     className="rp-help-head"),
            _note("Claude can explain anything here too: ask it about the TopasAId plotter."),
            dcc.Markdown(manual_text(), link_target="_blank")])
