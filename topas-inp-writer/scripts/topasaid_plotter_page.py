"""The TopasAId plotter's page (a mixin of RietApp): the layout (top bar, icon rail, side panels,
status area, plot, manual), the Open / import, Display, Phases and Style panels, and the page's
own callbacks (mostly clientside: tplot.* in topasaid_plotter_assets/callbacks.js)."""
from dash import ClientsideFunction, dcc, html, Input, Output, State
import dash_bootstrap_components as dbc

from read_riet import FIT_EXT
from topasaid_plotter_figure import DEFAULTS, file_title, fmt_esd, is_on, MM2PX, PRESETS
from topasaid_plotter_trends import trends_section
from topasaid_plotter_ui import (_arrow, _bar, _btn, _check, _colour, _dim, _dropdown, _fold, _note, _num, _radio, _row,
                                 _section, _sub, _text, _tick, _tip, FOLDS, FONTS, list_row, LIST_BOX, manual_sections,
                                 NARROW, PANEL_KEYS, PANEL_TIPS, PANELS, pattern_box_style, PHASE_SHOW, RAIL_DELAY,
                                 RESCAN_S, RESCAN_SETTLE_S,
                                 short_key, ends_style, SMALL, STATUS_SOURCES, STOP_ROUND_T, TIP_DELAY, VIEWS,
                                 TIP_TRIGGER, view_options)

# The view switch (Single ... Trends): tabs on the top bar's lower edge, the chosen one open into
# the plot (plotter.css: .rp-tabbed, .rp-tabs).


VIEW_PAGE = """<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>@TITLE@</title>
<style>html, body { margin: 0; height: 100%; overflow: hidden; font: 14px Arial, sans-serif; }</style>
<script src="../plotly.js"></script></head><body><div id="plot"></div><script>
var last = null, busy = false, box = document.getElementById("plot");
// at the start, and again when the tab is gone back to: drawn only when something has changed
async function draw() {
  if (busy) { return; }
  busy = true;
  try {
    var r = await fetch("../viewfig/@VIEW@?w=" + innerWidth + "&h=" + innerHeight, {cache: "no-store"});
    var text = await r.text();
    if (!r.ok) { throw new Error(text); }
    if (text !== last) {
      var f = JSON.parse(text);
      document.body.style.background = f.layout.paper_bgcolor || "#fff";
      if (last === null) { box.textContent = ""; }
      last = text;
      await Plotly.react(box, f.data, f.layout, {displaylogo: false});
      if (location.hash.length > 1) {        // the zoom on the plotter's page (viewtabs.js), once
        var z = JSON.parse(decodeURIComponent(location.hash.slice(1)));
        history.replaceState(null, "", location.pathname);
        await Plotly.relayout(box, z);
      }
    }
  } catch (e) { if (last === null) { box.textContent = e.message; } }     // (the plotter closed: the plot stays)
  busy = false;
}
draw();
window.addEventListener("focus", draw);
document.addEventListener("visibilitychange", function () { if (!document.hidden) { draw(); } });
</script></body></html>"""


class Page:
    """The page and its core panels; the other panels come from the mixins' *_section methods."""

    def page_now(self):
        """The layout for a page load (Dash calls this each time), under the lock."""
        with self.lock:
            self.mp_sent = None                 # a new page has no pattern rows yet
            return self.page()

    def page(self):
        """The page: the top bar; the icon rail, one side panel at a time (with the status area
        under it), the plot filling the rest, the manual beside it when open; the stores."""
        # nothing open: Open / import; a session opened: its panel; a file or folder opened (named on
        # the command line): the panel hidden, the plot the full width (a rail icon shows the panel)
        first = self.start.get("panel") or ("display" if self.ds.source else "files")
        shown = not self.ds.source or bool(self.start.get("panel"))
        return html.Div(id="app_root", className="rp-app", children=[
            self.top_bar(),
            html.Div(className="rp-main", children=[
                self.rail(first, shown),
                html.Div(id="side_panel", className="rp-side" + ("" if shown else " rp-hidden"), children=[
                    html.Div(className="rp-panels", children=self.panels(first)),
                    self.status_area()]),
                html.Div(id="plot_area", className="rp-plot", children=[
                    # the ruler (callbacks.js: window._rpRuler): on, clicks on the plot measure in every view
                    html.Div(className="rp-readrow", children=[
                        html.Button(html.I(className="bi bi-rulers"), id="ruler_btn", className="rp-ruler"),
                        dbc.Tooltip("Ruler: when active clicks on the plot measure instead of selecting patterns. "
                                    "Click two points; a third click starts again. Click the ruler again or press "
                                    "Esc to stop.\n"
                                    "In the single view clicks always measure; in any view, Alt-click measures.",
                                    target="ruler_btn", placement="bottom", delay=TIP_DELAY, trigger=TIP_TRIGGER,
                                    className="rp-tip"),
                        # the move button (move.js): on, a drag moves or scales the pattern shown
                        html.Button(html.I(className="bi bi-arrows-move"), id="move_btn", className="rp-ruler"),
                        dbc.Tooltip("Move: when active, dragging on the plot moves the pattern shown instead of "
                                    "zooming.\nSideways: its shift (zero or sample height, as chosen in Manipulate "
                                    "pattern). Up or down: its scale.\n"
                                    "The file is not changed. Click the button again or press Esc to stop.",
                                    target="move_btn", placement="bottom", delay=TIP_DELAY, trigger=TIP_TRIGGER,
                                    className="rp-tip"),
                        html.Div(id="cursor_readout", className="rp-readout",
                                 title="The point under the mouse, in 2θ, d and Q.\n"
                                       "Measure: click two points (a third click starts again). In overlay, "
                                       "waterfall and surface, turn the ruler on or Alt-click.\n"
                                       "Overlay, waterfall and surface: click a pattern to show and select it; "
                                       "Shift-click selects a block, Ctrl-click adds one. Right-click a pattern to "
                                       "untick it.\n"
                                       "Mouse wheel: pans x (roll away: to the left). Shift + wheel: zooms x (roll "
                                       "away: narrower)."),
                        # what Manipulate pattern has done to the pattern shown (mn_load)
                        html.Div(id="mn_applied", className="rp-applied")]),
                    dcc.Graph(id="graph", config={"displaylogo": False, "responsive": False,
                                                  "toImageButtonOptions": {"format": "svg"}})]),
                self.help_panel()]),
            self.database_popup(),
            dcc.Store(id="cursor_info"),
            dcc.Store(id="drag_hook"),
            dcc.Store(id="mp_click"),
            dcc.Store(id="tick_range"),
            dcc.Store(id="row_pick"),
            dcc.Store(id="row_delete"),
            dcc.Store(id="colour_range"),
            dcc.Store(id="mp_selection"),
            dcc.Store(id="dim_state"),
            dcc.Store(id="dim_done"),
            dcc.Store(id="row_colours"),                # the lists' colour boxes, painted by rows.js
            dcc.Store(id="row_colours_done"),
            dcc.Store(id="plot_size"),                  # the plot area's size in px (layout.js)
            dcc.Store(id="panel_state", data={"keys": PANEL_KEYS, "active": first, "open": shown}),
            dcc.Store(id="theme_done"),
            dcc.Store(id="session_reload"),             # a session opened: the page reloads to show it
            dcc.Store(id="session_reload_done"),
            dcc.Store(id="version", data=0),
            dcc.Store(id="zoom", data=self.st.get("zoom")),
            dcc.Store(id="lib_add"),
            dcc.Store(id="lib_scored"),
            dcc.Interval(id="lib_job_tick", interval=250, disabled=self.job is None),
            dcc.Store(id="mn_rev"),                     # Manipulate: a count, up at each change (set_props)
            dcc.Store(id="mn_key"),                     # ... the pattern its boxes show
            dcc.Store(id="mn_edited"),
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
        return html.Div(id="topbar", className="rp-top rp-tabbed", children=[
            # the name over the rail and the side panel, a line where the panel ends; 'Models:'
            # starts at the plot's left edge
            html.Div(className="rp-lead", children=html.Span(
                [html.Span("TopasAId", className="rp-brand-main"), html.Span("Plotter", className="rp-brand-sub")],
                className="rp-brand")),
            html.Span("Models:" if model_style.get("display") != "none" else "File:", id="nav_label",
                      className="rp-navlab"),
            html.Div(className="rp-nav", children=[
                # one file open: its name, after 'File:' and before |◀ (plotter.css hides it while the
                # Model drop-down shows: that names the file)
                html.Span(ds.label, id="ds_label", className="rp-file"),
                html.Span(_arrow("show_first", "|◀", "First pattern in the Multiple patterns list"),
                          id="show_first_box", style=ends),
                html.Div(id="model_box", style=model_style, children=step_box(
                    _arrow("model_prev", "◀", "Previous model (←)"),
                    html.Div(dcc.Dropdown(id="model", options=model_opts, value=model_val, clearable=False,
                                          optionHeight=40, style=SMALL), className="rp-model-dd"),
                    _arrow("model_next", "▶", "Next model (→)"))),
                html.Div(id="pattern_box", style=pattern_box_style(len(pat_opts)), children=step_box(
                    _arrow("pattern_prev", "◀", "Previous pattern (← when only one model is open)"),
                    html.Div(dcc.Dropdown(id="pattern", options=pat_opts,
                                          value=min(st["pattern"], len(pat_opts) - 1),
                                          clearable=False, style=SMALL), className="rp-pattern-dd"),
                    _arrow("pattern_next", "▶", "Next pattern (→ when only one model is open)"))),
                html.Span(_arrow("show_last", "▶|", "Last pattern in the Multiple patterns list"), id="show_last_box",
                          style=ends)]),
            html.Div(id="model_note", children=note, style={"display": "none"}),    # model_box's hover text
            html.Div(className="rp-clear", children=[
                dbc.Button(html.I(className="bi bi-x-lg"), id="model_clear_one", size="sm", color="secondary",
                           outline=True, className="rp-icon-btn"),
                dbc.Tooltip("Remove pattern and show the next one.", target="model_clear_one", placement="bottom",
                            delay=TIP_DELAY, trigger=TIP_TRIGGER, className="rp-tip"),
                dbc.Button(html.I(className="bi bi-file-earmark"), id="model_clear", size="sm",
                           color="secondary", outline=True, className="rp-icon-btn"),
                dbc.Tooltip("New: clear everything.", target="model_clear",
                            placement="bottom", delay=TIP_DELAY, trigger=TIP_TRIGGER, className="rp-tip")]),
            html.Div(className="rp-grow"),
            html.Div(id="view_box",
                     title="Single: one pattern and its phases.\n"
                           "Overlay / Waterfall: patterns ticked under Multiple patterns; select with (ctrl/shift) "
                           "click.\n"
                           "Surface: the ticked patterns as a 2D map (x across, one row per pattern, intensity as "
                           "colour); select with (ctrl/shift) click.\n"
                           "Trends: plots of refined values (wt%, cell, Rwp, ...) from the ticked fits or from a "
                           "results file.\n"
                           "Right-click a view: open a copy of it in a new tab (it is redrawn when you go back to it).",
                     children=dbc.RadioItems(
                         id="view", value=st.get("view") or "single",
                         className="rp-seg rp-tabs",
                         inputClassName="btn-check", labelClassName="btn btn-outline-secondary",
                         labelCheckedClassName="active", options=view_options(n_items))),
        ])

    def rail(self, first, shown=True):
        """The icon rail: a button per panel (the working ones at the top, the occasional ones at the
        bottom), the light / dark toggle and Help (the manual beside the plot)."""
        def btn(key, icon, tip, on=False):
            return [html.Button(html.I(className="bi bi-" + icon), id="rail_" + key,
                                className="rp-rail-btn" + (" active" if on else "")),
                    dbc.Tooltip(tip, target="rail_" + key, placement="right", delay=RAIL_DELAY, trigger=TIP_TRIGGER)]
        top = [c for k, t, i, low in PANELS if not low for c in btn(k, i, t, shown and k == first)]
        low = [c for k, t, i, low in PANELS if low for c in btn(k, i, t, shown and k == first)]
        return html.Div(id="rail", className="rp-rail", children=[
            *top, html.Div(className="rp-grow"), *low,
            *btn("theme", "circle-half", "Switch light / dark"),
            *btn("help", "question-circle", "Help: show the manual beside the plot"),
            # the status line while the panel is hidden: busy while a job runs (status.js); opens the panel
            html.Button(html.I(className="bi bi-chat-left-text"), id="rail_status", className="rp-rail-btn",
                        style={"display": "none"} if shown else {}),
            dbc.Tooltip(id="rail_status_tip", children="Status: open the panel", target="rail_status",
                        placement="right", delay=RAIL_DELAY, trigger=TIP_TRIGGER)])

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
            _tip("lib_stop", "Stop scoring asap. The list is left as it was."),
            _tip("lib_stop_round", STOP_ROUND_T),
            html.Div(id="status_line", className="rp-status-line", title="Click to see all the messages so far. Click again "
                                                                         "to hide."),
            html.Div(id="status_hist", className="rp-status-hist"),
            html.Div(className="rp-status-src", children=[html.Div(id=i) for i in STATUS_SOURCES])])

    def panels(self, first):
        """Every side panel, built once (the inactive ones hidden): its title and its section."""
        body = {"files": self.open_section, "display": self.display_section,
                "manip": self.manipulate_section, "multi": self.multi_section,
                "peaks": self.peaks_section, "search": self.library_section, "phases": self.phases_section,
                "trends": lambda: trends_section(self.st), "save": self.save_section,
                "rietveld": self.rietveld_section, "style": self.style_section,
                "settings": self.settings_section}
        if self.nmf:                                    # in development (topasaid_plotter_nmf.py)
            body["nmf"] = self.nmf.section
        return [html.Div(id="panel_" + k, className="rp-panel", style=None if k == first else {"display": "none"},
                         children=[html.Div(html.Span(title, id="ptitle_" + k), className="rp-panel-title"),
                                   _tip("ptitle_" + k, PANEL_TIPS[k]), body[k]()])
                for k, title, _, _ in PANELS]

    def page_callbacks(self):
        """What the page does by itself, in the browser (callbacks.js): one panel at a time (a
        click on the active icon hides the panel; a view change or New picks one), the manual,
        light / dark, the top bar's label and hover text, AsLS greying."""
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
        app.clientside_callback(ClientsideFunction("tplot", "clear_value"), Output("lib_nmax", "value"),
                                Input("model_clear", "n_clicks"), prevent_initial_call=True)   # and its n ≤ box
        app.clientside_callback(ClientsideFunction("tplot", "help"), Output("help_panel", "style"),
                                Output("rail_help", "className"), Input("rail_help", "n_clicks"),
                                Input("help_close", "n_clicks"), State("help_panel", "style"),
                                State("panel_state", "data"), prevent_initial_call=True)
        app.clientside_callback(ClientsideFunction("tplot", "theme_sync"), Output("theme", "value"),
                                Output("theme_sw", "value"), Input("rail_theme", "n_clicks"), Input("theme_sw", "value"),
                                State("theme", "value"), prevent_initial_call=True)
        app.clientside_callback(ClientsideFunction("tplot", "theme_page"), Output("theme_done", "data"),
                                Input("theme", "value"))
        app.clientside_callback(ClientsideFunction("tplot", "model_title"), Output("model_box", "title"),
                                Input("model_note", "children"))
        app.clientside_callback(ClientsideFunction("tplot", "nav_label"), Output("nav_label", "children"),
                                Input("model_box", "style"), prevent_initial_call=True)
        app.clientside_callback(ClientsideFunction("tplot", "fold_dots"),
                                *[Output("folddot_" + k, "style") for k in FOLDS],
                                *[Input(c, "value") for keys_ in FOLDS.values() for c in keys_],
                                State("preset", "value"), State("fold_base", "data"))
        app.clientside_callback(ClientsideFunction("tplot", "asls_dim"), Output("asls_row", "className"),
                                Input("bkg_est", "value"))

    def view_tab_routes(self):
        """A view in a browser tab of its own (the View names are links): a picture of it now, drawn for
        that tab's size, with Plotly's zoom, hover and legend but no panels. It uses the settings last
        drawn on the plotter's page and changes nothing there; going back to the tab (or F5) draws it again."""
        import plotly.io as pio
        from flask import request
        from plotly.offline import get_plotlyjs
        server, names = self.app.server, dict(VIEWS)

        @server.route("/_tplot/plotly.js")
        def view_plotlyjs():
            return server.response_class(get_plotlyjs(), mimetype="text/javascript",
                                         headers={"Cache-Control": "max-age=86400"})

        @server.route("/_tplot/view/<view>")
        def view_page(view):
            if view not in names:
                return "No such view", 404
            return VIEW_PAGE.replace("@TITLE@", f"{names[view]} – TopasAId").replace("@VIEW@", view)

        @server.route("/_tplot/viewfig/<view>")
        def view_fig(view):
            if view not in names:
                return "No such view", 404
            w, h = (min(max(request.args.get(k, d, type=int), 200), 10000) for k, d in (("w", 1200), ("h", 700)))
            with self.lock:
                if self.view_s is None:
                    return "Nothing drawn yet: open the plotter's page first, then press F5 here.", 409
                s = dict(self.view_s, view=view, export_size=False, width_mm=w / MM2PX, height_mm=h / MM2PX)
                fig = self.figure(s, show_sel=False)[0]
            fig.update_layout(uirevision=view)      # drawn again: a zoom made in that tab stays
            return server.response_class(pio.to_json(fig, validate=False), mimetype="application/json",
                                         headers={"Cache-Control": "no-store"})

    def open_section(self):
        return _section([
            _bar(_btn("Open…", "open_btn", primary=True),
                 _text("open_path", None, placeholder="or paste a file or folder path, Enter", w="auto",
                       className="flex-grow-1")),
            _tip("open_btn", "Open a refinement (.inp or " + FIT_EXT + "), a pattern or a stick file. Ctrl- or "
                 "Shift-click in the dialog to pick several."),
            _bar(_btn("Open folder…", "open_dir"), _check("open_sub", "include subfolders", self.start["sub"])),
            _tip("open_dir", "Open every " + FIT_EXT + " file in a folder in the Model list. If there are none, "
                 ".xy, .xye and .raw patterns are opened."),
            html.Div(_check("open_add", "add to the Model list (don't replace it)", False), id="open_add_box"),
            _tip("open_add_box", "Ticked: Add files to the Model list.\n"
                                 "Unticked: Replace the current models."),
            _sub("Keep up to date"),
            _bar(_btn("Refresh", "refresh"), _tick("watch", "auto-reload on change", True)),
            _tip("refresh", "Read the file shown again (after Open folder…, also read the folder again)."),
            _bar(_btn("Rescan folder", "rescan_btn"), _tick("rescan", "auto-rescan on change", self.start["rescan"])),
            _tip("rescan_btn", f"After Open folder…: add any new {FIT_EXT} (or pattern) files that have appeared in "
                 "the folder to the Model list. Patterns deleted are not added back.\n"
                 f"Auto-rescan: checks every {RESCAN_S:g} s and adds files (use for e.g. sequential refinements)."),
            self.session_open_section(),
        ])

    def display_section(self):
        st = self.st
        range_tip = "Blank: automatic. A zoom with the mouse fills the X boxes."
        show = [("calc", "calc"), ("diff", "diff"), ("bkg", "bkg"),    # hkl ticks, sticks: Rietveld phases
                ("legend", "legend"), ("legend_ocd", "ob/ca/di in legend"), ("pie", "pie"), ("stats", "Rwp"),
                ("subs", "formula subscripts"), ("cumchi2", "cumulative χ²")]
        pair = lambda a, b, step: _bar(_num(a, st[a], step, NARROW), html.Span("to"),   # noqa: E731
                                       _num(b, st[b], step, NARROW))
        return _section([
            _dim("xunit", html.Div(_row("X axis", _radio("xunit", [("native", "native"), ("d", "d"), ("Q", "Q")],
                                                         st["xunit"])), id="xunit_box")),
            _tip("xunit_box", "native: as measured (2θ or TOF)."),
            _dim("yscale", html.Div(_row("Y scale", _radio("yscale", [("linear", "lin"), ("sqrt", "sqrt"), ("log", "log")],
                                                           st["yscale"])), id="yscale_box")),
            _tip("yscale_box", "sqrt and log bring out weak peaks."),
            _dim("auto_y", html.Div(_tick("auto_y", "Y max = Yobs max in view (zoom rescales)", st["auto_y"]), id="auto_y_box")),
            _tip("auto_y_box", "Rescale y at each zoom, to the highest observed point shown."),
            _dim("obs", _row("Observed", _radio("obs_mode", [("points", "points"), ("crosses", "crosses"),
                                                             ("line", "line"), ("off", "off")], st["obs_mode"]))),
            _dim("show", html.Div(_row("Plot options", dbc.Checklist(
                         id="show", value=[v for v in st["show"] if v not in PHASE_SHOW], inline=True, className="rp-checks",
                         options=[{"label": l, "value": v} for v, l in show]), stack=True), id="show_box")),
            _tip("show_box", "ob/ca/di in legend: the observed, calculated and difference curves in the legend.\n"
                 "cumulative χ²: where in the pattern the misfit builds up."),
            _dim("diff", html.Div(_row("Difference", _radio("diff_mode", [("raw", "Yobs−Ycalc"), ("sigma", "Δ/σ")],
                                                            st["diff_mode"])), id="diff_box")),
            _tip("diff_box", "Δ/σ: the difference divided by its esd, with lines at ±3σ."),
            _dim("mag", html.Div(_row("Magnify", _bar(_num("mag_f", st["mag_f"], 1, "70px", before="×"),
                                                      _num("mag_x", st["mag_x"], 1, "104px", before="above x"))), id="mag_box")),
            _tip("mag_box", "Multiply everything above this x, to show weak peaks. Blank x: off."),
            _dim("xrange", html.Div(_row("X range", pair("x_min", "x_max", 1)), id="x_range_box")),
            _tip("x_range_box", range_tip),
            _dim("yrange", html.Div(_row("Y range", pair("y_min", "y_max", 10)), id="y_range_box")),
            _tip("y_range_box", range_tip),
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
            _dim("stick", html.Div(_row("Stick height", _radio("stick_mode", [("peak", "peak top"),
                                                                              ("intensity", "I_after_scale_pks")],
                                                               st["stick_mode"])), id="stick_box")),
            _tip("stick_box", "peak top: sticks as tall as the phase's curve.\n"
                 "I_after_scale_pks: sticks in proportion to each reflection's own intensity."),
            _dim("ph_mode", html.Div(_row("Phases as", _dropdown("phase_mode", st["phase_mode"],
                                                               [{"label": l, "value": v} for v, l in modes])), id="ph_mode_box")),
            _tip("ph_mode_box", "How each phase's contribution is drawn. stacked: one on top of another, up to Ycalc, "
                 "in order of wt%."),
            _dim("ph_rows", _sub("Include and colour"),
                 html.Div(id="phase_rows", style=LIST_BOX,
                          title="Tick a phase to draw it; click its colour box to pick a colour.\n"
                                "Click a name to select it, Shift-click to select a block, Ctrl-click to add one. "
                                "Ticking or colouring a selected row applies to every selected row.\n"
                                "Phases can also be turned on/off by clicking the legend.")),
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
            _tip("theme_box", "Light (the default) or dark, for the plot and this page; the rail's ◐ icon does "
                 "the same. Exports stay light unless 'export dark' is ticked (Save / Export). Kept by Save as "
                 "my defaults."),
            _row("Preset", _dropdown("preset", st["preset"], [{"label": k, "value": k} for k in PRESETS])),
            _row("Size", _bar(_num("width_mm", st["width_mm"], 1, "86px", unit="mm"), html.Span("×"),
                              _num("height_mm", st["height_mm"], 1, "86px", unit="mm"))),
            _fold("text", "Text", [
                _row("Font", _dropdown("font_family", st["font_family"], FONTS)),
                _row("Titles", pt("font_pt", 0.5)),
                _row("Axis numbers", pt("tick_pt", 0.5)),
                _row("Legend", pt("legend_pt", 0.5)),
                _row("Title", _text("title", st["title"],
                                    placeholder=file_title(self.ds, st) if is_on(st.get("title_file")) else "")),
                html.Div(_tick("title_file", "file name as title when blank", st.get("title_file")),
                         id="title_file_box", className="rp-indent"),
                _tip("title_file_box", "When Title is blank, show the name of the .riet (or pattern) file plotted."),
                _row("X label", _text("xlabel", st["xlabel"])),
                _row("Y label", _text("ylabel", st["ylabel"])),
            ]),
            _fold("lines", "Lines and markers", [
                _row("Lines", pt("line_pt", 0.05)),
                _row("Markers", pt("marker_pt", 0.1)),
                _dim("st_stick", _row("Stick width", pt("stick_pt", 0.1))),
                _dim("st_alpha", _row("Shade alpha", _num("fill_alpha", st["fill_alpha"], 0.05))),
                _row("Box width", pt("frame_pt", 0.25)),
            ]),
            _fold("hkl", "Panels and hkl ticks", [
                _dim("st_ticks",
                     _row("hkl ticks", _radio("tick_layout", [("lanes", "lane per phase"), ("single", "one lane")],
                                              st["tick_layout"])),
                     _note("Refined phases and PXRD library entries always have lanes of their own."),
                     _row("hkl tick height", _num("tick_h", st["tick_h"], 0.1, "92px", unit="×")),
                     _row("hkl tick width", pt("tickline_pt", 0.1))),
                _dim("st_diffh", _row("Diff height", _num("diff_h", st["diff_h"], 0.1, "92px", unit="×"))),
                _note("Heights are multipliers of the automatic lane and difference-panel sizes."),
            ]),
            _fold("legend", "Legend and pie", [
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
            ]),
            _fold("colours", "Plot Colours", [
                _dim("c_obs", _row("Observed", _colour("obs_color", st["obs_color"]))),
                _dim("c_calc", _row("Calculated", _colour("calc_color", st["calc_color"]))),
                _dim("c_diff", _row("Difference", _colour("diff_color", st["diff_color"]))),
                _dim("c_bkg", _row("Background", _colour("bkg_color", st["bkg_color"]))),
                _row("Outline box", _colour("frame_color", st["frame_color"])),
            ]),
            dcc.Store(id="fold_base", data={"groups": list(FOLDS.values()), "presets": PRESETS,
                                            "defaults": {c: DEFAULTS[c] for g in FOLDS.values() for c in g}}),
        ])

    @staticmethod
    def help_panel():
        """The manual (docs/topasaid_plotter_manual.md), beside the plot; the rail's Help icon
        shows and hides it (tplot.help), opening at the section of the panel showing. Its parts
        (manual_sections) are rendered one per block, ids man_top and man_<panel key>."""
        return html.Div(id="help_panel", className="rp-help", style={"display": "none"}, children=[
            html.Div([html.B("TopasAId plotter manual"),
                      html.Button("Close", id="help_close", className="btn btn-sm btn-outline-secondary")],
                     className="rp-help-head"),
            _note("Claude can explain anything here too: ask it about the TopasAId plotter."),
            *[html.Div(dcc.Markdown(md, link_target="_blank"), id=f"man_{key or 'top'}")
              for key, md in manual_sections()]])
