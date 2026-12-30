"""RietApp's Save / export part (a mixin of topasaid_plotter.RietApp): saving settings, writing
the patterns as shown, and exporting images.

PNG, JPG and SVG are rendered by the page (Plotly.toImage, callbacks.js): an export is a job
with a random token (export_job); the page fetches each figure (GET /_tplot/fig/<token>/<i>)
and posts each image back (POST /_tplot/img/<token>/<i>), and the server decides where it is
written. PDF goes through a headless browser (topasaid_plotter_export).
"""

import os

from dash import ALL, ClientsideFunction, ctx, html, Input, no_update, Output, State

from pattern_ops import write_shown
from topasaid_plotter_figure import build_figure, export_settings, is_on, MultiFigureBuilder, with_title
from topasaid_plotter_export import export_figure, IMG_FORMATS, write_data_url
from topasaid_plotter_data import MANIPULATED, save_settings, save_user_defaults, settings_path, USER_DEFAULTS
from topasaid_plotter_ui import (_bar, _btn, _check, _fold, _num, _row, _section, _sub, _text, _tick, _tip, ask_save_path,
                                 CONTROLS, MULTI_VIEWS)


class SaveExport:
    """The Save / Export part of RietApp: plots to files, patterns written as shown, and the Settings panel's
    saved settings."""
    def save_section(self):
        """The Save / Export panel: Plots, Patterns and Session, each a pull-down group."""
        st = self.st
        return _section([
            _fold("save_plots", "Plots", [
                _row("File", _text("export_name", (os.path.splitext(self.ds.label)[0].replace(" ", "_") + "_"
                                                   if self.ds.source else "") + "rietveld.png")),
                _bar(_btn("Save", "export", primary=True), _btn("Save as…", "export_browse"),
                     _num("dpi", st["dpi"], 50, "100px", unit="dpi")),
                _tip("export_browse", "Choose the folder and file name in a dialog."),
                _tip("export", "Save the plot next to the data file. The extension sets the format: .png, .svg, .jpg "
                     "(instant), .pdf (vector, via headless Chrome/Edge, ~30 s) or .html. Drawn at the Size "
                     "below."),
                html.Div(_row("Size", _bar(_num("width_mm", st["width_mm"], 1, "86px", unit="mm"), html.Span("×"),
                                           _num("height_mm", st["height_mm"], 1, "86px", unit="mm"))), id="size_box"),
                _tip("size_box", "Width × height of the exported plot. A Preset (Display and style) sets it too."),
                html.Div(_tick("export_size", "Show at export size", st.get("export_size")), id="export_size_box"),
                _tip("export_size_box", "On: the plot on screen is drawn at the Size above, as it will "
                                        "be exported (scroll to see it all).\n"
                                        "Off: it fills the space beside the panel and is redrawn when the window "
                                        "changes (default).\n"
                                        "Exports always use that Size."),
                html.Div(_check("export_dark", "export dark (dark theme only)", st.get("export_dark")), id="export_dark_box"),
                _tip("export_dark_box", "Ticked: with the dark theme, exports are drawn dark, as on screen.\nUnticked: "
                     "exports are always drawn light (white background), as journals and most slides need.\nDoes "
                     "nothing with the light theme."),
                _bar(_btn("Save all models as PNG", "export_all")),
                _tip("export_all", "Save one PNG per file in the Model list (or just the file shown), named after the "
                                   "filename and saved next to it; an existing PNG of that name is replaced. Single "
                                   "view, with the current style, zoom and dpi."),
            ]),
            _fold("save_patterns", "Patterns", [
                _bar(_btn("Write patterns as shown", "write_shown"), _check("write_x_shown", "x in the units shown", False)),
                _tip("write_shown", "Write the pattern displayed (overlay / waterfall: every ticked one) as "
                     "<file>_manipulated.xye next to its data file: shifted, background subtracted, normalised and "
                     "scaled as on screen, but without the waterfall offset or Magnify. x is in 2θ unless 'x in the units shown' "
                     "is ticked."),
            ]),
            self.session_section(),
        ])

    def save_settings_group(self):
        """The Settings panel's Save settings group: for this file, or as the defaults of every plot."""
        return html.Div([
            _sub("Save settings"),
            _bar(_btn("Save settings", "save"), _btn("Save as my defaults", "save_defaults")),
            _tip("save", "Save TopasAId_plotter settings for this file only, as <stem>_rplot.json next to it."),
            _tip("save_defaults", "Save the style and display choices as TopasAId_plotter defaults for every plot "
                                  "(~/.topas_rplot_defaults.json)."),
        ])

    # ---- callbacks: save and export --------------------------------------------------------------
    def write_data(self, s, x_shown=False):
        """Write patterns as shown: the shown pattern (single view) or every ticked one (overlay /
        waterfall) to <stem>_manipulated.xye next to its data file. Returns the status text."""
        unit = s.get("xunit", "native") if x_shown else "native"
        jobs = []                                     # (pattern, folder, factor, note, item key)
        if s.get("view") in MULTI_VIEWS:
            items = self.mp_items(load=True)
            if len(items) > 1:
                on = [it for it in items if it["key"] not in self.multi["off"] and it["pat"] is not None
                      and it["pat"].has_obs]
                drawn = [{"pat": it["pat"], "label": it["label"], "current": False,
                          "scale": self.multi["scale"].get(it["key"], 1.0),
                          "sub": self.mn_get(it["key"])["sub"]} for it in on]
                curves = MultiFigureBuilder(drawn, s).curves()
                norm = s.get("mp_norm", "none")
                for it, c in zip(on, curves):
                    note = ("normalised to the same " + ("maximum" if norm == "max" else "mean") if norm != "none"
                            else "") + (" x " if norm != "none" and c.get("scale", 1.0) != 1.0 else "") + \
                           (f"row scale {c['scale']:g}" if c.get("scale", 1.0) != 1.0 else "")
                    jobs.append((it["pat"], os.path.dirname(os.path.abspath(it["path"])), c["factor"], note, it["key"]))
        if not jobs:
            pat = self.pattern_at(s.get("pattern"))
            if pat is None or not pat.has_obs or not self.ds.source:
                return "Nothing to write: no data shown"
            key = self.mp_current(s.get("pattern"))
            f = self.multi["scale"].get(key, 1.0)
            jobs.append((pat, os.path.dirname(os.path.abspath(pat.file or self.ds.source)), f,
                         "row scale" if f != 1 else "", key))
        written, errs = [], []
        for pat, folder, f, note, key in jobs:
            stem = os.path.splitext(os.path.basename(pat.file or self.ds.source))[0]
            path = os.path.join(folder, (stem if stem.endswith(MANIPULATED) else stem + MANIPULATED) + ".xye")
            if os.path.normcase(os.path.abspath(path)) == os.path.normcase(os.path.abspath(pat.file or "")):
                errs.append(f"{stem}: would overwrite the file it was read from")
                continue
            try:
                m = self.mn_get(key)
                write_shown(path, pat, s, f, unit, note, sub=m["sub"],
                            shift=self.mn_shift_text(key, pat.axis).replace("°", " deg").replace("µs", "us"))
                written.append(path)
            except Exception as e:                    # noqa: BLE001 - reported in the status line
                errs.append(f"{stem}: {e}")
        if not written:
            return "Write failed: " + "; ".join(errs)
        where = os.path.dirname(written[0]) if len({os.path.dirname(w) for w in written}) == 1 else "their data folders"
        msg = (f"Wrote {os.path.basename(written[0])}" if len(written) == 1
               else f"Wrote {len(written)} *_manipulated.xye files") + f" in {where}"
        return msg + (("; failed: " + "; ".join(errs)) if errs else "")

    def settings_states(self):
        """The States of a callback that needs the settings as on screen (save, export, write):
        put them FIRST among its States, then read them with shown_settings."""
        return [State("zoom", "data"), State({"type": "lib_tick", "key": ALL}, "value"),
                State({"type": "lib_fac", "key": ALL}, "value"), State("show_ph", "value"),
                *[State(c, "value") for c in CONTROLS]]

    def shown_settings(self, states):
        """Settings from a callback whose States start with settings_states(): states = the
        callback's State values, in order. Returns (settings, the State values after them)."""
        n = 4 + len(CONTROLS)
        zoom, _t, _f, show_ph, *vals = states[:n]
        return self.gather(vals, zoom, ctx.states_list[1], ctx.states_list[2], show_ph=show_ph), states[n:]

    def save_callbacks(self):
        """The Save / Export buttons and the Settings panel's two: write patterns, save settings and defaults, save or export the plot, and
        export all models (images are drawn by the page, export_routes)."""
        app, ds = self.app, self.ds

        @app.callback(Output("write_status", "children"), Input("write_shown", "n_clicks"), Input("mn_write", "n_clicks"),
                      *self.settings_states(), State("write_x_shown", "value"), prevent_initial_call=True)
        def write_as_shown(_n, _n2, *states):
            s, (x_shown,) = self.shown_settings(states)
            return self.write_data(s, is_on(x_shown))

        @app.callback(Output("export_status", "children"), Output("export_req", "data"),
                      Input("save", "n_clicks"), Input("export", "n_clicks"), Input("save_defaults", "n_clicks"),
                      *self.settings_states(), State("export_name", "value"), prevent_initial_call=True,
                      locked=False)
        def save_or_export(_s, n_exp, _d, *states):
            """Save settings, Save as my defaults, or Export. Unlocked so a PDF (~30 s in headless
            Chrome) does not hold up the app: only reading the state takes the lock."""
            with self.lock:
                s, (fname,) = self.shown_settings(states)
            if ctx.triggered_id == "save_defaults":
                save_user_defaults(s)
                return f"Saved as your defaults ({USER_DEFAULTS})", no_update
            if ctx.triggered_id == "save":
                save_settings(ds.source, s)
                return f"Settings saved to {settings_path(ds.source)}", no_update
            fname = fname or "rietveld.png"
            ext = os.path.splitext(fname)[1].lower().lstrip(".")
            path = os.path.join(ds.home, fname)
            es = export_settings(s)                   # light unless 'export dark' is ticked
            if ext in IMG_FORMATS:
                # rendered by the page's own Plotly (instant, exactly what is on screen); a dark
                # screen exported light sends the light figure to render instead
                fmt = {"jpg": "jpeg"}.get(ext, ext)
                req = {"n": n_exp, "fmt": fmt, "name": os.path.basename(path),
                       "token": self.export_job([path], float(s["dpi"])),
                       "scale": 1.0 if ext == "svg" else float(s["dpi"]) / 96.0}
                # the screen's figure is drawn for the plot area (fit_window): the export is
                # drawn at Width × Height instead, as is one in the other theme or without the
                # surface's selection boxes
                if es is not s or self.fitted or (self.mp_selected and getattr(self, "eff_view", "") == "surface"):
                    with self.lock:
                        req["fig"] = self.figure(es, show_sel=False)[0].to_plotly_json()
                return "Rendering…", req
            try:
                with self.lock:
                    fig = self.figure(es, thin=False)[0]
                how = export_figure(fig, path, with_title(ds, es))
            except Exception as e:                # noqa: BLE001
                return f"Export failed: {e}", no_update
            return f"Wrote {fname} via {how}", no_update

        @app.callback(Output("export_name", "value"), Output("export_status", "children", allow_duplicate=True),
                      Input("export_browse", "n_clicks"), State("export_name", "value"), prevent_initial_call=True,
                      locked=False)
        def export_browse(_n, fname):
            """Save as…: the File box gets the path chosen in the dialog (Export then writes there)."""
            fname = fname or "rietveld.png"
            start = os.path.dirname(fname) if os.path.isabs(fname) else ds.home
            try:
                got = ask_save_path(start, fname)
            except Exception as e:                # noqa: BLE001 - no Tk on this machine
                return no_update, f"No file dialog here ({e}); type a name or full path in File."
            return (got, "Press Export to write it") if got else (no_update, no_update)

        app.clientside_callback(ClientsideFunction("tplot", "export_one"), Output("export_img", "data"), Input("export_req", "data"),
                                prevent_initial_call=True)

        @app.callback(Output("export_status", "children", allow_duplicate=True),
                      Input("export_img", "data"), prevent_initial_call=True)
        def export_written(d):
            """The page has rendered the image and posted it to the server (export_routes)."""
            if not d:
                return no_update
            self.exports.pop(d.get("token"), None)
            if d.get("error"):
                return f"Export failed: {d['error']}"
            return f"Wrote {d.get('name')} (browser render)"

        @app.callback(Output("export_status", "children", allow_duplicate=True),
                      Output("export_all_req", "data"),
                      Input("export_all", "n_clicks"), *self.settings_states(), State("phases", "options"),
                      prevent_initial_call=True)
        def export_all(n, *states):
            """Every model of the Model list (else the file shown) -> one PNG each, with the current
            settings: a job the page works through one figure at a time (tplot.export_all in callbacks.js)."""
            s, (ph_opts,) = self.shown_settings(states)
            paths, make = self.all_model_figures(export_settings(s), ph_opts)
            if not paths:
                return "Save all models: no file shown or in the Model list", no_update
            pngs = [os.path.splitext(os.path.abspath(p))[0] + ".png" for p in paths]
            return (f"Rendering {len(pngs)} PNG{'s' if len(pngs) > 1 else ''}…",
                    {"n": len(pngs), "names": [os.path.basename(p) for p in pngs],
                     "token": self.export_job(pngs, float(s["dpi"]), make), "scale": float(s["dpi"]) / 96.0})

        app.clientside_callback(ClientsideFunction("tplot", "export_all"), Output("export_all_img", "data"), Input("export_all_req", "data"),
                                prevent_initial_call=True)

        @app.callback(Output("export_status", "children", allow_duplicate=True),
                      Input("export_all_img", "data"), prevent_initial_call=True)
        def export_all_written(d):
            if not d:
                return no_update
            job = self.exports.pop(d.get("token"), None) or {"paths": []}
            done, bad = int(d.get("done") or 0), d.get("bad") or []
            folders = {os.path.dirname(p) for p in job["paths"]}
            where = next(iter(folders)) if len(folders) == 1 else "next to each file"
            msg = f"Wrote {done} PNG{'s' if done != 1 else ''} ({where})"
            return msg + ("; failed: " + "; ".join(bad) if bad else "")

    def export_job(self, paths, dpi, make=None):
        """A job for export_routes: the image files it writes, their dpi, and make(i) -> the figure
        of image i (None: the page renders what it already has). Returns its token. Older jobs
        are dropped (one export at a time is all the page does)."""
        import secrets
        while len(self.exports) >= 4:
            self.exports.pop(next(iter(self.exports)))
        token = secrets.token_urlsafe(16)
        self.exports[token] = {"paths": list(paths), "dpi": dpi, "make": make}
        return token

    def export_routes(self):
        """Routes for the images the page renders (PNG, JPG, SVG and Export all models): the page
        fetches each figure (GET _tplot/fig/<token>/<i>) and posts each image back (POST
        _tplot/img/<token>/<i>), one at a time, so many models at 600 dpi never travel in one
        message. The token names a job made here (export_job): where an image is written is
        decided by the server, never by the page, and an unknown token is refused."""
        import plotly.io as pio
        from flask import jsonify, request
        server = self.app.server

        def job_of(token, i):
            job = self.exports.get(token)
            return job if job and 0 <= i < len(job["paths"]) else None

        @server.route("/_tplot/fig/<token>/<int:i>")
        def export_fig(token, i):
            job = job_of(token, i)
            if job is None or job["make"] is None:
                return jsonify(error="unknown export"), 404
            try:
                with self.lock:
                    fig = job["make"](i)
            except Exception as e:                  # noqa: BLE001 - reported for this file
                return jsonify(error=str(e))
            return server.response_class(pio.to_json(fig, validate=False), mimetype="application/json")

        @server.route("/_tplot/img/<token>/<int:i>", methods=["POST"])
        def export_img(token, i):
            job = job_of(token, i)
            if job is None:
                return jsonify(error="unknown export"), 404
            try:
                write_data_url(request.get_data(as_text=True), job["paths"][i], job["dpi"])
            except Exception as e:                  # noqa: BLE001 - reported for this file
                return jsonify(error=str(e))
            return jsonify(ok=True)

    def model_dataset(self, path):
        """The Dataset of a Model list file: the one shown, else the one kept in mp_cache (read once,
        again when it changes)."""
        if self.ds.source and os.path.normcase(os.path.abspath(path)) == os.path.normcase(self.ds.source):
            return self.ds
        self.mp_load(path)
        return self.mp_cache[os.path.normcase(os.path.abspath(path))]

    def all_model_figures(self, s, ph_opts):
        """(the files of the Model list, else the file shown; make(i) -> the figure of file i).
        Settings s as on screen; a phase unticked on screen stays off in every model that has it,
        other phases are drawn; each title (when the Title box is blank) is the model's own file
        name. The figures are made one at a time, when the page asks (export_routes)."""
        models, _ = self.models_now()
        mf = self.ds.model_file
        paths = [m["path"] for m in models] or ([mf] if mf else [])
        shown = {o["value"] for o in (ph_opts or [])}
        off = shown - set(s.get("phases") or shown)

        def make(i):
            d = self.model_dataset(paths[i])
            names = [ph.name for pat in d.patterns for ph in pat.phases]
            for k, pat in enumerate(d.patterns):          # Manipulate's shifts
                self.mn_apply(pat, self.pattern_key(k) if d is self.ds
                              else f"{os.path.normcase(os.path.abspath(paths[i]))}|{k}")
            st = self.picked_obs(dict(s, phases=[n for n in names if n not in off]),
                                 f"{os.path.normcase(os.path.abspath(paths[i]))}|0")
            return build_figure(d, with_title(d, st))
        return paths, make
