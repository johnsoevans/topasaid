"""The plotter's Multivariate panel: the ticked patterns sorted into
clusters (topasaid_plotter_clusters.py) and split into components by non-negative matrix
factorisation (NMF; nmf_patterns.py), drawn in the plotter. Both use the Data settings here.

Shown unless "nmf": false is in ~/.topas_rplot_defaults.json (topasaid_plotter_ui.nmf_on). RietApp then holds one NmfPanel (self.nmf; None otherwise) and
calls it from a few places, each 'if self.nmf':
    page.panels        section()               the panel
    RietApp.__init__   callbacks()             its callbacks
    RietApp.figure     adjust(), decorate()    overlay / waterfall / surface: fits, colours, order, bars
                       single_figure()         single view: the pattern's NMF fit
                       clusters.tree_on(), trends_figure()   Trends: the clusters' tree and map
    RietApp.draw_sig   sig()                   what a drawing depends on here
    RietApp.row_colours   clusters.colours_and_tags()   the pattern list's cluster colours, numbers
    open_target        list_paths()            Open… of an ordered file list (.list)
                       clear()                 New: the runs go
    Search's Score     job                     refused while a run is going on (they share the job box)
    session            session_out(), session_in()   the runs in a session zip

What it draws: each pattern's NMF fit as a fitted pattern (Yobs, Ycalc = background + the
reconstruction, the components C1..Ck as 'phases'), the patterns coloured by component (dominant
or mixed), sorted by component, and in the waterfall a bar of each pattern's fractions. Trends
plots the run's nmf_results.txt / nmf_elbow.txt as results files (no Trends code of its own).
"""
import copy
import os
import threading
import time

import numpy as np
from dash import ctx, dcc, html, Input, no_update, Output, set_props, State

import cluster_patterns as cp
import nmf_patterns as nm
from pattern_ops import conv_x
from read_riet import fnum
from topasaid_plotter_data import extend_models, model_entries
from topasaid_plotter_figure import build_figure, is_dark, is_on, PHASE_COLORS, setting, theme_color
import topasaid_plotter_clusters as tc
from topasaid_plotter_ui import _bar, _btn, _fold, _num, _radio, _row, _section, _text, _tick, _tip

OPTS = {"fits": True, "curves": "shaded", "bar": False, "sort": False, "few": False, "few_pc": 1.0, **tc.OPTS}
TR_OUT = ["tr_file", "tr_file_on", "tr_n", "tr_cols", "tr_common", "view"]
TR_PICK = [f"tr_{a}_{i}" for i in range(1, 7) for a in ("x", "y1", "y2")]


def asls_args(width, p):
    """Manipulate pattern's AsLS width and p as a run uses them."""
    return setting({"bkg_width": width}, "bkg_width"), min(max(setting({"bkg_p": p}, "bkg_p"), 1e-4), 0.5)


def is_component(key):
    """Whether a pattern key is a component written by Add and view components (nm.write_components)."""
    return bool(nm.COMPONENT_FILE.fullmatch(os.path.basename(key.rsplit("|", 1)[0])))


class _OneFit:
    """The Dataset as the figure sees it, with one pattern swapped for its NMF fit."""

    def __init__(self, ds, fit):
        self._ds, self.fit, self.patterns = ds, fit, [fit]

    def pattern(self, st):
        """The NMF fit, whatever the settings."""
        return self.fit

    def __getattr__(self, name):
        return getattr(self._ds, name)


class NmfJob(threading.Thread):
    """A Run (clusters or NMF) in its own thread, so a 0.25 s timer (nmf_tick) can show its progress
    in the status area's job box (as Search's scoring) and Stop can end it. work(job) returns what the
    panel shows when it is done (NmfPanel.answer's keywords)."""

    def __init__(self, work, name="NMF"):
        super().__init__(daemon=True)
        self.what = name
        self.work, self.label, self.frac, self.t0 = work, "starting", 0.0, time.monotonic()
        self.stop_ev = threading.Event()
        self.reply, self.error = None, None

    def run(self):
        """The thread: do the work, then set reply, or error (a message)."""
        try:
            self.reply = self.work(self)
        except nm.Stopped:
            self.reply = {"status": f"{self.what}: stopped (nothing changed)"}
        except Exception as e:                  # noqa: BLE001 - shown in the status line
            self.error = f"{self.what} failed: {e}"

    def step(self, label, frac):
        """Where the job is (label, 0-1); True when Stop was pressed."""
        self.label, self.frac = label, min(max(float(frac), 0.0), 1.0)
        return self.stop_ev.is_set()

    @property
    def elapsed(self):
        """Seconds since the start, as text."""
        return f"{time.monotonic() - self.t0:.0f} s"


class NmfPanel:
    """The Multivariate panel's NMF part and what it shares with Clusters (self.clusters): the run shown, the
    job going on, and the callbacks. Not made when the panel is switched off (nmf_on)."""
    def __init__(self, rapp):
        self.rapp = rapp
        self.res = None                     # the run shown (nmf_patterns.Result)
        self.elbow = None                   # the last elbow (dict)
        self.fits = {}                      # pattern key -> its fitted Pattern (built when drawn)
        self.opts = dict(OPTS)
        self.list_values = {}               # normcase file -> value, from the last .list opened
        self.form = {"bkg": "asls", "norm": True, "k": None, "kmax": 8, "out": "", "shift": "height"}
        self.last = None                    # nmf_tick's answer at the end of the last job
        self.tr_pick = None                 # Trends values to set once Trends has read its new file
        self.job = None                     # a Run going on (NmfJob)
        self.ready = None                   # the last run's patterns as prepared, for the next one (prepared)
        self.elbow_sig = None               # what self.elbow was worked out from (reused when the same)
        self.shifts = {}                    # pattern key -> its Manipulate shift when the run was made
        self.rev = 0                        # up at each new result (NMF or clusters), for sig()
        self.asls_now = (None, None)        # Manipulate's AsLS smoothness and p, as last seen
        self.why_stale = ""                 # why the run shown is out of date ('' : it is not), as last checked
        self.clusters = tc.ClusterPanel(self)

    # ---- what the run uses ----------------------------------------------------------------------
    def ticked(self, every=False):
        """[(key, label, Pattern)] of the ticked patterns (every: of all listed), in list order (under the
        app's lock), without a run's own components (Add and view components)."""
        r = self.rapp
        return [(it["key"], it["label"], it["pat"]) for it in r.mp_items(load=True)
                if (every or it["key"] not in r.multi["off"]) and it["pat"] is not None and not is_component(it["key"])]

    @staticmethod
    def x_range(zoom, xunit, xmin, xmax):
        """The x range to use, as the plot has it: (unit, low, high), the x zoom, then the X boxes (one may be
        blank); None: everything the patterns share."""
        unit, z = xunit or "native", zoom or {}
        lo, hi = sorted(float(v) for v in z["x"]) if z.get("x") and z.get("unit", "native") == unit else (None, None)
        lo, hi = (typed if typed is not None else v for typed, v in ((fnum(xmin), lo), (fnum(xmax), hi)))
        if lo is None and hi is None:
            return None
        return (unit, *sorted([-np.inf if lo is None else lo, np.inf if hi is None else hi]))

    @staticmethod
    def native_range(xr, items):
        """x_range's answer in the patterns' own x (a d or Q range: by the first pattern's wavelength)."""
        if xr is None or xr[0] == "native":
            return xr and list(xr[1:])
        pat = next((p for _, _, p in items if getattr(p, "yobs", None) is not None), None)
        if pat is None:
            return None
        with np.errstate(divide="ignore", invalid="ignore"):
            u = conv_x(pat, pat.x, xr[0])
        x = pat.x[(u >= xr[1]) & (u <= xr[2])]
        if not len(x):
            raise ValueError(f"no points in the {xr[0]} range shown")
        return [float(x.min()), float(x.max())]

    def folder_for(self, items, typed):
        """The folder a run is written to: the one typed, else the default beside the patterns."""
        typed = (typed or "").strip().strip('"')
        if typed:
            return typed
        paths = [p.file for _, _, p in items if getattr(p, "file", None)] or [self.rapp.ds.source or os.getcwd()]
        return nm.default_folder(paths)

    # ---- the panel --------------------------------------------------------------------------------
    def note_text(self):
        """The run shown, in one short line (the details are in the status messages)."""
        r = self.res
        if r is None:
            return ""
        if self.why_stale:
            return f"Out of date: {self.why_stale}. Run again."
        rp = r.rp if len(r.rp) else np.zeros(1)
        x0, x1 = r.prep.settings["x_range"]
        return (f"k = {r.k}, {r.prep.n} patterns, x {x0:.4g} to {x1:.4g}: error {100 * r.error:.1f}%, Rp "
                f"{float(rp.min()):.1f} to {float(rp.max()):.1f}%." + ("" if r.converged else " NOT converged.")
                + ("\n" + nm.copies_text(r.copies) if r.copies else "")
                + " Details: status line.\nSwitch to Trends to view results.")

    def status_text(self):
        """The run shown, in full, for the status messages."""
        r = self.res
        sets = r.prep.settings
        return (f"NMF {r.summary()}. x {sets['x_range'][0]:g} to {sets['x_range'][1]:g}, background "
                f"{sets['background']}{', normalised by area' if sets['normalise'] else ''}."
                + (" " + nm.copies_text(r.copies) if r.copies else "")
                + self.shift_text(r.prep) + (f" Files: {r.folder}" if r.folder else ""))

    def sig(self):
        """What a drawing depends on here (RietApp.draw_sig)."""
        r = self.res
        return (self.rev, self.clusters.sig(),
                (tuple(self.opts.items()), self.why_stale) if r is not None else None)

    def new_result(self):
        """A run made, loaded or opened (NMF or clusters): drawn, without the lists being built again."""
        self.rev += 1
        self.rapp.mn_changed()

    def check(self, off=None):
        """Whether the runs shown still match the settings (why_stale, clusters.why_stale). Returns the
        notes and the greying that go with it, as (component, properties) for set_props."""
        c = self.clusters
        keys = self.ticked_keys(off)
        self.why_stale, c.why_stale = self.stale(*self.asls_now, keys), c.stale(*self.asls_now, keys)
        grey = lambda run, why: "rp-off" if run is None or why else ""                 # noqa: E731
        return [("nmf_note", {"children": self.note_text()}), ("cl_note", {"children": c.note_text()}),
                ("nmf_results", {"className": grey(self.res, self.why_stale)}),
                ("cl_results", {"className": grey(c.res, c.why_stale)})]

    def ticked_keys(self, off=None):
        """Keys of the ticked patterns in list order (off: the unticked keys; default the app's).
        Patterns known to have no Yobs are left out, as a run leaves them out, and so are a run's components;
        None when only components are ticked (looking at them does not put the run out of date)."""
        r = self.rapp
        off = r.multi["off"] if off is None else off
        on = [it["key"] for it in r.mp_items() if it["key"] not in off
              and (it["pat"] is None or (getattr(it["pat"], "has_obs", True) and it["pat"].yobs is not None))]
        keys = [k for k in on if not is_component(k)]
        return keys if keys or not on else None

    def stale(self, width, p, keys, form=None):
        """Why the run shown no longer matches the panel's settings, Manipulate's AsLS or the ticked
        patterns (a short reason), or '' (also with no run). The x zoom does not count: zooming in
        to look at a run is not changing it."""
        r, f = self.res, form or self.form
        if r is None:
            return ""
        s = r.prep.settings
        if f.get("k") is None or int(f["k"]) != r.k:
            return "k changed"
        if r.elbow and f.get("kmax") and min(int(f["kmax"]), r.prep.n) != len(r.elbow["k"]):
            return "k max changed"
        if bool(f.get("norm")) != bool(s["normalise"]):
            return "normalise changed"
        why = self.data_stale(s, width, p, f)
        if why:
            return why
        # (a run on all: the ticks are only what is drawn; one that was not in it does count)
        if keys is not None and (set(keys) - set(r.prep.keys) if s.get("on_all") else list(keys) != list(r.prep.keys)):
            return "ticked patterns changed"
        if any(self.rapp.mn_sig(k) != self.shifts.get(k) for k in r.prep.keys):
            return "shifts changed (Manipulate)"
        return ""

    def data_stale(self, s, width, p, form=None):
        """Which of the Data settings differ from a run's (s: its prep.settings), or ''. (normalise: only the
        NMF's, see stale.)"""
        f = form or self.form
        if (f.get("bkg") or "asls") != s["background"]:
            return "background changed"
        if s["background"] != "none" and "width" in s:
            w, pp = asls_args(width, p)
            if abs(w - float(s["width"])) > 1e-9 or abs(pp - float(s["p"])) > 1e-12:
                return "AsLS settings changed"
        if (f.get("shift") or "none") != s.get("shifts_asked", "none"):
            return "peak shifts changed"
        if s.get("shifts") == "height" and (s.get("geom"), s.get("radius")) != (self.rapp.mn_geo[0],
                                                                                float(self.rapp.mn_geo[1])):
            return "geometry or radius changed (Manipulate)"
        return ""

    @staticmethod
    def shift_text(prep):
        """The peak shifts taken out of a run, in words ('' for none)."""
        v = getattr(prep, "shift", None)
        if v is None:
            return ""
        kind = prep.settings["shifts"]
        what, unit = {"height": ("Sample heights", "mm"), "zero": ("Zeros", "°")}[kind]
        return (f" {what} taken out: {float(np.min(v)):.3f} to {float(np.max(v)):.3f} {unit}, for each pattern in the "
                f"results file ({kind} column).")

    asls = staticmethod(asls_args)

    def busy(self):
        """Why no job can start now, or ''."""
        if self.job is not None and self.job.is_alive():
            return f"{self.job.what}: a run is going on (Stop is under the panel)"
        sj = getattr(self.rapp, "job", None)
        return "NMF: wait for the scoring under Search to finish" if sj is not None and getattr(sj, "alive", False) else ""

    def clear(self):
        """New: nothing of the runs stays, and one going on is dropped."""
        if self.job is not None:
            self.job.stop_ev.set()
            self.job = None
        self.res, self.elbow, self.elbow_sig, self.fits, self.last, self.tr_pick = None, None, None, {}, None, None
        self.ready = None
        self.list_values = {}
        self.clusters.res = None
        self.clusters.opts["trends"] = "values"
        self.rev += 1
        self.rapp.colours.set_by("auto")
        self.send(self.check() + [("cl_cut", self.clusters.slider()), ("cl_finer", self.clusters.finer_off()), ("nmf_trends", {"value": "values"})])

    def start(self, work, name="NMF"):
        """Run work(job) in a thread as the panel's job."""
        self.last = None
        self.job = NmfJob(work, name)
        self.job.start()

    def prepared(self, job, bkg, norm, shift, xr, width, p, how="sqrt", least=2, every=False):
        """The ticked patterns (every: all listed) prepared for a run (in the job thread), the sample height or zero taken
        out: {'items', 'prep', 'shifts' (Manipulate's)}, or {'status'}: why not."""
        rapp = self.rapp
        job.step("reading the patterns", 0)
        with rapp.lock:
            items = self.ticked(every)
            shifts = self.shifts_now([key for key, _, _ in items])
            vals = [self.list_values.get(os.path.normcase(os.path.abspath(pt.file))) if getattr(pt, "file", None)
                    else None for _, _, pt in items]
            geom, radius = rapp.mn_geo
        if len(items) < least:
            return {"status": f"NMF: tick {'two' if least == 2 else 'three'} or more patterns under Multiple patterns first"}
        sig = (tuple(key for key, _, _ in items), xr, bkg, width, p, bool(norm), tuple(vals), shift, geom, float(radius), how,
               tuple(shifts.values()))
        if self.ready and self.ready[0] == sig and all(a is b[2] for a, b in zip(self.ready[1], items)):
            # the same patterns and settings as the last run (clusters, then NMF; another k): no need to do it again
            prep = copy.copy(self.ready[2])
            prep.settings = {**prep.settings, "notes": list(prep.settings["notes"])}
            if every:
                prep.settings["on_all"] = True
            return {"items": items, "prep": prep, "shifts": shifts}
        try:
            prep = nm.prepare(items, self.native_range(xr, items), bkg, width, p, norm, vals,
                              progress=lambda i, n: job.step(f"background, pattern {i + 1} of {n}", i / n))
        except ValueError as e:
            return {"status": f"NMF: {e}"}
        prep = cp.align(prep, shift, geom, radius, how, progress=lambda i, n: job.step(
            f"lining up the peaks, {i} of {n} patterns", i / n))
        self.ready = (sig, [pt for _, _, pt in items], prep)
        if every:
            prep = copy.copy(prep)                  # (not in self.ready)
            prep.settings = {**prep.settings, "on_all": True}       # kept with the run (stale)
        return {"items": items, "prep": prep, "shifts": shifts}

    def shifts_now(self, keys):
        """The Manipulate shifts of these patterns (stale compares them later)."""
        return {k: self.rapp.mn_sig(k) for k in keys}

    def section(self):
        """The Multivariate panel."""
        self.asls_now = (self.rapp.st.get("bkg_width"), self.rapp.st.get("bkg_p"))
        f, o, state = self.form, self.opts, dict(self.check())
        tip = lambda key, text, comp: html.Div([comp, _tip(key + "_box", text)], id=key + "_box")    # noqa: E731
        return _section([
            html.Div("Compares the patterns without knowing their phases. Clusters: which patterns are alike. "
                     "Components: k patterns that sum to create all.", id="nmf_intro", className="rp-note"),
            _tip("nmf_intro", "Zoom to the x range to use, then Run on ticked or Run on all.\n"
                              "Greyed results are out of date: Run again."),
            _fold("mva_data", "Data", children=[
            tip("nmf_bkg", "Removed before the patterns are compared.\n"
                           "AsLS: as set in Manipulate pattern.\n"
                           "TOPAS: a fit's refined background (AsLS for plain patterns).",
                _row("Background", _radio("nmf_bkg", [("asls", "AsLS"), ("topas", "TOPAS"), ("none", "none")],
                                          f["bkg"]))),
            tip("nmf_norm", "Give every pattern the same net area, so the total intensity does not matter. Does not change "
                "the plot.",
                _tick("nmf_norm", "normalise by area (for the NMF only)", f["norm"])),
            tip("nmf_shift", "Line the peaks up with similar patterns first (not in the plot).\n"
                             "height: sample height; geometry and radius from Manipulate pattern.\n"
                             "zero: one 2θ shift.\n"
                             "The values are in the results file.",
                _row("Take out", _radio("nmf_shift", [("height", "height"), ("zero", "zero"), ("none", "nothing")],
                                        f["shift"]))),
            tip("nmf_out", "Folder for the results. Blank: clusters\\ and nmf\\ beside the first pattern.",
                _text("nmf_out", f["out"], placeholder="folder (blank: beside the first pattern)")),
            ]),
            _fold("mva_clusters", "Clusters", self.clusters.section(state)),
            _fold("mva_nmf", "Components (NMF)", children=[
            tip("nmf_kbar", "k: number of components (blank: suggested from the elbow).\n"
                            "k max: largest k the elbow tries.",
                _bar(_num("nmf_k", f["k"], 1, "92px", before="k", min=1, max=20),
                     _num("nmf_kmax", f["kmax"], 1, "120px", before="k max", min=2, max=20))),
            html.Div(className="rp-grid2", children=[
                _btn("Run on ticked", "nmf_run", primary=True), _btn("Run on all", "nmf_run_all"),
                _btn("Load run", "nmf_load")]),
            _tip("nmf_run_all", "The same for every pattern in the list. The ticks stay as they are, so the plots do "
                                "not draw them all: quicker for a large set."),
            _tip("nmf_run", "Splits the ticked patterns into k components over the x zoom; Trends shows the results "
                            "(click a point to pick its pattern).\n"
                            "Components are not always phases, and fractions are of net intensity, not wt%."),
            _tip("nmf_load", "Show a saved run (from the folder under Data)."),
            html.Div(self.note_text(), id="nmf_note", className="rp-note", style={"whiteSpace": "pre-line"}),
            html.Div(id="nmf_results", className=state["nmf_results"]["className"], children=[
            tip("nmf_fits", "Draw Ycalc, the difference and the components in single view.\n"
                "Overlay and waterfall: set Multiple patterns' Show to Yobs + Ycalc.",
                _tick("nmf_fits", "show the NMF fits", o["fits"])),
            tip("nmf_curves", "How single view draws the components (stacked: up to Ycalc).",
                _row("Components", _radio("nmf_curves", [("lines", "lines"), ("shaded", "shaded"),
                                                         ("stacked", "stacked")], o["curves"]))),
            tip("nmf_few", "Leave out small components, which helps when k is large. The fit does not change.\n"
                           "Single view: those below this share of the pattern shown.\n"
                           "Trends: those below it in every pattern.",
                _bar(_tick("nmf_few", "only components above", o["few"]),
                     _num("nmf_few_pc", o["few_pc"], 0.5, "84px", unit="%", min=0, max=100))),
            tip("nmf_colour", "In overlay, waterfall and surface: the component colours, blended by amount.\n"
                "More choices: Colours and shading, under Multiple patterns.",
                _tick("nmf_colour", "recolour by component", (self.rapp.st.get("mp_colour_by") or "").startswith("nmf_"))),
            tip("nmf_bar", "A bar beside each pattern, split into its component fractions.",
                _tick("nmf_bar", "fraction bars (waterfall)", o["bar"])),
            tip("nmf_sort", "Draw the patterns in order of component. Needs Multiple patterns' Order by: list order.",
                _tick("nmf_sort", "sort by component (drawn order only)", o["sort"])),
            _bar(_btn("Add and view components", "nmf_add")),
            _tip("nmf_add", "Add the k components to the pattern list and tick only them: pick Overlay or Waterfall to see "
                            "them.\nEach is in counts, as in the pattern that has most of it. The files go in the run's "
                            "folder.\nTo go back: Tick all under Multiple patterns, or untick the components."),
            ])]),
            dcc.Store(id="nmf_tr_pick"),
            dcc.Interval(id="nmf_tick", interval=250, disabled=self.job is None),
        ])

    # ---- callbacks --------------------------------------------------------------------------------
    def callbacks(self):
        """The panel's callbacks: Run, its progress and Stop, the out-of-date note, and what Trends and the plot
        show."""
        app, rapp = self.rapp.app, self.rapp

        result_out = [Output("nmf_status", "children", allow_duplicate=True),
                      Output("nmf_k", "value", allow_duplicate=True),
                      Output("nmf_kmax", "value", allow_duplicate=True),
                      Output("nmf_bkg", "value", allow_duplicate=True),
                      Output("nmf_norm", "value", allow_duplicate=True),
                      Output("mp_show", "value", allow_duplicate=True),
                      *[Output(k, "value", allow_duplicate=True) for k in TR_OUT],
                      *[Output(k, "value", allow_duplicate=True) for k in TR_PICK],
                      Output("nmf_tr_pick", "data", allow_duplicate=True),
                      Output("nmf_tick", "disabled", allow_duplicate=True)]
        job_out = [Output("job_box", "style", allow_duplicate=True),
                   Output("job_label", "children", allow_duplicate=True),
                   Output("job_prog", "value", allow_duplicate=True),
                   Output("lib_stop_round", "style", allow_duplicate=True)]
        job_idle = ({"display": "none"}, "", 0, {})

        @app.callback(*result_out,
                      Input("nmf_run", "n_clicks"), Input("nmf_load", "n_clicks"), Input("nmf_run_all", "n_clicks"),
                      State("nmf_k", "value"), State("nmf_kmax", "value"), State("nmf_bkg", "value"),
                      State("nmf_norm", "value"), State("nmf_shift", "value"), State("nmf_out", "value"), State("zoom", "data"),
                      State("xunit", "value"), State("x_min", "value"), State("x_max", "value"),
                      State("bkg_width", "value"), State("bkg_p", "value"), State("tr_file", "value"), State("tr_file_on", "value"),
                      prevent_initial_call=True, locked=False)
        def nmf_go(_r, _l, _ra, k, kmax, bkg, norm, shift, out, zoom, xunit, xmin, xmax, width, p, tr_file, tr_on):
            """Load run at once; Run starts a job (NmfJob) whose progress nmf_tick shows. Either way
            Trends is then set up with the results (trends_setup)."""
            trig = ctx.triggered_id
            self.asls_now = (width, p)
            self.form.update(bkg=bkg or "asls", norm=bool(norm), k=int(fnum(k)) if fnum(k) else None,
                             kmax=int(fnum(kmax) or 8), out=(out or "").strip(), shift=shift or "none")
            if self.job is not None and self.job.is_alive():
                return self.answer(status=self.busy())
            try:
                if trig == "nmf_load":
                    with rapp.lock:
                        items = self.ticked()
                    folder = self.folder_for(items, out)
                    try:
                        res = nm.read_run(folder)
                    except Exception as e:      # noqa: BLE001 - no files, or damaged ones (zip, json, ...)
                        return self.answer(status=f"NMF: no run to load in {folder} ({e})")
                    with rapp.lock:
                        self.res, self.fits = res, {}
                        self.shifts = self.shifts_now(res.prep.keys)
                    n_in = sum(1 for key, _, _ in items if res.row(key) is not None)
                    s = res.prep.settings
                    kmax_run = len(res.elbow["k"]) if res.elbow and res.elbow.get("k") else no_update
                    with rapp.lock:
                        self.form.update(k=res.k, bkg=s["background"], norm=bool(s["normalise"]))
                        if kmax_run is not no_update:
                            self.form["kmax"] = kmax_run
                        self.show_nmf(s.get("shifts_asked", "none"))
                    return self.answer(status=f"NMF: loaded {folder} ({n_in} of the {len(items)} ticked patterns "
                                       f"are in it). {self.status_text()}",
                                       k=res.k, kmax=kmax_run, bkg=s["background"], norm=bool(s["normalise"]),
                                       mp_show="obs", **self.trends_setup(tr_file, tr_on))
                if self.busy():
                    return self.answer(status=self.busy())
                w, pp = asls_args(width, p)
                args = dict(k=self.form["k"], kmax=self.form["kmax"], bkg=bkg or "asls", norm=bool(norm), out=out,
                            shift=shift or "none", every=trig == "nmf_run_all",
                            xr=self.x_range(zoom, xunit, xmin, xmax), width=w, p=pp, tr_file=tr_file, tr_on=tr_on)
                self.start(lambda job: self.work(job, **args))
                return self.answer(status="NMF: running…", tick=False)
            except Exception as e:                      # noqa: BLE001 - shown in the status line
                return self.answer(status=f"NMF failed: {e}")

        @app.callback(*result_out, *job_out, Input("nmf_tick", "n_intervals"),
                      prevent_initial_call=True, locked=False)
        def nmf_tick(_n):
            """While a job runs: its stage, time and a bar in the status area's job box (Stop there;
            Search's 'Stop after this round' hidden). When it is done: what it found."""
            job = self.job
            if job is None:
                # asked again before the page had the last answer (it drops that one): the same once more
                return self.last or self.answer(tick=True) + job_idle
            if job.is_alive():
                lab = f"{job.what}: {job.label} ({job.elapsed})" + (", stopping" if job.stop_ev.is_set() else "")
                return self.answer() + ({}, lab, round(100 * job.frac), {"display": "none"})
            self.job = None
            rep = {"status": job.error} if job.error else dict(job.reply or {})
            done = rep.pop("done", "")
            with rapp.lock:
                if done == "nmf":                           # an NMF result: it is what is drawn now
                    if rep.get("k", no_update) is not no_update:        # k was blank: the elbow's
                        self.form["k"] = self.res.k
                    self.show_nmf()
                elif done == "clusters":
                    self.clusters.show()
            self.last = self.answer(tick=True, **rep) + job_idle
            return self.last

        @app.callback(Output("nmf_status", "children", allow_duplicate=True), Input("lib_stop", "n_clicks"),
                      prevent_initial_call=True, locked=False)
        def nmf_stop(_n):
            """Stop (the status area's): an elbow or the patterns' preparation is dropped; a run keeps
            what it has, marked not converged."""
            if self.job is not None and self.job.is_alive():
                self.job.stop_ev.set()
                return f"{self.job.what}: stopping…"
            return no_update

        @app.callback(Output("nmf_results", "title"),
                      Input("nmf_k", "value"), Input("nmf_kmax", "value"), Input("nmf_bkg", "value"),
                      Input("nmf_norm", "value"), Input("bkg_width", "value"), Input("bkg_p", "value"),
                      Input("mp_rev", "data"), Input("nmf_shift", "value"),
                      Input("cl_how", "value"), Input("mn_rev", "data"),
                      Input("mn_geom", "value"), Input("mn_radius", "value"), prevent_initial_call=True)
        def nmf_note_check(k, kmax, bkg, norm, width, p, _ticks, shift, how, _mn, geom, radius):
            """Both runs' notes, and their results greyed, when they no longer match the panel,
            Manipulate's AsLS and shifts or the ticked patterns. The plot is drawn again when that changes, to say so."""
            self.asls_now = (width, p)
            rapp.mn_geo = (geom or "bb", setting({"mn_radius": radius}, "mn_radius"))      # (as update does)
            self.form.update(k=int(fnum(k)) if fnum(k) else None, kmax=int(fnum(kmax) or 8), bkg=bkg or "asls",
                             norm=bool(norm), shift=shift or "none")
            self.clusters.form["how"] = how or "sqrt"
            before = (self.why_stale, self.clusters.why_stale)
            props = self.check()
            if (self.why_stale, self.clusters.why_stale) != before:
                self.send(props)
                rapp.mn_changed()
            return no_update

        @app.callback(*[Output(k, "value", allow_duplicate=True) for k in TR_PICK],
                      Input("tr_status", "children"), State("nmf_tr_pick", "data"), prevent_initial_call=True)
        def nmf_trends_pick(_s, pick):
            """After Trends has read the file NMF pointed it at (and set its defaults), the plots NMF
            asked for."""
            if not pick or self.tr_pick is None:
                return [no_update] * len(TR_PICK)
            self.tr_pick = None
            return [pick.get(k, no_update) for k in TR_PICK]

        @app.callback(Output("nmf_results", "title", allow_duplicate=True),
                      Input("nmf_fits", "value"), Input("nmf_curves", "value"),
                      Input("nmf_bar", "value"), Input("nmf_sort", "value"), Input("nmf_few", "value"),
                      Input("nmf_few_pc", "value"), *[State(f"tr_y1_{i}", "value") for i in range(1, 7)],
                      prevent_initial_call=True)
        def nmf_show(fits, curves, bar, sort, few, few_pc, *y1):
            """The Show options: redraw. Only components above ..: Trends' plots of fractions or amounts, if
            they are still there, get the components it leaves."""
            pc = fnum(few_pc)
            now = (bool(few), min(max(1.0 if pc is None else pc, 0.0), 100.0))
            if now != (self.opts["few"], self.opts["few_pc"]):
                self.opts.update(few=now[0], few_pc=now[1])
                for i, had in enumerate(y1 if self.res is not None else (), 1):
                    for end in ("_pc", "_w"):
                        if had and set(had) <= {c + end for c in self.res.names}:
                            set_props(f"tr_y1_{i}", {"value": [c + end for c in self.kept()]})
            self.opts.update(fits=bool(fits), curves=curves or "shaded", bar=bool(bar),
                             sort=bool(sort))
            if self.res is not None:
                rapp.mn_changed()
            return no_update

        @app.callback(Input("nmf_colour", "value"), Input("cl_colour", "value"), prevent_initial_call=True)
        def recolour(by_component, by_cluster):
            """The Recolour ticks: they set Colour by under Multiple patterns."""
            if "nmf_colour.value" in ctx.triggered_prop_ids:
                rapp.colours.tick("nmf_mixed", by_component)
            if "cl_colour.value" in ctx.triggered_prop_ids:
                rapp.colours.tick("clusters", by_cluster)

        @app.callback(Output("reload_req", "data", allow_duplicate=True),
                      Output("nmf_status", "children", allow_duplicate=True),
                      Input("nmf_add", "n_clicks"), prevent_initial_call=True)
        def nmf_add(_n):
            """Add and view components."""
            if self.res is None:
                return no_update, "NMF: Run first"
            try:
                paths = self.add_components()
            except OSError as e:
                return no_update, f"NMF: could not write the components: {e}"
            return time.time(), (f"NMF: {len(paths)} components added to the pattern list and ticked, the other patterns "
                                 f"unticked: pick Overlay or Waterfall. Files: {os.path.dirname(paths[0])}")

        self.clusters.callbacks()

    def add_components(self):
        """The run's components as pattern files, in the pattern list and the only ones ticked there, in the
        colours the fits have. Returns the files. (The page's rows follow when navigate has reloaded.)"""
        rapp, r = self.rapp, self.res
        paths = nm.write_components(r.folder or self.folder_for(self.ticked(), self.form["out"]), r)
        norm = [os.path.normcase(os.path.abspath(p)) for p in paths]
        keys = [p + "|0" for p in norm]
        mem, picked, ds = rapp.multi, rapp.picked, rapp.ds
        picked["gone"] -= set(norm)
        mem["hidden"] -= set(keys)
        models = rapp.models_now()[0]
        have = {os.path.normcase(os.path.abspath(m["path"])) for m in models}
        if ds.model_file and os.path.normcase(os.path.abspath(ds.model_file)) not in have:
            models = model_entries([ds.model_file]) + models        # one file of many patterns: no list yet
            have.add(os.path.normcase(os.path.abspath(ds.model_file)))
        picked["models"] = extend_models(models, [p for p, n in zip(paths, norm) if n not in have])
        mem["seen"] |= set(keys)
        mem["off"] = {it["key"] for it in rapp.mp_items()} - set(keys)
        mem["color"].update({k: PHASE_COLORS[j % len(PHASE_COLORS)] for j, k in enumerate(keys)})
        rapp.surface["before"] = None
        self.send(self.check())
        return paths

    def show_nmf(self, shift=None):
        """An NMF result has come: the plots draw it rather than the clusters (Trends its values, the
        patterns the component colours). shift: Take out's value, for a run loaded."""
        self.opts.update(trends="values")
        self.rapp.colours.set_by("nmf_mixed")
        set_props("nmf_trends", {"value": "values"})
        if shift is not None:
            self.form["shift"] = shift
            set_props("nmf_shift", {"value": shift})
        self.send(self.check())
        self.new_result()

    def kept(self, row=None):
        """The components to show (Only components above ..): those with more than that share of pattern
        row, or (None) of any pattern in the run; always at least the largest."""
        r = self.res
        if not self.opts["few"]:
            return list(r.names)
        f = np.nan_to_num(np.asarray(r.frac[row] if row is not None else np.max(r.frac, axis=0), dtype=float))
        return [c for c, v in zip(r.names, f) if v > self.opts["few_pc"]] or [r.names[int(np.argmax(f))]]

    @staticmethod
    def send(props):
        """Set component properties from the server: [(id, properties)]."""
        for id_, p in props:
            set_props(id_, p)

    @staticmethod
    def answer(status=no_update, k=no_update, kmax=no_update, bkg=no_update,
               norm=no_update, mp_show=no_update, trends=None, picks=None, pick=no_update, tick=no_update):
        """The values of the panel's result outputs (nmf_go and nmf_tick). mp_show: Multiple
        patterns' Show (Yobs only once there is an NMF result); trends: TR_OUT's values;
        picks: Trends' plot choices set at once (the file Trends shows is not changing); pick: the
        ones to set after Trends has read a new file (nmf_trends_pick)."""
        tr = trends or [no_update] * len(TR_OUT)
        pk = [(picks or {}).get(key, no_update) for key in TR_PICK]
        return (status, k, kmax, bkg, norm, mp_show, *tr, *pk,
                pick, tick)

    def trends_setup(self, tr_file, tr_on):
        """Trends set up with the run's nmf_results.txt (the view is not changed), 2 per row: the
        elbow (error and singular values against k), each pattern's Rp with k = 2 .. k max (k = 1
        only when k max is 1), then fractions, Rp, amounts (net intensity) and dominant component
        (a run written without its elbow kept, by an older version: the last four only). Returns
        answer()'s keywords for it ({} when the run has no results file). tr_file, tr_on: what
        Trends shows now (the same file: the plots are set at once; a new one resets Trends, so
        they are set after that, by nmf_trends_pick)."""
        r = self.res
        path = os.path.join(r.folder, nm.RESULTS) if r is not None and r.folder else ""
        if not path or not os.path.isfile(path):
            return {}
        x = "value" if any(v is not None for v in r.prep.values) else "order"
        el = r.elbow or {}
        plots = []
        if el.get("rp") and len(el["rp"][0]) == r.prep.n:
            rp = [f"Rp_k{k}" for k in el["k"] if k > 1] or [f"Rp_k{el['k'][0]}"]
            plots = [("k", ["error_pc"], ["singular_value"]), (x, rp, [])]
        plots += [(x, [f"{c}_pc" for c in self.kept()], []), (x, ["Rp"], []),
                  (x, [f"{c}_w" for c in self.kept()], []), (x, ["dominant"], [])]
        picks = {}
        for i, (px, y1, y2) in enumerate(plots, 1):
            picks.update({f"tr_x_{i}": px, f"tr_y1_{i}": y1, f"tr_y2_{i}": y2})
        same = is_on(tr_on) and bool(tr_file) and \
            os.path.normcase(os.path.abspath(tr_file)) == os.path.normcase(os.path.abspath(path))
        # each plot its own x (Trends' common x axis would put the pattern plots on the elbow's k)
        if same:
            self.tr_pick = None
            return {"trends": [no_update, no_update, len(plots), 2, False, no_update], "picks": picks}
        self.tr_pick = picks
        return {"trends": [path, True, len(plots), 2, False, no_update], "pick": picks}

    def work(self, job, k, kmax, bkg, norm, shift, out, xr, width, p, tr_file=None, tr_on=None, every=False):
        """A Run (in an NmfJob thread): read and prepare the ticked patterns (every: all listed); the elbow (k = 1 .. k
        max, kept with the run for Trends; the last one reused when nothing it depends on has
        changed); the NMF with k (blank: the elbow's suggestion). The result is set under the app's
        lock."""
        rapp = self.rapp
        got = self.prepared(job, bkg, norm, shift, xr, width, p, every=every)
        if "status" in got:
            return got
        items, prep, shifts = got["items"], got["prep"], got["shifts"]
        folder = self.folder_for(items, out)
        sig = (tuple(prep.keys), tuple(prep.settings["x_range"]), bkg, width, p, bool(norm), min(kmax, prep.n),
               shift, tuple(rapp.mn_geo), tuple(shifts.values()),
               tuple(prep.values))
        if self.elbow is None or self.elbow_sig != sig or not self.elbow.get("rp"):
            self.elbow = nm.elbow(prep.Y, kmax, progress=lambda kj, km, it: job.step(
                f"elbow, k = {kj} of {km}", ((kj - 1) + min(it / nm.ELBOW_ITER, 1.0)) / km))
            self.elbow_sig = sig
        el = self.elbow
        k_used = k or el["knee"] or 2
        t0, best, top = time.monotonic(), [0.0], -np.log10(nm.FINAL_TOL)

        def prog(it, err, change):
            # the bar: how near the error's change is to the tolerance (log scale), or the time or
            # iteration limit, whichever is nearest
            f = -np.log10(max(change, 1e-300)) / top if change < 1 else 0.0
            best[0] = max(best[0], min(f, 1.0), (time.monotonic() - t0) / nm.FINAL_SECONDS, it / nm.FINAL_ITER)
            return job.step(f"k = {k_used}, iteration {it}, error {100 * err:.2f}%", best[0])

        res = nm.run(prep, k_used, progress=prog)
        res.elbow = el
        errs = ", ".join(f"{e:.2f}" for e in el["error_pc"])
        note = (f" Elbow: suggested k {el['knee']}" if el["knee"] else " Elbow: no clear knee") \
            + f" (error % for k = 1..{len(el['k'])}: {errs})."
        try:
            nm.write_run(folder, res)
        except OSError as e:
            note += f" Could not write the files to {folder}: {e}."
        with rapp.lock:
            if job is not self.job:                 # New was pressed meanwhile
                return {}
            self.res, self.fits, self.shifts = res, {}, shifts
        for n_ in prep.settings["notes"]:
            note += f" {n_[0].upper()}{n_[1:]}."
        if job.stop_ev.is_set():
            note += " Stopped by hand."
        return {"status": self.status_text() + note, "done": "nmf",
                "k": k_used if k is None else no_update, "mp_show": "obs",
                **self.trends_setup(tr_file, tr_on)}

    # ---- drawing ----------------------------------------------------------------------------------
    def fit(self, key, pat):
        """The NMF fit of the pattern with this key (pat: its source pattern), or None."""
        r = self.res
        i = r.row(key) if r is not None else None
        if i is None:
            return None
        at = self.rapp.mn_sig(key)                  # moved in Manipulate since: built again
        got = self.fits.get(key)
        if got is None or got[0] != at:
            got = self.fits[key] = (at, r.fit_pattern(i, pat))
        return got[1]

    def range_text(self, pat, drawn=None):
        """'NMF over 2θ 16.5–42.5°, 100 of 206 patterns' where the run is not of all that is drawn (pat,
        and drawn: the keys of the patterns drawn together), else ''."""
        r = self.res
        x0, x1 = r.prep.settings["x_range"]
        span = getattr(pat, "fit_span", None)
        if span is not None:
            part = span[0] > 0 or span[1] < len(pat.x)
        else:
            part = x0 - float(np.min(pat.x)) > 1e-3 * (x1 - x0) or float(np.max(pat.x)) - x1 > 1e-3 * (x1 - x0)
        n_in = sum(1 for k in drawn or () if r.row(k) is not None)
        what = [f"over 2θ {x0:.4g}–{x1:.4g}°" if pat.axis == "2theta" else
                "over x " + "–".join(f"{v:.4g}" if v < 1e4 else f"{v:.0f}" for v in (x0, x1))] if part else []
        if drawn is not None and n_in < len(drawn):
            what.append(f"{n_in} of {len(drawn)} patterns")
        return "NMF " + ", ".join(what) if what else ""

    def colours(self, st):
        """The components' colours in this theme."""
        dark = is_dark(st)
        return [theme_color(PHASE_COLORS[j % len(PHASE_COLORS)], dark) for j in range(self.res.k)]

    def adjust(self, drawn, st):
        """Overlay / waterfall / surface items: the fits (Show the NMF fits) and the drawn order by
        component. (Their colours: topasaid_plotter_colours.)"""
        r = self.res
        if r is None:
            return self.clusters.adjust(drawn, st)
        o, out = self.opts, []
        for it in drawn:
            i = r.row(it.get("key"))
            if i is not None:
                it = dict(it)
                if o["fits"]:
                    it["pat"] = self.fit(it["key"], it["pat"]) or it["pat"]
            out.append(it)
        if o["sort"]:
            score = lambda it: (float(np.dot(np.arange(r.k), r.frac[r.row(it["key"])] / 100))    # noqa: E731
                                if r.row(it.get("key")) is not None else float(r.k))
            out.sort(key=score)
        return self.clusters.adjust(out, st)

    def draw_stale(self, st):
        """Why the run is out of date for the plot being drawn ('' : it is not), and the mark for it."""
        why = self.stale(st.get("bkg_width"), st.get("bkg_p"), self.ticked_keys())
        return why, (f" <b>(out of date: {why}; Run again)</b>" if why else "")

    def decorate(self, fig, mb, st):
        """Overlay / waterfall / surface: a note when a run drawn (fits, colours) no longer matches the
        settings, and of the range and patterns the NMF used when they are not all of those drawn.
        Waterfall: a bar at the left of each pattern of the run, split into its fractions."""
        r, wf, cl = self.res, getattr(mb, "wf_info", None), self.clusters
        drawn = [it for it in mb.items if not is_component(it.get("key") or "")]
        if not drawn:                               # nothing, or a run's components alone
            return
        by, text = st.get("mp_colour_by") or "auto", []
        by_cl = cl.res is not None and by == "clusters"
        why = cl.stale(st.get("bkg_width"), st.get("bkg_p"), self.ticked_keys()) if by_cl else ""
        if why:
            text.append(f"Clusters <b>out of date: {why}; Run again</b>")
        if r is not None and (self.opts["fits"] and st.get("mp_show") == "calc" or self.opts["bar"] or self.opts["sort"]
                or by.startswith("nmf_")):
            why, _ = self.draw_stale(st)
            text += [f"NMF k = {r.k} <b>out of date: {why}; Run again</b>"] if why else []
            text += [t for t in [self.range_text(drawn[0]["pat"], [it.get("key") for it in drawn])] if t]
        if text:
            fig.add_annotation(xref="paper", yref="paper", x=0.01, y=0.99, xanchor="left", yanchor="top",
                               showarrow=False, text="<br>".join(text), align="left")
        if r is None or not self.opts["bar"] or st.get("view") != "waterfall" or not wf or mb.ysc == "log":
            return
        step = wf["tall"] * wf["yoff"] / 100.0
        if step <= 0:
            return
        first = {}
        for t, key in sorted(mb.trace_keys.items()):
            first.setdefault(key, t)
        xr = mb.xr
        x0 = xr[0] + 0.004 * (xr[1] - xr[0])
        x1 = x0 + 0.014 * (xr[1] - xr[0])
        cols = self.colours(st)
        h = 0.8 * step
        for key, t in first.items():
            i = r.row(key)
            if i is None:
                continue
            y = np.asarray(fig.data[t].y, dtype=float)
            y = y[np.isfinite(y)]
            if not y.size:
                continue
            base = float(np.percentile(y, 5))
            lo = base
            for j in range(r.k):
                hj = h * r.frac[i, j] / 100.0
                if hj > 0:
                    fig.add_shape(type="rect", xref="x", yref="y", x0=x0, x1=x1, y0=lo, y1=lo + hj,
                                  line=dict(width=0), fillcolor=cols[j], layer="above")
                lo += hj

    def single_figure(self, key, st, thin):
        """The single view of a pattern in the run (Show the NMF fits): its fit, the components drawn
        as the panel says; None for any other pattern (the app draws it as usual)."""
        if self.res is None or not self.opts["fits"]:
            return None
        src = self.rapp.pattern_at(st.get("pattern"))
        f = self.fit(key, src) if src is not None else None
        if f is None:
            return None
        mode = {"lines": "lines", "shaded": "shaded", "stacked": "stacked_fill"}.get(self.opts["curves"], "lines")
        # no hkl ticks, sticks or pie (components have no reflections or wt%); no formula subscripts
        # (C1 is a component, not carbon)
        show = [v for v in (st.get("show") or []) if v not in ("ticks", "sticks", "pie", "subs")]
        i = self.res.row(key)
        kept = self.kept(i)
        s2 = dict(st, phase_mode=mode, show=show, phases=kept if self.opts["few"] else None,
                  _kept_only=self.opts["few"])
        fig = build_figure(_OneFit(self.rapp.ds, f), s2, thin)
        text = f"NMF k = {self.res.k}: Rp {self.res.rp[i]:.2f}%  " + "  ".join(
            f"{c} {v:.0f}%" for c, v in zip(self.res.names, self.res.frac[i]) if c in kept) + self.draw_stale(st)[1]
        part = self.range_text(f)
        text += f"<br>{part}" if part else ""
        fig.add_annotation(xref="paper", yref="paper", x=0.01, y=0.99, xanchor="left", yanchor="top",
                           showarrow=False, text=text, align="left")
        return fig

    # ---- an ordered file list ----------------------------------------------------------------------
    def list_paths(self, typed, req):
        """Open… of one .list file (or its path typed): its pattern files in its order (the numbers
        after them kept for the run's value column); None for anything else."""
        cand = (typed or "").strip().strip('"') or None
        if cand is None and req and not req.get("folder") and len(req.get("paths") or []) == 1:
            cand = req["paths"][0]
        if not cand or not cand.lower().endswith(".list") or not os.path.isfile(cand):
            return None
        got = [(f, v) for f, v in nm.read_list(cand) if os.path.isfile(f)]
        self.list_values = {os.path.normcase(os.path.abspath(f)): v for f, v in got if v is not None}
        return [f for f, _ in got]

    # ---- sessions -------------------------------------------------------------------------------
    def session_out(self, pk, key_rel, tmp):
        """The run into a session being written: its files (written into tmp, packed under nmf/)
        and its patterns' keys as the session's."""
        r, clusters = self.res, self.clusters.session_out(pk, key_rel, tmp)
        rest = {"opts": dict(self.opts), "form": dict(self.form), "clusters": clusters}
        if r is None:
            return rest if clusters else None
        folder = r.folder
        try:
            nm.write_run(tmp, r)
        finally:
            r.folder = folder
        rel = pk.add(os.path.join(tmp, nm.RUN_JSON), "nmf")
        for name in (nm.RUN_NPZ, nm.RESULTS, nm.COMPONENTS, nm.ELBOW):
            pk.add(os.path.join(tmp, name), "nmf")
        return {"run": rel, "keys": [key_rel(k) for k in r.prep.keys], **rest}

    def session_in(self, data, ab, key_ab):
        """A session being opened: its run, with the keys of the unpacked files."""
        self.res, self.fits, self.rev = None, {}, self.rev + 1
        data = data or {}
        self.clusters.session_in(data.get("clusters"), ab, key_ab)
        # (settings of a session older than an option or a setting: as they were then)
        self.opts.update({k: v for k, v in (data.get("opts") or {}).items() if k in OPTS})
        form = data.get("form")
        if form:
            self.form.update({"shift": "none", **{k: v for k, v in form.items() if k in self.form}})
        if not data.get("run"):
            return
        try:
            res = nm.read_run(os.path.dirname(ab(data["run"])))
        except Exception:                       # noqa: BLE001 - damaged files: the session without them
            return
        res.prep.keys = [key_ab(k) if k else f"(not in the session)|{i}" for i, k in enumerate(data.get("keys") or [])]
        self.res, self.shifts = res, self.shifts_now(res.prep.keys)
