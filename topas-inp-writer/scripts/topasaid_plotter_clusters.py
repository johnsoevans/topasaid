"""The clusters of the plotter's Multivariate panel: the ticked
patterns sorted into clusters of similar ones (cluster_patterns.py), drawn in Trends as a tree
above a map.

ClusterPanel belongs to NmfPanel (topasaid_plotter_nmf.py: self.clusters), which shares its Data
settings and its job (progress, Stop), and calls:
    section()             the Clusters controls
    callbacks()           theirs
    work()                a run, in NmfPanel's job thread
    show()                its result drawn, the panel set to match
    stale(), note_text()  whether the clusters still match the settings, in words
    adjust()              overlay / waterfall / surface: colours and order by cluster
    tree_on(), trends_figure()   the tree and map (Trends, when 'Trends shows' is the tree)
    colours_and_tags()    the pattern list: each row's cluster colour and number
    session_out(), session_in()

Moving the cut only cuts the same tree elsewhere, so it is quick; Run compares the patterns again.
clusters.js drags the cut in the tree (TreeFigure.build's meta says where it is).
"""
import math
import os

import numpy as np
import plotly.graph_objects as go
from dash import ctx, dcc, html, Input, no_update, Output, set_props, State
from dash.exceptions import PreventUpdate

from topasaid_plotter_multi import MP_OUT
from plotly.subplots import make_subplots

import cluster_patterns as cp
from topasaid_plotter_figure import is_dark, PlotBase, theme_color
from topasaid_plotter_trends import PALETTE
from topasaid_plotter_ui import _bar, _btn, _radio, _row, _tick, _tip

ALONE = "#9a9a9a"               # a cluster of one, and the tree above the cut
FULL_TREE = 400                 # more patterns than this: each cluster a block, its inner joins not drawn
OPTS = {"cl_sort": False, "trends": "values"}


class TreeFigure(PlotBase):
    """The tree (top) and the map of the patterns (below), coloured by cluster."""

    def __init__(self, cl, st, current=None, thin=True, drawing=0):
        super().__init__(st, "native", thin)
        self.cl, self.current, self.shapes = cl, current, []
        self.drawing = drawing          # its number: in customdata, so that the same point clicked in a later
                                        # drawing is a new click to Dash (it does not pass on an equal one)

    def build(self, warning=""):
        """The dendrogram above, the map of the patterns below, as a Plotly figure; warning: a line written on
        it."""
        cl = self.cl
        n, cols = cl.prep.n, [self.tc(c) for c in cluster_colours(cl)]
        self.fig = fig = make_subplots(rows=2, cols=1, row_heights=[0.5, 0.5], vertical_spacing=0.13)
        many = n > 1000
        dots = go.Scattergl if many else go.Scatter
        ms = max(self.ms * 1.6, 4 if many else 6)
        grey = self.tc(ALONE)

        # ---- the tree: joins below the cut in their cluster's colour, those above in grey
        node_c = np.concatenate([cl.labels, np.zeros(n - 1, dtype=int)])
        seg = {}
        for i, (a, b, h, _) in enumerate(cl.Z):
            a, b = int(a), int(b)
            if h <= cl.cut:
                node_c[n + i] = node_c[a]
                if n > FULL_TREE:
                    continue
            c = int(node_c[n + i])
            xs, ys = seg.setdefault(cols[c - 1] if c else grey, ([], []))
            xa, xb, ha, hb = cl.node_x[a], cl.node_x[b], cl.node_h[a], cl.node_h[b]
            xs += [xa, xa, xb, xb, None]
            ys += [ha, h, h, hb, None]
        for col, (xs, ys) in seg.items():
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", hoverinfo="skip", showlegend=False,
                                     line=dict(color=col, width=max(self.lw, 1))), row=1, col=1)
        top = {c: max((i for i in np.flatnonzero(node_c == c)), key=lambda i: cl.node_h[i]) for c in cl.size}
        span = {}
        for x, i in enumerate(cl.order):
            c = int(cl.labels[i])
            span[c] = (span.get(c, (x, x))[0], x)
        if n > FULL_TREE:
            block = {}
            for c, (x0, x1) in span.items():
                if x1 > x0:
                    xs, ys = block.setdefault(cols[c - 1], ([], []))
                    xs += [x0, cl.node_x[top[c]], x1, x0, None]
                    ys += [0, cl.node_h[top[c]], 0, 0, None]
            for col, (xs, ys) in block.items():
                fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", fill="toself", line=dict(color=col, width=1),
                                         hoverinfo="skip", showlegend=False), row=1, col=1)
        hover = [f"{cl.prep.labels[i]}<br>cluster {c} ({cl.size[c]} patterns)"
                 + (", its most typical" if cl.medoid[c] == i else f"<br>distance to the most typical {cl.to_typical[i]:.3f}")
                 + f"<br>silhouette {cl.sil[i]:.2f}" for i, c in enumerate(map(int, cl.labels))]
        # customdata: [hover, pattern key, '' (Trends' own clicks: none), cluster (0: this is a pattern), the drawing]
        cd = lambda rows: [[hover[i], cl.prep.keys[i], "", 0, self.drawing] for i in rows]          # noqa: E731
        tip = "%{customdata[0]}<extra></extra>"
        fig.add_trace(dots(x=np.arange(n), y=np.zeros(n), mode="markers", customdata=cd(cl.order), hovertemplate=tip,
                           name="patterns", showlegend=False,
                           marker=dict(color=[cols[cl.labels[i] - 1] for i in cl.order], symbol="square", size=ms)),
                      row=1, col=1)
        fig.add_shape(type="line", xref="x domain", yref="y", x0=0, x1=1, y0=cl.cut, y1=cl.cut,
                      line=dict(color=self.ink, width=max(self.axw, 1.6), dash="dash"))
        # a numbered box under each cluster (of two or more when there are many): a click overlays it
        tall = max(cl.top, cl.cut) or 1.0
        boxed = [c for c in cl.size if cl.size[c] > 1 or cl.k <= 20]
        ctip = {c: f"cluster {c}: {cl.size[c]} patterns<br>most typical: {cl.prep.labels[cl.medoid[c]]}"
                   + (f"<br>least typical: {cl.prep.labels[cl.members(c)[-1]]}" if cl.size[c] > 2 else "")
                   + "<br><b>click: overlay its patterns</b>" for c in boxed}
        num = dict(self.font, size=max(self.font["size"] * 0.85, 8), color="#ffffff")
        side = num["size"] * 1.7
        fig.add_trace(go.Scatter(x=[0.5 * sum(span[c]) for c in boxed], y=[-0.075 * tall] * len(boxed),
                                 mode="markers+text", text=[str(c) for c in boxed], textfont=num, name="clusters",
                                 customdata=[[ctip[c], "", "", c, self.drawing] for c in boxed], hovertemplate=tip, showlegend=False,
                                 marker=dict(symbol="square", size=side, color=[cols[c - 1] for c in boxed])),
                      row=1, col=1)

        # ---- the map
        fig.add_trace(dots(x=cl.xy[:, 0], y=cl.xy[:, 1], mode="markers", customdata=cd(range(n)), hovertemplate=tip,
                           name="map", showlegend=False,
                           marker=dict(color=[cols[c - 1] for c in cl.labels], size=ms * 1.3,
                                       line=dict(color=self.bg, width=0 if many else 1))), row=2, col=1)
        big = [c for c in boxed if cl.size[c] > 1]
        fig.add_trace(go.Scatter(x=[cl.xy[cl.medoid[c], 0] for c in big], y=[cl.xy[cl.medoid[c], 1] for c in big],
                                 mode="markers+text", text=[str(c) for c in big], textfont=num, name="cluster numbers",
                                 customdata=[[ctip[c], "", "", c, self.drawing] for c in big], hovertemplate=tip, showlegend=False,
                                 marker=dict(symbol="square", size=side, color=[cols[c - 1] for c in big],
                                             line=dict(color=self.bg, width=1))), row=2, col=1)
        if self.current is not None:                    # a ring round the pattern shown, in both
            i = self.current
            ring = dict(color="rgba(0,0,0,0)", size=ms * 2.2, line=dict(color=self.ink, width=2))
            where = int(np.flatnonzero(cl.order == i)[0])
            for r, x, y in ((1, where, 0), (2, cl.xy[i, 0], cl.xy[i, 1])):
                fig.add_trace(go.Scatter(x=[x], y=[y], mode="markers", hoverinfo="skip", showlegend=False,
                                         name="pattern shown", marker=ring), row=r, col=1)

        ax = dict(showgrid=False, zeroline=False, showline=True, mirror=True, ticks="outside", tickfont=self.font,
                  linecolor=self.c_frame, linewidth=self.axw, tickwidth=self.axw, tickcolor=self.c_frame)
        t = lambda s: dict(text=s, font=self.tfont)                                    # noqa: E731
        fig.update_xaxes(row=1, col=1, title=t("patterns, similar ones together"), range=[-1, n], **dict(
            ax, ticks="", showticklabels=False))
        fig.update_yaxes(row=1, col=1, title=t("distance"), range=[-0.15 * tall, 1.04 * tall], tickmode="array",
                         tickvals=(tv := _ticks(tall)), ticktext=[f"{v:g}" for v in tv], **ax)
        fig.update_xaxes(row=2, col=1, title=t(f"map (close = similar; shows {100 * cl.map_share:.0f}% of the spread)"), **ax)
        fig.update_yaxes(row=2, col=1, **ax)
        if warning:
            self.annotations.append(dict(xref="paper", yref="paper", x=0.01, y=0.99, xanchor="left", yanchor="top",
                                         showarrow=False, align="left", text=warning, font=self.font))
        self.add_title()
        shapes = list(fig.layout.shapes)
        self._layout(False)
        # uirevision: a zoom is kept while the cut moves, not when there is another tree
        # meta: for clusters.js, which drags the cut (the joins' heights: how many clusters a cut gives)
        fig.update_layout(shapes=shapes, uirevision=f"tree {n} {cl.top:.6f}",
                          meta={"tree": {"cut": cl.cut, "joins": [round(float(h), 5) for h in cl.Z[:, 2]]}})
        return fig


def _ticks(top):
    """Round numbers from 0 to top, 4 to 8 of them."""
    step = 10 ** math.floor(math.log10(top)) if top > 0 else 1.0
    step = next(s for s in (step / 5, step / 2, step, 2 * step) if top / s <= 7)
    return [round(k * step, 10) for k in range(int(top / step) + 1)]


def cluster_colours(cl):
    """A colour for each cluster, along the tree; clusters of one are grey."""
    big = [c for c in cl.size if cl.size[c] > 1]
    return [PALETTE[big.index(c) % len(PALETTE)] if cl.size[c] > 1 else ALONE for c in cl.size]


class ClusterPanel:
    """The Clusters part of the Multivariate panel: the clusters shown, their controls and drawings."""
    def __init__(self, nmf):
        self.nmf, self.rapp, self.opts = nmf, nmf.rapp, nmf.opts
        self.res = None                         # the clusters shown (cluster_patterns.Clusters)
        self.shifts = {}                        # pattern key -> its Manipulate shift when they were made
        self.form = {"how": "sqrt"}
        self.drawing = 0                        # counts the trees drawn (TreeFigure)
        self.why_stale = ""                     # why they are out of date ('': they are not), as last checked

    # ---- the panel --------------------------------------------------------------------------------
    def slider(self):
        """The slider's values for the clusters shown."""
        cl = self.res
        top = math.ceil(1.02e3 * cl.top) / 1e3 if cl else 0.5
        return {"min": 0, "max": max(top, 0.01), "value": round(cl.cut, 3) if cl else 0.2, "disabled": cl is None}

    def finer_off(self):
        """The Finer cut button's properties: greyed when no finer cut is as good."""
        return {"disabled": not (self.res and self.res.finer)}

    def note_text(self):
        """The line under the slider: how many clusters, and any caution, or why they are out of date."""
        cl = self.res
        if cl is None:
            return ""
        big, one = (sum(1 for n in cl.size.values() if f(n)) for f in (lambda n: n >= 3, lambda n: n == 1))
        if self.why_stale:
            return f"Out of date: {self.why_stale}. Run again."
        why = cl.caution()
        return (f"{cl.k} clusters of {cl.prep.n} patterns at {cl.cut:.3g}: {big} of three or more, {one} of one."
                + (f"\nCaution: {why}." if why else "")
                + (f"\nFiner cut: {cl.finer_text()}." if cl.finer_text() else "")
                + ("" if self.rapp_view_tree() else "\nSet 'Trends shows' to tree and map to see them."))

    def rapp_view_tree(self):
        """Whether Trends is set to show the tree and map."""
        return self.opts["trends"] == "tree"

    def section(self, state):
        """The controls; state: NmfPanel.check's properties (the results greyed or not)."""
        tip = lambda key, text, comp: html.Div([comp, _tip(key + "_box", text)], id=key + "_box")    # noqa: E731
        o = self.opts
        return [
            tip("cl_how", "√I: weak peaks count too.\nI: the strongest peaks decide.\n"
                          "I + ranks: I averaged with a rank correlation.",
                _row("Compare", _radio("cl_how", [("sqrt", "√I"), ("linear", "I"), ("ranks", "I + ranks")],
                                       self.form["how"]))),
            html.Div(className="rp-grid2", children=[
                _btn("Run on ticked", "cl_run", primary=True), _btn("Run on all", "cl_run_all"),
                _btn("Load run", "cl_load")]),
            _tip("cl_run_all", "The same for every pattern in the list. The ticks stay as they are, so the plots do "
                               "not draw them all: quicker for a large set."),
            _tip("cl_run", "Sorts the ticked patterns into clusters over the x zoom; Trends shows the tree and map.\n"
                           "Warning: A phase of a few wt% may not show, and a gradual series is cut into pieces."),
            _tip("cl_load", "Show a saved run (from the folder under Data)."),
            html.Div(self.note_text(), id="cl_note", className="rp-note", style={"whiteSpace": "pre-line"}),
            html.Div(id="cl_results", className=state["cl_results"]["className"], children=[
            tip("cl_cut", "Patterns joined below this distance are one cluster (0: identical, 0.5: nothing in common).\n"
                          "Or drag the dashed line in the tree, or click at a height.",
                _row("Cut at", html.Div(dcc.Slider(id="cl_cut", step=0.001, marks=None, updatemode="mouseup",
                                                   **self.slider()), className="rp-slider"), stack=True)),
            _bar(_btn("Suggested cut", "cl_suggest"), _btn("Finer cut", "cl_finer", **self.finer_off()),
                 _btn("Tick typical", "cl_typical"), cls="rp-fill"),
            _tip("cl_suggest", "The cut that separates the clusters best: a starting point."),
            _tip("cl_finer", "A second cut, with more clusters, that separates them about as well: it may split a kind of\n"
                             "sample by amounts or peak widths. Greyed when there is none."),
            _tip("cl_typical", "Tick only the most typical pattern of each cluster."),
            tip("nmf_trends", "tree and map: click a pattern to show it, a numbered box to overlay its cluster.\n"
                              "values: the plots set under Trends.",
                _row("Trends shows", _radio("nmf_trends", [("tree", "tree and map"), ("values", "values")], o["trends"]))),
            tip("cl_colour", "In the plots and the pattern list. Replaces the component colours.\n"
                "More choices: Colours and shading, under Multiple patterns.",
                _tick("cl_colour", "recolour by cluster", self.rapp.st.get("mp_colour_by") == "clusters")),
            tip("cl_sort", "Draw the patterns in the tree's order. Needs Multiple patterns' Order by: list order.",
                _tick("cl_sort", "sort by cluster (drawn order only)", o["cl_sort"])),
            ]),
        ]

    def stale(self, width, p, keys=None, form=None):
        """Why the clusters shown no longer match the Data settings, or ''. Unticking patterns does not
        count (a click on a cluster does it); ticking one that was not in the run does."""
        cl = self.res
        if cl is None:
            return ""
        why = self.nmf.data_stale(cl.prep.settings, width, p, form)
        if why:
            return why
        if self.form["how"] != cl.how:
            return "Compare changed"
        if keys is not None and set(keys) - set(cl.prep.keys):
            return "more patterns ticked"
        if any(self.rapp.mn_sig(k) != self.shifts.get(k) for k in cl.prep.keys):
            return "shifts changed (Manipulate)"
        return ""

    # ---- a run --------------------------------------------------------------------------------------
    def work(self, job, bkg, shift, out, xr, width, p, how, every=False):
        """Clusters of the ticked patterns, or of every one listed (in the job thread). Always on patterns normalised by area,
        which does not matter to a correlation."""
        got = self.nmf.prepared(job, bkg, True, shift, xr, width, p, how, least=3, every=every)
        if "status" in got:
            return {"status": got["status"].replace("NMF", "Clusters", 1)}
        prep = got["prep"]
        job.step("comparing the patterns", 0.95)
        cl = cp.run(prep, how)
        cl.recut(round(cl.suggested, 3))
        note = ""
        try:
            cp.write_run(self.folder_for(got["items"], out), cl)
        except OSError as e:
            note = f" Could not write the files: {e}."
        with self.rapp.lock:
            if job is not self.nmf.job:             # New was pressed meanwhile
                return {}
            self.res, self.shifts = cl, got["shifts"]
        for n_ in prep.settings["notes"]:
            note += f" {n_[0].upper()}{n_[1:]}."
        return {"status": self.status_text() + note, "done": "clusters"}

    def folder_for(self, items, typed):
        """The folder a run is written to: the one typed, else the default beside the patterns."""
        typed = (typed or "").strip().strip('"')
        if typed:
            return typed
        paths = [p.file for _, _, p in items if getattr(p, "file", None)] or [self.rapp.ds.source or os.getcwd()]
        return cp.default_folder(paths)

    def status_text(self):
        """The status line for the clusters shown."""
        cl = self.res
        return (f"Clusters: {cl.summary()}." + (f" Caution: {cl.caution()}." if cl.caution() else "")
                + self.nmf.shift_text(cl.prep) + (f" Files: {cl.folder}" if cl.folder else ""))

    def show(self):
        """New clusters: drawn (Trends the tree, the patterns coloured by cluster), the panel set to match."""
        self.opts.update(trends="tree")
        self.rapp.colours.set_by("clusters")
        self.nmf.send([("cl_cut", self.slider()), ("cl_finer", self.finer_off()), ("nmf_trends", {"value": "tree"})]
                      + self.nmf.check())
        self.nmf.new_result()

    def saved(self):
        """The saved run follows the cut (not worth an error: the folder may have gone)."""
        try:
            if self.res.folder:
                cp.write_cut(self.res.folder, self.res)
        except OSError:
            pass

    # ---- callbacks ----------------------------------------------------------------------------------
    def callbacks(self):
        """Run and load, the cut slider, what is shown, ticking clusters, and clicks on the tree and map."""
        app, rapp = self.rapp.app, self.rapp

        @app.callback(Output("nmf_status", "children", allow_duplicate=True),
                      Output("nmf_tick", "disabled", allow_duplicate=True),
                      Input("cl_run", "n_clicks"), Input("cl_load", "n_clicks"), Input("cl_run_all", "n_clicks"),
                      State("cl_how", "value"), State("nmf_bkg", "value"), State("nmf_shift", "value"),
                      State("nmf_out", "value"), State("zoom", "data"), State("xunit", "value"),
                      State("x_min", "value"), State("x_max", "value"), State("bkg_width", "value"),
                      State("bkg_p", "value"), prevent_initial_call=True, locked=False)
        def cl_go(_r, _l, _ra, how, bkg, shift, out, zoom, xunit, xmin, xmax, width, p):
            self.nmf.asls_now = (width, p)
            busy = self.nmf.busy()
            if busy:
                return busy, no_update
            if ctx.triggered_id == "cl_load":
                with rapp.lock:
                    items = self.nmf.ticked()
                folder = self.folder_for(items, out)
                try:
                    cl = cp.read_run(folder)
                except Exception as e:          # noqa: BLE001 - no files, or damaged ones (zip, json, ...)
                    return f"Clusters: no run to load in {folder} ({e})", no_update
                with rapp.lock:
                    self.res = cl
                    self.shifts = self.nmf.shifts_now(cl.prep.keys)
                    self.form["how"] = cl.how
                    s = cl.prep.settings
                    self.nmf.form.update(bkg=s["background"], shift=s.get("shifts_asked", "none"))
                    self.nmf.send([("cl_how", {"value": cl.how}), ("nmf_bkg", {"value": self.nmf.form["bkg"]}),
                                   ("nmf_shift", {"value": self.nmf.form["shift"]})])
                    self.show()
                n = sum(1 for key, _, _ in items if cl.row(key) is not None)
                return (f"{self.status_text()} Loaded: {n} of the {len(items)} ticked patterns are in it.", no_update)
            self.form["how"] = how or "sqrt"
            w, pp = self.nmf.asls(width, p)
            args = dict(bkg=bkg or "asls", shift=shift or "none", out=out, xr=self.nmf.x_range(zoom, xunit, xmin, xmax),
                        width=w, p=pp, how=self.form["how"], every=ctx.triggered_id == "cl_run_all")
            self.nmf.start(lambda job: self.work(job, **args), "Clusters")
            return "Clusters: running…", False

        @app.callback(Output("cl_note", "children"), Input("cl_cut", "value"), prevent_initial_call=True)
        def cl_recut(cut):
            """The slider: the same tree cut elsewhere."""
            cl = self.res
            if cl is None or cut is None or abs(float(cut) - cl.cut) < 1e-9:
                raise PreventUpdate
            cl.recut(cut)
            self.saved()
            rapp.mn_changed()                       # redraws, without the lists being built again
            return self.note_text()

        @app.callback(Output("cl_cut", "value", allow_duplicate=True), Input("cl_suggest", "n_clicks"),
                      prevent_initial_call=True)
        def cl_suggested(_n):
            return round(self.res.suggested, 3) if self.res else no_update

        @app.callback(Output("cl_cut", "value", allow_duplicate=True), Input("cl_finer", "n_clicks"),
                      prevent_initial_call=True)
        def cl_finer(_n):
            return round(self.res.finer[1], 3) if self.res and self.res.finer else no_update

        @app.callback(Output("nmf_note", "title"), Input("cl_sort", "value"),
                      Input("nmf_trends", "value"), prevent_initial_call=True)
        def cl_show(sort, trends):
            """What the plots draw of the clusters."""
            before = (self.opts["cl_sort"], self.opts["trends"])
            now = (bool(sort), trends or "values")
            if now == before:
                raise PreventUpdate
            self.opts.update(cl_sort=now[0], trends=now[1])
            if self.res is not None:
                rapp.mn_changed()
                set_props("cl_note", {"children": self.note_text()})
            return no_update

        def tick_only(keys):
            """Exactly these patterns ticked."""
            rapp.multi["off"] = {it["key"] for it in rapp.mp_items()} - set(keys)
            rapp.surface["before"] = None
            return rapp.mp_changed()

        @app.callback(*MP_OUT, Output("nmf_status", "children", allow_duplicate=True), Input("cl_typical", "n_clicks"),
                      prevent_initial_call=True)
        def cl_ticks(_n):
            cl, listed = self.res, [it["key"] for it in rapp.mp_items()]
            keys = [cl.prep.keys[i] for i in cl.medoid.values()] if cl is not None else []
            keys = [k for k in keys if k in set(listed)]
            if not keys:
                return no_update, no_update, ("Clusters: Run first" if cl is None else
                                              "Clusters: none of their patterns are listed")
            return *tick_only(keys), f"Clusters: the most typical pattern of each of the {cl.k} clusters ticked"

        @app.callback(*MP_OUT, Output("model", "value", allow_duplicate=True),
                      Output("pattern", "value", allow_duplicate=True), Output("view", "value", allow_duplicate=True),
                      Output("nmf_status", "children", allow_duplicate=True),
                      Input("graph", "clickData"), State("view", "value"), prevent_initial_call=True)
        def cl_click(click, view):
            """The tree and map: a pattern's point shows it (as a click on its row in the list); a cluster's
            number ticks just its patterns and overlays them."""
            pts = (click or {}).get("points") or []
            cd = pts[0].get("customdata") if pts else None
            if view != "trends" or not self.tree_on() or not isinstance(cd, (list, tuple)) or len(cd) != 5:
                raise PreventUpdate
            cl = self.res
            listed = {it["key"]: it for it in rapp.mp_items()}
            if cd[3]:
                keys = [cl.prep.keys[i] for i in cl.members(int(cd[3]))]
                have = [k for k in keys if k in listed]
                if not have:
                    return (no_update,) * 5 + ("Clusters: none of its patterns are listed",)
                it = listed[have[0]]                # the most typical one is the pattern shown
                return (*tick_only(have), rapp.model_id(it["path"]) if rapp.mp_files() else no_update,
                        int(have[0].rsplit("|", 1)[1]), "overlay",
                        f"Cluster {int(cd[3])}: its {len(have)} patterns ticked. Choose Trends for the tree again; "
                        "Tick all, above the plot, ticks the rest.")
            it = listed.get(cd[1])
            if it is None:
                return (no_update,) * 5 + ("Clusters: that pattern is not listed",)
            return (no_update, no_update, rapp.model_id(it["path"]) if rapp.mp_files() else no_update, int(cd[1].rsplit("|", 1)[1]), no_update,
                    no_update)

    # ---- drawing ------------------------------------------------------------------------------------
    def tree_on(self):
        """Whether Trends draws the tree and map: chosen, and a pattern of the run is still listed (not after
        another folder has been opened)."""
        if self.res is None or self.opts["trends"] != "tree":
            return False
        keys = set(self.res.prep.keys)
        return any(it["key"] in keys for it in self.rapp.mp_items())

    def sig(self):
        """What a drawing depends on here (RietApp.draw_sig)."""
        cl = self.res
        return (cl.cut, self.why_stale, tuple(self.opts[k] for k in OPTS)) if cl is not None else None

    def trends_figure(self, st, thin, current):
        """(figure, note) of the tree and map."""
        cl = self.res
        why = self.stale(st.get("bkg_width"), st.get("bkg_p"), self.nmf.ticked_keys())
        text = f"<b>out of date: {why}; Run again</b>" if why else ""
        if cl.caution():
            text += ("<br>" if text else "") + f"caution: {cl.caution()}"
        self.drawing += 1
        fig = TreeFigure(cl, st, cl.row(current), thin, self.drawing).build(text)
        if why:                                 # greyed, as the panel's results are
            fig.update_traces(opacity=0.4)
        return fig, f"Trends shows the clusters' tree and map ({cl.summary()}); 'Trends shows' under Multivariate changes it"

    def adjust(self, drawn, st):
        """Overlay / waterfall / surface items: the drawn order by cluster."""
        cl = self.res
        if cl is None:
            return drawn
        if self.opts["cl_sort"]:
            place = {cl.prep.keys[i]: x for x, i in enumerate(cl.order)}
            drawn = sorted(drawn, key=lambda it: place.get(it.get("key"), len(place)))
        return drawn

    def pattern_colours(self, keys, st):
        """Each pattern's cluster colour; None for one not in the run."""
        cl = self.res
        if cl is None:
            return [None] * len(keys)
        cols = [theme_color(c, is_dark(st)) for c in cluster_colours(cl)]
        return [None if (i := cl.row(k)) is None else cols[cl.labels[i] - 1] for k in keys]

    def colours_and_tags(self, st):
        """({pattern key: colour}, {pattern key: cluster number}) for the pattern list, or ({}, {})."""
        cl = self.res
        if cl is None or st.get("mp_colour_by") != "clusters":
            return {}, {}
        cols = [theme_color(c, is_dark(st)) for c in cluster_colours(cl)]
        return ({k: cols[c - 1] for k, c in zip(cl.prep.keys, cl.labels)},
                {k: str(int(c)) for k, c in zip(cl.prep.keys, cl.labels)})

    # ---- sessions -----------------------------------------------------------------------------------
    def session_out(self, pk, key_rel, tmp):
        """The clusters' part of a session: their files added to the zip through pk; None without any."""
        cl = self.res
        if cl is None:
            return None
        folder = cl.folder
        try:
            cp.write_run(tmp, cl)
        finally:
            cl.folder = folder
        rel = pk.add(os.path.join(tmp, cp.RUN_JSON), "clusters")
        for name in (cp.RUN_NPZ, cp.RESULTS):
            pk.add(os.path.join(tmp, name), "clusters")
        return {"run": rel, "keys": [key_rel(k) for k in cl.prep.keys], "form": dict(self.form)}

    def session_in(self, data, ab, key_ab):
        """Restore the clusters from a session's part (none when their files are damaged)."""
        self.res = None
        if not data or not data.get("run"):
            return
        try:
            cl = cp.read_run(os.path.dirname(ab(data["run"])))
        except Exception:                       # noqa: BLE001 - damaged files: the session without them
            return
        cl.prep.keys = [key_ab(k) if k else f"(not in the session)|{i}" for i, k in enumerate(data.get("keys") or [])]
        self.res, self.shifts = cl, self.nmf.shifts_now(cl.prep.keys)
        self.form.update(data.get("form") or {})
