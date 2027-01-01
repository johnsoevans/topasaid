"""RietApp's labels (a mixin of topasaid_plotter.RietApp): text put on the plot by clicking it with the label
button on, and the Labels group of the Peak search and labels panel.

self.labels: [{'id', 'key' (the pattern's list key), 'x' (the file's own x: Manipulate's shift is added when it is
drawn), 'y' (counts in the file), 'text' (None: the position), 'color' (None: the text colour), 'align' (left |
center | right of x), 'rot' (up the page), 'on', 'exact' (put or moved by hand: its text is not lifted over
the curves)}]. A label belongs to the pattern it was put on and moves with it
(shift, scale, waterfall step, x units). Kept in a session, not in the settings files. Drawn by
PlotBase.draw_labels (topasaid_plotter_figure.py); clicks and edits come from topasaid_plotter_assets/labels.js.
"""
import math
import os
import time

import dash_bootstrap_components as dbc
import numpy as np
from dash import ctx, dcc, html, Input, no_update, Output, State
from dash.exceptions import PreventUpdate

from pattern_ops import conv_x, set_bkg_estimate
from plot_library import PEAKS_SUFFIX
from read_riet import fnum
from topasaid_plotter_figure import INK, is_on, label_text, x_in_file, x_shifted
from topasaid_plotter_ui import (_bar, _btn, _colour, _fold, _note, _num, _row, _row_style, _swatch, _tick, _tip, DEL_TIP,
                                 LIST_BOX)

SNAP_PX = 8              # a click takes the nearest peak top within this many px
TOP_PX = 5               # ... a point that is the highest within this many px either side
ALIGN = {"left": ("center", "bi-text-left"), "center": ("right", "bi-text-center"),      # the next one, its icon
         "right": ("left", "bi-text-right")}
NO_ROWS = "No labels yet: turn on the label button above the plot and click a peak."


class Labels:
    """The labels part of RietApp (state: the module's docstring)."""

    def lb_restore(self, labels=()):
        """Replace the labels (a session opened, or a new list: none)."""
        self.labels[:] = [dict({"text": None, "color": None, "align": "center", "rot": False, "on": True, "exact": False}, **lb)
                          for lb in labels if lb.get("key")]
        for lb in self.labels:
            lb["id"] = self.lb_id()

    def lb_id(self):
        """A new label's id."""
        self.lb_count += 1
        return f"lb{self.lb_count}"

    def lb_of(self, key=None):
        """The labels to draw, {pattern key: [labels]} (key: that pattern's alone)."""
        out = {}
        for lb in self.labels:
            if lb["on"] and key in (None, lb["key"]):
                out.setdefault(lb["key"], []).append(lb)
        return out

    # ---- the panel ------------------------------------------------------------------------------
    def labels_group(self):
        """The Labels pull-down of the Peak search and labels panel."""
        st = self.st
        return _fold("labels", "Labels", [
            _note("Turn on the label button above the plot and click on peaks. Alt-click: exactly where you click."),
            _note("Several rows at once: Shift-click or Ctrl-click anywhere on them, then change one."),
            _bar(_btn("Clear labels", "lb_clear"), _btn("Convert to peaks entry", "lb_peaks"), cls="rp-fill"),
            html.Div(id="lb_rows", style=LIST_BOX,
                     title="Tick to show; colour; x; y (counts); text (blank: the position); justify; rotate; delete.\n"
                           "(Shift- or Ctrl-) click a row's dots to select it."),
            html.Div(_tick("lb_xy", "text is x, y (not just x)", st["lb_xy"]), id="lb_xy_box"),
            _tip("lb_xy_box", "For labels with no specified text."),
            _tick("lb_circle", "draw a circle at each point", st["lb_circle"]),
            _row("Circle size", _num("lb_circle_pt", st["lb_circle_pt"], 0.5, "92px", unit="pt", min=0)),
            _row("Circle colour", _colour("lb_circle_color", st["lb_circle_color"])),
            _tip("lb_peaks", "Write the ticked labels of the pattern shown to <stem>_labels" + PEAKS_SUFFIX + ", and to the "
                 "entries list (Search Match and Entries)."),
            _tip("lb_clear", "Remove every label of every pattern."),
        ])

    def lb_pats(self):
        """{pattern key: its pattern, if it has been read}, with Manipulate's shift."""
        return {it["key"]: (it["pat"], it["label"]) for it in self.mp_items()}

    def lb_row(self, lb, pat, name, drawn, unit, xy):
        """One row of the labels list."""
        x = lb["x"] if pat is None else float(conv_x(pat, x_shifted(pat, np.array([lb["x"]])), unit)[0])
        dx = 0.01 if unit == "native" else 0.001
        dy = 10.0 ** max(math.floor(math.log10(abs(lb["y"]) or 1)) - 1, -3)
        nxt, icon = ALIGN[lb["align"]]

        def box(field, tip, w, **kw):
            return html.Span(dbc.Input(size="sm", debounce=True, **kw), className="rp-lb-box", title=tip,
                             style=w, **{"data-f": field})
        return html.Div(style=dict(_row_style(False), gap="2px", **({} if drawn else {"opacity": 0.5})),
                        title=name + ("" if drawn else " (not on the plot now)"), **{"data-key": lb["id"]}, children=[
            html.Span("⋮⋮", className="rp-lb-grip", title="Click to select this row."),
            html.Span(dcc.Checklist(value=["on"] if lb["on"] else [], options=[{"label": "", "value": "on"}],
                                    id={"type": "lb_tick", "key": lb["id"]}), title="Show this label.", **{"data-f": "on"}),
            html.Span(id={"type": "lb_sw", "key": lb["id"]}, style=dict(_swatch(lb["color"] or INK), flex="none"),
                      title="Colour: click to pick one."),
            box("x", "x, in the units shown", {"width": "57px", "flex": "none"}, type="number", step=dx,
                value=round(x, 4 if unit == "native" else 5)),
            box("y", "y, in counts of the file", {"width": "50px", "flex": "none"}, type="number", step=dy,
                value=float(f"{lb['y']:.6g}")),
            box("text", "Text: type your own, e.g. *. Blank: the position.", {"flex": "1", "minWidth": 0}, type="text",
                value=lb["text"] or "", placeholder=label_text(dict(lb, text=None), x, unit, xy)),
            html.Button(html.I(className="bi " + icon), className="rp-ruler rp-lb-btn",
                        title="Left, centre or right justified at x: click for the next.", **{"data-f": "align", "data-v": nxt}),
            html.Button(html.I(className="bi bi-arrow-90deg-up"), className="rp-ruler rp-lb-btn" + (" active" if lb["rot"] else ""),
                        title="Rotate: text up the page.", **{"data-f": "rot", "data-v": "" if lb["rot"] else "on"}),
            html.Span("✕", className="rp-del", title=DEL_TIP, style={"padding": "0 1px"})])

    def lb_rows(self, unit, xy, force=False):
        """The rows of the labels list, or no_update when the page has them as they are."""
        pats, geo = self.lb_pats(), getattr(self.lb_view, "lb_geo", {})
        drawn = [lb["key"] in geo for lb in self.labels]
        units = [unit if getattr(pats.get(lb["key"], (None,))[0], "axis", "other") != "other" else "native"
                 for lb in self.labels]
        sig = repr((unit, xy, self.labels, drawn, [self.mn_sig(lb["key"]) for lb in self.labels],
                    [pats.get(lb["key"], (None,))[0] is None for lb in self.labels]))
        if sig == self.lb_sent and not force:
            return no_update
        self.lb_sent = sig
        return [self.lb_row(lb, *pats.get(lb["key"], (None, os.path.basename(lb["key"].rpartition("|")[0]))), d, u, xy)
                for lb, d, u in zip(self.labels, drawn, units)] or _note(NO_ROWS)

    # ---- clicks and edits -------------------------------------------------------------------------
    def lb_find(self, c):
        """A click c on the plot (labels.js: x; y and its px size on the axis as drawn, log10 on a log axis;
        px, py: axis units per px; key: the pattern under the mouse; alt) -> (pattern key, x in the
        file, counts). The nearest peak top within SNAP_PX, or with alt the point clicked."""
        view = self.lb_view
        lin = (lambda y: np.log10(np.where(y > 0, y, np.nan))) if view.ysc == "log" else (lambda y: y)
        key = self.mp_keys.get(c.get("key"))
        keys = [key] if key in view.lb_geo else list(view.lb_geo)
        best = None
        for key in keys:
            pat = view.lb_geo[key][0]
            if getattr(pat, "yobs", None) is None or not pat.has_obs:
                continue
            X, Y = view.lb_place(key, pat.x, pat.yobs)
            Y = lin(Y)
            near = np.where(np.isfinite(X) & np.isfinite(Y) & (np.abs(X - c["x"]) <= (SNAP_PX + TOP_PX) * c["px"]))[0]
            if not near.size:                       # zoomed in: the points are further apart than that
                ok = np.where(np.isfinite(X) & np.isfinite(Y))[0]
                if not ok.size:
                    continue
                near = ok[[np.argmin(np.abs(X[ok] - c["x"]))]]
            tops = [j for j in near if abs(X[j] - c["x"]) <= SNAP_PX * c["px"]
                    and Y[j] >= Y[near[np.abs(X[near] - X[j]) <= TOP_PX * c["px"]]].max()]
            j = min(tops or near, key=lambda i: abs(X[i] - c["x"]))
            off = abs(Y[j] - c["y"]) / c["py"]
            if best is None or off < best[0]:
                best = (off, key, float(x_in_file(pat, pat.x[[j]])[0]), float(pat.yobs[j]))
        if best is None:
            return None
        if c.get("alt"):
            x, y = view.lb_point(best[1], c["x"], c["y"])
            return best[1], float(x_in_file(view.lb_geo[best[1]][0], np.array([x]))[0]), y
        return best[1:]

    def lb_add(self, c):
        """Add a label for click c. Returns the status text, or None."""
        if self.lb_view is None:
            return "Labels: use the Single, Overlay or Waterfall view"
        got = self.lb_find(c)
        if got is None:
            return "Labels: no observed pattern there"
        key, x, y = got
        if any(lb["key"] == key and lb["x"] == x and lb["y"] == y for lb in self.labels):
            return "That point has a label already"
        self.labels.append(dict(self.lb_new, id=self.lb_id(), key=key, x=x, y=y, text=None, on=True,
                                exact=bool(c.get("alt"))))
        return None

    def lb_from_peaks(self, text, ldir, pidx):
        """The peaks of the ticked peak lists as labels of the pattern shown, beside those already there: the lists
        found in it or, if none is, every one ticked. Returns the status text."""
        pat = self.pattern_at(pidx)
        if pat is None or not pat.has_obs:
            return "Peaks to labels: no observed pattern shown"
        lists = [p.placed(pat) for p in self.ds.library({"lib_ids": text, "lib_dir": ldir})
                 if p.peaks and p.spec in self.lib_mem["on"]]
        if not lists:
            return "Peaks to labels: tick a peak list first (Find peaks or Read file… adds one, ticked)"
        own = [p for p in lists if p.match_own(pat)]
        key, new, same = self.pattern_key(min(pidx or 0, len(self.ds.patterns) - 1)), 0, 0
        near = 0.5 * float(np.median(np.diff(pat.x)))
        have = [lb["x"] for lb in self.labels if lb["key"] == key]
        for p in own or lists:
            for j in np.where(np.isfinite(p.xo) & (p.xo >= pat.x[0]) & (p.xo <= pat.x[-1]))[0]:
                x = float(x_in_file(pat, p.xo[[j]])[0])
                if any(abs(x - v) < near for v in have):
                    same += 1
                    continue
                y = float(p.height[j]) if own else float(np.interp(p.xo[j], pat.x, pat.yobs))
                self.labels.append(dict(self.lb_new, id=self.lb_id(), key=key, x=x, y=y, text=None, on=True, exact=False,
                                        rot=True))      # up the page: many, and often close together
                have.append(x)
                new += 1
        return (f"{new} peak{'s' if new != 1 else ''} added to the labels"
                + (f"; {same} had a label already" if same else ""))

    def lb_change(self, e, unit):
        """An edit of a row (labels.js, rows.js): {keys: label ids, field, value}."""
        field, v, ids = e.get("field"), e.get("value"), set(e.get("keys") or ())
        mine = [lb for lb in self.labels if lb["id"] in ids]
        if field == "delete":
            self.labels[:] = [lb for lb in self.labels if lb["id"] not in ids]
        elif field in ("x", "y"):
            v = fnum(v)
            if v is None or not mine:
                return
            lb = mine[0]
            if field == "x":
                pat = self.lb_pats().get(lb["key"], (None,))[0]
                if pat is not None:
                    v = float(x_in_file(pat, np.array([x_native(pat, v, unit)]))[0])
            lb[field], lb["exact"] = v, True        # moved by hand: the text stays at the point
        elif field in ("color", "align", "rot", "on", "text"):
            if field in ("rot", "on"):
                v = bool(v)
            elif field == "text":
                v = (v or "").strip() or None
            for lb in mine:
                lb[field] = v
            if field in self.lb_new:                # new labels follow the last one set
                self.lb_new[field] = v

    def lb_write_peaks(self):
        """The ticked labels of the patterns on the plot as peak lists, a file per pattern beside its data:
        ([paths], number of labels)."""
        paths, n = [], 0
        geo = getattr(self.lb_view, "lb_geo", {})
        for key, labs in self.lb_of().items():
            pat = geo.get(key, (None,))[0]
            if pat is None or not pat.file:
                continue
            set_bkg_estimate(pat, self.view_s or self.st)
            x = x_shifted(pat, np.array([lb["x"] for lb in labs]))
            y = np.array([lb["y"] for lb in labs])
            bkg = np.interp(x, pat.x, pat.bkg)
            tof = pat.axis == "tof"
            head = ["# Peaks from the labels put on the plot (TopasAId plotter)"]
            if getattr(pat, "_shift", None) and not tof:        # as Find peaks: the positions are the shifted ones
                head.append("# shift " + " ".join(str(v) for v in pat._shift))
            head.append(f"# source {os.path.abspath(pat.file)}")
            if pat.axis == "2theta" and pat.lam:
                head.append(f"# wavelength {pat.lam:.6f}")
            head += ["# d", "# d (A), height above background, # label"] if tof else ["# pos2th height localbkg  # label"]
            rows = []
            for i in np.argsort(x):
                note = " ".join((labs[i]["text"] or "").split())
                nums = (f"{float(pat.x_to_d(x[[i]])[0]):.6f} {max(y[i] - bkg[i], 0):.3f}" if tof
                        else f"{x[i]:.5f} {y[i]:.3f} {bkg[i]:.3f}")
                rows.append(nums + (f"  # {note}" if note else ""))
            stem, k = os.path.splitext(os.path.abspath(pat.file))[0], int(key.rpartition("|")[2])
            path = stem + (f"_r{k + 1:02d}" if k else "") + "_labels" + PEAKS_SUFFIX
            with open(path, "w", encoding="utf-8") as fh:
                fh.write("\n".join(head + rows) + "\n")
            paths.append(path)
            n += len(labs)
        return paths, n

    # ---- callbacks ----------------------------------------------------------------------------------
    def labels_callbacks(self):
        """Clicks on the plot, Peaks to labels, edits of the rows, Clear labels, and Convert to peaks entry."""
        app = self.app
        self.sync_colour("lb_circle_color")

        @app.callback(Output("lb_rev", "data"), Output("lb_rows", "children"), Output("lb_status", "children"),
                      Input("lb_click", "data"), Input("lb_edit", "data"), Input("lb_clear", "n_clicks"),
                      Input("pk_to_labels", "n_clicks"),
                      State("xunit", "value"), State("lb_xy", "value"), State("lib_ids", "value"),
                      State("lib_dir", "value"), State("pattern", "value"), prevent_initial_call=True)
        def lb_act(click, edit, _c, _p, unit, xy, text, ldir, pidx):
            """Every change of the labels: the rows at once, the plot through lb_rev."""
            trig, note = ctx.triggered_id, None
            if trig == "lb_click" and click:
                note = self.lb_add(click)
                if note:
                    return no_update, no_update, note
            elif trig == "lb_edit" and edit:
                self.lb_change(edit, unit or "native")
            elif trig == "pk_to_labels":
                note = self.lb_from_peaks(text, ldir, pidx)
            elif trig == "lb_clear":
                note = f"{len(self.labels)} label{'s' if len(self.labels) != 1 else ''} removed"
                self.labels.clear()
            else:
                raise PreventUpdate
            return time.time(), self.lb_rows(unit or "native", is_on(xy)), note or no_update

        @app.callback(Output("lb_rows", "children", allow_duplicate=True), Input("cursor_info", "data"),
                      State("xunit", "value"), State("lb_xy", "value"), prevent_initial_call="initial_duplicate")
        def lb_list(_i, unit, xy):
            """After a drawing: the rows, if the pattern, view, units or shift has changed them."""
            return self.lb_rows(unit or "native", is_on(xy))

        @app.callback(Output("lib_add", "data", allow_duplicate=True),
                      Output("lb_status", "children", allow_duplicate=True), Input("lb_peaks", "n_clicks"),
                      prevent_initial_call=True)
        def lb_to_peaks(_n):
            try:
                paths, n = self.lb_write_peaks()
            except OSError as e:
                return no_update, f"Labels not converted: {e}"
            if not paths:
                return no_update, "No ticked labels on the plot to convert"
            return ({"items": paths, "tick": True, "t": time.time()},
                    f"{n} label{'s' if n != 1 else ''} written to {'; '.join(paths)} and added to the entries list "
                    "(Search Match and Entries, step 4)")


def x_native(pat, v, unit):
    """x in the units shown -> the pattern's own x."""
    if unit == "native":
        return v
    X = conv_x(pat, pat.x, unit)
    ok = np.isfinite(X)
    o = np.argsort(X[ok])
    return float(np.interp(v, X[ok][o], pat.x[ok][o]))
