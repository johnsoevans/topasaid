"""The multi views' colours (a part of topasaid_plotter.RietApp, as self.colours): what the patterns are coloured by.

Multiple patterns > Colours and shading: Colour by (the palette in list order; a Rietveld fit's phases, Rwp or GoF;
an NMF run's components or Rp; clusters), the range of a numerical one (Min, Max), its colour bar, and the surface's
shading. One setting, mp_colour_by, holds the choice; the Recolour ticks under Clusters and NMF only set it.

    RietApp.gather    settings()   Min and Max: None while a box holds the data's own value
    RietApp.figure    apply()      the items' colours; the colour bar for MultiFigureBuilder
    NMF, clusters     set_by()     a run made or loaded, a Recolour tick: the choice and what goes with it
"""
from collections import deque

import numpy as np
from dash import html, Input, Output, set_props
from dash.exceptions import PreventUpdate
from plotly.colors import sample_colorscale

from read_riet import fnum
from topasaid_plotter_figure import is_dark, is_on, MP_PALETTES, MP_SERIES, MP_SERIES_DARK, multi_phase_colors, setting, to_hex
from topasaid_plotter_ui import _bar, _btn, _dim, _dropdown, _fold, _num, _radio, _row, _tick, _tip, NUMERIC_BY

# mp_colour_by's values and their names in the menu; 'auto' is always there, the others once there is something to show
COLOUR_BY = [("auto", "list order (palette)"),
             ("wt_mixed", "Rietveld: mixed phases"), ("wt_main", "Rietveld: main phase"),
             ("rwp", "Rietveld: Rwp"), ("gof", "Rietveld: GoF"),
             ("nmf_mixed", "NMF: mixed components"), ("nmf_main", "NMF: main component"), ("nmf_rp", "NMF: Rp"),
             ("clusters", "Clusters")]
BAR_TITLE = {"rwp": "R<sub>wp</sub> (%)", "gof": "GoF", "nmf_rp": "NMF R<sub>p</sub> (%)"}
NOT_WORST = ("#c8c8c8", "#55585e")       # colour only the worst: the others (light theme, dark)
NO_VALUE = "#9a9a9a"                    # a pattern without what the others are coloured by


def _rgb(c):
    """A colour as [r, g, b], 0-255."""
    c = to_hex(c, "#808080").lstrip("#")
    return [int(c[i:i + 2], 16) for i in (0, 2, 4)]


def mix(colours, weights):
    """A colour blended from colours by weights (RGB average)."""
    w = np.asarray(weights, dtype=float)
    w = w / w.sum() if w.sum() > 0 else np.ones(len(w)) / len(w)
    rgb = np.sum([np.array(_rgb(c)) * f for c, f in zip(colours, w)], axis=0)
    return "#" + "".join(f"{int(round(v)):02x}" for v in np.clip(rgb, 0, 255))


def series_scale(palette, dark, m=33):
    """The series palette (viridis unless one is picked) as drawn on lines, as a colour scale of m steps."""
    series = MP_SERIES_DARK if dark else MP_SERIES
    name, a, b = series.get(palette, series["viridis"])
    t = np.linspace(0, 1, m)
    return [[float(u), c] for u, c in zip(t, sample_colorscale(name, list(a + (b - a) * t)))]


def _shown(v):
    """A range's end as its box shows it."""
    return None if v is None else float(f"{v:.4g}")


def worst_of(vals, n):
    """The places of the n highest of vals (None: no value)."""
    n = max(int(setting({"mp_worst_n": n}, "mp_worst_n")), 1)
    return set(sorted((i for i, v in enumerate(vals) if v is not None), key=lambda i: -vals[i])[:n])


class Colours:
    """What the patterns of overlay, waterfall and surface are coloured by, and its controls."""
    def __init__(self, rapp):
        self.rapp = rapp
        self.by = rapp.st.get("mp_colour_by") or "auto"     # the choice, as the page has it
        self.seen_by = self.by                              # the choice Min and Max were last read for
        self.auto = (None, None, None)                      # the choice last drawn with numbers, their min and max
        self.sent = (deque(maxlen=2), deque(maxlen=2))      # what the app last put in Min and in Max
        self.listed = []                                    # the menu the page has
        self.unticked = set()                               # the patterns 'untick others' has unticked
        self.new_list = False                               # another list came: 'untick others' is to be cleared

    # ---- the controls -------------------------------------------------------------------------------
    def section(self):
        """Multiple patterns' Colours and shading."""
        st = self.rapp.st
        self.by = st.get("mp_colour_by") or "auto"
        self.listed = self.options()
        nmf = bool(self.rapp.nmf)                   # (without the panel its tips say nothing of it)
        tip = lambda key, text, row: html.Div([row, _tip(key + "_box", text)], id=key + "_box")    # noqa: E731
        return _fold("mp_colours", "Colours and shading", children=[
            html.Div(className="rp-grid2", children=[_btn("Auto colours", "mp_colour_auto2")]),
            _tip("mp_colour_auto2", "Clear the colours picked by hand, for the selected rows (every row when none is "
                                    "selected). The same button as under Select patterns."),
            _dim("m_focus", html.Div(_tick("mp_focus", "grey all but shown and selected", st["mp_focus"]),
                                     id="mp_focus_box")),
            _tip("mp_focus_box", "Draw every pattern in a pale colour except the one shown and the selected rows "
                                 "(select with Shift-click or Ctrl-click, in the list or on the plot).\n"
                                 "Overlay and waterfall draw those in the Observed and Calculated colours "
                                 "of Display and style, or as Colour by sets when it is not list order. "
                                 "Surface draws them in the Colour palette and the rest on a grey scale. Colours "
                                 "set in the list still apply."),
            _dim("m_by", tip("mp_colour_by", "What sets each pattern's colour. The menu lists what the patterns have"
                             + (": Rietveld results, an NMF run, clusters.\n" if nmf else ".\n") +
                             "mixed: the phases' colours blended by amount. main: the colour of the largest.\nA pattern without the value is grey. Colours picked by hand still show.\n"
                             "Choosing one turns Ycalc off and Surface shading on.",
                _row("Colour by", _dropdown("mp_colour_by", self.by, self.listed)))),
            _dim("m_pal", tip("mp_palette", "auto: distinct colours, viridis for more. Surface, and Colour by a number, "
                                            "use viridis unless one of the 'series' palettes is picked.\n"
                                            "With 'grey all but shown and selected' ticked, the palette is not used"
                                            " in overlay and waterfall; in surface it colours only the shown and "
                                            "selected rows.",
                _row("Colour palette", _dropdown("mp_palette", st["mp_palette"] if st["mp_palette"] in dict(MP_PALETTES)
                                                 else "viridis", [{"label": l, "value": v} for v, l in MP_PALETTES])))),
            _dim("m_worst", tip("mp_worst", "Colour only the patterns with the highest "
                                + ("Rwp, GoF or Rp" if nmf else "Rwp or GoF") + " (the number in the box) and draw the "
                                "others grey.\nThe colours then run over the values of those few, so Min and Max are not used.\n"
                                "untick others: take the others out of the plot, by unticking them in the list. Clear it to "
                                "tick them again.",
                _bar(_tick("mp_worst", "colour the worst", st["mp_worst"]),
                     _num("mp_worst_n", st["mp_worst_n"], 1, "50px", min=1),
                     _tick("mp_worst_only", "untick others", bool(self.unticked))))),
            _dim("m_range", tip("mp_range", f"For Rwp{', GoF and Rp' if nmf else ' and GoF'}. Values below Min get the first colour and values "
                                "above Max the last, so a few bad fits do not use up the whole scale.\n"
                                "They start at the smallest and largest value drawn. Clear a box to go back to that.",
                _row("Colour range", _bar(_num("mp_cmin", st.get("mp_cmin"), "any", "130px", before="Min"),
                                          _num("mp_cmax", st.get("mp_cmax"), "any", "130px", before="Max")), stack=True))),
            _dim("m_worst:bar", tip("mp_cbar", f"A colour bar at the right of the plot, for Rwp{', GoF and Rp' if nmf else ' and GoF'}. Surface keeps its "
                                    "intensity bar beside it.",
                _tick("mp_cbar", "show the colour bar", st["mp_cbar"]))),
            _dim("m_shade", tip("mp_shade", "Surface only: a see-through band over each row, in the colour set by Colour by "
                "(the map is then grey) or picked by hand (Colour selected… or the row's colour box).\n"
                "α: the opacity, 0 to 1.",
                _row("Surface shading", _bar(_radio("mp_shade", [("off", "off"), ("on", "on")], st["mp_shade"]),
                                             _num("mp_shade_alpha", st["mp_shade_alpha"], 0.05, "84px", before="α"))))),
            _dim("m_calc", tip("mp_calc", "The colour of the Ycalc lines in overlay and waterfall.\n"
                                          "red: all of them red.\n"
                                          "pattern's colour: each in its own pattern's colour.",
                _row("Ycalc colour", _radio("mp_calc", [("red", "red"), ("same", "pattern's colour")],
                                            st["mp_calc"]))))])

    def options(self):
        """The menu: what the listed patterns (as read so far) and the runs have, and the choice itself."""
        r, have = self.rapp, {"auto", self.by}
        pats = [it["pat"] for it in r.mp_items() if it["pat"] is not None]
        if any(ph.wt is not None for p in pats for ph in p.phases):
            have |= {"wt_mixed", "wt_main"}
        have |= {k for k in ("rwp", "gof") if any(getattr(p, k, None) is not None for p in pats)}
        if r.nmf and r.nmf.res is not None:
            have |= {"nmf_mixed", "nmf_main", "nmf_rp"}
        if r.nmf and r.nmf.clusters.res is not None:
            have.add("clusters")
        return [{"label": name, "value": v} for v, name in COLOUR_BY if v in have]

    def set_by(self, by):
        """Colour by set from the server (a run, a Recolour tick, New), with what goes with it."""
        self.by = by
        self.listed = self.options()
        set_props("mp_colour_by", {"options": self.listed, "value": by})
        self.follow()

    def follow(self):
        """What goes with the choice: the Recolour ticks and, for any but the palette, Ycalc off (it would
        hide the colours) and the surface's shading on."""
        st, by = self.rapp.st, self.by
        st["mp_colour_by"] = by                     # (a page loaded again starts from these)
        if self.rapp.nmf:
            set_props("nmf_colour", {"value": by.startswith("nmf_")})
            set_props("cl_colour", {"value": by == "clusters"})
        if by != "auto":
            st.update(mp_show="obs", mp_shade="on")
            set_props("mp_show", {"value": "obs"})
            set_props("mp_shade", {"value": "on"})

    def tick(self, by, on):
        """A Recolour tick (by: nmf_mixed or clusters) changed on the page."""
        mine = self.by == by or by == "nmf_mixed" and self.by.startswith("nmf_")
        if bool(on) != mine:
            self.set_by(by if on else "auto")

    def callbacks(self):
        """Colour by chosen; the menu and the range boxes kept up to date with what is drawn."""
        app = self.rapp.app

        @app.callback(Input("mp_colour_by", "value"), prevent_initial_call=True)
        def chosen(by):
            """Colour by picked in the menu (not when the app set it: set_by)."""
            if by and by != self.by:
                self.by = by
                self.follow()

        @app.callback(Output("mp_cmin", "disabled"), Output("mp_cmax", "disabled"), Output("mp_worst_only", "disabled"),
                      Input("mp_worst", "value"))
        def no_range(worst):
            """Min and Max do nothing while only the worst are coloured, 'untick others' while they are not."""
            return is_on(worst), is_on(worst), not is_on(worst)

        @app.callback(*[Output(k, "data", allow_duplicate=True) for k in ("mp_state", "mp_rev")],
                      Input("mp_worst_only", "value"), Input("mp_worst", "value"), Input("mp_worst_n", "value"),
                      Input("mp_colour_by", "value"), prevent_initial_call=True)
        def untick_others(only, worst, n, by):
            """'untick others': just the worst stay ticked; all it unticked come back when it (or what it needs) goes."""
            if not self.keep_worst(by if is_on(only) and is_on(worst) else None, n):
                raise PreventUpdate
            return self.rapp.mp_changed()

        @app.callback(Input("row_colours", "data"), Input("version", "data"), Input("mp_cmin", "value"),
                      Input("mp_cmax", "value"), prevent_initial_call=True)
        def refresh(_c, _v, lo, hi):
            """After a drawing, or a box left: the menu lists what there is now; a blank Min or Max, or one the
            app filled, gets the value of the patterns drawn."""
            if self.new_list:
                self.new_list = False
                set_props("mp_worst_only", {"value": False})
            opts = self.options()
            if opts != self.listed:
                self.listed = opts
                set_props("mp_colour_by", {"options": opts})
            by, *ends = self.auto
            for key, box, end, sent in zip(("mp_cmin", "mp_cmax"), (fnum(lo), fnum(hi)), ends, self.sent):
                end = _shown(end) if by == self.by else None
                if (box is None or box in sent) and box != end:
                    sent.append(end)
                    set_props(key, {"value": end})

    def keep_worst(self, by, n):
        """Untick all but the n patterns with the highest by (Rwp, GoF or Rp) among those ticked, counting as ticked
        what this unticked before; by None or not a number: only tick those again. Returns whether ticks changed."""
        r = self.rapp
        was = set(r.multi["off"])
        off, self.unticked = was - self.unticked, set()
        if by in NUMERIC_BY:
            on = [it for it in r.mp_items(load=True) if it["key"] not in off and it["pat"] is not None]
            vals = self.values(by, on, r.st)
            keep = worst_of(vals, n)
            if keep:
                self.unticked = {it["key"] for i, it in enumerate(on) if i not in keep}
        r.multi["off"] = off | self.unticked
        if r.multi["off"] != was:
            r.surface["before"] = None              # a surface zoom's picks are no longer undone
        return r.multi["off"] != was

    # ---- drawing ------------------------------------------------------------------------------------
    def settings(self, s):
        """Min and Max in settings s as set by the user: None for a box that is blank, holds what the app put there,
        or was typed for another Colour by."""
        for key, sent in zip(("mp_cmin", "mp_cmax"), self.sent):
            v = fnum(s.get(key))
            if s.get("mp_colour_by") != self.seen_by and v is not None:
                sent.append(v)
            s[key] = None if v is None or v in sent else v
        self.seen_by = s.get("mp_colour_by")

    def values(self, by, drawn, st):
        """Each item's colour (by phase, component or cluster) or number (by Rwp, GoF, Rp); None without one."""
        nmf = self.rapp.nmf
        if by in ("rwp", "gof"):
            return [fnum(getattr(it["pat"], by, None)) for it in drawn]
        if by in ("wt_mixed", "wt_main"):
            cmap, out = multi_phase_colors([it["pat"] for it in drawn], st), []
            for it in drawn:
                ph = [(cmap[p.name], float(p.wt)) for p in it["pat"].phases if p.wt is not None and p.wt > 0]
                out.append(None if not ph else mix(*zip(*ph)) if by == "wt_mixed" else max(ph, key=lambda t: t[1])[0])
            return out
        if nmf and by == "clusters":
            return nmf.clusters.pattern_colours([it.get("key") for it in drawn], st)
        if nmf and by.startswith("nmf_") and nmf.res is not None:
            r, cols = nmf.res, nmf.colours(st)
            what = {"nmf_mixed": lambda i: mix(cols, r.frac[i]), "nmf_main": lambda i: cols[int(r.dominant[i]) - 1],
                    "nmf_rp": lambda i: float(r.rp[i])}[by]
            rows = [r.row(it.get("key")) for it in drawn]
            return [None if i is None else what(i) for i in rows]
        return [None] * len(drawn)

    def apply(self, drawn, st):
        """(items with their colours, the colour bar or None). Items keep a colour picked by hand; 'tint' marks those
        the surface shades over a grey map. Nothing changes when no pattern has the value."""
        by = st.get("mp_colour_by") or "auto"
        vals = self.values(by, drawn, st) if by != "auto" else []
        have = [v for v in vals if v is not None]
        if not have:
            return drawn, None
        bar, worst = None, None
        if by in NUMERIC_BY:
            self.auto = (by, min(have), max(have))
            if is_on(st.get("mp_worst")):           # only the n highest, over their own range
                worst = worst_of(vals, st.get("mp_worst_n"))
                vals = [v if i in worst else None for i, v in enumerate(vals)]
                have = [v for v in vals if v is not None]
                st = dict(st, mp_cmin=None, mp_cmax=None)
            lo, hi = (a if fnum(st.get(k)) is None else fnum(st.get(k))
                      for k, a in (("mp_cmin", min(have)), ("mp_cmax", max(have))))
            lo, hi = min(lo, hi), max(lo, hi)
            if hi <= lo:                            # all the same
                hi = lo + max(abs(lo) * 1e-3, 1e-6)
            scale = series_scale(st.get("mp_palette"), is_dark(st))
            at = lambda v: min(max((v - lo) / (hi - lo), 0.0), 1.0)                    # noqa: E731
            hexes = iter(sample_colorscale(scale, [at(v) for v in have]))
            vals = [None if v is None else to_hex_rgb(next(hexes)) for v in vals]
            if is_on(st.get("mp_cbar")):
                bar = {"title": BAR_TITLE[by], "lo": lo, "hi": hi, "scale": scale}
        out, rest = [], NO_VALUE if worst is None else NOT_WORST[is_dark(st)]
        for i, (it, c) in enumerate(zip(drawn, vals)):
            own = it.get("color")
            out.append(dict(it, color=own or c or rest, tint=bool(own or c), by=not own, front=worst is not None and i in worst))
        return out, bar


def to_hex_rgb(c):
    """'rgb(r, g, b)' as '#rrggbb'."""
    return "#" + "".join(f"{int(round(float(v))):02x}" for v in c[c.index("(") + 1:-1].split(",")[:3])
