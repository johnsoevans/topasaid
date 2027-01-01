"""RietApp's Manipulate part (a mixin of topasaid_plotter.RietApp): shift, scale and offset patterns
on screen, without touching their files.

- The shift: a zero offset (every point moved by the same amount) or a sample height (Bragg-Brentano
  or capillary, shift_of). Positive moves the peaks to the right, for both. It is applied to the
  pattern in memory (apply_shift: x, the reflections' xo and d), so the plot, Find peaks, scoring,
  Align and Write patterns as shown all use the shifted data; Rietveld set up uses the file.
- Intensity: y_new = scale x (y - subtract), on the plot and in Write patterns as shown only (peak
  positions do not depend on it). The scale is the pattern list row's scale box (multi["scale"]).
- Align: the shift that best matches a pattern to the one shown (align_shift).
- Normalise and Background, for all patterns alike: settings (mp_norm, bkg_mode, bkg_est, bkg_width,
  bkg_p), not part of this state, so Apply to and Reset leave them alone.

The maths (shift_of, apply_shift, align_shift, the background) is in pattern_ops.py.

State: self.manip {item key: {"kind": "zero" | "height", "zero", "height", "sub"}}, kept by sessions
(not by Save settings, as the row scales); self.mn_geo (geometry, radius in mm) from the settings
mn_geom and mn_radius. The boxes show the pattern of the mn_key store; the server's changes reach
the page through dash.set_props (mn_rev, the rows' scale boxes), so no callback feeds itself.
"""

import time

from dash import ctx, html, Input, no_update, Output, set_props, State
from dash.exceptions import PreventUpdate

from pattern_ops import align_shift, apply_shift, height_of_offset, set_bkg_estimate
from read_riet import fnum
from topasaid_plotter_figure import is_on
from topasaid_plotter_ui import _bar, _btn, _dim, _fold, _note, _num, _radio, _row, _section, _tip

EMPTY = {"kind": "zero", "zero": 0.0, "height": 0.0, "sub": 0.0}
KINDS = [("zero", "zero"), ("height", "displacement")]
MAX_SHIFT = {"zero": 0.3, "height": 0.5}         # Align's starting search range: degrees, mm


class Manipulate:
    """The Manipulate pattern part of RietApp: each pattern's shift, subtraction and scale (self.manip,
    self.multi['scale']), applied when it is drawn; the data files are not changed."""
    # ---- state ----------------------------------------------------------------------------------
    def mn_get(self, key):
        """Pattern key's entry of self.manip, blanks filled from EMPTY (a copy)."""
        return dict(EMPTY, **self.manip.get(key, {}))

    def mn_set(self, key, **kw):
        """Change values of pattern key's entry; one that does nothing any more is dropped."""
        m = dict(self.mn_get(key), **kw)
        if any(m[k] for k in ("zero", "height", "sub")) or m["kind"] != "zero":
            self.manip[key] = m
        else:
            self.manip.pop(key, None)

    def mn_sig(self, key):
        """The shift applied to a pattern, to compare: None for none. What was worked out from the
        shifted data (Score's fits, an NMF run) holds only while this is the same."""
        m = self.mn_get(key)
        v = m[m["kind"]]
        return ((m["kind"], v) + (tuple(self.mn_geo) if m["kind"] == "height" else ())) if v else None

    def mn_apply(self, pat, key):
        """pat (the pattern of item key) moved as the panel says; called wherever patterns are fetched."""
        if pat is not None and (key in self.manip or hasattr(pat, "_raw")):
            m = self.mn_get(key)
            apply_shift(pat, m["kind"], m[m["kind"]], *self.mn_geo)

    def mn_view(self, s, key):
        """Settings s for the single view of item key, with its subtract and scale (FigureBuilder)."""
        sub, fac = self.mn_get(key)["sub"], self.multi["scale"].get(key, 1.0)
        return dict(s, _sub=sub, _fac=fac) if sub or fac != 1 else s

    def mn_targets(self, key, who):
        """The item keys a change applies to: the pattern shown, the selected rows or every ticked
        pattern (none selected or ticked: the one shown)."""
        return self.mn_picked(who) or [key]

    def mn_picked(self, who):
        """The item keys of the selected or ticked patterns ([] for who = shown)."""
        if who == "selected":
            return [it["key"] for it in self.mp_items() if it["key"] in self.mp_selected]
        if who == "ticked":
            return [it["key"] for it in self.mp_items() if it["key"] not in self.multi["off"]]
        return []

    def mn_shift_text(self, key, axis="2theta"):
        """The shift applied to a pattern, in words ('' for none)."""
        m = self.mn_get(key)
        v = m[m["kind"]]
        if v and m["kind"] == "zero":
            return f"zero {v:+.4g}" + {"2theta": "°", "tof": " µs"}.get(axis, "")
        if v and axis == "2theta":
            return (f"displacement {v:+.4g} mm ({'capillary' if self.mn_geo[0] == 'cap' else 'Bragg-Brentano'}, "
                    f"R {self.mn_geo[1]:g})")
        return ""

    def mn_text(self, key, axis="2theta", scale=None):
        """What is applied to a pattern, in words ('' for nothing)."""
        m, shift = self.mn_get(key), self.mn_shift_text(key, axis)
        out = [shift] if shift else []
        if m["sub"]:
            out.append(f"{-m['sub']:+g} counts")
        f = self.multi["scale"].get(key, 1.0) if scale is None else scale
        if f != 1:
            out.append(f"× {f:g}")
        return ", ".join(out)

    def mn_changed(self):
        """Tell the page that the server changed the state: the boxes load it, the plot is redrawn."""
        self.mn_count = getattr(self, "mn_count", 0) + 1
        set_props("mn_rev", {"data": self.mn_count})

    def mn_set_scale(self, keys, f):
        """The scale of these patterns: their rows' scale boxes, and the plot redrawn."""
        f, before = f if f and f > 0 else 1.0, dict(self.multi["scale"])
        for k in keys:
            if f == 1:
                self.multi["scale"].pop(k, None)
            else:
                self.multi["scale"][k] = f
        if self.multi["scale"] != before:
            state, rev = self.mp_changed()
            set_props("mp_state", {"data": state})
            set_props("mp_rev", {"data": rev})

    def mn_offset_from_score(self, job, apply=True):
        """The displacement scoring found for the first pick (the screen's model: lines at calculated +
        disp·cosθ), kept as a Bragg-Brentano height for the tick box 'apply the best phase's offset to the
        data' (Search match) and, with apply (the box is ticked), taken out of the pattern now. Returns the
        status text ('' without apply)."""
        say = lambda text: text if apply else ""                 # noqa: E731
        (key, sig), was, best = job.at, job.mn_was, next(iter(job.result[1]), None)
        fit, on = job.fits.get(best), self.mn_offset_on(key)
        if fit is None:
            return say(" No offset applied: no phase was picked.")
        geom, radius = self.mn_geo
        h0 = was["height"] if was["kind"] == "height" else 0.0
        h = round(h0 + height_of_offset(-fit[1], radius), 4)
        wrong = geom == "cap" or (was["kind"] == "zero" and was["zero"])
        if h == h0 or wrong:
            if not on:                                           # an earlier run's: it no longer holds
                self.lib_offs.pop(key, None)
            if not wrong:
                return say(f" No {'further ' if on else ''}offset applied: {best} fits with none.")
            return say(f" Offset not applied ({fit[1]:+.3f}°·cosθ from {best}): the data have "
                       + ("the capillary geometry" if geom == "cap" else "a zero shift")
                       + " under Manipulate; it is a Bragg-Brentano displacement.")
        rec = self.lib_offs.get(key)                             # scored with the last one on: unticking takes both off
        more = rec and was["kind"] == "height" and abs(h0 - rec["h"]) < 1e-9
        self.lib_offs[key] = {"h": h, "best": best,
                              "base": rec["base"] if more else {"kind": was["kind"], "height": h0}}
        if sig != self.mn_sig(key):
            return say(" Offset not applied: the pattern's shift was changed while it was scored (tick the box to apply it).")
        return self.mn_offset_put(key, True) if apply else ""

    def mn_offset_on(self, key):
        """Whether the offset scoring found for pattern key is what it is shifted by now; None: none known."""
        rec, m = self.lib_offs.get(key), self.mn_get(key)
        return None if rec is None else m["kind"] == "height" and abs(m["height"] - rec["h"]) < 1e-9

    def mn_offset_put(self, key, on):
        """Shift pattern key by scoring's offset (on), or back to what it was before. Returns the status text."""
        rec, m, sig = self.lib_offs[key], self.mn_get(key), self.mn_sig(key)
        if on and (self.mn_geo[0] == "cap" or (m["kind"] == "zero" and m["zero"])):
            self.mn_changed()                                    # the box goes back to unticked
            return (" Offset not applied: the data have " + ("the capillary geometry" if self.mn_geo[0] == "cap" else "a zero shift")
                    + " under Manipulate; it is a Bragg-Brentano displacement.")
        new = {"kind": "height", "height": rec["h"]} if on else rec["base"]
        self.mn_set(key, **new)
        if self.lib_fits_for == (key, sig):                      # the data have moved, the entries' lines have not
            by = ((new["height"] if new["kind"] == "height" else 0.0)
                  - (m["height"] if m["kind"] == "height" else 0.0)) / height_of_offset(1.0, self.mn_geo[1])
            self.lib_fits = {k: (cell, d + by) for k, (cell, d) in self.lib_fits.items()}
            self.lib_fits_for = (key, self.mn_sig(key))
        self.mn_changed()
        if on:
            return f" Offset of {rec['best']} taken out of the data: displacement {rec['h']:+g} mm (untick to put it back)."
        return f" Offset of {rec['best']} no longer applied: the data are as before it."

    # ---- the panel ------------------------------------------------------------------------------
    def manipulate_section(self):
        """The Manipulate pattern panel: who it applies to, the resets and Write patterns as shown, then the
        x-axis (shift, align), intensity and background changes."""
        st = self.st
        return _section([
            _row("Apply to", _radio("mn_who", [("shown", "shown"), ("selected", "selected"),
                                               ("ticked", "ticked")], "shown")),
            _tip("mn_who", "Which patterns the shift and intensity boxes change: the one shown, the rows selected in Multiple patterns, "
                 "or every ticked one.\n"
                 "The boxes show the values of the displayed pattern."),
            html.Div(id="mn_note", className="rp-note"),
            _bar(_btn("Reset", "mn_reset"), _btn("Reset all", "mn_reset_all"),
                 _btn("Write patterns as shown", "mn_write"), cls="rp-fill"),
            _tip("mn_reset", "Remove the shift, subtract and scale of the patterns chosen under Apply to. Normalise "
                 "and Background stay as they are."),
            _tip("mn_reset_all", "Remove the shift, subtract and scale of every pattern in the list. Normalise and "
                 "Background stay as they are."),
            _tip("mn_write", "Save the pattern shown (or every ticked one in overlay, waterfall and surface) as "
                 "<file>_manipulated.xye next to its data file, with the shift, background, normalisation and "
                 "scale on screen. The same button as in Save / Export, Patterns."),
            _fold("mn_x", "x-axis changes", [
                _dim("mn", _row("Shift by", _radio("mn_kind", KINDS, "zero")),
                     _row("Amount", _bar(_num("mn_shift", 0, 0.01, "92px"), html.Span("°", id="mn_unit"),
                                         cls="rp-nowrap"))),
                _tip("mn_kind", "zero: every point moves by the same shift.\n"
                     "displacement: a sample too high or low, or a capillary off centre; the shift changes with angle. Needs a 2θ "
                     "axis, and the geometry and radius below."),
                _tip("mn_shift", "Positive moves the peaks to the right. The file is not changed.\n"
                     "Or turn on the move button above the plot and drag the pattern.\n"
                     "In TOPAS, a displacement has the same sign as Specimen_Displacement, a zero the opposite sign to Zero_Error."),
                html.Div(id="mn_geo_box", children=[
                    _row("Geometry", _radio("mn_geom", [("bb", "Bragg-Brentano"), ("cap", "capillary")], st["mn_geom"])),
                    _row("Radius", _num("mn_radius", st["mn_radius"], 0.5, "104px", unit="mm", min=1))]),
                _tip("mn_geom", "How a displacement h moves the peaks (R: goniometer radius).\n"
                     "Bragg-Brentano: 2h·cosθ/R.\n"
                     "Capillary, off centre across the beam: h·cos2θ/R."),
                _tip("mn_radius", "217.5 mm is usual for a Bruker D8 Advance; some have 280 mm. A wrong radius only scales the displacement in "
                     "mm."),
                _bar(_btn("Align ticked to the one shown", "mn_align"), html.Div(_num("mn_max", MAX_SHIFT["zero"], 0.1, "96px", before="±", min=0), id="mn_max_box")),
                _tip("mn_max_box", "The largest shift Align tries, either way (° or mm). A pattern whose best shift is at this limit is left as "
                     "it was: try a larger number. Too large a number can match the wrong peaks."),
                _tip("mn_align", "Shift every ticked pattern to match the pattern shown, comparing whole patterns.\n"
                     "Warning: this also hides real peak shifts (thermal expansion, composition)."),
            ]),
            _fold("mn_int", "Intensity changes", [
                _dim("mn:2", _bar(_num("mn_sub", 0, 10, "128px", before="subtract"),
                                  _num("mn_scale", 1, 0.1, "104px", before="then ×", min=0), cls="rp-nowrap",
                                  id="mn_int_box")),
                _tip("mn_int_box", "y shown = scale × (y − subtract), for Yobs and Ycalc. The scale is also the scale box of the pattern's row in "
                     "Multiple patterns.\n"
                     "The subtract box does nothing when the background is subtracted."),
                _dim("m_norm", html.Div(id="mp_norm_box", children=[
                    _row("Normalise", _radio("mp_norm", [("none", "none"), ("max", "max"), ("area", "mean")],
                                             st["mp_norm"]))])),
                _tip("mp_norm_box", "Overlay, waterfall and surface: scale the patterns. "
                     "max: all have the same highest point. mean: all have the same mean intensity.\n"
                     "Acts on every pattern: Apply to and Reset do not change it. Only changes the plot and Write "
                     "patterns as shown."),
            ]),
            _fold("mn_bkg", "Background", [
                _note("Normalise and Background act on every pattern, whatever Apply to says; Reset leaves them."),
                _dim("bkg", _row("Background", _radio("bkg_mode", [("include", "include"), ("subtract", "subtract")],
                                                      st["bkg_mode"]))),
                _dim("bkg:2", html.Div(id="bkg_est_box", children=[
                    _row("Bkg model", _radio("bkg_est", [("asls", "AsLS"), ("rolling", "rolling")], st["bkg_est"])),
                    html.Div(id="asls_row", children=_row("AsLS", _bar(
                        _num("bkg_width", st["bkg_width"], 0.5, "96px", before="smooth"),
                        _num("bkg_p", st["bkg_p"], 0.005, "84px", before="p"), cls="rp-nowrap")))])),
                _tip("bkg_est_box", "How the background of plain data files (.xy, .xye, .raw) is estimated; a Rietveld "
                     "fit uses TOPAS's refined background. Tick bkg under Plot options in Display and style (or the "
                     "icon above the plot) to see it.\n"
                     "AsLS: a smooth curve kept under the peaks. smooth: the shortest wiggle it can follow, in degrees "
                     "(larger = stiffer). p: how far under the data it is kept (0.001 = lower, 0.1 = follows the "
                     "peaks).\nRolling: the 10th percentile in a 2° window."),
            ]),
        ])

    # ---- callbacks ------------------------------------------------------------------------------
    def manipulate_callbacks(self):
        """The panel's boxes: filled for the pattern shown, their edits applied, the resets, and Align."""
        app = self.app

        @app.callback(Output("mn_kind", "value"), Output("mn_kind", "options"), Output("mn_shift", "value"),
                      Output("mn_unit", "children"), Output("mn_geo_box", "style"), Output("mn_sub", "value"),
                      Output("mn_scale", "value"), Output("mn_note", "children"), Output("mn_applied", "children"),
                      Output("mn_key", "data"), Output("lib_use_off", "value"),
                      Input("version", "data"), Input("pattern", "value"), Input("mn_rev", "data"),
                      Input("mp_rev", "data"), Input("mn_geom", "value"),
                      Input("mn_radius", "value"), Input("mp_selection", "data"), Input("mn_who", "value"),
                      State("mn_kind", "value"), State("mn_shift", "value"), State("mn_sub", "value"),
                      State("mn_scale", "value"), State("lib_use_off", "value"))
        def mn_load(_v, pidx, _r, _m, geom, radius, _sel, who, *shown):
            """The boxes show the pattern shown; the line by the plot says what is applied to it. Only
            boxes whose value changes are sent (each one sent makes the page call mn_edit). Search match's
            offset box says whether scoring's offset is on this pattern (left alone when none is known)."""
            *shown, off_box = shown
            pat, key = self.pattern_at(pidx), self.mp_current(pidx)
            axis = getattr(pat, "axis", "2theta")
            m = self.mn_get(key)
            self.mn_geo = (geom or "bb", fnum(radius) or 217.5)
            f = self.multi["scale"].get(key, 1.0)
            kind = m["kind"] if axis == "2theta" else "zero"
            opts = [{"label": l, "value": v, "disabled": v == "height" and axis != "2theta"} for v, l in KINDS]
            unit = "mm" if kind == "height" else {"2theta": "°", "tof": "µs"}.get(axis, "")
            text = self.mn_text(key, axis, f)
            others = sum(1 for k in self.manip if k != key and self.mn_text(k, axis, 1.0))
            n, name = len(self.mn_targets(key, who)), getattr(pat, "name", "")
            note = ("No pattern open." if not self.ds.source else
                    f"Shown: {name}" if (who or "shown") == "shown" else
                    f"No pattern {who}: changes go to the one shown, {name}" if not self.mn_picked(who) else
                    f"{n} pattern{'s' if n != 1 else ''} {who}; the boxes show {name}")
            applied = "; ".join(([f"shown with {text}"] if text else [])
                                + ([f"{others} other pattern{'s' if others > 1 else ''} changed"] if others else []))
            off_on = self.mn_offset_on(key)
            send = [no_update if v == was else v for v, was in zip((kind, m[kind], m["sub"], f), shown)]
            return (send[0], opts, send[1], unit, {} if kind == "height" else {"display": "none"}, send[2], send[3],
                    note, applied, {"key": key, "kind": kind, "shift": m[kind], "sub": m["sub"], "scale": f},
                    no_update if off_on in (None, is_on(off_box)) else off_on)

        @app.callback(Output("mn_edited", "data"), Output("mn_max", "value"),
                      Input("mn_kind", "value"), Input("mn_shift", "value"), Input("mn_sub", "value"),
                      Input("mn_scale", "value"), State("mn_who", "value"), State("mn_key", "data"),
                      prevent_initial_call=True)
        def mn_edit(kind, shift, sub, scale, who, key):
            """A box changed by hand (or by a drag on the plot): the state of the patterns chosen. The
            boxes also fire when mn_load fills them: a value counts as an edit only when it differs
            from the one they were filled with (mn_key, sent with them), so filling them late, after
            a Reset or another pattern, never writes an old value back."""
            if not key:
                raise PreventUpdate
            was, key = key, key["key"]
            keys, new, vmax = self.mn_targets(key, who), {}, no_update
            if kind and kind != was["kind"]:
                new["kind"], vmax = kind, MAX_SHIFT[kind]
            elif (fnum(shift) or 0.0) != was["shift"]:
                new = {"kind": was["kind"], was["kind"]: fnum(shift) or 0.0}
            if (fnum(sub) or 0.0) != was["sub"]:
                new["sub"] = fnum(sub) or 0.0
            f = fnum(scale) or 1.0
            if f != was["scale"]:
                self.mn_set_scale(keys, f)
            elif not new:
                raise PreventUpdate
            if new:
                for k in keys:
                    self.mn_set(k, **new)
                self.mn_changed()
            return time.time(), vmax

        @app.callback(Output("mn_status", "children"), Input("mn_reset", "n_clicks"),
                      Input("mn_reset_all", "n_clicks"), State("mn_who", "value"), State("mn_key", "data"),
                      prevent_initial_call=True)
        def mn_reset(_r, _a, who, key):
            if not key:
                raise PreventUpdate
            key = key["key"]
            every = ctx.triggered_id == "mn_reset_all"
            keys = [it["key"] for it in self.mp_items()] if every else self.mn_targets(key, who)
            for k in keys:
                self.manip.pop(k, None)
            self.mn_set_scale(keys, 1.0)
            self.mn_changed()
            return f"Shift, subtract and scale removed from {len(keys)} pattern{'s' if len(keys) != 1 else ''}"

        @app.callback(Output("mn_status", "children", allow_duplicate=True), Input("mn_align", "n_clicks"),
                      State("mn_key", "data"), State("mn_max", "value"), *[State(c, "value") for c in
                                                                         ("bkg_est", "bkg_width", "bkg_p")],
                      prevent_initial_call=True)
        def mn_align(_n, key, vmax, est, width, p):
            if not key:
                raise PreventUpdate
            return self.mn_align_ticked(key["key"], abs(fnum(vmax) or 0.0),
                                        {"bkg_est": est, "bkg_width": width, "bkg_p": p})

    def mn_align_ticked(self, key, vmax, bkg):
        """Align: every ticked pattern but the one shown, to it. Returns the status text."""
        items = self.mp_items(load=True)
        ref = next((it["pat"] for it in items if it["key"] == key), None)
        todo = [it for it in items if it["key"] != key and it["key"] not in self.multi["off"]
                and it["pat"] is not None and it["pat"].has_obs]
        if ref is None or not ref.has_obs or not todo:
            return "Align: open and tick two or more patterns first (they are matched to the one shown)"
        kind = self.mn_get(key)["kind"]
        kind, unit = (kind, " mm" if kind == "height" else {"2theta": "°", "tof": " µs"}.get(ref.axis, ""))
        if not vmax:
            return "Align: give the largest shift to try (±)"
        set_bkg_estimate(ref, bkg)
        got, odd = [], []
        for it in todo:
            if it["pat"].axis != ref.axis:
                odd.append(f"{it['label']}: another x axis")
                continue
            if ref.axis == "2theta" and ref.lam and it["pat"].lam and abs(it["pat"].lam / ref.lam - 1) > 1e-3:
                odd.append(f"{it['label']}: another wavelength")
                continue
            set_bkg_estimate(it["pat"], bkg)
            r = align_shift(ref, it["pat"], kind, vmax, *self.mn_geo)
            if r is None or r[2] or r[1] < 0.3:
                odd.append(f"{it['label']}: " + ("no overlap" if r is None else f"best at the ±{vmax:g}{unit} limit"
                                                 if r[2] else f"poor match ({r[1]:.2f})"))
                continue
            v = round(r[0], 4)
            self.mn_set(it["key"], kind=kind, **{kind: v})
            got.append(v)
        self.mn_changed()
        msg = (f"Aligned {len(got)} pattern{'s' if len(got) != 1 else ''} by {'displacement' if kind == 'height' else 'zero'}"
               + (f": {min(got):+.3f} to {max(got):+.3f}{unit}" if got else "")
               + ". Real peak shifts (e.g. thermal expansion) are hidden too")
        return msg + (("; left as they were: " + "; ".join(odd[:4]) + (f" and {len(odd) - 4} more" if len(odd) > 4 else ""))
                      if odd else "")
