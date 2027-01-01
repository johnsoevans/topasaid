"""RietApp's semi-quantitative estimate (a mixin of topasaid_plotter.RietApp): the Semi-quantitative pull-down of the
Search match panel. Estimate composition gives the ticked library entries' wt% in about a second, without TOPAS
(semiquant.py): a list in the panel, a figure beside each ticked row, and a pie in a corner of the single view.

Hidden with "semiquant": false in ~/.topas_rplot_defaults.json (TOPASAID_SEMIQUANT=0 or 1 in the environment overrides
it: tests). The few lines about it in the other modules are marked semi-quant.

State: sq, the last estimate (semiquant.estimate's dict, with what it was made from: key, the pattern, and sig), or
None; sq_pie, whether its pie is drawn. An estimate is out of date when the ticks, the pattern, its shift, the
library or the instrument are no longer those of sig. It is not kept in a session: it is quick to make again."""
import copy
import json
import os
import time

from dash import dcc, html, Input, no_update, Output, State

from plot_library import is_tick_file, lib_specs, lib_wavelength, USER_DEFAULTS
from topasaid_plotter_figure import is_on
from topasaid_plotter_ui import _bar, _btn, _fold, _note, _tick, _tip, GREY


def semiquant_on():
    """Whether the pull-down is shown: yes, unless "semiquant": false is in the user defaults file."""
    env = os.environ.get("TOPASAID_SEMIQUANT", "").strip()
    if env in ("0", "1"):
        return env == "1"
    try:
        with open(USER_DEFAULTS, encoding="utf-8") as fh:
            return json.load(fh).get("semiquant") is not False
    except (OSError, ValueError, AttributeError):
        return True


SQ_ON = semiquant_on()


class SemiQuant:
    """The Semi-quantitative part of RietApp (state: the module's docstring)."""
    sq, sq_pie, sq_inst = None, True, (None, None)

    def semiquant_fold(self):
        """The pull-down, a list of one element; [] when switched off."""
        if not SQ_ON:
            return []
        from semiquant import WARNING
        return [_fold("sm_semiquant", "Semi-quantitative", children=[
            _note(WARNING),
            _bar(_btn("Estimate composition", "sq_run", primary=True, disabled=True)),
            _tip("sq_run", "Estimate the wt% of the ticked library entries in the pattern shown, from the library's "
                           "intensities (about a second, no TOPAS). Tick every phase that is present: the amounts are "
                           "made to add up to 100%.\n"
                           "Uses the Instrument and Slits under Rietveld set up. Stick files and peak lists are left "
                           "out. Two entries of one phase are added together."),
            html.Div(id="sq_why", className="rp-note"),
            html.Div(_tick("sq_pie", "show the pie", self.sq_pie), id="sq_pie_box"),
            _tip("sq_pie_box", "Draw the estimate as a pie in a corner of the plot (single view). Its place and size are "
                               "the pie's under Display and style. When the fit's own wt% pie is shown, that is "
                               "drawn instead."),
            html.Div(id="sq_out"),
            dcc.Store(id="sq_rev"),                 # up at each estimate: the plot is drawn again
        ])]

    # ---- the estimate and whether it still holds --------------------------------------------------
    def sq_ids(self, text):
        """The ticked library entries of an entries list, in its order."""
        return [s for s in lib_specs({"lib_ids": text}) if s in self.lib_mem["on"] and not is_tick_file(s)]

    def sq_sig(self, text, ldir, key):
        """What an estimate depends on."""
        return key, self.mn_sig(key), tuple(sorted(self.sq_ids(text))), self.lib_folder(ldir), self.sq_inst

    def sq_state(self, text, ldir, pidx):
        """None (no estimate), 'ok', 'old' (out of date) or 'other' (of another pattern)."""
        if not self.sq:
            return None
        key = self.mp_current(pidx) if self.ds.patterns else None
        if key != self.sq["key"]:
            return "other"
        return "ok" if self.sq["sig"] == self.sq_sig(text, ldir, key) else "old"

    def sq_drawn(self, s):
        """The estimate for the drawing of settings s (its _sq): ([(label, wt, first entry)], out of date), or None."""
        state = self.sq_state(s.get("lib_ids"), s.get("lib_dir"), s.get("pattern")) if self.sq and self.sq_pie else None
        if state not in ("ok", "old"):
            return None
        return [(g["label"], g["wt"], g["ids"][0]) for g in self.sq["groups"]], state == "old"

    def sq_row(self, spec):
        """The wt% beside a row of the entries list: [] or one element (greyed by sq_update when out of date)."""
        from semiquant import wt_text
        g = next((g for g in self.sq["groups"] if spec in g["ids"]), None) if self.sq else None
        if g is None or spec not in self.lib_mem["on"]:
            return []
        more = "" if len(g["ids"]) < 2 else (
            f"\nThe total of the {len(g['ids'])} ticked entries of this phase." if g["kind"] == "same" else
            f"\nOne figure for {g['label']}: their lines are too alike to tell them apart.")
        return [html.Span(wt_text(g["wt"]) + "%", className="rp-sq", title="Estimated wt%, from library intensities." + more,
                          style={"margin": "0 4px", "fontWeight": 600})]

    def sq_table(self, state):
        """The panel's list of the estimate."""
        from semiquant import wt_text
        r = self.sq
        if not r:
            return []
        if state == "other":
            return _note("The last estimate was for another pattern.")
        rows = [html.Div([html.Span(wt_text(g["wt"]) + "%", style={"display": "inline-block", "width": "42px",
                                                                   "fontWeight": 600}), g["label"]]) for g in r["groups"]]
        head = ("Out of date (the ticked entries, shift, library or instrument have changed): press Estimate composition "
                "again" if state == "old" else "Estimated wt%")
        return [_note(head), html.Div(rows, style={"fontSize": "12px", **({"opacity": 0.45} if state == "old" else {})}),
                *[html.Div(n + ".", style=GREY) for n in r["notes"]],
                html.Div(f"{100 * r['unexplained']:.0f}% of the peak area is not explained by the ticked entries.", style=GREY)]

    # ---- callbacks ----------------------------------------------------------------------------------
    def semiquant_callbacks(self):
        """Estimate composition, the pie's tick box, and the out-of-date marks."""
        if not SQ_ON:
            return
        app = self.app

        @app.callback(Output("sq_rev", "data"), Output("lib_scored", "data", allow_duplicate=True),
                      Output("pk_status", "children", allow_duplicate=True),
                      Input("sq_run", "n_clicks"), State("lib_ids", "value"), State("lib_dir", "value"),
                      State("pattern", "value"), State("rr_inst", "value"), State("rr_slits", "value"),
                      prevent_initial_call=True, locked=False, running=[(Output("sq_run", "disabled"), True, False)])
        def sq_run(_n, text, ldir, pidx, inst, slits):
            """The fit runs without the lock, on a copy of the pattern as shifted now."""
            import semiquant as SQ                      # here: scipy only when it is used
            from pattern_ops import set_bkg_estimate
            refuse = lambda msg: (no_update, no_update, f"Estimate composition: {msg}")             # noqa: E731
            with self.lock:
                pat, lib, ids = self.pattern_at(pidx), self.lib_folder(ldir), self.sq_ids(text)
                left = sum(s in self.lib_mem["on"] for s in lib_specs({"lib_ids": text})) - len(ids)
                if pat is None or not getattr(pat, "has_obs", False) or pat.yobs is None:
                    return refuse("open a measured pattern first")
                if pat.axis not in ("2theta", "other"):
                    return refuse("the pattern must have a 2θ axis")
                if not ids:
                    return refuse("tick the library entries first")
                set_bkg_estimate(pat, self.view_s or self.st)       # as the plot has it
                pat, key = copy.copy(pat), self.mp_current(pidx)
                self.sq_inst = (inst, slits)
                sig = self.sq_sig(text, ldir, key)
                known = self.lib_fits if self.lib_fits_for == (key, self.mn_sig(key)) else {}
                cells = [known.get(i, (0.0, 0.0))[0] for i in ids]
            t = time.time()
            try:
                r = SQ.estimate(pat.x, pat.yobs, SQ.library_phases(lib, ids), getattr(pat, "lam", None) or lib_wavelength(lib),
                                SQ.instrument(inst, slits), pat.bkg, cells)
            except (ValueError, OSError) as e:          # its message is for the user
                return refuse(str(e))
            except Exception as e:                      # noqa: BLE001 - shown in the status line
                return refuse(f"failed: {e}")
            with self.lock:
                self.sq = dict(r, key=key, sig=sig)
            n = len(r["groups"])
            msg = (f"Estimated {n} phase{'s' if n > 1 else ''} ({time.time() - t:.1f} s, no TOPAS); "
                   f"{100 * r['unexplained']:.0f}% of the peak area unexplained"
                   + (f"; {left} ticked stick file{'s' if left > 1 else ''} or peak list{'s' if left > 1 else ''} left out"
                      if left else ""))
            return time.time(), time.time(), msg

        @app.callback(Output("sq_rev", "data", allow_duplicate=True), Input("sq_pie", "value"),
                      Input("rr_inst", "value"), Input("rr_slits", "value"), prevent_initial_call=True)
        def sq_options(pie, inst, slits):
            """The pie's tick box, or another instrument: drawn again if there is an estimate."""
            was = self.sq_pie, self.sq_inst
            self.sq_pie, self.sq_inst = is_on(pie), (inst, slits)
            return time.time() if self.sq and was != (self.sq_pie, self.sq_inst) else no_update

        @app.callback(Output("sq_out", "children"), Output("lib_rows", "className"), Output("sq_run", "disabled"),
                      Output("sq_why", "children"), Input("dim_state", "data"), Input("sq_rev", "data"),
                      Input("lib_dir", "value"), Input("lib_dir", "placeholder"), State("lib_ids", "value"),
                      State("pattern", "value"))
        def sq_update(_d, _r, ldir, _default, text, pidx):
            """After each drawing: whether the estimate still holds, and whether one can be made."""
            from semiquant import can_estimate
            state = self.sq_state(text, ldir, pidx)
            why = ("" if can_estimate(self.lib_folder(ldir)) else
                   "Not possible with this library: it has no absolute intensities. Use the full library, or a compressed "
                   "one that has them (file name ending in _rir).")
            pat = self.ds.patterns and self.ds.source
            if not why and not pat:
                why = "Open a pattern first."
            elif not why and not self.sq_ids(text):
                why = "Tick the library entries that are present first."
            return self.sq_table(state), "" if state == "ok" else "rp-sq-old", bool(why), why
