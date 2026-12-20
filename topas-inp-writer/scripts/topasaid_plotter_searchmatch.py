"""RietApp's search-match part (a mixin of topasaid_plotter.RietApp): the Search match and view
library section (library search, the entries list, Score entries / Score search), Peak search
(read or find peak lists) and Run Rietveld (a /topasaid-build job for the ticked entries).

Uses RietApp's state: self.lib_mem (ticks and scale factors), self.lib_keys, self.lib_scores,
self.lib_alts, self.job (the running ScoreJob), self.ds, self.app.
"""

import os
import time

from dash import ALL, ctx, dcc, html, Input, no_update, Output, State

from read_riet import fnum
from topasaid_plotter_figure import DEFAULTS, is_on
from plot_library import (find_peaks_file, is_peak_spec, is_tick_file, lib_current, LIB_ENV, lib_pos_of,
                          lib_specs, peak_files, PEAKS_SUFFIX, search_library, without)
from plot_search_match import (data_file_of, instruments, lib_cifs, ScoreJob, scorer_dir,
                               search_match_instrument, write_rietveld_job)
from topasaid_plotter_ui import (_arrow, _dim, _dropdown, _note, _num, _radio, _row, _row_style,
                                 _section, _text, add_lines, ask_open_paths, GREY, HEAD, HITS_HINT,
                                 HITS_LISTED, LIB_MAX_ROWS, list_row, LIST_BOX, NARROW, PEAK_TYPES, SMALL)


class SearchMatch:
    def library_section(self):
        st = self.st
        return _section("Search match and view library", [
            _dim("lib_show", self.show_bar("lib_show", st.get("lib_show"), "show library entries",
                          html.Button("Clear entries", id="lib_clear",
                                      title="remove the library entries and stick files from the list, keeping "
                                            "the peak lists (the library itself is not changed)"))),
            html.Span("Search library", style=HEAD),
            html.Div([dcc.Input(id="lib_query", debounce=0.5, placeholder="e.g. Al2O3, Zn O or Al-O; Ca-F",
                                style={"width": "150px", **SMALL}),
                      html.Button("Add all", id="lib_add_all", title="add every match to the list", disabled=True),
                      html.Button("Score search", id="lib_score_add", disabled=True,
                                  style={} if scorer_dir() else {"display": "none"},
                                  title="About 5-30 s per 1000 matches; the button shows the progress and Stop "
                                        "ends it. Find peaks in the pattern shown (threshold under Peak search), then score "
                                        "every match of the search (all of them, not only the first 50) with "
                                        "topas-search-match's screen (Python only, no TOPAS) and add the best to "
                                        "the list, best first, with the entries that explain the pattern ticked: "
                                        "one entry per group of look-alikes (the others are named in its score's "
                                        "hover), the number of groups in 'list best'."),
                      html.Span(title="Score search lists the best this many look-alike groups (the phases "
                                      "that explain the pattern always, even weak ones)",
                                children=[html.Span("list best ", style={**GREY, "marginRight": "3px"}),
                                          _num("lib_best", 50, 10, "52px")]),
                      html.Span(title="rounds of the screen for Score search and Score entries: each round "
                                      "picks (ticks) the entry that best explains the peaks still unexplained. "
                                      "More rounds can find weaker phases but also pick chance matches",
                                children=[html.Span("Search rounds", style={**GREY, "marginRight": "3px"}),
                                          _num("lib_rounds", 3, 1, "40px")]),
                      html.Button("Stop", id="lib_stop_add", style={"display": "none"},
                                  title="stop scoring (the list is left as it was)")],
                     style={"display": "flex", "flexWrap": "wrap", "gap": "4px", "alignItems": "center"}),
            html.Div("An id, formula, name or chemistry.\n"
                     "Ca+F: CaF2 only; Ca F: CaF2, Ca5(PO4)3F, ...; Ca-F: Ca, CaF2, F2, ...\n"
                     "Wildcards * and ?: icsd_1*, *fluorite*, La?O3; * alone: everything\n"
                     "Several searches separated by ; e.g. Al-O; Zn+O; CaF2",
                     style={**GREY, "whiteSpace": "pre-line"}),
            dcc.Dropdown(id="lib_hits", options=[], placeholder=HITS_HINT, optionHeight=36, style=SMALL),
            html.Span("Entries", style=HEAD),
            html.Div([_arrow("lib_prev", "◀", "previous entry (Shift+←; ← alone with one model and one pattern). "
                                             "The highlighted entry is drawn part-way up the view"),
                      _num("lib_pos", lib_pos_of(st), 1, "48px"),
                      _arrow("lib_next", "▶", "next entry (Shift+→; → alone with one model and one pattern). "
                                              "Tick an entry to keep it drawn; the box beside it scales it "
                                              "(1 = automatic)"),
                      html.Button("Tick all", id="lib_tick_all", style={"marginLeft": "6px"}),
                      html.Button("Untick all", id="lib_untick_all"),
                      html.Button("Delete unticked", id="lib_keep",
                                  title="remove the unticked entries from this list (the library itself "
                                        "is not changed)"),
                      html.Button("Auto colours", id="lib_colour_auto",
                                  title="every entry back to the default colour sequence (a row's colour box "
                                        "picks one)"),
                      html.Button("Score entries", id="lib_score",
                                  style={} if scorer_dir() else {"display": "none"},
                                  title="About 5-30 s per 1000 entries; the button shows the progress "
                                        "and Stop ends it. Runs topas-search-match's screen (Python only, no TOPAS) on "
                                        "the pattern shown with just these library entries: reorders the list "
                                        "best first, ticks the entries that explain the pattern, and shows each "
                                        "entry's score (– = no match). Stick and peak files are not scored."),
                      html.Button("Stop", id="lib_stop", style={"display": "none"},
                                  title="stop scoring (the list is left as it was)"),
                      html.Span(id="lib_score_extras", style={"display": "none"}, children=[
                          html.Button("Clear scores", id="lib_unscore",
                                      title="remove the scores from the list (the order and ticks stay)"),
                          html.Button("Delete look-alikes", id="lib_dedupe",
                                      title="keep the best entry of each group of look-alikes the scoring found "
                                            "(same structure, same lines: shown as 'alternative' in a score's "
                                            "hover) and remove the rest; ticked entries are kept")])],
                     style={"display": "flex", "flexWrap": "wrap", "gap": "4px", "alignItems": "center",
                            "margin": "3px 0"}),
            html.Div(id="lib_rows", style=LIST_BOX),
            _dim("lib_draw", _row("Highlighted (%)", html.Div([_num("lib_view_pct", st.get("lib_view_pct"), 5, NARROW),
                                                              html.Span(" of the view height (0 = own scale)",
                                                                        style=GREY)]))),
            # the list itself (entry ids, stick-file and peak-list paths, one per line): the rows and
            # every button edit it; not shown
            dcc.Textarea(id="lib_ids", value=st.get("lib_ids") or "", style={"display": "none"}),
            _dim("lib_draw:2", _row("Min rel. I (%)", _num("lib_min_rel", st.get("lib_min_rel"), 0.5))),
            _row("Library folder", _text("lib_dir", st.get("lib_dir") or "", placeholder="$" + LIB_ENV)),
            _dim("lib_draw:3",
                 _row("Draw entries as", _radio("lib_mode", [("sticks", "sticks"), ("lanes", "hkl ticks"), ("both", "both")],
                                                st.get("lib_mode") or DEFAULTS["lib_mode"])),
                 _row("Stick line style", _radio("lib_dash", [("solid", "solid"), ("dash", "dashed")],
                                                 st.get("lib_dash") or DEFAULTS["lib_dash"]))),
            html.Div(id="lib_status", style={"marginTop": "4px", **GREY}),
        ])

    def peaks_section(self):
        st = self.st
        return _section("Peak search", [
            _dim("pk_show", self.show_bar("pk_show", st.get("pk_show"), "show peaks",
                          html.Button("Clear peaks", id="lib_clear_peaks",
                                      title="remove the peak lists from the list (their files are kept)"))),
            html.Span("Read or find peaks", style=HEAD),
            html.Div([html.Button("File…", id="pk_file", title="one or more peak lists"),
                      html.Button("Folder…", id="pk_dir",
                                  title="every *" + PEAKS_SUFFIX + " file in a folder"),
                      dcc.Checklist(id="pk_sub", value=["on"], style={"display": "inline-block"},
                                    options=[{"label": " include subfolders", "value": "on"}])],
                     style={"display": "flex", "flexWrap": "wrap", "gap": "4px", "alignItems": "center",
                            "margin": "3px 0"}),
            html.Div([html.Button("Find peaks", id="pk_find",
                                  title="peak search of the pattern shown (peak_search.py); writes <stem>"
                                        + PEAKS_SUFFIX + " next to it, overwriting an older one"),
                      html.Span("threshold (σ)", style={"marginLeft": "6px", **GREY}),
                      _num("pk_sig", 5.0, 0.5, "52px")],
                     style={"display": "flex", "gap": "4px", "alignItems": "center", "margin": "3px 0"}),
            html.Div(id="pk_status", style={"marginTop": "2px", **GREY}),
            _note("Peak lists join the entries list in Search match and view library, above."),
        ])

    def library_status(self, s):
        """The PXRD library status line: only problems (entries that could not be loaded)."""
        ds = self.ds
        ds.library(s)
        return list(ds.lib_errors)

    # ---- callbacks: the PXRD library list ------------------------------------------------------
    def pattern_at(self, pidx):
        """Pattern number pidx of the file shown (the first if blank; the last if past the end),
        or None if it has none."""
        pats = self.ds.patterns
        return pats[min(pidx or 0, len(pats) - 1)] if pats else None

    def lib_folder(self, ldir):
        """The library folder: the one typed in the sidebar, else the one the plotter was opened with."""
        return (ldir or "").strip() or self.ds.lib_dir

    def library_rows(self, text, ldir, pos):
        """One row per entry: tick box and label (the current entry highlighted), and a scale box
        shown while ticked."""
        s = {"lib_ids": text, "lib_pos": pos, "lib_dir": ldir}
        labels = {p.spec: p.label for p in self.ds.library(s)}
        cur, rows, specs = lib_current(s), [], lib_specs(s)
        shown = specs[:LIB_MAX_ROWS] + ([cur] if cur in specs[LIB_MAX_ROWS:] else [])
        for sp in shown:
            score = ([html.Span(self.lib_scores[sp][0], title=self.lib_scores[sp][1],
                                style={"margin": "0 4px", **GREY})] if sp in self.lib_scores else [])
            rows.append(list_row("lib", self.lib_key(sp), labels.get(sp, f"{os.path.basename(sp)} (not loaded)"),
                                 sp in self.lib_mem["on"], sp == cur, scale=self.lib_mem["scale"].get(sp, 1.0),
                                 extra=score, row_id=True, title=sp,
                                 fac_title="height factor on the entry's own scale (1 = as found)"))
        if len(specs) > len(shown):
            rows.append(_note(f"... and {len(specs) - len(shown)} more entries, not shown (at most "
                              f"{LIB_MAX_ROWS} rows): ◀ ▶ still step through them; Delete unticked or "
                              f"Delete look-alikes shortens the list."))
        return rows or _note("No entries yet: search the library and pick a match or Add all, "
                             "or read or find peaks.")

    def library_callbacks(self):
        """The entries list: search matches, its rows, the highlighted entry, and every edit of it
        (add, clear, keep ticked, delete look-alikes, step, tick all)."""
        app, mem = self.app, self.lib_mem

        @app.callback(Output("lib_hits", "options"), Output("lib_hits", "placeholder"),
                      Input("lib_query", "value"), State("lib_dir", "value"))
        def lib_search(q, ldir):
            """Matches for the search box; the first one is shown in the closed drop-down."""
            if not (q or "").strip():
                return [], HITS_HINT
            try:
                hits = search_library(self.lib_folder(ldir), q, limit=None)   # all: counted once
            except Exception as e:                      # noqa: BLE001 - no library: no matches
                return [], f"No library: {e}"
            if not hits:
                return [], f"No matches for '{q.strip()}'"
            total, hits = len(hits), hits[:HITS_LISTED]
            if total > HITS_LISTED:
                more = f"   (1 of {total}; the first {HITS_LISTED} are listed and added by Add all)"
            else:
                more = f"   (1 of {total}: open the list, or Add all)" if total > 1 else "   (pick it to add)"
            return [{"label": lab, "value": eid} for eid, lab in hits], hits[0][1] + more

        @app.callback(Output("lib_add_all", "disabled"),
                      Output("lib_score_add", "disabled", allow_duplicate=True),
                      Input("lib_query", "value"), prevent_initial_call="initial_duplicate")
        def lib_search_buttons(q):
            """Add all and Score search are greyed out until there is a search."""
            off = not (q or "").strip()
            busy = self.job is not None and self.job.alive
            return off, off or busy

        @app.callback(Output("lib_rows", "children"),
                      Input("lib_ids", "value"), Input("lib_dir", "value"), Input("version", "data"),
                      Input("lib_scored", "data"), State("lib_pos", "value"))
        def lib_rows(text, ldir, _v, _s, pos):
            return self.library_rows(text, ldir, pos)

        @app.callback(Output({"type": "lib_row", "key": ALL}, "style"), Input("lib_pos", "value"),
                      State("lib_ids", "value"))
        def lib_highlight(pos, text):
            cur = lib_current({"lib_ids": text, "lib_pos": pos})
            return [_row_style(self.lib_keys.get(o["id"]["key"]) == cur) for o in ctx.outputs_list]

        @app.callback(Output("lib_pos", "value", allow_duplicate=True),
                      Input("row_pick", "data"), State("lib_ids", "value"), prevent_initial_call=True)
        def lib_row_pick(r, text):
            """A click on a row of the entries list makes it the highlighted entry (rows.js)."""
            sp = self.lib_keys.get(r.get("key")) if r and r.get("list") == "lib" else None
            specs = lib_specs({"lib_ids": text})
            return specs.index(sp) + 1 if sp in specs else no_update

        @app.callback(Output({"type": "lib_tick", "key": ALL}, "value", allow_duplicate=True),
                      Input("tick_range", "data"), prevent_initial_call=True)
        def lib_tick_range(r):
            """Ticking a box of a selected row in the entries list: every selected row (rows.js)."""
            outs = ctx.outputs_list
            if not r or r.get("list") != "lib":
                return [no_update] * len(outs)
            sel, on = set(r.get("keys") or ()), bool(r.get("on"))
            for h in sel:
                sp = self.lib_keys.get(h)
                if sp:
                    (mem["on"].add if on else mem["on"].discard)(sp)
            return [(["on"] if on else []) if o["id"]["key"] in sel else no_update for o in outs]

        @app.callback(Output("lib_ids", "value"), Output("lib_hits", "value"), Output("lib_pos", "value"),
                      Output({"type": "lib_tick", "key": ALL}, "value"),
                      Input("lib_hits", "value"), Input("lib_add_all", "n_clicks"), Input("lib_add", "data"),
                      Input("lib_clear", "n_clicks"), Input("lib_prev", "n_clicks"), Input("lib_next", "n_clicks"),
                      Input("lib_tick_all", "n_clicks"), Input("lib_untick_all", "n_clicks"),
                      Input("lib_keep", "n_clicks"), Input("lib_clear_peaks", "n_clicks"),
                      Input("lib_dedupe", "n_clicks"), Input("row_delete", "data"),
                      State("lib_ids", "value"), State("lib_hits", "options"), State("lib_pos", "value"),
                      State({"type": "lib_tick", "key": ALL}, "value"), prevent_initial_call=True)
        def lib_edit(hit, _a, added, _c, _p, _n, _ta, _ua, _k, _cp, _dd, rdel, text, hits, pos, ticks):
            """Add a picked match, every match, or files read (the first one added becomes the
            current entry, unticked); Clear entries / Clear peaks; Delete unticked; Delete
            look-alikes (the scoring's alternatives, unless ticked); a row's ✕ (rows.js: that row,
            or every selected row); step the current entry; tick or untick them all."""
            trig, keep = ctx.triggered_id, no_update
            specs = lib_specs({"lib_ids": text})
            same = [no_update] * len(ctx.outputs_list[3])     # a wildcard output takes one value per row

            def drop(gone, new_pos=1):
                if not gone:
                    return keep, keep, keep, same
                mem["on"] -= gone
                for s in gone:
                    mem["scale"].pop(s, None)
                    mem["color"].pop(s, None)
                return without(specs, gone), None, new_pos, same

            if trig == "row_delete":
                if not rdel or rdel.get("list") != "lib":
                    return keep, keep, keep, same
                gone = {self.lib_keys[h] for h in rdel.get("keys") or () if h in self.lib_keys} & set(specs)
                p = lib_pos_of({"lib_pos": pos})        # the highlighted entry stays, or the next one left
                left = [s for s in specs if s not in gone]
                if not (1 <= p <= len(specs)) or not left:
                    return drop(gone, 0)                 # none highlighted before, or none left
                nxt = next((s for s in specs[p - 1:] if s not in gone), left[-1])
                return drop(gone, left.index(nxt) + 1)
            if trig == "lib_clear":                     # Clear entries: the peak lists stay
                return drop({s for s in specs if not is_peak_spec(s)})
            if trig == "lib_clear_peaks":
                return drop({s for s in specs if is_peak_spec(s)})
            if trig == "lib_dedupe":
                return drop({s for s in specs if s in self.lib_alts and s not in mem["on"]})
            if trig == "lib_keep":                      # the record, not the boxes: rows past
                return drop({s for s in specs if s not in mem["on"]})   # LIB_MAX_ROWS have none
            if trig in ("lib_prev", "lib_next"):
                n, p = max(len(specs), 1), lib_pos_of({"lib_pos": pos})
                if p < 1:                                # none highlighted: start at the first or last
                    return keep, keep, (n if trig == "lib_prev" else 1), same
                return keep, keep, ((p - 1 + (-1 if trig == "lib_prev" else 1)) % n) + 1, same
            if trig in ("lib_tick_all", "lib_untick_all"):
                if trig == "lib_tick_all":
                    mem["on"] |= set(specs)
                else:
                    mem["on"] -= set(specs)
                return keep, keep, keep, [["on"] if trig == "lib_tick_all" else []] * len(same)
            items = {"lib_hits": [hit] if hit else [], "lib_add_all": [o["value"] for o in hits or []],
                     "lib_add": (added or {}).get("items", [])}.get(trig, [])
            if not items:
                return keep, (None if hit else keep), keep, same
            new = add_lines(text, items)
            return new, None, lib_specs({"lib_ids": new}).index(items[0]) + 1, same

    def peaks_callbacks(self):
        """Read or find peaks: the peak lists found join the entries list (through lib_add)."""
        ds = self.ds

        @self.app.callback(Output("lib_add", "data", allow_duplicate=True), Output("pk_status", "children"),
                           Input("pk_file", "n_clicks"), Input("pk_dir", "n_clicks"), Input("pk_find", "n_clicks"),
                           State("pk_sub", "value"), State("pk_sig", "value"), State("pattern", "value"),
                           prevent_initial_call=True, locked=False)
        def read_peaks(_f, _d, _p, sub, sig, pidx):
            """Read or find peaks: read files (or every *_peaks.txt in a folder) or Find peaks in the pattern shown;
            the files join the entries list (the first becomes the highlighted entry)."""
            trig = ctx.triggered_id
            if trig == "pk_find":
                try:
                    with self.lock:
                        pat = self.pattern_at(pidx)
                    path, n = find_peaks_file(pat, fnum(sig) or 5.0)
                except Exception as e:                  # noqa: BLE001 - shown in the status line
                    return no_update, f"Find peaks failed: {e}"
                return {"items": [path], "t": time.time()}, f"Found {n} peaks: wrote {path}"
            try:
                got = ask_open_paths(ds.home, folder=trig == "pk_dir", filetypes=PEAK_TYPES,
                                     title=("Read every *" + PEAKS_SUFFIX + " file in a folder" if trig == "pk_dir"
                                            else "Read peak lists"))
            except Exception as e:                      # noqa: BLE001 - no Tk on this machine
                return no_update, f"No file dialog here ({e}); paste paths under 'Edit the list as text'."
            if not got:
                return no_update, no_update
            if trig == "pk_dir":
                files = peak_files(got[0], is_on(sub))
                if not files:
                    return no_update, (f"No *{PEAKS_SUFFIX} files in {got[0]}"
                                       + (" or its subfolders" if is_on(sub) else ""))
            else:
                files = [os.path.abspath(p) for p in got]
            return ({"items": files, "t": time.time()},
                    f"Added {len(files)} peak list{'s' if len(files) > 1 else ''}")

    def scoring_callbacks(self):
        """Score entries and Score search (a ScoreJob thread; a 1 s timer shows its progress on the button
        pressed and puts the result in the list when it is done), Stop, and Clear scores."""
        app, mem = self.app, self.lib_mem
        hide = {"display": "none"}

        @app.callback(Output("lib_job_tick", "disabled"),
                      Output("lib_score", "disabled", allow_duplicate=True),
                      Output("lib_score_add", "disabled", allow_duplicate=True),
                      Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_score", "n_clicks"), Input("lib_score_add", "n_clicks"),
                      State("lib_query", "value"), State("lib_ids", "value"), State("lib_dir", "value"),
                      State("pattern", "value"), State("pk_sig", "value"), State("lib_best", "value"),
                      State("lib_rounds", "value"), prevent_initial_call=True)
        def lib_score_start(_s, _a, q, text, ldir, pidx, sig, best, rounds):
            """Score entries: the listed entries. Score search: Find peaks with the threshold given,
            then every match of the search with the listed entries (the screen uses the same
            threshold); the peaks join the list at the top, unticked; of the matches only the
            best `best` look-alike groups are listed (one entry each)."""
            refuse = lambda msg: (no_update, no_update, no_update, msg)      # noqa: E731
            if self.job and self.job.alive:
                return refuse("Scoring is already running.")
            pat, lib = self.pattern_at(pidx), self.lib_folder(ldir)
            specs, first, note, sig_mult = lib_specs({"lib_ids": text}), [], "", None
            keep, nbest = list(specs), None
            if ctx.triggered_id == "lib_score_add":
                if not (q or "").strip():
                    return refuse("Score search: type a search (e.g. Zr-Mo-O, or Al-O; Zn-O) under "
                                  "Search library first.")
                try:
                    hits = search_library(lib, q, limit=None)
                except Exception as e:                  # noqa: BLE001 - no library
                    return refuse(f"Score search: no library: {e}")
                if not hits:
                    return refuse(f"Score search: no matches for '{q.strip()}'")
                nbest = max(1, int(fnum(best) or 50))
                sig_mult = fnum(sig) or 5.0
                try:
                    path, n = find_peaks_file(pat, sig_mult)
                    first, note = [os.path.abspath(path)], f" Found {n} peaks ({sig_mult:g} σ)."
                except Exception as e:                  # noqa: BLE001 - scoring goes on without the list
                    note = f" (Find peaks failed: {e})"
                specs = lib_specs({"lib_ids": add_lines(text, first + [eid for eid, _ in hits])})
            self.job = ScoreJob(pat, lib, specs, sig_mult, first, note,
                                button="add" if ctx.triggered_id == "lib_score_add" else "score",
                                best=nbest, keep=keep + first,
                                rounds=min(max(int(fnum(rounds) or 3), 1), 20)).start()
            return False, True, True, ""

        @app.callback(Output("lib_ids", "value", allow_duplicate=True),
                      Output("lib_pos", "value", allow_duplicate=True),
                      Output("lib_scored", "data"), Output("pk_status", "children", allow_duplicate=True),
                      Output({"type": "lib_tick", "key": ALL}, "value", allow_duplicate=True),
                      Output("lib_score_extras", "style"),
                      Output("lib_job_tick", "disabled", allow_duplicate=True),
                      Output("lib_score", "disabled", allow_duplicate=True),
                      Output("lib_score_add", "disabled", allow_duplicate=True),
                      Output("lib_score", "children"), Output("lib_score_add", "children"),
                      Output("lib_stop", "style"), Output("lib_stop_add", "style"),
                      Input("lib_job_tick", "n_intervals"), State("lib_query", "value"), prevent_initial_call=True)
        def lib_score_tick(_n, q):
            """While the job runs: its progress (stage: done/total and seconds) on the button
            pressed, and Stop beside it. When it is done: the list reordered best first, the picks
            ticked (the tick boxes are set here too, so the redraw that the reorder triggers sees
            them), the scores shown."""
            job, keep = self.job, [no_update] * len(ctx.outputs_list[4])
            idle = (True, False, not (q or "").strip(), "Score entries", "Score search", hide, hide)
            if job is None:
                return (no_update,) * 4 + (keep, no_update) + idle
            if job.alive:
                lab = f"{job.label or 'starting'} ({job.elapsed})"
                buttons = ("Score entries", lab, hide, {}) if job.button == "add" else (lab, "Score search", {}, hide)
                return (no_update,) * 4 + (keep, no_update, False, True, True) + buttons
            self.job = None
            if job.error:
                return (no_update,) * 3 + (job.error, keep, no_update) + idle
            _, ticked, info, note, alts = job.result
            self.lib_scores, self.lib_alts = info, set(alts)
            mem["on"] = set(ticked)
            rows = [self.lib_keys.get(o["id"]["key"]) for o in ctx.outputs_list[4]]
            return (("\n".join(job.order()), 1, time.time(),
                     f"{note} ({job.elapsed}). Hover a score for its details.{job.note}",
                     [["on"] if sp in mem["on"] else [] for sp in rows], {"display": "inline-flex", "gap": "4px"})
                    + idle)

        @app.callback(Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_stop", "n_clicks"), Input("lib_stop_add", "n_clicks"), prevent_initial_call=True)
        def lib_score_stop(_s, _a):
            if self.job:
                self.job.stop()
                return "Stopping…"
            return no_update

        @app.callback(Output("lib_scored", "data", allow_duplicate=True),
                      Output("lib_score_extras", "style", allow_duplicate=True),
                      Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_unscore", "n_clicks"), prevent_initial_call=True)
        def lib_unscore(_n):
            self.lib_scores, self.lib_alts = {}, set()
            return time.time(), hide, ""

    def rietveld_section(self):
        """Run Rietveld: a topasaid job for the ticked library entries; Claude runs it."""
        names = instruments()
        inst, slits = search_match_instrument()
        return _section("Run Rietveld", [
            _row("Instrument", _dropdown("rr_inst", inst if inst in [n for n, _ in names] else None,
                                         [{"label": n, "value": n} for n, _ in names])),
            _row("Slits", _radio("rr_slits", [("fixed", "fixed"), ("variable", "variable")], slits)),
            _row("Data file", _text("rr_data", "", placeholder="the pattern's own file")),
            html.Button("Write Rietveld job", id="rr_write", style={"marginTop": "4px"},
                        title="a job for /topasaid-build: Rietveld refinement (quantitative rules) of the "
                              "pattern shown with the ticked library entries; written as "
                              "<data stem>_rietveld_job.json next to the opened file"),
            html.Div(id="rr_status", style={"marginTop": "4px", **GREY}),
            html.Div(id="rr_cmd_row", style={"display": "none"}, children=[
                html.Code(id="rr_cmd", style={"fontSize": "11px", "wordBreak": "break-all"}),
                dcc.Clipboard(target_id="rr_cmd", title="copy the command",
                              style={"display": "inline-block", "marginLeft": "4px", "cursor": "pointer"})]),
        ])

    # ---- callbacks: Run Rietveld --------------------------------------------------------------------
    def rietveld_callbacks(self):
        """Write Rietveld job: a /topasaid-build job for the ticked library entries."""
        ds, mem = self.ds, self.lib_mem

        @self.app.callback(Output("rr_status", "children"), Output("rr_cmd", "children"),
                           Output("rr_cmd_row", "style"),
                           Input("rr_write", "n_clicks"), State("rr_inst", "value"), State("rr_slits", "value"),
                           State("rr_data", "value"), State("lib_ids", "value"), State("lib_dir", "value"),
                           State("pattern", "value"), prevent_initial_call=True)
        def rr_write(_n, inst, slits, data, text, ldir, pidx):
            refuse = lambda msg: (msg, "", {"display": "none"})                 # noqa: E731
            pat = self.pattern_at(pidx)
            data = (data or "").strip().strip('"') or (data_file_of(pat, ds.inp) if pat else None)
            if not data or not os.path.isfile(data):
                return refuse("No data file: type its path under Data file." if not data
                              else f"No such data file: {data}")
            if not inst:
                return refuse("Pick the instrument.")
            ids = [s for s in lib_specs({"lib_ids": text}) if s in mem["on"] and not is_tick_file(s)]
            if not ids:
                return refuse("Tick the library entries to refine first (stick and peak files cannot be refined).")
            try:
                cifs = lib_cifs(self.lib_folder(ldir), ids)
            except Exception as e:                      # noqa: BLE001 - no library
                return refuse(f"No library: {e}")
            missing = [i for i in ids if i not in cifs]
            if missing:
                return refuse(f"No CIF in the library for {', '.join(missing)}")
            needs = dict(instruments()).get(inst)
            lam = getattr(pat, "lam", None) if needs else None
            if needs and not lam:
                return refuse(f"{inst} needs a wavelength, and the pattern shown has none.")
            path = write_rietveld_job(ds.home, os.path.abspath(data), inst, slits, [cifs[i] for i in ids], lam)
            return (f"Wrote {path} ({len(ids)} phase{'s' if len(ids) > 1 else ''}). Paste this into "
                    "Claude to build and run the refinement:", f'/topasaid-build "{path}"', {"marginTop": "2px"})
