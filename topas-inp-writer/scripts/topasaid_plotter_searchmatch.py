"""RietApp's search-match part (a mixin of topasaid_plotter.RietApp): the Search match
panel (library search and its matches list, the entries list, Score+add / Score entries), Peak search
(read or find peak lists) and Run Rietveld (a /topasaid-build job for the ticked entries).

Uses RietApp's state: self.lib_mem (ticks and scale factors), self.lib_keys, self.hits_all,
self.hits and self.hit_keys (the search's matches), self.lib_scores, self.lib_alts, self.job (the running
ScoreJob), self.ds, self.app.
"""

import os
import threading
import time

import dash_bootstrap_components as dbc
from dash import ALL, ClientsideFunction, ctx, dcc, html, Input, no_update, Output, State
from dash.exceptions import PreventUpdate

from read_riet import fnum
from topasaid_plotter_figure import DEFAULTS, is_on
from plot_library import (default_lib_dir, find_peaks_file, is_peak_spec, is_tick_file, lib_current, LIB_DB,
                          LIB_ENV, lib_pos_of, lib_specs, organic_ids, peak_files, PEAKS_SUFFIX, search_library,
                          set_default_lib_dir, warm_library, without)
from plot_search_match import (data_file_of, instruments, lib_cifs, ScoreJob, scorer_dir,
                               search_match_instrument, write_rietveld_job)
from topasaid_plotter_ui import (_arrow, _bar, _btn, _check, _dim, _dropdown, _note, _num, _radio, _row,
                                 _row_style, _section, _sub, _tick, _text, _tip, add_lines, ask_open_paths, GREY,
                                 HITS_HINT, LIB_MAX_ROWS, list_row, LIST_BOX, PEAK_TYPES, short_key)


HIT_BOX = dict(LIST_BOX, maxHeight="140px")         # the matches list: about 6 rows, then it scrolls


class SearchMatch:
    def library_section(self):
        st = self.st
        scorer = {} if scorer_dir() else {"display": "none"}      # no topas-search-match: no scoring
        return _section([
            _note("Four steps, in turn: pick the library, search it, add or score the matches, then look "
                  "through and select the entries."),
            _sub("Library", 1),
            html.Div(_text("lib_dir", st.get("lib_dir") or "", placeholder=default_lib_dir() or "$" + LIB_ENV),
                     id="lib_dir_box"),
            _tip("lib_dir_box", "the folder holding " + LIB_DB + " (blank: the default set with Set as default, "
                 "else $" + LIB_ENV + ", else ~/topasaid/pxrd_library)"),
            _bar(_btn("Select database", "lib_db_browse"), _btn("Set as default", "lib_db_default")),
            _tip("lib_db_browse", "pick the library's " + LIB_DB + "; its folder goes in the box"),
            _tip("lib_db_default", "remember this library folder for every plot (~/.topas_rplot_defaults.json): "
                 "used whenever the box is blank"),
            _sub("Set search chemistry", 2),
            dbc.Input(id="lib_query", debounce=0.5, placeholder="e.g. Al2O3, Zn O or Al-O; Ca-F", size="sm"),
            dbc.Tooltip(html.Div("An id, formula, name or chemistry.\n"
                                 "Ca+F: CaF2 only; Ca F: CaF2, Ca5(PO4)3F, ...; Ca-F: Ca, CaF2, F2, ...\n"
                                 "Wildcards * and ?: icsd_1*, *fluorite*, La?O3; * alone: everything\n"
                                 "Several searches separated by ; e.g. Al-O; Zn+O; CaF2",
                                 style={"whiteSpace": "pre-line", "textAlign": "left"}),
                        target="lib_query", placement="right", delay={"show": 300, "hide": 0}, className="rp-tip"),
            html.Div(_tick("lib_no_org", "exclude organics", True), id="lib_no_org_box"),
            _tip("lib_no_org_box", "leave the organic entries (C and H in the formula: the library's 'organic' "
                 "flag where it has one) out of the matches, their count, Add all and Score+add. Off: list and "
                 "score them too. Score entries scores the entries list as it is"),
            # the matches: what the search is doing or found, then a ticked list (Add selected)
            html.Div(HITS_HINT, id="lib_hits_note", className="rp-note"),
            html.Div(id="lib_match_rows", style=HIT_BOX),
            _sub("Add or score the chemistry matches", 3),
            html.Div(className="rp-grid2", children=[
                _btn("Add selected", "lib_add_sel", disabled=True), _btn("Add all", "lib_add_all", disabled=True),
                _btn("Score+add", "lib_score_add", disabled=True, style=scorer),
                _btn("More rounds", "lib_more", style=scorer)]),
            _tip("lib_add_sel", "add the ticked matches to the entries list"),
            _tip("lib_add_all", "add every match listed to the entries list"),
            _tip("lib_score_add", "About 5-30 s per 1000 matches; the progress and Stop are in the status area "
                 "(bottom left). Find peaks in the pattern shown (threshold under Peak search), then score the "
                 "ticked matches (none ticked: every match of the search, also those past the list's 200) with "
                 "topas-search-match's screen (Python only, no TOPAS) and add the best to the entries list, best "
                 "first, with the entries that explain the pattern ticked: one entry per group of look-alikes (the "
                 "others are named in its score's hover), the number of groups in 'List best'."),
            _tip("lib_more", "after a scoring run: go on from it without starting again: the ticked entries count "
                 "as found (their peaks explained first, in list order; untick a doubtful pick, tick a phase you "
                 "know is there), then as many more rounds as 'Rounds' look for further phases among the same "
                 "matches (all of the search's, not only those listed)"),
            _bar(_num("lib_best", 50, 10, "126px", before="List best"), _num("lib_rounds", 3, 1, "110px", before="Rounds"),
                 cls="rp-nowrap", style=scorer),
            _tip("lib_best", "Score+add lists the best this many look-alike groups (the phases that explain "
                 "the pattern always, even weak ones)"),
            _tip("lib_rounds", "rounds of the screen for Score+add and Score entries (and the "
                 "extra rounds of More rounds): each round picks (ticks) the entry that best explains the peaks "
                 "still unexplained. More rounds can find weaker phases but also pick chance matches"),
            html.Div(_tick("lib_quick", "quick search", False), id="lib_quick_box", style=scorer),
            _tip("lib_quick_box", "less accurate but much faster if searching the whole database "
                 "(no difference below about 1000 entries)"),
            _sub("View/select entries", 4),
            _bar(_arrow("lib_prev", "◀", "previous entry (Shift+←; ← alone with one model and one pattern). "
                                         "The highlighted entry is drawn part-way up the view"),
                 _num("lib_pos", lib_pos_of(st), 1, "52px"),
                 _arrow("lib_next", "▶", "next entry (Shift+→; → alone with one model and one pattern). "
                                         "Tick an entry to keep it drawn; the box beside it scales it "
                                         "(1 = automatic)"),
                 _btn("Tick all", "lib_tick_all"), _btn("Untick all", "lib_untick_all")),
            # two equal columns; the scoring's extras join the grid once there are scores
            html.Div(className="rp-grid2", children=[
                _btn("Delete unticked", "lib_keep"), _btn("Clear entries", "lib_clear"),
                _btn("Invert selection", "lib_invert"), _btn("Auto colours", "lib_colour_auto"),
                _btn("Score entries", "lib_score", style=scorer),
                html.Div(id="lib_score_extras", style={"display": "none"}, children=[
                    _btn("Clear scores", "lib_unscore"), _btn("Delete look-alikes", "lib_dedupe")])]),
            _tip("lib_invert", "select the entries that are not selected, and unselect the others (Ctrl+I, "
                 "Cmd+I on a Mac, with the mouse over the list): e.g. select the few to keep, invert, "
                 "then untick or delete the rest"),
            _tip("lib_clear", "remove the library entries and stick files from the list, keeping the peak lists "
                 "(the library itself is not changed)"),
            _tip("lib_keep", "remove the unticked entries from this list (the library itself is not changed)"),
            _tip("lib_colour_auto", "every entry back to the default colour sequence (a row's colour box picks one)"),
            _tip("lib_score", "About 5-30 s per 1000 entries; the progress and Stop are in the status area. Runs "
                 "topas-search-match's screen (Python only, no TOPAS) on the pattern shown with just these "
                 "library entries: reorders the list best first, ticks the entries that explain the pattern, and "
                 "shows each entry's score (– = no match). Stick and peak files are not scored."),
            _tip("lib_unscore", "remove the scores from the list (the order and ticks stay)"),
            _tip("lib_dedupe", "keep the best entry of each group of look-alikes the scoring found (same structure, "
                 "same lines: shown as 'alternative' in a score's hover) and remove the rest; ticked entries are kept"),
            html.Div(id="lib_rows", style=LIST_BOX),
            _sub("Draw entries"),
            _dim("lib_show", html.Div(_tick("lib_show", "show the entries", st.get("lib_show", True)),
                                      id="lib_show_box")),
            _tip("lib_show_box", "draw the library entries, stick files and peak lists on the plot (untick to hide them all "
                 "without changing the list or its ticks)"),
            _dim("lib_draw", _row("Highlighted", _num("lib_view_pct", st.get("lib_view_pct"), 5, "150px",
                                                      unit="% of the view"))),
            html.Div("0 = the entry's own scale", className="rp-note rp-indent"),
            # the list itself (entry ids, stick-file and peak-list paths, one per line): the rows and
            # every button edit it; not shown
            dcc.Textarea(id="lib_ids", value=st.get("lib_ids") or "", style={"display": "none"}),
            _dim("lib_draw:2", _row("Min rel. I", _num("lib_min_rel", st.get("lib_min_rel"), 0.5, "92px", unit="%"))),
            _dim("lib_draw:3",
                 _row("Draw entries as", _radio("lib_mode", [("sticks", "sticks"), ("lanes", "hkl ticks"), ("both", "both")],
                                                st.get("lib_mode") or DEFAULTS["lib_mode"])),
                 _row("Stick lines", _radio("lib_dash", [("solid", "solid"), ("dash", "dashed")],
                                            st.get("lib_dash") or DEFAULTS["lib_dash"]))),
        ])

    def peaks_section(self):
        st = self.st
        return _section([
            _sub("Read or find peaks"),
            _bar(_btn("Find peaks", "pk_find", primary=True), _num("pk_sig", 5.0, 0.5, "124px", before="threshold",
                                                                   unit="σ")),
            _tip("pk_find", "peak search of the pattern shown (peak_search.py); writes <stem>" + PEAKS_SUFFIX
                 + " next to it, overwriting an older one"),
            _bar(_btn("File…", "pk_file"), _btn("Folder…", "pk_dir"), _check("pk_sub", "include subfolders", True)),
            _bar(_btn("Clear peaks", "lib_clear_peaks")),
            _tip("lib_clear_peaks", "remove the peak lists from the list (their files are kept)"),
            _tip("pk_file", "read one or more peak lists"),
            _tip("pk_dir", "read every *" + PEAKS_SUFFIX + " file in a folder"),
            html.Div(_tick("pk_labels", "label peak positions", st.get("pk_labels", True)), id="pk_labels_box"),
            _tip("pk_labels_box", "write each peak's position (the x axis's units) at the top of its stick, in the "
                 "peak list's colour; labels that would overlap a stronger peak's are left out (hover a stick for "
                 "its position). Single view, peaks drawn as sticks"),
            _note("Peak lists join the entries list under Search match, ticked: tick or untick them there "
                  "to show or hide them."),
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
        """The library folder: the one typed in the Search match panel, else the one the plotter was opened with."""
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

    def hit_row(self, eid, label, on, listed):
        """One row of the matches list (step 2): a tick box and the match's label; greyed and
        'listed' (no tick) when the entries list has it already."""
        return html.Div(dcc.Checklist(
            id={"type": "lib_hit", "key": short_key(eid, self.hit_keys)}, value=["on"] if on and not listed else [],
            options=[{"label": label + ("  (listed)" if listed else ""), "value": "on", "disabled": listed}],
            inputStyle={"marginRight": "4px"},
            labelStyle={"display": "block", "whiteSpace": "nowrap", "overflow": "hidden", "textOverflow": "ellipsis"}),
            title=eid, style=GREY if listed else None)

    def library_callbacks(self):
        """The entries list: search matches, its rows, the highlighted entry, and every edit of it
        (add, clear, keep ticked, delete look-alikes, step, tick all)."""
        app, mem = self.app, self.lib_mem

        @app.callback(Output("lib_hits_note", "children"), Output("lib_match_rows", "children"),
                      Input("lib_query", "value"), Input("lib_ids", "value"), Input("lib_no_org", "value"),
                      State("lib_dir", "value"), State({"type": "lib_hit", "key": ALL}, "value"))
        def lib_search(q, text, no_org, ldir, ticks):
            """Step 2: the search's matches as a ticked list (the first LIB_MAX_ROWS) under a line saying
            how many were found; with 'exclude organics' ticked the organic entries are left out of
            both (and so of Add all and Score+add); those already in the entries list greyed,
            'listed'. A change of the entries list or of the tick redraws the rows without searching
            again, keeping the other ticks. (While the search runs, tplot.searching has put 'looking
            for chemistry matches (n s)…' on the line.)"""
            on, lib = set(), self.lib_folder(ldir)
            if ctx.triggered_id in ("lib_ids", "lib_no_org"):
                if not self.hits_all:
                    raise PreventUpdate
                on = {self.hit_keys.get(s["id"]["key"]) for s, v in zip(ctx.states_list[1], ticks) if v}
            else:
                self.hits_all = self.hits = []
                if not (q or "").strip():
                    return HITS_HINT, []
                try:
                    self.hits_all = search_library(lib, q, limit=None)   # all: counted once
                except Exception as e:                  # noqa: BLE001 - no library: no matches
                    return f"No library: {e}", []
                if not self.hits_all:
                    return f"no matches for '{q.strip()}'", []
            self.hits = self.hits_all
            if is_on(no_org):
                org = organic_ids(lib)
                self.hits = [h for h in self.hits_all if h[0] not in org]
            left_out = len(self.hits_all) - len(self.hits)
            org_note = f" ({left_out:,} organic left out)" if left_out else ""
            listed, n = set(lib_specs({"lib_ids": text})), len(self.hits)
            rows = [self.hit_row(eid, lab, eid in on, eid in listed) for eid, lab in self.hits[:LIB_MAX_ROWS]]
            if not n:
                note = (f"no matches for '{(q or '').strip()}'{org_note}: untick 'exclude organics' to "
                        "list them")
            elif n > LIB_MAX_ROWS:
                note = f"{n:,} found, the first {LIB_MAX_ROWS} listed{org_note}: tick the ones to add"
            else:
                note = f"{n} found{org_note}: tick {'the ones' if n > 1 else 'it'} to add"
            return note, rows

        @app.callback(Input("panel_search", "style"), State("lib_dir", "value"), locked=False)
        def lib_warm(style, ldir):
            """The Search match panel shown (or open at start): load the library's catalogue in a
            thread, once per folder, so the first search (~15 s cold) is quick while the
            chemistry is typed. Not done at start: most sessions never search."""
            lib = self.lib_folder(ldir)
            if (style or {}).get("display") == "none" or not lib or lib in self.lib_warmed:
                return
            self.lib_warmed.add(lib)
            threading.Thread(target=warm_library, args=(lib,), daemon=True).start()

        app.clientside_callback(ClientsideFunction("tplot", "searching"),
                                Output("lib_hits_note", "children", allow_duplicate=True),
                                Input("lib_query", "value"), prevent_initial_call=True)

        @app.callback(Output("lib_dir", "value"), Input("lib_db_browse", "n_clicks"),
                      State("lib_dir", "value"), prevent_initial_call=True, locked=False)
        def lib_db_browse(_n, ldir):
            """Select database: the system's open dialog for the library's sqlite file; the box gets its folder."""
            cur = self.lib_folder(ldir)
            start = cur if cur and os.path.isdir(cur) else self.open_home()
            try:
                got = ask_open_paths(start, title="Library database (" + LIB_DB + ")",
                                     filetypes=[("PXRD library", LIB_DB), ("SQLite", "*.sqlite"),
                                                ("All files", "*.*")])
            except Exception:                           # noqa: BLE001 - no file dialog here: type the folder
                return no_update
            return os.path.dirname(os.path.abspath(got[0])) if got else no_update

        @app.callback(Output("pk_status", "children", allow_duplicate=True), Output("lib_dir", "placeholder"),
                      Input("lib_db_default", "n_clicks"), State("lib_dir", "value"), prevent_initial_call=True)
        def lib_db_default(_n, ldir):
            """Set as default: the library folder in the box (blank: the one in use) is remembered."""
            folder = os.path.abspath(self.lib_folder(ldir))
            if not os.path.isfile(os.path.join(folder, LIB_DB)):
                return f"Not set: no {LIB_DB} in {folder}", no_update
            try:
                set_default_lib_dir(folder)
            except OSError as e:
                return f"Could not save the default: {e}", no_update
            self.ds.lib_dir = folder                 # a blank box now means this folder
            return f"Default library: {folder}", folder

        @app.callback(Output("lib_add_sel", "disabled"), Output("lib_add_all", "disabled"),
                      Output("lib_score_add", "disabled", allow_duplicate=True),
                      Input("lib_query", "value"), prevent_initial_call="initial_duplicate")
        def lib_search_buttons(q):
            """Add selected, Add all and Score+add are greyed out until there is a search."""
            off = not (q or "").strip()
            busy = self.job is not None and self.job.alive
            return off, off, off or busy

        @app.callback(Output("lib_rows", "children"),
                      Input("lib_ids", "value"), Input("lib_dir", "value"), Input("version", "data"),
                      Input("lib_scored", "data"), State("lib_pos", "value"))
        def lib_rows(text, ldir, _v, _s, pos):
            sent, self.rows_sent = self.rows_sent, None
            if sent == (text, ldir) and set(ctx.triggered_prop_ids) <= {"lib_ids.value", "lib_scored.data"}:
                raise PreventUpdate                 # the scoring tick sent these rows already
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

        @app.callback(Output("lib_ids", "value"), Output("lib_pos", "value"),
                      Output({"type": "lib_tick", "key": ALL}, "value"),
                      Input("lib_add_sel", "n_clicks"), Input("lib_add_all", "n_clicks"), Input("lib_add", "data"),
                      Input("lib_clear", "n_clicks"), Input("lib_prev", "n_clicks"), Input("lib_next", "n_clicks"),
                      Input("lib_tick_all", "n_clicks"), Input("lib_untick_all", "n_clicks"),
                      Input("lib_keep", "n_clicks"), Input("lib_clear_peaks", "n_clicks"),
                      Input("lib_dedupe", "n_clicks"), Input("row_delete", "data"), Input("model_clear", "n_clicks"),
                      State("lib_ids", "value"), State("lib_pos", "value"),
                      State({"type": "lib_tick", "key": ALL}, "value"),
                      State({"type": "lib_hit", "key": ALL}, "value"), prevent_initial_call=True)
        def lib_edit(_s, _a, added, _c, _p, _n, _ta, _ua, _k, _cp, _dd, rdel, _mc, text, pos, ticks, hit_ticks):
            """Add the ticked matches (Add selected), every match listed (Add all), or files read (the first one added becomes the
            current entry; unticked, except peak lists from Peak search: lib_add's tick);
            Clear entries / Clear peaks; Delete unticked; Delete
            look-alikes (the scoring's alternatives, unless ticked); a row's ✕ (rows.js: that row,
            or every selected row); step the current entry; tick or untick them all."""
            trig, keep = ctx.triggered_id, no_update
            specs = lib_specs({"lib_ids": text})
            same = [no_update] * len(ctx.outputs_list[2])     # a wildcard output takes one value per row

            def drop(gone, new_pos=1):
                if not gone:
                    return keep, keep, same
                mem["on"] -= gone
                for s in gone:
                    mem["scale"].pop(s, None)
                    mem["color"].pop(s, None)
                return without(specs, gone), new_pos, same

            if trig == "row_delete":
                if not rdel or rdel.get("list") != "lib":
                    return keep, keep, same
                gone = {self.lib_keys[h] for h in rdel.get("keys") or () if h in self.lib_keys} & set(specs)
                p = lib_pos_of({"lib_pos": pos})        # the highlighted entry stays, or the next one left
                left = [s for s in specs if s not in gone]
                if not (1 <= p <= len(specs)) or not left:
                    return drop(gone, 0)                 # none highlighted before, or none left
                nxt = next((s for s in specs[p - 1:] if s not in gone), left[-1])
                return drop(gone, left.index(nxt) + 1)
            if trig == "model_clear":                   # New (the top bar): the whole list, and the scoring
                self.last_run, self.lib_scores, self.lib_alts = None, {}, set()
                return drop(set(specs), 0)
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
                    return keep, (n if trig == "lib_prev" else 1), same
                return keep, ((p - 1 + (-1 if trig == "lib_prev" else 1)) % n) + 1, same
            if trig in ("lib_tick_all", "lib_untick_all"):
                if trig == "lib_tick_all":
                    mem["on"] |= set(specs)
                else:
                    mem["on"] -= set(specs)
                return keep, keep, [["on"] if trig == "lib_tick_all" else []] * len(same)
            picked = [self.hit_keys.get(s["id"]["key"]) for s, v in zip(ctx.states_list[3], hit_ticks or []) if v]
            items = {"lib_add_sel": [e for e in picked if e],
                     "lib_add_all": [e for e, _ in self.hits[:LIB_MAX_ROWS]],
                     "lib_add": (added or {}).get("items", [])}.get(trig, [])
            if not items:
                return keep, keep, same
            new = add_lines(text, items)
            if trig == "lib_add" and added.get("tick"):  # Find peaks, File…, Folder…: drawn at once
                mem["on"] |= set(items)
                same = [["on"] if self.lib_keys.get(o["id"]["key"]) in items else no_update
                        for o in ctx.outputs_list[2]]
            return new, lib_specs({"lib_ids": new}).index(items[0]) + 1, same

    def peaks_callbacks(self):
        """Read or find peaks: the peak lists found join the entries list (through lib_add)."""
        ds = self.ds

        @self.app.callback(Output("lib_add", "data", allow_duplicate=True), Output("pk_status", "children"),
                           Input("pk_file", "n_clicks"), Input("pk_dir", "n_clicks"), Input("pk_find", "n_clicks"),
                           State("pk_sub", "value"), State("pk_sig", "value"), State("pattern", "value"),
                           prevent_initial_call=True, locked=False)
        def read_peaks(_f, _d, _p, sub, sig, pidx):
            """Read or find peaks: read files (or every *_peaks.txt in a folder) or Find peaks in the pattern shown;
            the files join the entries list ticked (the first becomes the highlighted entry)."""
            trig = ctx.triggered_id
            if trig == "pk_find":
                try:
                    with self.lock:
                        pat = self.pattern_at(pidx)
                    path, n = find_peaks_file(pat, fnum(sig) or 5.0)
                except Exception as e:                  # noqa: BLE001 - shown in the status line
                    return no_update, f"Find peaks failed: {e}"
                return {"items": [os.path.abspath(path)], "tick": True, "t": time.time()}, f"Found {n} peaks: wrote {path}"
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
            return ({"items": files, "tick": True, "t": time.time()},
                    f"Added {len(files)} peak list{'s' if len(files) > 1 else ''}")

    def scoring_callbacks(self):
        """Score entries and Score+add (a ScoreJob thread; a 0.25 s timer shows its progress in the status
        area, with Stop, and puts the result in the list when it is done), Stop, and Clear scores. The
        buttons stay as they are, greyed out while a job runs."""
        app, mem = self.app, self.lib_mem
        hide = {"display": "none"}

        @app.callback(Output("lib_job_tick", "disabled"),
                      Output("lib_score", "disabled", allow_duplicate=True),
                      Output("lib_score_add", "disabled", allow_duplicate=True),
                      Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_score", "n_clicks"), Input("lib_score_add", "n_clicks"),
                      Input("lib_more", "n_clicks"), State("lib_query", "value"), State("lib_ids", "value"), State("lib_dir", "value"),
                      State("pattern", "value"), State("pk_sig", "value"), State("lib_best", "value"),
                      State("lib_rounds", "value"), State("lib_no_org", "value"), State("lib_quick", "value"),
                      State({"type": "lib_hit", "key": ALL}, "value"), prevent_initial_call=True)
        def lib_score_start(_s, _a, _m, q, text, ldir, pidx, sig, best, rounds, no_org, quick, hit_ticks):
            """Score entries: the listed entries. Score+add: Find peaks with the threshold given,
            then the ticked matches (none ticked: every match of the search) with the listed entries
            (the screen uses the same threshold); the peaks join the list at the top, unticked; of the matches only the
            best `best` look-alike groups are listed (one entry each). More rounds: the last run
            again, on the list as it is plus that run's matches, with the ticked entries as found
            (fixed) and `rounds` rounds after them, quick search or not as that run was. quick: the
            screen's quick mode (the "quick search" tick box)."""
            refuse = lambda msg: (no_update, no_update, no_update, msg)      # noqa: E731
            if self.job and self.job.alive:
                return refuse("Scoring is already running.")
            pat, lib = self.pattern_at(pidx), self.lib_folder(ldir)
            specs, first, note, sig_mult = lib_specs({"lib_ids": text}), [], "", None
            keep, nbest, fixed, hits, trig = list(specs), None, [], [], ctx.triggered_id
            nrounds = min(max(int(fnum(rounds) or 3), 1), 20)
            quick = is_on(quick)
            if trig == "lib_more":
                last = self.last_run
                if not last:
                    return refuse("More rounds: score first (Score+add or Score entries).")
                fixed = [s for s in specs if s in mem["on"] and not is_tick_file(s)]
                if not fixed:
                    return refuse("More rounds: tick the phases found so far (they are explained first).")
                trig, hits, nbest, sig_mult = last["button"], last["hits"], last["best"], last["sig_mult"]
                quick = last.get("quick", False)
                first = [s for s in specs if is_peak_spec(s)]          # the peak list stays on top
                note = f" {len(fixed)} ticked kept, {nrounds} more round{'s' if nrounds > 1 else ''}."
                specs = lib_specs({"lib_ids": add_lines(text, hits)})
                trig = "lib_score_add" if trig == "add" else "lib_score"
            elif trig == "lib_score_add":
                if not (q or "").strip():
                    return refuse("Score+add: set a chemistry (e.g. Zr-Mo-O, or Al-O; Zn-O) in step 2 first.")
                picked = {self.hit_keys.get(s["id"]["key"]) for s, v in zip(ctx.states_list[-1], hit_ticks or []) if v}
                if picked:                              # the ticked matches only
                    hits = [h for h in self.hits if h[0] in picked]
                else:
                    try:
                        hits = search_library(lib, q, limit=None)
                    except Exception as e:              # noqa: BLE001 - no library
                        return refuse(f"Score+add: no library: {e}")
                if not hits:
                    return refuse(f"Score+add: no matches for '{q.strip()}'")
                if is_on(no_org) and not picked:        # ticked by hand: scored as ticked
                    org = organic_ids(lib)
                    n0, hits = len(hits), [h for h in hits if h[0] not in org]
                    if n0 > len(hits):
                        note += f" {n0 - len(hits)} organic entr{'y' if n0 - len(hits) == 1 else 'ies'} left out."
                    if not hits:
                        return refuse(f"Score+add: every match for '{q.strip()}' is organic "
                                      "(untick 'exclude organics' to score them)")
                nbest = max(1, int(fnum(best) or 50))
                sig_mult = fnum(sig) or 5.0
                try:
                    path, n = find_peaks_file(pat, sig_mult)
                    first, note = [os.path.abspath(path)], f" Found {n} peaks ({sig_mult:g} σ)." + note
                except Exception as e:                  # noqa: BLE001 - scoring goes on without the list
                    note = f" (Find peaks failed: {e})" + note
                hits = [eid for eid, _ in hits]
                specs = lib_specs({"lib_ids": add_lines(text, first + hits)})
            button = "add" if trig == "lib_score_add" else "score"
            self.job = ScoreJob(pat, lib, specs, sig_mult, first, note, button=button,
                                best=nbest, keep=keep + first, rounds=nrounds, fixed=fixed, quick=quick,
                                again=dict(button=button, hits=hits, best=nbest, sig_mult=sig_mult,
                                           quick=quick)).start()
            return False, True, True, ""

        @app.callback(Output("lib_ids", "value", allow_duplicate=True),
                      Output("lib_pos", "value", allow_duplicate=True),
                      Output("lib_scored", "data"), Output("pk_status", "children", allow_duplicate=True),
                      Output({"type": "lib_tick", "key": ALL}, "value", allow_duplicate=True),
                      Output("lib_score_extras", "style"),
                      Output("lib_job_tick", "disabled", allow_duplicate=True),
                      Output("lib_score", "disabled", allow_duplicate=True),
                      Output("lib_score_add", "disabled", allow_duplicate=True),
                      Output("job_box", "style"), Output("job_label", "children"), Output("job_prog", "value"),
                      Output("lib_rows", "children", allow_duplicate=True),
                      Input("lib_job_tick", "n_intervals"), State("lib_query", "value"), State("lib_dir", "value"),
                      prevent_initial_call=True)
        def lib_score_tick(_n, q, ldir):
            """While the job runs: its progress (stage: done/total and seconds, and a bar) in the
            status area, with Stop. When it is done: the list reordered best first, the picks
            ticked (the tick boxes are set here too, so the redraw that the reorder triggers sees
            them), the scores shown, and the new rows sent at once (lib_rows then skips building
            them again: rows_sent), so they do not wait behind the redraw."""
            job, keep = self.job, [no_update] * len(ctx.outputs_list[4])
            idle = (True, False, not (q or "").strip(), hide, "", 0)
            if job is None:
                return (no_update,) * 4 + (keep, no_update) + idle + (no_update,)
            if job.alive:
                lab = (f"{'Score+add' if job.button == 'add' else 'Score entries'}: {job.label or 'starting'} "
                       f"({job.elapsed})" + (", ending after this round" if job.stopping else ""))
                return ((no_update,) * 4 + (keep, no_update, False, True, True)
                        + ({}, lab, round(100 * job.frac), no_update))
            self.job = None
            if job.error:
                return (no_update,) * 3 + (job.error, keep, no_update) + idle + (no_update,)
            _, ticked, info, note, alts = job.result
            self.lib_scores, self.lib_alts, self.last_run = info, set(alts), job.again
            if job.stopping:
                note += f"; stopped after round {job.rounds_done}"
            mem["on"] = set(ticked)
            rows = [self.lib_keys.get(o["id"]["key"]) for o in ctx.outputs_list[4]]
            order = job.order()
            text = "\n".join(order)
            # highlight the best match (the highlighted entry is drawn even unticked): the peak list on
            # top stays unticked and so is not drawn
            pos = next((i + 1 for i, sp in enumerate(order) if not is_peak_spec(sp)), 0)
            new_rows = self.library_rows(text, ldir, pos)
            self.rows_sent = (text, ldir)
            return ((text, pos, time.time(),
                     f"{note} ({job.elapsed}). Hover a score for its details.{job.note}",
                     [["on"] if sp in mem["on"] else [] for sp in rows], {"display": "contents"})
                    + idle + (new_rows,))

        @app.callback(Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_stop", "n_clicks"), prevent_initial_call=True)
        def lib_score_stop(_s):
            if self.job:
                self.job.stop()
                return "Stopping…"
            return no_update

        @app.callback(Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_stop_round", "n_clicks"), prevent_initial_call=True)
        def lib_score_stop_round(_s):
            if self.job and self.job.alive:
                self.job.stop_round()
                return "Ending after this round (the picks so far are kept)…"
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
        return _section([
            _row("Instrument", _dropdown("rr_inst", inst if inst in [n for n, _ in names] else None,
                                         [{"label": n, "value": n} for n, _ in names])),
            _row("Slits", _radio("rr_slits", [("fixed", "fixed"), ("variable", "variable")], slits)),
            _row("Data file", _text("rr_data", "", placeholder="the pattern's own file")),
            _bar(_btn("Write Rietveld job", "rr_write", primary=True)),
            _tip("rr_write", "a job for /topasaid-build: Rietveld refinement (quantitative rules) of the pattern "
                 "shown with the ticked library entries; written as <data stem>_rietveld_job.json next to the "
                 "opened file"),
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
