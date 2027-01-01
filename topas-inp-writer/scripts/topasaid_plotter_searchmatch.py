"""RietApp's search-match part (a mixin of topasaid_plotter.RietApp): the Search match
panel (library search and its matches list, the entries list, Score+add / Score entries), Peak search
(read or find peak lists), Entry to pattern (the ticked entries as calculated patterns, entries_to_powder.py) and Rietveld set up (a /topasaid-build job for the ticked entries).

Uses RietApp's state: self.lib_mem (ticks and scale factors), self.lib_keys, self.hits_all,
self.hits and self.hit_keys (the search's matches), self.lib_scores, self.lib_alts, self.job (the running
ScoreJob), self.ds, self.app.
"""

import copy
import json
import os
import threading
import time

import dash_bootstrap_components as dbc
from dash import ALL, ClientsideFunction, ctx, dcc, html, Input, no_update, Output, set_props, State
from dash.exceptions import PreventUpdate

from peak_search import peaks_path
from read_riet import fnum
from topasaid_plotter_figure import DEFAULTS, is_on
from pxrd_compressed import COMPRESSED_DB
from plot_library import (CHEMISTRY_HELP, default_lib_dir, find_peaks_file, is_peak_spec, is_tick_file, lib_current, LIB_DB, lib_file,
                          LIB_ENV, lib_pos_of, lib_specs, organic_ids, peak_files, PEAKS_SUFFIX, search_library,
                          set_default_lib_dir, warm_library, without)
from plot_search_match import (data_file_of, instruments, JobRefused, lib_cifs, ScoreJob, scorer_dir,
                               search_match_instrument, write_rietveld_job)
from topasaid_plotter_data import extend_models, file_kind, model_entries
from topasaid_plotter_ui import (_arrow, _bar, _btn, _check, _dim, _dropdown, _fold, _note, _num, _radio, _row,
                                 _row_style, _section, _sub, _tick, _text, _tip, add_lines, ask_open_paths, GREY,
                                 HITS_HINT, LIB_MAX_ROWS, list_row, LIST_BOX, PEAK_TYPES, RESCAN_SETTLE_S, short_key, TIP_DELAY,
                                 TIP_TRIGGER)


HIT_BOX = dict(LIST_BOX, maxHeight="140px")         # the matches list: about 6 rows, then it scrolls


def _nmax(v):
    """The n ≤ box: a whole number of elements, or None (blank or not a number)."""
    v = fnum(v)
    return int(v) if v is not None and v >= 1 else None


def tube_picked(kb, wl):
    """The Remove ticks (Find Peaks) as names in peak_search.TUBE_LINES."""
    return [name for name, v in (("Cu Kb", kb), ("W La", wl)) if is_on(v)]


QUICK_MIN = 5000        # a Score scoring more library entries than this uses the screen's quick mode
                        # (26 Dec 2026, wide-cell pass off: the same picks at 2k-80k entries; equal
                        # time at ~5k, quick 1.3-1.9x faster at 20k, 2.5-4x at 80k)


class SearchMatch:
    """The Search match, Peak search and Rietveld set up parts of RietApp (state: the module's docstring)."""
    def library_section(self):
        """The Search match panel: library, chemistry, matches, entries list, display options and Entry to
        pattern."""
        st = self.st
        scorer = {} if scorer_dir() else {"display": "none"}      # no topas-search-match: no scoring
        return _section([
            _fold("sm_search", "Search match", children=[
            _note("Four steps, in turn: pick the library, search it, add or score the matches, then look "
                  "through and select the entries."),
            _sub("Library", 1),
            # lib_dir (not shown) holds the library picked, blank for the default; lib_dir_text says which is in use
            html.Div(_text("lib_dir", st.get("lib_dir") or "", placeholder=default_lib_dir() or "$" + LIB_ENV),
                     style={"display": "none"}),
            html.Div(id="lib_dir_text", className="rp-path"),
            _tip("lib_dir_text", "The library file in use: the full library (" + LIB_DB + ") or a compressed one ("
                 + COMPRESSED_DB + ": small and fast, fewer lines an entry, close duplicates folded). Its CIFs "
                 "(cif.zip, for Rietveld set up) are looked for beside it.\n"
                 "At the start: the library saved with Set as default, else $" + LIB_ENV +
                 ", else ~/topasaid/pxrd_library."),
            _bar(_btn("Select database", "lib_db_browse"), _btn("Set as default", "lib_db_default")),
            _tip("lib_db_browse", "Pick the library file, full (" + LIB_DB + ") or compressed (" + COMPRESSED_DB
                 + "). The one in use is shown above."),
            _tip("lib_db_default", "Remember this library file for every plot (in "
                 "~/.topas_rplot_defaults.json). It is used until another is selected."),
            _sub("Set search chemistry", 2),
            _bar(dbc.Input(id="lib_query", debounce=0.5, placeholder="e.g. Al2O3, Zn O, Ba-[TM]-O !Co",
                           size="sm", style={"flex": "1 1 auto", "minWidth": "0"}),
                 _num("lib_nmax", None, 1, "96px", before="n ≤", min=1, max=20),
                 cls="rp-nowrap"),
            dbc.Tooltip(html.Div(CHEMISTRY_HELP, style={"whiteSpace": "pre-line", "textAlign": "left"}),
                        target="lib_query", placement="right", delay=TIP_DELAY, trigger=TIP_TRIGGER, className="rp-tip"),
            _tip("lib_nmax", "Only entries with at most this many elements (blank: any number). The same as adding "
                             "n<=3 to the search, but applies to every search separated by ;.\n"
                             "E.g. Fe O with 2: the iron oxides only (FeO, Fe2O3, Fe3O4), not FeTiO3."),
            html.Div(_tick("lib_no_org", "exclude organics", True), id="lib_no_org_box"),
            _tip("lib_no_org_box", "Leave organic entries (C and H in the formula, or the library's 'organic' flag "
                                   "where it has one) out of the matches, their count, Add all and Score+add. "
                                   "Untick to list and score them too.\n"
                                   "Score entries always scores the existing entries list as it is."),
            # the matches: what the search is doing or found, then a ticked list (Add selected)
            html.Div(HITS_HINT, id="lib_hits_note", className="rp-note"),
            html.Div(id="lib_match_rows", style=HIT_BOX),
            _sub("Add or score the chemistry matches", 3),
            html.Div(className="rp-grid2", children=[
                _btn("Add selected", "lib_add_sel", disabled=True), _btn("Add all", "lib_add_all", disabled=True),
                _btn("Score+add", "lib_score_add", primary=True, style=scorer),
                _btn("More rounds", "lib_more", style=scorer)]),
            _tip("lib_add_sel", "Add just the ticked matches to the entries list."),
            _tip("lib_add_all", "Add every match listed to the entries list."),
            dcc.ConfirmDialog(id="lib_add_ask"),
            _tip("lib_score_add", "Find the peaks in the pattern shown (threshold under Peak search), score the "
                                  "ticked matches and add the best to the entries list. "
                                  "With none ticked, every match of the search is scored, including those past the "
                                  "200 listed; with no chemistry set, the whole library is (as *), which can take a"
                                  " minute or more.\n"
                                  "The entries that explain the pattern are ticked. Look-alikes are grouped: one "
                                  "entry per group is added (hover over its score for the others), and List best "
                                  "sets how many groups are added.\n"
                                  "Takes about 1-2 s per 1000 matches (Python only, no TOPAS). Progress and Stop "
                                  "are in the status area, bottom left."),
            _tip("lib_more", "After a scoring run, carry on from it instead of starting again. The ticked entries "
                             "count as found, and their peaks are explained first, in list order: untick a doubtful"
                             " pick, or tick a phase you know is there.\n"
                             "The specified number of rounds of searching are performed against the same chemistry "
                             "matches. They are numbered on from the rounds done; a new Score+add or Score "
                             "entries, or Clear entries, starts again at round 1."),
            _bar(_num("lib_best", 50, 10, "126px", before="List best"), _num("lib_rounds", 3, 1, "110px", before="Rounds"),
                 cls="rp-nowrap", style=scorer),
            _tip("lib_best", "How many look-alike groups (distinct structures) are kept."),
            _tip("lib_rounds", "Rounds of scoring for Score+add and Score entries (and the extra rounds of More "
                               "rounds). Each round selects the entry that best explains the peaks still "
                               "unexplained. More rounds can find weaker phases, but can also pick chance matches."),
            html.Div(_tick("lib_use_off", "apply the best phase's offset to the data", self.use_off), id="lib_use_off_box",
                     style=scorer),
            _tip("lib_use_off_box", "Ticked: the data are shifted by the sample displacement scoring found for the first "
                 "phase picked, so that the peaks move onto its lines. Unticked: the data are put back. Tick or "
                 "untick it before or after scoring.\n"
                 "The value is given in the status line and goes in Manipulate pattern's Amount box; changing it "
                 "there unticks this.\n"
                 "Scoring already considers this offset (with this ticked or not). The best phase can be wrong, "
                 "and its cell slightly different: check it before relying on the displacement."),
            _sub("View/select entries", 4),
            _bar(_arrow("lib_prev", "◀", "Previous entry (Shift+←; ← alone when one model with one pattern is "
                                         "open). The highlighted entry is drawn part-way up the plot. Tick an entry"
                                         " to keep it drawn; the box beside it scales it (1 = automatic)."),
                 _num("lib_pos", lib_pos_of(st), 1, "52px"),
                 _arrow("lib_next", "▶", "Next entry (Shift+→; → alone when one model with one pattern is open). "
                                         "Tick an entry to keep it drawn; the box beside it scales it (1 = "
                                         "automatic). The highlighted entry is drawn part-way up the plot."),
                 _btn("Tick all", "lib_tick_all"), _btn("Untick all", "lib_untick_all")),
            # two equal columns; the scoring's extras join the grid once there are scores
            html.Div(className="rp-grid2", children=[
                _btn("Delete unticked", "lib_keep"), _btn("Clear entries", "lib_clear"),
                _btn("Invert selection", "lib_invert"), _btn("Auto colours", "lib_colour_auto"),
                _btn("Score entries", "lib_score", style=scorer),
                html.Div(id="lib_score_extras", style={"display": "none"}, children=[
                    _btn("Clear scores", "lib_unscore"), _btn("Delete look-alikes", "lib_dedupe")])]),
            _tip("lib_invert", "Swap the selection: the selected entries become unselected and the others "
                 "selected. Shortcut: Ctrl+I (Cmd+I on a Mac) with the mouse over the list.\n"
                 "e.g. select the few to keep, invert, then untick or delete the rest."),
            _tip("lib_clear", "Remove the library entries and stick files from the list; the peak lists stay."),
            _tip("lib_keep", "Remove the unticked entries from this list."),
            _tip("lib_colour_auto", "Put every entry back on the default colour sequence. (To pick a colour, "
                 "click a row's colour box.)"),
            _tip("lib_score", "Score just the entries in this list against the pattern shown: the list is reordered"
                              " best first, the entries that explain the pattern are ticked, and each entry's score"
                              " is shown (– = no match). Stick files and peak lists are not scored.\n"
                              "Takes about 1-2 s per 1000 entries (Python only, no TOPAS). Progress and Stop are in"
                              " the status area."),
            _tip("lib_unscore", "Remove the scores from the list; the order and ticks stay."),
            _tip("lib_dedupe", "Keep the best entry of each group of look-alikes (same structure, same lines; shown"
                               " as 'alternative' when you hover over a score). Ticked entries are always kept."),
            html.Div(id="lib_rows", style=LIST_BOX)]),
            *self.semiquant_fold(),                      # semi-quant
            _fold("sm_display", "Entry display options", children=[
            _dim("lib_show", html.Div(_tick("lib_show", "show the entries", st.get("lib_show", True)),
                                      id="lib_show_box")),
            _tip("lib_show_box", "Draw the library entries, stick files and peak lists on the plot. Untick to hide "
                                 "them all without changing the list."),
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
                                            st.get("lib_dash") or DEFAULTS["lib_dash"])))]),
            html.Div(style=scorer, children=_fold("sm_powder", "Entry to pattern", children=[   # the peak shape is topas-search-match's
                _bar(_num("ep_size", 9999, "any", "142px", before="size L", unit="nm", min=0.3),
                     _num("ep_strain", 0.0001, "any", "126px", before="strain G", min=0), cls="rp-nowrap"),
                _bar(_num("ep_xmin", None, "any", "134px", before="x min", unit="°", min=0, max=180, placeholder="auto"),
                     _num("ep_xmax", None, "any", "134px", before="x max", unit="°", min=0, max=180, placeholder="auto"),
                     cls="rp-nowrap"),
                _bar(_btn("Entries to pattern", "ep_make")),
                _tip("ep_size", "Lorentzian size broadening: TOPAS CS_L, in nm. 9999 = none."),
                _tip("ep_strain", "Gaussian strain broadening: TOPAS Strain_G, FWHM = value × tanθ in °2θ. 0.0001 = none."),
                _tip("ep_xmin", "Where the pattern starts, in °2θ. Blank: at the entry's first known line (files: 1° before "
                     "it). Set it lower for broad peaks to come down to the background."),
                _tip("ep_xmax", "Where the pattern ends, in °2θ. Blank: at the entry's last known line (files: 1° after it). "
                     "Set it higher for broad peaks. Lines past a library entry's own range are not known, so not drawn."),
                _tip("ep_make", "Calculate a powder pattern for each ticked entry and add it to the pattern list.\n"
                     "Uses the library's intensities, the Instrument under Rietveld set up and the search-match "
                     "peak shape. Points as the pattern shown, from x min to x max; highest point 10000, "
                     "no background or noise.\n"
                     "Peak lists: one peak at each listed position and relative height, no Kα2 added.\n"
                     "Files go in entries_to_powder beside the open file.")])),
        ])

    def peaks_section(self):
        """The Peak search and labels panel: finding and reading peaks, and the labels (labels_group)."""
        st = self.st
        return _section([
            _fold("pk_search", "Find Peaks", [
                _bar(_btn("Find peaks", "pk_find", primary=True), _num("pk_sig", 5.0, 0.5, "124px", before="threshold",
                                                                       unit="σ")),
                _tip("pk_find", "Find the peaks in the pattern shown and write them to <stem>" + PEAKS_SUFFIX
                     + " next to it."),
                _bar(html.Span("Remove:"), _tick("pk_kb", "Cu Kβ", False), _tick("pk_wl", "W Lα", False), id="pk_remove"),
                _tip("pk_remove", "Leave out weak peaks that are Cu Kβ or W Lα lines of strong Cu Kα peaks (at the "
                     "right angle, up to 10% of the Kα peak, in line with the other strong peaks). They are drawn in "
                     "another colour, with a label, and are not in the peak list.\n"
                     "Changing a tick finds the peaks again."),
                html.Div(className="rp-grid2", children=[
                    _btn("Read file…", "pk_file"), _btn("Read folder…", "pk_dir"),
                    _btn("Clear peaks", "lib_clear_peaks"), _btn("Peaks to labels", "pk_to_labels")]),
                _check("pk_sub", "Read folder: include subfolders", True),
                _tip("pk_to_labels", "Add the peaks of the ticked peak lists to the Labels list below, where you can "
                     "delete, move or add some. Labels already there stay."),
                _tip("lib_clear_peaks", "Remove the peak lists from the entries list (under Search match). Their "
                     "files are kept."),
                _tip("pk_file", "Read one or more peak list files."),
                _tip("pk_dir", "Read every *" + PEAKS_SUFFIX + " file in a folder."),
                html.Div(_tick("pk_labels", "label peak positions", st.get("pk_labels", True)), id="pk_labels_box"),
                _tip("pk_labels_box", "Write each peak's position (in the x axis units) at the top of its stick, in the"
                                      " peak list's colour. Labels that would overlap a stronger peak's are left out; "
                                      "hover over a stick to see its position. Single view, with peaks drawn as sticks."),
                _note("Peak lists join the entries list under Search match, ticked: tick or untick them there "
                      "to show or hide them."),
            ]),
            self.labels_group(),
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
        if not pats:
            return None
        i = min(pidx or 0, len(pats) - 1)
        if self.manip or hasattr(pats[i], "_raw"):      # Manipulate's shift
            self.mn_apply(pats[i], self.pattern_key(i))
        return pats[i]

    def lib_folder(self, ldir):
        """The library (a file, full or compressed, or a folder): the one typed in the Search match panel, else
        the one the plotter was opened with."""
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
                                 extra=score + self.sq_row(sp), row_id=True, title=sp,     # (sq_row: semi-quant)
                                 fac_title="Height factor on the entry's own scale (1 = as found)."))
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
                      Input("lib_nmax", "value"),
                      State("lib_dir", "value"), State({"type": "lib_hit", "key": ALL}, "value"), locked=False)
        def lib_search_cb(q, *a):
            """lib_search, with the library loaded first, before the app's lock is taken: a search typed
            while it is still loading then does not freeze the rest of the page."""
            if (q or "").strip():
                warm_library(self.lib_folder(a[3]))
            with self.lock:
                return lib_search(q, *a)

        def lib_search(q, text, no_org, nmax, ldir, ticks):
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
                    self.hits_all = search_library(lib, q, limit=None,   # all: counted once
                                                   max_elements=_nmax(nmax))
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
            """Select database: the system's open dialog for a library file (full or compressed)."""
            cur = self.lib_folder(ldir)
            cur = os.path.dirname(cur) if cur and os.path.isfile(cur) else cur
            start = cur if cur and os.path.isdir(cur) else self.open_home()
            try:
                got = ask_open_paths(start, title="Library database (" + LIB_DB + " or a compressed library)",
                                     filetypes=[("PXRD libraries", "*.sqlite"), ("All files", "*.*")])
            except Exception as e:                      # noqa: BLE001 - no Tk on this machine
                set_props("pk_status", {"children": f"No file dialog here ({e}): start the plotter with --lib-dir FILE"})
                return no_update
            if not got:
                return no_update
            return os.path.abspath(got[0])

        @app.callback(Output("lib_dir_text", "children"), Input("lib_dir", "value"), Input("lib_dir", "placeholder"))
        def lib_dir_text(ldir, _default):
            """The library in use, its whole path (the placeholder changes with the default)."""
            lib = os.path.abspath(self.lib_folder(ldir))
            db = lib_file(lib)[0]
            return os.path.abspath(db) if db else f"{lib} (no library there: Select database)"

        @app.callback(Output("pk_status", "children", allow_duplicate=True), Output("lib_dir", "placeholder"),
                      Input("lib_db_default", "n_clicks"), State("lib_dir", "value"), prevent_initial_call=True)
        def lib_db_default(_n, ldir):
            """Set as default: the library file in use is remembered."""
            given = os.path.abspath(self.lib_folder(ldir))
            db = lib_file(given)[0]
            if db is None:
                return f"Not set: {given} is not a library file (nor a folder holding {LIB_DB} or {COMPRESSED_DB})", no_update
            db = os.path.abspath(db)
            try:
                set_default_lib_dir(db)
            except OSError as e:
                return f"Could not save the default: {e}", no_update
            self.ds.lib_dir = db                     # a blank box now means this library
            return f"Default library: {db}", db

        @app.callback(Output("lib_add_sel", "disabled"), Output("lib_add_all", "disabled"),
                      Output("lib_score_add", "disabled", allow_duplicate=True),
                      Input("lib_query", "value"), prevent_initial_call="initial_duplicate")
        def lib_search_buttons(q):
            """Add selected and Add all are greyed out until there is a search; Score+add works without
            one (no chemistry: the whole library, as '*')."""
            off = not (q or "").strip()
            busy = self.job is not None and self.job.alive
            return off, off, busy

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
                      Input("lib_add_sel", "n_clicks"), Input("lib_add_all", "n_clicks"),
                      Input("lib_add_ask", "submit_n_clicks"), Input("lib_add", "data"),
                      Input("lib_clear", "n_clicks"), Input("lib_prev", "n_clicks"), Input("lib_next", "n_clicks"),
                      Input("lib_tick_all", "n_clicks"), Input("lib_untick_all", "n_clicks"),
                      Input("lib_keep", "n_clicks"), Input("lib_clear_peaks", "n_clicks"),
                      Input("lib_dedupe", "n_clicks"), Input("row_delete", "data"), Input("model_clear", "n_clicks"),
                      State("lib_ids", "value"), State("lib_pos", "value"),
                      State({"type": "lib_tick", "key": ALL}, "value"),
                      State({"type": "lib_hit", "key": ALL}, "value"), prevent_initial_call=True)
        def lib_edit(_s, _a, _ask, added, _c, _p, _n, _ta, _ua, _k, _cp, _dd, rdel, _mc, text, pos, ticks, hit_ticks):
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
                if self.last_run:
                    self.last_run["rounds"] = 0         # More rounds counts from 1 again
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
            if trig == "lib_add_all" and len(self.hits) > LIB_MAX_ROWS:      # OK comes back as lib_add_ask
                set_props("lib_add_ask", {"displayed": True, "message":
                          f"The search found {len(self.hits):,} entries. Add all adds only the first "
                          f"{LIB_MAX_ROWS}, unticked, and the page may be busy for a while.\n\n"
                          f"Add the first {LIB_MAX_ROWS}? (Or Cancel, and narrow the search or tick the ones you "
                          "want and press Add selected.)"})
                return keep, keep, same
            picked = [self.hit_keys.get(s["id"]["key"]) for s, v in zip(ctx.states_list[3], hit_ticks or []) if v]
            items = {"lib_add_sel": [e for e in picked if e],
                     "lib_add_all": [e for e, _ in self.hits],
                     "lib_add_ask": [e for e, _ in self.hits[:LIB_MAX_ROWS]],
                     "lib_add": (added or {}).get("items", [])}.get(trig, [])
            if not items:
                return keep, keep, same
            new = add_lines(text, items)
            if trig == "lib_add" and added.get("tick"):  # Find peaks, Read file…, Read folder…: drawn at once
                mem["on"] |= set(items)
                same = [["on"] if self.lib_keys.get(o["id"]["key"]) in items else no_update
                        for o in ctx.outputs_list[2]]
            return new, lib_specs({"lib_ids": new}).index(items[0]) + 1, same

    def peaks_callbacks(self):
        """Read or find peaks: the peak lists found join the entries list (through lib_add)."""
        ds = self.ds

        @self.app.callback(Output("lib_add", "data", allow_duplicate=True), Output("pk_status", "children"),
                           Input("pk_file", "n_clicks"), Input("pk_dir", "n_clicks"), Input("pk_find", "n_clicks"),
                           Input("pk_kb", "value"), Input("pk_wl", "value"),
                           State("pk_sub", "value"), State("pk_sig", "value"), State("pattern", "value"), State("lib_ids", "value"),
                           prevent_initial_call=True, locked=False)
        def read_peaks(_f, _d, _p, kb, wl, sub, sig, pidx, text):
            """Read or find peaks: read files (or every *_peaks.txt in a folder) or Find peaks in the pattern shown;
            the files join the entries list ticked (the first becomes the highlighted entry). A Remove tick
            changed: Find peaks again, if the list shows peaks it found in this pattern."""
            trig = ctx.triggered_id
            if trig in ("pk_find", "pk_kb", "pk_wl"):
                try:
                    with self.lock:
                        pat = self.pattern_at(pidx)
                    if trig != "pk_find":
                        mine = pat is not None and pat.file and peaks_path(pat.file)
                        if not mine or mine not in self.pk_found or mine not in lib_specs({"lib_ids": text}):
                            return no_update, no_update
                    path, n, left = find_peaks_file(pat, fnum(sig) or 5.0, tube_picked(kb, wl))
                    self.pk_found.add(path)
                except Exception as e:                  # noqa: BLE001 - shown in the status line
                    return no_update, f"Find peaks failed: {e}"
                return {"items": [os.path.abspath(path)], "tick": True, "t": time.time()}, f"Found {n} peaks{left}: wrote {path}"
            try:
                got = ask_open_paths(ds.home, folder=trig == "pk_dir", filetypes=PEAK_TYPES,
                                     title=("Read every *" + PEAKS_SUFFIX + " file in a folder" if trig == "pk_dir"
                                            else "Read peak lists"))
            except Exception as e:                      # noqa: BLE001 - no Tk on this machine
                return no_update, f"No file dialog here ({e}); paste a peak list's path in the box under Open…"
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

    def powder_callbacks(self):
        """Entry to pattern: the ticked entries as calculated .xy patterns, added to the Model list."""
        @self.app.callback(Output("reload_req", "data", allow_duplicate=True),
                           Output("open_req", "data", allow_duplicate=True),
                           Output("pk_status", "children", allow_duplicate=True),
                           Input("ep_make", "n_clicks"), State("ep_size", "value"), State("ep_strain", "value"),
                           State("lib_ids", "value"), State("lib_dir", "value"), State("pattern", "value"),
                           State("rr_inst", "value"), State("rr_slits", "value"), State("ep_xmin", "value"),
                           State("ep_xmax", "value"), prevent_initial_call=True,
                           locked=False, running=[(Output("ep_make", "disabled"), True, False)])
        def ep_make(_n, size, strain, text, ldir, pidx, inst_name, slits, xmin, xmax):
            """The calculation runs without the lock. The file shown stays: its points are the next run's."""
            refuse = lambda msg: (no_update, no_update, f"Entries to pattern: {msg}")               # noqa: E731
            size, strain, ds = fnum(size), fnum(strain), self.ds
            xmin, xmax = fnum(xmin), fnum(xmax)
            if not size or size <= 0 or strain is None or strain < 0:
                return refuse("give a size above 0 nm and a strain of 0 or more")
            if any(v is not None and not 0 <= v <= 180 for v in (xmin, xmax)) or (
                    xmin is not None and xmax is not None and xmin >= xmax):
                return refuse("x min must be below x max, both within 0 to 180° 2θ (blank: automatic)")
            with self.lock:
                pat, source, home, lib = self.pattern_at(pidx), ds.source, ds.home, self.lib_folder(ldir)
                phases = [p for p in ds.library({"lib_ids": text, "lib_dir": ldir})
                          if p.spec in self.lib_mem["on"]]
                if source and pat:                      # a peak list: where it is drawn, after Manipulate's shift
                    phases = [p.placed(pat) if p.peaks else p for p in phases]
                x = (pat._raw["x"] if hasattr(pat, "_raw") else pat.x) if source and pat else None
            if not phases:
                return refuse("tick the entries or peak lists first")
            if x is not None and pat.axis == "tof":
                return refuse("the pattern shown must have a 2θ axis")
            lam = getattr(pat, "lam", None)
            try:
                import entries_to_powder as EP          # here: scipy.special only when it is used
                inst = EP.load_instrument(inst_name, slits, lam)
                if source and lam and abs(lam / inst["wavelength"] - 1) > 1e-3:
                    return refuse(f"the pattern shown has wavelength {lam:g} Å, {inst['name']} {inst['wavelength']:g} Å: "
                                  "pick its instrument under Rietveld set up")
                folder = home if os.path.basename(home) == EP.FOLDER else os.path.join(home, EP.FOLDER)
                paths, bad = EP.write_patterns(phases, x, lib, folder, inst, size, strain, lam if source else None,
                                               xmin, xmax)
            except Exception as e:                      # noqa: BLE001 - shown in the status line
                return refuse(str(e))
            left = f"; left out: {'; '.join(bad[:3])}" + (f" and {len(bad) - 3} more" if len(bad) > 3 else "") if bad else ""
            if not paths:
                return refuse("nothing written" + left)
            msg = f"{len(paths)} pattern{'s' if len(paths) > 1 else ''} written to {folder} ({inst['name']}){left}"
            with self.lock:
                if ds.source != source:
                    return no_update, no_update, msg + ". Another file was opened meanwhile: open them from there"
                norm = {os.path.normcase(os.path.abspath(p)) for p in paths}      # made again after a ✕: listed again
                self.picked["gone"] -= norm
                back = {k for k in self.multi["hidden"] if k.rsplit("|", 1)[0] in norm}
                self.multi["hidden"] -= back
                self.multi["off"] -= back
                if not source:                          # nothing open: they are the list
                    return no_update, {"paths": paths, "t": time.time()}, msg
                models = self.models_now()[0]           # a plain pattern on its own has no list yet
                have = {os.path.normcase(m["path"]) for m in models}
                if ds.model_file and os.path.normcase(os.path.abspath(ds.model_file)) not in have:
                    models = model_entries([ds.model_file]) + models
                    have |= {os.path.normcase(m["path"]) for m in models}
                self.picked["models"] = extend_models(models, [p for p in paths if os.path.normcase(os.path.abspath(p)) not in have])
            return time.time(), no_update, msg

    def scoring_callbacks(self):
        """Score entries and Score+add (a ScoreJob thread; a 0.25 s timer shows its progress in the status
        area, with Stop, and puts the result in the list when it is done), Stop, and Clear scores. The
        buttons stay as they are, greyed out while a job runs."""
        app, mem = self.app, self.lib_mem
        hide = {"display": "none"}

        app.clientside_callback(ClientsideFunction("tplot", "score_box"),
                                Output("job_box", "style", allow_duplicate=True),
                                Output("job_label", "children", allow_duplicate=True),
                                Output("job_prog", "value", allow_duplicate=True),
                                Input("lib_score", "n_clicks"), Input("lib_score_add", "n_clicks"),
                                Input("lib_more", "n_clicks"), prevent_initial_call=True)

        @app.callback(Output("lib_job_tick", "disabled"),
                      Output("lib_score", "disabled", allow_duplicate=True),
                      Output("lib_score_add", "disabled", allow_duplicate=True),
                      Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_score", "n_clicks"), Input("lib_score_add", "n_clicks"),
                      Input("lib_more", "n_clicks"), State("lib_query", "value"), State("lib_ids", "value"), State("lib_dir", "value"),
                      State("pattern", "value"), State("pk_sig", "value"), State("lib_best", "value"),
                      State("lib_rounds", "value"), State("lib_no_org", "value"),
                      State({"type": "lib_hit", "key": ALL}, "value"), State("rr_inst", "value"),
                      State("rr_slits", "value"), State("lib_nmax", "value"),
                      State("pk_kb", "value"), State("pk_wl", "value"),
                      prevent_initial_call=True, locked=False)
        def lib_score_start(_s, _a, _m, q, text, ldir, pidx, sig, best, rounds, no_org, hit_ticks,
                            inst, slits, nmax, kb, wl):
            """Score entries: the listed entries. Score+add: Find peaks with the threshold given,
            then the ticked matches (none ticked: every match of the search) with the listed entries
            (the screen uses the same threshold); the peaks join the list at the top, unticked; of the matches only the
            best `best` look-alike groups are listed (one entry each). More rounds: the last run
            again, on the list as it is plus that run's matches, with the ticked entries as found
            (fixed) and `rounds` rounds after them, quick search or not as that run was. The screen's
            quick mode is used when more than QUICK_MIN library entries are scored. inst, slits: the instrument and slits
            chosen under Rietveld set up (the pattern's instrument; the search-match default until
            changed), used by the screen too.
            Runs without the lock, and the slow part (the library search, Find peaks) is in the job's
            thread (prepare): the job box, with Stop, is there as soon as the button is pressed."""
            # refused: one tick of the timer, which hides the box the page has shown (score_box)
            refuse = lambda msg: (False, no_update, no_update, msg)          # noqa: E731
            if self.job and self.job.alive:
                return refuse("Scoring is already running.")
            if self.nmf and self.nmf.job is not None and self.nmf.job.is_alive():       # (they share the job box)
                return refuse(f"Wait for the {self.nmf.job.what} run to finish.")
            pat, lib = self.pattern_at(pidx), self.lib_folder(ldir)
            pat = copy.copy(pat)                        # as shifted now, whatever is done to it meanwhile
            specs, first, note, sig_mult = lib_specs({"lib_ids": text}), [], "", None
            keep, nbest, fixed, hits, trig = list(specs), None, [], [], ctx.triggered_id
            nrounds, before = min(max(int(fnum(rounds) or 3), 1), 20), 0
            remove = tube_picked(kb, wl)                # of the peak list; the scoring finds such lines itself
            quick = None                                # set below: by run size, or as the last run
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
                before = last.get("rounds", 0)          # the numbers go on from there
                note = (f" {len(fixed)} ticked kept, round{'s' if nrounds > 1 else ''} {before + 1}"
                        + (f" to {before + nrounds}." if nrounds > 1 else "."))
                specs = lib_specs({"lib_ids": add_lines(text, hits)})
                trig = "lib_score_add" if trig == "add" else "lib_score"
            elif trig == "lib_score_add":
                q = (q or "").strip() or "*"            # no chemistry: the whole library
                hit_states = next((s for s in ctx.states_list if isinstance(s, list)), [])   # the lib_hit ALL state
                picked = {self.hit_keys.get(s["id"]["key"]) for s, v in zip(hit_states, hit_ticks or []) if v}
                hits = [h for h in self.hits if h[0] in picked]      # the ticked matches only
                if picked and not hits:
                    return refuse("Score+add: the ticked matches are no longer listed; search again.")
                nbest = max(1, int(fnum(best) or 50))
                sig_mult = fnum(sig) or 5.0
            button = "add" if trig == "lib_score_add" else "score"
            is_quick = lambda sp: sum(1 for s in sp if not is_peak_spec(s) and not is_tick_file(s)) > QUICK_MIN  # noqa: E731
            if quick is None:
                quick = is_quick(specs)

            def prepare(job, hits=hits):
                """Score+add: the matches to score (searched here when none is ticked) and the peaks."""
                note, first = "", []
                if not hits:
                    job.stage("searching the library")
                    try:
                        hits = search_library(lib, q, limit=None, max_elements=_nmax(nmax))
                    except Exception as e:              # noqa: BLE001 - no library
                        raise JobRefused(f"Score+add: no library: {e}") from e
                    if not hits:
                        raise JobRefused(f"Score+add: no matches for '{q.strip()}'")
                    if is_on(no_org):                   # (ticked by hand: scored as ticked)
                        org = organic_ids(lib)
                        n0, hits = len(hits), [h for h in hits if h[0] not in org]
                        if n0 > len(hits):
                            note += f" {n0 - len(hits)} organic entr{'y' if n0 - len(hits) == 1 else 'ies'} left out."
                        if not hits:
                            raise JobRefused(f"Score+add: every match for '{q.strip()}' is organic "
                                             "(untick 'exclude organics' to score them)")
                job.stage("finding peaks")
                try:
                    path, n, left = find_peaks_file(pat, sig_mult, remove)
                    first, note = [os.path.abspath(path)], f" Found {n} peaks ({sig_mult:g} σ){left}." + note
                    self.pk_found.add(path)
                except Exception as e:                  # noqa: BLE001 - scoring goes on without the list
                    note = f" (Find peaks failed: {e})" + note
                ids = [eid for eid, _ in hits]
                job.specs = lib_specs({"lib_ids": add_lines(text, first + ids)})
                job.first, job.keep, job.note = first, keep + first, note
                job.quick = is_quick(job.specs)
                job.again.update(hits=ids, quick=job.quick)
            self.job = ScoreJob(pat, lib, specs, sig_mult, first, note, button=button,
                                best=nbest, keep=keep + first, rounds=nrounds, fixed=fixed, quick=quick,
                                instrument=inst or None, slits=slits or None, before=before,
                                prepare=prepare if trig == "lib_score_add" and ctx.triggered_id != "lib_more" else None,
                                again=dict(button=button, hits=hits, best=nbest, sig_mult=sig_mult,
                                           quick=quick))
            at = self.mp_current(pidx)
            self.job.at = (at, self.mn_sig(at))         # what was scored: the pattern and its shift
            self.job.mn_was = self.mn_get(at)
            self.job.start()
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
                      Input("lib_job_tick", "n_intervals"), State("lib_dir", "value"),
                      prevent_initial_call=True, locked=False)
        def lib_score_tick(_n, ldir):
            """While the job runs: its progress (stage: done/total and seconds, and a bar) in the
            status area, with Stop. When it is done: the list reordered best first, the picks
            ticked (the tick boxes are set here too, so the redraw that the reorder triggers sees
            them), the scores shown, and the new rows sent at once (lib_rows then skips building
            them again: rows_sent), so they do not wait behind the redraw. The progress is sent
            without the lock (a redraw going on does not hold it up); only the result takes it."""
            job, keep = self.job, [no_update] * len(ctx.outputs_list[4])
            idle = (True, False, False, hide, "", 0)
            if job is None:
                return (no_update,) * 4 + (keep, no_update) + idle + (no_update,)
            if job.alive:
                job.polls = getattr(job, "polls", 0) + 1
                lab = (f"{'Score+add' if job.button == 'add' else 'Score entries'}: {job.label or 'starting'} "
                       f"({job.elapsed})" + (", ending after this round" if job.stopping else ""))
                return ((no_update,) * 4 + (keep, no_update, False, True, True)
                        + ({}, lab, round(100 * job.frac), no_update))
            with self.lock:
                if self.job is not job:                 # another tick has just collected it
                    return (no_update,) * 4 + (keep, no_update) + idle + (no_update,)
                return self.lib_score_done(job, keep, idle, ldir, ctx.outputs_list[4])

        @app.callback(Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_stop", "n_clicks"), prevent_initial_call=True, locked=False)
        def lib_score_stop(_s):
            if self.job:
                self.job.stop()
                return "Stopping…"
            return no_update

        @app.callback(Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_stop_round", "n_clicks"), prevent_initial_call=True, locked=False)
        def lib_score_stop_round(_s):
            if self.job and self.job.alive:
                self.job.stop_round()
                return "Ending after this round (the picks so far are kept)…"
            return no_update

        @app.callback(Output("pk_status", "children", allow_duplicate=True), Input("lib_use_off", "value"),
                      State("pattern", "value"), prevent_initial_call=True)
        def lib_offset(on, pidx):
            """The offset tick box: scoring's offset for the pattern shown put on its data, or taken off
            again. With none known yet it is only noted, for the end of the next run. (mn_load sets the box
            too, to what is applied: nothing to do then.)"""
            self.use_off = is_on(on)
            key = self.mp_current(pidx)
            if self.mn_offset_on(key) in (None, self.use_off):
                raise PreventUpdate
            return self.mn_offset_put(key, self.use_off).strip()

        @app.callback(Output("lib_scored", "data", allow_duplicate=True),
                      Output("lib_score_extras", "style", allow_duplicate=True),
                      Output("pk_status", "children", allow_duplicate=True),
                      Input("lib_unscore", "n_clicks"), prevent_initial_call=True)
        def lib_unscore(_n):
            self.lib_scores, self.lib_alts, self.lib_fits = {}, set(), {}
            return time.time(), hide, ""

    def drop_job(self):
        """New, or a session opened: stop a scoring run still going on and forget it, so its result
        does not come back into the new list (lib_score_tick then hides the job box)."""
        job, self.job = self.job, None
        if job is not None:
            job.stop()

    def lib_score_done(self, job, keep, idle, ldir, tick_outs):
        """lib_score_tick's answer once the job has ended (under the lock): its result or error."""
        mem = self.lib_mem
        self.job = None
        if job.error:
            return (no_update,) * 3 + (job.error, keep, no_update) + idle + (no_update,)
        _, ticked, info, note, alts = job.result
        self.lib_scores, self.lib_alts, self.last_run = info, set(alts), job.again
        self.last_run["rounds"] = job.before + job.rounds_done
        self.lib_fits, self.lib_fits_for = dict(job.fits), getattr(job, "at", None)
        job.note = (job.note or "") + self.mn_offset_from_score(job, self.use_off)
        if job.stopping:
            note += f"; stopped after round {job.before + job.rounds_done}"
        mem["on"] = set(ticked)
        rows = [self.lib_keys.get(o["id"]["key"]) for o in tick_outs]
        order = job.order()
        text = "\n".join(order)
        # highlight the best match (the highlighted entry is drawn even unticked): the peak list on
        # top stays unticked and so is not drawn
        pos = next((i + 1 for i, sp in enumerate(order) if not is_peak_spec(sp)), 0)
        t_rows = time.time()
        new_rows = self.library_rows(text, ldir, pos)
        self.rows_sent = (text, ldir)
        job.log(f"list rows {time.time() - t_rows:.1f} s, shown at {time.time() - job.t0:.1f} s, "
                f"{getattr(job, 'polls', 0)} progress polls")
        return ((text, pos, time.time(),
                 f"{note} ({job.elapsed}). Hover a score for its details.{job.note}",
                 [["on"] if sp in mem["on"] else [] for sp in rows], {"display": "contents"})
                + idle + (new_rows,))

    def rietveld_section(self):
        """Rietveld set up: a topasaid job for the ticked library entries; Claude runs it."""
        names = instruments()
        inst, slits = search_match_instrument()
        return _section([
            _dim("rr_inst",
            _row("Instrument", _dropdown("rr_inst", inst if inst in [n for n, _ in names] else None,
                                         [{"label": n, "value": n} for n, _ in names])),
            _tip("rr_inst", "The instrument the pattern was measured on. Score entries and Score+add use it "
                 "too (radiation and monochromator for the line intensities); it starts as the library's own."),
            _row("Slits", _radio("rr_slits", [("fixed", "fixed"), ("variable", "variable")], slits))),
            _dim("rr",
            _row("Data file", _text("rr_data", "", placeholder="the pattern's own file")),
            _bar(_btn("Write Rietveld job", "rr_write", primary=True)),
            _tip("rr_write", "Write a job for /topasaid-build: a Rietveld refinement (quantitative rules) of the "
                             "pattern shown with the ticked library entries. Saved as <data stem>_rietveld_job.json"
                             " next to the opened file. Copy the instructions into your AI agent's window.\n"
                             "Greyed until a pattern is open and library entries are ticked in Search Match and Entries.")),
            html.Div(id="rr_cmd_row", style={"display": "none"}, children=[
                html.Code(id="rr_cmd", style={"fontSize": "11px", "wordBreak": "break-all"}),
                dcc.Clipboard(target_id="rr_cmd", title="Copy the command",
                              style={"display": "inline-block", "marginLeft": "4px", "cursor": "pointer"}),
                _bar(_btn("Run in Claude", "rr_run")),
                _tip("rr_run", "Start a new Claude Code session in its own window that builds and runs this job "
                     "(the command above). It does not know this conversation and asks its own permissions. "
                     "TOPAS runs one job at a time: wait for one to finish before starting another. "
                     "To work on the result with Claude here instead, copy the command and paste it.")]),
        ])

    def rietveld_dims(self):
        """The Rietveld set up panel's greying (dim_state): the instrument needs a pattern (Score uses it too), the
        job also a ticked library entry (stick and peak files cannot be refined)."""
        pat = bool(self.ds.source and self.ds.patterns)
        return {"rr_inst": pat, "rr": pat and any(not is_tick_file(s) for s in self.lib_mem["on"])}

    # ---- callbacks: Rietveld set up --------------------------------------------------------------------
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
            self.rr_job = path
            return (f"Wrote {path} ({len(ids)} phase{'s' if len(ids) > 1 else ''}). Paste this into "
                    "Claude to build and run the refinement, or press Run in Claude:",
                    f'/topasaid-build "{path}"', {"marginTop": "2px"})

        @self.app.callback(Output("rr_status", "children", allow_duplicate=True),
                           Input("rr_run", "n_clicks"), prevent_initial_call=True)
        def rr_run(_n):
            """Run in Claude: the job just written, in a new Claude Code session in its own console
            (topasaid_wizard.launch_claude, as the wizard does)."""
            path = getattr(self, "rr_job", None)
            if not path or not os.path.isfile(path):
                return "Write the Rietveld job first."
            if os.name != "nt":
                return "Run in Claude works on Windows only: copy the command and run it in Claude Code."
            from pathlib import Path
            import topasaid_wizard                      # here, not at start-up: it loads tkinter
            err = topasaid_wizard.launch_claude(Path(path))
            if err:
                return err
            self.await_fit(path)
            return (f"Started Claude Code in a new window on {os.path.basename(path)}: it builds the .inp and "
                    "runs TOPAS there. Its files go next to the job. The fit opens here when TOPAS first writes it, "
                    "and is read again after each run (auto-reload on change).")

    def await_fit(self, job):
        """Note the fit a job will write (its out: <base>.inp), for fit_written to look for."""
        with open(job, encoding="utf-8") as fh:
            out = json.load(fh)["out"]
        self.fit_wait = [w for w in self.fit_wait if w["out"] != out]
        self.fit_wait.append({"out": out, "since": time.time(), "shown": self.ds.source})

    def fit_written(self):
        """(the job waited for, its .riet) once a run started by Run in Claude has written one, else None.
        Looks in the job's folder and plot\\ for <base>.riet (else <base>_*.riet) newer than the start and
        unchanged for RESCAN_SETTLE_S; older files of the same name are not it."""
        now = time.time()
        for w in self.fit_wait:
            folder, base = os.path.dirname(w["out"]), os.path.splitext(os.path.basename(w["out"]))[0].lower()
            found = []
            for d in (folder, os.path.join(folder, "plot")):
                try:
                    files = [e for e in os.scandir(d) if file_kind(e.name) == "fit"]
                except OSError:                         # no plot folder
                    continue
                for e in files:
                    stem = os.path.splitext(e.name)[0].lower()
                    if stem != base and not stem.startswith(base + "_"):
                        continue
                    fs = os.stat(e.path)                # (scandir's own can be out of date on Windows)
                    if fs.st_size and fs.st_mtime >= w["since"] and now - fs.st_mtime >= RESCAN_SETTLE_S:
                        found.append((stem == base, fs.st_mtime, os.path.abspath(e.path)))
            if found:
                return w, max(found)[2]
        return None
