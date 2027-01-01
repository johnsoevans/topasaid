# 34 — Multiphase Rietveld plotting (`topasaid_plotter.py`)

Interactive and publication plots of Rietveld/Pawley/Le Bail fits: obs/calc/difference, ticks with
hover, per-phase contributions, background, wt% legend and pie, PNG/SVG/PDF export.

**For the user:** `docs/topasaid_plotter_manual.md` is the manual for people using the plotter
(getting a refinement ready, starting it, every control, library search, scoring and
search-match, saving, problems). The app shows it beside the plot (the rail's Help icon). Point users there for how-to questions; this file is what Claude needs to drive the
plotter. When a control changes, update both.

- `Rietveld_Plot_Pattern`/`Rietveld_Plot_Str`/`Rietveld_Plot_Phase` in `scripts/topasaid_macros.inc`:
  TOPAS macros that write the data, one standalone `.riet` text file per xdd.
- `scripts/topasaid_plotter.py`: Dash + Plotly app (live, auto-refresh) and headless exporter.
- Code layout, for changes: the main script holds the command line and `RietApp`'s core
  (state, files and models, the figure callbacks); `topasaid_plotter_data.py` (Dataset, Model
  list files, settings files), `topasaid_plotter_ui.py` (panel widgets, dialogs, the panel
  list `PANELS`), the `RietApp` mixins `topasaid_plotter_page.py` (the layout: top bar, rail,
  panels, status area; the Open / import and Display and style panels), `topasaid_plotter_labels.py`
  (labels put on the plot),
  `topasaid_plotter_multi.py`, `topasaid_plotter_searchmatch.py`, `topasaid_plotter_manipulate.py`,
  `topasaid_plotter_save.py` and `topasaid_plotter_session.py` (session zips),
  `topasaid_plotter_trends.py`, `topasaid_plotter_figure.py` (everything drawn; no Dash),
  `pattern_ops.py` (shift, background, scale; no Dash, no Plotly), `entries_to_powder.py` (Search
  match's Entry to pattern: ticked entries and peak lists as calculated `.xy` patterns), `topasaid_plotter_export.py`, and
  `topasaid_plotter_assets/` (the page's JavaScript and CSS, Bootstrap 5.3 and Bootstrap
  Icons, all served by Dash so the page works offline; the clientside callbacks are
  `dash_clientside.tplot.*` in `callbacks.js`). The widgets are dash-bootstrap-components
  (2.x). `references/scripts.md` lists the modules. Copy the assets folder with the scripts.

The `Rietveld_Plot_` macros are the default plot output of every refinement (the plot-output rules in
`references/27-rietveld-workflow-conventions.md`). Use `topasaid_plotter.py` for final, multiphase,
search-match, report or publication figures. For quick per-stage looks use `plot_xy.py`, which
reads the same `.riet` (`python scripts/plot_xy.py fit.riet`: Yobs, Ycalc, difference, hkl ticks
per phase, Rwp/Rp/GoF) about ten times faster. `Out_X_*` and tick files are the fallback for a
TOPAS without the macros (`python scripts/topas_install.py --rp-macros` checks).

## 1. Set up the `.inp`

1. The macros must be installed in TOPAS (below).
2. Create the output folder (e.g. `plot/`). TOPAS does not create folders.
3. Add the calls:

```
xdd "sample.xy"
   Rietveld_Plot_Pattern("plot/sample.riet")    ' once per xdd
   str
      phase_name "Corundum (Al2O3)"
      Rietveld_Plot_Str("plot/sample.riet")     ' once per phase: Rietveld_Plot_Str in a str,
                                                ' Rietveld_Plot_hkl in an hkl_Is,
                                                ' Rietveld_Plot_Phase in xo_Is / d_Is
```

- One file per xdd: every plot macro call of that xdd names the same literal file, and each xdd
  its own. Rietveld_Plot_Pattern starts (truncates) the file and each phase call appends to it, so
  a phase call whose file has no Rietveld_Plot_Pattern grows on every run.
- One call per phase, named after its phase keyword: `Rietveld_Plot_Str` (str),
  `Rietveld_Plot_hkl` (hkl_Is; lower-case hkl, as in TOPAS's own `Out_cf_hkl`), and
  `Rietveld_Plot_Phase` (xo_Is, d_Is, which have no cell: the cell lines would stop TOPAS).
  `_Str` and `_hkl` write the same block. Rietveld_Plot_Phase still works in any phase. Calls
  are read from the `.inp` itself in order, not from user macros or `#include`d files.
- Older names, still defined so existing `.inp` files run: `RP_Pattern`, `RP_Phase`, `RP_Str` and
  `RP_Cell` (now the same as `Rietveld_Plot_hkl`, so it gains cell_mass, density and r_bragg).
  Write the new names in new files.
- Phases belong to the most recent `xdd` above them.
- The macros only write output, and they are independent of `Out_X_Ycalc` etc.

**Installing the macros.** topas-editor's TopasAId install copies `scripts/topasaid_macros.inc`
to the TOPAS folder (`$TOPAS_DIR`), overwriting any older copy, and adds
`#include topasaid_macros.inc` to `local.inc`, which TOPAS loads on every run. Without
topas-editor, do the same by hand. Do not also `#include` a copy in an `.inp`: a macro defined
twice stops TOPAS. An `.inp` using these macros runs only where the file is installed.

Worked example: `example_inp_files/multiphase_quant_rietveld_plot.inp`.

## 2. The `.riet` file

A text file holding everything the plotter draws; it opens without the `.inp` or TOPAS.

- `# riet 1`, then the pattern block (`# RP_Pattern profile`, whatever the macro's name): `# r_wp`, `# r_exp`, `# r_p`, `# gof`, `# n_parameters`
  (`number_independent_parameters`), `# wavelength` (`Lam`; 0 for TOF), then columns
  `X Yobs Ycalc weighting`, where weighting = `Get(weighting)` = 1/σ².
- One phase block per phase, in `.inp` order, each starting `# RP_Phase phase`:
  - header lines: `phase_name`, `weight_percent`, `weight_percent_esd` (needs `do_errors`), `scale`;
  - `# profile: X phase_ycalc`;
  - `# reflections: H K L M D Xo I_after_scale_pks I_no_scale_pks`.
- `Rietveld_Plot_Str` (and `_hkl`) adds `# space_group`, `# a` … `# ga` each with `_esd`, `# volume`,
  `# volume_esd`, `# cell_mass`, `# density` (g/cm³, as cif.inc) and `# r_bragg`. In an hkl_Is
  phase `cell_mass` and `density` are 0; `r_bragg` is real. (`.riet` files from the older
  `RP_Cell` stop at `# volume_esd`.)
  `--list` prints them; scripts read them from the `.riet` rather than the `.out`.

The plotter then:
- computes the background as Ycalc − Σ phase_ycalc;
- shows `I_after_scale_pks` (includes LP, absorption, PO) as I in the reflection hover;
- treats a phase profile as zero outside its x range;
- treats wt% = 0 (e.g. hkl_Is) as no wt%, so the phase gets no legend number and no pie wedge.

The reader is `scripts/read_riet.py`, which needs numpy only: `read_riet.Pattern.from_riet("x.riet")`
gives the same objects the plotter draws, for scripts that want the numbers.

## 3. Run

```
python topasaid_plotter.py plot/file.riet           # live app, http://127.0.0.1:8050
python topasaid_plotter.py file.inp                 # the same, found from the .inp's Rietveld_Plot_Pattern calls
python topasaid_plotter.py best.riet a.riet b.riet  # several fits: the Model list in this order, the first shown
python topasaid_plotter.py file.riet --list         # what was found
python topasaid_plotter.py file.riet --export fig.pdf [--preset journal-single] [--set k=v k2=v2]
python topasaid_plotter.py file.riet --html fig.html # static interactive HTML
python topasaid_plotter.py fit.riet --lib cod_1010942 usr_3fa9c2      # + PXRD library entries
python topasaid_plotter.py data.xye --lib cod_1010942 --wavelength 1.5406
python topasaid_plotter.py --lib cod_1010942 cod_9008460              # sticks only
python topasaid_plotter.py --sticks a.txt b.txt                       # from stick files
python topasaid_plotter.py fit.riet --peaks fit_peaks.txt              # + peak lists (4b)
python topasaid_plotter.py riet_files --rescan --set view=waterfall    # a folder, fits join as written
python topasaid_plotter.py riet_files --rescan --trends                # trends of the folder's fits
python topasaid_plotter.py --trends results.txt                        # trends of a results file
```

An `.inp` whose `.riet` files do not exist (no `Rietveld_Plot_` calls, or TOPAS not run yet) shows
`<stem>.riet`, else `<stem>.xy`, else the first `xdd`'s data file that exists, with a note
printed; once the `.inp` has written its `.riet` files, open the `.inp` again for the fit.
topas-editor's TOpyAS menu entry "Plot Rietveld and search-match" runs the plotter on the file
being edited, in a terminal.

- Run the script from the skill's `scripts/` folder. Start the app in the background and give the
  user the URL. Pass `--url-file FILE` (e.g. in the scratchpad): the URL is written there as soon
  as the port is chosen (a busy `--port` steps on to the next free one), a few seconds after the
  start, so read that file instead of the background output.
- Several files on the command line (`.riet` or patterns, not a folder) are opened together, as
  Open… with several: the Model list in the order given, the first shown, ◀ ▶ through the rest.
  Put the best fit first. `--list` describes only the first.
- Other options: `--port`, `--no-browser`, `--settings FILE|none`, `--engine browser|matplotlib|kaleido`,
  `--lib-dir LIB` (the library file, full or compressed, or its folder; default: the one saved by Set as default, else `$TOPAS_SEARCH_LIB`, else `~/topasaid/pxrd_library`), `--wavelength Å` (plain data or sticks only),
  `--idle-exit MIN` (the server stops MIN minutes after its last browser tab closes; default 3,
  0 = never: use 0 when starting it for a user who may close and reopen the tab later).
- Give all `--set` pairs after a single `--set`. If the flag is repeated, only the last one counts.
- The page reloads when TOPAS rewrites the files (or use Refresh). For a sequential refinement
  writing one `.riet` per data set into a folder: give the folder on the command line with
  `--rescan` (as Open folder… that folder with "auto-rescan on change" ticked; `--subfolders` =
  "include subfolders"; a folder with nothing in it yet is watched until files appear). In the
  app: Open folder… and Rescan folder or "auto-rescan on change"; see the Open / import row below.
- `--trends [FILE]` starts in the trends view (4d): of the `.riet` files opened, or with FILE
  of that results file (sets `tr_file` and `tr_file_on`; FILE may not exist yet). With
  "auto-reload on change" (on by default) the trends view redraws when its results file changes,
  so `results.txt` of a sequential run plots row by row; trends of a folder's `.riet` files
  follow auto-rescan. `--set tr_n=10` etc. after it still apply.

### 3a. Starting in a given view (recipes)

What the user asks for, as a command (each a live app; add `--no-browser` and give the URL
when the user opens it):

| Wanted | Command |
|---|---|
| a fit | `file.riet` (or `file.inp`) |
| a fit with the wt% pie and each phase's contribution shaded | `file.riet --set show=calc,diff,ticks,legend,legend_ocd,stats,subs,pie phase_mode=shaded` |
| several fits to flick through, the best seen first | `best.riet other.riet ...` (any `--set` above applies to all) |
| phase ID: library entries as sticks and hkl ticks, all in one lane, on a pattern or fit | `data.xy --wavelength Å --lib ID ... --lib-dir LIB --set lib_mode=both tick_layout=single` |
| a multi-range `.raw` or several fits as a 2D map | `file --set view=surface` |
| ... as a waterfall / overlay | `file --set view=waterfall` / `view=overlay` |
| ... ordered and spaced by a number in the file names | add `mp_var=last "mp_var_label=T (K)"` |
| a folder of fits, growing as TOPAS writes them | `folder --rescan --set view=waterfall` |
| trends of those fits | `folder --rescan --trends` |
| trends of a results file, N plots | `--trends results.txt --set tr_n=N` (`tr_cols` per row) |
| several of these at once | one plotter each: ports step on from 8050 by themselves; `--idle-exit 0` on each |

One plotter serves one browser tab: its state (Model list, ticks, zoom) is on the server, so a
second view of the same data is a second plotter, not a second tab of the first.

`--set` keys most used for a start view (all are `DEFAULTS` keys in `topasaid_plotter_figure.py`;
an unknown key stops with the list of keys):

| Key | Values (default first) |
|---|---|
| `view` | `single`, `overlay`, `waterfall`, `surface`, `trends` |
| `show` | comma list of `calc`, `diff`, `ticks`, `legend`, `legend_ocd`, `stats`, `subs` (the default), plus `bkg`, `sticks`, `pie`, `cumchi2`; give the whole list |
| `phase_mode` | `none`, `lines`, `shaded` (lines + shading), `fill` (shading only), `stacked`, `stacked_fill` |
| `tick_layout` | `lanes` (one per phase or entry), `single` (one lane for refined phases, one for library entries) |
| `lib_mode` | `sticks`, `lanes` (hkl ticks), `both` |
| `mp_var` | `order`, `first`, `last` (number in the file name: order and spacing in waterfall / surface) |
| `mp_var_label` | axis title for it, e.g. `T (K)` (quote the whole pair) |
| `mp_offset`, `mp_xoffset` | waterfall step, % of the tallest pattern (10) / % of the x range (0) |
| `mp_ticks` | `off`, `auto`, `current`, `each` |
| `mp_norm` | `none`, `max`, `area` |
| `mp_colour_by` | `auto` (palette, list order), `wt_mixed`, `wt_main`, `rwp`, `gof`; after a run also `nmf_mixed`, `nmf_main`, `nmf_rp`, `clusters` |
| `mp_cmin`, `mp_cmax`, `mp_cbar` | for `rwp`, `gof`, `nmf_rp`: the ends of the colour range (blank: the data's), `true` for a colour bar |
| `mp_worst`, `mp_worst_n` | for the same three: `true` colours only the n (5) highest, the rest grey |
| `mp_shade` | `off`, `on` (surface) |
| `tr_n`, `tr_cols` | trends: plots (4, up to 24), per row (2) |
| `tr_file`, `tr_file_on` | trends from a file (`--trends FILE` sets both) |

A value is read as JSON, else taken as text, so a tick box (a list) needs JSON:
`tr_file_on='["on"]'` (quoted for the shell); `show`, `phases` and `lib_on` also take
comma lists (`show=calc,diff,ticks,pie`). Not settable at start: the pattern list's ticks,
scales and colours, and "add to the Model list".

## 4. The page and its controls

The page: a top bar; an icon rail down the left; one side panel at a time beside it (a click
on the active icon hides it), with the status area under it; the plot filling the rest; the
manual beside the plot when the rail's Help icon is on. The manual is in the page, split at its
`<!-- panel: KEY -->` markers (`manual_sections()`: general sections 1–4, then one part per rail
panel, ids `man_top` / `man_KEY`); opening Help scrolls to the open panel's part (`tplot.help`),
or to the top from Open / import or with no panel open.

- **Top bar:** the name (left out when narrow), "Models:" (or "File:" with one file) with
  |◀ ◀ Model ▶ ▶| (|◀ ▶|: first / last pattern of the pattern list, `show_first` /
  `show_last`, with two or more patterns), Pattern with its ◀ ▶ (several patterns in the
  file), ✕ "Delete this" (`model_clear_one`: the pattern shown leaves the Model and pattern
  lists; the next is shown; the last one: as New), New (`model_clear`, the page icon: empties
  the Model list and the plot, the entries list, peak lists and search box, and opens Open /
  import), and on the right the view tabs Single | Overlay | Waterfall | Surface | Trends (`view`;
  Overlay, Waterfall and Surface disabled with one pattern). New and any open that replaces the
  list also forget the pattern list's ticks, scales, colours and deletions (kept by file path,
  they would come back on files of the same name); New also resets the zoom, the X/Y range
  boxes and `mp_offset` / `mp_xoffset` to the defaults.
- **Rail and panels** (`PANELS` in `topasaid_plotter_ui.py`): Open / import, Display and style,
  Manipulate pattern, Multiple patterns (4e), Peak search and labels (4b), Search Match and Entries (4a), Trends (4d),
  Save / Export; lower down Rietveld set up (4c) and Settings (Save settings, Save as my
  defaults, Download database…); then Help. A line of text under each title (`PANEL_TEXT`). The active icon has a bar on its left and a faint line above and below it
  (`.rp-rail-btn.active`). Start: Display, or Open / import with no file, or the panel saved
  in a session.
  A view change opens Multiple patterns (Overlay, Waterfall, Surface) or Trends, if a panel is
  showing.
- **Above the plot,** at the left: the ruler, the move button and the label button (4b), one on at a time; then icons for tick all, Y max (`auto_y`), show background (`bkg` in
  `show`), subtract background (`bkg_mode`), Phases as (`phase_mode`: each click the next choice) and light / dark (`Page.plot_tools`), in step with the panels'
  controls. The cursor readout is at the far right.
- **Status area:** the newest message of any source (`STATUS_SOURCES`), a click lists them
  with times; the scoring job's progress, Stop and Stop after this round (`.rp-job`, a blue
  outline while shown). With the panel
  hidden, a rail icon stands for it (marked while a job runs).
- Controls that do nothing in the view shown are greyed (`_dim`, rules in `active_in`), never
  disabled; the AsLS boxes grey when the background model is rolling.

Theme (Display and style, or the ◐ icon above the plot) is light or dark (`theme`; `export_dark` keeps exports dark
too, else they are drawn light; it, the Size and "Show at export size", `export_size`, are in Save /
Export). Display and style is all pull-down groups, closed at start: Display options; Rietveld phases; Preset themes; Text
(with Label font and Label size); Lines and markers; Panels and hkl ticks; Legend and pie; Rietveld plot colours. "hkl ticks" are the reflection marks, as distinct from the
axis tick marks.

| Control | Options |
|---|---|
| Open / import | "Open…" (the system file dialog) or a typed path: a `.riet`, an `.inp` that writes them, a `.xy`/`.xye`/`.raw` pattern, or stick files or peak lists (added to the library or peaks list), or a session zip (4f); several `.riet` files at once (Ctrl/Shift-click). "Open folder…" or a typed folder path: every `.riet` in the folder ("include subfolders", off by default: and below); the dialogs (and the Trends panel's Browse… with no file set) start in the folder last opened from (`last_dir`, kept after New; the last one picked in a dialog is kept for the next start in `~/.topas_rplot_last_folder.json`, used when no file or folder is given); a folder with none lists its `.xy`/`.xye`/`.raw` patterns instead (`*_manipulated.xye` left out unless there is nothing else). "add to the Model list" adds instead of replacing. Refresh; auto-reload on change. "Rescan folder" (button): the new `.riet` (else pattern) files in the top level of the folder of the last Open folder… join the end of the Model list (ticked in the pattern list; files deleted from the list are skipped until the folder is opened again; the file shown stays). "auto-rescan on change" (off): the same every 5 s (`RESCAN_S`), for files unchanged for 2 s (`RESCAN_SETTLE_S`); nothing is redrawn when nothing is new. Neither does anything after Open… of one file or New. A folder opened with nothing in it yet keeps the plot shown and is watched (`picked["waiting"]`): the first files a rescan finds there become the Model list |
| Model | the `.riet` files opened together, else those in the folder of the file shown, labelled with relative path, phase count and Rwp; ◀ ▶ or the ←/→ keys step through them. Shown only when there are two or more. The zoom, phase choices and library entries are kept, so a run with and without a phase can be compared directly (e.g. the per-variant runs of `run_variants.py`) |
| X axis | native (2θ/TOF), d, Q (λ or TOF constants fitted from the reflection lists) |
| Y scale | linear, sqrt (signed), log |
| Observed | points, crosses, line, off |
| Background (in Manipulate pattern) | include, or subtract from obs/calc/contributions. A plain pattern's background is estimated (`bkg_est`): `asls` (default; asymmetric least squares, `bkg_width` 4° = the shortest wiggle it follows, `bkg_p` 0.01 = how far under the data) or `rolling` (10th percentile in 2°, as the peak search). Tick bkg to see it. The library scoring uses its own |
| Plot options | calc, diff, bkg, legend, ob/ca/di in legend (listed above the phases), pie, Rwp/GoF, formula subscripts, cumulative χ² |
| hkl ticks (Display and style) | lane per phase or one lane, for refined phases and PXRD library entries alike (the two never share a lane); hkl tick height, diff height (multipliers); hkl tick and stick widths (pt) |
| Stick height (Rietveld phases, under Show; `stick_mode`; greyed unless sticks are shown) | `peak top` (default): top of the phase's calculated profile within ±3 points of Xo, so overlapping reflections share one height. `I_after_scale_pks`: proportional to each reflection's integrated intensity, scaled per phase so its strongest stick equals its strongest calculated peak (scale fixed over the whole pattern, not the view). Integrated intensity favours broad high-angle peaks relative to peak top |
| Sticks | a line from the baseline to the top of the phase's own calculated peak (within ±3 points of each reflection); independent of ticks |
| Difference | Yobs − Ycalc, or Δ/σ with ±3 guides |
| Cumulative χ² | running Σ w·Δ², drawn in the difference panel |
| Magnify | `× [N] above native x = [x]`: obs, calc, background, contributions, sticks and Yobs − Ycalc are multiplied by N (not Δ/σ), with a dotted break line. Blank x = off |
| X range | min/max in the displayed units. Box-zoom fills it; double-click on the plot, blanking both boxes, or a change of units resets the zoom |
| Y range | min/max in counts; overrides the tickbox below |
| Y max = Yobs max in view | (`auto_y`, a tick box; default off; just under Y scale) each zoom rescales y to the Yobs in view. When off, box-zoom y is kept and fills the Y range; it is dropped on a change to or from the waterfall and when the box is ticked |
| Phases as (Rietveld phases) | none, lines, lines + shading, shading only, stacked (largest wt% at the bottom), stacked shading only; shade alpha |
| Rietveld plot colours | obs `#0000ff`, calc, diff, bkg, outline box; each phase's in its Rietveld phases row. Hex or colour names, or the browser's colour picker beside each box |
| Rietveld phases (a pull-down of Display and style) | at the top, "Show: hkl ticks, sticks" (part of the `show` setting); then a scrolling list built like the pattern and entries lists (`list_row`, kind `ph`, no scale box or ✕): one row per phase with include tick box, colour box (the browser's picker; a selected row: every selected row) and name with wt%. Every phase stays listed in the legend (no symbol if not drawn); the pie always shows all phases. Saved as `phases` and `colors` (`name = #hex` lines) |
| Legend line | symbol length and thickness in pt (Display and style; thickness max 7.5 pt) |

- Hovering an hkl tick or a stick (anywhere along it: an invisible bar under each stick, `_refl_marks`, `STICK_HOVER_PX`) shows hkl, M, d, x and I. The layout's `hoverdistance` is `HOVER_PX` (5): at Plotly's default 20 a matched peak's curve won the hover along the whole stick.
- Clicking a legend entry hides/shows that item (for a phase: its curve, ticks and sticks). In the single view it
  stays hidden (greyed in the legend, also in exports) as other entries or patterns are shown, until clicked again.
- Formula subscripts: `CuSO4.5H2O` → CuSO₄·5H₂O and `Ca3(PO4)2` → Ca₃(PO₄)₂. Names that are not
  formulas are left as they are.

## 4a. PXRD library entries

Library patterns (topas-search-match entries, or stick files in the `Create_hklm_d_Th2_Ip_file`
layout `h k l m d 2Th I`, with optional `# key value` headers) are drawn as sticks (default),
as hkl ticks in lanes below the refined lanes, or both ("Draw as", `lib_mode`), in solid
(default) or dashed lines ("Line", `lib_dash`; the sticks only, hkl tick lanes stay solid). They are never part of Ycalc, the background or
the pie.
It is a viewer for checking entries by eye, not a search-match program.

- The base can be a Rietveld_Plot_ refinement, a plain `.xy`/`.xye`/Bruker `.raw` (`--wavelength`), or nothing.
- Positions come from d at the plotted wavelength (Kα1 only), or from the fitted TOF constants.
- Heights are `I_no_scale_pks` × LP at the plotted wavelength, using the library's LP form,
  monochromator angle and slit mode, with one scale per entry over the whole pattern (own scale,
  below).
- Sticks rise from the refinement background, from `peak_search`'s rolling background on plain
  data, or from zero.
- Semi-quantitative (`topasaid_plotter_semiquant.py`, calculation in `semiquant.py`): wt% of the ticked library entries from
  the library's absolute intensities, without TOPAS; in the rows and as a pie titled "Estimate". A full library has the
  intensities; a compressed one needs the `rir` array, else the group is greyed with the reason. Marked out of date when the
  ticks, pattern, shift or instrument change; not kept in sessions. Off with `"semiquant": false` in
  `~/.topas_rplot_defaults.json` or `TOPASAID_SEMIQUANT=0`. Never report it as a quantitative analysis: refine with TOPAS.
- The Search Match and Entries panel has four pull-down groups, closed when the page opens: Search match, Semi-quantitative,
  Entry display options, Entry to pattern. Search match, in four numbered steps: 1 Library (the path of the library in use, Select database,
  Set as default; below; the panel's first showing starts `plot_library.warm_library` in a
  thread, once per folder, `lib_warm`: catalogue, compositions and organic ids cached so the
  first search is quick, ~15 s cold otherwise; nothing is loaded at start-up), 2 Set search chemistry (the search box, whose hover lists the forms
  below; exclude organics; the matches list), 3 Add or score the chemistry matches (Add selected, Add all,
  Score+add, More rounds; List best, Rounds), 4 View/select entries (◀ position ▶, Tick all,
  Untick all, Delete unticked, Clear entries, Invert selection, Auto colours, Score entries, Clear scores, Delete
  look-alikes, the rows), then Entry display options (show the entries, Highlighted, Min rel. I, Draw
  entries as, Stick lines).
- **Entry to pattern** ("Entries to pattern"): each ticked entry, stick file or peak list becomes a calculated `.xy` in
  `entries_to_powder` beside the open file and joins the pattern list. size L (`CS_L`, nm), strain G (`Strain_G`),
  x min / x max (°2θ; blank: the entry's known range, files 1° either side; wider for broad peaks). Highest point 10000, no
  background. Entries: the library's d and I × LP, with Kα2. Peak lists: one peak at each listed position and relative height,
  no LP and no Kα2. Needs topas-search-match (the peak shape) and a 2θ axis; Instrument and Slits from Rietveld set up.
- Step 2 searches the library (`pxrd_library.sqlite`) by id, formula
  (`Al2O3`: same composition), name or space group, by element symbols (`Ca F`: entries
  containing all of them, other elements allowed), by chemical system (`Ca-F`: entries made
  only of these elements, any of them: Ca, F, CaF2 ...), by exact elements (`Ca+F`: entries
  made of exactly these elements, all of them: CaF2, not Ca, F or Ca5(PO4)3F) or by wildcards
  `*` and `?` (any characters, one character; case ignored) against the whole id, formula,
  space group, name or label: `icsd_1*`, `*fluorite*`, `La?O3` (La2O3, LaVO3); `*` alone lists
  every entry. Chemistry parts separated by spaces must all hold (`plot_library.parse_chemistry`,
  one home for the plotter and topas-search-match's `scoring.py --chemistry`): also `!Pb` /
  `not Pb` (no Pb), `n<=3` / `nelements<=3` (`<`, `=`, `>=`, `>`: number of elements), element
  groups `[TM]` `[Ln]` `[RE]` `[An]` `[AM]` `[AE]` `[Hal]` `[Ch]` `[PGM]` (`ELEMENT_GROUPS`, any
  case) wherever an element may stand, and `*` in a system or exact set (`Ba-Ti-*`: one other
  element each). Evaluated on element bit masks (`chemistry_mask`; the full library's from its
  formulas, `_element_masks`, cached and filled by `warm_library`). A query that does not parse
  as chemistry is a text or wildcard search, as before. The hover is `CHEMISTRY_HELP`. The
  **n ≤** box (`lib_nmax`, a number box beside the search box, blank at the start, cleared by
  New with the search, clientside `tplot.clear_value`) passes `max_elements` to
  `search_library` for the search and Score+add, every `;` part. Several searches separated by `;`
  (`Al-O; Zn-O; CaF2`) give all their matches together. The search runs half a second after
  typing stops; the line above the matches says "looking for chemistry matches (n s)…" at once
  (clientside `tplot.searching`, a 1 s timer on its `.rp-secs`), then "N found: tick the ones to
  add" (with "exclude organics": "(M organic left out)"). The matches are a ticked
  list (`lib_match_rows`, rows `{type: lib_hit}`, the first `LIB_MAX_ROWS` = 200, about 6 rows
  high); those already in the entries list are greyed "listed" (redrawn when `lib_ids` changes,
  without searching again). Step 3: "Add selected" adds the ticked matches, "Add all" every
  match listed (more than 200 found: it asks first, `lib_add_ask`, then adds the first 200); the four buttons sit in two equal columns.
- Show and clear: a row is drawn while ticked or highlighted; "show the entries" (`lib_show`,
  under Entry display options) draws or hides every row (library entries, stick files, peak lists).
  "Clear entries" (step 4: removes the library entries and stick files, keeping the peak lists;
  the library itself is not changed) and "Clear peaks" (Find Peaks: removes the peak lists
  from the list; their files are kept). The peak lists are rows of the same entries list; there
  is no separate peaks switch (an old `pk_show` setting is ignored).
- Entries at non-ambient conditions are labelled with them, e.g. `CaF2 (3.31 GPa)` or `CaF2 (100 K)`
  (pressure above 200 kPa, temperature outside 250–350 K): their lines are shifted from the
  ambient phase's.
- Entries are shown by id and label: the structural formula, else the formula, with the mineral
  name and polymorph in brackets where the CIF gives them, e.g. `cod_1000017 Al2O3 (Corundum)`,
  `icsd_20348 Sr(NbO3)2`, `cod_1000442 Al2O3 (kappa)`. The search also matches label text, so
  `Corundum` or `alpha` find entries by mineral name or polymorph. A library without labels
  shows the formula and name instead.
- The entries are rows built like the pattern list's (4e, `list_row` in `topasaid_plotter_ui.py`):
  tick box, colour box, label (and score), scale box (always shown, 1 = as found), ✕ (removes
  that entry, or every selected one when that row is selected; the highlighted entry stays, or
  the next one left). Entry colours: the phase palette continued after the refined phases in
  list order (`lib_colors`), so an entry keeps its colour whichever are ticked; a colour picked
  in the row (`lib_color`, saved per file) or set by name in `colors` overrides it; "Auto
  colours" clears every picked entry colour.
  The highlighted entry, which ◀ ▶ or Shift+←/→ move through the list (plain ←/→ too when only
  one model is open; the keys work unless a text box or radio button has the focus; a newly
  added entry becomes highlighted), is drawn with its strongest stick
  in view half-way up the view ("Highlighted", % of the view, `lib_view_pct`, default 50; 0 = its own
  scale), so it is visible whatever it matches, and it rescales with the zoom. Ticked entries
  stay drawn at their own scale (below) times the factor in the box beside them (`lib_scale`,
  default 1). "Tick all" / "Untick all"; "Delete unticked" removes the unticked entries from the list
  (the library is not changed). Entries given with `--lib`/`--sticks`/`--peaks` start ticked, so
  headless exports draw them all. The list itself (entry ids, stick-file or peak-list paths, one per line) is the
  hidden `lib_ids` box; there is no text view of it any more. Also: minimum relative intensity (default 1%); draw as sticks, hkl ticks or both (the hkl
  tick lanes follow the lane choice in Display and style and sit below, and apart from, the refined phases'
  lanes); solid or dashed. The library's status messages are only problems (entries that
  could not be loaded).
- **Score entries** (shown when topas-search-match is installed beside this skill, or
  `$TOPAS_SEARCH_MATCH_DIR`): runs its screen (`scoring.py`, Python only, no TOPAS) on the
  pattern shown with just the listed library entries, using the library read-only. The list is
  reordered best first (each slot's representative, then its look-alikes), the residual-round
  picks are ticked, and each row shows its score (hover: slot, lines hit and absent, cell
  shift); "–" marks an entry with no match, its hover saying why. About 5-30 s per 1000 entries
  (more on a slow machine). It runs in the background: the status area shows the progress
  (`job_box`: a label such as `round 1: 120/340 (35 s)`, then `round 1 look-alikes: ...`, and a
  bar; the screen passes over the entries once per round, then groups the look-alikes, then any
  wide-cell pass). **Stop** ends the run, leaving the list as it was; **Stop after this round**
  ends it after the round going on, keeping the picks so far (ticked, best first, with scores)
  as if Rounds had been that number, and skips the wide-cell pass. After scoring, **Clear scores**
  removes the scores (the order and ticks stay) and **Delete look-alikes** keeps the best entry
  of each group the screen found (same structure and lines, "alternative" in the hover) and
  removes the rest, except ticked ones. Stick and peak files are not
  scored; a pattern at another wavelength than the library's is refused. The status line ends
  with the screen's first warning (`plot_search_match`: `rep["warnings"][0]`), e.g. more than
  `MAIN_MISSING_FRACTION` (40%) of the peak area unexplained: "a main phase is probably not
  among the entries scored" (a screen of given entries gets no analogue search or cubic
  index; not after Stop after this round).
- **Score+add** (step 3, under "Add selected" / "Add all", same condition; all greyed out until
  there is a search): Find peaks with the threshold under "Find Peaks" (Peak search and labels), then score the ticked
  matches (none ticked: every match of the search, also past the list's 200; "exclude organics"
  applies only then) with the entries already listed; the screen's
  own peak search uses the same threshold. The peak list goes to the top of the list, unticked,
  and the best match is highlighted (`lib_pos`), so the peaks are not drawn (also after More rounds).
  Of the matches, only the best **List best** look-alike groups (default 50) join the list, one
  entry each (its look-alikes are named in its score's hover), best first: the phases that
  explain the pattern (the picks, ticked) always, however weak, then the best other groups.
  Entries already listed stay. If Find peaks fails (no file beside the pattern), scoring goes
  on without it. Same speed, progress and Stop as Score entries.
- **More rounds** (step 3, same condition), after a scoring run: goes on from it without
  starting again. The ticked entries count as found (their peaks explained first, in list
  order), then **Rounds** more rounds look for further phases among the same matches (all of
  the search's, not only those listed). The user can untick a doubtful pick or tick a phase
  they know is there first. Rounds are numbered on from those done, until a new Score+add, Score entries or Clear entries.
- **Rounds** (beside "List best", default 3): the screen's rounds for Score+add and Score
  entries (and the extra rounds of More rounds); each round picks (ticks) the entry that best
  explains the peaks still unexplained, so more rounds can find weaker phases but also pick
  chance matches.
- **exclude organics** (`lib_no_org`, a tick box under the search box, ticked by default; not
  a saved setting): the matches list and its count leave out the organic entries (C and H, or
  D, in the formula: the library's `organic` column where it has one, else the formula;
  `plot_library.organic_ids`, cached), so Add all and Score+add do too; changing the tick
  redraws the list without searching again. Score+add says how many in the status area. Score entries scores the list as it is.
- **Quick search, chosen by size** (`QUICK_MIN` = 5,000 in `topasaid_plotter_searchmatch.py`;
  no control): Score+add and Score entries run the screen's quick mode
  (`scoring.screen(quick=True)`, passed by `ScoreJob(quick=)` → `score_entries`) when they score
  more than `QUICK_MIN` library entries (peak lists and tick files not counted); More rounds
  reuses the last run's choice (`last_run`). Why the size: quick and exact give the same picks
  at 2,000–80,000 entries; exact is as fast below about 5,000, and quick is 1.3–1.9× faster at
  20,000 and 2.5–4× at 80,000 (26 Dec 2026; the same as `QUICK_AUTO` on the command line).
  The status line ends "(quick search)".
- The list shows at most 200 rows (a note gives the number not shown); ◀ ▶ still step through
  every entry, and Delete unticked works on all of them.
- Own scale: an entry whose id is in a refined phase's `phase_name` is scaled to that phase's
  strongest calculated peak; otherwise its strongest stick matches the observed height above
  background at its position, but at least 5% of the strongest observed peak, so an entry that
  does not match still shows; with no data the strongest stick is 100.
- A note appears on the plot when the library wavelength differs from the data's by more than 1%
  (anomalous dispersion makes the intensities approximate).
- Settings `lib_ids`, `lib_min_rel`, `lib_dir`, `lib_show`, `lib_mode`, `lib_dash`,
  `lib_on`, `lib_scale`, `lib_color`, `lib_pos` are saved per file, never in the user
  defaults. **Select database** (step 1, under the path of the library in use) picks the library file, full
  (`pxrd_library.sqlite`) or compressed (`lib_dir`);
  **Set as default** stores it as `lib_dir_default` in
  `~/.topas_rplot_defaults.json` (kept by Save as my defaults). With none selected (`lib_dir` blank): that default,
  else `$TOPAS_SEARCH_LIB`, else `~/topasaid/pxrd_library` (`plot_library.lib_dir_of`). With no .inp, settings go next to the data file, or to `library_sticks_rplot.json` in
  the current folder for sticks only.

## 4b. Peak lists and labels

Peak lists are entries of the same list (stepping, ticking, scale boxes, sticks or hkl-tick
lanes), with no hkl and no LP; their tick draws or hides them. The Peak search and labels panel's Read file…, Read folder… and
Find peaks (pull-down Find Peaks) add them ticked (`lib_add` with `tick`); Score+add adds its list unticked.

- Layouts (`#` lines are comments): `scripts/peak_search.py`'s `<stem>_peaks.txt`
  (`pos2th height localbkg area flank`; drawn with the net height, height − localbkg); `2θ I`;
  `d I` after a `# d` line; or `2θ` alone (every peak the same height). `# wavelength x` places 2θ
  lists on a pattern measured at another wavelength (through d); without it 2θ is used as given.
  A file is a peak list if it is named `*_peaks.txt` or its first data row has fewer than 7
  numbers (stick files have 7).
- "Read file…" adds one or more lists (any name); "Read folder…" adds every `*_peaks.txt` in a
  folder ("include subfolders": and below). Open… and `--peaks FILE …` also take them.
- "Find peaks" runs `peak_search.py` (its defaults; threshold σ in the box beside it, default 5)
  on the Yobs of the pattern shown, writes `<stem>_peaks.txt` next to the pattern's file
  (`.riet`, `.xy` …; an older one is overwritten) and adds it ticked, as the highlighted entry.
  Found on a shifted pattern (Manipulate), the file's positions are the shifted ones and a
  `# shift` header line says so; the sticks follow later changes of that shift.
- "Remove: Cu Kβ, W Lα" (`pk_kb`, `pk_wl`; off, not saved): `peak_search.tube_lines` finds the candidates that are extra tube lines of
  a stronger Cu Kα peak (Bragg position, at most 10% of its height, and at most 2.5 × the fraction that the data at the strongest
  peaks' expected places allow). They are not rows of the file but `# removed Cu_Kb pos2th height localbkg pos2th_of_Ka` lines, drawn beside
  the list in their own colours with a label. Cu Kα wavelengths only (else the status says so). A tick changed after Find peaks
  finds them again. Score+add's list follows the ticks; the scoring flags such lines itself, ticked or not.
- "Peaks to labels" (`lb_from_peaks`): the ticked lists' peaks as labels of the pattern shown, added to those there (rotated; no
  second label at the same point). Lists found in this pattern, or if there is none, every ticked list.
- "label peak positions" (`pk_labels`, default on; a saved setting): each peak list's positions,
  in the x axis's units, written vertically at the top of its sticks (above the highest of the
  stick, Yobs and Ycalc near it) in the list's colour, single view only. Strongest first, a label
  is left out where it would overlap a kept one (estimated from Width and Height); near the top
  of the view a label hangs down beside its stick. At most 200. Peak lists drawn only as hkl
  ticks are not labelled.
- Peaks from the pattern shown (heights within 1% + 1 count of its Yobs, e.g. a search of this
  pattern or of its `.xy`) are drawn at their observed heights: each stick runs from the
  background to the measured peak top, highlighted or ticked (the scale box still multiplies).
  Any other list is scaled like a library entry (highlighted: half-way up the view; ticked: own
  scale × the box).
- Hover: position, d (when known) and height or I.

**Labels** (`topasaid_plotter_labels.py`, pull-down Labels): with the label button (the tag above the plot) on, a click labels the
nearest peak top, Alt-click the exact place; single, overlay and waterfall. The list edits each label (tick, colour, x, y, text, blank
= the position, justify, rotate, ✕), several rows at once when selected (Shift/Ctrl-click). Options `lb_xy` (text is x, y), `lb_circle`,
`lb_circle_pt`, `lb_circle_color`; `label_font` and `label_pt` are in Display and style, Text. "Convert to peaks entry" writes the ticked
labels of the patterns on the plot to `<stem>_labels_peaks.txt` (own text as a `# remark` after the numbers) and adds them to the entries
list. Labels belong to their pattern and move with its shift and scale; New clears them. Sessions keep them, settings files do not, so `--export` cannot draw them.

**Manipulate pattern** (`scripts/topasaid_plotter_manipulate.py`, its maths in `pattern_ops.py`; server state `manip`, not settings,
except `mn_geom` bb | cap and `mn_radius`): per pattern, a shift by `zero` (constant) or sample `height`
(bb 2h·cosθ/R, cap h·cos2θ/R; positive moves peaks right), subtract and scale; Align ticked to the
one shown (whole-pattern match); the move button beside the ruler drags the same values. The panel also
also holds `mp_norm`, `bkg_mode` and `bkg_est`: settings for every pattern, which Apply
to and Reset do not change. The shifted data feed the plot, peak search, scoring and Write
patterns as shown; Rietveld set up uses the original file. Sessions keep it.

## 4c. Rietveld set up

Instrument and Slits are greyed until a pattern is open; Data file and Write Rietveld job until a library entry is ticked too.

"Write Rietveld job" writes `<data stem>_rietveld_job.json` next to the opened file: a job for
`/topasaid-build` (Rietveld, quantitative rules, `create_and_run`) of the pattern shown with the
ticked library entries' CIFs (stick and peak files cannot be refined). The panel shows the
command to paste into Claude, `/topasaid-build "<job>"`, with a copy button: the plotter
writes the job, Claude builds and runs the refinement. **Run in Claude** (`rr_run`, beside the
command) starts that command in a new Claude Code session in its own console, as the wizard
does (`topasaid_wizard.launch_claude`, imported when pressed: it loads tkinter; Windows only;
the job last written, `self.rr_job`; refused when its file is gone). The session has no
context from any other and asks its own permissions; tc.exe is single-instance, so the hover
says to let one job finish first. The plotter then looks for the job's fit (`<base>.riet` of the job's `out`,
beside it or in `plot\`, written since) and opens it when TOPAS first writes it; auto-reload follows the later
runs. With another file shown meanwhile it only joins the Model list.

- Instrument: from `scripts/instrument_descriptions.toml`; the default is the one
  topas-search-match is set up for (`$TOPAS_SEARCH_INSTRUMENT`, else its `instrument.toml`).
  An instrument that needs a wavelength takes the pattern's.
- Slits: fixed or variable divergence (`variable_slits`), default from the same file.
- Data file: blank = the pattern's own file (`.xy`, `.xye`, `.raw` ...), or for a `.riet` the
  `xdd` file of the `.inp` of the same stem beside it; type a path to use another.

## 4d. Trends

View Trends draws a grid (set up in the Trends panel; `scripts/topasaid_plotter_trends.py`): `tr_n` plots (default 4, up
to 24), `tr_cols` per row (default 2). Source: the ticked `.riet` files, or with `tr_file_on` (or
with nothing open: no patterns listed, whatever `tr_file_on` says) a
whitespace table (`tr_file`, blank = `results.txt` beside the .inp or one folder up; columns by
position, a heading with no data dropped). Per plot: X (`tr_x_i`; shared from plot 1 when
`tr_common`), y1 / y2 multi-selects (`tr_y1_i`, `tr_y2_i`; None = the source's defaults),
`tr_esd_i` (a file column's esd = the next column if its name contains "esd"; all 0 without
`do_errors`), `tr_norm_i` (÷ first value along x). Clicking a point sets the Model to its file
(file rows matched to `.riet` stems in their text columns). With nothing open there is no
`.inp` to look beside: `tr_file` must be typed or picked with Browse….

## 4e. Several patterns

With two or more patterns (several files opened, a folder, several `xdd`, a multi-range `.raw`)
the view tabs offer `view` = single | overlay | waterfall | surface (2D map, one row per ticked
pattern, colour = intensity) | trends (4d). Right-click a tab, Open link in new tab: that view as a page of its own (`_tplot/view/<view>`;
zoom and hover, no panels; while on screen it follows the plotter, a moment after changes stop; its **live** button freezes it). The Multiple patterns panel, in three
pull-down groups closed when the page opens (Select patterns, Display choices, Series order) (**Tick names** ticks by name, `*` and `?` as wildcards): one row per pattern (tick,
colour box, name, scale factor, ✕ = remove it, or every selected row, from this list and the
Model list), Tick all / "Tick 1 in" n (`mp_nth`, default 2: the first row and every nth after
it ticked and those between unticked, over the whole list, or only within the selection when
two or more rows are selected; list order as shown) / Untick all / Delete unticked
(also from the Model list). A new list is ticked evenly, 1 in n, at most 100 (`MP_SOFT_CAP`); opening more than 1000 files
(`ASK_ABOVE`) asks first, and at most 2000 are listed. Settings: `mp_show` obs | calc,
`mp_calc` red | same, `mp_palette` (auto, categorical, viridis, cividis, plasma, blues, greys),
`mp_focus` ("grey all but shown and selected", beside Auto colours; overlay and waterfall: the
shown pattern and the list's selection (item `picked`, two or more rows; one is just the row
clicked) in `obs_color` / `calc_color`, none thicker, drawn on top; the rest pale grey
(`MP_FOCUS`), Ycalc too; `mp_calc` and `mp_palette` greyed there while on; surface:
a dull grey map, then a second map of only the shown and selected rows in the palette (y given as
edges, a NaN row per gap; `map_n` = 2 map traces, both before the lanes), same zmin / zmax; picked
colours still win; exports draw the selection's colours too),
`mp_ticks` off (default) | auto | current | each, `mp_shade` off | on with `mp_shade_alpha` (surface: a
band in each row's colour, from `mp_colour_by` or picked), `mp_norm` none | max | area, `mp_offset` / `mp_xoffset`
(waterfall step, % of the tallest pattern / of the x range), `mp_labels` auto | legend | end | off, `mp_var` order | first
| last (order and spacing by the first or last number in the file name) with `mp_var_label`.
The pattern list itself (files, ticks, scales, picked colours) is not saved by Save settings;
a session (4f) keeps it.

- Rows select as in a file list: click (show and select), Shift-click (block), Ctrl/Cmd-click
  (one more), Esc (clear), Invert selection (`mp_invert` / `lib_invert`, or Ctrl/Cmd+I with the
  mouse over the list; rows.js, no Dash callback). Ticking a selected row ticks every selected row; Colour selected…
  and a row's colour box colour every selected row; Auto colours clears them. A picked colour
  is also the single view's observed colour for that pattern (and in Save all models as PNG); Ycalc,
  difference and background keep their own colours; a pattern on auto colours uses the
  Observed colour.
- On the plot, as in the list (`tplot.click` → rows.js `_rpPick` with the order drawn,
  `cursor_info["rows"]`): a click on a curve (overlay, waterfall) or surface row shows and selects
  it, Shift-click selects a block, Ctrl/Cmd-click adds or removes one; right-click unticks
  (Ctrl-click on a Mac). Measuring: plain clicks in the single view; in every view, clicks while
  the ruler is on (`#ruler_btn` at the left of the readout line, `window._rpRuler`; plain JS at the
  end of callbacks.js, no Dash callback; Esc or the icon turns it off, and Esc then does not clear
  the selection; the plot shows a crosshair) or Alt/Option-clicks. With `mp_focus` on in overlay / waterfall, a selection of
  two or more redraws (`mp_selection`); one row (a plain click) does not, the pattern change does.
  A box zoom on the surface map ticks just the rows it covers; double-click restores them.
- Wheel pans x, Shift + wheel zooms x about the mouse: the page moves the axis itself
  (`Plotly.react` with the same traces, which raises no relayout event) at most once a frame, and
  sends the range to the server (`set_props` of `graph.relayoutData`) once the wheel has been
  still for 0.3 s, so one redraw per burst. A middle-button drag in waterfall sets
  both steps: while dragging, each pattern's traces slide in the page by their level
  (`wf_info["levels"]`, per trace) with an SVG transform, and the server redraws once on release
  (an older figure with no levels: a redraw every 0.3 s, as before).
- Save / Export → Write patterns as shown: each shown (single) or ticked pattern as
  `<stem>_manipulated.xye` beside its data (background subtracted when set, normalised and
  scaled as shown; esd scaled the same; x in 2θ unless "x in the units shown"; header lines
  start with `'`). Open folder skips these files.

## 4f. Sessions

"Save session…" (Save / Export) writes everything loaded to one zip (`<stem>_topasaid.zip` by
default; `topasaid_plotter_session.py`); "Open session…" (Open / import),
Open…, a pasted path or the command line (`topasaid_plotter.py x_topasaid.zip`; not with
`--export`, `--html` or `--list`) opens one. A zip is a session if it holds `session.json`
(format 1): the settings, the Model list and the file shown, the Multiple patterns ticks,
scales and colours (`multi`), the entries list with ticks, scales, colours and scores, the
panel open, the plotter version and the time saved. Beside it: `models/` (the Model list's
files; a second file of the same name in `models/2/`), `inp/` (the `.inp` shown, reference
only), `entries/` (stick files, peak lists), `library/` (each library entry's sticks as a stick
file, when "include the library entries as sticks" is ticked: used where the library lacks the
entry) and `trends/` (the results file). Opening unpacks it beside the zip (`<zip stem>/`;
`_2`, ... when that folder holds another session; a temporary folder when the zip's folder is
read-only; reused when it holds the same save), restores the server's state and reloads the
page, whose layout is built from that state on every load. Paths in the zip are checked
(nothing is written outside the unpack folder).

## 5. Output and settings

| Preset | Size (mm) | Titles/ticks/legend (pt) |
|---|---|---|
| screen | 260 × 150 | 12 / 10 / 10 |
| journal-single | 85 × 70 | 8 / 7 / 6.5 |
| journal-double | 175 × 100 | 9 / 8 / 8 |
| presentation | 254 × 143 | 18 / 15 / 14 |

Fonts, line/marker weights, legend and pie position/size, title, axis labels and PNG dpi can all be
set individually.

A blank Title shows the name of the `.riet` file plotted (without extension), also in exports;
untick "file name as title when blank" (Display and style) for no title. Typed text replaces it.

Settings layers: built-in ← `~/.topas_rplot_defaults.json` ("Save as my defaults": style and display choices; not phases, colours, zoom, title or labels) ←
`<stem>_rplot.json` ("Save settings": every setting, including zoom). `--export` uses the same
layers. To reproduce a figure exactly, keep the `.riet` and its `_rplot.json`; to hand over a
whole working state (several files, the pattern list, library entries), a session zip (4f).

Export:
- In the app (Plots: "Save", id `export`), PNG/JPG/SVG/WebP are rendered in the page; PDF goes through headless Chrome (or Edge).
- "Save all models as PNG" (Save / Export; id `export_all`) writes one PNG per model in the Model list (or the
  file shown, if there is no list), named after its `.riet` file and saved next to it, with the
  current style, zoom and dpi. A phase unticked on screen stays off in every model that has it;
  an existing PNG of that name is replaced.
- `--export` uses headless Chrome, then Chromium, then Edge (`$BROWSER_PATH` overrides).
- `--engine matplotlib` is an approximate fallback. Kaleido is opt-in and unreliable on Windows.

## 6. Limitations

- Sequential/`num_runs` refinements overwrite one fixed `.riet` name, so only the last run is
  plotted. Give the plot macros a file name built from the run (a macro using `Run_Number`, as
  `xydFileName` is in Reel files) to keep one `.riet` per run; the plotter cannot then find
  them from the `.inp`, so open their folder.
- With no phase blocks there is no d/Q conversion.
- Ticks are drawn at the Kα1 position only.
- Log scale clips shading to a zero baseline.
- Requires Python 3.11+ (3.10 with `tomli`), `numpy`, `scipy` (AsLS background, peak search),
  `plotly`, `dash` and `dash-bootstrap-components` 2.x (tested with dash 4.5.2, plotly 7.1.0,
  dash-bootstrap-components 2.0.4). PDF export needs Chrome, Chromium
  or Edge; Pillow (optional) stamps the dpi into JPG exports. The file dialogs need Tk; without
  it the user pastes paths.
