# 34 — Multiphase Rietveld plotting (`rietveld_plotter.py`)

Interactive and publication plots of Rietveld/Pawley/Le Bail fits: obs/calc/difference, ticks with
hover, per-phase contributions, background, wt% legend and pie, PNG/SVG/PDF export.

- `Rietveld_Plot_Pattern`/`Rietveld_Plot_Str`/`Rietveld_Plot_Phase` in `scripts/topasaid_macros.inc`:
  TOPAS macros that write the data, one standalone `.riet` text file per xdd.
- `scripts/rietveld_plotter.py`: Dash + Plotly app (live, auto-refresh) and headless exporter.

The `Rietveld_Plot_` macros are the default plot output of every refinement (the plot-output rules in
`references/27-rietveld-workflow-conventions.md`). Use `rietveld_plotter.py` for final, multiphase,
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
python rietveld_plotter.py plot/file.riet           # live app, http://127.0.0.1:8050
python rietveld_plotter.py file.inp                 # the same, found from the .inp's Rietveld_Plot_Pattern calls
python rietveld_plotter.py file.riet --list         # what was found
python rietveld_plotter.py file.riet --export fig.pdf [--preset journal-single] [--set k=v k2=v2]
python rietveld_plotter.py file.riet --html fig.html # static interactive HTML
python rietveld_plotter.py fit.riet --lib cod_1010942 usr_3fa9c2      # + PXRD library entries
python rietveld_plotter.py data.xye --lib cod_1010942 --wavelength 1.5406
python rietveld_plotter.py --lib cod_1010942 cod_9008460              # sticks only
python rietveld_plotter.py --sticks a.txt b.txt                       # from stick files
python rietveld_plotter.py fit.riet --peaks fit_peaks.txt              # + peak lists (4b)
```

- Run the script from the skill's `scripts/` folder. Start the app in the background and give the
  user the URL.
- Other options: `--port`, `--no-browser`, `--settings FILE|none`, `--engine browser|matplotlib|kaleido`,
  `--lib-dir DIR` (default `$TOPAS_SEARCH_LIB`), `--wavelength Å` (plain data or sticks only).
- Give all `--set` pairs after a single `--set`. If the flag is repeated, only the last one counts.
- The page reloads when TOPAS rewrites the files (or use Refresh).

## 4. Sidebar controls

At the top: the file name with the status line under it, Model and Pattern. Below, collapsible
sections, all closed at start: Open / import, Display (with a "Plot options" heading over the
calc/diff/... boxes), Rietveld phases, PXRD library or peaks, Style, Save / export, Run Rietveld (4c). Style is grouped: Text; Lines
and markers; Panels and hkl ticks; Legend and pie; Plot Colours. "hkl ticks" are the reflection marks,
as distinct from the axis tick marks.

| Control | Options |
|---|---|
| Open / import | "Open…" (the system file dialog) or a typed path: a `.riet`, an `.inp` that writes them, a `.xy`/`.xye`/`.raw` pattern, or stick files or peak lists (added to the library or peaks list); several `.riet` files at once (Ctrl/Shift-click). "Open folder…" or a typed folder path: every `.riet` in the folder ("include subfolders": and below). "Clear all models" empties the Model list. Refresh; auto-reload on change |
| Model | the `.riet` files opened together, else those in the folder of the file shown, labelled with relative path, phase count and Rwp; ◀ ▶ or the ←/→ keys step through them. Shown only when there are two or more. The zoom, phase choices and library entries are kept, so a run with and without a phase can be compared directly (e.g. the per-variant runs of `run_variants.py`) |
| X axis | native (2θ/TOF), d, Q (λ or TOF constants fitted from the reflection lists) |
| Y scale | linear, sqrt (signed), log |
| Observed | points, crosses, line, off |
| Background | include, or subtract from obs/calc/contributions |
| Show | calc, diff, bkg, legend, ob/ca/di in legend (listed above the phases), pie, Rwp/GoF, formula subscripts, cumulative χ² |
| hkl ticks (Style) | lane per phase or one lane, for refined phases and PXRD library entries alike (the two never share a lane); hkl tick height, diff height (multipliers); hkl tick and stick widths (pt) |
| Stick height | `peak top` (default): top of the phase's calculated profile within ±3 points of Xo, so overlapping reflections share one height. `I_after_scale_pks`: proportional to each reflection's integrated intensity, scaled per phase so its strongest stick equals its strongest calculated peak (scale fixed over the whole pattern, not the view). Integrated intensity favours broad high-angle peaks relative to peak top |
| Sticks | a line from the baseline to the top of the phase's own calculated peak (within ±3 points of each reflection); independent of ticks |
| Difference | Yobs − Ycalc, or Δ/σ with ±3 guides |
| Cumulative χ² | running Σ w·Δ², drawn in the difference panel |
| Magnify | `× [N] above x = [x]` (native x): obs, calc, background, contributions, sticks and Yobs − Ycalc are multiplied by N (not Δ/σ), with a dotted break line. Blank x = off |
| X range | min/max in the displayed units. Box-zoom fills it; double-click on the plot, blanking both boxes, or a change of units resets the zoom |
| Y range | min/max in counts; overrides the tickbox below |
| Y max = Yobs max | (default on; just under Y scale) each zoom rescales y to the Yobs in view. When off, box-zoom y is kept and fills the Y range |
| Contribution | none, lines, lines + shading, shading only, stacked (largest wt% at the bottom), stacked shading only; shade alpha |
| Plot Colours | obs `#0000ff`, calc, diff, bkg, outline box (Style); each phase's in its Rietveld phases row. Hex or colour names, or the browser's colour picker beside each box |
| Rietveld phases | at the top, "Show: hkl ticks, sticks" (part of the `show` setting); then one row per phase: include tick box and name (with wt%), then its colour box and picker (on a second line when the name is long). Every phase stays listed in the legend (no symbol if not drawn); the pie always shows all phases. Saved as `phases` and `colors` (`name = #hex` lines) |
| Legend line | symbol length and thickness in pt (Style; thickness max 7.5 pt) |

- Hovering an hkl tick shows hkl, M, d, x and I.
- Clicking a legend entry hides/shows that item (for a phase: its curve, ticks and sticks).
- Formula subscripts: `CuSO4.5H2O` → CuSO₄·5H₂O and `Ca3(PO4)2` → Ca₃(PO₄)₂. Names that are not
  formulas are left as they are.

## 4a. PXRD library entries

Library patterns (topas-search-match entries, or stick files in the `Create_hklm_d_Th2_Ip_file`
layout `h k l m d 2Th I`, with optional `# key value` headers) are drawn as sticks (default),
as hkl ticks in lanes below the refined lanes, or both ("Draw as", `lib_mode`), in solid
(default) or dashed lines ("Line", `lib_dash`). They are never part of Ycalc, the background or
the pie.
It is a viewer for checking entries by eye, not a search-match program.

- The base can be a Rietveld_Plot_ refinement, a plain `.xy`/`.xye`/Bruker `.raw` (`--wavelength`), or nothing.
- Positions come from d at the plotted wavelength (Kα1 only), or from the fitted TOF constants.
- Heights are `I_no_scale_pks` × LP at the plotted wavelength, using the library's LP form,
  monochromator angle and slit mode, with one scale per entry over the whole pattern (own scale,
  below).
- Sticks rise from the refinement background, from `peak_search`'s rolling background on plain
  data, or from zero.
- Sidebar "PXRD library or peaks" block, "Search library": search the library (`pxrd_library.sqlite`) by id, formula
  (`Al2O3`: same composition), name or space group, by element symbols (`Ca F`: entries
  containing all of them, other elements allowed), by chemical system (`Ca-F`: entries made
  only of these elements, any of them: Ca, F, CaF2 ...), by exact elements (`Ca+F`: entries
  made of exactly these elements, all of them: CaF2, not Ca, F or Ca5(PO4)3F) or by wildcards
  `*` and `?` (any characters, one character; case ignored) against the whole id, formula,
  space group, name or label: `icsd_1*`, `*fluorite*`, `La?O3` (La2O3, LaVO3); `*` alone lists
  every entry. Several searches separated by `;`
  (`Al-O; Zn-O; CaF2`) give all their matches together. The search runs half a second after
  typing stops. The closed matches box shows the first match and the number of matches; pick a
  match to add it, or "Add all" (the first 50).
- The block opens with "Clear peaks" (removes the peak lists from the list; their files are
  kept) and "Clear entries" (removes the library entries and stick files; the library itself
  is not changed) side by side, then the "show PXRD library entries and peaks" box, then "Read
  or find peaks", "Search library" and the entries.
- Entries at non-ambient conditions are labelled with them, e.g. `CaF2 (3.31 GPa)` or `CaF2 (100 K)`
  (pressure above 200 kPa, temperature outside 250–350 K): their lines are shifted from the
  ambient phase's.
- Entries are shown by id and label: the structural formula, else the formula, with the mineral
  name and polymorph in brackets where the CIF gives them, e.g. `cod_1000017 Al2O3 (Corundum)`,
  `icsd_20348 Sr(NbO3)2`, `cod_1000442 Al2O3 (kappa)`. The search also matches label text, so
  `Corundum` or `alpha` find entries by mineral name or polymorph. A library without labels
  shows the formula and name instead.
- The entries are rows with a tick box.
  The highlighted entry, which ◀ ▶ or Shift+←/→ move through the list (plain ←/→ too when only
  one model is open; the keys work unless a text box or radio button has the focus; a newly
  added entry becomes highlighted), is drawn with its strongest stick
  in view half-way up the view ("Highlighted (%)", `lib_view_pct`, default 50; 0 = its own
  scale), so it is visible whatever it matches, and it rescales with the zoom. Ticked entries
  stay drawn at their own scale (below) times the factor in the box beside them (`lib_scale`,
  default 1). "Tick all" / "Untick all"; "Delete unticked" removes the unticked entries from the list
  (the library is not changed). Entries given with `--lib`/`--sticks`/`--peaks` start ticked, so
  headless exports draw them all. "Edit the list as text": entry ids, or stick-file or peak-list
  paths, one per line. Also: minimum relative intensity (default 1%); draw as sticks, hkl ticks or both (the hkl
  tick lanes follow Style's lane choice and sit below, and apart from, the refined phases'
  lanes); solid or dashed. The status line under the block shows only problems (entries that
  could not be loaded).
- **Score entries** (shown when topas-search-match is installed beside this skill, or
  `$TOPAS_SEARCH_MATCH_DIR`): runs its screen (`scoring.py`, Python only, no TOPAS) on the
  pattern shown with just the listed library entries, using the library read-only. The list is
  reordered best first (each slot's representative, then its look-alikes), the residual-round
  picks are ticked, and each row shows its score (hover: slot, lines hit and absent, cell
  shift); "–" marks an entry with no match, its hover saying why. About 5-30 s per 1000 entries
  (more on a slow machine). It runs in the background: the button shows the progress (e.g.
  `round 1: 120/340 (35 s)`, then `round 1 look-alikes: ...`; the screen passes over the
  entries once per round, then groups the look-alikes, then any wide-cell pass) and
  **Stop** beside it ends the run, leaving the list as it was. After scoring, **Clear scores**
  removes the scores (the order and ticks stay) and **Delete look-alikes** keeps the best entry
  of each group the screen found (same structure and lines, "alternative" in the hover) and
  removes the rest, except ticked ones. Stick and peak files are not
  scored; a pattern at another wavelength than the library's is refused.
- **Score search** (beside "Add all", same condition; both are greyed out until there is a
  search): Find peaks with the threshold under "Read or find peaks", then score every match of
  the search (all of them, not only the first 50) with the entries already listed; the screen's
  own peak search uses the same threshold. The peak list goes to the top of the list, unticked.
  Of the matches, only the best **list best** look-alike groups (default 50) join the list, one
  entry each (its look-alikes are named in its score's hover), best first: the phases that
  explain the pattern (the picks, ticked) always, however weak, then the best other groups.
  Entries already listed stay. If Find peaks fails (no file beside the pattern), scoring goes
  on without it. Same speed, progress and Stop as Score entries.
- **rounds** (beside "list best", default 3): the screen's rounds for Score search and Score
  entries; each round picks (ticks) the entry that best explains the peaks still unexplained,
  so more rounds can find weaker phases but also pick chance matches.
- The list shows at most 200 rows (a note gives the number not shown); ◀ ▶ still step through
  every entry, and Delete unticked works on all of them.
- Own scale: an entry whose id is in a refined phase's `phase_name` is scaled to that phase's
  strongest calculated peak; otherwise its strongest stick matches the observed height above
  background at its position, but at least 5% of the strongest observed peak, so an entry that
  does not match still shows; with no data the strongest stick is 100.
- A note appears on the plot when the library wavelength differs from the data's by more than 1%
  (anomalous dispersion makes the intensities approximate).
- Settings `lib_ids`, `lib_min_rel`, `lib_dir`, `lib_show`, `lib_mode`, `lib_dash`,
  `lib_on`, `lib_scale`, `lib_pos` are saved per file, never in the user
  defaults. With no .inp, settings go next to the data file, or to `library_sticks_rplot.json` in
  the current folder for sticks only.

## 4b. Peak lists

Peak lists are entries of the same list (stepping, ticking, scale boxes, sticks or hkl-tick
lanes, show/hide), with no hkl and no LP.

- Layouts (`#` lines are comments): `scripts/peak_search.py`'s `<stem>_peaks.txt`
  (`pos2th height localbkg area flank`; drawn with the net height, height − localbkg); `2θ I`;
  `d I` after a `# d` line; or `2θ` alone (every peak the same height). `# wavelength x` places 2θ
  lists on a pattern measured at another wavelength (through d); without it 2θ is used as given.
  A file is a peak list if it is named `*_peaks.txt` or its first data row has fewer than 7
  numbers (stick files have 7).
- "Read or find peaks": "File…" adds one or more lists (any name); "Folder…" adds every `*_peaks.txt` in a
  folder ("include subfolders": and below). Open… and `--peaks FILE …` also take them.
- "Find peaks" runs `peak_search.py` (its defaults; threshold σ in the box beside it, default 5)
  on the Yobs of the pattern shown, writes `<stem>_peaks.txt` next to the pattern's file
  (`.riet`, `.xy` …; an older one is overwritten) and adds it as the highlighted entry.
- Peaks from the pattern shown (heights within 1% + 1 count of its Yobs, e.g. a search of this
  pattern or of its `.xy`) are drawn at their observed heights: each stick runs from the
  background to the measured peak top, highlighted or ticked (the scale box still multiplies).
  Any other list is scaled like a library entry (highlighted: half-way up the view; ticked: own
  scale × the box).
- Hover: position, d (when known) and height or I.

## 4c. Run Rietveld

"Write Rietveld job" writes `<data stem>_rietveld_job.json` next to the opened file: a job for
`/topasaid-build` (Rietveld, quantitative rules, `create_and_run`) of the pattern shown with the
ticked library entries' CIFs (stick and peak files cannot be refined). The section shows the
command to paste into Claude, `/topasaid-build "<job>"`, with a copy button: the plotter
writes the job, Claude builds and runs the refinement.

- Instrument: from `scripts/instrument_descriptions.toml`; the default is the one
  topas-search-match is set up for (`$TOPAS_SEARCH_INSTRUMENT`, else its `instrument.toml`).
  An instrument that needs a wavelength takes the pattern's.
- Slits: fixed or variable divergence (`variable_slits`), default from the same file.
- Data file: blank = the pattern's own file (`.xy`, `.xye`, `.raw` ...), or for a `.riet` the
  `xdd` file of the `.inp` of the same stem beside it; type a path to use another.

## 5. Output and settings

| Preset | Size (mm) | Titles/ticks/legend (pt) |
|---|---|---|
| screen | 260 × 150 | 12 / 10 / 10 |
| journal-single | 85 × 70 | 8 / 7 / 6.5 |
| journal-double | 175 × 100 | 9 / 8 / 8 |
| presentation | 254 × 143 | 18 / 15 / 14 |

Fonts, line/marker weights, legend and pie position/size, title, axis labels and PNG dpi can all be
set individually.

Settings layers: built-in ← `~/.topas_rplot_defaults.json` ("Save as my defaults": style and display choices; not phases, colours, zoom, title or labels) ←
`<stem>_rplot.json` ("Save settings": every setting, including zoom). `--export` uses the same
layers. To reproduce a figure exactly, keep the `.riet` and its `_rplot.json`.

Export:
- In the app, PNG/JPG/SVG/WebP are rendered in the page; PDF goes through headless Chrome (or Edge).
- `--export` uses headless Chrome, then Chromium, then Edge (`$BROWSER_PATH` overrides).
- `--engine matplotlib` is an approximate fallback. Kaleido is opt-in and unreliable on Windows.

## 6. Limitations

- Sequential/`num_runs` refinements overwrite the `.riet`, so only the last run is plotted.
- With no phase blocks there is no d/Q conversion.
- Ticks are drawn at the Kα1 position only.
- Log scale clips shading to a zero baseline.
- Requires `numpy`, `plotly` and `dash` (tested with dash 4.5.2, plotly 7.1.0). PDF export needs
  Chrome, Chromium or Edge.
