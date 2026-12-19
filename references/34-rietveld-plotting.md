# 34 — Multiphase Rietveld plotting (`plot_rietveld.py`)

Interactive and publication plots of Rietveld/Pawley/Le Bail fits: obs/calc/difference, ticks with
hover, per-phase contributions, background, wt% legend and pie, PNG/SVG/PDF export.

- `RP_Pattern`/`RP_Phase` in `scripts/topasaid_macros.inc`: TOPAS macros that write the data, one
  standalone `.riet` text file per xdd.
- `scripts/plot_rietveld.py`: Dash + Plotly app (live, auto-refresh) and headless exporter.

The `RP_` macros are the default plot output of every refinement (the plot-output rules in
`references/27-rietveld-workflow-conventions.md`). Use `plot_rietveld.py` for final, multiphase,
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
   RP_Pattern("plot/sample.riet")             ' once per xdd
   str
      phase_name "Corundum (Al2O3)"
      RP_Str("plot/sample.riet")               ' once per phase: RP_Str in a str,
                                               ' RP_Cell in an hkl_Is, RP_Phase in xo_Is / d_Is
```

- One file per xdd: every RP_ call of that xdd names the same literal file, and each xdd its own.
  RP_Pattern starts (truncates) the file and each phase call appends to it, so a phase call whose
  file has no RP_Pattern grows on every run.
- One call per phase, by type: `RP_Str` (str), `RP_Cell` (hkl_Is), `RP_Phase` (xo_Is, d_Is, which
  have no cell: the cell lines would stop TOPAS). RP_Phase still works in any phase. Calls are
  read from the `.inp` itself in order, not from user macros or `#include`d files.
- Phases belong to the most recent `xdd` above them.
- The macros only write output, and they are independent of `Out_X_Ycalc` etc.

**Installing the macros.** topas-editor's TopasAId install copies `scripts/topasaid_macros.inc`
to the TOPAS folder (`$TOPAS_DIR`), overwriting any older copy, and adds
`#include topasaid_macros.inc` to `local.inc`, which TOPAS loads on every run. Without
topas-editor, do the same by hand. Do not also `#include` a copy in an `.inp`: a macro defined
twice stops TOPAS. An `.inp` using `RP_` runs only where the file is installed.

Worked example: `example_inp_files/multiphase_quant_rietveld_plot.inp`.

## 2. The `.riet` file

A text file holding everything the plotter draws; it opens without the `.inp` or TOPAS.

- `# riet 1`, then the RP_Pattern block: `# r_wp`, `# r_exp`, `# r_p`, `# gof`, `# n_parameters`
  (`number_independent_parameters`), `# wavelength` (`Lam`; 0 for TOF), then columns
  `X Yobs Ycalc weighting`, where weighting = `Get(weighting)` = 1/σ².
- One phase block per phase, in `.inp` order, each starting `# RP_Phase phase`:
  - header lines: `phase_name`, `weight_percent`, `weight_percent_esd` (needs `do_errors`), `scale`;
  - `# profile: X phase_ycalc`;
  - `# reflections: H K L M D Xo I_after_scale_pks I_no_scale_pks`.
- `RP_Cell` adds `# space_group`, `# a` … `# ga` each with `_esd`, `# volume`, `# volume_esd`;
  `RP_Str` adds to that `# cell_mass`, `# density` (g/cm³, as cif.inc) and `# r_bragg`.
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
python plot_rietveld.py plot/file.riet           # live app, http://127.0.0.1:8050
python plot_rietveld.py file.inp                 # the same, found from the .inp's RP_Pattern calls
python plot_rietveld.py file.riet --list         # what was found
python plot_rietveld.py file.riet --export fig.pdf [--preset journal-single] [--set k=v k2=v2]
python plot_rietveld.py file.riet --html fig.html # static interactive HTML
python plot_rietveld.py fit.riet --lib cod_1010942 usr_3fa9c2      # + PXRD library entries
python plot_rietveld.py data.xye --lib cod_1010942 --wavelength 1.5406
python plot_rietveld.py --lib cod_1010942 cod_9008460              # sticks only
python plot_rietveld.py --sticks a.txt b.txt                       # from stick files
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
calc/diff/... boxes), Phases, PXRD library, Style, Save / export. Style is grouped: Text; Lines
and markers; Panels and hkl ticks; Legend and pie; Colours. "hkl ticks" are the reflection marks,
as distinct from the axis tick marks.

| Control | Options |
|---|---|
| Open / import | "Open…" (the system file dialog) or a typed path: a `.riet`, an `.inp` that writes them, a `.xy`/`.xye`/`.raw` pattern, or stick files (added to the library list); several `.riet` files at once (Ctrl/Shift-click). "Open folder…" or a typed folder path: every `.riet` in the folder ("include subfolders": and below). "Clear all models" empties the Model list. Refresh; auto-reload on change |
| Model | the `.riet` files opened together, else those in the folder of the file shown, labelled with relative path, phase count and Rwp; ◀ ▶ or the ←/→ keys step through them. Shown only when there are two or more. The zoom, phase choices and library entries are kept, so a run with and without a phase can be compared directly (e.g. the per-variant runs of `run_variants.py`) |
| X axis | native (2θ/TOF), d, Q (λ or TOF constants fitted from the reflection lists) |
| Y scale | linear, sqrt (signed), log |
| Observed | points, crosses, line, off |
| Background | include, or subtract from obs/calc/contributions |
| Show | calc, diff, bkg, hkl ticks, sticks, legend, ob/ca/di in legend (listed above the phases), pie, Rwp/GoF, formula subscripts, cumulative χ² |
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
| Colours | obs `#0000ff`, calc, diff, bkg, outline box; phases via `name = colour` (Phases). Hex or colour names, or the browser's colour picker beside each box |
| Phases | include on/off per phase. Every phase stays listed in the legend (no symbol if not drawn); the pie always shows all phases |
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

- The base can be an RP_ refinement, a plain `.xy`/`.xye`/Bruker `.raw` (`--wavelength`), or nothing.
- Positions come from d at the plotted wavelength (Kα1 only), or from the fitted TOF constants.
- Heights are `I_no_scale_pks` × LP at the plotted wavelength, using the library's LP form,
  monochromator angle and slit mode, with one scale per entry over the whole pattern (own scale,
  below).
- Sticks rise from the refinement background, from `peak_search`'s rolling background on plain
  data, or from zero.
- Sidebar "PXRD library" block: search the library (`pxrd_library.sqlite`) by id, formula
  (`Al2O3`: same composition), name or space group, by element symbols (`Ca F`: entries
  containing all of them, other elements allowed) or by chemical system (`Ca-F`: entries made
  only of these elements, any of them: Ca, F, CaF2 ...). The closed matches box shows the first
  match; pick a match to add it, "Add all", or "Clear all" to empty the list (the library itself
  is not changed).
- Entries at non-ambient conditions are labelled with them, e.g. `CaF2 (3.31 GPa)` or `CaF2 (100 K)`
  (pressure above 200 kPa, temperature outside 250–350 K): their lines are shifted from the
  ambient phase's.
- The entries are rows with a tick box. The highlighted entry, which ◀ ▶ (or Shift+←/→) move
  through the list (a newly added entry becomes highlighted), is drawn with its strongest stick
  in view half-way up the view ("Highlighted (%)", `lib_view_pct`, default 50; 0 = its own
  scale), so it is visible whatever it matches, and it rescales with the zoom. Ticked entries
  stay drawn at their own scale (below) times the factor in the box beside them (`lib_scale`,
  default 1). "Tick all" / "Untick all"; "Delete unticked" removes the unticked entries from the list
  (the library is not changed). Entries given with `--lib`/`--sticks` start ticked, so
  headless exports draw them all. "Edit the list as text": entry ids or stick-file paths, one per
  line. Also: minimum relative intensity (default 1%); draw as sticks, hkl ticks or both (the hkl
  tick lanes follow Style's lane choice and sit below, and apart from, the refined phases'
  lanes); solid or dashed; show/hide.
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
