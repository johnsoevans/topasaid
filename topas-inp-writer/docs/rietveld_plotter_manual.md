# Rietveld plotter: user manual

The Rietveld plotter draws TOPAS Rietveld, Pawley and Le Bail fits in your web browser:
observed, calculated and difference curves, hkl ticks, each phase's contribution, the
background, and the wt% of each phase in the legend and a pie chart. It redraws by itself
each time TOPAS finishes a run, and saves figures for papers and talks. It can also overlay
powder patterns from a structure library and, with the topas-search-match skill installed,
rank them against your data.

It is part of the topas-inp-writer skill for Claude. Claude can start it, set up your `.inp`
for it and explain anything here: ask it about "the Rietveld plotter".

**Contents:** 1 Getting your refinement ready · 2 Starting the plotter · 3 The screen ·
4 Mouse and keyboard · 5 Display · 6 Rietveld phases · 7 PXRD library and peaks ·
8 Scoring and search-match · 9 Run Rietveld · 10 Style · 11 Saving and exporting ·
12 Problems

## 1. Getting your refinement ready

The plotter reads a `.riet` file: a plain-text file written by TOPAS at the end of each run,
holding the pattern, the R values and every phase's curve, reflections, wt% and cell.

1. **Install the macros on first use.** The topas-editor TopasAId install copies
   `topasaid_macros.inc` into your TOPAS folder and includes it from `local.inc`. (By hand:
   copy `scripts/topasaid_macros.inc` from the skill to the TOPAS folder and add
   `#include topasaid_macros.inc` to `local.inc`).
2. **Add the calls to your `.inp`:** one after each `xdd`, and one in each phase:
3. **If you want as subfoler** create it yourself - TOPAS can't do this.

```
xdd "sample.xy"
   Rietveld_Plot_Pattern("sample.riet")
   str
      phase_name "Corundum"
      Rietveld_Plot_Str("sample.riet")
```

Use `Rietveld_Plot_hkl` in an `hkl_Is` phase and `Rietveld_Plot_Phase` in an `xo_Is` or
`d_Is` phase. Every call of one `xdd` names the same file; each `xdd` gets its own. Claude
adds these lines for you if you ask.

You can also open a plain pattern (`.xy`, `.xye`, Bruker `.raw`) with no refinement, to look
at it with library patterns or peak lists or for search match.

## 2. Starting the plotter

From a terminal, in any folder:

```
python <skill>/scripts/rietveld_plotter.py sample.riet
```

`<skill>` is the topas-inp-writer folder, usually
`C:\Users\<you>\.claude\skills\topas-inp-writer`. You can give
the `.inp` instead of the `.riet` (the plotter finds the files it writes), a pattern file, or
nothing (then use **Open…**). The plot opens in your browser at the address printed in the
terminal, `http://127.0.0.1:8050/` (or the next free port, 8051, … when another plotter is
running). Keep the terminal open: the plotter runs there, and **Ctrl+C** in it (or closing it) stops it.

Other ways in: a "Rietveld plot" entry in the topas-editor menu, if you have set one up, or
ask Claude to "plot this refinement".

Useful options: `--lib-dir DIR` (the library folder, see 7), `--no-browser` (then open the
printed address yourself). Figures without the app:
`--export fig.pdf` (or `.png`, `.svg`) and `--html fig.html` use the settings saved for that
file (11).

## 3. The screen

The plot is on the right; the controls are in the sidebar on the left. At the top of the
sidebar:

- the file name, with a status line under it;
- **Model** (when there are two or more `.riet` files): the `.riet` files opened together,
  else those in the same folder, each with its number of phases and Rwp. ◀ ▶ step through
  them, keeping the zoom, phase choices and library entries, so you can compare runs with
  and without a phase, or before and after a change, by flicking between them;
- **Pattern**, when the refinement has more than one `xdd`.

Below come the sections, all closed at start; click a name to open it: **Open / import**,
**Display**, **Rietveld phases**, **PXRD library or peaks**, **Style**, **Save / export**,
**Run Rietveld** and **Help**. Hover over any button for a short explanation.

**Open / import:** **Open…** picks a `.riet`, `.inp`, pattern, stick file or peak list
(Ctrl/Shift-click for several `.riet` files, which then make up the Model list); or paste a
path in the box beside it and press Enter. **Open folder…** lists every `.riet` in a folder
(and its subfolders if ticked) under Model. **Clear all models** empties the list.
**Refresh** rereads the files; with **auto-reload on change** ticked (the default) the plot
updates by itself when TOPAS rewrites them.

## 4. Mouse and keyboard

| Action | Does |
|---|---|
| Drag a box on the plot | zoom in |
| Double-click the plot | zoom back out to the whole pattern |
| Hover over a point or tick | its values: x, y; for an hkl tick, hkl, multiplicity, d, position and intensity |
| Click a legend entry | hide or show that curve (for a phase: its curve, ticks and sticks) |
| ← / → | previous / next model (or library entry, when only one model is open) |
| Shift + ← / → | previous / next library entry |

The arrow keys work unless the cursor is in a text box: click on the plot first.

## 5. Display

- **X axis:** native (2θ or TOF), d, or Q.
- **Y scale:** linear, square root or log. **Set Y max to Yobs max in view** (on by default)
  rescales y each time you zoom.
- **Observed:** points, crosses, line or off. **Background:** included in the curves, or
  subtracted from them.
- **Plot options:** calculated curve, difference, background, legend, obs/calc/diff in the
  legend, wt% pie, Rwp and GoF, formula subscripts (`Ca3(PO4)2` → Ca₃(PO₄)₂) and cumulative χ²
  (where in the pattern the misfit builds up).
- **Difference:** Yobs − Ycalc, or Δ/σ with ±3σ guide lines.
- **Magnify:** multiplies everything above a chosen x by a factor, to show weak high-angle
  peaks; leave x blank to turn it off.
- **X range / Y range:** type limits, or leave blank for automatic. A mouse zoom fills the X
  boxes.
- **Stick height:** sticks reach the top of the phase's calculated peak (*peak top*), or are
  proportional to each reflection's intensity (*I_after_scale_pks*).

## 6. Rietveld phases

- **Show:** hkl ticks (a lane of reflection marks per phase under the pattern) and sticks
  (a line from the background to the phase's own calculated peak at each reflection).
- **Contribution:** each phase's calculated curve as lines, shaded, or stacked (largest wt%
  at the bottom), or none.
- **Include and colour:** one row per phase with its wt%. Untick a phase to leave it out of
  the plot (it stays in the legend and the pie); type a colour (`#1f77b4` or a name such as
  `red`) or use the colour picker.

## 7. PXRD library and peaks

This section draws other patterns over yours: entries of a structure library, stick files,
and peak lists. They are drawn only; they are never part of the fit, the background or the
wt%.

**The library** is the folder holding `pxrd_library.sqlite`, built by the topas-search-match
skill from COD and your own CIF files. The plotter finds it from `--lib-dir`, the
`TOPAS_SEARCH_LIB` environment variable, or the **Library folder** box at the bottom of this
section.

**Search library:** type in the box; matches appear half a second after you stop typing.
Pick a match to add it, or **Add all** (the first 50).

| You type | It finds |
|---|---|
| `Al2O3` | that composition |
| `Ca F` | entries containing Ca and F, other elements allowed (CaF₂, Ca₅(PO₄)₃F) |
| `Ca-F` | entries made only of Ca and F, any of them (Ca, F₂, CaF₂) |
| `Ca+F` | exactly Ca and F, both (CaF₂; not Ca alone, not Ca₅(PO₄)₃F) |
| `*fluorite*`, `icsd_1*`, `La?O3` | wildcards: `*` any characters, `?` one, against id, formula, space group, name and label |
| `*` | every entry |
| `corundum`, `cod_1000017` | text in the id, formula, name or label |
| `Al-O; Zn-O; CaF2` | several searches at once |

Entries measured away from ambient show their conditions, e.g. `CaF2 (3.31 GPa)`: their
lines are shifted from the ambient phase's.

**Entries list:** each entry is a row with a tick box and a scale box.

- The **highlighted** entry (◀ ▶, or Shift + ←/→) is drawn with its strongest line half-way
  up the view whatever you zoom to (**Highlighted (%)** changes this), so you can step
  through candidates and see at once whether their lines fall on your peaks.
- **Ticked** entries stay drawn at their own scale (matched to your data's peak heights)
  times the number in the box beside them.
- **Tick all**, **Untick all**, **Delete unticked** (removes rows; the library is not
  changed), **Clear entries**, **Clear peaks**.
- **Draw as** sticks, hkl ticks or both; **Line** solid or dashed; **Min rel. I** hides weak
  lines. **Edit the list as text** shows the list as entry ids and file paths, one per line.

**Peak lists:** **Find peaks** runs a peak search on the pattern shown (threshold in σ beside
it; default 5) and writes `<name>_peaks.txt` next to the data file. **File…** and
**Folder…** add peak lists you already have. Peaks found in your own pattern are drawn at
their measured heights.

Stick files (`h k l m d 2Th I` columns, as written by TOPAS's `Create_hklm_d_Th2_Ip_file`) can
be opened like library entries.

## 8. Scoring and search-match

With the **topas-search-match** skill installed beside topas-inp-writer, two more buttons
appear in the library section. Both run that skill's screen: a fast Python comparison of
library patterns with your peaks, with no TOPAS run.

- **Score entries** scores the entries in the list.
- **Score search** finds the peaks (threshold under Find peaks), scores every match of the
  current search criteria (not just the first 50) and adds the best **list best** groups (default 50)
  to the list.

Afterwards the list is ordered best first, and the entries that together explain the
pattern are ticked: the screen picks the best match, removes the peaks it explains, and
repeats for **rounds** rounds (default 3). Each row shows a score, up to about 1 (a perfect
match); hover over it for the lines matched and missing and the cell shift. Entries with the
same structure and lines ("look-alikes", e.g. the same phase from several CIFs) are grouped:
Score search lists the best of each group and names the others in its hover; **Delete
look-alikes** keeps only the best of each group in the list. **Clear scores** removes the
scores.

Scoring runs in the background, with its progress on the button and **Stop** beside it.
Expect 5–30 s per 1000 entries, depending on the computer; a search of your chemistry
(e.g. `Zn-V-O`) usually takes a few seconds, the whole library (`*`) about a minute.

**The score is a screen, not an identification.** A high score means the lines are in the
right places, not that the phase is there; chance matches happen, especially in a search
with no chemistry. TOPAS decides: tick the candidates and use Run Rietveld (9), or ask
Claude to run the whole search-match workflow.

**The topas-search-match skill.** Ask Claude, for example, "identify the phases in
sample.raw; it contains Zn, V and O". It:

1. builds or updates the structure library: COD entries in your chemistry and your own CIF
   files (ICSD or others), with patterns automatically simulated by TOPAS;
2. screens the library against your pattern (the same screen as these buttons), for your
   instrument;
3. refines the best candidates together in TOPAS and keeps a phase only if the fit improves
   significantly, with acceptable wt%, cell and line evidence;
4. tries alternative combinations and preferred orientation where needed;
5. writes a report: each phase with its wt% and a confidence (High, Medium or Low), the
   candidates rejected and why, detection limits, and peaks left unexplained; plus the final
   refinement, ready to open in this plotter.

It asks you when a decision needs your judgement. It needs TOPAS, and works with lab X-ray
data (any anode, with or without Kα2) and synchrotron data.

## 9. Run Rietveld

Tick the library entries you want to refine, choose the **Instrument** and **Slits** that
measured the pattern, and press **Write Rietveld job**. The plotter writes a job file next to
your data and shows a command, `/topasaid-build "…"`, with a copy button. Paste the command
into Claude: it builds the TOPAS `.inp` (quantitative-analysis rules), runs it, and the fit
can then be opened here. **Data file** is the pattern's own file unless you type another.  You can achieve the same result by typing equivalent instructions into Claude.

## 10. Style

- **Preset:** screen, journal-single (85 mm), journal-double (175 mm) or presentation; then
  adjust **Width** and **Height** (mm).
- **Text:** font and sizes in points; the title (blank shows the file name) and axis labels.
- **Lines and markers:** widths in points, shading transparency, the outline box.
- **Panels and hkl ticks:** one lane of ticks per phase or one shared lane; tick height and
  width; height of the difference panel.
- **Legend and pie:** positions and sizes.
- **Plot Colours:** observed, calculated, difference, background and outline. Phase colours
  are in Rietveld phases.

## 11. Saving and exporting

- **Export:** type a file name; its extension sets the format: `.png` (dpi below), `.svg`,
  `.jpg`, `.pdf` (vector, through Chrome or Edge in the background, ~30 s) or `.html`
  (interactive). Files are saved next to the data. **Export all models as PNG** writes one
  PNG per model in the Model list, next to each `.riet`.
- **Save settings** stores everything for this file (style, zoom, phases, colours, library
  entries) in `<name>_rplot.json` beside it; it is loaded next time you open the file, and
  used by `--export`. Keep the `.riet` and its `_rplot.json` to reproduce a figure exactly.
- **Save as my defaults** makes the current style and display choices the starting point for
  every plot.

## 12. Problems

| Problem | What to do |
|---|---|
| "not a .riet file (no RP_Pattern block first)" | The file was written by older macros: re-install `topasaid_macros.inc` in the TOPAS folder (1) and run TOPAS again |
| The `.riet` is not written | The output folder must exist; check the calls name the file (1) |
| The plot does not update | Check **auto-reload on change**, or press **Refresh**. Sequential refinements (`num_runs`) overwrite the file, so only the last run is shown |
| The browser shows an older plot | Another plotter is still running: each one takes the next free port, so use the address printed in the terminal, or stop the old one with Ctrl+C in its terminal |
| No library / search finds nothing | Set the Library folder (7) |
| No Score buttons | Install topas-search-match beside topas-inp-writer |
| Score and Add all are grey | Type a search first |
| Library lines in the wrong place | The pattern's wavelength must match the library's; a note on the plot warns when it does not |
| PDF export fails | It needs Chrome, Chromium or Edge; export `.svg` instead |
| The arrow keys do nothing | Click on the plot first, out of any text box |

The plotter needs Python with numpy, plotly and dash. For anything else, ask Claude.
