# TopasAId plotter: user manual

The TopasAId plotter draws TOPAS Rietveld, Pawley and Le Bail fits in your web browser:
observed, calculated and difference curves, hkl ticks, each phase's contribution, the
background, and the wt% of each phase in the legend and a pie chart. It redraws by itself
each time TOPAS finishes a run, and saves figures for papers and talks. It can also compare
several patterns in one plot (overlay, waterfall or a 2D surface map), plot refined values
through a series (trends), subtract the background of plain data files and write the result, overlay powder patterns from a structure library and, with the
topas-search-match skill installed, rank them against your data.

It is part of the topas-inp-writer skill for Claude. Claude can start it, set up your `.inp`
for it and explain anything here: ask it about "the TopasAId plotter".

**Contents:** 1 Getting your refinement ready · 2 Starting the plotter · 3 The screen ·
4 Mouse and keyboard · 5 Display · 6 Several patterns: overlay, waterfall, surface and trends ·
7 Rietveld phases · 8 PXRD library and peaks · 9 Scoring and search-match · 10 Run Rietveld ·
11 Style · 12 Saving and exporting · 13 Problems

## 1. Getting your refinement ready

The plotter reads a `.riet` file: a plain-text file written by TOPAS at the end of each run,
holding the pattern, the R values and every phase's curve, reflections, wt% and cell.

1. **Install the macros on first use.** The topas-editor TopasAId install copies
   `topasaid_macros.inc` into your TOPAS folder and includes it from `local.inc`. (By hand:
   copy `scripts/topasaid_macros.inc` from the skill to the TOPAS folder and add
   `#include topasaid_macros.inc` to `local.inc`).
2. **Add the calls to your `.inp`:** one after each `xdd`, and one in each phase:
3. **If you want the `.riet` in a subfolder,** create the folder yourself: TOPAS can't.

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
at it with library patterns or peak lists, for search match, or to compare and
background-subtract a set of measurements (6). An `.xye` file's third column is read as the
esd of each point; other files use counting statistics (√counts). The wavelength of a plain
pattern is `--wavelength` if you give it, else the one in a Bruker `.raw` header, else the
library's (a note in the status line says so).

## 2. Starting the plotter

From topas-editor: with the `.inp` (or a `.riet` or pattern) open, choose **TOpyAS → Plot
Rietveld and search-match**. The plotter starts in a terminal of its own, for the file you are
editing.

From a terminal, in any folder:

```
python <skill>/scripts/topasaid_plotter.py sample.riet
```

`<skill>` is the topas-inp-writer folder, usually
`C:\Users\<you>\.claude\skills\topas-inp-writer`. You can give
the `.inp` instead of the `.riet` (the plotter finds the files it writes), a pattern file, a
session saved with Save session… (`sample_topasaid.zip`, 12), or nothing (then use **Open…**). The plot opens in your browser at the address printed in the
terminal, `http://127.0.0.1:8050/` (or the next free port, 8051, … when another plotter is
running). The plotter runs in that terminal: **Ctrl+C** in it (or closing it) stops it. It
also stops by itself 3 minutes after its last browser tab is closed, so a forgotten plotter
does not keep running; reload the tab within that time and it carries on. `--idle-exit 10`
waits 10 minutes instead, `--idle-exit 0` keeps it running until Ctrl+C. A computer that
sleeps with the tab open does not count as the tab being closed.

If the `.inp` has not written its `.riet` files yet (no `Rietveld_Plot_` macros, or TOPAS not
run), the plotter shows `<inp name>.riet`, else `<inp name>.xy`, else the data file of the
first `xdd`, and says so in the terminal. Run TOPAS, then open the `.inp` again to see the fit.

You can also ask Claude to "plot this refinement".

Give several `.riet` (or pattern) files to open them together, as **Open…** with several: they
make up the Model list in the order given and the first is shown, so put the one to see first
at the front (`python <skill>/scripts/topasaid_plotter.py best.riet other.riet`).

Useful options: `--lib-dir DIR` (the library folder, see 8), `--wavelength Å` (for a plain
pattern without one), `--no-browser` (then open the printed address yourself), `--url-file FILE`
(writes the address to FILE, for a plotter started from a script). Figures without
the app: `--export fig.pdf` (or `.png`, `.svg`) and `--html fig.html` use the settings saved
for that file (12).

To follow a sequential refinement from the start, give its output folder instead of a file and
add `--rescan`: the plotter opens the folder as **Open folder…** does, with **auto-rescan on
change** ticked, so each fit joins the plot as TOPAS writes it (3). A folder with nothing in it
yet is watched until the first files appear. `--subfolders` ticks **include subfolders**.
`--trends` starts in the trends view (6); `--trends results.txt` plots that results file, which
may not exist yet, and the plots redraw as the run adds rows to it. For example:

```
python <skill>/scripts/topasaid_plotter.py riet_files --rescan --set view=waterfall
python <skill>/scripts/topasaid_plotter.py --trends results.txt --set tr_n=10
```

## 3. The screen

The plot fills most of the window. Along the top runs one bar; down the left edge, a column of
icons (the rail); beside it one panel of controls at a time, with the status area under it.

**The top bar**, from the left:

- **Models:** (with two or more files) a drop-down of the files opened together, else the
  `.riet` files in the same folder. A `.riet` is listed with its number of phases and Rwp; plain
  patterns (`.xy`, `.xye`, `.raw`) can be listed too. ◀ ▶ beside it step through them, keeping
  the zoom, phase choices and library entries, so you can compare runs with and without a phase,
  or before and after a change, by flicking between them. With one file open it reads **File:**
  and the file's name. Hover over the drop-down to see where the list came from.
- **Pattern** (a second drop-down with its own ◀ ▶), when the file holds more than one pattern
  (a refinement with several `xdd`, or a Bruker `.raw` with several ranges).
- **|◀** and **▶|** (two or more patterns): show the first or last pattern of the list.
- **✕ Delete this:** takes the pattern shown off the Model and pattern lists and shows the
  next one; with only one left it clears everything.
- **New** (the page icon): starts again. It empties the Model list and the plot, the library
  entries, peak lists and search, forgets the old list's ticks, scales and colours, resets the
  zoom, the X and Y range boxes and the waterfall step, and opens the Open / import panel.
  The files are never changed; the next Open fills the lists again.
- **Views:** on the right, **Single** (one pattern with its fit), **Overlay**, **Waterfall**,
  **Surface** and **Trends** (6). With one pattern open, Overlay, Waterfall and Surface are
  greyed out (there is nothing to compare). Changing the view opens the panel that sets it up
  (Multiple patterns, or Trends) when a panel is showing.

When the window is narrow, the TopasAId Plotter name is left out to make room.

**The rail** has one icon per panel: **Open / import**, **Display**, **Multiple patterns**,
**Peak search**, **Search match**, **Rietveld phases**, **Trends** and **Save / Export** at the
top; **Run Rietveld** and **Style settings** lower down; then the light / dark switch (◐) and
**Help**, which shows this manual beside the plot. The icon of the panel showing is marked on
its left, with a faint line above and below it. Click an icon to show its panel; click the
icon of the panel showing to hide the panel and give the plot the room. The plotter starts with
Display (Open / import when no file was given). Hover over any icon, button or box for a short
explanation.

**The status area**, under the panel, shows the newest message (a load, a search, an export);
hover over it to read a long one, click it to list the messages so far with their times (Esc
closes the list). While scoring runs (9), its progress bar, **Stop** and **Stop after this
round** are here too, in a box outlined in blue. With the panel hidden, a speech-bubble icon on the rail stands for the
status area: it is marked while a job runs, and a click opens the panel again.

Controls that do nothing in the view shown are greyed out: in overlay, waterfall and surface,
for example, Plot options (legend, pie, Rwp, ...), Rietveld phases' Show and
the library entries' drawing; in the single view, the Multiple patterns settings that only those
views use; the AsLS boxes when the background model is rolling. A greyed control still works
and keeps its value, so it can be set now (show the entries ticked, say) and takes effect on going
back to a view that uses it (hkl ticks in overlay and waterfall are set under Multiple patterns,
for instance).

**Open / import:** **Open…** picks a `.riet`, `.inp`, pattern, stick file or peak list
(Ctrl/Shift-click for several `.riet` or pattern files, which then make up the Model list); or
paste a file or folder path in the box beside it and press Enter. **Open folder…** lists
every `.riet` in a folder (and its subfolders if **include subfolders** is ticked; off by
default) under Model; a folder with no `.riet`
files lists its `.xy`, `.xye` and `.raw` patterns instead (files written by Write patterns as
shown, `*_manipulated.xye`, are left out unless there is nothing else). Files are sorted
naturally (`run2` before `run10`); at most 300 are listed. Both dialogs (and the Trends panel's
Browse… when no results file is set) start in the folder you last opened from, also after
New. Each open replaces the Model list,
unless **add to the Model list** is ticked (off by default): then Open, Open folder and a pasted
path add their files to the list already there, without duplicates, so fits from different
folders (the search-match stage, the final refinement and its working stages, say) can be
stepped through and overlaid together; Refresh then rereads them but does not rescan a folder.
Under **Keep up to date**, **Refresh** rereads the files (and rescans a folder opened with Open folder…); with
**auto-reload on change** ticked (the default) the plot updates by itself when TOPAS rewrites
the file shown.

**Rescan folder** adds the new files in the folder of the last **Open folder…** to the end of
the Model list, so a sequential refinement that writes one `.riet` per data set (such as the
variable temperature example) can be followed while TOPAS runs. It looks at the folder's top
level only (not its subfolders), and the file you are looking at stays shown. With
**auto-rescan on change** ticked (off by default) it does this by itself every 5 s, adding a
file once it has been unchanged for 2 s so that TOPAS has finished writing it. New patterns are
ticked under Multiple patterns, so overlay, waterfall and trends grow as the run goes. A
file you deleted from the list (its ✕, Delete this or Delete unticked) is not listed
again until you open the folder again. Nothing is redrawn while nothing new arrives, so the
plotter stays responsive; each new fit costs one read (about 40 ms for a 0.5 MB `.riet`).
Rescanning does nothing after Open… of a single file, or after New. With **add
to the Model list** ticked, the folder last opened with Open folder… is the one rescanned.
A folder with nothing in it yet (one a refinement is about to write to) can be opened too: the
status line says so, the plot shown stays, and the first files Rescan folder (or auto-rescan)
finds there become the Model list, the first of them shown.

**Open session…**, at the bottom of Open / import, opens a session saved with Save session…
(12).

Long patterns (synchrotron data with tens of thousands of points, for example) are sent to the
browser as the highest and lowest point of each pixel column of the plot, so they redraw
quickly and look the same. Zooming in redraws the zoomed range in full detail. In the single
view, points and crosses (Display → Observed) are always drawn in full; PDF and HTML exports
keep every point (12).

## 4. Mouse and keyboard

| Action | Does |
|---|---|
| Drag a box on the plot | zoom in |
| Double-click the plot | zoom back out to the whole pattern |
| Mouse wheel over the plot | pan x, a tenth of the range per notch (a trackpad scrolls smoothly): away from you moves to the left (x min smaller), towards you to the right. The axis moves at once in the page; the plot is redrawn properly (Y max, range boxes) when the wheel has been still for 0.3 s |
| Shift + mouse wheel | zoom x about the mouse: away from you narrower, towards you broader (the X boxes follow) |
| Middle-button drag (waterfall) | set the waterfall's y and x steps: the top pattern follows the mouse (pseudo 3D) |
| Hover over a point, tick or stick | its values: x, y; for an hkl tick or a stick (anywhere along it, not only its top), hkl, multiplicity, d, position and intensity; the mouse must be within a few pixels of a curve to show its values; in overlay and waterfall, the pattern's name. The line above the plot shows the x under the mouse as 2θ, d and Q together, whichever X axis is shown |
| Click two points (single view) | the line above the plot gives the difference between them in 2θ, d and Q (a third click starts again) |
| The ruler (the icon at the left of the line above the plot), then click two points | measure in any view (overlay, waterfall, surface too): while the ruler is on, clicks measure instead of selecting patterns, and the two points can be on different patterns, e.g. a peak's shift between them. Click the ruler again, or press Esc, to stop (Esc then keeps the selection) |
| Alt-click two points (Option-click on a Mac) | measure without the ruler, in any view |
| Click a pattern (overlay, waterfall) or a row of the surface map | show it (Model and Pattern switch to it; drawn highlighted) and select it alone in Multiple patterns, as a click on its row there |
| Shift-click a pattern or a surface row | select the block from the last one clicked to this one, in the order drawn |
| Ctrl-click a pattern or a surface row | add it to the selection, or take it out if it is selected (6) |
| Right-click a pattern (overlay, waterfall, surface) | untick it (tick it again in Multiple patterns) |
| Click a legend entry | hide or show that curve (for a phase: its curve, ticks and sticks) |
| ← / → | previous / next model; with only one model, the previous / next pattern (Pattern), else library entry |
| Shift + ← / → | previous / next library entry |

In overlay and waterfall, ← / → move the thick (current) pattern through the list. The arrow
keys work unless the cursor is in a text box: click on the plot first.

**On a Mac** use Cmd where this manual says Ctrl (Cmd-click selects) and Option for Alt
(Option-click measures); Ctrl-click, or a two-finger click on a trackpad, is a right-click there
and unticks.

## 5. Display

The **Display** panel:

- **X axis:** native (2θ or TOF), d, or Q.
- **Y scale:** linear, square root or log. **Y max = Yobs max in view** (on by default)
  rescales y each time you zoom.
- **Observed:** points, crosses, line or off.
- **Background:** included in the curves, or subtracted from them. For a fit this is the
  background TOPAS refined (Ycalc minus the phases). A plain data file has none, so the
  plotter estimates one, as **Bkg model** says:
  - **AsLS** (the default): asymmetric least squares, a smooth curve kept under the peaks.
    **smooth** (default 4°) is the shortest wiggle, in degrees of x, the curve can follow:
    larger is stiffer. **p** (default 0.01) is how far it is kept under the data: 0.001 lower,
    0.1 rides up into the peaks. About 4° suits most lab patterns: 2° rides into clusters of
    peaks, 8° misses a steep rise at low angle.
  - **rolling:** the 10th percentile of the data in a 2° window (what the peak search uses).
    The AsLS boxes are greyed out then.

  Tick **bkg** under Plot options to see the estimate, then choose **subtract**. One setting
  serves every pattern, so tune it on one pattern in the single view, then switch to overlay
  or waterfall (6) or write the result (12). The library scoring (9) uses its own background
  and is not changed by this setting.
- **Plot options:** calculated curve, difference, background, legend, obs/calc/diff in the
  legend, wt% pie, Rwp and GoF, formula subscripts (`Ca3(PO4)2` → Ca₃(PO₄)₂) and cumulative χ²
  (where in the pattern the misfit builds up).
- **Difference:** Yobs − Ycalc, or Δ/σ with ±3σ guide lines.
- **Magnify:** multiplies everything above a chosen x by a factor, to show weak high-angle
  peaks; leave x blank to turn it off.
- **X range / Y range:** type limits, or leave blank for automatic. A mouse zoom fills the X
  boxes.

## 6. Several patterns: overlay, waterfall, surface and trends

Open several files together (**Open…** with Ctrl/Shift, or **Open folder…**), or a file with
several patterns (several `xdd`, or a multi-range `.raw`). They can be `.riet` fits, plain
patterns, or a mix. The **Views:** buttons on the right of the top bar then pick:

- **Single:** the pattern Model and Pattern show, with its fit, as in the rest of this manual;
- **Overlay:** the ticked patterns on one set of axes, each in its own colour;
- **Waterfall:** the same, each pattern stepped up from the one before (the first at the
  bottom). The y axis has no numbers, since counts cannot be read across offset patterns;
- **Surface:** a 2D map: x across, one row per ticked pattern (the first at the bottom), the
  intensity as colour, with a colour bar. It shows at a glance where peaks appear, move or
  vanish through a series. The rows are named when they fit, else numbered. Use the Y scale
  (square root or log) to bring out weak peaks. **Colour palette** picks the colour scale (viridis
  unless a series is chosen), and **hkl ticks** (shown pattern) puts the current pattern's
  reflections in lanes on top of the map. Show, Ycalc colour, Waterfall step and Names do not
  apply.

  **Zooming the map picks patterns.** A box drawn on the map zooms x as usual and also ticks
  just the patterns whose rows it covers (the others are unticked in Multiple patterns),
  so the map then shows only those. Zoom again to narrow further. Switch to overlay or waterfall
  and they show the same patterns at the same x zoom. Double-click the map to zoom out: the
  patterns the zoom unticked are ticked again. Tick all or Untick all makes the current ticks
  the new starting point.
- **Trends:** a grid of small plots of refined values through the series (Rwp, wt%, cell,
  volume, ...), from the ticked fits or from a results file such as `results.txt`. They are set
  up in the **Trends** panel (below).

The pattern Model and Pattern show is the current one: it is drawn thicker and on top (in
surface: its row is outlined), and its row in the list is highlighted. ◀ ▶ (or ← / →) move it through the list.

The **Multiple patterns** panel lists one row per pattern: a tick box
(draw it or not), its colour, its name (hover for the file), a scale factor (1 = as
measured) and a **✕** that takes it off this list and the Model list (the file is not
changed; a selected row's ✕ removes every selected row). The entries list of Search match has
rows of the same kind (8). **Tick all**, **Untick all** and **Delete unticked**
(removes the unticked patterns). **Tick 1 in** *n* (default 2) ticks the first row and every
*n*th after it and unticks the rows between, over the whole list; when two or more rows are
selected (Shift-click a block), it works on the selection only and leaves the other rows as
they are. It follows the list as shown, so a long series can be thinned quickly. When a
list is opened, at most 100 patterns are ticked; you can tick more, but the plot may then be
slow.

**Selecting rows**, as in a file list: click a row's name to show that pattern and select it;
**Shift-click** selects the block from there, **Ctrl-click** (Cmd-click on a Mac) adds or
removes one row; **Esc** clears the selection; **Invert selection** (or **Ctrl+I**, Cmd+I on a
Mac, with the mouse over the list) selects the rows that were not selected. Ticking or
unticking the box of a selected row does the same to every selected row, and a selected row's
✕ removes every selected row: to keep a few of many, select them, invert, then untick or ✕. Clicks on the plot select the same way: click, Shift-click
and Ctrl-click a curve or a surface row (4). In surface, the selected rows are outlined with
dashed boxes.

**Colours of your own:** click a row's colour box to pick its colour in the browser's colour
picker (a selected row: every selected row), or select rows and press **Colour selected…**.
**Auto colours** gives the selected rows (or every row, when none is selected) the Colour
palette's again. Overlay and waterfall draw the picked colours as lines; surface can shade them
(Surface shading, below). The single view uses a pattern's picked colour for its observed data too
(Ycalc, the difference and the background keep Style's colours); a pattern on auto colours
uses Style's Observed colour there. Save all models as PNG does the same for each file. Picked colours are
not kept by Save settings; Save session… keeps them (12).

**grey all but shown and selected** (beside Auto colours) greys every pattern except the one
shown and the ones selected, so they stand out:

- overlay and waterfall: the pattern shown and the selected patterns (Shift-click a block or
  Ctrl-click, in the list or on the plot) drawn as in the single view, Yobs in Style's Observed
  colour and Ycalc in its Calculated colour (blue and red); none is drawn thicker, the colours
  mark them. Every other pattern is pale grey, its Ycalc too. Ycalc colour and Colour palette have
  no effect here while it is on.
- surface: the shown row and the selected rows in the Colour palette (viridis unless a series is
  picked), every other row on a dull grey scale, on the same intensity scale.

Click another pattern (or step with ◀ ▶ and the arrow keys) and the highlight follows; Esc clears
the selection. Colours picked in the list still apply. Exports draw what the plot shows.

- **Show:** Yobs, or Yobs + Ycalc (a fit's calculated curve as a solid line; the default). A plain
  pattern has no Ycalc, so it shows Yobs either way.
- **Ycalc colour:** red (Style's Calculated colour; red is then left out of the patterns'
  colours), or the pattern's own colour.
- **Colour palette:** **auto** (distinct colours up to 9 patterns, 10 when Ycalc is not red, then a
  series), **distinct**, or a series that runs from one end of a scale to the other in list
  order: viridis (purple-green), cividis (blue-yellow, colour-blind safe), plasma
  (blue-orange), blues or greys. A series suits patterns in order, such as a temperature run.
- **hkl ticks:** **off** (the default: quicker and tidier with many patterns); **auto** (each
  in waterfall, off in overlay and surface); **shown pattern** (the current pattern's phases, in lanes under the
  plot, chosen in Rietveld phases); or **each** (waterfall only: every fit's ticks in a short
  lane just under its own pattern, as TOPAS draws them; Style's hkl tick height sets the
  lane height). Rietveld phases' **Include and colour** apply to these ticks in every pattern:
  a phase unticked there is left out (a phase the shown pattern does not have stays in), and
  its colour is used for it in every pattern.
- **Surface shading:** **picked colours** lays a see-through band in each row's picked colour
  over the map, so groups of patterns (a phase region, a temperature range) stand out; rows on
  auto colours are not shaded. **opacity** 0–1 (default 0.3).
- **Normalise:** none; **max** (every pattern given the same highest point); **mean** (the same
  mean intensity). Normalising comes after background subtraction and before the row's scale
  factor.
- **Waterfall step:** y, the gap between neighbours in % of the tallest pattern (default 10); x,
  how far each pattern sits right of the one below, in % of the whole x range (default 0;
  negative: left), for a pseudo-3D look. The x range widens to keep every pattern whole (not
  when zoomed or typed), and the hover and cursor readout give each pattern's true x. **Dragging
  with the middle mouse button** (the wheel held down) on the plot sets both: the top pattern
  follows the mouse, the readout above the plot shows the steps, and the patterns slide in the
  page as you drag (quick even with many patterns); the plot is redrawn properly when you let go
  (a few tenths of a second, longer for very many patterns). A plain drag still zooms.
- **Names:** **auto** (a legend in overlay, at the right-hand end of each pattern in
  waterfall), legend, at right, or off.

**Series** (for a temperature, time or composition run):

- **Order by:** **list order**, or the **first** or **last number** in each file name
  (`run_300K_0012.xye`: 300 first, 12 last). With a number, the patterns are drawn in its
  order. The waterfall steps and the surface rows are spaced by it (so a run with a gap shows
  the gap). If any file name has no number, list order is used and the note above the list
  says so.
- **Its name:** the axis title for the number, e.g. `T (K)` (also used by trends when a plot's X
  is the first or last number).

From Display, the X axis, Y scale, Observed, Background (and Bkg model), Magnify and
the ranges apply here too. Patterns measured at different wavelengths are drawn on 2θ with a
note: choose X axis d or Q to compare peak positions. The difference curve, phase
contributions, pie, Rwp, library entries and scoring belong to the single view.

### Trends

Pick **Trends** under Views:, then set it up in the **Trends** panel (it opens when you
pick the view, if a panel is showing). It shows a grid of small plots, 2 × 2 to start, that redraws as TOPAS writes
new results, so a sequential refinement can be watched while it runs.

Trends also work with nothing open (start the plotter with no file, or New):
the Trends view can still be picked and reads a results file, whatever **plot from a file** says.
With no `.inp` to look beside, type the file's path or use **Browse…** to pick it.

- **common x axis** (on): every plot uses plot 1's X, the other X boxes are greyed out, and
  zooming x in one plot zooms them all.
- **plot from a file** (off): unticked, the values come from the `.riet` files ticked under
  Multiple patterns; ticked, from the columns of a results file. The path box left blank
  means `results.txt` next to the `.inp` (the folder of the `.riet` files, or the one above it);
  type a path or use **Browse…** for another. The status area says which file is used and how
  many rows it has. With **auto-reload on change** ticked (Open / import, on by default) the
  plots redraw when the file changes, so the rows a sequential run appends appear as it goes.
- **Plots** (default 4, up to 24) and **per row** (default 2, 1 to 6). Each row of plots is
  half the Style height, so more rows make a taller figure.
- One row of settings per plot, numbered as the small number in each plot's corner:
  - **X:** data set order (row order for a file), the first or last number in the file name, Rwp
    or GoF; for a file, any of its numeric columns.
  - **y1** (left axis) and **y2** (right axis, dashed lines with open markers; empty at start):
    one or more values each. From `.riet` files: Rwp, GoF, Rexp, Rp, parameters, and per phase
    wt%, a, b, c, α, β, γ, volume, R_Bragg and density (one line per phase in its phase colour;
    a phase unticked under Rietveld phases is left out). From a file: every numeric column whose
    name does not contain "esd".
  - **÷ first:** divide each line by its first value along x (esds too), to compare relative
    changes; the axis title adds "÷ first".
  - **show esds:** error bars. In a results file a value's esd is the column to its right when
    that column's name contains "esd"; in `.riet` files wt%, cell and volume have esds. TOPAS
    writes esds only when the `.inp` has `do_errors`; without it they are all 0 and no bars show.
- Defaults: from `.riet` files Rwp, R_Bragg, volume and wt%; from a file Temperature, r_wp, gof
  and every column starting `perc`, then columns not yet used. Switching between the two sources
  resets every plot to that source's defaults.
- A dotted line marks the current pattern. **Click a point** to make its file the Model shown,
  then pick Single under Views: to see that fit. For a results file this works when a row names
  the `.riet` file (as `filename_reel` does in the Durham sequential files).
- A sequential (`num_runs`) refinement writes one `.riet` per run only when each run's file name
  differs, e.g. `macro rietFileName { riet_files/##File_Name(Run_Number)##_##Range_Num(Run_Number)##.riet }`
  used in every `Rietveld_Plot_` call; open that folder with **Open folder…** and tick
  **auto-rescan on change**, or start the plotter with `riet_files --rescan --trends` (2).

## 7. Rietveld phases

- **Show:** hkl ticks (a lane of reflection marks per phase under the pattern) and sticks
  (a line from the background to the phase's own calculated peak at each reflection).
- **Stick height** (greyed out unless sticks are ticked under Show): sticks reach the top of
  the phase's calculated peak (*peak top*), or are proportional to each reflection's intensity
  (*I_after_scale_pks*).
- **Phases as:** each phase's calculated curve as lines, lines with shading, shading only,
  stacked (largest wt% at the bottom) with or without lines, or none.
- **Include and colour:** a list like the pattern list (6): one row per phase with a tick box,
  a colour box and its wt% (no scale box or ✕). Untick a phase to leave it out of the plot (it
  stays in the legend and the pie); click its colour box to pick a colour. Selecting rows
  (Shift-click, Ctrl-click) and ticking or colouring a selected row sets them all.

## 8. PXRD library and peaks

Two panels draw other patterns over yours: **Search match** (entries of a structure library,
and stick files) and **Peak search** (peak lists). They are drawn only; they are never part of
the fit, the background or the wt%. Both kinds share one entries list, in Search match: a row
is drawn while it is ticked or highlighted. **show the entries** (under Draw entries) hides or
draws them all without changing the list; **Clear entries** and **Clear peaks** take one kind
off the list.

The Search match panel does four things, as numbered steps from the top down:

1. **Library:** the folder holding `pxrd_library.sqlite`, built by the topas-search-match
   skill from COD and your own CIF files. Type the folder in the box, or press **Select
   database** to pick the `pxrd_library.sqlite` file (its folder goes in the box).
   `--lib-dir` fills the box at start. **Set as default** remembers the folder for every plot
   (in `.topas_rplot_defaults.json` in your home folder). A blank box uses that default, else
   the `TOPAS_SEARCH_LIB` environment variable, else `topasaid\pxrd_library` in your home
   folder. The first time the panel is shown, the plotter starts reading the library's
   catalogue in the background, so the first search, which would otherwise wait for it (about
   15 s for a large library), is quick by the time the chemistry is typed. Nothing is read at
   start, so a session that never searches pays nothing.
2. **Set search chemistry:** type in the box (hover over it for a reminder of the forms
   below). Half a second after you stop typing, the line under it says "looking for chemistry
   matches (n s)…", the seconds counting up, then how many were found, and the matches fill the
   ticked list below it (the first 200; it scrolls). Tick the ones you want. Matches already in
   the entries list are greyed and marked "listed". With **exclude organics** ticked (the
   default), organic entries are left out of the matches and their count, and so of Add all and
   Score+add; the line says how many were left out.
3. **Add or score the chemistry matches:** **Add selected** adds the ticked matches to the
   entries list, **Add all** every match listed. **Score+add** and **More rounds** score them
   and add the best instead (9).
4. **View/select entries:** the entries list and its buttons (below).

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

**Entries list:** each entry is a row like those of the pattern list (6): a tick box, a colour
box, its name (and score, after scoring), a scale box (1 = as found) and a **✕** that takes it
off the list (a selected row's ✕: every selected row; the library is not changed). Click the
colour box to pick the entry's colour (for every selected row when that row is selected);
**Auto colours** puts every entry back on the default sequence, which continues the refined
phases' colours in list order, so an entry keeps its colour whichever others are ticked.
Picked entry colours are saved with Save settings. At most 200 rows are
shown; ◀ ▶ still step through the rest. Click a row to highlight that entry; Shift-click,
Ctrl-click, Esc and Invert selection (Ctrl+I) select rows as in the pattern list (6), and ticking a selected row's box
ticks every selected row.

- The **highlighted** entry (◀ ▶, or Shift + ←/→; the box between them gives its number)
  is drawn with its strongest line half-way
  up the view whatever you zoom to (**Highlighted**, % of the view, under Draw entries changes
  this; 0 draws it at its own scale), so you can step through candidates and see at once
  whether their lines fall on your peaks.
- **Ticked** entries stay drawn at their own scale (matched to your data's peak heights)
  times the number in the box beside them.
- **Tick all**, **Untick all**, **Delete unticked** (removes rows; the library is not
  changed), **Clear entries** (keeps the peak lists), **Invert selection**, **Auto colours**.
- Under **Draw entries:** **show the entries**, **Highlighted**, **Min rel. I** (hides weak
  lines), **Draw entries as** sticks, hkl ticks or both, and **Stick lines** solid or dashed
  (only the sticks: hkl ticks stay solid).

**Peak lists (Peak search):** **Find peaks** runs a peak search on the pattern shown
(threshold in σ beside it; default 5) and writes `<name>_peaks.txt` next to the data file.
**File…** and **Folder…** add peak lists you already have. Either way the lists join the
entries list ticked, so they are drawn; untick them there to hide them; **Clear peaks** takes them all off
the list (the files are kept). Peaks found in your own pattern are
drawn at their measured heights. With **label peak positions** ticked (the default), each peak's
position is written at the top of its stick, in the list's colour; where labels would overlap,
only the stronger peak's is shown (zoom in for the others, or hover a stick).

Stick files (`h k l m d 2Th I` columns, as written by TOPAS's `Create_hklm_d_Th2_Ip_file`) can
be opened like library entries.

## 9. Scoring and search-match

With the **topas-search-match** skill installed beside topas-inp-writer, more buttons
appear in Search match. They run that skill's screen: a fast Python comparison of library
patterns with your peaks, with no TOPAS run.

- **Score+add** (step 3) finds the peaks (threshold under Peak search), scores the ticked
  matches (none ticked: every match of the search, also those past the list's 200) and adds the best **List best** groups (default 50)
  to the entries list. The peak list goes to the top, unticked, and the best match is
  highlighted, so the peaks are not drawn until you tick them. With **exclude organics** ticked (the default), entries whose formula
  has carbon and hydrogen are left out of it; the status area says how many.
- **More rounds** (step 3), after a scoring run, goes on from it without starting again: the
  ticked entries count as found (their peaks are explained first, in list order), then
  **Rounds** more rounds look for further phases among the same matches. Untick a doubtful
  pick, or tick a phase you know is there, before pressing it.
- **Score entries** (step 4) scores just the entries in the list.

Afterwards the list is ordered best first, and the entries that together explain the
pattern are ticked: the screen picks the best match, removes the peaks it explains, and
repeats for **Rounds** rounds (default 3). More rounds can find weaker phases, but also pick
chance matches. Each row shows a score, up to about 1 (a perfect match); hover over it for the
lines matched and missing and the cell shift. Entries with the same structure and lines
("look-alikes", e.g. the same phase from several CIFs) are grouped: Score+add lists the best
of each group and names the others in its hover; **Delete look-alikes** keeps only the best of
each group in the list. **Clear scores** removes the scores (the order and ticks stay).

Scoring runs in the background, with its progress in the status area under the panel (3).
**Stop** ends it and leaves the list as it was; **Stop after this round** ends it after the
round going on and keeps the phases picked so far (ticked, best first, with scores), as if
Rounds had been that number. Expect 5–30 s per 1000 entries, depending on the computer; a
search of your chemistry (e.g. `Zn-V-O`) usually takes a few seconds, the whole library (`*`)
about a minute.

**quick search** (step 3, under List best and Rounds; off by default) is for searching the whole
database: the screen first ranks every entry with a rough score and scores properly only the
best of them. With tens of thousands of entries it is 4–12 times faster. The phases picked in
the rounds were the same as without it in every test; the wide-cell pass (phases whose cell
is further from the library's) sometimes picks a weaker match. Below about 1000 entries it
makes no difference. More rounds repeats a run as it was, quick search or not.

**The score is a screen, not an identification.** A high score means the lines are in the
right places, not that the phase is there; chance matches happen, especially in a search
with no chemistry. TOPAS decides: tick the candidates and use Run Rietveld (10), or ask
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

## 10. Run Rietveld

Tick the library entries you want to refine, choose the **Instrument** and **Slits** that
measured the pattern, and press **Write Rietveld job**. The plotter writes a job file next to
your data and shows a command, `/topasaid-build "…"`, with a copy button. Paste the command
into Claude: it builds the TOPAS `.inp` (quantitative-analysis rules), runs it, and the fit
can then be opened here. **Data file** is the pattern's own file unless you type another.  You can achieve the same result by typing equivalent instructions into Claude.

## 11. Style

The **Style settings** panel:

- **Dark theme:** light (the default) or dark, for the plot and the whole page; the rail's ◐
  icon switches it too. In dark, the built-in colours too dark to see on it (the blue Yobs, the
  black outline, some phase colours) are drawn lighter; a colour you typed yourself is used as
  it is. Exports stay light unless **export dark** is ticked (12). Saved with **Save as my
  defaults**.
- **Preset:** screen, journal-single (85 mm), journal-double (175 mm) or presentation; then
  adjust **Size**, width × height in mm.
- **Text:** font and sizes in points; the title (blank shows the file name, unless **file name
  as title when blank** is unticked) and axis labels.
- **Lines and markers:** widths in points, shading transparency, the outline box.
- **Panels and hkl ticks:** one lane of ticks per phase or one shared lane; tick height and
  width; height of the difference panel.
- **Legend and pie:** positions and sizes.
- **Plot Colours:** observed, calculated, difference, background and outline. Phase colours
  are in Rietveld phases; pattern colours in overlay and waterfall are in Multiple pattern
  options.

## 12. Saving and exporting

The **Save / Export** panel has four groups: Plots, Patterns, Settings and Session.

**Settings**

- **Save settings** stores everything for this file (style, zoom, phases, colours, library
  entries, background settings) in `<name>_rplot.json` beside it; it is loaded next time you
  open the file, and used by `--export`. Keep the `.riet` and its `_rplot.json` to reproduce a
  figure exactly. The pattern list of overlay and waterfall (which files, ticks, scales) is not
  saved: Save session… keeps it.
- **Save as my defaults** makes the current style and display choices the starting point for
  every plot.

**Plots**

- **File** and **Save:** type a file name, or press **Save as…** to choose a folder and name
  in a dialog (the path goes into the File box; press Save to write it). The extension sets
  the format: `.png` (dpi beside the buttons), `.svg`, `.jpg`, `.pdf` (vector, through Chrome or Edge in the
  background, ~30 s) or `.html` (interactive). A bare name is saved next to the data. Save
  saves the view shown: single, overlay, waterfall or surface. `.png`, `.svg` and `.jpg` are drawn by the browser from the plot on
  screen; `.pdf` and `.html` are drawn again with every data point, so an HTML file can be
  zoomed into in full detail. **Save all models as PNG** writes one PNG per file in the Model
  list (`.riet` or pattern), in the single view, next to each file.
- **Show at export size:** off (the default), the plot fills the space beside the panel and is
  redrawn when the window changes; on, it is drawn at Style's Width × Height, as it will be
  exported (scroll to see it all). Exports always use Width × Height.
- **export dark (dark theme only):** with Theme dark, exports are normally drawn light (white
  background, the usual colours), as journals and most slides need. Tick this to export them
  dark, as on screen. With Theme light it does nothing.

**Patterns**

- **Write patterns as shown** writes the pattern shown (in overlay, waterfall and surface: every
  ticked pattern) as `<name>_manipulated.xye` next to its data file, one file per pattern: x,
  intensity and esd, with the background subtracted (when Background is set to subtract) and
  normalised and scaled as on screen. The waterfall step and Magnify are not applied. The esd
  is the file's own (an `.xye`'s third column) or √counts, times the same factors. x is 2θ
  unless **x in the units shown** is ticked (then d or Q, as the X axis shows). Header lines
  (the source, the background method and its settings, the factors) start with `'`, TOPAS's
  comment mark, so TOPAS reads the file as it is. An existing `_manipulated.xye` of the same
  name is replaced. A pattern that was itself read from a `_manipulated.xye` is not written
  (it would overwrite its own source): rename that file first.

**Session**

- **Save session…** saves everything loaded in one zip, `<name>_topasaid.zip` by default: the
  Model list's files and the one shown, the settings, the Multiple patterns ticks, scales and
  colours, the entries list with its ticks, scales, colours and scores, its stick files and
  peak lists, the Trends results file, the `.inp` shown (for reference), and the panel open.
  Send the zip to a colleague, or keep it with your notes, to come back to the plot as it was.
- **include the library entries as sticks** (on by default) also stores each library entry's
  lines as a stick file, so the entries are drawn on a computer without your library (where the
  library has them, it is used as usual).
- **Open session…** (Open / import), or the zip given to
  **Open…**, the path box or the command line, opens it again. The zip is unpacked into a
  folder of the same name beside it (`sample_topasaid\`; `sample_topasaid_2\` when that
  folder holds a different session, a temporary folder when the zip's folder cannot be written
  to), and the page reloads to show the session. The unpacked files are copies: refresh and
  auto-reload follow them, not your originals.

## 13. Problems

| Problem | What to do |
|---|---|
| "not a .riet file (no RP_Pattern block first)" | The file was written by older macros: re-install `topasaid_macros.inc` in the TOPAS folder (1) and run TOPAS again |
| The `.riet` is not written | The output folder must exist; check the calls name the file (1) |
| The plot does not update | Check **auto-reload on change**, or press **Refresh**. Sequential refinements (`num_runs`) overwrite the file, so only the last run is shown, unless each run writes its own `.riet`: then Open folder… and **Rescan folder** / **auto-rescan on change** (3) |
| The browser shows an older plot | Another plotter is still running: each one takes the next free port, so use the address printed in the terminal, or stop the old one with Ctrl+C in its terminal (or close its tab: it stops 3 minutes later) |
| Overlay, Waterfall and Surface are grey | They need two or more patterns: open several files or a folder, or a file with several patterns (6) |
| Overlay or waterfall is slow | Untick patterns: more than about 100 slow the browser |
| A long pattern looks coarse for a moment after zooming | The plot redraws the zoomed range in full detail a moment later (3) |
| The subtracted background rides into the peaks or misses a rising edge | Change **smooth** under Display → Bkg model (AsLS): larger is stiffer (5) |
| No library / search finds nothing | Set the library: Search match, step 1 (8) |
| No Score+add or Score entries buttons | Install topas-search-match beside topas-inp-writer |
| Add selected, Add all and Score+add are grey | Set a chemistry first |
| Library lines in the wrong place | The pattern's wavelength must match the library's; a note on the plot warns when it does not. For a plain pattern without a wavelength in its file, give `--wavelength` |
| PDF export fails | It needs Chrome, Chromium or Edge; export `.svg` instead |
| The arrow keys do nothing | Click on the plot first, out of any text box |
| Open…, Open folder… or Save as… says there is no file dialog | The dialogs need Python's Tk (on Linux: the `python3-tk` package). Paste the path in the box beside the button instead (a session zip too); Save session… needs the dialog |

The plotter needs Python 3.11 or later (3.10 with the `tomli` package) with numpy, scipy (the
background of plain data files and the peak search), plotly, dash and
dash-bootstrap-components (2.x); Chrome, Chromium or Edge
for PDF export; Pillow, if installed, writes the dpi into JPG exports. For anything else, ask
Claude.
