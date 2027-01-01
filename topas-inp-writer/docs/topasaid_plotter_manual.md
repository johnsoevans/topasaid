# TopasAId plotter: user manual

The TopasAId plotter shows TOPAS Rietveld, Pawley and Le Bail fits in your web browser: the
observed, calculated and difference curves, hkl ticks, each phase's contribution, the
background, and each phase's wt% in the legend and a pie chart. It redraws by itself each time
TOPAS finishes a run, and saves figures for papers and talks. It can also:

- compare several patterns in one plot: overlaid, as a waterfall or as a 2D surface map;
- plot refined values through a series (trends);
- subtract the background of plain data files and write the result;
- label peaks by clicking them;
- draw powder patterns from a structure library over your data and, with the
  topas-search-match skill installed, rank them against it.

It is part of the topas-inp-writer skill for Claude. Claude can start it, set up your `.inp`
for it and explain anything in this manual: ask it about "the TopasAId plotter".

**How this manual is arranged.** Sections 1–4 cover getting started, the screen and the mouse.
Sections 5–14 describe the panels, one section each, in the order of the icons down the left
edge of the screen. **Help** opens the manual at the section for the panel that is open. A
number in brackets, such as (8), points to a section.

**Contents:** 1 Getting your refinement ready · 2 Starting the plotter · 3 The screen ·
4 Mouse and keyboard · 5 Open / import · 6 Display and style · 7 Manipulate pattern · 8 Multiple patterns: overlay, waterfall
and surface · 9 Peak search and labels · 10 Search Match and Entries · 11 Trends ·
12 Save / Export · 13 Rietveld set up · 14 Settings · 15 Problems

## 1. Getting your refinement ready

The plotter reads a `.riet` file. TOPAS writes it at the end of each run: a plain-text file
holding the pattern, the R values and every phase's curve, reflections, wt% and cell. To have
TOPAS write it:

1. **Install the macros (once).** The TopasAId install in topas-editor copies
   `topasaid_macros.inc` into your TOPAS folder and includes it from `local.inc`. To do it by
   hand, copy `scripts/topasaid_macros.inc` from the skill into the TOPAS folder and add
   `#include topasaid_macros.inc` to `local.inc`.
2. **Add the calls to your `.inp`:** one after each `xdd` and one in each phase.

   ```
   xdd "sample.xy"
      Rietveld_Plot_Pattern("sample.riet")
      str
         phase_name "Corundum"
         Rietveld_Plot_Str("sample.riet")
   ```

   In an `hkl_Is` phase use `Rietveld_Plot_hkl`; in an `xo_Is` or `d_Is` phase use
   `Rietveld_Plot_Phase`. Every call of one `xdd` names the same file; each `xdd` gets its own.
   Claude adds these lines for you if you ask.
3. **To write the `.riet` into a subfolder,** create the folder first: TOPAS can't.

**Plain patterns.** You can also open a pattern with no refinement (`.xy`, `.xye` or Bruker
`.raw`): to look at it beside library patterns or peak lists, for search match, or to compare
a set of measurements and subtract their background (7).

- The third column of an `.xye` file is read as each point's esd; other files use counting
  statistics (√counts).
- The wavelength of a plain pattern is `--wavelength` if you give it (2), else the one in a
  Bruker `.raw` header, else the library's (a note in the status line says so).

## 2. Starting the plotter

- **From topas-editor:** with the `.inp` (or a `.riet` or pattern) open, choose **TOpyAS →
  Plot Rietveld and search-match**. The plotter starts in a terminal of its own, for the file
  you are editing.
- **From Claude:** ask it to "plot this refinement".
- **From a terminal,** in any folder:

  ```
  python <skill>/scripts/topasaid_plotter.py sample.riet
  ```

  `<skill>` is the topas-inp-writer folder, usually
  `C:\Users\<you>\.claude\skills\topas-inp-writer`.

Instead of the `.riet` you can give:

- the `.inp` (the plotter finds the files it writes);
- a pattern file;
- several `.riet` or pattern files: they make up the Model list in the order given, as with
  **Open…**, and the first is shown, so put the one to see first at the front
  (`python <skill>/scripts/topasaid_plotter.py best.riet other.riet`);
- a session saved with Save session… (`sample_topasaid.zip`, 12);
- a folder (below);
- nothing: then use **Open…** (5).

The plot opens in your browser at the address printed in the terminal,
`http://127.0.0.1:8050/`, or the next free port (8051, …) when another plotter is running.

If the `.inp` has not written its `.riet` files yet (no `Rietveld_Plot_` macros, or TOPAS not
run), the plotter shows `<inp name>.riet`, else `<inp name>.xy`, else the data file of the
first `xdd`, and says so in the terminal. Run TOPAS, then open the `.inp` again to see the fit.

**Stopping it.** The plotter runs in its terminal: press **Ctrl+C** there, or close the
terminal. It also stops by itself 3 minutes after its last browser tab is closed, so a
forgotten plotter does not keep running; reload the tab within that time and it carries on. A
computer that sleeps with the tab open does not count as the tab being closed.

**Following a sequential refinement.** Give its output folder instead of a file and add
`--rescan`. The plotter opens the folder as **Open folder…** does, with **auto-rescan on
change** ticked, so each fit joins the plot as TOPAS writes it (5). A folder with nothing in it
yet is watched until the first files appear. For example:

```
python <skill>/scripts/topasaid_plotter.py riet_files --rescan --set view=waterfall
python <skill>/scripts/topasaid_plotter.py --trends results.txt --set tr_n=10
```

**Useful options:**

| Option | Does |
|---|---|
| `--lib-dir FILE` | the structure library to use (10) |
| `--wavelength Å` | the wavelength of a plain pattern that has none in its file |
| `--no-browser` | does not open the browser: open the printed address yourself |
| `--url-file FILE` | writes the address to FILE, for a plotter started from a script |
| `--idle-exit N` | stops N minutes after the last tab is closed (default 3); `0` keeps it running until Ctrl+C |
| `--rescan` | with a folder: ticks **auto-rescan on change** (above) |
| `--subfolders` | with a folder: ticks **include subfolders** |
| `--trends` | starts in the trends view (11); `--trends results.txt` plots that results file, which may not exist yet, and redraws as the run adds rows to it |
| `--set NAME=VALUE` | starts with a setting changed, e.g. `view=waterfall` |
| `--export fig.pdf` (or `.png`, `.svg`), `--html fig.html` | writes the figure without the app, using the settings saved for that file (12) |

## 3. The screen

The plot fills most of the window. Along the top runs one bar; down the left edge, a column of
icons (the rail); beside it, one panel of controls at a time, with the status area under it.

### The top bar

From the left:

- **Models:** (with two or more files) a drop-down of the files opened together, else the
  `.riet` files in the same folder. A `.riet` is listed with its number of phases and Rwp;
  plain patterns (`.xy`, `.xye`, `.raw`) can be listed too. ◀ ▶ beside it step through them,
  keeping the zoom, phase choices and library entries, so you can compare runs (with and
  without a phase, or before and after a change) by flicking between them. With one file open
  it reads **File:** and the file's name. Hover over the drop-down to see where the list came
  from.
- **Pattern** (a second drop-down with its own ◀ ▶), when the file holds more than one pattern
  (a refinement with several `xdd`, or a Bruker `.raw` with several ranges).
- **|◀** and **▶|** (with two or more patterns): show the first or last pattern of the list.
- **✕ Delete this:** takes the pattern shown off the Model and pattern lists and shows the
  next one; with only one left it clears everything.
- **New** (the page icon): starts again. It empties the Model list and the plot, the library
  entries, peak lists, labels and search; forgets the old list's ticks, scales and colours; resets the
  zoom, the X and Y range boxes and the waterfall step; and opens the Open / import panel. The
  files are never changed; the next Open fills the lists again.
- **The view tabs**, on the right, pick what the plot shows:
  - **Single:** the pattern chosen by Model and Pattern, with its fit;
  - **Overlay**, **Waterfall** and **Surface:** the patterns ticked under Multiple patterns,
    on one set of axes, stepped up one above the other, or as a 2D map (8);
  - **Trends:** plots of refined values through a series (11).

  With one pattern open, Overlay, Waterfall and Surface are greyed out (there is nothing to
  compare). If a panel is open, changing the view opens the panel that sets it up (Multiple
  patterns, or Trends).

  **Right-click a tab** and choose the browser's "Open link in new tab" or "Open link in new window" for a
  copy of that view on its own, e.g. to have Waterfall here and Single on a second monitor. You can zoom
  and hover there, but it has no panels, and a click on it does not change the pattern shown here.

  While the copy is on screen it follows the plotter: a moment after you stop stepping or changing
  settings, it is drawn again. A zoom made in the copy stays until you double-click it, or change the
  X axis or Y scale here. Behind another
  tab or window it does nothing, and catches up when you go back to it. Click **live** in its corner to
  freeze it as it is, and again to let it follow. Each copy on screen slows stepping a little, Waterfall
  most: freeze it if the plotter feels slow.

When the window is narrow, the name "TopasAId Plotter" is left out to make room.

### The rail

One icon per panel: **Open / import**, **Display and style**, **Manipulate pattern**, **Multiple patterns**,
**Peak search and labels**, **Search Match and Entries**, **Trends** and **Save / Export** at the top; **Rietveld
set up** and **Settings** lower down; then **Help**.

- Click an icon to show its panel. The open panel's icon is marked on its left, with a faint
  line above and below it.
- Click the open panel's icon again to hide the panel and give the plot the room.
- **Help** shows this manual beside the plot, at the section for the open panel (at the top
  for Open / import, or when no panel is open). Click it again, or **Close**, to hide it.

The plotter starts with the plot the full width and the side panel hidden when a file or folder
was given (click an icon to show its panel), with Open / import when none was, and with its saved
panel for a session. Rest the mouse on any icon, button or box for a second for a short
explanation.

### The line above the plot

On the left are the ruler (4), the move button (7) and the label button (9); one of the three can be on
at a time. Beside them are icons for the settings used most, in four groups, and at the far right is the position of
the mouse. Each icon does the same as its control in a panel. It is shaded grey while its setting is on, and faint in a view
where it does nothing.

What is drawn:

- **observed**, **calculated** and **difference:** show or hide each curve (6). In overlay and waterfall, calculated
  switches **Show** between Yobs and Yobs + Ycalc (8);
- **show background:** draws the background, in the single view (6);
- **subtract background:** takes it off every pattern (7).

Rietveld fits:

- **hkl:** each click steps through hkl ticks, sticks and none, in the single view (6);
- **Rietveld phases** (the crystal): each click steps to the next way of drawing the phases: none,
  lines, lines + shading, shading only, stacked, or stacked with shading only (6), in the single view;
- **pie:** the wt% pie, in the single view;
- **legend:** the legend, or in overlay and waterfall the pattern names.

Many patterns (8):

- **tick all** (the ticked box): ticks every pattern in the list, as **Tick all** does;
- **grey all but shown and selected** (the highlighter);
- **Colour by** (the palette): each click steps to the next choice in the Colour by menu, and round again.

The view:

- **Y max:** y follows the highest observed point in view each time you zoom (6);
- **light / dark** (◐): the theme of the plot and the page (6).

The line above the plot names each choice as the hkl, phases and Colour by icons step.

### The status area

Under the panel, it shows the newest message (a load, a search, an export). Hover over it to
read a long one; click it to list the messages so far with their times, in a box outlined in blue (click the message again, or press Esc, to close it).
While scoring runs (10), its progress bar and the **Stop** and **Stop after this round** buttons
are here too, in a box outlined in blue. With the panel hidden, a speech-bubble icon on the
rail stands for the status area: it is marked while a job runs, and a click opens the panel
again.

### Greyed-out controls

A control that does nothing in the view shown is greyed out, for example:

- in overlay, waterfall and surface: Plot options (legend, pie, Rwp, …), Rietveld phases'
  Show (hkl ticks there are set under Multiple patterns instead) and the drawing of library
  entries;
- in the single view: the Multiple patterns settings that only the other views use;
- the AsLS boxes when the background model is rolling;
- in Rietveld set up: Instrument and Slits until a pattern is open; Data file and Write Rietveld
  job until a library entry is ticked too.

A greyed control still works and keeps its value: set it now (show the entries ticked, say)
and it takes effect when you go back to a view that uses it.

### Long patterns

Long patterns (synchrotron data with tens of thousands of points, for example) are sent to the
browser as the highest and lowest point of each pixel column of the plot, so they redraw
quickly and look the same. Zooming in redraws the zoomed range in full detail. In the single
view, points and crosses (Display and style → Observed) are always drawn in full, and PDF and HTML
exports keep every point (12).

## 4. Mouse and keyboard

| Action | Does |
|---|---|
| Drag a box on the plot | zoom in to the box (with Y max on, x only: y is rescaled to fit) |
| Double-click the plot | zoom back out to the whole pattern |
| Mouse wheel over the plot | pan x by a tenth of the range per notch (a trackpad scrolls smoothly): away from you moves left (smaller x), towards you right. The axis moves at once; Y max and the range boxes catch up when the wheel has been still for 0.3 s |
| Shift + mouse wheel | zoom x about the mouse: away from you narrower, towards you broader (the X boxes follow) |
| Middle-button drag (waterfall) | set the waterfall's y and x steps: the top pattern follows the mouse (pseudo 3D) |
| Turn on the move button (beside the ruler), then drag the pattern | shift it sideways or scale it up and down (7) |
| Hover over a curve, tick or stick | its values: x and y; for an hkl tick or a stick (anywhere along it, not only its top), hkl, multiplicity, d, position and intensity; in overlay and waterfall, the pattern's name. The mouse must be within a few pixels of a curve |
| Click two points (single view) | the line above the plot gives the difference between them in 2θ, d and Q (a third click starts again) |
| Click the ruler (the icon at the left of the line above the plot), then two points | measure in any view, surface too. While the ruler is on, clicks measure instead of selecting patterns, and the two points can be on different patterns (a peak's shift between them, say). Click the ruler again, or press Esc, to stop (Esc keeps the selection) |
| Turn on the label button (the tag, beside the move button), then click a peak | label it (single, overlay, waterfall); Alt-click: exactly where you click. While it is on, clicks neither measure nor select. Click it again, or press Esc, to stop (9) |
| Alt-click two points (Option-click on a Mac) | measure without the ruler, in any view |
| Click a pattern (overlay, waterfall) or a row of the surface map | show it (Model and Pattern switch to it; it is drawn highlighted) and select it alone in Multiple patterns, as a click on its row there does |
| Shift-click a pattern or a surface row | select the block from the last one clicked to this one, in the order drawn |
| Ctrl-click a pattern or a surface row | add it to the selection, or take it out if it is selected (8) |
| Right-click a pattern (overlay, waterfall, surface) | untick it (tick it again in Multiple patterns) |
| Click a legend entry | hide or show that curve (for a phase: its curve, ticks and sticks). In the single view it stays hidden, greyed in the legend, until you click it again, untick its entry or press New |
| ← / → | previous / next model; with one model, the previous / next pattern; with one pattern too, the previous / next library entry |
| Shift + ← / → | previous / next library entry |

The line above the plot always shows the x under the mouse as 2θ, d and Q together, whichever
X axis is shown. In overlay and waterfall, ← / → move the thick (current) pattern through the
list. The arrow keys work unless the cursor is in a text box: click on the plot first.

**On a Mac** use Cmd where this manual says Ctrl (Cmd-click selects) and Option for Alt
(Option-click measures). Ctrl-click, or a two-finger click on a trackpad, is a right-click
there and unticks.

<!-- panel: files -->
## 5. Open / import

### Opening files

- **Open…** picks a `.riet`, `.inp`, pattern, stick file or peak list. Ctrl- or Shift-click
  to pick several `.riet` or pattern files: they make up the Model list.
- Or paste a file or folder path in the box beside it and press Enter.
- **Open folder…** lists every `.riet` in a folder under Model (and in its subfolders if
  **include subfolders** is ticked; off by default). A folder with no `.riet` files lists its
  `.xy`, `.xye` and `.raw` patterns instead; files written by Write patterns as shown
  (`*_manipulated.xye`) are left out unless there is nothing else. Files are sorted naturally
  (`run2` before `run10`); at most 2000 are listed, and
  the status line says how many were left out. Above 1000, the plotter asks before it opens them.

These dialogs, **Open session…**, and the Trends panel's Browse… when no results file is set, start in
the folder you last opened from, also after New. The folder last picked in a dialog is remembered for the next
time you start the plotter (a pasted path is not). A plotter started with a file or folder
starts in that one instead.

Each open replaces the Model list, unless **add to the Model list** is ticked (off by
default). Then Open, Open folder and a pasted path add their files to the list already there,
without duplicates, so fits from different folders (the search-match stage, the final
refinement and its working stages, say) can be stepped through and overlaid together. To list one file
twice (to compare it with a shifted or scaled version of itself, or a fit with a later one), pick it again
on its own: a copy, `<name>_copy`, is written beside it and added.

### Keep up to date

- **Refresh** rereads the files, and rescans a folder opened with Open folder… (with **add to
  the Model list** ticked it rereads them but does not rescan).
- **auto-reload on change** (on by default): the plot updates by itself when TOPAS rewrites
  the file shown.
- **Rescan folder** adds the new files in the folder of the last Open folder… to the end of the
  Model list, so a sequential refinement that writes one `.riet` per data set (such as the
  variable-temperature example) can be followed while TOPAS runs. It looks at the folder's top
  level only (not its subfolders), and the file you are looking at stays shown. New patterns
  are ticked under Multiple patterns, so overlay, waterfall and trends grow as the run goes.
- **auto-rescan on change** (off by default) rescans by itself every 5 s, adding a file once it
  has been unchanged for 2 s, so that TOPAS has finished writing it. Nothing is redrawn while
  nothing new arrives, so the plotter stays responsive; each new fit costs one read (about
  40 ms for a 0.5 MB `.riet`).

Rescanning also:

- leaves out a file you deleted from the list (its ✕, Delete this or Delete unticked) until
  you open the folder again;
- does nothing after Open… of a single file, or after New; with **add to the Model list**
  ticked, the folder rescanned is the one last opened with Open folder…;
- works on a folder with nothing in it yet (one a refinement is about to write to): the status
  line says so, the plot shown stays, and the first files found there become the Model list,
  the first of them shown.

### Session

**Open session…**, at the bottom of the panel, opens a session saved with Save session… (12).

<!-- panel: display -->
## 6. Display and style

Everything here is in pull-down groups, closed when the page opens: click a heading to open or
close it. Several can be open.

### Display options

- **X axis:** native (2θ or TOF), d, or Q.
- **Y scale:** linear, square root or log. **Y max = Yobs max in view** (off by default)
  rescales y each time you zoom, to the highest observed point in view. Off, a zoom keeps the y range
  you drew.
- **Observed:** points, crosses, line or off.
- **Plot options:** calculated curve, difference, background, legend, obs/calc/diff in the
  legend, wt% pie, Rwp and GoF, formula subscripts (`Ca3(PO4)2` → Ca₃(PO₄)₂) and cumulative
  χ² (where in the pattern the misfit builds up).
- **Difference:** Yobs − Ycalc, or Δ/σ with ±3σ guide lines.
- **Magnify:** multiplies everything above a chosen x by a factor, to show weak high-angle
  peaks; leave x blank to turn it off.
- **X range / Y range:** type limits, or leave them blank for automatic. A mouse zoom fills
  them (the Y boxes only with Y max off). A zoomed y range is dropped when you go to or from the
  waterfall, whose y scale is its own, and when you turn Y max on.
- **Title:** blank shows the file name, unless **file name as title when blank** is unticked.
  **X label** and **Y label** replace the axes' own labels.

### Rietveld phases

- **Show:** hkl ticks (a lane of reflection marks per phase under the pattern) and sticks (a
  line from the background to the phase's own calculated peak at each reflection).
- **Stick height** (greyed out unless sticks are ticked under Show): sticks reach the top of
  the phase's calculated peak (*peak top*), or are proportional to each reflection's intensity
  (*I_after_scale_pks*).
- **Phases as:** each phase's calculated curve as lines, lines with shading, shading only,
  stacked (largest wt% at the bottom) with or without lines, or none. The crystal icon above the
  plot steps through the same choices (3).
- **Include and colour:** a list like the pattern list (8): one row per phase with a tick box,
  a colour box and its wt% (no scale box or ✕). Untick a phase to leave it out of the plot (it
  stays in the legend and the pie); click its colour box to pick a colour. Selecting rows
  (Shift-click, Ctrl-click) and then ticking or colouring a selected row sets them all.

### Preset themes

- **Dark theme:** light (the default) or dark, for the plot and the whole page; the ◐ icon above
  the plot switches it too. In dark, the built-in colours that would be too dark to see (the blue
  Yobs, the black outline, some phase colours) are drawn lighter; a colour you typed yourself is
  used as it is. Exports stay light unless **export dark** is ticked (12). Saved with **Save as
  my defaults** (14).
- **Preset:** screen, journal-single (85 mm), journal-double (175 mm) or presentation: the fonts,
  line widths and export size (12) to suit.

### Fonts, lines and colours

A dot on one of these headings means that a setting inside differs from the preset or the default.

- **Text:** font and sizes in points. **Label font** and **Label size** are for the labels you put
  on the plot (9).
- **Lines and markers:** widths in points, shading transparency, the outline box.
- **Panels and hkl ticks:** one lane of ticks per phase or one shared lane; tick height and
  width; height of the difference panel.
- **Legend and pie:** positions and sizes.
- **Rietveld plot colours:** observed, calculated, difference, background and outline. Phase colours
  are in Rietveld phases, above; pattern colours in overlay and waterfall are in Multiple
  patterns (8).

<!-- panel: manip -->
## 7. Manipulate pattern

Changes how patterns are drawn and used here; the data files are never changed. A line above
the plot says what is applied to the pattern shown.

- **Apply to:** the pattern shown, the rows **selected** in Multiple patterns (8), or every
  **ticked** one. The boxes show the values of the pattern shown. With nothing selected (or
  ticked), changes go to the pattern shown, and a note under Apply to says so.
- **Reset** (the patterns under Apply to), **Reset all**: the shift, subtract and scale only.
- **Write patterns as shown:** the same button as in Save / Export (12).

The rest is in three groups, closed when the page opens; click a heading to open it: **x-axis changes**,
**Intensity changes** and **Background**.

### x-axis changes

- **Shift by**, one or the other:
  - **zero:** every point moves by the same amount;
  - **displacement** (mm): the shift of a sample that is off its proper position (a flat sample
    too high or too low, a capillary off centre), which changes with angle. It needs a 2θ axis, the geometry and the goniometer radius *R*.
    **Bragg-Brentano**: 2*h*·cosθ/*R*. **Capillary**: *h*·cos2θ/*R*, for a capillary off centre
    across the beam (it changes sign at 90° 2θ). The radius starts at 217.5 mm, usual for a
    Bruker D8 Advance; a wrong one only scales the displacement in mm.
- **Amount:** positive moves the peaks to the right. In TOPAS, a displacement here has the same
  sign as a refined `Specimen_Displacement`, and a zero the opposite sign to `Zero_Error`.
- **Align ticked to the one shown:** shifts every ticked pattern, by zero or displacement as
  chosen, to match the pattern shown best. It compares the whole patterns, not one peak, and
  tries shifts up to the **±** box. Peaks also move for real reasons, such as thermal expansion
  or a change of composition, and aligning hides those: use it for patterns whose peaks should
  be in the same place, or with an internal standard. Patterns of another wavelength are left as
  they were.

### Intensity changes

- **subtract** and **then ×:** y shown = scale × (y − subtract). The scale is the row's scale box
  in Multiple patterns.
- **Normalise** (every pattern, in overlay, waterfall and surface): none; **max** (every pattern given the same
  highest point); **mean** (the same mean intensity). It comes after the background is
  subtracted and before the scale. Apply to and Reset do not change it.

### Background

Acts on every pattern; Apply to and Reset do not change it.

- **Background:** included in the curves, or subtracted from them. For a fit this is the
  background TOPAS refined (Ycalc minus the phases). A plain data file has none, so the plotter
  estimates one, as **Bkg model** says:
  - **AsLS** (the default): asymmetric least squares, a smooth curve kept under the peaks.
    **smooth** (default 4°) is the shortest wiggle, in degrees of x, that the curve can
    follow: larger is stiffer. About 4° suits most lab patterns: 2° rides into clusters of
    peaks, 8° misses a steep rise at low angle. **p** (default 0.01) is how far it is kept
    under the data: 0.001 is lower, 0.1 rides up into the peaks.
  - **rolling:** the 10th percentile of the data in a 2° window (what the peak search uses).
    The AsLS boxes are greyed out then.

  To tune it, show the background (the icon above the plot, or **bkg** in Plot options, 6), then choose
  **subtract**. One setting serves every pattern. The library scoring (10) uses its own
  background.

### Dragging, and what uses the shift

Turn on the move button beside the ruler, then drag the pattern: sideways for the
shift, up or down for the scale, one at a time. The boxes follow. Click the button again or
press Esc to stop.

The shift is used by the plot, the peak search, scoring, Align and Write patterns as shown.
Peaks already found, and labels, move with their pattern. Library scores stay in the list, but score again
after a change of shift: the fitted curve is drawn only for the shift that was scored.
**Rietveld set up (13) uses the original file**, so refine the zero or height there. A session
keeps the changes; Save settings does not.

<!-- panel: multi -->
## 8. Multiple patterns: overlay, waterfall and surface

Open several files together (**Open…** with Ctrl/Shift, or **Open folder…**), or a file with
several patterns (several `xdd`, or a multi-range `.raw`). They can be `.riet` fits, plain
patterns, or a mix.

The panel has three groups, closed when the plotter opens; click a heading to open it: **Select patterns** (the
pattern list and its buttons), **Display choices**, **Colours and shading** and **Series order**.

### The views

The view tabs on the right of the top bar pick:

- **Single:** the pattern chosen by Model and Pattern, with its fit, as in the rest of this
  manual.
- **Overlay:** the ticked patterns on one set of axes, each in its own colour.
- **Waterfall:** the same, each pattern stepped up from the one before (the first at the
  bottom). The y axis has no numbers, since counts cannot be read across offset patterns.
- **Surface:** a 2D map: x across, one row per ticked pattern (the first at the bottom), the
  intensity as colour, with a colour bar. It shows at a glance where peaks appear, move or
  vanish through a series. The rows are named when the names fit, else numbered. Use the Y
  scale (square root or log) to bring out weak peaks. Show, Ycalc colour, Waterfall step and
  Names do not apply.

  **Zooming the map picks patterns.** A box drawn on the map zooms x as usual and also ticks
  just the patterns whose rows it covers (the others are unticked in Multiple patterns), so
  the map then shows only those. Zoom again to narrow further. Switch to overlay or waterfall
  and they show the same patterns at the same x zoom. Double-click the map to zoom out: the
  patterns the zoom unticked are ticked again. Tick all or Untick all makes the current ticks
  the new starting point.
- **Trends:** plots of refined values through the series, set up in the Trends panel (11).

The pattern chosen by Model and Pattern is the current one: it is drawn thicker and on top (in
surface, its row is outlined), and its row in the list is highlighted. ◀ ▶ (or ← / →) move it
through the list.

From Display and style, the X axis, Y scale, Observed, Magnify and the ranges apply here too, and so does
Manipulate pattern (7). Patterns measured at different wavelengths are drawn on 2θ with a note:
choose X axis d or Q to compare peak positions. The difference curve, phase contributions,
pie, Rwp, library entries and scoring belong to the single view.

### Select patterns: the list

One row per pattern: a tick box (draw it or not), its colour, its name (hover for the file), a
scale factor (1 = as measured) and a **✕** that takes it off this list and the Model list (the
file is not changed). The entries list of Search match has rows of the same kind (10).

- **Tick all**, **Untick all**.
- **Delete unticked** removes the unticked patterns from the list.
- **Tick 1 in** *n* (default 2) ticks the first row and every *n*th after it and unticks the
  rows between, over the whole list, as shown. When two or more rows are selected
  (Shift-click a block), it works on the selection only. A long series can be thinned
  quickly this way.
- **Tick names** ticks the patterns whose name holds the text in the box and unticks the rest:
  `bank5` or `*bank5*` finds every name with bank5 in it, `bank5*` those that start with it. `*`
  is any text, `?` any one character; separate several names with commas.

When a list of more than 100 patterns is opened, they are ticked evenly, 1 in 2, 1 in 3 and so on, so that at
most 100 are drawn. **Tick all** draws the rest. Hundreds of curves take several seconds to draw, and
the page says **Drawing … patterns** until they are there. Surface is much the quickest view of many patterns.

### Selecting rows

As in a file list:

- click a row's name to show that pattern and select it;
- **Shift-click** selects the block from there; **Ctrl-click** (Cmd-click on a Mac) adds or
  removes one row;
- **Esc** clears the selection;
- **Invert selection** (or **Ctrl+I**, Cmd+I on a Mac, with the mouse over the list) selects
  the rows that were not selected.

Ticking or unticking the box of a selected row does the same to every selected row, and a
selected row's ✕ removes every selected row. To keep a few of many: select them, invert, then
untick or ✕.

Clicks on the plot select the same way: click, Shift-click and Ctrl-click a curve or a surface
row (4). In surface, the selected rows are outlined with dashed boxes.

### Colours

- Click a row's colour box to pick its colour in the browser's colour picker (on a selected
  row: for every selected row), or select rows and press **Colour selected…**.
- **Auto colours** gives the selected rows (or every row, when none is selected) the Colour
  palette's colours again.

Overlay and waterfall draw the picked colours as lines; surface can shade them (Surface
shading, below). The single view uses a pattern's picked colour for its observed data too
(Ycalc, the difference and the background keep their colours); a pattern on auto colours
uses the Observed colour of Rietveld plot colours (6) there. Save all models as PNG does the same for each file. Picked
colours are not kept by Save settings; Save session… keeps them (12).

### Display choices

- **Show:** Yobs, or Yobs + Ycalc (a fit's calculated curve as a solid line; the default). A
  plain pattern has no Ycalc, so it shows Yobs either way.
- **hkl ticks:**
  - **off** (the default: quicker and tidier with many patterns);
  - **auto:** each pattern's ticks in waterfall, none in overlay and surface;
  - **shown pattern:** the current pattern's phases, in lanes under the plot (on top of the
    map in surface), chosen in Rietveld phases (6);
  - **each** (waterfall only): every fit's ticks in a short lane just under its own pattern,
    as TOPAS draws them; hkl tick height (6) sets the lane height.

  Rietveld phases' **Include and colour** apply to these ticks in every pattern: a phase
  unticked there is left out (a phase the shown pattern does not have stays in), and its
  colour is used for it in every pattern.
- **Waterfall step:** **y**, the gap between neighbours in % of the tallest pattern (default
  10); **x**, how far each pattern sits right of the one below, in % of the whole x range
  (default 0; negative: left), for a pseudo-3D look. The x range widens to keep every pattern
  whole (not when zoomed or typed), and the hover and cursor readout give each pattern's true
  x. **Dragging with the middle mouse button** (the wheel held down) on the plot sets both:
  the top pattern follows the mouse, the readout above the plot shows the steps, and the
  patterns slide as you drag (quick even with many patterns); the plot is redrawn properly
  when you let go (a few tenths of a second, longer for very many patterns). A plain drag
  still zooms.
- **Names:** **auto** (a legend in overlay, at the right-hand end of each pattern in
  waterfall), legend, at right, or off.

### Colours and shading

**grey all but shown and selected** greys every pattern except the one
shown and the ones selected, so they stand out:

- overlay and waterfall: the pattern shown and the selected patterns are drawn as in the
  single view, Yobs in the Observed and Ycalc in the Calculated colour of Rietveld plot colours (blue and
  red); none is drawn thicker, the colours mark them. Every other pattern is pale grey, its
  Ycalc too. Ycalc colour and Colour palette have no effect while it is on.
  With Colour by set, the shown and selected patterns keep its colours.
- surface: the shown row and the selected rows in the Colour palette (viridis unless a series
  is picked), every other row on a dull grey scale, on the same intensity scale.

Click another pattern (or step with ◀ ▶ and the arrow keys) and the highlight follows; Esc
clears the selection. Colours picked in the list still apply. Exports draw what the plot shows.

- **Colour by:** what sets each pattern's colour in overlay, waterfall and surface. The menu lists only what
  the patterns have.
  - **list order (palette):** the Colour palette, in list order;
  - **Rietveld: mixed phases:** the phases' colours blended by wt%; **main phase:** the colour of the phase
    with the most wt%;
  - **Rietveld: Rwp** or **GoF:** a colour scale.

  A pattern without the value is grey. A colour picked by hand is kept. Choosing anything but list order sets
  **Show** to Yobs, because Ycalc would hide the colours, and turns Surface shading on.
- **Colour palette:** **auto** (distinct colours up to 9 patterns, 10 when Ycalc is not red,
  then a series), **distinct**, or a series that runs from one end of a scale to the other in
  list order: viridis (purple-green), cividis (blue-yellow, colour-blind safe), plasma
  (blue-orange), blues or greys. A series suits patterns in order, such as a temperature run.
  Surface uses viridis unless a series is chosen.
- **colour the worst**, for Rwp and GoF: colours the patterns with the highest values (5, or the number in the
  box) over their own range, and draws the others grey. Min and Max are not used then. **untick others**, beside it,
  takes the others out of the plot by unticking them in the list; clear it to tick them again.
- **Colour range**, for Rwp and GoF: values below **Min** all get the first colour and values above **Max**
  the last. With Rwp from 8 to 20, a Max of 10 keeps a few bad fits from using up the scale. The boxes start at
  the smallest and largest value drawn; clear one to go back to that.
- **show the colour bar:** the scale of Rwp or GoF at the right of the plot. Surface keeps its intensity bar too.
- **Surface shading:** a see-through band over each row. With Colour by set, the map is grey and each row has its
  colour. With list order, only rows with a colour picked by hand are shaded. **α** is the opacity, 0–1 (default 0.45).
- **Ycalc colour:** red (the Calculated colour; red is then left out of the patterns'
  colours), or the pattern's own colour.
- **Auto colours** clears the colours picked by hand, as the button under Select patterns does.

### Series order

For a temperature, time or composition run:

- **Order by:** **list order**, or the **first** or **last number** in each file name
  (`run_300K_0012.xye`: 300 first, 12 last). With a number, the patterns are drawn in its
  order, and the waterfall steps and surface rows are spaced by it (so a run with a gap shows
  the gap). If any file name has no number, list order is used and the note above the list
  says so.
- **Its name:** the axis title for the number, e.g. `T (K)` (also used by trends when a plot's
  X is the first or last number).

<!-- panel: peaks -->
## 9. Peak search and labels

The panel has two groups, closed when the plotter opens: **Find Peaks** and **Labels**.

### Find Peaks

- **Find peaks** runs a peak search on the pattern shown, with the **threshold** in σ beside it
  (default 5), and writes `<name>_peaks.txt` next to the data file (replacing an older one).
- **Remove: Cu Kβ, W Lα** (off by default; copper data only) leaves out the weak extra peaks that these
  lines of the X-ray tube give. They are drawn in colours of their own, labelled Cu Kβ or W Lα, and are not in
  the peak list. Changing a tick finds the peaks again.
- **Read file…** reads peak lists you already have; **Read folder…** reads every `*_peaks.txt` in a
  folder (and its subfolders, with **Read folder: include subfolders** ticked).
- **Clear peaks** takes all the peak lists off the entries list (the files are kept).
- **Peaks to labels** adds the peaks of the ticked peak lists to the Labels list below, where you can delete,
  move or add some. Labels already there stay, and a peak that has one is not labelled twice.

A peak counts as Cu Kβ or W Lα if it is at the angle expected from a stronger peak, is no more than 10% of that
peak's height, and fits the other strong peaks: the tube gives all of them the same fraction. It is a likely
assignment, not a proof: hover over the stick to see which peak it is thought to come from. An
extra line hidden under a real peak, or from a peak beyond the end of the pattern, is not found.

Either way the lists join the entries list of Search match (10), ticked, so they are drawn;
untick them there to hide them. Peaks found in your own pattern are drawn at their measured
heights. With **label peak positions** ticked (the default), each peak's position is written
at the top of its stick, in the list's colour; where labels would overlap, only the stronger
peak's is shown (zoom in for the others, or hover over a stick).

Peak lists, like library entries, are drawn only: they are never part of the fit, the
background or the wt%. The threshold here is also the one Score+add uses (10). To turn ticked peak
lists into powder patterns, use Entry to pattern (10).

### Labels

Labels are text you put on the plot yourself, in the single, overlay and waterfall views.

1. Click the label button (the tag above the plot, beside the ruler and the move button).
2. Click a peak: the label goes to the nearest peak top, so you can click above it. With several patterns,
   the one under the mouse is labelled, else the nearest. **Alt-click** puts it exactly where you click.
   Dragging still zooms.
3. Click the button again, or press Esc, to stop.

A label shows its position, in the units of the X axis, until you type text of your own. Each has
a row in the list under **Labels**, from left to right:

- **⋮⋮**: click it to select the row;
- a **tick box** (show the label or not) and its **colour**;
- **x** (in the units shown) and **y** (in counts);
- its **text**: blank for the position;
- **justify**: left (the text starts at the point), centred on it, or right (it ends there); click for the
  next;
- **rotate**: the text runs up the page;
- **✕** deletes it.

**Several labels at once.** Shift-click (a block) or Ctrl-click (one more) anywhere on the rows to select
them. A change to the tick, colour, text, justify or rotate of one of them, or its ✕, then applies to all
the selected rows; x and y change only their own. A new label takes the colour, justify and rotation last set.

**Above the list:**

- **Clear labels** removes every label of every pattern.
- **Convert to peaks entry** writes the ticked labels to `<name>_labels_peaks.txt` beside the data
  file and adds it to the entries list of Search match (10), ticked. In overlay and waterfall each
  pattern on the plot gets a file of its own. Text you typed is kept in the file as a remark.

**Under the list:**

- **text is x, y (not just x):** adds the counts to labels with no text of their own.
- **draw a circle at each point**, with **Circle size** and **Circle colour**.

The font and size are in Display and style → Text (6). A label belongs to its pattern and moves
with it when you shift or scale it (7). When its pattern is not on the plot, its row is faint; it stays
in the list until you delete it or press **New**. Save / Export draws the labels (`--export` in a terminal
does not). Save session… keeps them (12); Save settings does not.

<!-- panel: search -->
## 10. Search Match and Entries

This panel draws entries of a structure library, and stick files, over your pattern; with
the topas-search-match skill installed it also scores them against your data. Entries are
drawn only: they are never part of the fit, the background or the wt%.

Library entries, stick files and the peak lists of Find Peaks (9) share one entries list
here. A row is drawn while it is ticked or highlighted. **show the entries** (under Entry
display options) hides or draws them all without changing the list.

The panel has four groups, closed when the plotter opens; click a heading to open it: **Search match**,
**Semi-quantitative**, **Entry display options** and **Entry to pattern**. Search match works in four numbered steps, from the top down.

### 1. Library

The library is a file, `pxrd_library.sqlite`, that can be built by the topas-search-match skill from COD
and your own CIF files.  For rapid searching a compressed version can be installed via settings for inorganic-only (10 Mb) or inorganic+organic COD examples (>500,000 entries, 50 Mb).  The compressed library (fewer lines, close duplicates combined) can be searched much more quickly, especially when chemistry information is not supplied. Rietveld set up (13)
looks for the library's CIFs in `cif.zip` beside it, in the folder above, or in `topasaid_database` in your home folder or a folder in it.

- The line under the heading is the full path of the library in use. Press **Select database** to pick
  another. `--lib-dir` picks one at the start: a file, or a folder (its full library, else its
  compressed one).
- **Set as default** remembers the library for every plot (in `.topas_rplot_defaults.json` in
  your home folder).
- Until you select one, the plotter uses that default, else the `TOPAS_SEARCH_LIB` environment variable, else
  `topasaid\pxrd_library` in your home folder.

The first time the panel is shown, the plotter starts reading the library's catalogue in the
background, so the first search, which would otherwise wait for it (about 15 s for a large
library), is quick by the time the chemistry is typed. 

### 2. Set search chemistry

Type in the box (hover over it for a reminder of the forms below). Half a second after you
stop typing, the line under it says "looking for chemistry matches (n s)…", the seconds
counting up, then how many were found. The matches fill the ticked list below it (the first
200; it scrolls). Tick the ones you want. Matches already in the entries list are greyed and
marked "listed".

| You type | It finds |
|---|---|
| `Al2O3` | that composition |
| `Ca F` | entries containing Ca and F, other elements allowed (CaF₂, Ca₅(PO₄)₃F) |
| `Ca-F` | entries made only of Ca and F, any of them (Ca, F₂, CaF₂) |
| `Ca+F` | exactly Ca and F, both (CaF₂; not Ca alone, not Ca₅(PO₄)₃F) |
| `!Pb` or `not Pb` | no Pb |
| `n<=3` or `nelements<=3` (also `<`, `=`, `>=`, `>`) | that number of elements |
| `[TM]`, `[Ln]`, `[RE]`, `[An]`, `[AM]`, `[AE]`, `[Hal]`, `[Ch]`, `[PGM]` | any element of the group (transition metals, lanthanides, rare earths with Sc and Y, actinides, alkali metals, alkaline earths, halogens, chalcogens, platinum-group metals), wherever an element may stand |
| `Ba-Ti-*` | Ba, Ti and at most one other element (each `*` one more) |
| `Ba-[TM]-O n<=3 !Co` | parts separated by spaces must all hold: Ba, O and transition metals only, at most three elements, no Co |
| `*fluorite*`, `icsd_1*`, `La?O3` | wildcards: `*` any characters, `?` one, against id, formula, space group, name and label |
| `*` | every entry |
| `corundum`, `cod_1000017` | text in the id, formula, name or label |
| `Al-O; Zn-O; CaF2` | several searches at once |

- **n ≤** (beside the search box; blank at the start): only entries with at most that many
  elements, for every search separated by `;`; the same as adding `n<=3`. With 2, `Fe O`
  lists only the iron oxides. The count includes dopants and water.
- **exclude organics** (on by default): organic entries are left out of the matches and their
  count, and so of Add all and Score+add; the line under the box says how many were left out.

Entries measured away from ambient show their conditions, e.g. `CaF2 (3.31 GPa)`: their lines
are shifted from the ambient phase's.

### 3. Add or score the chemistry matches

**Add selected** adds the ticked matches to the entries list; **Add all** adds every match
listed. When the search found more than 200, Add all asks first, then adds the first 200. **Score+add** and **More rounds** score them and add the best instead (Scoring,
below).

### 4. View/select entries

Each entry is a row like those of the pattern list (8): a tick box, a colour box, its name (and
score, after scoring), a scale box (1 = as found) and a **✕** that takes it off the list (a
selected row's ✕: every selected row; the library is not changed). At most 200 rows are
shown; ◀ ▶ still step through the rest.

- Click a row to highlight that entry. The **highlighted** entry (◀ ▶, or Shift + ←/→; the box
  between them gives its number) is drawn with its strongest line half-way up the view
  whatever you zoom to, so you can step through candidates and see at once whether their
  lines fall on your peaks.
- **Ticked** entries stay drawn at their own scale (matched to your data's peak heights) times
  the number in the box beside them.
- Shift-click, Ctrl-click, Esc and Invert selection (Ctrl+I) select rows as in the pattern
  list (8); ticking a selected row's box ticks every selected row.
- Click a colour box to pick the entry's colour (for every selected row when that row is
  selected). Picked entry colours are saved with Save settings.
- **Tick all**, **Untick all**, **Delete unticked** (removes rows; the library is not
  changed), **Clear entries** (removes the library entries and stick files; the peak lists
  stay: Clear peaks under Find Peaks (9) removes them), **Invert selection**.
- **Auto colours** puts every entry back on the default sequence, which continues the refined
  phases' colours in list order, so an entry keeps its colour whichever others are ticked.

### Semi-quantitative

**Estimate composition** estimates the wt% of the ticked library entries in the pattern shown, in about a second and
without TOPAS. It is a quick guide: for quantitative analysis use TOPAS (Rietveld set up, 13). Preferred orientation,
microabsorption, solid solution, missing phases and amorphous content will lead to significant errors.

- **Tick every phase that is present, and no others.** The amounts are made to add up to 100%, so the share of a
  missing phase goes to the others.
- The wt% appears beside each ticked entry, and as a pie titled "Estimate" in a corner of the plot. Untick **show the
  pie** to hide it. If the fit has its own wt% pie on show, that is drawn instead.
- Two entries of the same phase are added together and share one figure.
- Set the **Instrument** and **Slits** under Rietveld set up (13) first: they change the intensities.
- A line under the results gives the peak area that is not explained. A large value can mean a missing phase, but it is
  often 7-16% even when every phase is right.
- If you change the ticks, the pattern, its shift or the instrument, the estimate is greyed and marked out of date. Press the
  button again.
- Stick files and peak lists are left out, as they have no absolute intensities.
- The button is greyed, with the reason, when the library has no absolute intensities. A full library has them; a
  compressed one has them only if it was made with them.

In tests on simulated mixtures with the right phases ticked, about nine main phases in ten (above 10 wt%) were within
5 wt% of the true amount.

### Entry display options

- **show the entries:** draw them all, or hide them without changing the list.
- **Highlighted:** how high the highlighted entry's strongest line reaches, in % of the view
  (0 draws it at the entry's own scale).
- **Min rel. I:** hides weak lines.
- **Draw entries as:** sticks, hkl ticks or both. **Stick lines:** solid or dashed (only the
  sticks: hkl ticks stay solid).

Stick files (`h k l m d 2Th I` columns, as written by TOPAS's `Create_hklm_d_Th2_Ip_file`) can
be opened like library entries.

### Entry to pattern

**Entries to pattern** calculates a powder pattern for each ticked entry or peak list and adds it to the
pattern list (8), where it is handled like any other pattern. The pattern shown stays on screen.
It needs the topas-search-match skill, which holds the peak shape.

- **size L:** Lorentzian size broadening in nm (`CS_L` in TOPAS). 9999 means none.
- **strain G:** Gaussian strain broadening (`Strain_G` in TOPAS: a width of value × tanθ, in °2θ).
  0.0001 means none.
- **x min** and **x max** (°2θ): where the pattern starts and ends. Left blank (*auto*), it covers the
  range the entry's lines are known over. Set them wider when the peaks are broad, so that they come
  down to the background at both ends. A value applies to every ticked entry.
- The intensities and d-spacings are the library's. The radiation and slits are those of the
  instrument chosen under Rietveld set up (13); the peak shape is search-match's general one, not
  one measured on your instrument.
- The points are those of the pattern shown, carried on at the same step if x min or x max goes past its
  ends. With nothing open: 5–130° in 0.02° steps.
- A library entry's lines are known up to 130° with Cu for a full library and about 70° for a compressed
  one, which also keeps only an entry's strongest lines. An x max beyond that adds the tail of the last
  peaks, not further lines. A stick file or peak list runs from 1° before its first peak to 1° after its
  last.
- The highest point is 10000. There is no background or noise, and the plotter does not estimate a
  background for these files (their first line says so).

**Peak lists** (found, read, or made from labels, 9) give one peak at each listed position, with the listed
relative height:

- no Kα2 peaks are added and the intensities are not corrected, as a list from data already holds both;
- a list of positions alone gives peaks of equal height;
- where peaks overlap they add up, so the sum is higher than the list says;
- the positions follow the shift set in Manipulate pattern (7), and a list in d, or measured at
  another wavelength, is converted;
- TOF patterns cannot be used.

The files, `<formula>_<entry>_L<size>_G<strain>.xy` (p for the decimal point; a peak list's own name in
place of the formula and entry), go in a folder
`entries_to_powder` beside the open file. The same entry, size and strain overwrite the last one,
also with another instrument or x range.

### Scoring

With the **topas-search-match** skill installed beside topas-inp-writer, more buttons appear in
Search match. They run that skill's screen: a fast Python comparison of library patterns with
your peaks, with no TOPAS run.

- **Score+add** (step 3) finds the peaks (with the threshold under Find Peaks, 9) and scores the
  ticked matches; with none ticked, every match of the search, also those past the list's 200.
  It adds the best groups to the entries list, as many as **List best** says (default 50). The
  peak list goes to the top, unticked, so the peaks are not drawn until you tick it, and the
  best match is highlighted. With **exclude organics** ticked (the default), entries whose
  formula has carbon and hydrogen are left out; the status area says how many. With no chemistry
  typed, the whole library is scored (as `*`); Stop ends it.
- **apply the best phase's offset to the data** (off by default): while ticked, the data are shifted
  by the sample displacement found for the first phase picked; unticked, they are put back. Tick or
  untick it before or after scoring. The value is given in the status line and put in Manipulate
  pattern (7); changing or resetting it there unticks the box. Scoring allows for an offset whether
  this is ticked or not.
- **More rounds** (step 3), after a scoring run, carries on from it without starting again:
  the ticked entries count as found (their peaks are explained first, in list order), then
  **Rounds** more rounds look for further phases among the same matches. Untick a doubtful
  pick, or tick a phase you know is there, before pressing it. The rounds are numbered on from those
  done (after three, the next is round 4); a new Score+add or Score entries, or Clear entries,
  starts again at round 1.
- **Score entries** (step 4) scores just the entries in the list.

**Reading the result.** Afterwards the list is ordered best first, and the entries that
together explain the pattern are ticked: the screen picks the best match, removes the peaks it
explains, and repeats for **Rounds** rounds (default 3). More rounds can find weaker phases,
but also pick chance matches.

- Each row shows two numbers, e.g. "0.97 · 48%": how well the entry's own lines match the pattern
  (1 is perfect), and how much of the pattern's peak area it explains. Neither is a probability.
  Hover over them for the lines matched and missing and the cell shift.
- Entries with the same structure and lines ("look-alikes", e.g. the same phase from several
  CIFs) are grouped: Score+add lists the best of each group and names the others in its hover.
  **Delete look-alikes** keeps only the best of each group in the list.
- **Clear scores** removes the scores (the order and ticks stay).
- When more than 40% of the peak area is still unexplained, the status line says a main phase
  is probably not among the entries scored: try other chemistry, or import its CIF.

**While it runs.** Scoring runs in the background, with its progress in the status area under
the panel (3). **Stop** ends it and leaves the list as it was; **Stop after this round** ends it
after the round going on and keeps the phases picked so far (ticked, best first, with scores),
as if Rounds had been that number. Expect 1–2 s per 1000 entries, longer on a slow computer:
a search of your chemistry (e.g. `Zn-V-O`) usually takes a few seconds, the whole library (`*`)
about a minute.

**Quick search** is chosen for you. When a score covers more than 5,000 entries (a broad
chemistry or the whole library), the screen first ranks every entry with a rough score and
scores properly only the best of them; the status line then ends "(quick search)". In tests
it picked the same phases as a full search, 2–4× faster on large searches. Smaller searches
are scored in full, which is as fast there. More rounds repeats a run as it was.

**The score is a screen, not an identification.** A high score means the lines are in the
right places, not that the phase is there; chance matches happen, especially in a search with
no chemistry. TOPAS decides: tick the candidates and use Rietveld set up (13), or ask Claude to
run the whole search-match workflow.

### The topas-search-match skill

Ask Claude, for example, "identify the phases in sample.raw; it contains Zn, V and O". It:

1. builds or updates the structure library: COD entries in your chemistry and your own CIF
   files (ICSD or others), with patterns simulated by TOPAS;
2. screens the library against your pattern (the same screen as these buttons), for your
   instrument;
3. refines the best candidates together in TOPAS and keeps a phase only if the fit improves
   significantly, with acceptable wt%, cell and line evidence;
4. tries alternative combinations and preferred orientation where needed;
5. writes a report: each phase with its wt% and a confidence (High, Medium or Low), the
   candidates rejected and why, detection limits, and peaks left unexplained; plus the final
   refinement, ready to open in this plotter.

It asks you when a decision needs your judgement. It needs TOPAS, and works with lab X-ray data
(any anode, with or without Kα2) and synchrotron data.

<!-- panel: trends -->
## 11. Trends

Pick the **Trends** tab on the right of the top bar, then set it up in the **Trends** panel (it
opens when you pick the view, if a panel is open). It shows a grid of small plots, 2 × 2 to
start, of refined values through the series (Rwp, wt%, cell, volume, …), from the fits ticked
under Multiple patterns (8) or from a results file such as `results.txt`. It redraws as TOPAS
writes new results, so a sequential refinement can be watched while it runs.

Trends also work with nothing open (start the plotter with no file, or after New): the Trends
view can still be picked and reads a results file, whatever **plot from a file** says. With no
`.inp` to look beside, type the file's path or use **Browse…** to pick it.

- **common x axis** (on by default): every plot uses plot 1's X, the other X boxes are greyed
  out, and zooming x in one plot zooms them all.
- **plot from a file** (off by default): unticked, the values come from the `.riet` files
  ticked under Multiple patterns; ticked, from the columns of a results file. A blank path box
  means `results.txt` next to the `.inp` (in the folder of the `.riet` files, or the one above
  it); type a path or use **Browse…** for another. The status area says which file is used and
  how many rows it has. With **auto-reload on change** ticked (Open / import; on by default)
  the plots redraw when the file changes, so the rows a sequential run appends appear as it
  goes.
- **Plots**, a pull-down, closed when the page opens, holds the settings of the plots themselves:
  **plots** (how many: default 4, up to 24) and **per row** (default 2, 1 to 6). Each row of plots is
  half the Size's height (12), so more rows make a taller figure.
- Below them, a block of settings per plot, numbered as the small number in each plot's corner:
  - **X:** data set order (row order for a file), the first or last number in the file name,
    Rwp or GoF; for a file, any of its numeric columns.
  - **y1** (left axis) and **y2** (right axis, dashed lines with open markers; empty at start):
    one or more values each. From `.riet` files: Rwp, GoF, Rexp, Rp, parameters, and per phase
    wt%, a, b, c, α, β, γ, volume, R_Bragg and density (one line per phase in its phase colour;
    a phase unticked under Rietveld phases is left out). From a file: every numeric column
    whose name does not contain "esd".
  - **÷ first:** divides each line by its first value along x (esds too), to compare relative
    changes; the axis title adds "÷ first".
  - **esds:** error bars. In a results file a value's esd is the column to its right when
    that column's name contains "esd"; in `.riet` files wt%, cell and volume have esds. TOPAS
    writes esds only when the `.inp` has `do_errors`; without it they are all 0 and no bars
    show.
- When none of the ticked files is a Rietveld fit there are no refined values to plot, and the status area
  says so.
- **Defaults:** from `.riet` files, Rwp, R_Bragg, volume and wt%; from a file, Temperature,
  r_wp, gof and every column starting `perc`, then columns not yet used. Switching between the
  two sources resets every plot to that source's defaults.
- A dotted line marks the current pattern. **Click a point** to make its file the Model shown,
  then pick the Single tab to see that fit. For a results file this works when a row names the
  `.riet` file (as `filename_reel` does in the Durham sequential files).

**Sequential refinements.** A `num_runs` refinement writes one `.riet` per run only when each
run's file name differs, e.g.
`macro rietFileName { riet_files/##File_Name(Run_Number)##_##Range_Num(Run_Number)##.riet }`
used in every `Rietveld_Plot_` call. Open that folder with **Open folder…** and tick
**auto-rescan on change** (5), or start the plotter with `riet_files --rescan --trends` (2).

<!-- panel: save -->
## 12. Save / Export

The **Save / Export** panel has three groups, closed when the page opens: Plots, Patterns and
Session. Click a heading to open it. Saving the settings is in Settings (14).

### Plots

- **File** and **Save:** type a file name, or press **Save as…** to choose a folder and name in
  a dialog (the path goes into the File box; press Save to write it). A bare name is saved next
  to the data. The extension sets the format:
  - `.png` (dpi beside the buttons), `.svg` or `.jpg`: drawn by the browser from the plot on
    screen;
  - `.pdf` (vector, made by Chrome or Edge in the background, ~30 s) or `.html` (interactive):
    drawn again with every data point, so an HTML file can be zoomed into in full detail.

  Save saves the view shown: single, overlay, waterfall or surface.
- **Save all models as PNG** writes one PNG per file in the Model list (`.riet` or pattern), in
  the single view, next to each file.
- **Size:** the width × height of the exported plot, in mm. Choosing a Preset (6) sets it too.
- **Show at export size:** off (the default), the plot fills the space beside the panel and is
  redrawn when the window changes; on, it is drawn at the Size above, as it will be
  exported (scroll to see it all). Exports always use that Size.
- **export dark (dark theme only):** with Theme dark, exports are normally drawn light (white
  background, the usual colours), as journals and most slides need. Tick this to export them
  dark, as on screen. With Theme light it does nothing.

### Patterns

**Write patterns as shown** writes the pattern shown (in overlay, waterfall and surface: every
ticked pattern) as `<name>_manipulated.xye` next to its data file, one file per pattern.

- Each file holds x, intensity and esd, with Manipulate pattern (7) applied: shifted, background
  subtracted, normalised and scaled as on screen. The waterfall step and Magnify are not
  applied.
- The esd is the file's own (an `.xye`'s third column) or √counts, times the same factors.
- x is 2θ unless **x in the units shown** is ticked (then d or Q, as the X axis shows).
- Header lines (the source, the background method and its settings, the factors) start with
  `'`, TOPAS's comment mark, so TOPAS reads the file as it is.
- An existing `_manipulated.xye` of the same name is replaced. A pattern that was itself read
  from a `_manipulated.xye` is not written (it would overwrite its own source): rename that
  file first.

### Session

- **Save session…** saves everything loaded in one zip, `<name>_topasaid.zip` by default: the
  Model list's files and the one shown, the settings, the Multiple patterns ticks, scales and
  colours, the entries list with its ticks, scales, colours and scores, its stick files and
  peak lists, the labels, the Trends results file, the `.inp` shown (for reference), and the panel open.
  Send the zip to a colleague, or keep it with your notes, to come back to the plot as it was.
- **include the library entries as sticks** (on by default) also stores each library entry's
  lines as a stick file, so the entries are drawn on a computer without your library (where
  the library has them, it is used as usual).
- **Open session…** (Open / import, 5), or the zip given to **Open…**, the path box or the
  command line, opens it again. The zip is unpacked into a folder of the same name beside it
  (`sample_topasaid\`; `sample_topasaid_2\` when that folder holds a different session; a
  temporary folder when the zip's folder cannot be written to), and the page reloads to show
  the session. The unpacked files are copies: Refresh and auto-reload follow them, not your
  originals.

<!-- panel: rietveld -->
## 13. Rietveld set up

Turns the entries you picked into a TOPAS refinement, built and run by Claude. **Instrument** and **Slits**
are greyed out until a pattern is open; scoring and Entry to pattern (10) use them too. The rest is greyed
out until a library entry is also ticked: stick files and peak lists cannot be refined.

1. Tick the library entries to refine in Search match (10).
2. Choose the **Instrument** and **Slits** that measured the pattern. **Data file** is the
   pattern's own file unless you type another.
3. Press **Write Rietveld job**. The plotter writes a job file next to your data and shows a
   command, `/topasaid-build "…"`, with a copy button.
4. Then either:
   - paste the command into Claude: it builds the TOPAS `.inp` (with the quantitative-analysis
     rules) and runs it; paste it when you want to discuss the result with Claude; or
   - press **Run in Claude** (Windows): a new Claude Code window opens and builds and runs the
     job by itself. That session does not know your conversation and asks for its own
     permissions.

After **Run in Claude** the fit opens here by itself when TOPAS first writes it, and is read again after
each later run of the refinement (with **auto-reload on change** ticked under Open / import). If you have
gone on to another file meanwhile, the fit is added to Models and your file stays shown. **New** stops the
waiting. If you pasted the command instead, open the fit when the run has finished. TOPAS runs one job at a time, so let one finish
before starting the next. You can also simply describe the refinement you want to Claude.

<!-- panel: settings -->
## 14. Settings

### Save settings

- **Save settings** stores everything for this file (style, zoom, phases, colours, library
  entries, background settings) in `<name>_rplot.json` beside it. It is loaded next time you
  open the file, and used by `--export`. Keep the `.riet` and its `_rplot.json` to reproduce a
  figure exactly. The pattern list of overlay and waterfall (which files, ticks, scales) and the
  labels are not saved: Save session… keeps them (12).
- **Save as my defaults** makes the current style and display choices the starting point for
  every plot.

### Search-match database

**Download database…** gets a ready-made library for Search match (10), so that you need not build
one. The entries come from the Crystallography Open Database (COD).

1. Choose the database. **Inorganic** has about 59,000 entries and is 6 MB; **Inorganic and organic** has
   about 480,000 and is 48 MB. The one with CIFs is greyed: it is not available yet.
2. Choose where to keep it: `topasaid_database` in your home folder unless you change it. Each
   database gets a folder of its own there, and libraries you already have are left alone.
3. Press **Download**. **Stop** ends it and leaves nothing behind.

The file is checked, then becomes the default library, and the one Search match uses. To go back to another one, pick it there and press **Set as default**.

It is a compressed library: the strongest 20 lines of each entry, to d = 1.34 Å. It has no CIFs,
so **Write Rietveld job** (13) cannot use its entries.

If you use it in published work, please cite the COD and the original authors of the structures.

## 15. Problems

| Problem | What to do |
|---|---|
| "not a .riet file (no RP_Pattern block first)" | The file was written by older macros: re-install `topasaid_macros.inc` in the TOPAS folder (1) and run TOPAS again |
| The `.riet` is not written | The output folder must exist; check the calls name the file (1) |
| The plot does not update | Check **auto-reload on change**, or press **Refresh**. Sequential refinements (`num_runs`) overwrite the file, so only the last run is shown, unless each run writes its own `.riet`: then Open folder… and **Rescan folder** / **auto-rescan on change** (5, 11) |
| The browser shows an older plot | Another plotter is still running: each one takes the next free port, so use the address printed in the terminal, or stop the old one with Ctrl+C in its terminal (or close its tab: it stops 3 minutes later) |
| Overlay, Waterfall and Surface are grey | They need two or more patterns: open several files or a folder, or a file with several patterns (8) |
| Overlay or waterfall is slow | Untick patterns (**Tick 1 in** *n*), or use Surface: more than a few hundred curves slow the browser |
| A long pattern looks coarse for a moment after zooming | The plot redraws the zoomed range in full detail a moment later (3) |
| The subtracted background rides into the peaks or misses a rising edge | Change **smooth** under Manipulate pattern → Bkg model (AsLS): larger is stiffer (7) |
| No library / search finds nothing | Pick the library file: Search match, step 1 (10), or download one (14) |
| Download database cannot read the list, or fails | Check the internet connection (a proxy or firewall can block it) and try again; the message gives the address, to download the file in a browser and pick it with **Select database** (10) |
| No Score+add or Score entries buttons | Install topas-search-match beside topas-inp-writer |
| Add selected, Add all and Score+add are grey | Type a search chemistry first (10) |
| Write Rietveld job is grey | Open a pattern and tick at least one library entry (10); stick files and peak lists do not count (13) |
| A broad pattern from Entries to pattern is cut off at its ends | Set **x min** and **x max** wider (10) |
| Clicking a peak adds no label | Turn on the label button above the plot, and use the single, overlay or waterfall view (9) |
| Library lines in the wrong place | The pattern's wavelength must match the library's; a note on the plot warns when it does not. For a plain pattern without a wavelength in its file, give `--wavelength` (2) |
| PDF export fails | It needs Chrome, Chromium or Edge; export `.svg` instead |
| The arrow keys do nothing | Click on the plot first, out of any text box |
| Open…, Open folder… or Save as… says there is no file dialog | The dialogs need Python's Tk (on Linux: the `python3-tk` package). Paste the path in the box beside the button instead (a session zip too); Save session… needs the dialog |

The plotter needs Python 3.11 or later (3.10 with the `tomli` package) with numpy, scipy (the
background of plain data files and the peak search), plotly, dash and
dash-bootstrap-components (2.x); Chrome, Chromium or Edge for PDF export; and Pillow, if
installed, to write the dpi into JPG exports. For anything else, ask Claude.
