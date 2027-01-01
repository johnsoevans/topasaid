<!-- panel: nmf -->
## 16. Multivariate analysis

Compares many patterns without knowing what is in them. Two methods share the panel:

- **Clusters** sorts the patterns into groups of similar ones. Use it on a large set of
  samples, to see how many kinds there are and which patterns to look at first.
- **Components (NMF)** finds *k* patterns that sum to create all the others. Use it on
  a series (time, temperature, composition), to see what grows and what goes.

Neither gives phases or weight fractions. They tell you where to use search match (10) and
Rietveld refinement.

The panel has three groups, closed when the page opens; click a heading to open it: **Data**, **Clusters** and
**Components (NMF)**.

To hide the panel, put `"nmf": false` in `.topas_rplot_defaults.json` in your home folder and start the plotter again.

### Quick start

1. Open the patterns: **Open folder…**, or several files with **Open…** (5).
2. To compare only some of them, tick those under Multiple patterns (8). When more than 100 are
   opened, they are ticked evenly so that at most 100 are drawn.
3. Zoom the plot to the range to use, or leave it zoomed out for everything the patterns share.
4. Under Clusters or Components, press **Run on ticked**, or **Run on all** for every pattern in the
   list, ticked or not. Progress is shown in the status area, where
   **Stop** ends it.
5. Choose **Trends** in the top bar to see the results.

A few hundred patterns take seconds; a thousand can take up to a minute. Another run on the same patterns with
the same Data settings is quicker, because they are not read and prepared again.

### Data

These settings are for both methods. They change what is compared, not the plot or your files.

- **Background**, taken off before the patterns are compared:
  - **AsLS:** the estimate set in Manipulate pattern (7);
  - **TOPAS:** the background a fit refined (AsLS for a plain pattern);
  - **none**.
- **normalise by area (for the NMF only):** gives every pattern the same net area, so that a
  stronger pattern does not count for more. Clusters do not depend on the total intensity
  either way.
- **Take out:** a sample mounted high or low has its peaks moved, which can hide that it is the
  same as another. **height** finds each pattern's sample height against similar patterns and
  takes it out; the geometry and radius are the ones in Manipulate pattern. **zero** does it with
  one shift in 2θ. **nothing** leaves the peaks where they are. Points to know:
  - the values found are in the results file, for you to check;
  - the heights are relative to a similar pattern, not absolute;
  - patterns that are all alike are left alone, because small peak movements in such a series
    (heating, say) are probably real;
  - choose **nothing** when real changes of cell are what you are looking for.
- **The folder box:** where the results are written. Left blank, they go to `clusters\` and `nmf\`
  beside the first pattern. A new run overwrites the last one there.

**The buttons.** Clusters and Components have the same three:

- **Run on ticked** uses the ticked patterns. Ticking others afterwards greys the results and marks them
  out of date.
- **Run on all** uses every pattern in the list and leaves the ticks alone. Changing the ticks does not
  put its results out of date, so you can look at a few patterns of a large set.
- **Load run** shows a saved run again without repeating it.

Patterns are put on the first pattern's points, over the range they all share. Patterns
measured at different wavelengths do not line up, and a note says so.

### Clusters

A run compares every pair of patterns and joins similar ones into a tree. Trends then shows
the tree above a map, and the patterns are coloured by cluster in the plots and in the pattern
list, where each row also gets its cluster's number.

**The distance.** 0 means two patterns are the same; 0.5 means they have nothing in common. The patterns are first
smoothed a little (over about half a peak width), so that noise does not keep similar ones apart.
**Compare** sets what it is worked out from:

- **√I** (the default): the square roots of the intensities, so weaker peaks count too;
- **I:** the intensities, so the strongest peaks decide;
- **I + ranks:** the average of I and a rank correlation.

**The tree.** Each pattern is a square at the bottom. Two branches join at the height of the
distance between them. The dashed line is the cut: whatever joins below it is one cluster.

- Drag the dashed line, click at a height, or use the **Cut at** slider. Lower gives more, tighter
  clusters.
- **Suggested cut** separates the clusters best by a standard measure (the silhouette). It is a
  starting point: look at the clusters before you trust it. It gives at most 40 clusters, or a tenth of the number of
  patterns when there are more than 400 (100 at the very most); lower the cut yourself for more.
- **Finer cut:** often two cuts are about equally good, one with fewer, broader clusters and one that splits them
  further, by amounts or peak widths, say. The coarser one is then suggested, a note gives the other, and this button
  goes to it. It is greyed when there is no second one.
- With more than 400 patterns each cluster is drawn as a solid block.

**The map.** Patterns close together are similar. It squeezes many dimensions into two, so
points can look closer than they are; its axis title says how much of the spread it shows.
Believe the tree when the two disagree.

**Clicking.** Click a pattern, in the tree or the map, to show it. Click a cluster's numbered box to
tick just its patterns and overlay them: the quickest way to check a cluster. **Tick all**, above the plot
or under Multiple patterns, brings the rest back.

**Buttons and options:**

- **Tick typical** ticks one pattern of each cluster, the one most like the others: a short list
  to identify.
- **Trends shows:** the tree and map, or the values set up under Trends (11).
- **recolour by cluster**, and **sort by cluster**, which draws a waterfall or surface in the tree's order.
  Sorting needs **Order by: list order** under Multiple patterns.

**What clusters do not tell you:**

- A phase of a few wt% rarely moves a pattern to another cluster. Hover over the points: a
  pattern far from its cluster's most typical one is worth a look.
- Any set can be cut into clusters, even one that changes gradually. A caution is shown when the
  patterns are all alike or the clusters are not well separated.
- A solid solution is cut into pieces, because its peaks move.
- Strong preferred orientation can split samples of the same composition.

### Components (NMF)

NMF (non-negative matrix factorisation) finds *k* component patterns, and an amount of each in
every pattern, that add up to the data as nearly as possible. Nothing is negative.

- **k:** the number of components. Left blank, the elbow suggests one: the error is worked out
  for 1, 2, 3 … up to **k max**, and the suggestion is where adding another stops helping much.
  Check it against the plot; try one more and one fewer.
- A run splits the patterns into these components. Trends shows six plots: the error against *k*; the misfit
  (Rp) of each pattern for every *k*; then for the *k* used the fractions, Rp, amounts and
  dominant component. Click a point to show its pattern.

**What the plots draw:**

- **show the NMF fits:** in the single view, Ycalc, the difference and the components C1, C2 … drawn
  as if they were phases. In overlay and waterfall, set **Show** under Multiple patterns to
  Yobs + Ycalc.
- **Components:** lines, shaded, or stacked up to Ycalc.
- **only components above … %** (off at first; 1 %) hides the small ones. In the single view these are the
  components below that fraction in the pattern shown; in Trends, those below it in every pattern. The fit does
  not change: Ycalc and the difference still include every component.
- **recolour by component:** each pattern in a blend of the component colours, by its fractions. For the main
  component or Rp instead, use **Colour by** in Colours and shading, under Multiple patterns (8). Rp has a colour
  range and a colour bar there, as Rwp does.
- **fraction bars:** in the waterfall, a bar at the left of each pattern split into its fractions.
- **sort by component** draws the patterns in order of component (list order needed, as above).

**Add and view components**, at the bottom, puts the components themselves in the pattern list (8), ticked
alone and in their colours: pick **Overlay** or **Waterfall** to see them.

- Each is drawn in counts, at the size it has in the pattern with most of it, with no background.
- To go back to your patterns, press **Tick all** under Multiple patterns, or untick the components.
- Adding them does not put the results out of date, and new runs leave them out.

The colours by cluster and by component replace each other: the last run made is the one shown,
and the two **recolour** ticks, or **Colour by** under Multiple patterns, switch between them. A run also turns Ycalc
off in overlay and waterfall, and Surface shading on.

**What components are not:**

- **Not always phases.** Phases that always change together end up in one component. A
  phase whose peaks move can need two or more. When two components are the same pattern a little apart in 2θ,
  the panel says so ("C5 and C8 look like one phase, 0.08° apart"): add their fractions together, after checking with
  **Add and view components**. It does not find every split phase, for example a solid solution.
- **Not weight fractions.** A fraction is a component's share of the net intensity. A phase that
  scatters strongly gets more than its wt%.
- **Not certain when k is too large.** If the status line says the run has not converged, the
  fractions may still move: use a smaller *k*.

### Out of date

If you change a setting, or the ticks, after a run, its results are greyed and a note says what
changed. Press **Run** again, or put the setting back. Zooming does not count, nor
does unticking patterns after a cluster run.

### A list in order

**Open…** also takes a `.list` file: a text file with one pattern file a line, in the order you want,
each with an optional number after it (a time or a temperature). The numbers become the `value`
column of the results, and Trends plots against them.

```
scan_001.xye   25
scan_002.xye   50
```

### Files written

| File | Holds |
|---|---|
| `clusters\cluster_results.txt` | a row per pattern: its cluster, the cluster's size, whether it is the most typical, its distance from that one, silhouette, map position, height or zero taken out |
| `nmf\nmf_results.txt` | a row per pattern: Rp, fractions, amounts, dominant component, height or zero taken out; then the elbow |
| `nmf\nmf_components.xy` | the component patterns, each scaled to 100; open it as a pattern or in other programs |
| `nmf\nmf_k3_C1.xy`, … | one component each, in counts, written by **Add and view components** (here for *k* = 3) |
| `nmf\nmf_elbow.txt` | the error for each *k* |
| `cluster_run.*`, `nmf_run.*` | what **Load run** reads |

The results files are plain tables; Trends can plot them (11). A session (12) keeps both runs. Save
all models as PNG draws the patterns without their NMF fits.

### From a terminal, or with Claude

The same methods run without the plotter, and Claude can use them for you:

```
python <skill>/scripts/cluster_patterns.py FOLDER
python <skill>/scripts/nmf_patterns.py FOLDER --k 3
```

Add `--help` for the options. **Load run** opens the results in the plotter.

### Problems

| Problem | What to do |
|---|---|
| "tick two (three) or more patterns" | NMF needs two patterns, clusters three |
| "the patterns share too little x range" | Untick the pattern with the odd range, or zoom to a range they share |
| Everything is one cluster | Lower the cut; or zoom to a range where the patterns differ |
| Nearly every pattern is its own cluster | Raise the cut; try **Take out: height**; check the background |
| Two clusters look the same | Overlay both: often preferred orientation, a moved sample or a different peak width |
| Sorting does nothing | Set **Order by** to list order under Multiple patterns |
| Run or Score is refused | Only one of them can run at a time: wait, or press **Stop** |
