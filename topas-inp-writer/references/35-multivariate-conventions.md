# Multivariate conventions: clustering and NMF

How to sort and split many powder patterns without knowing their phases:

- **Clustering** (`scripts/cluster_patterns.py`) groups similar patterns and picks a typical one of each group.
- **NMF**, non-negative matrix factorisation (`scripts/nmf_patterns.py`), finds *k* component patterns that add up to all the others.

Claude runs these scripts when the user asks for either method. The user can also run them from the command line, or use the plotter's Multivariate panel (`docs/topasaid_plotter_multivariate.md`).

- To identify and refine the phases of a large set, go on to topas-search-match's `references/large-sets.md`.
- **Tested mostly on simulated laboratory patterns:** treat the numbers here as a guide.

Every rule has a tag like `(MV4)` so it can be cited or changed precisely.

## Which method

**(MV1) Many separate samples: cluster. One gradual series (heating, reaction): NMF.** Clustering cuts a gradual series where nothing sudden happens. NMF needs variety: within one family of similar mixtures its components are not single phases.

**(MV2) Neither identifies a phase or gives wt%.** Phases come from search-match; cells, widths and wt% only from Rietveld on the measured patterns.

## Running them

```
python scripts/cluster_patterns.py FOLDER --out DIR                  # or files, or --list FILE
python scripts/nmf_patterns.py FOLDER --elbow --k-max 12 --out DIR   # suggests k
python scripts/nmf_patterns.py FOLDER --k 4 --out DIR
```

Results, one row per pattern:
- `cluster_results.txt`: cluster, whether it is the typical pattern, distance to the typical one, silhouette.
- `nmf_results.txt`: Rp, fractions, dominant component. The components are in `nmf_components.xy`.

To show them, open the patterns in the plotter and press Load run, or use `topasaid_plotter.py --trends FILE`.

**(MV3) Keep the defaults unless there is a reason:** AsLS background, sample height taken out, √intensity compared, average linkage, suggested cut. Exceptions:
- `--geometry cap` for a capillary; `--radius` if the goniometer radius is not 217.5 mm;
- `--shifts none` when small peak movements are what is being studied.

Always give `--out`, to keep results out of the user's data folder.

**(MV4) One wavelength and one instrument in a run.** Patterns are compared over the range they share. Use `--x` to leave out a holder's or a standard's peaks.

**(MV5) Pass on the notes and cautions printed.** `caution:` means that the groups may not be real: the patterns are all alike, or the clusters are not well separated.

## Reading clusters

**(MV6) A cluster means "the same phases with similar peaks", not "the same composition".** One phase list serves a whole cluster. A solid solution or a long reaction is cut into several clusters.

**(MV7) Minor phases do not show.** A pattern with 0.5–2 wt% of an extra phase sits with the rest of its family. Only the residual of a fit finds it.

**(MV8) The suggested cut is a starting point.**
- It is enough for finding which phases are present.
- Use a finer cut (`--cut`) when differences in amounts or crystallite size matter, or when a cluster's patterns do not fit one phase list. A `note:` names a finer cut when one separates the patterns about as well.
- The suggestion stops at 40 clusters (up to 100 for sets of more than 400 patterns). If a set may hold more kinds of mixture than that, try a finer cut.
- Look at the typical and the least typical pattern of each cluster before relying on it.
- Two clusters that look alike are often one mixture with preferred orientation, another peak width or a moved sample.

## Reading NMF

**(MV9) A component is a hint, not data.** Never refine against a component or report its positions or widths. Its fractions are shares of net intensity, not wt%.

**(MV10) Peaks that move split a phase over several components.** Sample height is taken out first; thermal expansion and solid solution are real, so they are not. A `note:` names components that are copies of one another a small 2θ shift apart: look at both, then add their fractions together. A split by solid solution gets no note.

**(MV11) Do not rely on one *k*.** The elbow is often unclear, and the right *k* for one phase can be wrong for another: compare two or three. A larger *k* always fits better, so a better fit does not justify it. Say so if the run did not converge.
