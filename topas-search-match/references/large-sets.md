# Large sets: from many patterns to Rietveld fits

For analysing tens to thousands of patterns from one instrument and similar chemistry try: **cluster → search-match a few patterns of each cluster → refine against every pattern → check every residual.**

- Clusters and NMF: topas-inp-writer's `references/35-multivariate-conventions.md`. Read it first.
- Each identification follows `search-match-conventions.md`; each refinement follows topas-inp-writer's `references/27-rietveld-workflow-conventions.md` ("file 27").
- **Tested on simulated laboratory patterns only.** Say so with the results.

Every rule has a tag like `(LS3)` so it can be cited or changed precisely.

## Commands

```
python large_set.py cluster  PATTERNS --out DIR --elements Zn O Al ... [--instrument "NAME"] [--slits fixed|variable]
                             [--no-organic] [--lib LIB] [--template FILE] [--cut D]
python large_set.py identify DIR
python large_set.py identify DIR --keep NAME=ID ... --eliminate NAME=ID ...     # answers to its questions
python large_set.py nmf      DIR                                                # optional
python large_set.py refine   DIR
python large_set.py report   DIR
```

- `PATTERNS`: files, one folder, or `--list FILE`.
- **Library:** full or compressed. With a compressed one, `identify` takes the structures it needs from `cif.zip`. If they are not on this computer it stops and says how many: ask the user, then run `identify DIR --download` to get them from COD.
- Run `identify` and `refine` in the background. A step that was stopped goes on where it left off.
- `identify` ends with its questions: phases on which the elimination criteria disagree. Put them to the user together. Use `--on-doubt keep` or `drop` only if the user wants no questions, and say so with the results.
- Results: `DIR/large_set_report.md`, and `large_set_results.txt` with one row per pattern.

## Rules

**(LS1) Identify real patterns, a few per cluster:** the most and the least typical of each, and every pattern that is not part of a cluster. Ask for the elements and the instrument, as for a single pattern. Use `--no-organic` for an inorganic set, even if its elements include C and H. Keep the suggested cut.

**(LS2) NMF is an optional check on the phase list:** does a component match none of the phases found? Expect a false alarm or two.

**(LS3) Refine every pattern with its cluster's phases,** starting from the fits of the identified patterns. Take each structure's library entry from the best-fitting pattern with at least `ENTRY_WT` wt% of it. Drop weak phases one at a time, the weakest first. If a whole cluster fits clearly worse than the others, look at its difference curves. Do not judge by a fixed GoF: on real data, peak-shape errors raise it even when the phases are right.
- Misfit at the positions of the calculated peaks: peak shape, or preferred orientation if the intensities are wrong.
- Peaks with no calculated peak: a missing phase. Recheck the cluster's identified patterns.

**(LS4) Check every residual; never skip this.** Clusters do not show minor phases. `refine` tries the structures found elsewhere in the set; a pattern with a peak that none of them explains goes back to search-match, by hand.

**(LS5) A good GoF does not mean the phases are right.** Look for:
- preferred orientation, which hides minor phases (gypsum, calcite, micas);
- an amorphous hump fitted by a false phase with very broad peaks;
- structures with nearly the same pattern (spinel and gahnite): report both as possible.

**(LS6) Run one TOPAS job at a time, and give the user a time first:** on a slowish laptop, about a minute and a half per pattern identified and 4 s per pattern refined.

**(LS7) Report** the number of clusters and the cut, the patterns identified, each cluster's phases, the patterns set aside and why, and how many fits the residual check changed.
