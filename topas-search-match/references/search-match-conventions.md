# Search-match conventions

Rules for phase identification: library → screen → rank → verify → report. They add to topas-inp-writer's `references/27-rietveld-workflow-conventions.md` ("file 27"), whose multi-phase and quantitative rules govern every TOPAS stage here. File 27 is cited by topic. These rules are for one pattern; for many, read `large-sets.md` first.

Every rule has a tag like `(SM7)` so it can be cited or changed precisely. **The numbers are for this file only:** `SKILL.md`, the scripts and other references name a rule by its topic. A new rule goes under its heading and takes the number before it with a letter (SM12a).

The rules name each number (`Z_ADD`, …); its value is in the **Thresholds** table at the end, which the scripts read. Change a value there, never in a script.

## Who decides what

**(SM1) Scripts produce every number:** scores, Rwp, wt%, accept/eliminate decisions and confidence. Never re-score, re-rank or edit a result by hand.

**(SM2) Claude decides only:** which 2–4 combinations to verify (with a reason for each), which phases `accept` starts from (SM18), which alternative of a slot to try (`--alt`), and whether a phase needs a PO test (SM26).

**(SM3) The chemistry comes from the user.** Never guess the elements; ask if they are unclear. The same goes for precursors (`--precursors`), required elements (`--require`), and exclusions, element counts, groups and `*` in a `--chemistry` query (SKILL.md "Chemistry").

**(SM4) tc.exe is single-instance:** one TOPAS job at a time, every call with a timeout.

## Library

**(SM5) Preview every COD fetch (`--dry-run`).**
- Make one query per chemical subsystem. One searched within `SEARCH_MAX_AGE_DAYS` is not queried again (`--refresh` forces it).
- A COD id already in the library, whatever its status, is never downloaded again.
- Requests go one at a time, `COD_PAUSE_S` apart (`--pause`). A failed one is retried up to three times; a download that still fails is left for the next fetch.
- Above `CONFIRM_ABOVE` new files (`--confirm-above`) the script asks: never pass `--yes` without the user's answer.

**(SM6) Every exclusion is logged with its reason.** The report lists those made by the screen.
- Not downloaded: organics (`--include-organics` keeps them); entries above `HIGH_PRESSURE_KPA` (`--include-high-pressure` or `--cod-ids` keeps them); entries without coordinates or on hold.
- In the library but not usable: a CIF with no atom sites (`nosites`); a cell mass off by more than `MASS_TOL`, or a mean displacement parameter above `ADP_MAX_BEQ` (`rejected`).
- Left out of the screen: entries above `HIGH_PRESSURE_KPA`; entries with no formula, when the screen names elements; solids of one gaseous element (O₂, N₂ …), unless `--include-molecular`.

**(SM7) An entry's file stem `<entry id>_<formula>` is its `phase_name` in every .inp.** Take paths from the `entries` table; never build one from an id. The formula comes from the CIF's formula sum and Z (`smcommon.formula_name`):
- Z = 1 with whole-number counts: divided by their greatest common divisor (`O192 Si96` → `SiO2`); otherwise the counts stay as the CIF gives them (`Hg2Cl2`);
- elements in the IUPAC 2005 sequence, most electropositive first (`O3 W1` → `WO3`); organics (C and H, fewer than 3 O per C) in Hill order;
- a count of 1 dropped, a decimal point written `p`, cut at 40 characters.

Searches use the CIF's own formula, not the stem. Each entry also has a display **label** (`library.entry_label`), e.g. a structural formula with the mineral name and polymorph in brackets: for showing only, never a key or a file name. `library.py rename-stems` and `library.py labels` bring an older library up to date.

**(SM8) An own CIF of a structure already in the library is not imported again:** same elements and space group, cell lengths within `DUP_CELL_TOL`, angles within 0.5° (`--allow-same-structure` overrides). COD fetches keep their duplicates, which the screen groups (SM11); a compressed library folds them (SKILL.md "Adding to it").

**(SM9) Simulate in TOPAS batches of `BATCH` structures (`--batch`);** a failing batch is bisected to the bad CIF.

**(SM10) The library is instrument-independent; the instrument is the user's, per pattern.**
- Ask for each pattern's radiation (anode, Kα1 + Kα2 or Kα1 only, or λ), monochromator and slits. Never assume the default for another instrument.
- Pass them to the screen: `--instrument` (an entry of topas-inp-writer's `instrument_descriptions.toml`), `--slits`, `--wavelength`. Give verify the matching template.
- Use the general peak shape (`instrument.toml`) unless the user has a measured one. The screen uses it only as a tolerance; sample broadening is refined in the Rietveld stage.
- Intensities for another instrument are computed in memory; the library is not changed.
- A library may limit organic entries to a 2θ range and an intensity cut (`lines_tth_max`, `lines_cut`); above its range an entry predicts no lines.
- **For maintenance: how the COD master library was simulated.** TOPAS, `iters 0`, with `instrument.toml`'s default: `BB_CuKa2_PSD Durham d7/d9` (Cu Kα1+Kα2, no monochromator, fixed slits), 5–130° 2θ (organics to 70°). Peak shape:
  ```
  Simple_Axial_Model(!axial, 5.653)
  TCHZ_Peak_Type(!pku, 0.00027, !pkv, -0.00053, !pkw, -6.17e-05, !pkz, 0.0, !pky, 0.0269, !pkx, 0.0166)
  ```
  The library's `instrument` table records all but the 2θ range. Stored d and `I_no_scale_pks` contain no LP or peak shape, so another instrument needs no new simulation.

## Screen

**(SM11) Look-alikes share one shortlist slot:** similarity ≥ `GROUP_SIMILARITY` with a cell shift up to `GROUP_SHIFT`. One entry represents the slot and is ranked; the others are listed for `--alt`. The representative is:
1. the entry the user has flagged preferred (`library.py prefer`), if there is one;
2. otherwise, among members scoring within 20% of the best, the compound measured nearest the sample temperature (within 30 K, or no temperature given, counts as at it), and of its entries one with thermal parameters above zero.

Set or clear the flag, or an entry's note (`library.py note`), only when the user asks.

**(SM12) Take the screen table as it is** (SM1). The score penalises strong predicted lines that are absent (`W_ABSENT`, `DETECT_MARGIN`) and observed peaks left unexplained (`W_UNEXPLAINED`), within a cell scale of ±`CELL_RANGE` and a displacement of ±`DISP_RANGE`.

**(SM12a) Quick screen above `QUICK_AUTO` candidates.** It ranks every entry by an approximate score and scores only the best exactly, until the leading groups stop changing. It is faster on large libraries and gave the same picks in tests. Say so when it was used. Use `--exact` when the user asks or a result looks doubtful (`--quick` forces the quick screen); never add phases by hand instead.

**(SM12b) Coverage, cold organics and the cell refit.**
- Coverage: each positive score is multiplied by the share of the peak area the candidate explains (`NOCHEM_COVER`, `CHEM_COVER`). Scores rank candidates and are not probabilities: a phase that makes up a third of the pattern scores about 0.5.
- Cold organics: an organic entry measured below `ORGANIC_COLD_K` is scored with its expected expansion to the sample temperature (`ORGANIC_ALPHA`) and wider line tolerances (`ORGANIC_SPREAD`).
- Cell refit: with a library that stores hkl, the best `REFIT_N` organic entries of each round have their cell and displacement refitted to the peaks, and keep the better score; the other organics' scores are multiplied by `REFIT_KAPPA`. Inorganic entries are not refitted, as chance cells can displace true phases.

An entry with a changed cell is flagged, and the TOPAS models start from that cell.

**(SM13) Wide-cell pass: off by default,** because with coverage on (SM12b) it mostly adds false picks. It runs only with coverage off (`NOCHEM_COVER`, `CHEM_COVER` 0) or `WIDE_WITH_COVER` set in `scoring.py`. When more than `WIDE_TRIGGER` of the peak area is unexplained after the residual rounds, up to two more rounds score the remaining entries and the phases already picked with the cell free over ±`WIDE_CELL_RANGE`. A match needs `WIDE_MIN_HITS` lines and a weighted score of `WIDE_MIN_SCORE`; it is flagged with its cell change, and the TOPAS models start from that cell.

**(SM14) Main phase missing: stop and ask (SM32); do not rank fragments.** The screen warns when more than `MAIN_MISSING_FRACTION` of the peak area is unexplained, and rank when its all-phase Rwp exceeds `RANK_RWP_ALARM`. The screen also gives two hints (not for a screen of given entries only, as in the plotter):
- a cubic indexing of the strongest unexplained peaks (`INDEX_TOL_DEG`, `INDEX_MIN_FRACTION`): with a large cell almost any set of peaks indexes, so do not rely on it;
- up to five structure-type analogues, inorganic entries from other chemistries that match with the cell free over ±`WIDE_CELL_RANGE`: suggestions only, never shortlisted (SM3).

**(SM15) High-temperature entries (`HIGH_T_K`) and satellite lines (Kβ, W Lα) are flags, not filters.** Satellites are not counted as unexplained peaks. The peak search strips Kα2 with the instrument's own doublet, and not at all for Kα1-only data.

## Rank

**(SM16) Rank by one all-phase TOPAS refinement of the shortlist** at file 27's reduced 2θ range (`SCREEN_FINISH`). Stage A refines scales only; stage B adds each phase's cell, size (at least `SIZE_FLOOR_NM`) and Gaussian strain (at most `STRAIN_MAX`). A strain at its lower limit is normal. NNLS is reported for comparison only; use the TOPAS order.

**(SM17) `start_X` follows file 27's start_X rule** over the phases in the model; `finish_X` is `SCREEN_FINISH` until the full-range stages.

## Verify

**(SM18) Start `accept` from the top phase(s) of the rank table,** not from screen slot 1, skipping any that the elimination rule (SM21) flags: they fit by distorting, not by matching. `rank` prints the start (`Start accept from:`).

**(SM19) The add-a-phase test is file 27's, with the cell free within ±`TRIAL_CELL_RANGE`,** as a CIF cell is rarely the sample's. The candidate's coordinates and size are fixed and its scale refines. Only candidates that pass the prefilter (SM24) are run. A candidate qualifies when:
- its significance (SM23) is `Z_ADD` or more;
- it refines to at least `WT_FLOOR` wt%;
- its line evidence is acceptable (SM23): at least one supporting line, and contradicted lines no more than a quarter of the supporting ones beyond the first (so none when only one line supports it);
- it has a line of its own (SM19a).

The most significant one is added and the rest are re-tested. A phase with one supporting line is added but reported as *possible*. Its strongest unoverlapped line (other phases below `OVERLAP_FRACTION` of it) is recorded for the report.

**(SM19a) Every phase needs a line of its own:** a supporting line over whose core (half its maximum or more) the other phases give less than `OVERLAP_FRACTION` of it. Without one, a phase mostly fits another phase's intensity errors, often at a large wt%, and neither z nor wt% exposes it.
- At the end of `accept`, phases without such a line are dropped one at a time, lowest z first (`--keep` overrides), and re-tested (SM22).
- A real phase hidden in this way is not added either: the report lists it as *possible*, with the reason.
- `combos` does not refuse such a phase, but the report marks it "none its own".

**(SM19b) A poor fit: try the look-alikes of another compound.** When no candidate qualifies and GoF is still above `SWAP_GOF`, each phase in turn, the largest first, is replaced by the best entry of each other compound in its slot (at most `SWAP_MAX`). The best replacement is kept if GoF falls by the fraction `SWAP_GAIN` or more; the sweep (SM25), the add-a-phase test and SM20 then run again. Phases given by `--keep` or `--alt` are not replaced. The report lists each replacement.

**(SM20) Start phases earn their place.** At the end each is removed in turn; if its significance (SM23) is below `Z_ADD` it is dropped, logged and re-tested (SM22).

**(SM21) Elimination is file 27's rule.** The two criteria are:
- the cell drifts by more than `CELL_DRIFT` with the size at `SIZE_FLOOR_NM` or the strain at `STRAIN_MAX`;
- the phase is below `WT_FLOOR` wt%.

A phase that meets both is eliminated. If it meets only one, `accept` stops with `decision_needed`: ask the user (`--keep` / `--eliminate`).

**(SM22) Eliminated phases are re-tested at the end** by a real trial refinement, without the prefilter.

**(SM23) Significance, not a fixed Rwp drop.** The Rwp drop depends on the phase's amount, the pattern and the fit, so it is no test of presence. Instead:
- Significance: z = √(Δχ² / s²), with Δχ² between the models without and with the phase on the same points, χ² = Σ w (Yobs − Ycalc)².
- Variance per unit weight: s² = χ²/(N − P) × (1 + ρ)/(1 − ρ), with ρ the lag-1 autocorrelation of the weighted residuals of the model *with* the phase (Bérar & Lelann's correction).
- Lines: a resolved line group at `LINE_Z` σ or more in the residual of the model without the phase supports it. One expected at 2 × `LINE_Z` σ or more but found at under a quarter of its refined height contradicts it.
- Detection limit LOD₃: the wt% at which the phase would reach z = 3 on this pattern.

Two models on the same range are compared in the same way (SM27, SM28).

**(SM24) Prefilter.** Before each round of trials, every candidate's matched-filter z on the current residual is computed from its library sticks, with no TOPAS run. Only candidates at `Z_TRIAL` or more get a trial; the rest are logged as showing no sign in the residual.

**(SM25) Weak-phase sweep: minor phases the screen missed.** At the start of `accept`, the entries in the screen's chemistry that were not shortlisted (look-alikes and excluded entries aside) are tested on the rank model's residual with SM24's filter. Those reaching `Z_SWEEP` join the candidates: the best entry per formula and space group, at most `SWEEP_MAX` in all.

**(SM26) PO only for a reason:** March–Dollase along the seven low-index directions first; spherical harmonics of order ≤ 4 only for a major phase where March–Dollase fails.

**(SM27) Combinations less than `Z_ADD` from the answer (SM23) are reported as alternatives.** If the best two are that close, ask the user (SM32). Compare Rwp only on the same 2θ range: `combos` runs the accept model beside the combinations.

**(SM28) The best model is the answer.** A combination that beats the accept model at `Z_ADD` or more (SM23), with every phase at `WT_FLOOR` or more, replaces it in the report and job.json, and gets its own removal test.

## Report

**(SM29) Confidence,** from the removal test (SM23):
- **High** (`definite` in job.json): z ≥ `HIGH_Z`, two or more supporting lines, acceptable line evidence (SM19), at least `WT_FLOOR` wt%, no cell or limit flag. A phase alone in its model is High unless flagged.
- **Medium** (`maybe`): z ≥ `Z_ADD`, acceptable line evidence, at least `WT_FLOOR` wt%. A phase with one supporting line is *possible* and at most Medium.
- **Low** (`maybe`): otherwise.

The report lists every candidate of the last round that was not added: *possible* (z ≥ `Z_ADD` but failing another test), *not detected* with its LOD₃, or not run (prefilter).

**(SM30) Weight percents are indicative.** While the verification template is provisional, every report says so.

**(SM31) A broad hump is reported, not chased:** one positive residual wider than `HUMP_WIDTH` and above `HUMP_FRACTION` of the background means possible amorphous or unknown content. Never hunt for phases outside the shortlist by hand.

## Stop and ask the user

**(SM32) Stop and ask when:**
- a fetch needs confirmation (SM5);
- the screen or rank says a main phase is missing (SM14);
- `accept` needs a decision (SM21);
- the best two combinations are within the threshold (SM27);
- the template is provisional and a final quantitative answer is wanted (SM30);
- a hump remains (SM31).

## Calibration

**(SM33) Change thresholds and scoring weights only from tests on many patterns of known composition,** never to fit one pattern.

## Thresholds

Read by the scripts: keep one row per name, with the value in the second column. Change a value only as SM33 says.

| Name | Value | Script | Meaning |
|---|---|---|---|
| `CONFIRM_ABOVE` | 200 | library | ask before downloading more new COD files than this (SM5) |
| `COD_PAUSE_S` | 1.0 | library | seconds between requests to COD (SM5) |
| `BATCH` | 100 | library | structures per TOPAS simulation run (SM9) |
| `MASS_TOL` | 0.02 | library | largest fractional cell-mass mismatch accepted (SM6) |
| `ADP_MAX_BEQ` | 10 | library | largest mean beq accepted, Å², weighted by scattering power (SM6) |
| `DUP_CELL_TOL` | 0.01 | library | own CIFs: cell lengths within this fraction are the same structure (SM8) |
| `SIG_MULT` | 5.0 | screen | peak-search prominence threshold, in σ of the background |
| `W_ABSENT` | 0.5 | screen | penalty weight for strong predicted lines that are absent (SM12) |
| `W_UNEXPLAINED` | 0.05 | screen | penalty weight for observed peak area left unexplained (SM12) |
| `CELL_RANGE` | 0.005 | screen | cell-scale search range, ± fraction (SM12) |
| `CELL_PENALTY` | 0.10 | screen | score penalty at the edge of `CELL_RANGE`, growing quadratically |
| `DISP_RANGE` | 0.30 | screen | specimen-displacement search range, ± °2θ at θ → 0 (SM12) |
| `DETECT_MARGIN` | 1.5 | screen | a predicted line counts as absent only above this × the detection limit (SM12) |
| `EXPLAINED_FRACTION` | 0.3 | screen | an observed peak is explained when less than this fraction of its area is left |
| `GROUP_SIMILARITY` | 0.85 | screen | look-alike similarity, cosine of smeared stick patterns (SM11) |
| `GROUP_SHIFT` | 0.01 | screen | largest cell-scale difference between look-alikes, fraction (SM11) |
| `NOCHEM_COVER` | 1.0 | screen | coverage exponent with no chemistry (> 500 entries); 0 = off (SM12b) |
| `CHEM_COVER` | 1.0 | screen | coverage exponent otherwise (SM12b) |
| `ORGANIC_COLD_K` | 250 | screen | organic entries measured below this temperature, K, are expanded to the sample temperature (SM12b) |
| `ORGANIC_ALPHA` | 50e-6 | screen | that expansion, isotropic, per K (SM12b) |
| `ORGANIC_SPREAD` | 40e-6 | screen | its anisotropic part: each line's tolerance widened by 2 tan θ × this × ΔT (SM12b) |
| `REFIT_N` | 200 | screen | organic entries refitted after each round, best first; library with hkl (SM12b) |
| `REFIT_KAPPA` | 0.7 | screen | factor on the scores of the organic entries not refitted (SM12b) |
| `QUICK_AUTO` | 5000 | screen | the screen is quick above this many candidates (SM12a) |
| `WIDE_TRIGGER` | 0.15 | screen | unexplained share of the peak area that starts the wide-cell pass (SM13) |
| `WIDE_CELL_RANGE` | 0.03 | screen | ± cell range of the wide-cell pass and the analogues, fraction (SM13, SM14) |
| `WIDE_MIN_HITS` | 4 | screen | lines a wide-cell or analogue match must hit (SM13, SM14) |
| `WIDE_MIN_SCORE` | 0.1 | screen | lowest weighted score of a wide-cell match (SM13) |
| `MAIN_MISSING_FRACTION` | 0.4 | screen | unexplained share of the peak area that raises the main-phase-missing warning (SM14) |
| `INDEX_TOL_DEG` | 0.04 | screen | 2θ tolerance, degrees, of the cubic indexing of unexplained peaks (SM14) |
| `INDEX_MIN_FRACTION` | 0.7 | screen | share of the strongest unexplained peaks a cubic cell must index (SM14) |
| `HIGH_PRESSURE_KPA` | 110 | library, screen | entries recorded above this pressure are not downloaded or screened; just above 1 atm (SM6) |
| `SEARCH_MAX_AGE_DAYS` | 365 | library | a COD subsystem searched within this many days is not queried again (SM5) |
| `HIGH_T_K` | 373 | screen | entries recorded above this temperature are flagged (SM15) |
| `SCREEN_FINISH` | 70 | verify | finish_X of the reduced-range runs, °2θ (SM16, SM17) |
| `SIZE_FLOOR_NM` | 10 | verify | lower bound on crystallite size in screening runs, nm (SM16, SM21) |
| `STRAIN_MAX` | 1 | verify | upper bound on the Gaussian strain c of `gauss_fwhm = c Tan(Th)`, °2θ, in screening runs (e0 ≈ 0.2 %); set as `prm cgs … max 1` in the template, so change both (SM16, SM21) |
| `Z_ADD` | 3.0 | verify | significance, σ, to add or keep a phase, and for one model to beat another (SM19, SM20, SM23, SM27, SM28) |
| `HIGH_Z` | 5.0 | verify | removal significance, σ, for High confidence (SM29) |
| `LINE_Z` | 2.0 | verify | a line group supports a phase at this many σ; one expected at 2 × this but absent contradicts it (SM23) |
| `Z_TRIAL` | 1.0 | verify | matched-filter z on the residual at which a candidate gets a TOPAS trial (SM24) |
| `Z_SWEEP` | 2.5 | verify | matched-filter z on the rank residual at which an entry outside the shortlist joins the candidates (SM25) |
| `SWEEP_MAX` | 5 | verify | most entries the weak-phase sweep adds (SM25) |
| `WT_FLOOR` | 1.0 | verify | lowest wt% at which a phase is added or kept without question (SM19, SM21) |
| `CELL_DRIFT` | 0.005 | verify | cell change, fraction, that is flagged (SM21) |
| `OVERLAP_FRACTION` | 0.2 | verify | a line is unoverlapped where other phases give less than this fraction of it (SM19, SM19a) |
| `TRIAL_CELL_RANGE` | 0.01 | verify | ± fraction the candidate's cell may refine in the add-a-phase trial (SM19) |
| `RANK_RWP_ALARM` | 40 | verify | all-phase rank Rwp above which a main phase is taken to be missing (SM14) |
| `SWAP_GOF` | 1.5 | verify | GoF above which look-alikes of another compound are tried (SM19b) |
| `SWAP_GAIN` | 0.05 | verify | the fraction by which GoF must fall for one to replace a phase (SM19b) |
| `SWAP_MAX` | 3 | verify | most compounds tried for each phase (SM19b) |
| `Z_LOOK` | 5.0 | large_set | matched-filter z at which a structure found elsewhere in the set is tried on a pattern's residual (`large-sets.md`) |
| `SET_GOF` | 2.0 | large_set | a pattern identified with a worse fit lends its cluster no entry of its own if another pattern has the same structure (`large-sets.md`) |
| `ENTRY_WT` | 10.0 | large_set | a structure's entry is taken from the patterns with at least this many wt% of it, if there are any (`large-sets.md`) |
| `ALIKE` | 0.85 | large_set | two entries are taken as one structure when their simulated patterns correlate this well (`large-sets.md`) |
| `EARLY` | 8 | large_set | patterns of a cluster refined before its starting phases are looked at again (`large-sets.md`) |
| `NEARLY` | 7 | large_set | a phase dropped from this many of those `EARLY` patterns is left off the starting list of the rest (`large-sets.md`) |
| `HUMP_WIDTH` | 8.0 | verify | a residual hump is wider than this, °2θ (SM31) |
| `HUMP_FRACTION` | 0.10 | verify | … and above this fraction of the background (SM31) |
