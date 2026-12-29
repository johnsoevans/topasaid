# Search-match conventions

Conventions for phase identification with this skill: library → screen → rank → verify → report. They add to topas-inp-writer's `references/27-rietveld-workflow-conventions.md` ("file 27"), whose multi-candidate-phase and quantitative rules govern every TOPAS stage here. File 27 is cited by topic, never by R number.

Every rule carries a tag like `(SM7)` so it can be cited or changed precisely ("change SM7"). Rules are numbered in file order. A new rule goes under the heading it belongs to and the rules are renumbered: update every citation in this file (and in any project notes outside the skill).

**SM-numbers are confined to this file.** `SKILL.md` and the scripts refer to a rule by topic. The rules name each number (`Z_ADD`, …); its value is in the **Thresholds** table at the end of this file, which the scripts read at start-up. Change a value there, never in a script, so the rules and the code cannot disagree.

## Who decides what

**(SM1) Scripts produce every number.** Scores, Rwp, wt%, accept/eliminate decisions and confidence levels come from the python scripts. Never re-score, re-rank or edit a result by hand.

**(SM2) Claude decides only:** which 2–4 combinations to verify (a reason for each), which phases `accept` starts from (SM18), which alternative of a slot to try (`--alt`), and whether a phase needs a PO test (SM26).

**(SM3) The chemistry comes from the user.** Never guess the elements; ask if they are unclear. Precursors and required elements also come from the user (`--precursors`, `--require`), and so do exclusions, element counts, element groups and `*` in a `--chemistry` query (the plotter's search syntax, SKILL.md "Chemistry").

**(SM4) tc.exe is single-instance:** one TOPAS job at a time, every call with a timeout.

## Library

**(SM5) Preview every COD fetch (`--dry-run`).** One query per chemical subsystem, kept in the library: a subsystem searched within `SEARCH_MAX_AGE_DAYS` is not queried again (`--refresh` forces it); an older one is, in case there are newer COD entries. A CIF is downloaded once: a COD id already in the library, whatever its status, is never downloaded again. COD is asked one request at a time, `COD_PAUSE_S` apart for politeness (queries and downloads; `--pause` overrides it for one run); a failed request is retried up to three times after 2, 4 and 8 s, and a download that still fails is left for the next fetch. Above `CONFIRM_ABOVE` new files (`--confirm-above`) the script asks: never pass `--yes` without the user's answer.

**(SM6) Every exclusion is logged with its reason; none is silent.** The report lists those made by the screen.

- Not downloaded: organics (`--include-organics` keeps them); entries above `HIGH_PRESSURE_KPA`, judged from COD's search results (`--include-high-pressure` keeps them, and so does `--cod-ids`); entries without coordinates or on hold.
- Kept in the library but not usable: a CIF with no atom sites (status `nosites`); a cell mass off by more than `MASS_TOL`, or a scattering-weighted mean displacement parameter above `ADP_MAX_BEQ` (wrong ADP units or a broken structure; status `rejected`).
- Left out of the screen: an entry recorded above `HIGH_PRESSURE_KPA` (one added by `--cod-ids` or as an own CIF); an entry with no formula, when the screen names elements; a solid of one gaseous element (O₂, O₃, N₂ …), unless `--include-molecular`.

**(SM7) An entry's file stem `<entry id>_<formula>` is its `phase_name` in every .inp.** Take paths from the `entries` table; never build one from an id. The formula part comes from the CIF's `_chemical_formula_sum` (or the one derived from the sites) and its Z, by one fixed rule (`smcommon.formula_name`):
- Z = 1 (the formula is the whole cell) with whole-number counts: divided by their greatest common divisor (`O192 Si96` → `SiO2`); otherwise the counts stay as the CIF gives them (`Hg2Cl2`, `Si12O24` with Z = 8);
- elements in the IUPAC 2005 sequence (Red Book Table VI; pymatgen's `iupac_formula` order), most electropositive first (`O3 W1` → `WO3`, `C1 Na2 O3` → `Na2CO3`); organics (C and H, fewer than 3 O per C) in Hill order;
- a count of 1 dropped, a decimal point written `p`; cut at 40 characters.

The stored `formula` stays the CIF's own (its element symbols in their proper case), and searches use it, not the stem. `library.py rename-stems` brings an older library to this rule.

Each entry also has a display **label** (`library.entry_label`), shown in the plotter and the report beside the entry id and never used as a key or in a file name: the CIF's `_chemical_formula_structural` without spaces (`Sr(NbO3)2`) when it names the same elements as the formula (H aside), else the stem's formula; then, in brackets, the mineral name (else a one-word common name such as `ZSM-5`) and the polymorph after " - " in the systematic or common name (`alpha`, `HT`, `B`). At most 60 characters. `library.py labels` sets it for an older library.

**(SM8) An own CIF of a structure already in the library is not imported again:** same elements and space group, cell lengths within `DUP_CELL_TOL`, angles within 0.5° (`--allow-same-structure` overrides). COD fetches keep their duplicates: the screen groups them (SM11). For a compressed library the own CIFs are compared with its entries in the same way, and COD fetches are folded as its build folds them (SKILL.md, "Adding to it").

**(SM9) Simulate in TOPAS batches of `BATCH` structures (`--batch`);** a failing batch is bisected to the bad CIF.

**(SM10) The library is instrument-independent; the instrument is the user's, per pattern.** Ask the user for each pattern's radiation (anode, Kα1 + Kα2 or Kα1 only, or λ), monochromator and slits, and pass them to the screen (`--instrument`, an entry of topas-inp-writer's `instrument_descriptions.toml`; `--slits`; `--wavelength`); never assume the default for a pattern from another instrument, and give verify the matching template. The peak shape is the skill's general high-resolution shape (`instrument.toml`) unless the user has a measured one: sample broadening is refined in the Rietveld stage, and the screen uses the shape only as a tolerance. The library stores raw reflections (d, I without LP) and the derived intensities for `instrument.toml`'s entry; another instrument's are computed in memory and the library is not changed. Changing `instrument.toml` itself recomputes the stored ones in Python. A library's settings may limit organic entries (C and H) to a 2θ range and an intensity cut; each entry records its own (`lines_tth_max`, `lines_cut`), and above its range an entry predicts no lines.

## Screen

**(SM11) Look-alikes share one shortlist slot:** the same phase from different papers, compared on a ln(d) grid allowing a cell shift up to `GROUP_SHIFT` (similarity ≥ `GROUP_SIMILARITY`). The slot's representative is ranked; its alternatives are listed for `--alt`. The representative is the entry the user has flagged preferred (`library.py prefer`) if the slot holds one; otherwise the near-best member measured nearest the sample temperature. Set or clear the flag, or an entry's note (`library.py note`, free text printed wherever the entry is listed), only when the user asks. Both are kept when a COD update replaces the entry.

**(SM12) Take the screen table as it is;** do not re-score it (SM1). Its score penalises strong predicted lines absent above the detection limit (`W_ABSENT`, `DETECT_MARGIN`) and observed peaks left unexplained (`W_UNEXPLAINED`), within a cell scale of ±`CELL_RANGE` and a displacement of ±`DISP_RANGE`.

**(SM12a) Quick screen above `QUICK_AUTO` candidates.** The quick screen ranks every entry by an approximate score (each entry's strongest lines on a coarse grid) and scores exactly only the best-ranked, in batches, until the leading groups stop changing. Tested on CPD-1D and an organic pattern against 2,000–80,000 library entries (26 Dec 2026): the same picks at every size; as fast as the normal screen at about 5,000 entries, 1.3–1.9× faster at 20,000 and 2.5–4× at 80,000 (earlier, 5 patterns against 70,000 entries: the same round 1–3 picks). So `scoring.py` uses it by default above `QUICK_AUTO` candidates (`--quick` forces it, `--exact` forces the normal screen), as the plotter does. Say so when giving the results (the screen JSON records it under `quick`; the report's screen lines say it). Use `--exact` when the user asks for it or a result looks doubtful; never add phases by hand instead.

**(SM12b) Coverage, cold organics and the cell refit.** Each positive score is multiplied by the share of the active peak area the candidate explains (`NOCHEM_COVER`, `CHEM_COVER`), so a candidate whose few strongest lines fall on weak peaks no longer scores near 1 while the strong peaks stay unexplained (a two-way figure of merit). Scores are therefore lower than a plain line-match fraction (a phase that makes up a third of the pattern scores about 0.5); they rank candidates and are not a probability. Organic entries measured below `ORGANIC_COLD_K` are scored with their expected expansion to the sample temperature (`ORGANIC_ALPHA` per K) and wider line tolerances for its anisotropic part (`ORGANIC_SPREAD`); they are flagged with the expansion assumed and the TOPAS models start from that cell. With a library that stores hkl, the best `REFIT_N` organic entries of each round have their cell metric and displacement refitted to the peaks and keep the better of the two scores (the other organic entries' scores × `REFIT_KAPPA`); a refitted entry is flagged with its per-axis cell change and the TOPAS models start from that cell. Inorganic entries are not refitted (a refitted chance cell displaced a true phase in testing).

**(SM13) Wide-cell pass.** When more than `WIDE_TRIGGER` of the observed peak area is still unexplained after the residual rounds, up to two more rounds score the remaining entries, and the phases already picked, with the cell free over ±`WIDE_CELL_RANGE` (a and c apart for tetragonal, hexagonal and trigonal cells, near the best displacement of an isotropic scan), so a phase measured at another temperature or composition is still found. A match must hit at least `WIDE_MIN_HITS` lines and is scored by how much of the unexplained area it explains; it needs a weighted score of `WIDE_MIN_SCORE` or more, is flagged with its cell change (an earlier pick keeps its slot with the new cell), and the TOPAS models start from that cell. **Not run while the coverage factor is on (SM12b), which is the default:** with coverage the pass added only false picks in the benchmark (25–26 Dec 2026), and the phases it used to find are picked in the normal rounds. Its thresholds below apply only when coverage is off (`NOCHEM_COVER`, `CHEM_COVER` 0) or `WIDE_WITH_COVER` is set in `scoring.py`.

**(SM14) Main phase missing.** When more than `MAIN_MISSING_FRACTION` of the peak area is unexplained after the rounds (and the wide-cell pass, if run), the screen warns, indexes the strongest unexplained peaks as cubic (`INDEX_TOL_DEG`, `INDEX_MIN_FRACTION`) and lists up to five look-alike groups from other chemistries that match them with a cell free over ±`WIDE_CELL_RANGE` (structure-type analogues: suggestions only, never shortlisted, SM3). The analogues come from the inorganic entries not searched: ranked by the quick screen's approximate wide-cell score, and only the best `ANALOGUE_TOP` (2000, `scoring.py`) scored exactly, so a whole-library search takes minutes, not hours. The cubic indexing is a hint only: with a large cell almost any set of peaks indexes (20 random peaks gave cubic P, a = 24.4 Å). A screen of given entries only (the plotter) gets the warning alone. Rank warns likewise when its all-phase Rwp exceeds `RANK_RWP_ALARM`. Either warning is a reason to stop and ask (SM32), not to rank fragments.

**(SM15) High-temperature entries (`HIGH_T_K`) and satellite lines (the anode's Kβ, W Lα from the tube) are flags, not filters.** Satellites are not counted as unexplained peaks. The peak search strips Kα2 with the instrument's own doublet, and not at all for Kα1-only data.

## Rank

**(SM16) Rank by one all-phase TOPAS refinement of the shortlist** at file 27's reduced 2θ range (`SCREEN_FINISH`): stage A scales only, stage B adds cells, a size bounded below by `SIZE_FLOOR_NM` (file 27's screening-stage rule) and a Gaussian strain bounded above by `STRAIN_MAX`. Both are per phase, on top of the fixed instrument shape: the sample's own broadening is refined here, not measured beforehand (SM10). A strain at its lower limit is normal (no broadening beyond the instrument's) and is not flagged. NNLS is reported beside it for comparison only; the TOPAS order is used.

**(SM17) `start_X` follows file 27's start_X rule** over the phases in the model; `finish_X` is `SCREEN_FINISH` until the full-range stages.

## Verify

**(SM18) Start `accept` from the top phase(s) of the rank table,** not from screen slot 1, skipping any that the elimination rule (SM21) flags there: a phase whose cell drifts with its size at the floor fits by distorting, not by matching. `rank` prints the start (`Start accept from:`).

**(SM19) The add-a-phase test is file 27's,** with one change for real samples: a trial refinement with the candidate's coordinates and size fixed, its scale refining and its cell refining within ±`TRIAL_CELL_RANGE` of its start (a CIF cell is rarely the sample's; if fixed, a real phase can fail the test). Only candidates that pass the prefilter (SM24) are run. A candidate qualifies when its significance (SM23) is `Z_ADD` or more, it refines to at least `WT_FLOOR` wt%, its line evidence is acceptable: at least one supporting line, and contradicted lines no more than a quarter of the supporting ones beyond the first, so none when one line supports it (SM23; a few weak lines from preferred orientation must not veto a phase that many lines support). The most significant qualifier is added; all remaining candidates are re-tested. A phase with one supporting line is added but reported as *possible*. Its strongest unoverlapped line on background-subtracted data (file 27's diagnostic-reflection rule, other phases below `OVERLAP_FRACTION` of it there) is recorded for the report.

**(SM19a) Every phase needs a line of its own.** A candidate qualifies only if at least one of its supporting lines (SM23) is its own: over that line's core (its curve at half the line's maximum or more) the model's other phases give less than `OVERLAP_FRACTION` of it. At the end of `accept`, any phase of the final model without such a line in the removal test is dropped (one at a time, lowest removal z first; `--keep` overrides) and re-tested with the eliminated phases (SM22). A phase whose lines all lie under another phase's lines mostly fits that phase's intensity errors (preferred orientation, a poor CIF), often at a large wt%, so neither z nor wt% exposes it. A real phase hidden in this way is not added either: the report lists it as *possible*, with this reason. A combination given to `combos` is not refused for it, but the report marks the phase "none its own".

**(SM20) Start phases earn their place.** At the end each is removed in turn; its significance against the model without it (SM23) must be `Z_ADD` or more, else it is dropped, logged, and re-tested with the eliminated phases (SM22).

**(SM21) Elimination is file 27's rule:** cell drift above `CELL_DRIFT` with size at `SIZE_FLOOR_NM` (or strain at `STRAIN_MAX`: smeared out by either term) → eliminate; below `WT_FLOOR` wt% alone → eliminate. If the two disagree, `accept` stops with `decision_needed`: ask the user (`--keep` / `--eliminate`).

**(SM22) Eliminated phases are re-tested at the end** by a real trial refinement (file 27's end-of-refinement recheck), without the prefilter.

**(SM23) Significance, not a fixed Rwp drop.** The Rwp drop from adding a phase grows with the square of its amount and depends on the phase, the pattern and the fit, so no fixed Rwp -drop is a test of presence. Evidence is measured against the pattern's own noise and misfit: χ² = Σ w (Yobs − Ycalc)², and the variance per unit weight s² = χ²/(N − P) × (1 + ρ)/(1 − ρ), with ρ the lag-1 autocorrelation of the weighted residuals of the model *with* the phase (neighbouring powder residuals are not independent: Bérar & Lelann's correction). The significance of a phase is z = √(Δχ² / s²), Δχ² between the models without and with it on the same points. Its lines: each resolved line group of its refined curve has an amplitude in the residual of the model without it; a group at `LINE_Z` σ or more supports the phase; a group expected at 2 × `LINE_Z` σ or more but at under a quarter of its refined height contradicts it. Its detection limit LOD₃ is the wt% at which it would reach z = 3 on this pattern. Two models on the same range are compared the same way (SM27, SM28).

**(SM24) Prefilter.** Before each round of trials, every candidate's matched-filter z on the current model's residual is computed from its library sticks (instrument peak shape, the model's specimen displacement, the cell scale over ±`TRIAL_CELL_RANGE`, two peak widths); no TOPAS run. Only candidates at `Z_TRIAL` or more get a trial; the rest are logged as showing no sign in the residual.

**(SM25) Weak-phase sweep: minor phases the screen missed.** A phase whose lines are too weak for the screen's peak search can still show in the residual. So at the start of `accept`, every entry in the screen's chemistry that the screen did not shortlist (look-alikes of shortlisted entries and excluded entries aside) is tested on the rank model's residual with SM24's matched filter. Those reaching `Z_SWEEP` join the candidates, starting from the cell scale the filter found: only the best entry per formula and space group, and at most `SWEEP_MAX` in all.

**(SM26) PO only for a reason:** March–Dollase along the seven low-index directions first; spherical harmonics of order ≤ 4 only for a major phase where March–Dollase fails.

**(SM27) Combinations less than `Z_ADD` from the answer (SM23) are reported as alternatives;** the best two within it → ask the user (SM32). Rwp values are compared only on the same 2θ range: `combos` runs the accept model beside the combinations.

**(SM28) The best model is the answer.** A combination that beats the accept model on the same range at `Z_ADD` or more (SM23), with every phase at `WT_FLOOR` or more, replaces it in the report and job.json; it gets its own removal test for the confidence column.

## Report

**(SM29) Confidence,** from the removal test (SM23): High = z ≥ `HIGH_Z`, two or more supporting lines and acceptable line evidence (SM19), at least `WT_FLOOR` wt%, no cell or limit flag; Medium = z ≥ `Z_ADD`, acceptable line evidence and at least `WT_FLOOR` wt% (a phase with one supporting line is *possible* and at most Medium); otherwise Low. A phase alone in its model is High unless flagged. In job.json High is `definite`, the rest `maybe`. The report lists every candidate of the last round that was not added: *possible* (z ≥ `Z_ADD` but failing another test), *not detected* with its LOD₃, or not run (prefilter).

**(SM30) Weight percents are indicative.** While the verification template is provisional, every report says so.

**(SM31) A broad hump is reported, not chased:** one contiguous positive residual wider than `HUMP_WIDTH` and above `HUMP_FRACTION` of the background → possible amorphous or unknown content. Never hunt for phases outside the shortlist by hand.

## Stop and ask the user

**(SM32) Stop and ask when:** the screen or rank says a main phase is missing (SM14); `accept` needs a decision (SM21); a fetch needs confirmation (SM5); the template is provisional and a final quantitative answer is wanted (SM30); a hump remains (SM31); the best two combinations are within the threshold (SM27).

## Calibration

**(SM33) Change thresholds and scoring weights only from tests on many patterns of known composition,** never by hand to fit one pattern. The new value goes in the Thresholds table.

## Thresholds

Read by the scripts (`smcommon.thresholds()`): keep one row per name, the value in the second
column. Change a value only as SM33 says.

| Name | Value | Script | Meaning |
|---|---|---|---|
| `CONFIRM_ABOVE` | 200 | library | ask before downloading more new COD files than this (SM5) |
| `COD_PAUSE_S` | 1.0 | library | seconds between requests to COD, so a fetch does not load its server (SM5) |
| `BATCH` | 100 | library | structures per TOPAS simulation run (SM9) |
| `MASS_TOL` | 0.02 | library | largest fractional cell-mass mismatch accepted (SM6) |
| `ADP_MAX_BEQ` | 10 | library | largest mean beq (Å², sites weighted by multiplicity × occupancy × atomic weight²) accepted (SM6) |
| `DUP_CELL_TOL` | 0.01 | library | own CIFs: cell lengths within this fraction (same elements, space group) are the same structure (SM8) |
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
| `NOCHEM_COVER` | 1.0 | screen | coverage exponent with no chemistry (> 500 entries): each positive score × (share of the active peak area the candidate explains) to this power; 0 = off (SM12b) |
| `CHEM_COVER` | 1.0 | screen | the same otherwise (a chemistry, or 500 entries or fewer) (SM12b) |
| `ORGANIC_COLD_K` | 250 | screen | organic entries measured below this temperature, K, are scored with their expected thermal expansion to the sample temperature (SM12b) |
| `ORGANIC_ALPHA` | 50e-6 | screen | that expansion, isotropic, per K (SM12b) |
| `ORGANIC_SPREAD` | 40e-6 | screen | its anisotropic part: each line's tolerance widened by 2 tan θ × this × ΔT (SM12b) |
| `REFIT_N` | 200 | screen | library with hkl: organic entries refitted (cell metric and displacement) after each round, best first (SM12b) |
| `REFIT_KAPPA` | 0.7 | screen | factor on the scores of the organic entries not refitted (SM12b) |
| `QUICK_AUTO` | 5000 | screen | the command line's screen is quick above this many candidates (SM12a) |
| `WIDE_TRIGGER` | 0.15 | screen | unexplained share of the peak area after the residual rounds that starts the wide-cell pass (only with coverage off, SM13) |
| `WIDE_CELL_RANGE` | 0.03 | screen | ± fraction of the wide-cell pass and the analogues, a and c apart for uniaxial cells (SM13, SM14) |
| `WIDE_MIN_HITS` | 4 | screen | lines a wide-cell or analogue match must hit (the wide-cell pass: only with coverage off, SM13); its score is weighted by the share of the unexplained area it explains (SM13, SM14) |
| `WIDE_MIN_SCORE` | 0.1 | screen | lowest weighted score a wide-cell match needs to be picked (only with coverage off, SM13) |
| `MAIN_MISSING_FRACTION` | 0.4 | screen | unexplained share of the peak area after the rounds that raises the main-phase-missing warning (SM14) |
| `INDEX_TOL_DEG` | 0.04 | screen | 2θ tolerance, degrees, of the cubic indexing of unexplained peaks (SM14) |
| `INDEX_MIN_FRACTION` | 0.7 | screen | share of the strongest unexplained peaks a cubic cell must index (SM14) |
| `HIGH_PRESSURE_KPA` | 110 | library, screen | entries recorded above this pressure (just above 1 atm = 101.325 kPa; COD records ambient as 100–101.325) are not downloaded (unless `--include-high-pressure`) and are excluded from the screen (SM6) |
| `SEARCH_MAX_AGE_DAYS` | 365 | library | a COD subsystem searched within this many days is not queried again (SM5) |
| `HIGH_T_K` | 373 | screen | entries recorded above this temperature are flagged (SM15) |
| `SCREEN_FINISH` | 70 | verify | finish_X of the reduced-range runs, °2θ (SM16, SM17) |
| `SIZE_FLOOR_NM` | 10 | verify | lower bound on crystallite size in screening runs, nm (SM16, SM21) |
| `STRAIN_MAX` | 1 | verify | upper bound on the Gaussian strain term c of `gauss_fwhm = c Tan(Th)` (°2θ; ≈0.6° extra width at 60° 2θ, e0 ≈ 0.2 %) in screening runs; set in the template's `prm cgs … max 1`, read from TOPAS's limit flag (SM16, SM21) |
| `Z_ADD` | 3.0 | verify | corrected significance, σ, needed to add a phase, to keep one on removal, and for one model to beat another (SM23, SM19, SM20, SM27, SM28) |
| `HIGH_Z` | 5.0 | verify | removal significance, σ, for High confidence (SM29) |
| `LINE_Z` | 2.0 | verify | a line group supports a phase at this many σ; one expected at 2 × this but absent contradicts it (SM23) |
| `Z_TRIAL` | 1.0 | verify | prefilter: a candidate gets a TOPAS trial only if its matched-filter z on the current residual reaches this (SM24) |
| `Z_SWEEP` | 2.5 | verify | weak-phase sweep: a library entry outside the shortlist joins the candidates at this matched-filter z on the rank residual (SM25) |
| `SWEEP_MAX` | 5 | verify | most entries the weak-phase sweep adds (SM25) |
| `WT_FLOOR` | 1.0 | verify | wt% below which a phase is eliminated (SM19, SM21) |
| `CELL_DRIFT` | 0.005 | verify | cell change, fraction, that is flagged (SM21) |
| `OVERLAP_FRACTION` | 0.2 | verify | a line is unoverlapped where other phases give less than this fraction of it (SM19, SM19a) |
| `TRIAL_CELL_RANGE` | 0.01 | verify | ± fraction the candidate's cell may refine in the add-a-phase trial (SM19) |
| `RANK_RWP_ALARM` | 40 | verify | all-phase rank Rwp above which a main phase is taken to be missing (SM14) |
| `HUMP_WIDTH` | 8.0 | verify | a residual hump is wider than this, °2θ (SM31) |
| `HUMP_FRACTION` | 0.10 | verify | … and above this fraction of the background (SM31) |
