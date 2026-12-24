---
name: topas-search-match
description: Identify the crystalline phases in an X-ray powder pattern (lab, any anode, Ka1+Ka2 or Ka1 only; or synchrotron) from a list of possible chemistry: builds a COD + own-CIF structure library simulated by TOPAS, screens it in Python, and verifies candidate combinations by TOPAS Rietveld (quantitative-analysis rules of topas-inp-writer). Use when the user asks for search-match, phase identification, "what phases are in this pattern", or wants library sticks overlaid on a pattern or refinement. Needs topas-inp-writer installed alongside, TOPAS ($TOPAS_DIR) and a PXRD library the user builds (default ~/topasaid/pxrd_library).
---

# topas-search-match

Phase identification for X-ray powder patterns: **library → screen → rank → verify → report**.
Not for neutron, TOF or electron data (the library intensities are X-ray).

**Read `references/search-match-conventions.md` first:** every rule (who decides what, when to
stop and ask the user) and the Thresholds table. It builds on topas-inp-writer's
`references/27-rietveld-workflow-conventions.md`. This file gives the commands only.

Uses topas-inp-writer's scripts (`cif_to_str.py`, `peak_search.py`, `topas_install.py`,
`run_variants.py`, `check_inp_syntax.py`, `read_riet.py`, `topasaid_plotter.py`).

## Setup

- `TOPAS_DIR`: the TOPAS install, with topas-inp-writer's `topasaid_macros.inc` installed.
- **Folders:** the pattern, run and library folders must have no apostrophe in their path and
  be short enough for TOPAS (verify stops with the reason; a run folder of up to ~200
  characters is fine). Network paths and accented names work.
- **The library** (`pxrd_library.sqlite`, and the CIFs in `cif/` and/or `cif.zip`, where
  `library.py pack-cifs` moves finished entries' CIFs; `str/`, `sticks/`, `batches/` for work in
  progress) is the user's own. Its folder is `--lib DIR`, else `$TOPAS_SEARCH_LIB`, else
  `~/topasaid/pxrd_library` (in the user's home folder, never inside the skill, which an update
  replaces). If the user wants another folder, set it for them with `setx TOPAS_SEARCH_LIB DIR`
  (it applies to new shells; pass `--lib DIR` until then). If there is no library yet, offer
  to build one: `fetch` for the user's chemistry (previewed) and `import_cifs.py` for their own
  CIFs. Before the first screen, say which library is used (its folder and number of usable
  entries). If none is given and none is found, or the user may mean another one, ask: an
  existing library, or build a new one.
- **The starter library** (`starter_library/` in this skill: 8 COD entries, ZnO, Al2O3, CaF2,
  rutile, anatase, quartz, ZrO2, SnO2) is only an example, for a one-off test of the skill
  (e.g. topas-inp-writer's `test_examples/quantitative_analysis/CPD-1D.xy`), used where it is
  with `--lib <skill>/starter_library`. It is not the user's library: never `fetch` or
  `import_cifs.py` into it, and never copy it as the start of one.
- Python with numpy and scipy (plotly, dash and dash-bootstrap-components for the plotter). If any is missing, offer
  `pip install`.
- **The instrument is the user's** (see "The instrument" below): give each pattern's radiation
  to the screen with `--instrument`.
- `templates/verify_template.inp` is the verification template (provisional until the user
  builds one with `/topasaid-build`, rules `quantitative`); `--template FILE` gives another.

## The instrument

Three things describe the instrument, from three places:

| What | From | Per pattern? |
|---|---|---|
| Radiation (anode, Kα1 + Kα2 or Kα1 only, or λ), monochromator angle (LP), zero/offset correction | an entry of topas-inp-writer's `scripts/instrument_descriptions.toml`, named by `--instrument "NAME"` (default: `entry` in `instrument.toml`) | **yes: ask the user**, it is on the instrument and in the data file's header |
| Divergence slits, fixed or variable | `--slits fixed\|variable` (default: the verification template's answer, else `slits_default` in `instrument.toml`) | yes |
| Instrument peak shape (TCHZ, axial), merge fraction, simulation range | `instrument.toml` (or `$TOPAS_SEARCH_INSTRUMENT=FILE`, laid out the same way) | no |

- **Radiation matters most:** the screen strips Kα2 with the entry's own doublet (none for a
  Kα1-only entry) and puts every library line at its wavelength; the LP angle and slits set the
  relative intensities. Screening a Kα1 pattern as Kα1 + Kα2 invents or splits peaks.
  For λ-only entries (`Synchrotron`) also give `--wavelength Å`. If no entry fits the user's
  instrument, add one to `instrument_descriptions.toml` (topas-inp-writer) rather than picking
  a near one.
- **The peak shape need not be measured.** The shipped one is a general high-resolution lab
  shape; a real sample is broader, and the Rietveld stage refines each phase's own broadening
  on top of it: a Lorentzian size (bounded below at 10 nm) and a Gaussian strain
  (`gauss_fwhm = c Tan(Th)`, bounded above at `STRAIN_MAX`), both in the verification
  template's placeholder str (SM16). A template from `/topasaid-build` needs both lines. The screen and the numpy steps only use it as a tolerance (they also try twice the width).
  Keep it narrower than any real pattern: a shape broader than the data cannot be corrected.
- **The library is not tied to an instrument.** It stores each reflection's d and
  `I_no_scale_pks` (no LP); intensities and merged peaks for `instrument.toml`'s entry are
  stored too. For any other instrument they are computed in memory for that run (a few seconds
  for the whole library); the library is not changed.
- **A library may limit organic entries** (C and H in the formula) by its settings
  (`library.py settings`): e.g. lines only to 70° 2θ at Cu Kα1 (d ≥ 1.34 Å), and only those of
  merged peaks ≥ 0.5 % of the strongest. Each entry records its own range and cut
  (`lines_tth_max`, `lines_cut`; empty = full). Above its range an organic entry predicts no
  lines: it is neither penalised for missing ones nor credited with explaining peaks there.
  Mention this when an organic phase is a candidate and the pattern goes past the range.
- `scoring.py` writes the instrument it used into `<stem>_screen.json` (`instrument`, `slits`,
  `wavelength`, `emission`, `mono_deg`, `instrument_file`); `verify.py` uses the same one. The
  verification template must describe the same instrument (its emission, LP and slits): give
  each pattern's own template with `--template`; verify warns when they differ.
- `--instrument` also takes a whole instrument file (`.toml`, laid out like `instrument.toml`),
  for a pattern that needs its own peak shape, e.g. synchrotron data with lines far narrower
  than the lab shape; it is used for that run only.

## Commands (`scripts/`)

```
python library.py fetch --elements Fe Ti O [--require O] [--exclude ...] [--precursors Fe2O3 TiO2] [--dry-run]
python library.py fetch --cod-ids 9000971 ...       # named COD entries
python import_cifs.py FOLDER_OR_FILE ... [--source usr]
python library.py list --elements Zn O | show ID | remove ID ... | prefer ID | note ID TEXT
python library.py check-adp [--dry-run]           # reject entries with absurd ADPs (older libraries)

python scoring.py PATTERN --elements Zn O Al Ca F --out RUNDIR [--instrument "NAME"] [--slits fixed|variable]
                  [--wavelength Å] [--sample-t 293] [--quick]

python verify.py rank    RUNDIR/<stem>_screen.json
python verify.py accept  SCREEN.json --start 1,2 [--keep ID] [--eliminate ID]
python verify.py combos  SCREEN.json --combo 1,2,3 --combo 1,2 [--alt 3=ID] [--full-range] [--po "ID=0 0 1"]
python verify.py po      SCREEN.json --model 1,2,3 --phase 2
python verify.py report  SCREEN.json
```

- **Library:** preview every fetch with `--dry-run`. Each entry is converted, simulated by
  TOPAS, mass- and ADP-checked and stored as a reflection list. Re-importing is safe: files and
  structures already present are skipped.
- **Screen** (`PATTERN` is `.raw`, `.xy` or `.xye`): writes `<stem>_screen.json` and prints the
  shortlist, the unexplained peaks and the exclusions. A "main phase missing" warning means
  stop and ask; never add another chemistry yourself. `--quick` is for screens of many
  thousands of entries (SM12a): 4–12× faster, the same round picks in every test, the
  wide-cell pass sometimes weaker. Use it only when the user asks for speed or agrees to it
  for a large search; the normal screen is the default.
- **Verify:** `rank` refines all shortlisted phases at once (stop and ask if it warns); `accept`
  adds phases by significance and line support, starting from the phase `rank` prints as
  `Start accept from:`; `combos`
  compares models on the same range; `po` tests preferred orientation, carried into `combos`
  with `--po`. Every step takes `--template FILE` and `--alt SLOT=ID`, runs TOPAS serially,
  and writes one `.riet` per run in `RUNDIR/<step>/`.
- **Report** (written by `accept` and by `report`): `RUNDIR/<stem>_report.md`, and in
  `RUNDIR/final/` the best `.inp`, its `.riet`, a `_rietveld_job.json` for `/topasaid-build`
  and the plot settings `_best_rplot.json`.

**Always open the final plot after the report**, in the background, and give the user its URL:

```
python topasaid_plotter.py RUNDIR/final/<stem>_best.riet
```

Don't pass `--lib` here: it replaces the preloaded entry list. The plotter (topas-inp-writer's
`references/34-rietveld-plotting.md`) also draws library entries on any fit or pattern
(`--lib ID ...`, `--lib-dir LIB`).
