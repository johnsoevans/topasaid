# TopasAId

Claude Code skills for TOPAS-Academic, released together as one bundle.

Contributions from John S.O. Evans, Alan A. Coelho, Oliver J. Wagstaff.
MIT licence ([LICENSE](LICENSE)); third-party copyright in [NOTICE](NOTICE).

## What is in this repo

- `topas-inp-writer/`: the skill that writes, edits and debugs TOPAS `.inp` files
  ([SKILL.md](topas-inp-writer/SKILL.md)). It also holds the helper scripts, the TopasAId
  plotter (`scripts/topasaid_plotter.py`, manual in `docs/`), the wizard and
  `scripts/topasaid_macros.inc`.
- `topas-search-match/`: the phase-identification skill
  ([SKILL.md](topas-search-match/SKILL.md)). It imports topas-inp-writer's scripts from the
  folder next to it, so the two skills must be installed side by side.
- `commands/`: the `/topasaid-wizard` and `/topasaid-build` slash commands.
- `database/`: the list of PXRD databases the plotter can download; not in the zip.
- `VERSION`: the bundle's version (one version for everything). Changing it releases.
- `CHANGELOG.md`: one entry per version; the top entry becomes the release notes.
- `.github/workflows/release.yml` and `.github/release-exclude.txt`: the release build.

Claude Code only finds a skill at `~/.claude/skills/<name>/SKILL.md`, which is why each skill
has its own top-level folder.

## How development works

- The installed skills in `~/.claude/skills/topas-inp-writer` and
  `~/.claude/skills/topas-search-match` are the **development copies**. Work happens there;
  they are not git repos. The live commands are in `~/.claude/commands`.
- This repo is the **release copy**. Finished files are copied into it by hand, so only
  finished work gets released.
- Never copy in development-only files: search-match's notes, tests, test runs, or anything
  else not needed to run the skills.
- Comparing the two copies: git converts line endings (`core.autocrlf`), so many files look
  different when only the line endings differ. Compare with the `\r` characters stripped.

## Releasing

A push to `master` that changes `VERSION` makes a release. Other pushes release nothing, so
commit and push freely.

1. Copy the finished files from the development copies into this repo and `git add` any new
   ones. The zip is built from the git checkout, so files not committed are not released.
2. Add an entry at the top of `CHANGELOG.md`:
   ```
   ## X.Y.Z - YYYY-MM-DD
   - what changed
   ```
3. Change `VERSION` to `X.Y.Z` (a version not used before) and push it together with the
   CHANGELOG.

The workflow then tags the commit `vX.Y.Z`, creates a GitHub release with the CHANGELOG entry as
its notes, and attaches `topasaid.zip`. The zip holds `topas-inp-writer/`,
`topas-search-match/` and `commands/` at its top level, each skill folder with its own copy of
LICENSE and NOTICE. Anything listed in `.github/release-exclude.txt` (e.g. `__pycache__`, local
settings) is left out, as are this README, CHANGELOG, VERSION and `.github/`.

## How users install it

Users install and update through the topas-editor VS Code extension (`src/ai/TopasAiSetup.ts`).
It:

1. reads `https://api.github.com/repos/johnsoevans/topasaid/releases/latest` and downloads the
   `topasaid.zip` asset;
2. replaces both skill folders in `~/.claude/skills/` and copies `commands/*.md` into
   `~/.claude/commands/`;
3. installs `topasaid_macros.inc` into `$TOPAS_DIR` and adds it to `local.inc`;
4. writes a `version.txt` (version, release date, install date) into each skill folder. The
   install counts as up to date only when both folders have the latest version.

Things to remember:

- **Releases and topas-editor are tied together.** Version 2.0.0 changed the repo name (from
  `topas-inp-writer`, which GitHub redirects) and the zip name (from `topas-inp-writer.zip`).
  topas-editor 2.1.1 and earlier cannot install 2.0.0 or later; users must update the
  extension. If the zip's name or layout changes again, topas-editor must change with it and be
  released straight after the skills.
- **An update overwrites both skill folders**, including anything users changed in them
  (search-match's `instrument.toml` and `templates/verify_template.inp`, topas-inp-writer's
  `wizard_defaults.local.json`).
- **The macros matter**: after an update users need the new `topasaid_macros.inc` in their
  TOPAS folder (topas-editor does this), because the plotter only reads the current `.riet`
  format.

## The search-match library

topas-search-match needs a PXRD library, and **no library is shipped**: the user builds their
own from COD and their own CIF files (the skill does this on request). The library folder is
`--lib DIR`, else the `TOPAS_SEARCH_LIB` environment variable, else `~/topasaid/pxrd_library`.
It sits outside the skill folders, so updates never touch it.

`topas-search-match/starter_library/` is a tiny COD-only example (8 entries, enough for the
CPD-1D quantitative-analysis test pattern in topas-inp-writer's `test_examples/`). It is only
for a one-off test and is never added to. Never ship a library containing ICSD entries: they
cannot be redistributed.
