# Search-match databases

Ready-made PXRD databases that users can download from the TopasAId plotter (**Settings → Download
database**). They are not part of the TopasAId install.

## How it works

| What | Where |
|---|---|
| The database files | attached to a GitHub release of their own, `database-<year>` |
| `databases.json` | this folder: what is on offer, with address, size and checksum |
| `make_list.py` | this folder: writes `databases.json` from the files |

The plotter reads `databases.json` from the `master` branch each time a user opens the pop-up. So a
new database needs no new TopasAId release, and a TopasAId release does not touch the databases. If the
list cannot be read, the pop-up shows the usual three (`USUAL` in `get_database.py`) and says so.

Users are not told about a new database: they get it when they next use Download database. It goes in a
new folder and becomes their default; the old one stays, and CIFs they added to it are not carried over.

This folder is not in `topasaid.zip` (the release workflow packs only the skill folders and
`commands/`). Never commit the database files here: git would keep every version for good.

The plotter saves the file in `<home>\topasaid_database\<id>_<year>\`, checks it, and makes it the
default library. It never overwrites a file.

## Yearly update

1. Update the full library, then make the compressed ones with topas-search-match's
   `compress_library.py`. Only COD entries may go in: ICSD data cannot be redistributed.
2. Put copies in an empty folder, named `pxrd_inorganic_<year>.sqlite` and `pxrd_all_<year>.sqlite`.
3. `python make_list.py <year> <that folder>`
4. On GitHub: **Releases → Draft a new release**, new tag `database-<year>`, attach the files.
   **Tick "Set as a pre-release"**, then publish.
5. Check that <https://github.com/johnsoevans/topasaid/releases/latest> still shows a TopasAId
   version (`v…`), not the database.
6. Only now commit and push `databases.json`: users see the new database from that moment.
7. Try it: plotter, Settings, Download database.

**Why pre-release matters:** topas-editor installs from the release GitHub calls "latest". If a
database release becomes the latest, nobody can install TopasAId. GitHub never picks a pre-release.
If it happens, edit the database release and tick the box.

Replacing a file in a published release is fine while few people have it: push the new
`databases.json` straight after, because downloads are refused until the two match. Once a database is
widely used, give a corrected one a new tag and version instead, e.g. `2027b`, so that people can tell
which one they have.

An old database release can be deleted once `databases.json` no longer points to it.

## Not offered yet

- **With CIFs (1.8 GB):** the plotter downloads one file per database, so `cif.zip` needs more code. It
  is close to GitHub's 2 GiB limit for a file; Zenodo is the likely home.

## Source and licence

The entries come from the Crystallography Open Database (<https://www.crystallography.net/cod/>),
whose data are in the public domain (CC0). The patterns were calculated with TOPAS. Please cite the COD
and the original authors of the structures.
