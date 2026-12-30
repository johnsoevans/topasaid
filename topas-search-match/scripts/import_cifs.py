#!/usr/bin/env python
"""
import_cifs.py -- import folders of your own CIFs into a full or compressed library.

    import_cifs.py FOLDER [FOLDER ...] [--source usr] [--update] [--lib LIB]

LIB is a full library (its folder or pxrd_library.sqlite) or a compressed one (its file); which it
is, is read from the file. For a compressed one see smcommon.write_target.

Each structure is processed once. Checks run cheapest first:
  1. the original file's SHA-256 is already in the library: skip;
  2. its database code (COD, ICSD, ...) is already present: skip -- a newer
     COD revision is flagged as an update and reprocessed only with --update;
  3. otherwise the CIF is trimmed and canonicalised in memory and given the id
     <source>_<first 10 hex of SHA-256>: skip if that id exists (this catches
     untrimmed copies of files already imported);
  4. the same structure already in the library (same elements and space group,
     cell lengths within DUP_CELL_TOL, angles within 0.5 deg), e.g. a COD entry
     you also hold as your own file: skip, naming the entry it matches
     (--allow-same-structure imports it anyway).
New structures are saved as cif/<entry id>_<formula>.cif, converted with
topas-inp-writer's cif_to_str.py and simulated by TOPAS.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import smcommon as sm
import library as L


def main(argv=None):
    """The command line: add the folders' CIFs to the library, then simulate the new entries."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folders", nargs="+")
    ap.add_argument("--source", default="usr",
                    help="source label, and id prefix for CIFs with no database code (default usr)")
    ap.add_argument("--update", action="store_true", help="reprocess entries with a newer COD revision")
    ap.add_argument("--lib", help="the library to add to: a full one (folder or pxrd_library.sqlite) or a "
                                  "compressed one's file")
    ap.add_argument("--batch", type=int, default=100)
    ap.add_argument("--allow-same-structure", action="store_true",
                    help="import a CIF even if the same structure is already in the library")
    args = ap.parse_args(argv)
    if not re.fullmatch(r"[a-z][a-z0-9]*", args.source):
        raise SystemExit("--source must be lower-case letters and digits (it becomes an id prefix)")

    inst = sm.load_instrument()
    conn, lib, base = L.open_target(args.lib, inst)
    files = []
    for f in args.folders:
        p = Path(f)
        files += sorted(p.rglob("*.cif")) if p.is_dir() else [p]
    counts = dict(new=0, skip=0, update=0, updated=0, nosites=0, same=0)
    for path in files:
        for outcome, _ in L.ingest(conn, lib, path.read_bytes(), str(path.resolve()), args.source,
                                   args.source, allow_update=args.update,
                                   check_structure=not args.allow_same_structure, base=base):
            counts[outcome] += 1
    print(f"{len(files)} files: {counts['skip']} already in library, "
          f"{counts['same']} same structure as an entry, "
          f"{counts['update']} COD updates flagged, {counts['updated']} updated, "
          f"{counts['new']} new" + (f", {counts['nosites']} with no atom sites" if counts["nosites"] else ""))
    L.process(conn, lib, inst, batch=args.batch)
    L.finish_target(conn, lib, base, inst)
    conn.close()


if __name__ == "__main__":
    main()
