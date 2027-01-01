#!/usr/bin/env python
"""get_cif.py -- find structures in the PXRD library on this computer and copy out their CIFs.

    python get_cif.py "ZnO"                       # what the library has (the plotter's search: a formula,
    python get_cif.py "Zn-Al-O"                   #   a chemical system, text such as fluorite)
    python get_cif.py cod_1011259 --to FOLDER     # copy these CIFs (default: the current folder)

Nothing is downloaded. The library: --lib, else the plotter's default, else $TOPAS_SEARCH_LIB. A compressed library's
CIFs come from a cif.zip beside it, in the folder above, or in or under ~/topasaid_database
(pxrd_compressed.zip_places). Then cif_to_str.py makes the str block.
"""
import argparse
import os
import re
import shutil
import sys


def main(argv=None):
    """The command line; returns the exit code."""
    import plot_library as PL
    from plot_search_match import lib_cifs
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", nargs="+", help="entry ids (cod_1234567), or one search")
    ap.add_argument("--to", metavar="FOLDER", default=".", help="where to copy the CIFs (made if new)")
    ap.add_argument("--lib", help="the library: its .sqlite file, full or compressed, or its folder")
    ap.add_argument("--limit", type=int, default=50, help="most entries listed by a search (default 50)")
    a = ap.parse_args(argv)
    lib = PL.lib_dir_of({"lib_dir": a.lib})
    print(f"Library: {lib}")
    try:
        if not all(re.fullmatch(r"[a-z][a-z0-9]*_[0-9A-Za-z]+", w) for w in a.what):
            hits = PL.search_library(lib, " ".join(a.what), a.limit)
            print("\n".join(f"{eid}  {label}" for eid, label in hits) or "nothing found")
            if len(hits) == a.limit:
                print(f"(the first {a.limit}: --limit N for more)")
            return 0 if hits else 1
        found = lib_cifs(lib, a.what)
    except (OSError, ValueError) as e:
        print(f"Cannot read the library: {e}", file=sys.stderr)
        return 1
    bad = 0
    for eid in a.what:
        path = found.get(eid, (None, None))[1]
        if path and os.path.isfile(path):
            os.makedirs(a.to, exist_ok=True)
            print(shutil.copy(path, a.to))
        else:
            bad += 1
            print(f"{eid}: " + ("its CIF is not on this computer (no cif.zip with it)" if path else "not in this library"), file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
