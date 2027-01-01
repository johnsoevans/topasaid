"""Write databases.json, the list the plotter's Settings -> Download database reads.

    python make_list.py VERSION FOLDER

VERSION: the release's year, e.g. 2027 (release tag database-2027). FOLDER: holds the files to attach
to that release, named pxrd_<id>_<VERSION>.sqlite. Sizes, checksums, entry counts and build dates are read from them.
A database whose file is not in FOLDER, or that is not in OFFER, is listed greyed out.
"""
import hashlib
import json
import sqlite3
import sys
from pathlib import Path

REPO = "https://github.com/johnsoevans/topasaid"
OFFER = ("inorganic", "all")            # the ones users can pick now
DATABASES = [                           # id, name, size and entries shown while there is no file
    ("inorganic", "Inorganic", 6_356_992, 59_436),
    ("all", "Inorganic and organic", 48_365_568, 480_523),
    ("cifs", "Inorganic and organic, with CIFs", 1_827_500_000, 480_523),
]


def main(version, folder):
    rows = []
    for id_, name, size, entries in DATABASES:
        file = f"pxrd_{id_}_{version}.sqlite"
        d = {"id": id_, "name": name, "version": version, "available": False, "entries": entries, "bytes": size}
        path = Path(folder) / file
        if path.is_file():
            con = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
            meta = {k: json.loads(v) for k, v in con.execute("SELECT key, value FROM meta")}
            con.close()
            d.update(available=id_ in OFFER, entries=meta["n_entries"], bytes=path.stat().st_size, file=file,
                     url=f"{REPO}/releases/download/database-{version}/{file}",
                     sha256=hashlib.sha256(path.read_bytes()).hexdigest(), created=meta["created"])
        rows.append(d)
        print(f"{name}: {'offered' if d['available'] else 'greyed out'}, {d['entries']:,} entries, {d['bytes'] / 1e6:.1f} MB")
    if not any(d["available"] for d in rows):
        sys.exit(f"Nothing written: no file to offer in {folder} (names: pxrd_<id>_{version}.sqlite)")
    out = Path(__file__).resolve().parent / "databases.json"
    out.write_text(json.dumps({"format": 1, "databases": rows}, indent=2) + "\n", encoding="utf-8")
    print("wrote", out)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
