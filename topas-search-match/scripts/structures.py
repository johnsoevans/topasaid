"""structures.py -- the crystal structures behind screens made with a compressed library (for verify.py and large_set.py).

A compressed library has each entry's strongest lines but no structure, and the Rietveld fits need one. So the entries
on the shortlists go into a small full library of their own: their CIFs from the library's cif.zip when it is there
(pxrd_compressed.zip_places), otherwise from COD if the user has agreed, simulated by TOPAS as library.py does. Then
each screen's record is pointed at that library, and verify.py works on it as on any other.
"""
from __future__ import annotations

import json
import os
import time
from pathlib import Path

import library as L
import smcommon as sm


def members(screen):
    """The entries on a screen's shortlist: representatives and alternatives."""
    return [e for s in screen["shortlist"] for e in (s["representative"], *s["alternatives"])]


def open_small(folder):
    """(connection, folder) of the small full library, started if there is none."""
    lib = sm.lib_dir(str(folder))
    return L.open_db(lib, sm.load_instrument(), create=True), lib


def status(conn, eid):
    """An entry's status in the small library ('ok' when it can be used), or None when it is not in it."""
    r = conn.execute("SELECT status FROM entries WHERE entry_id = ?", (eid,)).fetchone()
    return r and r[0]


def to_download(conn, clib, eids):
    """Those of eids that are neither in the small library nor have a CIF on this computer."""
    return [e for e in dict.fromkeys(eids) if status(conn, e) is None and not L.local_cif(clib, e)]


def prepare(files, folder, download, again, echo=print):
    """Ready the screens in files for verify.py: those made with a compressed library get the structures on their
    shortlists, in the small library in folder, and are pointed at it. Stops, with the number, when some must be
    downloaded and download is not set; again: the command that goes on with the user's agreement."""
    todo = [f for f in files if json.loads(Path(f).read_text()).get("library_kind") == "compressed"]
    if not todo:
        return
    screens = [json.loads(Path(f).read_text()) for f in todo]
    try:
        path = sm.PC.resolve(screens[0]["library"])[0]
    except ValueError as e:
        raise SystemExit(f"The library of this screen has gone: {e}")
    clib = sm.PC.CompressedLib.load(path)
    conn, lib = open_small(folder)
    try:
        ids = list(dict.fromkeys(e["entry_id"] for sc in screens for e in members(sc)))
        get = [e for e in to_download(conn, clib, ids) if e.startswith("cod_")]
        if get and not download:
            raise SystemExit(f"\n{len(get)} of the {len(ids)} structures on the shortlist are not on this computer (no {sm.PC.CIF_ZIP} with them "
                             f"beside {clib.path} or in {sm.PC.database_root()}).\nAsk the user whether to download them from COD (about "
                             f"{max(1, round(len(get) * 1.6 / 60))} min; later a few more, for weak phases). If so: {again}")
        echo(f"{len(ids)} structures on the shortlist, {len(get)} to download; TOPAS simulates those not yet in {lib}")
        for e, w in add(conn, lib, clib, ids, download=download).items():
            echo(f"  {e} is left out: {w[:150]}")
        for f in todo:
            point_at(f, conn, lib)
    finally:
        conn.close()


def add(conn, lib, clib, eids, download=False, pause=L.COD_PAUSE_S):
    """Put entries of the compressed library clib into the small one. download: get from COD the CIFs that are not on
    this computer. Returns {entry id: why it cannot be used} of those that failed."""
    eids = list(dict.fromkeys(eids))
    why = {}
    for e in eids:
        if status(conn, e) is not None:
            continue
        path, cod = L.local_cif(clib, e), e.startswith("cod_")
        if path:
            raw = Path(path).read_bytes()
        elif not cod or not download:
            why[e] = "its CIF is not on this computer" + ("" if cod else ", and it is not a COD entry")
            continue
        else:
            try:
                raw = L._get(f"{L.COD_BASE}/{e[4:]}.cif")
            except Exception as err:                     # noqa: BLE001 - noted, and on to the next
                why[e] = f"COD download failed ({err})"
                continue
            time.sleep(pause)
        source = e.split("_")[0]
        L.ingest(conn, lib, raw, f"{e}.cif", source, source)
    if conn.execute("SELECT 1 FROM entries WHERE status IN ('pending', 'converted')").fetchone():
        L.process(conn, lib, sm.load_instrument(), batch=sm.threshold("BATCH"))
        busy = "status = 'failed' AND (reason LIKE '%single instance%' OR reason LIKE '%single-instance%')"
        if conn.execute(f"SELECT 1 FROM entries WHERE {busy}").fetchone():      # not the structures' fault: try again
            conn.execute(f"UPDATE entries SET status = 'converted', reason = NULL WHERE {busy}")
            conn.commit()
            raise SystemExit("TOPAS is single instance and another job is running: wait for it, then start this again.")
    for e in eids:
        if e not in why and status(conn, e) != "ok":
            r = conn.execute("SELECT status, reason FROM entries WHERE entry_id = ?", (e,)).fetchone()
            why[e] = f"{r['status']}: {r['reason']}" if r else "its CIF has another id"
    return why


def point_at(screen_file, conn, lib):
    """Make a compressed library's screen use the small library: an entry that is not usable there leaves the
    shortlist (its slot's best other entry takes its place), with a warning. Returns the ids left out."""
    f = Path(screen_file)
    sc = json.loads(f.read_text())
    if sc.get("library_kind") != "compressed":
        return []
    gone, slots = [], []
    for s in sc["shortlist"]:
        ok = []
        for e in (s["representative"], *s["alternatives"]):
            r = conn.execute("SELECT stem, cif_path FROM entries WHERE entry_id = ? AND status = 'ok'", (e["entry_id"],)).fetchone()
            if r:
                ok.append(dict(e, stem=r["stem"], cif_path=str(sm.cif_file(lib, r["cif_path"]))))
            else:
                gone.append(e["entry_id"])
        if ok:
            first = ok[0] if ok[0]["entry_id"] == s["representative"]["entry_id"] else max(ok, key=lambda e: e["score"])
            slots.append(dict(s, representative=first, alternatives=[e for e in ok if e is not first]))
    if gone:
        sc.setdefault("warnings", []).append("on the shortlist but left out, as no usable structure was found: " + ", ".join(gone))
    sc.update(shortlist=slots, screened_with=sc["library"], library=str(Path(lib).resolve()), library_kind="master", no_structure=gone)
    tmp = f.with_suffix(".tmp")
    tmp.write_text(json.dumps(sc, indent=1))
    os.replace(tmp, f)
    return gone
