#!/usr/bin/env python
"""
compress_library.py -- make (or update) a small stand-alone library from a master library.

    compress_library.py MASTER [--out FILE] [--preset small|accurate] [--k 20] [--dmin 1.34]
                        [--hkl none|l|hkl] [--dedup 0.005] [--max-pressure 152]
                        [--exclude IDS_FILE] [--include IDS_FILE] [--no-organic]
                        [--cif-zip NAME [--pack-cifs]] [--rebuild] [--status]
    compress_library.py FILE [--cif-zip NAME]      (FILE: a compressed library)

MASTER is the master's pxrd_library.sqlite, or its folder (read only, never changed). The output
(default pxrd_library_compressed.sqlite beside it) is read by pxrd_compressed.py (topas-inp-writer):
the screen (scoring.py --lib FILE, or a folder holding only that file) and the plotter. What it
keeps (choices recorded in the file's meta table):
  * usable entries (status ok), minus: entries above --max-pressure kPa; the ids listed in
    --exclude (e.g. predicted structures, one id per line, '#' comments); organic entries
    (C and H) with --no-organic;
  * close duplicates folded into one entry (--dedup TOL, 0 = keep all): same element
    proportions (to 1 %) and space group, cell lengths within TOL (relative) and angles within
    TOL x 100 degrees. The one kept is, in this order: one whose CIF has thermal parameters above
    zero (an entry without them is often old, with atoms that are not refined, so its intensities
    can be wrong); one measured within 30 K of 293 K, the nearest first, then one with no temperature
    given, then the nearest to 293 K; the lowest id (n_dup counts the entries it stands for);
  * per entry the --k strongest merged peaks (for the master's instrument) with d >= --dmin,
    1/d to 2e-5 1/A and intensity (no LP) as a 1-byte log code; --hkl: hkl of each line (3 bytes
    a line, sticks labelled in the plotter), l only for tetragonal/hexagonal/trigonal entries (the
    screen's wide-cell pass scales a and c apart with it), or none.
--include: only the ids listed (a small library to distribute; add --dedup 0 to keep them all).
CIFs are not copied: they are read from the master's cif.zip, beside the file (copy or link it for
a file elsewhere). --cif-zip NAME records another name; --pack-cifs also writes that zip, with the
CIFs of this library's entries only.
Entries added to the compressed file itself (import_cifs.py or library.py fetch with --lib FILE)
are kept in its side folder, FILE_added (smcommon.write_target says why), and put back by every
rebuild. With FILE a compressed library, the command only brings it up to date with that folder
(e.g. after library.py --lib FILE_added remove ID) and sets --cif-zip.
--araucaria: MASTER is instead Araucaria's cod.sqlite (pymatgen line lists of every COD entry,
no ADPs, no hkl: l is recovered from d for uniaxial cells); --out is then required, and a cache
beside it (FILE + '.araucaria.pkl') lets a later run re-read only new or changed entries.
Presets: small (k 12, hkl none: the smallest that still finds major phases) and accurate (k 20,
hkl l: as good as the master on the tests of 24 Dec; more lines gained nothing); explicit options
override a preset.

Updating: the build keeps a sidecar (FILE + '.state.npz') with each master entry's fingerprint
(source_sha256, update_revision, revision) and the settings. Run again after the master changes:
the kept entries whose fingerprint is unchanged are copied from the existing file, the new and
changed ones are read from the master; entries gone from the master disappear. Different
settings, a different master or --rebuild rebuild everything. --status prints the file's
summary and how many entries an update would read.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sqlite3
import time
from pathlib import Path

import numpy as np

import smcommon as sm
import library as L
import pxrd_compressed as PC          # topas-inp-writer (smcommon put its scripts on sys.path)

PRESETS = dict(small=dict(k=12, hkl="none"), accurate=dict(k=20, hkl="l"))
DEFAULTS = dict(k=20, dmin=1.34, hkl="l", dedup=0.005, max_pressure=152.0, organic=True)
NEAR_T = 30.0         # K: no temperature given ranks after an entry measured this near 293 K, before one farther off
LINE_DT = np.dtype([("d", "<f4"), ("I", "<f4"), ("I0", "<f4"), ("h", "<i2"), ("k", "<i2"), ("l", "<i2")])
META_COLS = ("entry_id, formula, stem, sg, a, b, c, al, be, ga, temperature, pressure, label, organic, source, cif_path, "
             "revision, update_revision, source_sha256, cell_mass")


# --------------------------------------------------------------------------
# Master -> lines
# --------------------------------------------------------------------------
def merged_lines(refl, inst) -> np.ndarray:
    """An entry's merged peaks for inst (library._merge on its stored reflections), each with
    d, I (relative, with inst's LP: what the screen ranks), I0 (summed i_no_scale_pks, no LP) and
    the hkl of its strongest reflection."""
    d, i0 = refl["d"].astype(float), refl["i"].astype(float)
    _, rel, merged, grp = L._merge(d, i0, inst)
    if not merged:
        return np.zeros(0, LINE_DT)
    mp = np.array([m[:3] for m in merged], float)
    ok = grp >= 0
    g, relk = grp[ok], rel[ok]
    o = np.lexsort((-relk, g))
    first = np.ones(len(o), bool)
    first[1:] = g[o][1:] != g[o][:-1]
    best = np.flatnonzero(ok)[o[first]]
    out = np.zeros(len(mp), LINE_DT)
    out["d"], out["I"] = mp[:, 1], mp[:, 2]
    out["I0"] = np.bincount(g, weights=i0[ok], minlength=len(mp))
    for c in "hkl":
        out[c] = refl[c][best]
    return out


def master_lines(con, eids, inst, echo=True) -> dict:
    """{entry_id: merged_lines} for eids, from the master's blobs (rows layout too)."""
    out, t0 = {}, time.time()
    blobs = L._blobs(con, eids)
    for k, e in enumerate(eids):
        b = blobs.get(e)
        if b is not None:
            refl = np.frombuffer(b[0], L.REFL_DT)
        else:
            ref = L.entry_reflections(con, e)
            if ref is None:
                continue
            refl = np.zeros(len(ref["d"]), L.REFL_DT)
            refl["d"], refl["i"], refl["m"] = ref["d"], ref["i"], ref["m"]
            hkl = np.array([[int(float(v)) for v in s.split(";")[0].split()[:3]] for s in ref["hkl"]]).reshape(-1, 3)
            refl["h"], refl["k"], refl["l"] = hkl.T
        out[e] = merged_lines(refl, inst)
        if echo and (k + 1) % 20000 == 0:
            print(f"  read {k + 1}/{len(eids)} entries from the master ({time.time() - t0:.0f} s)", flush=True)
    return out


def reduce_lines(lines: np.ndarray, k: int, dmin: float) -> np.ndarray:
    """The k strongest (by I) of an entry's lines with d >= dmin, d descending."""
    lines = lines[lines["d"] >= dmin]
    if len(lines) > k:
        lines = lines[np.argsort(-lines["I"], kind="stable")[:k]]
    return lines[np.argsort(-lines["d"], kind="stable")]


# --------------------------------------------------------------------------
# Entries: filters and close duplicates
# --------------------------------------------------------------------------
def is_uniaxial(a, b, c, al, be, ga) -> bool:
    """scoring.is_uniaxial on a cell."""
    al, be, ga = al or 90, be or 90, ga or 90
    if not (a and b and c):
        return False
    return (abs(a - b) < 1e-3 * a and abs(al - 90) < 0.01 and abs(be - 90) < 0.01
            and (abs(ga - 90) < 0.01 or abs(ga - 120) < 0.01) and abs(c - a) > 0.005 * a)


def _comp_key(formula):
    """A formula's composition as a key to compare: elements with their fractions to 0.01; None without one."""
    f = L.parse_formula(formula or "")
    n = sum(f.values())
    if not n:
        return None
    return tuple(sorted((e, round(v / n, 2)) for e, v in f.items()))


def _sg_key(sg):
    """A space group symbol as a key to compare: no spaces or setting, lower case."""
    return re.sub(r"\s+", "", (sg or "").split(":")[0]).lower()


def thermal_of(folder, zips=(PC.CIF_ZIP, PC.ADDED_CIF_ZIP)):
    """A function giving, for a row, whether its CIF has thermal parameters above zero (smcommon.thermal_in_cif,
    as in the screen). The CIFs are those of the full library in folder, read straight from its zip and not
    unpacked; False for one that is not there."""
    def thermal(r):
        rel = r["cif_path"] or ""
        data = None
        try:
            data = (Path(folder) / rel).read_bytes()
        except OSError:
            for z in zips:
                path = os.path.abspath(Path(folder) / z)
                if os.path.exists(path):
                    try:
                        data = PC._open_zip(path).read(os.path.basename(rel))
                        break
                    except KeyError:
                        pass
        return data is not None and sm.thermal_in_cif(data.decode("utf-8", errors="replace"))
    return thermal


def dedup_groups(rows, tol, thermal=None) -> list[list[int]]:
    """Groups (lists of row indices, the kept one first) of close duplicates among rows (dicts):
    same composition key and space group, cell lengths within tol (relative), angles within
    100 * tol degrees. Kept, in this order: one whose CIF has thermal parameters above zero (thermal, a
    function of a row; asked only of rows with a close duplicate); one measured within NEAR_T of 293 K,
    the nearest first, then one with no temperature given, then the others, the nearest first; the lowest id."""
    has = {}

    def rank(i):
        r = rows[i]
        t = r["temperature"]
        num = re.sub(r"\D", "", r["entry_id"]) or "0"
        return (not has.get(i, False), NEAR_T if t is None else abs(t - 293.0), int(num), r["entry_id"])

    def alike(idx):
        """idx x idx: whether two rows' cells agree within tol."""
        c = np.array([[rows[i][x] for x in ("a", "b", "c")] for i in idx], float)
        g = np.array([[rows[i][x] or 90 for x in ("al", "be", "ga")] for i in idx], float)
        return lambda k: (np.abs(c - c[k]) <= tol * c[k]).all(1) & (np.abs(g - g[k]) <= 100 * tol).all(1)

    by = {}
    for i, r in enumerate(rows):
        key = (_comp_key(r["formula"]), _sg_key(r["sg"]))
        if key[0] is None or not all(r[x] for x in ("a", "b", "c")):
            by.setdefault(("single", i), []).append(i)
            continue
        by.setdefault(key, []).append(i)
    groups = []
    for key, idx in by.items():
        if len(idx) == 1 or tol <= 0:
            groups += [[i] for i in idx]
            continue
        if thermal:
            near = alike(idx)
            for k, i in enumerate(idx):
                if near(k).sum() > 1:
                    has[i] = thermal(rows[i])
        idx = sorted(idx, key=rank)
        near, left = alike(idx), np.ones(len(idx), bool)
        for k in range(len(idx)):
            if left[k]:
                g = np.flatnonzero(near(k) & left)          # k first: those before it have left
                left[g] = False
                groups.append([idx[m] for m in g])
    return groups


def fingerprint(r) -> int:
    """A 63-bit number that changes when the entry's CIF or its revision does."""
    s = f"{r['source_sha256']}|{r['update_revision']}|{r['revision']}"
    return int.from_bytes(hashlib.blake2b(s.encode(), digest_size=8).digest(), "little") & ((1 << 63) - 1)


def choose_entries(rows, opts, exclude=frozenset(), thermal=None):
    """(kept rows, n_dup of each, {reason: dropped ids}) from the master's ok rows; thermal: see dedup_groups."""
    dropped = dict(pressure=[], excluded=[], organic=[], duplicate=[])
    keep = []
    for r in rows:
        if r["pressure"] is not None and opts["max_pressure"] and r["pressure"] > opts["max_pressure"]:
            dropped["pressure"].append(r["entry_id"])
        elif r["entry_id"] in exclude:
            dropped["excluded"].append(r["entry_id"])
        elif not opts["organic"] and r["organic"]:
            dropped["organic"].append(r["entry_id"])
        else:
            keep.append(r)
    groups = dedup_groups(keep, opts["dedup"], thermal)
    groups.sort(key=lambda g: keep[g[0]]["entry_id"])
    dropped["duplicate"] = [keep[i]["entry_id"] for g in groups for i in g[1:]]
    return [keep[g[0]] for g in groups], [len(g) - 1 for g in groups], dropped


# --------------------------------------------------------------------------
# Writing
# --------------------------------------------------------------------------
def encode_lines(lines: np.ndarray):
    """(dq uint16 differences of q within the entry, icode uint8) for an entry's reduced lines."""
    if not len(lines):
        return np.zeros(0, np.uint16), np.zeros(0, np.uint8)
    q = np.clip(np.rint(1.0 / (lines["d"].astype(np.float64) * PC.QSTEP)), 1, 65535).astype(np.int64)
    i0 = lines["I0"].astype(np.float64)
    top = i0.max() if i0.max() > 0 else 1.0
    with np.errstate(divide="ignore"):
        code = np.rint(-np.log10(np.maximum(i0 / top, 1e-12)) * 255.0 / PC.LOG_DECADES)
    dq = np.diff(np.concatenate([[0], q]))
    return dq.astype(np.uint16), np.clip(code, 0, 255).astype(np.uint8)


def log_rir(row, top) -> float:
    """log10 of pxrd_compressed's rir for an entry (its row; top: the I0 of its strongest line kept); NaN without one."""
    v = (row.get("cell_mass") or 0) * PC.cell_volume(*[row[x] for x in ("a", "b", "c", "al", "be", "ga")])
    return float(np.log10(top / v)) if v > 0 and top > 0 else float("nan")


def write_file(path, meta: dict, arrays: dict):
    """Write the compressed library atomically (a temporary file renamed over path)."""
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    tmp.unlink(missing_ok=True)
    con = sqlite3.connect(tmp)
    try:
        con.execute("PRAGMA page_size = 65536")
        con.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
        con.execute("CREATE TABLE arrays (name TEXT PRIMARY KEY, dtype TEXT, shape TEXT, data BLOB)")
        con.executemany("INSERT INTO meta VALUES (?, ?)", [(k, json.dumps(v)) for k, v in meta.items()])
        con.executemany("INSERT INTO arrays VALUES (?, ?, ?, ?)",
                        [(n, *PC._pack(a)) for n, a in arrays.items() if a is not None])
        con.commit()
        con.execute("VACUUM")
    finally:
        con.close()
    os.replace(tmp, path)


def build_arrays(kept, n_dup, lines_of, opts):
    """The file's arrays from the kept rows, their n_dup and {entry_id: (dq, icode, hkl, log_rir)}.
    No rir array when no entry has one (another master)."""
    N = len(kept)
    sgs = sorted({r["sg"] or "" for r in kept})
    sgi = {s: i for i, s in enumerate(sgs)}
    cell = np.array([[np.nan if r[x] is None else r[x] for x in ("a", "b", "c", "al", "be", "ga")] for r in kept],
                    np.float32).reshape(N, 6).astype(np.float16)   # display and the a/c split only
    uni = np.array([is_uniaxial(*[r[x] for x in ("a", "b", "c", "al", "be", "ga")]) for r in kept], bool)
    flags = (np.array([1 if r["organic"] else 0 for r in kept], np.uint8) * PC.F_ORGANIC
             + uni.astype(np.uint8) * PC.F_UNIAXIAL)
    stems, labels = [], []
    for r in kept:
        s = r["stem"] or r["entry_id"]
        suf = s[len(r["entry_id"]) + 1:] if s.startswith(r["entry_id"] + "_") else s
        stems.append(suf)
        lab = r["label"] or ""
        labels.append("" if lab == suf else lab)
    parts = [lines_of[r["entry_id"]] for r in kept]
    n_lines = np.array([len(p[0]) for p in parts], np.uint16)
    dq = np.concatenate([p[0] for p in parts]) if parts else np.zeros(0, np.uint16)
    icode = np.concatenate([p[1] for p in parts]) if parts else np.zeros(0, np.uint8)
    rir = np.array([p[3] for p in parts], np.float16)
    hkl = l_uni = None
    if opts["hkl"] == "hkl":
        hkl = np.concatenate([p[2] for p in parts] or [np.zeros((0, 3))]).astype(np.int8).reshape(-1, 3)
    elif opts["hkl"] == "l":
        l_uni = np.concatenate([p[2][:, 2] for p, u in zip(parts, uni) if u] or [np.zeros(0, np.int8)]).astype(np.int8)
    return dict(ids=PC.text_array([r["entry_id"] for r in kept]),
                formula=PC.text_array([r["formula"] or "" for r in kept]),
                stem=PC.text_array(stems), label=PC.text_array(labels),
                sg_list=PC.text_array(sgs), sg_idx=np.array([sgi[r["sg"] or ""] for r in kept], np.uint16),
                cell=cell, T=np.array([np.nan if r["temperature"] is None else r["temperature"] for r in kept], np.float32),
                P=np.array([np.nan if r["pressure"] is None else r["pressure"] for r in kept], np.float32),
                flags=flags, emask=PC.masks_of([r["formula"] for r in kept]),
                n_dup=np.minimum(np.array(n_dup, np.int64), 65535).astype(np.uint16),
                n_lines=n_lines, dq=dq, icode=icode, hkl=hkl, l_uni=l_uni, rir=rir if np.isfinite(rir).any() else None)


def encoded(lines, opts, row):
    """An entry (row) as stored: (d steps, intensity codes, hkl, log_rir), after opts' limits on lines and d."""
    red = reduce_lines(lines, opts["k"], opts["dmin"])
    dq, code = encode_lines(red)
    hkl = np.clip(np.stack([red["h"], red["k"], red["l"]], 1), -127, 127).astype(np.int8) if len(red) else \
        np.zeros((0, 3), np.int8)
    return dq, code, hkl, log_rir(row, float(red["I0"].max()) if len(red) else 0.0)


def old_encoded(path, opts) -> dict:
    """{entry_id: (dq, icode, hkl, log_rir)} from an existing compressed file (hkl: what it stores; zeros
    where it stores less, which build_arrays then does not use). None of a file without rir: all is read again."""
    lib = PC.CompressedLib(path)
    if lib.rir is None:
        return {}
    rir = np.log10(lib.rir)
    out = {}
    uni = lib.uniaxial()
    for i, e in enumerate(lib.ids):
        a, b = lib.off[i], lib.off[i + 1]
        q = lib.q[a:b].astype(np.int64)
        dq = np.diff(np.concatenate([[0], q])).astype(np.uint16)
        hkl = np.zeros((b - a, 3), np.int8)
        if lib.hkl is not None:
            hkl = lib.hkl[a:b]
        elif lib.l_uni is not None and uni[i]:
            s = lib.l_off[i]
            hkl[:, 2] = lib.l_uni[s:s + (b - a)]
        out[e] = (dq, lib.icode[a:b].copy(), hkl, rir[i])
    return out


# --------------------------------------------------------------------------
# Another master: Araucaria's cod.sqlite (pymatgen line lists, full CIF texts)
# --------------------------------------------------------------------------
def _pmg_lp(tth_deg):
    """The Lorentz-polarisation factor pymatgen uses, (1 + cos² 2θ) / (sin² θ cos θ), to divide out of its
    intensities."""
    th = np.radians(np.asarray(tth_deg, float) / 2)
    return (1 + np.cos(2 * th) ** 2) / (np.sin(th) ** 2 * np.cos(th))


def _uniaxial_l(d, a, c, ga):
    """l of each line of a tetragonal or hexagonal cell from d alone: the l for which the in-plane
    part (1/d^2 - l^2/c^2) a^2 (x 3/4 hexagonal) is nearest a whole number."""
    f = 0.75 if abs((ga or 90) - 120) < 0.01 else 1.0
    out = np.zeros(len(d), np.int16)
    for j, x in enumerate(d):
        ls = np.arange(int(c / x) + 2)
        n = (1 / x ** 2 - ls ** 2 / c ** 2) * a ** 2 * f
        err = np.where(n > -0.05, np.abs(n - np.round(n)) / np.maximum(n, 1), np.inf)
        out[j] = ls[np.argmin(err)]
    return out


def araucaria_entry(cid, cif, blob, inst):
    """(row, lines) of one cod.sqlite entry, or (None, reason). Lines: its pymatgen lines
    (d, intensity with pymatgen's unpolarised LP at Cu Ka1) as no-LP I0, merged for inst as the
    master's are; l recovered from d for uniaxial cells, h k unknown (0)."""
    a = np.frombuffer(blob, "<f4").reshape(-1, 3).astype(float)
    d, inten, tth = a[:, 0], a[:, 1], a[:, 2]
    ok = np.isfinite(tth) & (tth > 0) & (tth < 180) & (inten > 0) & (d > 0)
    if not ok.any():
        return None, "no usable lines"
    blocks = L.trim_cif(cif or "")
    if not blocks:
        return None, "no atom sites in CIF"
    trimmed = blocks[0]
    meta = L.cif_metadata(trimmed)
    formula = sm.fix_symbol_case(meta["formula"]) if meta["formula"] else None
    if not formula:
        return None, "no _chemical_formula_sum"
    eid = f"cod_{cid}"
    stem = sm.file_stem(eid, formula, meta["z"])
    row = dict(entry_id=eid, formula=formula, stem=stem, sg=meta["sg"], a=meta["a"], b=meta["b"], c=meta["c"],
               al=meta["al"], be=meta["be"], ga=meta["ga"], temperature=meta["temperature"],
               pressure=meta["pressure"], label=L.entry_label(trimmed, formula, meta["z"]),
               organic=int(L.has_c_and_h(formula)))
    refl = np.zeros(int(ok.sum()), L.REFL_DT)
    refl["d"], refl["i"] = d[ok], inten[ok] / _pmg_lp(tth[ok])
    lines = merged_lines(refl, inst)
    if len(lines) and is_uniaxial(row["a"], row["b"], row["c"], row["al"], row["be"], row["ga"]):
        lines["l"] = _uniaxial_l(lines["d"].astype(float), row["a"], row["c"], row["ga"])
    return row, lines


def compress_araucaria(cod_path, out, opts=None, exclude_file=None, rebuild=False, echo=True) -> dict:
    """The compressed library from Araucaria's cod.sqlite (read only). Its CIFs are not written
    (cif_path names where the skill would put them). A cache beside the output
    (FILE + '.araucaria.npz': each entry's row and encoded lines, with a fingerprint from the
    lengths of its CIF text and line blob) makes a later run re-read only new or changed entries."""
    import pickle
    t0 = time.time()
    opts = dict(DEFAULTS, **(opts or {}))
    if opts["hkl"] == "hkl":
        opts["hkl"] = "l"                           # pymatgen lists carry no hkl
    out = Path(out)
    cache_path = out.with_name(out.name + ".araucaria.pkl")
    inst = sm.load_instrument()
    settings = dict(k=opts["k"], dmin=opts["dmin"], inst_hash=inst["hash"], qstep=PC.QSTEP,
                    log_decades=PC.LOG_DECADES, version=PC.VERSION, rir=True)
    cache = {}
    if not rebuild and cache_path.is_file():
        with open(cache_path, "rb") as fh:
            saved = pickle.load(fh)
        if saved.get("settings") == settings:
            cache = saved["entries"]
    cod = sqlite3.connect(Path(cod_path).resolve().as_uri() + "?mode=ro", uri=True)
    fps = {cid: (lc, lb) for cid, lc, lb in
           cod.execute("SELECT id, length(cif), length(peaks_blob) FROM id WHERE peaks_blob IS NOT NULL")}
    need = [cid for cid, fp in fps.items() if cache.get(cid, (None,))[0] != fp]
    if echo:
        print(f"{len(fps)} cod.sqlite entries with lines; {len(fps) - len(need)} unchanged, {len(need)} to read",
              flush=True)
    new, failed = {}, {}
    for k, cid in enumerate(need):
        cif, blob = cod.execute("SELECT cif, peaks_blob FROM id WHERE id = ?", (cid,)).fetchone()
        try:
            row, lines = araucaria_entry(cid, cif, blob, inst)
        except Exception as e:                       # noqa: BLE001 - one bad CIF must not stop the run
            row, lines = None, f"{type(e).__name__}: {e}"
        if row is None:
            failed[cid] = lines
            new[cid] = (fps[cid], None, None)
        else:
            new[cid] = (fps[cid], row, encoded(lines, opts, row))
        if echo and (k + 1) % 20000 == 0:
            print(f"  {k + 1}/{len(need)} read ({time.time() - t0:.0f} s)", flush=True)
    cod.close()
    cache = {cid: v for cid, v in cache.items() if cid in fps}
    cache.update(new)
    with open(cache_path, "wb") as fh:
        pickle.dump(dict(settings=settings, entries=cache), fh, protocol=pickle.HIGHEST_PROTOCOL)
    rows, lines_of = [], {}
    for cid, (fp, row, enc) in cache.items():
        if row is not None:
            rows.append(row)
            lines_of[row["entry_id"]] = enc
    kept, n_dup, dropped = choose_entries(rows, opts, sm.read_ids(exclude_file))
    dropped = {k: len(v) for k, v in dropped.items()}
    arrays = build_arrays(kept, n_dup, lines_of, opts)
    meta = dict(format=PC.FORMAT, version=PC.VERSION, k=opts["k"], dmin=opts["dmin"], hkl=opts["hkl"],
                dedup=opts["dedup"], max_pressure=opts["max_pressure"], organic=opts["organic"],
                master=str(Path(cod_path).resolve()), master_kind="araucaria cod.sqlite (pymatgen lines, no ADPs)",
                inst_name=inst["name"], inst_hash=inst["hash"], wavelength=inst["wavelength"], lp_form="LP_Factor",
                mono_deg=inst["mono_deg"], slits=inst["slits"], qstep=PC.QSTEP, log_decades=PC.LOG_DECADES,
                n_entries=len(kept), n_master=len(rows), dropped=dropped, created=time.strftime("%Y-%m-%d %H:%M"))
    write_file(out, meta, arrays)
    summary = dict(out=str(out), bytes=out.stat().st_size, entries=len(kept), lines=int(arrays["n_lines"].sum()),
                   read=len(need), failed=len([1 for v in cache.values() if v[1] is None]), dropped=dropped,
                   seconds=round(time.time() - t0, 1))
    if echo:
        print(json.dumps(summary, indent=1))
    return summary


def options_of(a) -> dict:
    """The build options: the defaults, then the preset's, then those given."""
    opts = dict(DEFAULTS)
    if a.preset:
        opts.update(PRESETS[a.preset])
    for k in ("k", "dmin", "hkl", "dedup", "max_pressure"):
        v = getattr(a, k)
        if v is not None:
            opts[k] = v
    if a.no_organic:
        opts["organic"] = False
    return opts


def pack_own_cifs(master_dir, rows, zpath):
    """Write zpath with the CIFs of rows (master entries), read from the master's cif/ or cif.zip."""
    import zipfile
    tmp = zpath.with_name(zpath.name + ".tmp")
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for r in rows:
            p = Path(PC.cif_file(master_dir, r["cif_path"]))
            z.write(p, p.name)
    PC.close_zip(zpath)
    os.replace(tmp, zpath)


# --------------------------------------------------------------------------
# Adding entries to a compressed library
# --------------------------------------------------------------------------
PER_LINE = ("dq", "icode", "hkl")
TEXTS = ("ids", "formula", "stem", "label")


def merge_arrays(old: dict, keep: np.ndarray, new: dict) -> dict:
    """The arrays of a compressed file: the entries keep (mask) of old, bit for bit, then new's
    (build_arrays with the same hkl option)."""
    n = old["n_lines"].astype(np.int64)
    uni = (old["flags"] & PC.F_UNIAXIAL) != 0
    out = dict(old)                                   # sg_list, left_out and anything else as it is
    for name, a in old.items():
        b = new.get(name)
        if name == "rir" and b is None:               # none of the new entries has one
            b = np.full(len(new["n_lines"]), np.nan, a.dtype)
        if name in TEXTS:
            texts = np.array(PC._texts(a) or [""] * len(keep), dtype=object)[keep].tolist()
            out[name] = PC.text_array(texts + (PC._texts(b) or [""] * len(new["n_lines"])))
        elif name in PER_LINE:
            out[name] = np.concatenate([a[np.repeat(keep, n)], b])
        elif name == "l_uni":
            out[name] = np.concatenate([a[np.repeat(keep[uni], n[uni])], b])
        elif a.shape[:1] == keep.shape and name not in ("sg_list", "sg_idx", "left_out"):
            out[name] = np.concatenate([a[keep], b])
    sgs = PC._texts(old["sg_list"])
    sgs += [s for s in PC._texts(new["sg_list"]) if s not in sgs]
    where = np.array([sgs.index(s) for s in PC._texts(new["sg_list"])], np.uint16)
    out["sg_list"] = PC.text_array(sgs)
    out["sg_idx"] = np.concatenate([old["sg_idx"][keep], where[new["sg_idx"]]]).astype(np.uint16)
    return out


def fold_fetched(rows, lib, keep, tol, thermal=None):
    """rows (dicts, of a side folder) without the COD-fetched ones that are close duplicates
    (dedup_groups) of an entry lib keeps, of an own CIF, or of a better fetched one. Own CIFs all
    stay: import_cifs.py has already compared them with the library."""
    fetched = [r for r in rows if r["source"] == "cod"]
    own = [r for r in rows if r["source"] != "cod"]
    sets = {frozenset(PC.formula_elements(r["formula"])) for r in fetched}
    there = own + [r for s in sets for r in lib.rows_with(s) if keep[r.i]]
    both, out = there + fetched, list(own)
    for g in dedup_groups(both, tol, thermal):
        if min(g) >= len(there):                      # no entry already there in this group
            out.append(both[g[0]])
    return sorted(out, key=lambda r: r["entry_id"])


def add(path, inst=None, cif_zip=None, echo=True) -> int:
    """Bring a compressed library file up to date with its side folder (smcommon.write_target):
    every usable entry there goes into the file, in place of the entries added before. The file's
    other entries are not touched, except one with the same id (import_cifs.py --update), which is
    replaced. Safe to repeat; returns the number of entries added in all. cif_zip: also record this
    name for the zip of the library's own CIFs."""
    lib = PC.CompressedLib(path)
    meta = dict(lib.meta)
    if cif_zip:
        meta["cif_zip"] = cif_zip
    side = Path(PC.added_folder(path))
    rows = []
    if (side / sm.DB_NAME).is_file():
        inst = inst or sm.load_instrument()
        differ = [k for k, v in (("inst_name", "name"), ("wavelength", "wavelength"), ("mono_deg", "mono_deg"),
                                 ("slits", "slits")) if meta.get(k) != inst[v]]
        if differ:           # its lines are peaks merged for one instrument
            raise SystemExit(f"{path} was made for another instrument than the skill's default "
                             f"({', '.join(differ)} differ): set instrument.toml back to add to it")
        con = sqlite3.connect((side / sm.DB_NAME).resolve().as_uri() + "?mode=ro", uri=True)
        con.row_factory = sqlite3.Row
        rows = [dict(r) for r in con.execute(f"SELECT {META_COLS} FROM entries WHERE status = 'ok'")]
    ids = {r["entry_id"] for r in rows}
    keep = np.array([e not in lib.added and e not in ids for e in lib.ids], bool)
    # (--dedup 0 keeps a chosen list whole; what is fetched into it later is still folded)
    n_ok, rows = len(rows), fold_fetched(rows, lib, keep, meta["dedup"] or DEFAULTS["dedup"], thermal_of(side))
    added = {r["entry_id"]: fingerprint(r) for r in rows}
    if echo and n_ok > len(rows):
        print(f"{n_ok - len(rows)} fetched entries are close duplicates of others: not added")
    if added != lib.added:
        lines = master_lines(con, sorted(added), inst, echo)
        _, old = PC.read_file(path)
        new = build_arrays(rows, [0] * len(rows), {r["entry_id"]: encoded(lines[r["entry_id"]], meta, r) for r in rows if r["entry_id"] in lines}, meta)
        meta.update(added=added, n_entries=int(keep.sum()) + len(rows))
        write_file(path, meta, merge_arrays(old, keep, new))
    elif cif_zip:
        write_file(path, meta, PC.read_file(path)[1])
    if rows or n_ok:
        con.close()
    if echo:
        print(f"{Path(path).name}: {int(keep.sum()) + len(rows)} entries, {len(rows)} of them added here"
              + ("" if added != lib.added else " (no change)"))
    return len(rows)


def compress(master_dir, out=None, opts=None, exclude_file=None, rebuild=False, echo=True, include_file=None,
             cif_zip=None, pack=False) -> dict:
    """Build or update the compressed library; returns its summary (also printed)."""
    t0 = time.time()
    opts = dict(DEFAULTS, **(opts or {}))
    master_dir = Path(master_dir)
    if master_dir.is_file():               # the master given as its .sqlite file
        master_dir = master_dir.parent
    db = master_dir / sm.DB_NAME
    if not db.is_file():
        raise SystemExit(f"no {sm.DB_NAME} in {master_dir}")
    out = Path(out or master_dir / PC.COMPRESSED_DB)
    state_path = out.with_name(out.name + ".state.npz")
    if not cif_zip:                        # a name chosen before is kept
        cif_zip = (PC.read_file(out)[0].get("cif_zip") if out.is_file() else None) or PC.CIF_ZIP
    if pack and out.with_name(cif_zip).resolve() == (master_dir / PC.CIF_ZIP).resolve():
        raise SystemExit(f"--pack-cifs would overwrite the master's {PC.CIF_ZIP}: give --cif-zip NAME")
    exclude = sm.read_ids(exclude_file)
    inst = sm.load_instrument()
    con = sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    ih = L.stored_hash(con)
    if ih != inst["hash"]:
        raise SystemExit(f"the master's intensities are for another instrument ({ih}) than the skill's "
                         f"default ({inst['hash']}): run scoring.py on it once first")
    rows = [dict(r) for r in con.execute(f"SELECT {META_COLS} FROM entries WHERE status = 'ok'")]
    n_master = len(rows)
    if include_file:
        include = sm.read_ids(include_file)
        rows = [r for r in rows if r["entry_id"] in include]
        if missing := include - {r["entry_id"] for r in rows}:
            raise SystemExit(f"--include: not usable entries of the master: {', '.join(sorted(missing))}")
    kept, n_dup, dropped = choose_entries(rows, opts, exclude, thermal_of(master_dir))
    # What a fetch into this file should not download again. Not the entries dropped by a choice
    # its user can reverse (--include-high-pressure, --include-organics), nor with --include.
    left_out = [] if include_file else sorted(dropped["excluded"] + dropped["duplicate"] + [
        r[0] for r in con.execute("SELECT entry_id FROM entries WHERE status != 'ok'")])
    dropped = {k: len(v) for k, v in dropped.items()}
    settings = dict(k=opts["k"], dmin=opts["dmin"], hkl=opts["hkl"], inst_hash=inst["hash"],
                    qstep=PC.QSTEP, log_decades=PC.LOG_DECADES, version=PC.VERSION, master=str(db.resolve()))
    fps = {r["entry_id"]: fingerprint(r) for r in kept}
    reuse = {}
    if not rebuild and out.is_file() and state_path.is_file():
        st = np.load(state_path, allow_pickle=False)
        if json.loads(str(st["settings"])) == settings:
            old_fp = dict(zip(st["ids"].tolist(), st["fp"].tolist()))
            enc = old_encoded(out, opts)
            added = PC.CompressedLib(out).added       # may stand for a master entry (--update)
            reuse = {e: enc[e] for e, f in fps.items() if old_fp.get(e) == f and e in enc and e not in added}
        elif echo:
            print("settings or master changed: rebuilding everything")
    need = [r["entry_id"] for r in kept if r["entry_id"] not in reuse]
    if echo:
        print(f"{n_master} usable master entries; kept {len(kept)} (dropped {dropped}); "
              f"{len(reuse)} unchanged, {len(need)} to read from the master", flush=True)
    lines_of, row_of = dict(reuse), {r["entry_id"]: r for r in kept}
    for e, li in master_lines(con, need, inst, echo).items():
        lines_of[e] = encoded(li, opts, row_of[e])
    con.close()
    if pack:
        pack_own_cifs(master_dir, kept, out.with_name(cif_zip))
    kept2 = [(r, n) for r, n in zip(kept, n_dup) if r["entry_id"] in lines_of]
    kept, n_dup = [r for r, _ in kept2], [n for _, n in kept2]
    arrays = build_arrays(kept, n_dup, lines_of, opts)
    if left_out:
        arrays["left_out"] = PC.text_array(left_out)
    meta = dict(format=PC.FORMAT, version=PC.VERSION, k=opts["k"], dmin=opts["dmin"], hkl=opts["hkl"],
                dedup=opts["dedup"], max_pressure=opts["max_pressure"], organic=opts["organic"],
                cif_zip=cif_zip, excluded_ids=len(exclude), master=db.name, inst_name=inst["name"],
                inst_hash=inst["hash"], wavelength=inst["wavelength"], lp_form="LP_Factor",
                mono_deg=inst["mono_deg"], slits=inst["slits"], qstep=PC.QSTEP, log_decades=PC.LOG_DECADES,
                n_entries=len(kept), n_master=n_master, dropped=dropped,
                created=time.strftime("%Y-%m-%d %H:%M"))
    write_file(out, meta, arrays)
    if Path(PC.added_folder(out)).is_dir():
        add(out, inst, echo=echo)
    np.savez(state_path, ids=np.array([r["entry_id"] for r in kept]),
             fp=np.array([fps[r["entry_id"]] for r in kept], np.int64), settings=json.dumps(settings))
    summary = dict(out=str(out), bytes=out.stat().st_size, entries=len(kept), lines=int(arrays["n_lines"].sum()),
                   read=len(need), reused=len(reuse), dropped=dropped, seconds=round(time.time() - t0, 1))
    if echo:
        print(json.dumps(summary, indent=1))
    return summary


def main(argv=None):
    """The command line: make a compressed library, add to one, or describe it (--status)."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("master", help="the master library file (pxrd_library.sqlite) or its folder; "
                                   "with --araucaria, Araucaria's cod.sqlite")
    ap.add_argument("--araucaria", action="store_true", help="MASTER is Araucaria's cod.sqlite")
    ap.add_argument("--out")
    ap.add_argument("--preset", choices=sorted(PRESETS))
    ap.add_argument("--k", type=int)
    ap.add_argument("--dmin", type=float)
    ap.add_argument("--hkl", choices=("none", "l", "hkl"))
    ap.add_argument("--dedup", type=float)
    ap.add_argument("--max-pressure", type=float)
    ap.add_argument("--exclude")
    ap.add_argument("--include", help="file of entry ids: keep only these")
    ap.add_argument("--no-organic", action="store_true")
    ap.add_argument("--cif-zip", metavar="NAME", help="the zip beside FILE holding its CIFs (default cif.zip)")
    ap.add_argument("--pack-cifs", action="store_true", help="write that zip, with only this library's CIFs")
    ap.add_argument("--rebuild", action="store_true")
    ap.add_argument("--status", action="store_true")
    a = ap.parse_args(argv)
    if a.status:
        m = Path(a.master)
        out = Path(a.out or (m if PC.file_format(m) == PC.FORMAT else
                             (m.parent if m.is_file() else m) / PC.COMPRESSED_DB))
        lib = PC.CompressedLib(out)
        print(lib.describe())
        print(json.dumps(dict(lib.meta, added=len(lib.added), left_out=len(lib.left_out)), indent=1))
        return
    if a.araucaria:
        if not a.out:
            ap.error("--araucaria needs --out FILE")
        compress_araucaria(a.master, a.out, options_of(a), a.exclude, a.rebuild)
        return
    if PC.file_format(a.master) == PC.FORMAT:
        add(a.master, cif_zip=a.cif_zip)
        return
    compress(a.master, a.out, options_of(a), a.exclude, a.rebuild, include_file=a.include, cif_zip=a.cif_zip,
             pack=a.pack_cifs)


if __name__ == "__main__":
    main()
