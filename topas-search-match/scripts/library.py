#!/usr/bin/env python
"""
library.py -- the topas-search-match structure library.

A folder (--lib, else $TOPAS_SEARCH_LIB, else ~/topasaid/pxrd_library) holding
pxrd_library.sqlite and cif/ (both kept), and str/, sticks/ and batches/ for work in progress.
Entries come from COD (fetch) or from your own CIF folders (import_cifs.py). Every entry is
trimmed (cif/), converted with topas-inp-writer's cif_to_str.py (str/), simulated by TOPAS
(iters 0, in batches/, writing a stick file and its cell mass and volume) and stored as a
reflection list in the database. The stick and mass files are deleted once read, and the .str
once the entry is simulated or rejected (failed entries keep theirs); batches/ is emptied after
each run. Everything later (screen, verify, plotter, export-sticks) reads the database and cif/.

Commands
--------
  library.py fetch --elements Fe Ti O [--require O] [--exclude ...]
                   [--precursors Fe2O3 TiO2] [--cod-ids 1011258 ...]
                   [--dry-run] [--yes] [--confirm-above N] [--pause S]
                   [--refresh] [--include-organics] [--include-high-pressure]
  library.py process [--batch N] [--check-syntax]
                                          convert + simulate pending entries (batches go
                                          straight to tc.exe; --check-syntax checks each first)

fetch queries COD once per chemical subsystem and keeps each answer (the searches table): a
subsystem searched within SEARCH_MAX_AGE_DAYS is not queried again (--refresh forces it), an
older one is, to pick up new COD entries. A CIF is downloaded once: every COD id already in
the library (whatever its status, including CIFs with no atom sites) is skipped. Entries
recorded above HIGH_PRESSURE_KPA (COD's cell or diffraction pressure) are not downloaded
unless --include-high-pressure; the count skipped is printed.
--confirm-above and --batch default to CONFIRM_ABOVE and BATCH, the mass check
uses MASS_TOL and the ADP check ADP_MAX_BEQ (an entry whose scattering-weighted mean beq
exceeds it is rejected): the Thresholds table of references/search-match-conventions.md.
  library.py list [--status ok] [--elements Zn O]
  library.py show ENTRY_ID
  library.py prefer ENTRY_ID [--note TEXT]  flag the user's preferred entry for a phase: the
                                          screen takes it as its slot's representative
  library.py prefer --off ENTRY_ID        clear the flag (the note stays)
  library.py prefer --list                preferred entries and every note
  library.py note ENTRY_ID [TEXT]         set an entry's note, shown wherever the entry is
                                          listed; no TEXT clears it
  library.py remove ENTRY_ID ...          delete entries, their cif/ files and peaks
                                          (e.g. to import a CIF again)
  library.py export-sticks ENTRY_ID ... --out DIR [--min-rel 1]
  library.py clean                        remove leftover stick, batch and .str files (not
                                          during a process run)
  library.py pack-cifs                    move the cif/ files of finished entries into cif.zip
                                          (deflated; not during a process run). Every reader
                                          goes through smcommon.cif_file, which extracts a CIF
                                          back to cif/ when it is needed; pack-cifs again
                                          removes such copies. labels and rename-stems skip
                                          zipped CIFs; remove leaves its zip member (unused)
  library.py drop-high-pressure [--dry-run]
                                          delete entries above HIGH_PRESSURE_KPA; their ids
                                          stay marked in the stored searches, so not refetched
  library.py check-adp [--dry-run]        reject stored entries that fail the ADP check
                                          (ADP_MAX_BEQ)
  library.py rename-stems [--dry-run]     give every entry the standard stem (IUPAC
                                          element order, reduced when Z = 1), renaming its
                                          files; lists every entry in stem_renames.csv
  library.py labels [--dry-run]           set every entry's display label from its CIF
                                          (structural formula, mineral name, polymorph)
  library.py reject ENTRY_ID ... --reason TEXT
                                          mark entries rejected by hand (e.g. atom sites
                                          missing elements of the formula)
  library.py instrument                   show the instrument row (recomputes
                                          intensities/merged peaks if it changed)
  library.py timing --n 100               time TOPAS batches of n, n/10 and 1 structures
  library.py settings [--compact on|off] [--organic-tth-max DEG|none] [--organic-cut PCT|none]
                                          show or set the library settings, which apply to
                                          entries simulated from then on (fetch, import_cifs,
                                          process): compact = one blob per entry (16 B a
                                          reflection, first hkl label only); organic (C and H
                                          in the formula) entries simulated to DEG 2-theta and
                                          only the reflections of merged peaks >= PCT % of the
                                          strongest kept. Each entry records its range and cut
                                          (lines_tth_max, lines_cut). Unset = as before
  library.py compact                      move every row-stored entry into a blob (no range
                                          or cut applied), set compact on, VACUUM

Nothing here re-implements CIF->str, background, peak search or tc.exe
location: those are topas-inp-writer's cif_to_str.py, peak_search.py and
topas_install.py.
"""
from __future__ import annotations

import argparse
import csv
import io
import itertools
import json
import math
import re
import sqlite3
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime
from pathlib import Path

import numpy as np

import smcommon as sm
import cif_to_str  # topas-inp-writer

COD_BASE = "https://www.crystallography.net/cod"
USER_AGENT = "topas-search-match"
SAMPLE_T = 293.0
MASS_TOL = sm.threshold("MASS_TOL")      # Thresholds table, search-match-conventions.md
ADP_MAX_BEQ = sm.threshold("ADP_MAX_BEQ")
SEARCH_MAX_AGE_DAYS = sm.threshold("SEARCH_MAX_AGE_DAYS")
HIGH_PRESSURE_KPA = sm.threshold("HIGH_PRESSURE_KPA")
COD_PAUSE_S = sm.threshold("COD_PAUSE_S")

SCHEMA = """
CREATE TABLE IF NOT EXISTS entries (
  entry_id TEXT PRIMARY KEY, source TEXT, original TEXT, revision INTEGER,
  source_sha256 TEXT, formula TEXT, stem TEXT, sg TEXT,
  a REAL, b REAL, c REAL, al REAL, be REAL, ga REAL, volume REAL, z REAL,
  temperature REAL, pressure REAL, density REAL, reference TEXT, name TEXT,
  cif_path TEXT, str_path TEXT, stick_path TEXT,
  status TEXT, reason TEXT, warnings TEXT, cell_mass REAL, added TEXT,
  update_revision INTEGER
);
CREATE INDEX IF NOT EXISTS entries_sha ON entries(source_sha256);
CREATE TABLE IF NOT EXISTS peaks (
  entry_id TEXT, idx INTEGER, d REAL, tth REAL, hkl TEXT, m INTEGER,
  i_no_scale_pks REAL, rel REAL
);
CREATE INDEX IF NOT EXISTS peaks_entry ON peaks(entry_id);
CREATE TABLE IF NOT EXISTS merged_peaks (
  entry_id TEXT, grp INTEGER, tth REAL, d REAL, intensity REAL, n INTEGER, inst_hash TEXT
);
CREATE INDEX IF NOT EXISTS merged_entry ON merged_peaks(entry_id);
CREATE TABLE IF NOT EXISTS instrument (
  id INTEGER PRIMARY KEY CHECK (id = 1), name TEXT, block TEXT, tchz_line TEXT,
  wavelength REAL, lp_form TEXT, mono_deg REAL, slits TEXT, tchz TEXT, axial REAL,
  peak_shape_source TEXT, merge_fraction REAL, hash TEXT
);
CREATE TABLE IF NOT EXISTS searches (
  system TEXT PRIMARY KEY, date TEXT, ids TEXT
);
CREATE TABLE IF NOT EXISTS settings (
  key TEXT PRIMARY KEY, value TEXT
);
CREATE TABLE IF NOT EXISTS peak_blobs (
  entry_id TEXT PRIMARY KEY, n INTEGER, refl BLOB, merged BLOB, inst_hash TEXT
);
"""

# Compact storage (setting 'compact'): one peak_blobs row per entry instead of peaks and
# merged_peaks rows. refl: one record per stored reflection (coincident reflections joined, as in
# peaks), d descending, the first hkl label only and the summed multiplicity; merged: the merged
# peaks for the instrument of inst_hash, in 2-theta order. Readers take blobs first, then rows,
# so a library may hold both.
REFL_DT = np.dtype([("d", "<f4"), ("i", "<f4"), ("h", "<i2"), ("k", "<i2"), ("l", "<i2"), ("m", "<i2")])
MERGED_DT = np.dtype([("tth", "<f4"), ("d", "<f4"), ("i", "<f4")])

# Library settings (the settings table; a library without them behaves as before):
#   compact          '1': new entries are stored as blobs
#   organic_tth_max  2-theta limit (deg, at the library instrument's wavelength) for simulating
#                    organic entries (C and H in the formula); unset = sim_max
#   organic_cut_pct  keep only the reflections of merged peaks >= this % of the strongest merged
#                    peak (library instrument), organic entries only; unset = no cut
SETTINGS = ("compact", "organic_tth_max", "organic_cut_pct")
SQL_CHUNK = 30000                   # ids per IN (...) query (SQLite's variable limit is 32766)

# Standard atomic weights (IUPAC abridged), for the formula x Z mass check.
ATOMIC_WEIGHTS = dict(
    H=1.008, D=2.014, He=4.0026, Li=6.94, Be=9.0122, B=10.81, C=12.011, N=14.007, O=15.999,
    F=18.998, Ne=20.180, Na=22.990, Mg=24.305, Al=26.982, Si=28.085, P=30.974, S=32.06,
    Cl=35.45, Ar=39.95, K=39.098, Ca=40.078, Sc=44.956, Ti=47.867, V=50.942, Cr=51.996,
    Mn=54.938, Fe=55.845, Co=58.933, Ni=58.693, Cu=63.546, Zn=65.38, Ga=69.723, Ge=72.630,
    As=74.922, Se=78.971, Br=79.904, Kr=83.798, Rb=85.468, Sr=87.62, Y=88.906, Zr=91.224,
    Nb=92.906, Mo=95.95, Tc=98.0, Ru=101.07, Rh=102.91, Pd=106.42, Ag=107.87, Cd=112.41,
    In=114.82, Sn=118.71, Sb=121.76, Te=127.60, I=126.90, Xe=131.29, Cs=132.91, Ba=137.33,
    La=138.91, Ce=140.12, Pr=140.91, Nd=144.24, Pm=145.0, Sm=150.36, Eu=151.96, Gd=157.25,
    Tb=158.93, Dy=162.50, Ho=164.93, Er=167.26, Tm=168.93, Yb=173.05, Lu=174.97, Hf=178.49,
    Ta=180.95, W=183.84, Re=186.21, Os=190.23, Ir=192.22, Pt=195.08, Au=196.97, Hg=200.59,
    Tl=204.38, Pb=207.2, Bi=208.98, Po=209.0, At=210.0, Rn=222.0, Fr=223.0, Ra=226.0,
    Ac=227.0, Th=232.04, Pa=231.04, U=238.03, Np=237.0, Pu=244.0, Am=243.0, Cm=247.0,
)


# ==========================================================================
# Database
# ==========================================================================
def open_db(lib: Path | str, inst: dict | None = None, create: bool = False) -> sqlite3.Connection:
    """The full library in folder lib (or its pxrd_library.sqlite). create: start one when there is
    none (open_target). Otherwise a missing library, or a compressed one, stops with the
    reason, so a compressed library's folder never gains an empty full library (which a folder
    given to the screen or the plotter would then prefer)."""
    lib = Path(lib)
    if lib.is_file():
        if lib.name != sm.DB_NAME:
            raise SystemExit(f"{lib} is not a full library ({sm.DB_NAME}): {sm.COMPRESSED_ONLY}.")
        lib = lib.parent
    if not create and not (lib / sm.DB_NAME).is_file():
        if any(lib.glob("*.sqlite")):
            raise SystemExit(f"{lib} holds no full library: {sm.COMPRESSED_ONLY}.")
        raise SystemExit(f"No library in {lib}: build one with library.py fetch or import_cifs.py.")
    conn = sqlite3.connect(lib / sm.DB_NAME)
    conn.row_factory = sqlite3.Row
    conn.executescript(SCHEMA)
    # Added after the first libraries were built, so older databases gain it here.
    # 'cif' = _chemical_formula_sum; 'sites' = derived from the converted atom sites.
    cols = {r[1] for r in conn.execute("PRAGMA table_info(entries)")}
    if "formula_source" not in cols:
        conn.execute("ALTER TABLE entries ADD COLUMN formula_source TEXT")
        conn.execute("UPDATE entries SET formula_source = 'cif' WHERE formula IS NOT NULL")
        conn.commit()
    # The user's choices, kept through COD updates (ingest): preferred = 1 makes an entry its
    # look-alike slot's representative in the screen; note = free text shown with the entry.
    if "preferred" not in cols:
        conn.execute("ALTER TABLE entries ADD COLUMN preferred INTEGER NOT NULL DEFAULT 0")
        conn.execute("ALTER TABLE entries ADD COLUMN note TEXT")
        conn.commit()
    # Display label (entry_label): set on import; 'library.py labels' fills it for older entries.
    if "label" not in cols:
        conn.execute("ALTER TABLE entries ADD COLUMN label TEXT")
        conn.commit()
    # organic: 1 when the formula has C and H (decides the organic library rules; for a later
    # organics filter). lines_tth_max / lines_cut: the range and cut an entry was stored with
    # (NULL = sim_max, no cut).
    for col in ("organic INTEGER", "lines_tth_max REAL", "lines_cut REAL"):
        if col.split()[0] not in cols:
            conn.execute(f"ALTER TABLE entries ADD COLUMN {col}")
            conn.commit()
    fill_organic(conn)
    if inst is not None:
        sync_instrument(conn, inst)
    return conn


def open_target(arg, inst):
    """(conn, folder, base) to add entries to the library arg (--lib): the full library's
    connection and folder, and base, the CompressedLib it is to be added to (sm.write_target; None
    for a full library). Prints which library it is. After adding, call finish_target."""
    lib, comp = sm.write_target(arg)
    base = sm.PC.CompressedLib.load(comp) if comp else None
    new = not (lib / sm.DB_NAME).is_file()
    conn = open_db(lib, inst, create=True)
    if base is None:
        n = conn.execute("SELECT COUNT(*) FROM entries WHERE status = 'ok'").fetchone()[0]
        print(f"Full library {lib / sm.DB_NAME}: {n} usable entries")
        return conn, lib, None
    print(f"C{base.describe()[1:]}\n  in {base.folder}; new entries are prepared in {lib}")
    if new:       # as small as the compressed file needs: blobs, and organics only as far as its lines
        set_setting(conn, "compact", 1)
        top = sm.d_to_tth(base.meta["dmin"], inst["wavelength"])
        if math.isfinite(top):
            set_setting(conn, "organic_tth_max", math.ceil(top))
    return conn, lib, base


def finish_target(conn, lib, base, inst):
    """Copy what was added in a side folder (open_target) into its compressed library."""
    if base is not None:
        import compress_library
        pack_cifs(conn, lib, sm.PC.ADDED_CIF_ZIP)
        compress_library.add(base.path, inst)


def has_c_and_h(formula) -> bool:
    """The library's organic class: C and H (or D) in the formula. Not sm.is_organic (fetch's
    filter, which also keeps hydrated carbonates): MOFs and coordination compounds count here."""
    f = parse_formula(formula or "")
    return f.get("C", 0) > 0 and (f.get("H", 0) > 0 or f.get("D", 0) > 0)


def fill_organic(conn):
    """Set entries.organic where it is not set yet (new entries, older libraries)."""
    rows = conn.execute("SELECT entry_id, formula FROM entries WHERE organic IS NULL").fetchall()
    if rows:
        conn.executemany("UPDATE entries SET organic = ? WHERE entry_id = ?",
                         [(int(has_c_and_h(r[1])), r[0]) for r in rows])
        conn.commit()


def get_settings(conn) -> dict:
    """The library settings: compact (bool), organic_tth_max and organic_cut_pct (float or None)."""
    raw = dict(conn.execute("SELECT key, value FROM settings").fetchall())
    num = lambda k: float(raw[k]) if raw.get(k) not in (None, "") else None
    return dict(compact=raw.get("compact") == "1", organic_tth_max=num("organic_tth_max"),
                organic_cut_pct=num("organic_cut_pct"))


def set_setting(conn, key, value):
    """Set (value) or clear (None) one library setting."""
    if key not in SETTINGS:
        raise SystemExit(f"unknown setting {key}; known: {', '.join(SETTINGS)}")
    if value is None:
        conn.execute("DELETE FROM settings WHERE key = ?", (key,))
    else:
        conn.execute("INSERT OR REPLACE INTO settings VALUES (?, ?)", (key, str(value)))
    conn.commit()


def sync_instrument(conn, inst):
    """Store the instrument; if its hash changed, recompute LP-corrected
    relative intensities and merged peaks for every entry (Python only)."""
    row = conn.execute("SELECT hash, slits FROM instrument WHERE id = 1").fetchone()
    conn.execute(
        "INSERT OR REPLACE INTO instrument VALUES (1,?,?,?,?,?,?,?,?,?,?,?,?)",
        (inst["name"], inst["block"], inst["tchz_line"], inst["wavelength"], inst["lp_form"],
         inst["mono_deg"], inst["slits"], json.dumps(inst["tchz"]), inst["axial"],
         inst["peak_shape_source"], inst["merge_fraction"], inst["hash"]))
    conn.commit()
    if row is not None and row["hash"] != inst["hash"]:
        ids = [r[0] for r in conn.execute("SELECT entry_id FROM entries WHERE status = 'ok'")]
        # (blob entries: their merged peaks are recomputed; the stored cut stays as it was)
        print(f"Instrument changed: recomputing intensities and merged peaks for {len(ids)} entries.")
        for eid in ids:
            refresh_intensities(conn, eid, inst)
        conn.commit()


# ==========================================================================
# CIF trimming, ids, metadata
# ==========================================================================
KEEP_TAG = re.compile(
    r"^_(cell_|symmetry_|space_group|atom_site|atom_type_|chemical_formula|chemical_name|"
    r"cod_database_code|database_code|journal_|publ_author_name|publ_section_title|"
    r"citation_|diffrn_ambient_|exptl_crystal_density|pd_phase_name)", re.I)


def _text_field(lines, j):
    """The ;-delimited text field that starts at line j: (its lines, the index after it)."""
    blk = [lines[j]]
    j += 1
    while j < len(lines) and not lines[j].startswith(";"):
        blk.append(lines[j])
        j += 1
    if j < len(lines):
        blk.append(lines[j])
        j += 1
    return blk, j


def trim_cif(text: str) -> list[str]:
    """Trim a CIF to what the library needs, one output text per data block
    that has atom sites. Keeps cell, symmetry, sites, ADPs, formula, ids,
    temperature, pressure, density and reference; drops everything else
    (_refln_ loops, _shelx_*_file text, processing details)."""
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    blocks, cur, revision = [], None, []
    i, n = 0, len(lines)
    while i < n:
        s = lines[i]
        st = s.strip()
        if not st:
            i += 1
            continue
        if st.startswith("#"):
            if re.match(r"#\$(Date|Revision)", st):
                revision.append(st)
            i += 1
            continue
        low = st.lower()
        if low.startswith("data_"):
            cur = [st]
            blocks.append(cur)
            i += 1
            continue
        if cur is None:
            cur = ["data_unnamed"]
            blocks.append(cur)
        if low.startswith("loop_"):
            rest = st[5:].strip()
            tags = rest.split() if rest else []
            j = i + 1
            while j < n and lines[j].strip().startswith("_"):
                tags += lines[j].strip().split()
                j += 1
            body = []
            while j < n:
                t = lines[j]
                ts = t.strip()
                if t.startswith(";"):
                    blk, j = _text_field(lines, j)
                    body.extend(blk)
                    continue
                if ts.startswith("_") or ts.lower().startswith(("loop_", "data_")):
                    break
                if not ts or ts.startswith("#"):
                    j += 1
                    continue
                body.append(ts)
                j += 1
            if tags and KEEP_TAG.match(tags[0]):
                cur.extend(["loop_"] + tags + body)
            i = j
            continue
        if st.startswith("_"):
            parts = st.split(None, 1)
            item = [st]
            j = i + 1
            if len(parts) == 1:
                while j < n and (not lines[j].strip() or lines[j].strip().startswith("#")):
                    j += 1
                if j < n and lines[j].startswith(";"):
                    blk, j = _text_field(lines, j)
                    item += blk
                elif j < n:
                    item.append(lines[j].strip())
                    j += 1
            if KEEP_TAG.match(parts[0]):
                cur.extend(item)
            i = j
            continue
        i += 1
    out = []
    for b in blocks:
        body = "\n".join(b)
        if re.search(r"^_atom_site_fract_x", body, re.M):
            out.append("\n".join(revision + b) + "\n")
    return out


def canonical(trimmed: str) -> str:
    """A trimmed CIF reduced to compare: white space evened out, comments and the data_ line left out."""
    keep = [re.sub(r"\s+", " ", ln.strip()) for ln in trimmed.splitlines()]
    keep = [ln for ln in keep if ln and not ln.startswith("#") and not ln.lower().startswith("data_")]
    return "\n".join(keep)


def _scalar(lines, *tags):
    """The first of these tags with a value in the CIF, or None ('?' and '.' count as none)."""
    for t in tags:
        v = cif_to_str.find_scalar_tag(lines, t)
        if v not in (None, "?", "."):
            return v
    return None


def _num(v):
    """A CIF number as a float, or None."""
    if v is None:
        return None
    try:
        return cif_to_str.parse_cif_value(v)
    except Exception:
        return None


def code_id(lines) -> str | None:
    """Entry id from a database code tag: cod_1010942, icsd_82028, ..."""
    v = _scalar(lines, "_cod_database_code")
    if v:
        return "cod_" + re.sub(r"\W", "", v)
    for ln in lines:
        m = re.match(r"\s*_database_code_(\w+)\s+'?\"?([\w-]+)", ln)
        if m and m.group(2) not in ("?", "."):
            return m.group(1).lower() + "_" + re.sub(r"\W", "", m.group(2))
    return None


def cif_metadata(trimmed: str) -> dict:
    """What the entries table keeps of a CIF: formula, space group, cell, conditions, density, name, reference
    and COD revision; None where it is not given."""
    lines = trimmed.splitlines()
    rev = re.search(r"#\$Revision:\s*(\d+)", trimmed)
    formula = _scalar(lines, "_chemical_formula_sum")
    ref = " ".join(x for x in (_scalar(lines, "_journal_name_full"), _scalar(lines, "_journal_year"),
                               _scalar(lines, "_journal_volume"), _scalar(lines, "_journal_page_first")) if x)
    return dict(
        revision=int(rev.group(1)) if rev else None,
        formula=formula.strip("'\" ") if formula else None,
        sg=_scalar(lines, "_symmetry_space_group_name_H-M", "_space_group_name_H-M_alt"),
        a=_num(_scalar(lines, "_cell_length_a")), b=_num(_scalar(lines, "_cell_length_b")),
        c=_num(_scalar(lines, "_cell_length_c")), al=_num(_scalar(lines, "_cell_angle_alpha")),
        be=_num(_scalar(lines, "_cell_angle_beta")), ga=_num(_scalar(lines, "_cell_angle_gamma")),
        volume=_num(_scalar(lines, "_cell_volume")), z=_num(_scalar(lines, "_cell_formula_units_Z")),
        temperature=_num(_scalar(lines, "_cell_measurement_temperature", "_diffrn_ambient_temperature")),
        pressure=_num(_scalar(lines, "_cell_measurement_pressure", "_diffrn_ambient_pressure")),
        density=_num(_scalar(lines, "_exptl_crystal_density_diffrn")),
        name=_scalar(lines, "_chemical_name_mineral", "_chemical_name_common", "_chemical_name_systematic"),
        reference=ref or None,
    )


parse_formula = sm.parse_formula   # lives in smcommon (the names need it); kept here for callers

LABEL_MAX = 60
# CIF markup for Greek letters (\a = alpha, ...), as polymorph names write them.
_CIF_GREEK = dict(a="alpha", b="beta", g="gamma", d="delta", e="epsilon", z="zeta", h="eta", q="theta",
                  i="iota", k="kappa", l="lambda", m="mu", n="nu", x="xi", p="pi", r="rho", s="sigma",
                  t="tau", u="upsilon", f="phi", c="chi", y="psi", w="omega")


def _clean_text(v: str | None) -> str:
    """A CIF name value as display text: CIF Greek markup spelt out, '$' dropped, '_' as a space,
    outer '?' stripped ('?cubic-ZrMo2O8?'), spaces collapsed; '' for nothing, '?' or '.'."""
    v = (v or "").strip().strip("'\"").strip()
    if v in ("", "?", "."):
        return ""
    v = re.sub(r"\\([a-zA-Z])", lambda m: _CIF_GREEK.get(m.group(1).lower(), m.group(1)), v)
    v = v.replace("$", "").replace("_", " ").strip("? ")
    return re.sub(r"\s+", " ", v).strip()


# Chalcogens and halogens: a flat structural formula starting with one ('O Zn') copies the Hill
# sum. N and H are left out: ammonium and hydrogen compounds rightly start with them (NH4VO3).
_ANION_FORMERS = set("O S Se Te Po F Cl Br I At".split())
_ELEMENTS = frozenset(sm.IUPAC_SEQUENCE)


def _fix_caps(m) -> str:
    """'TI' -> 'Ti' in a structural formula: only when the two capitals cannot be read as two
    elements (so 'CO' and 'NH' stay) and the title-case form is one."""
    a, b = m.group(1), m.group(2)
    if a in _ELEMENTS and b in _ELEMENTS or (a + b.lower()) not in _ELEMENTS:
        return m.group(0)
    return a + b.lower()


def polymorph_tag(lines) -> str:
    """The polymorph after ' - ' in the systematic or common name ('Yttrium oxide - B' -> 'B',
    'Silicon oxide $-alpha' -> 'alpha', 'Tetrabarium diniobate - alpha' -> 'alpha'); '' if none."""
    for tag in ("_chemical_name_systematic", "_chemical_name_common"):
        v = (cif_to_str.find_scalar_tag(lines, tag) or "").replace("$-", " - ")
        m = re.search(r"\s-\s+(.+)$", v)
        if m:
            t = _clean_text(m.group(1)).lstrip("- ")
            if t and "?" not in t and len(t) <= 25:
                return t
    return ""


def entry_label(trimmed: str, formula: str | None, z: float | None) -> str:
    """The entry's display label (shown beside its stem; never a key, never in a file name):
    - the formula: _chemical_formula_structural without spaces ('Sr (Nb O3)2' -> 'Sr(NbO3)2'),
      unless absent, holding '?', '|' or '[', naming other elements than the formula (H aside;
      'TI' read as Ti), or flat and starting with an anion former ('O Zn', a Hill-order copy of
      the sum); else the stem's formula (smcommon.formula_name);
    - in brackets: the mineral name, else a one-word common name ('ZSM-5'), and the polymorph
      tag (polymorph_tag), e.g. 'Al2O3 (Corundum)', 'Y2O3 (B)', 'Bi2O3 (Bismite, alpha)'.
    At most LABEL_MAX characters. Only the CIF and the formula are read, so the same CIF always
    gives the same label."""
    lines = trimmed.splitlines()
    struct = _clean_text(cif_to_str.find_scalar_tag(lines, "_chemical_formula_structural"))
    struct = re.sub(r"(?<![A-Za-z])([A-Z])([A-Z])(?![A-Za-z])", _fix_caps, struct)
    els = re.findall(r"[A-Z][a-z]?", struct)
    same_elements = set(els) - {"H", "D"} == set(sm.parse_formula(formula)) - {"H", "D"}
    # flat and starting with an anion former while holding other elements, as some COD CIFs copy
    # the Hill-order sum ('O Zn'): the IUPAC-ordered formula is used instead ('ZnO'). Flat
    # formulas written the chemists' way ('La2 O2 S', 'Bi4 Ti3 O12', 'Ni Ti') are kept.
    anion_first = ("(" not in struct and len(set(els)) > 1 and els[0] in _ANION_FORMERS
                   and not set(els) <= _ANION_FORMERS)
    if struct and same_elements and not anion_first and not re.search(r"[?|\[\]]", struct):
        main = struct.replace(" ", "")
    else:
        # the stem's formula, with its decimal points back ('Al3O3p52' -> 'Al3O3.52')
        main = re.sub(r"(?<=\d)p(?=\d)", ".", sm.formula_name(formula, z) or sm.formula_tag(formula, z))
    quals = []
    mineral = _clean_text(cif_to_str.find_scalar_tag(lines, "_chemical_name_mineral"))
    common = _clean_text(cif_to_str.find_scalar_tag(lines, "_chemical_name_common"))
    if mineral:
        quals.append(mineral)
    elif common and " " not in common and len(common) <= 20 and common.replace(" ", "") != main:
        quals.append(common)
    poly = polymorph_tag(lines)
    if poly and not any(poly.lower() in q.lower() for q in quals):
        quals.append(poly)
    # Too long: drop the bracket's parts from the end rather than cut through them; a formula
    # longer than LABEL_MAX on its own is cut and ends in '…'.
    while quals and len(main) + len(", ".join(quals)) + 3 > LABEL_MAX:
        quals.pop()
    if len(main) > LABEL_MAX:
        return main[:LABEL_MAX - 1] + "…"
    return main + (f" ({', '.join(quals)})" if quals else "")


_SITE_POSNS = re.compile(r"\bnum_posns\s+(\d+)")
_SITE_OCC = re.compile(r"\bocc\s+([A-Za-z]+)\S*\s+(?:[@!]?\w*\s+)?([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)")


def formula_from_sites(str_text: str) -> tuple[str, int] | None:
    """Formula and Z from a cif_to_str .str: cell contents = sum over sites of
    num_posns x occ per element, divided by the largest Z that leaves every count
    within 0.01 of a whole number (Z = 1, the cell contents, when none does).
    None when a site has no num_posns or no numeric occ: the contents would be
    incomplete, and a wrong formula is worse than none."""
    counts: dict[str, float] = {}
    n_sites = 0
    for ln in str_text.splitlines():
        if not re.match(r"\s*site\s", ln):
            continue
        n_sites += 1
        mp, occs = _SITE_POSNS.search(ln), _SITE_OCC.findall(ln)
        # num_posns 0 is cif_to_str's "multiplicity not computed" fallback.
        if not mp or int(mp.group(1)) == 0 or not occs:
            return None
        for species, occ in occs:
            m = re.match(r"[A-Z][a-z]?", species[0].upper() + species[1:].lower())
            if not m:
                return None
            counts[m.group(0)] = counts.get(m.group(0), 0.0) + int(mp.group(1)) * float(occ)
    counts = {e: c for e, c in counts.items() if c > 1e-6}
    if not n_sites or not counts:
        return None
    z = 1
    for cand in range(int(min(counts.values()) + 1e-6), 1, -1):
        if all(abs(c / cand - round(c / cand)) < 0.01 for c in counts.values()):
            z = cand
            break

    def fmt(n):
        n = round(n / z, 3)
        return "" if n == 1 else (str(int(n)) if n == int(n) else f"{n:g}")

    # Hill order, as CIFs write _chemical_formula_sum: C, H, then alphabetical (no C: all alphabetical).
    order = sorted(counts, key=lambda e: ((0, e) if "C" in counts and e in ("C", "H") else (1, e)))
    return " ".join(f"{e}{fmt(counts[e])}" for e in order), z


def derive_formula(lib: Path, trimmed: str) -> tuple[str, int] | None:
    """Convert a trimmed CIF that has no _chemical_formula_sum and read its
    formula from the sites. The CIF goes through a scratch file in batches/."""
    scratch = lib / "batches" / "_formula_probe.cif"
    scratch.parent.mkdir(exist_ok=True)
    scratch.write_text(trimmed, encoding="utf-8")
    try:
        text, _ = cif_to_str.convert(str(scratch))
    except (Exception, SystemExit):
        return None
    finally:
        scratch.unlink(missing_ok=True)
    return formula_from_sites(text)


# ==========================================================================
# Ingest: one raw CIF file -> trimmed entries (status 'pending')
# ==========================================================================
def _sg_key(sg):
    """A space group symbol as a key to compare: no spaces or underscores, lower case."""
    return re.sub(r"[\s_]", "", (sg or "")).lower()


def same_structure(conn, meta, formula, base=None):
    """An entry already in the library (ok or pending; or in base, a CompressedLib) with the same elements, space group
    and cell (lengths within DUP_CELL_TOL, angles within 0.5 deg), or None."""
    tol = sm.threshold("DUP_CELL_TOL")
    els = set(parse_formula(formula or ""))
    if not els or not all(meta.get(k) for k in ("a", "b", "c")):
        return None
    rows = conn.execute("SELECT entry_id, formula, sg, a, b, c, al, be, ga FROM entries "
                        "WHERE status IN ('ok', 'pending')")
    for r in itertools.chain(rows, base.rows_with(els) if base is not None else ()):
        if set(parse_formula(r["formula"] or "")) != els or _sg_key(r["sg"]) != _sg_key(meta["sg"]):
            continue
        if not all(r[k] for k in ("a", "b", "c")):
            continue
        if all(abs(r[k] - meta[k]) <= tol * r[k] for k in ("a", "b", "c")) and \
                all(abs((r[k] or 90) - (meta[k] or 90)) <= 0.5 for k in ("al", "be", "ga")):
            return r["entry_id"]
    return None


def ingest(conn, lib: Path, raw: bytes, original: str, source: str, prefix: str,
           allow_update=False, cod_revision=None, check_structure=False, base=None) -> list[tuple[str, str]]:
    """Returns [(outcome, entry_id)] with outcome in new|skip|update|updated|same.
    Checks cheapest first: original-bytes SHA, database code, trimmed-text hash; with
    check_structure (own CIFs), also the same structure already present (same_structure):
    outcome 'same', with the existing entry's id. base: the CompressedLib being added to
    (open_target), whose entries count as present; it stores no revisions, so one of its entries
    is processed again only with allow_update."""
    sha = sm.sha256_bytes(raw)
    hit = conn.execute("SELECT entry_id FROM entries WHERE source_sha256 = ?", (sha,)).fetchone()
    if hit:
        return [("skip", hit[0])]
    text = raw.decode("utf-8", errors="replace")
    results = []
    for trimmed in trim_cif(text):
        lines = trimmed.splitlines()
        meta = cif_metadata(trimmed)
        if cod_revision and not meta["revision"]:
            meta["revision"] = cod_revision
        eid = code_id(lines)
        if eid is None:
            eid = f"{prefix}_{sm.sha256_bytes(canonical(trimmed).encode())[:10]}"
        row = conn.execute("SELECT revision FROM entries WHERE entry_id = ?", (eid,)).fetchone()
        if row is not None:
            newer = (meta["revision"] or 0) > (row["revision"] or 0)
            if newer and not allow_update:
                conn.execute("UPDATE entries SET update_revision = ? WHERE entry_id = ?",
                             (meta["revision"], eid))
                results.append(("update", eid))
                continue
            if not newer:
                results.append(("skip", eid))
                continue
            kept = conn.execute("SELECT preferred, note FROM entries WHERE entry_id = ?", (eid,)).fetchone()
            delete_entry(conn, lib, eid)
            outcome = "updated"
        elif base is not None and eid in base.index:
            if not allow_update:
                results.append(("skip", eid))
                continue
            outcome = "updated"
            kept = dict(preferred=0, note=None)
        else:
            outcome = "new"
        # No _chemical_formula_sum: derive it from the sites, so the entry has a
        # chemistry to be searched by. Left None only if that fails too.
        formula_source = "cif" if meta["formula"] else None
        if not meta["formula"]:
            derived = derive_formula(lib, trimmed)
            if derived:
                meta["formula"], z_sites = derived
                meta["z"] = meta["z"] or z_sites
                formula_source = "sites"
        if check_structure and outcome == "new":
            twin = same_structure(conn, meta, meta["formula"], base)
            if twin:
                print(f"  {Path(original).name}: same structure as {twin} (elements, space group, cell): skipped")
                results.append(("same", twin))
                continue
        meta["formula"] = sm.fix_symbol_case(meta["formula"])
        stem = sm.file_stem(eid, meta["formula"], meta["z"])
        cif_path = Path("cif") / f"{stem}.cif"
        (lib / cif_path).write_text(trimmed, encoding="utf-8")
        conn.execute(
            """INSERT INTO entries (entry_id, source, original, revision, source_sha256, formula, stem,
               sg, a, b, c, al, be, ga, volume, z, temperature, pressure, density, reference, name,
               cif_path, status, added, formula_source)
               VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,'pending',?,?)""",
            (eid, source, original, meta["revision"], sha, meta["formula"], stem, meta["sg"],
             meta["a"], meta["b"], meta["c"], meta["al"], meta["be"], meta["ga"], meta["volume"],
             meta["z"], meta["temperature"], meta["pressure"], meta["density"], meta["reference"],
             meta["name"], cif_path.as_posix(), datetime.now().isoformat(timespec="seconds"),
             formula_source))
        conn.execute("UPDATE entries SET label = ?, organic = ? WHERE entry_id = ?",
                     (entry_label(trimmed, meta["formula"], meta["z"]), int(has_c_and_h(meta["formula"])), eid))
        if outcome == "updated":
            conn.execute("UPDATE entries SET preferred = ?, note = ? WHERE entry_id = ?",
                         (kept["preferred"], kept["note"], eid))
        results.append((outcome, eid))
    if not results:                          # no data block with atom sites: recorded, so not fetched again
        eid = f"{prefix}_{Path(original).stem}" if source == "cod" else f"{prefix}_{sha[:10]}"
        conn.execute("INSERT OR IGNORE INTO entries (entry_id, source, original, source_sha256, status, reason, "
                     "added) VALUES (?,?,?,?,'nosites','no atom sites with coordinates',?)",
                     (eid, source, original, sha, datetime.now().isoformat(timespec="seconds")))
        results.append(("nosites", eid))
    conn.commit()
    return results


def delete_entry(conn, lib, eid):
    """Delete an entry: its rows and its files. The caller commits."""
    row = conn.execute("SELECT cif_path, str_path, stick_path FROM entries WHERE entry_id = ?",
                       (eid,)).fetchone()
    if row:
        for p in row:
            if p and (lib / p).exists():
                (lib / p).unlink()
    for t in ("entries", "peaks", "merged_peaks", "peak_blobs"):
        conn.execute(f"DELETE FROM {t} WHERE entry_id = ?", (eid,))


# ==========================================================================
# Convert (cif_to_str) and simulate (TOPAS, batched, bisected on failure)
# ==========================================================================
def convert_pending(conn, lib: Path) -> int:
    """Convert each pending entry's CIF to a str block; one that cannot be is marked failed with the reason.
    Returns how many were pending."""
    rows = conn.execute("SELECT entry_id, stem, cif_path FROM entries WHERE status = 'pending'").fetchall()
    for r in rows:
        try:
            text, warns = cif_to_str.convert(str(sm.cif_file(lib, r["cif_path"])))
        except (Exception, SystemExit) as e:  # a bad CIF must not stop the batch
            conn.execute("UPDATE entries SET status='failed', reason=? WHERE entry_id=?",
                         (f"cif_to_str: {type(e).__name__}: {e}"[:500], r["entry_id"]))
            continue
        if not re.search(r"^\s*site\s", text, re.M):
            conn.execute("UPDATE entries SET status='failed', reason=? WHERE entry_id=?",
                         ("cif_to_str produced no sites", r["entry_id"]))
            continue
        str_path = Path("str") / f"{r['stem']}.str"
        head = "".join(f"' cif_to_str warning: {w}\n" for w in warns)
        (lib / str_path).write_text(head + text + "\n", encoding="utf-8")
        conn.execute("UPDATE entries SET status='converted', str_path=?, warnings=? WHERE entry_id=?",
                     (str_path.as_posix(), json.dumps(summarize_warnings(warns)), r["entry_id"]))
    conn.commit()
    return len(rows)


_WARN_SITE = re.compile(r"^[A-Za-z0-9_'+\-()]+:\s+")
_WARN_NUM = re.compile(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?")


def summarize_warnings(warns, max_chars=2000):
    """cif_to_str's warnings as stored in the library: per-site messages that differ only in the
    site label and numbers are kept once, with how many sites gave them ('... [and 33 more
    sites]'); the whole list cut to max_chars. cif_to_str writes one message per atom site, which
    in a large library is gigabytes of repeated text."""
    groups = {}
    for w in warns:
        key = _WARN_NUM.sub("#", _WARN_SITE.sub("", w))
        if key in groups:
            groups[key][1] += 1
        else:
            groups[key] = [w, 1]
    out, n = [], 0
    for w, k in groups.values():
        s = w if k == 1 else f"{w} [and {k - 1} more site{'s' if k > 2 else ''}]"
        if n + len(s) > max_chars:
            out.append(f"[{len(groups) - len(out)} more kinds of warning not stored]")
            break
        out.append(s)
        n += len(s)
    return out


def _str_body(lib, row):
    """The entry's str body: its .str while it exists, else converted again from its CIF (the
    .str is deleted once the entry is simulated)."""
    if row["str_path"] and (lib / row["str_path"]).exists():
        text = (lib / row["str_path"]).read_text(encoding="utf-8")
    else:
        text, _ = cif_to_str.convert(str(sm.cif_file(lib, row["cif_path"])))
    text = "\n".join(ln for ln in text.splitlines() if not ln.lstrip().startswith("'"))
    return re.sub(r"^\s*str\s*\n", "", text, count=1)


def write_batch(lib: Path, inst: dict, rows, name: str) -> Path:
    """One simulation .inp: dummy yobs_eqn data over the instrument range,
    the instrument block, one str per entry with scale 1, MVW and TOPAS's own
    Create_hklm_d_Th2_Ip_file. iters 0; no PO or other sample terms."""
    bdir = lib / "batches"
    out = [
        "' topas-search-match library simulation batch (generated; do not edit)",
        "iters 0",
        "yobs_eqn !dummy = 1;",
        f"   min {inst['sim_min']} max {inst['sim_max']} del {inst['sim_step']}",
        "   bkg 1",
    ] + ["   " + ln for ln in inst["block"].splitlines()]
    for r in rows:
        stick = sm.topas_install.topas_path(lib / "sticks" / f"{r['stem']}.txt")
        mass = sm.topas_install.topas_path(bdir / f"{r['stem']}_mass.txt")
        out += ["   str", f'      phase_name "{r["stem"]}"']
        out += ["      " + ln.strip() for ln in _str_body(lib, r).splitlines() if ln.strip()]
        out += ["      scale 1", "      MVW(0, 0, 0)",
                f'      Create_hklm_d_Th2_Ip_file("{stick}")',
                f'      out "{mass}"',
                '         Out(Get(cell_mass), "%.8g")',
                '         Out(Get(cell_volume), " %.8g\\n")']
    out += ["   for strs { " + inst["tchz_line"] + " }", ""]
    path = bdir / f"{name}.inp"
    sm.topas_install.write_inp(path, "\n".join(out))   # the code page: TOPAS does not read UTF-8
    return path


def simulate(conn, lib: Path, inst: dict, batch: int = 100, timeout_per=6.0, echo=True,
             check_syntax=False) -> dict:
    """Simulate every converted entry in batches. A batch goes straight to tc.exe; one that fails
    is halved until the failing entry is alone, which is marked failed with TOPAS's message and,
    for that one-entry file only, check_inp_syntax's (cheap there; on whole batches it is slow
    and grows faster than the file). check_syntax=True checks every batch first."""
    st = get_settings(conn)
    org_max = st["organic_tth_max"]
    rows = conn.execute("SELECT * FROM entries WHERE status = 'converted' ORDER BY entry_id").fetchall()
    if rows:          # a library folder TOPAS cannot write into: say so once, before any batch
        try:
            sm.topas_install.topas_path(lib)
        except sm.topas_install.TopasPathError as e:
            raise SystemExit(f"TOPAS cannot simulate into this library: {e}")
        n = len(str(lib)) + 70                     # sticks\<stem>.txt, batches\<name>.inp
        if n > sm.topas_install.TOPAS_PATH_MAX:
            raise SystemExit(f"TOPAS cannot simulate into this library: its folder's path is "
                             f"{len(str(lib))} characters and the file names add up to 70; TOPAS "
                             f"cannot open a path longer than {sm.topas_install.TOPAS_PATH_MAX}: "
                             f"{lib}\nUse a folder nearer the top of the drive.")
    # With an organic range set, organic and other entries go in separate batches (different
    # simulation ranges); otherwise one class.
    classes = [[r for r in rows if not r["organic"]], [r for r in rows if r["organic"]]] \
        if org_max is not None else [rows]
    queue = [c[i:i + batch] for c in classes for i in range(0, len(c), batch)]
    stats = dict(ok=0, rejected=0, failed=0, runs=0)
    k = 0
    while queue:
        chunk = queue.pop(0)
        k += 1
        for r in chunk:
            for p in (lib / "sticks" / f"{r['stem']}.txt", lib / "batches" / f"{r['stem']}_mass.txt"):
                if p.exists():
                    p.unlink()
        b_inst = dict(inst, sim_max=min(inst["sim_max"], org_max)) \
            if org_max is not None and chunk[0]["organic"] else inst
        inp = write_batch(lib, b_inst, chunk, f"b{k:04d}")
        chk = sm.check_syntax([inp]).get(str(inp.resolve()), ("?", [])) if check_syntax else ("skip", [])
        if chk[0] == "FAIL":
            res = sm.TcResult(False, None, "\n".join(chk[1]), "check_inp_syntax FAIL")
        else:
            res = sm.run_tc(inp, timeout=60 + timeout_per * len(chunk))
            stats["runs"] += 1
        bad = not res.ok or "error" in (res.stdout or "").lower() and "Rwp" not in (res.stdout or "")
        if bad:
            if len(chunk) > 1:
                h = len(chunk) // 2
                queue[:0] = [chunk[:h], chunk[h:]]
                continue
            r = chunk[0]
            reason = (res.error or "") + ": " + res.tail()
            if not check_syntax:              # the one-entry file: the checker's message too
                c1 = sm.check_syntax([inp]).get(str(inp.resolve()), ("?", []))
                if c1[0] == "FAIL":
                    reason += " | check_inp_syntax: " + "; ".join(c1[1])
            conn.execute("UPDATE entries SET status='failed', reason=? WHERE entry_id=?",
                         (reason[:2000], r["entry_id"]))
            stats["failed"] += 1
            conn.commit()
            continue
        for r in chunk:
            stats[store_simulation(conn, lib, inst, r, st)] += 1
        conn.commit()
        if echo:
            print(f"  batch {k}: {len(chunk)} structures simulated", flush=True)
    for p in (lib / "batches").glob("*"):     # scratch: each failure's reason is in the database
        if p.is_file():
            p.unlink()
    return stats


def mass_check(row, cell_mass, cell_volume):
    """TOPAS cell mass vs the CIF's formula x Z (with and without H, since
    X-ray structures often omit H sites); else density vs
    _exptl_crystal_density_diffrn. Returns (ok, message or None)."""
    f = parse_formula(row["formula"] or "")
    # A formula derived from the sites gives back the sites' own mass: no check at all.
    from_sites = "formula_source" in row.keys() and row["formula_source"] == "sites"
    if f and row["z"] and not from_sites and all(el in ATOMIC_WEIGHTS for el in f):
        m_all = sum(ATOMIC_WEIGHTS[e] * n for e, n in f.items()) * row["z"]
        m_noh = sum(ATOMIC_WEIGHTS[e] * n for e, n in f.items() if e not in ("H", "D")) * row["z"]
        dev = abs(cell_mass - m_all) / m_all
        if dev <= MASS_TOL:
            return True, None
        if m_noh > 0 and abs(cell_mass - m_noh) / m_noh <= MASS_TOL:
            return True, "H not in the site list (mass matches formula without H)"
        return False, (f"cell mass {cell_mass:.2f} vs formula x Z {m_all:.2f} "
                       f"({100 * dev:.1f}% off)")
    if row["density"] and cell_volume:
        dens = cell_mass * 1.66054 / cell_volume
        dev = abs(dens - row["density"]) / row["density"]
        return (dev <= MASS_TOL, None if dev <= MASS_TOL else
                f"density {dens:.3f} vs CIF {row['density']:.3f} ({100 * dev:.1f}% off)")
    if from_sites:
        return True, "formula derived from the atom sites (no _chemical_formula_sum); mass unchecked"
    return True, "mass unchecked (no formula x Z or density in the CIF)"


SITE_RE = re.compile(r"^\s*site\s+(\S+)(.*)$", re.M)
EIGHT_PI2 = 8 * np.pi ** 2


def mean_beq(str_text: str) -> float | None:
    """The structure's mean displacement parameter (beq, A^2), each site weighted by its share of
    the scattering: multiplicity x occupancy x (atomic weight)^2. Anisotropic sites count as
    8 pi^2 x mean(u11, u22, u33). None when no site gives a value. A wrong unit in the CIF (U for B,
    U x 100) or a broken structure shows as an absurd mean (ADP_MAX_BEQ)."""
    tot = wsum = 0.0
    for _label, rest in SITE_RE.findall(str_text):
        n = re.search(r"num_posns\s+(\d+)", rest)
        occ = re.findall(r"occ\s+([A-Z][a-z]?)\S*\s+([-0-9.eE]+)", rest)
        if not occ:
            continue
        val = lambda k: re.search(rf"\b{k}\s+(?:@\s+|!\s*)?(?:\w+\s+)?([-0-9.eE]+)(?=\s|$)", rest)  # noqa: E731
        b = val("beq")
        if b:
            beq = float(b.group(1))
        else:
            u = {}
            for k in ("u11", "u22", "u33"):
                m = val(k)
                g = re.search(rf"\b{k}\s*=\s*Get\((u\d\d)\)", rest)
                u[k] = float(m.group(1)) if m else (u.get(g.group(1)) if g else None)
            if None in u.values():
                continue
            beq = EIGHT_PI2 * sum(u.values()) / 3
        w = (int(n.group(1)) if n else 1) * sum(float(o) * ATOMIC_WEIGHTS.get(el, 0) ** 2 for el, o in occ)
        tot += w * beq
        wsum += w
    return tot / wsum if wsum > 0 else None


def adp_problem(lib, row) -> str | None:
    """The reason to reject an entry for absurd displacement parameters, or None."""
    try:
        b = mean_beq(_str_body(lib, row))
    except Exception:                                   # noqa: BLE001 - no str: not checked
        return None
    if b is not None and b > ADP_MAX_BEQ:
        return (f"mean displacement parameter {b:.1f} A^2 (scattering-weighted beq) above ADP_MAX_BEQ "
                f"{ADP_MAX_BEQ:g}: wrong ADP units or a broken structure in the CIF")
    return None


def check_adp(conn, lib: Path, dry_run=False) -> list:
    """Reject the usable entries whose mean beq is above ADP_MAX_BEQ (adp_problem)."""
    out = []
    for r in conn.execute("SELECT * FROM entries WHERE status = 'ok'").fetchall():
        why = adp_problem(lib, r)
        if why:
            out.append((r["entry_id"], r["formula"], why))
            if not dry_run:
                conn.execute("UPDATE entries SET status='rejected', reason=? WHERE entry_id=?",
                             (why, r["entry_id"]))
    conn.commit()
    return out


def rename_stems(conn, lib: Path, dry_run=False) -> tuple[list[dict], Path]:
    """Give every entry the present standard stem (smcommon.file_stem from its formula and Z),
    renaming its cif/ file (and a failed entry's .str) to match, and write each element symbol of
    the stored formula in its proper case. Every entry is listed, changed or not, in a CSV in the
    library folder (stem_renames.csv; stem_renames_dry_run.csv with dry_run, which changes
    nothing else). Running it again changes nothing. Stops before any change if a new name
    would clash with another entry's or with a file already there."""
    rows = conn.execute("SELECT entry_id, status, formula, z, stem, cif_path, str_path FROM entries "
                        "WHERE stem IS NOT NULL ORDER BY entry_id").fetchall()
    plan, taken = [], {}
    for r in rows:
        formula = sm.fix_symbol_case(r["formula"])
        new = sm.file_stem(r["entry_id"], formula, r["z"])
        name = sm.formula_name(formula, r["z"])
        flags = []
        if formula != r["formula"]:
            flags.append("symbol case fixed")
        if r["formula"] and name is None:
            flags.append("formula not read: old form kept")
        if name and len(name) > sm.NAME_MAX:
            flags.append(f"cut to {sm.NAME_MAX} characters")
        if name and r["z"] == 1 and name != sm.formula_name(formula, None):
            flags.append("reduced (Z = 1)")
        if new.lower() in taken:
            raise SystemExit(f"rename-stems: {r['entry_id']} and {taken[new.lower()]} would both be {new}")
        taken[new.lower()] = r["entry_id"]
        plan.append(dict(entry_id=r["entry_id"], status=r["status"], formula=r["formula"] or "",
                         z="" if r["z"] is None else f"{r['z']:g}", old_stem=r["stem"], new_stem=new,
                         changed="yes" if new != r["stem"] else "", notes="; ".join(flags),
                         _formula=formula, _row=r))
    moves = []                                  # (old path, new path) of the files to rename
    for p in plan:
        r = p["_row"]
        if p["new_stem"] == r["stem"]:
            continue
        for col, sub, ext in (("cif_path", "cif", ".cif"), ("str_path", "str", ".str")):
            if r[col] and (lib / r[col]).exists():
                dst = lib / sub / f"{p['new_stem']}{ext}"
                if dst.exists() and dst.resolve() != (lib / r[col]).resolve():
                    raise SystemExit(f"rename-stems: {dst} already exists; nothing changed")
                moves.append((lib / r[col], dst))
    out = lib / ("stem_renames_dry_run.csv" if dry_run else "stem_renames.csv")
    with out.open("w", newline="", encoding="utf-8") as fh:
        cols = ["entry_id", "status", "formula", "z", "old_stem", "new_stem", "changed", "notes"]
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(plan)
    if dry_run:
        return plan, out
    for src, dst in moves:
        src.rename(dst)
    for p in plan:
        r = p["_row"]
        if p["new_stem"] == r["stem"] and p["_formula"] == r["formula"]:
            continue
        cif = f"cif/{p['new_stem']}.cif" if r["cif_path"] else None
        st = f"str/{p['new_stem']}.str" if r["str_path"] else None
        conn.execute("UPDATE entries SET stem = ?, cif_path = ?, str_path = ?, formula = ? WHERE entry_id = ?",
                     (p["new_stem"], cif, st, p["_formula"], r["entry_id"]))
    conn.commit()
    return plan, out


def fill_labels(conn, lib: Path, dry_run=False) -> list[tuple[str, str | None, str]]:
    """Set every entry's label (entry_label) from its stored CIF. Returns [(entry_id, old, new)]
    for the labels that change; running it again changes nothing."""
    out = []
    for r in conn.execute("SELECT entry_id, formula, z, cif_path, label FROM entries "
                          "WHERE cif_path IS NOT NULL ORDER BY entry_id").fetchall():
        p = lib / r["cif_path"]
        if not p.exists():
            continue
        new = entry_label(p.read_text(encoding="utf-8", errors="replace"), r["formula"], r["z"])
        if new != r["label"]:
            out.append((r["entry_id"], r["label"], new))
            if not dry_run:
                conn.execute("UPDATE entries SET label = ? WHERE entry_id = ?", (new, r["entry_id"]))
    conn.commit()
    return out


def reject(conn, eid: str, reason: str) -> None:
    """Mark an entry rejected by hand (e.g. atom sites missing elements of its formula): the
    screen and the plotter use only 'ok' entries. Its files and peaks stay, as for check-adp."""
    if conn.execute("SELECT 1 FROM entries WHERE entry_id = ?", (eid,)).fetchone() is None:
        raise SystemExit(f"{eid}: not in the library")
    conn.execute("UPDATE entries SET status = 'rejected', reason = ? WHERE entry_id = ?", (reason, eid))
    conn.commit()


def store_simulation(conn, lib, inst, row, st=None) -> str:
    """Read one entry's TOPAS output; mass and ADP checks; store its reflections (rows, or a
    blob in a compact library, with the organic range and cut there). st: get_settings(conn)."""
    st = st or get_settings(conn)
    stick = lib / "sticks" / f"{row['stem']}.txt"
    massf = lib / "batches" / f"{row['stem']}_mass.txt"
    if not stick.exists() or not massf.exists():
        conn.execute("UPDATE entries SET status='failed', reason=? WHERE entry_id=?",
                     ("TOPAS wrote no reflection or mass file", row["entry_id"]))
        return "failed"
    try:
        mass, vol = (float(x) for x in massf.read_text().split()[:2])
    except ValueError:
        mass, vol = float("nan"), float("nan")
    stick_text = stick.read_text()
    for p in (stick, massf):                  # read once: the database keeps what they hold
        p.unlink()
    ok, msg = mass_check(row, mass, vol)
    warns = json.loads(row["warnings"] or "[]")
    if msg:
        warns.append(msg)
    if ok and (why := adp_problem(lib, row)):
        ok, msg = False, why
    if not ok:
        conn.execute("UPDATE entries SET status='rejected', reason=?, cell_mass=?, warnings=? "
                     "WHERE entry_id=?", (msg, mass, json.dumps(warns), row["entry_id"]))
        drop_str(conn, lib, row)
        return "rejected"
    data, bad = [], 0
    for ln in stick_text.splitlines():
        t = ln.split()
        if len(t) >= 7:
            try:                                  # TOPAS writes NaN as e.g. '-nan(ind)'
                v = [float(x) for x in (t[0], t[1], t[2], t[3], t[4], t[6])]
            except ValueError:
                bad += 1
                continue
            if not all(math.isfinite(x) for x in v):
                bad += 1
                continue
            data.append([int(round(v[0])), int(round(v[1])), int(round(v[2])), int(round(v[3])), v[4], v[5]])
    if bad:                                       # e.g. one site with beq ~1e4, which the
        msg = (f"TOPAS gave {bad} reflections a non-finite intensity (NaN or inf): absurd "  # mean
               f"displacement parameters or a broken structure in the CIF")                  # beq misses
        conn.execute("UPDATE entries SET status='rejected', reason=?, cell_mass=?, warnings=? "
                     "WHERE entry_id=?", (msg, mass, json.dumps(warns), row["entry_id"]))
        drop_str(conn, lib, row)
        return "rejected"
    conn.execute("DELETE FROM peaks WHERE entry_id = ?", (row["entry_id"],))
    conn.execute("DELETE FROM merged_peaks WHERE entry_id = ?", (row["entry_id"],))
    conn.execute("DELETE FROM peak_blobs WHERE entry_id = ?", (row["entry_id"],))
    if not data:
        conn.execute("UPDATE entries SET status='failed', reason=? WHERE entry_id=?",
                     ("no reflections in the simulation range", row["entry_id"]))
        return "failed"
    data.sort(key=lambda r: -r[4])
    imax = max(r[5] for r in data)
    data = [r for r in data if r[5] >= 1e-6 * imax]
    groups = []                                   # |dd|/d < 1e-5 -> one row
    for h, k, l, m, d, inten in data:
        if groups and abs(groups[-1]["d"] - d) / d < 1e-5:
            g = groups[-1]
            g["hkl"].append(f"{h} {k} {l}")
            g["m"] += m
            g["i"] += inten
        else:
            groups.append(dict(d=d, hkl=[f"{h} {k} {l}"], m=m, i=inten))
    tth_max, cut = (st["organic_tth_max"], st["organic_cut_pct"]) if row["organic"] else (None, None)
    if st["compact"]:
        refl = np.zeros(len(groups), REFL_DT)
        refl["d"] = [g["d"] for g in groups]
        refl["i"] = [g["i"] for g in groups]
        hkl = np.array([[int(x) for x in g["hkl"][0].split()] for g in groups])
        refl["h"], refl["k"], refl["l"] = hkl.T
        refl["m"] = [g["m"] for g in groups]
        refl, merged = _cut_blob(refl, inst, cut)
        conn.execute("INSERT INTO peak_blobs VALUES (?,?,?,?,?)",
                     (row["entry_id"], len(refl), refl.tobytes(), merged.tobytes(), inst["hash"]))
    else:
        for n, g in enumerate(groups):
            conn.execute("INSERT INTO peaks (entry_id, idx, d, hkl, m, i_no_scale_pks) VALUES (?,?,?,?,?,?)",
                         (row["entry_id"], n, g["d"], ";".join(g["hkl"]), g["m"], g["i"]))
    conn.execute("UPDATE entries SET status='ok', reason=NULL, cell_mass=?, warnings=?, stick_path=NULL, "
                 "lines_tth_max=?, lines_cut=? WHERE entry_id=?",
                 (mass, json.dumps(warns), tth_max, cut, row["entry_id"]))
    drop_str(conn, lib, row)
    if not st["compact"]:
        refresh_intensities(conn, row["entry_id"], inst)
    return "ok"


def _cut_blob(refl, inst, cut_pct=None):
    """(refl, merged) for a blob: the merged peaks for inst, and with cut_pct only the
    reflections of merged peaks >= cut_pct % of the strongest merged peak (the merged peaks
    below it dropped too; those kept are as computed from the whole list)."""
    tth, rel, merged, grp = _merge(refl["d"].astype(float), refl["i"].astype(float), inst)
    mp = np.array([m[:3] for m in merged], float).reshape(-1, 3)
    if cut_pct and len(mp):
        big = mp[:, 2] >= cut_pct / 100 * mp[:, 2].max()
        refl = refl[(grp >= 0) & big[np.maximum(grp, 0)]]
        mp = mp[big]
    out = np.zeros(len(mp), MERGED_DT)
    if len(mp):
        out["tth"], out["d"], out["i"] = mp.T
    return refl, out


def drop_str(conn, lib, row):
    """Delete an entry's .str once simulated: only the simulation reads it (verify converts the
    CIF itself), and convert_pending can write it again from cif/. Failed entries keep theirs."""
    if row["str_path"]:
        (lib / row["str_path"]).unlink(missing_ok=True)
        conn.execute("UPDATE entries SET str_path = NULL WHERE entry_id = ?", (row["entry_id"],))


def clean(conn, lib: Path) -> dict:
    """Remove files the library no longer needs: every stick file (the peaks table holds them;
    export-sticks writes new ones), everything in batches/ (simulation scratch: .inp, .out, cell
    mass files, timing runs), and the .str of entries that are simulated (ok) or rejected. Keeps
    cif/, the database, and the .str of failed entries and of entries still to be simulated.
    Not while a process run is going."""
    import shutil
    n = dict(files=0, bytes=0)

    def rm(p: Path):
        n["files"] += 1
        n["bytes"] += p.stat().st_size
        p.unlink()

    for p in (lib / "sticks").glob("*"):
        if p.is_file():
            rm(p)
    for p in (lib / "batches").glob("*"):
        if p.is_dir():
            for q in p.rglob("*"):
                if q.is_file():
                    rm(q)
            shutil.rmtree(p, ignore_errors=True)
        else:
            rm(p)
    for r in conn.execute("SELECT entry_id, str_path FROM entries WHERE status IN ('ok', 'rejected') "
                          "AND str_path IS NOT NULL").fetchall():
        p = lib / r["str_path"]
        if p.exists():
            rm(p)
    conn.execute("UPDATE entries SET str_path = NULL WHERE status IN ('ok', 'rejected')")
    conn.execute("UPDATE entries SET stick_path = NULL")
    conn.commit()
    return n


def pack_cifs(conn, lib: Path, zip_name=sm.PC.CIF_ZIP) -> dict:
    """Move loose cif/*.cif into lib/zip_name (member name = file name), except the CIFs of
    entries still pending or converted (the build reads them). A file whose member is already in
    the zip (a copy cif_file extracted) is only removed; a changed one (--update) is added again,
    and the last member of a name is the one read. Appends; safe to re-run."""
    import warnings
    import zipfile
    busy = {Path(r[0]).name for r in conn.execute(
        "SELECT cif_path FROM entries WHERE status IN ('pending', 'converted') AND cif_path IS NOT NULL")}
    files = sorted((lib / "cif").glob("*.cif"))
    zpath = lib / zip_name
    sm.PC.close_zip(zpath)
    out = dict(added=0, removed=0, kept=0, bytes=0)
    with zipfile.ZipFile(zpath, "a", zipfile.ZIP_DEFLATED) as z:
        have = set(z.namelist())
        done = []
        for p in files:
            if p.name in busy:
                out["kept"] += 1
                continue
            if p.name not in have or z.read(p.name) != p.read_bytes():
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", UserWarning)      # duplicate name: meant
                    z.write(p, p.name)
                have.add(p.name)
                out["added"] += 1
            done.append(p)
    for p in done:                     # only after the zip is closed and complete
        out["bytes"] += p.stat().st_size
        p.unlink()
        out["removed"] += 1
    return out


def drop_high_pressure(conn, lib: Path, dry_run=False) -> list:
    """Delete entries recorded above HIGH_PRESSURE_KPA (their CIF, files, peaks), and move their
    COD ids into the high-pressure list of every stored search that holds them, so a later fetch
    that reuses the search does not download them again. Returns [(entry_id, pressure kPa)]."""
    rows = conn.execute("SELECT entry_id, source, pressure FROM entries WHERE pressure > ? ORDER BY pressure",
                        (HIGH_PRESSURE_KPA,)).fetchall()
    gone = [(r["entry_id"], r["pressure"]) for r in rows]
    if dry_run or not rows:
        return gone
    cod = {r["entry_id"][len("cod_"):] for r in rows if r["source"] == "cod"}
    for s in conn.execute("SELECT system, ids FROM searches").fetchall():
        ids, hp = stored_ids(s["ids"])
        moved = [i for i in ids if i in cod]
        if moved:
            conn.execute("UPDATE searches SET ids = ? WHERE system = ?",
                         (json.dumps({"ids": [i for i in ids if i not in cod], "high_pressure": hp + moved}),
                          s["system"]))
    for eid, _ in gone:
        delete_entry(conn, lib, eid)
    conn.commit()
    return gone


def relative_intensity(d, inten, inst):
    """(tth, rel): 2-theta at the instrument's Ka1 wavelength (NaN beyond 180 deg) and the
    LP-corrected relative intensity (0-100) of each reflection."""
    d, inten = np.asarray(d, float), np.asarray(inten, float)
    tth = sm.d_to_tth(d, inst["wavelength"])
    ok = np.isfinite(tth)
    corr = np.where(ok, inten * sm.lp_factor(np.where(ok, tth, 90.0), inst["mono_deg"], inst["slits"]), 0)
    rel = 100 * corr / corr.max() if corr.max() > 0 else corr
    return tth, rel


def _merge(d, inten, inst):
    """derived_peaks plus, per reflection (input order), the index of its merged peak (-1: none)."""
    tth, rel = relative_intensity(d, inten, inst)
    grp = np.full(len(tth), -1)
    sel = np.where(np.isfinite(tth) & (rel > 0))[0]
    order = sel[np.argsort(tth[sel])]
    t = tth[order]
    w = rel[order]
    if not len(t):
        return tth, rel, [], grp
    # a reflection joins the previous one's group when closer than merge_fraction x FWHM at it
    new_grp = np.ones(len(t), bool)
    new_grp[1:] = np.diff(t) >= inst["merge_fraction"] * sm.tchz_fwhm(t[1:], inst["tchz"])
    starts = np.flatnonzero(new_grp)
    sw = np.add.reduceat(w, starts)
    tg = np.add.reduceat(w * t, starts) / sw
    n = np.diff(np.append(starts, len(t)))
    merged = [(float(a), float(inst["wavelength"] / (2 * np.sin(np.radians(a / 2)))), float(b), int(c))
              for a, b, c in zip(tg, sw, n)]
    grp[order] = np.cumsum(new_grp) - 1
    return tth, rel, merged, grp


def derived_peaks(d, inten, inst):
    """The instrument-dependent peaks of one entry, from its raw peaks (d, i_no_scale_pks, in
    any order): 2-theta at the instrument's Ka1 wavelength (NaN beyond 180 deg), LP-corrected
    relative intensity (0-100), and merged peaks [(tth, d, intensity, n)] (reflections within
    merge_fraction x FWHM joined, intensity-weighted position, in 2-theta order)."""
    return _merge(d, inten, inst)[:3]


def refresh_intensities(conn, eid, inst):
    """Store derived_peaks for the library's instrument: peaks.tth, peaks.rel, merged_peaks; for
    a blob entry its merged peaks (from the reflections it kept; no further cut)."""
    b = conn.execute("SELECT refl FROM peak_blobs WHERE entry_id = ?", (eid,)).fetchone()
    if b is not None:
        refl = np.frombuffer(b[0], REFL_DT)
        _, merged = _cut_blob(refl, inst)
        conn.execute("UPDATE peak_blobs SET merged = ?, inst_hash = ? WHERE entry_id = ?",
                     (merged.tobytes(), inst["hash"], eid))
        return
    rows = conn.execute("SELECT rowid, d, i_no_scale_pks FROM peaks WHERE entry_id = ? ORDER BY d DESC",
                        (eid,)).fetchall()
    if not rows:
        return
    tth, rel, merged = derived_peaks([r["d"] for r in rows], [r["i_no_scale_pks"] for r in rows], inst)
    for r, t, x in zip(rows, tth, rel):
        conn.execute("UPDATE peaks SET tth = ?, rel = ? WHERE rowid = ?",
                     (None if not np.isfinite(t) else float(t), float(x), r["rowid"]))
    conn.execute("DELETE FROM merged_peaks WHERE entry_id = ?", (eid,))
    for g_no, (t, dd, i, n) in enumerate(merged):
        conn.execute("INSERT INTO merged_peaks VALUES (?,?,?,?,?,?,?)", (eid, g_no, t, dd, i, n, inst["hash"]))


def stored_hash(conn):
    """The hash of the instrument the library's peaks.rel and merged_peaks were computed for."""
    row = conn.execute("SELECT hash FROM instrument WHERE id = 1").fetchone()
    return row[0] if row else None


def _chunks(eids):
    """The ids in lists of at most SQL_CHUNK, for one query each."""
    eids = list(eids)
    return [eids[i:i + SQL_CHUNK] for i in range(0, len(eids), SQL_CHUNK)]


def _has_blobs(conn) -> bool:
    """True when the library has blob entries (read-only connections to older libraries may
    lack the peak_blobs table altogether)."""
    if not conn.execute("SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'peak_blobs'").fetchone():
        return False
    return conn.execute("SELECT 1 FROM peak_blobs LIMIT 1").fetchone() is not None


def _blobs(conn, eids, cols="refl"):
    """{entry_id: (col, ...)} from peak_blobs for those of eids stored as blobs."""
    out = {}
    if not _has_blobs(conn):
        return out
    cur = conn.cursor()
    cur.row_factory = None
    for ch in _chunks(eids):
        q = ",".join("?" * len(ch))
        for r in cur.execute(f"SELECT entry_id, {cols} FROM peak_blobs WHERE entry_id IN ({q})", ch):
            out[r[0]] = r[1:]
    return out


def _raw_peaks(conn, eids):
    """{entry_id: (d, i_no_scale_pks, rel) arrays, d descending}, entry_id order. rel is the
    stored value (library instrument) for row entries, None for blob entries."""
    eids = list(eids)
    if not eids:
        return {}
    out = {}
    for e, (b,) in _blobs(conn, eids).items():
        refl = np.frombuffer(b, REFL_DT)
        out[e] = (refl["d"].astype(float), refl["i"].astype(float), None)
    rest = [e for e in eids if e not in out]
    cur = conn.cursor()
    cur.row_factory = None                       # plain tuples: sqlite3.Row is slow for 10^6 rows
    for ch in _chunks(rest):
        q = ",".join("?" * len(ch))
        rows = cur.execute(f"SELECT entry_id, d, i_no_scale_pks, rel FROM peaks WHERE entry_id IN ({q}) "
                           "ORDER BY entry_id, d DESC", ch).fetchall()
        if not rows:
            continue
        ids = [r[0] for r in rows]
        vals = np.array([r[1:] for r in rows], dtype=float)
        i0 = 0
        for i in range(1, len(ids) + 1):
            if i == len(ids) or ids[i] != ids[i0]:
                out[ids[i0]] = vals[i0:i].T
                i0 = i
    return dict(sorted(out.items()))


def rel_for(conn, eids, inst):
    """{entry_id: (d, rel)}: every reflection (d descending) with its LP-corrected relative
    intensity for inst; stored values when the library was computed for inst, else computed
    from the raw peaks (the library is not changed)."""
    raw = _raw_peaks(conn, eids)
    same = stored_hash(conn) == inst["hash"]
    return {e: (v[0], v[2] if same and v[2] is not None else relative_intensity(v[0], v[1], inst)[1])
            for e, v in raw.items()}


def merged_for(conn, eids, inst):
    """{entry_id: (tth, d, intensity) arrays}: the merged peaks for inst, in 2-theta order; stored
    when computed for inst (merged_peaks rows: the library's instrument; blobs: their own
    inst_hash), else computed from the raw peaks (library unchanged)."""
    out = {}
    eids = list(eids)
    blobs = _blobs(conn, eids, "refl, merged, inst_hash")
    for e in eids:
        if e not in blobs:
            continue
        refl, merged, h = blobs[e]
        if h == inst["hash"]:
            mp = np.frombuffer(merged, MERGED_DT)
        else:
            r = np.frombuffer(refl, REFL_DT)
            mp = _cut_blob(r, inst)[1]
        if len(mp):
            out[e] = (mp["tth"].astype(float), mp["d"].astype(float), mp["i"].astype(float))
    rest = [e for e in eids if e not in blobs]
    if stored_hash(conn) == inst["hash"]:
        cur = conn.cursor()
        cur.row_factory = None
        for e in rest:
            v = cur.execute("SELECT tth, d, intensity FROM merged_peaks WHERE entry_id = ? ORDER BY tth",
                            (e,)).fetchall()
            if v:
                out[e] = tuple(np.array(v, dtype=float).T)
        return out
    for e, v in _raw_peaks(conn, rest).items():
        mp = derived_peaks(v[0], v[1], inst)[2]
        if mp:
            out[e] = tuple(np.array([m[k] for m in mp]) for k in range(3))
    return out


def entry_reflections(conn, eid):
    """One entry's stored reflections, d descending: dict(d, i, hkl, m, rel) with hkl the label
    strings ('h k l;h k l' for joined reflections in rows, the first only in blobs) and rel the
    stored relative intensity (None for blobs: compute it with relative_intensity); blobs also
    give l (each reflection's l, as hkl's first label). None if the entry has no reflections."""
    b = conn.execute("SELECT refl FROM peak_blobs WHERE entry_id = ?", (eid,)).fetchone() \
        if _has_blobs(conn) else None
    if b is not None:
        r = np.frombuffer(b[0], REFL_DT)
        return dict(d=r["d"].astype(float), i=r["i"].astype(float),
                    hkl=[f"{h} {k} {l}" for h, k, l in zip(r["h"], r["k"], r["l"])],
                    m=r["m"].astype(int), rel=None, l=r["l"].astype(float))
    rows = conn.execute("SELECT d, hkl, m, i_no_scale_pks, rel FROM peaks WHERE entry_id = ? ORDER BY rowid",
                        (eid,)).fetchall()
    if not rows:
        return None
    return dict(d=np.array([r[0] for r in rows], float), i=np.array([r[3] for r in rows], float),
                hkl=[r[1] for r in rows], m=np.array([r[2] for r in rows], int),
                rel=np.array([np.nan if r[4] is None else r[4] for r in rows], float))


def compact_library(conn, inst) -> int:
    """Move every row-stored entry's peaks into a blob (first hkl label kept; no range or cut
    applied) and set 'compact'. Returns the number moved; VACUUM afterwards to shrink the file."""
    ids = [r[0] for r in conn.execute("SELECT DISTINCT entry_id FROM peaks")]
    for k, eid in enumerate(ids, 1):
        rows = conn.execute("SELECT d, hkl, m, i_no_scale_pks FROM peaks WHERE entry_id = ? ORDER BY d DESC",
                            (eid,)).fetchall()
        refl = np.zeros(len(rows), REFL_DT)
        refl["d"] = [r[0] for r in rows]
        refl["i"] = [r[3] for r in rows]
        hkl = np.array([[int(float(x)) for x in r[1].split(";")[0].split()] for r in rows])
        refl["h"], refl["k"], refl["l"] = hkl.T
        refl["m"] = [r[2] for r in rows]
        _, merged = _cut_blob(refl, inst)
        conn.execute("INSERT OR REPLACE INTO peak_blobs VALUES (?,?,?,?,?)",
                     (eid, len(refl), refl.tobytes(), merged.tobytes(), inst["hash"]))
        conn.execute("DELETE FROM peaks WHERE entry_id = ?", (eid,))
        conn.execute("DELETE FROM merged_peaks WHERE entry_id = ?", (eid,))
        if k % 500 == 0:
            conn.commit()
    set_setting(conn, "compact", 1)
    conn.commit()
    return len(ids)


def process(conn, lib, inst, batch=100, echo=True, check_syntax=False):
    """Convert the pending CIFs and simulate what has not been simulated; returns simulate's counts."""
    n = convert_pending(conn, lib)
    if echo and n:
        print(f"Converted {n} pending CIF(s) with cif_to_str.py.")
    stats = simulate(conn, lib, inst, batch=batch, echo=echo, check_syntax=check_syntax)
    if echo:
        print(f"Simulation: {stats['ok']} ok, {stats['rejected']} rejected by the mass check, "
              f"{stats['failed']} failed ({stats['runs']} tc.exe runs).")
    return stats


# ==========================================================================
# COD
# ==========================================================================
def _get(url: str, retries=4, timeout=60) -> bytes:
    """Download a URL, trying again after a network error with a longer wait each time."""
    delay = 2.0
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            if attempt == retries - 1:
                raise
            print(f"  retry after error ({e}); waiting {delay:.0f} s", flush=True)
            time.sleep(delay)
            delay *= 2


def cod_query(elements: list[str]) -> list[dict]:
    """One COD CSV metadata query for exactly this set of elements.
    COD itself excludes duplicates, theoretical, retracted and error-flagged
    entries from these results."""
    q = "&".join(f"el{i + 1}={e}" for i, e in enumerate(sorted(elements)))
    n = len(elements)
    url = f"{COD_BASE}/result.php?{q}&strictmin={n}&strictmax={n}&format=csv"
    text = _get(url).decode("utf-8", errors="replace")
    body = "\n".join(ln for ln in text.splitlines() if not ln.startswith("#"))
    return list(csv.DictReader(io.StringIO(body)))


is_organic = sm.is_organic           # lives in smcommon (the names need it); kept here for callers


def cod_pressure(r: dict) -> float:
    """The larger of COD's cell and diffraction pressure (kPa) of a search-result row; 0 if neither."""
    vals = []
    for k in ("cellpressure", "diffrpressure"):
        try:
            vals.append(float(r.get(k) or 0))
        except ValueError:
            pass
    return max(vals or [0.0])


def search_age_days(date: str | None) -> float:
    """Days since a stored search (ISO date); infinite if unknown."""
    try:
        return (datetime.now() - datetime.fromisoformat(date)).total_seconds() / 86400
    except (TypeError, ValueError):
        return float("inf")


def stored_ids(text: str) -> tuple[list[str], list[str]]:
    """A stored search's COD ids: (ids, high-pressure ids). Older rows hold a plain list."""
    v = json.loads(text or "[]")
    return (v, []) if isinstance(v, list) else (v.get("ids", []), v.get("high_pressure", []))


def subsystems(allowed, require):
    """Every combination of the allowed elements that has all of require, as sorted lists."""
    allowed = sorted(set(allowed))
    for k in range(1, len(allowed) + 1):
        for s in itertools.combinations(allowed, k):
            if set(require) <= set(s):
                yield list(s)


def query_subsystem(conn, elements, args, counts):
    """Ask COD for one chemical subsystem and keep the answer in the searches table (not on a dry
    run). Returns ({usable id: revision}, {high-pressure id: revision}). Rows without coordinates or
    on hold are dropped; organics too unless --include-organics (counted)."""
    usable, hp = {}, {}
    today = datetime.now().strftime("%Y-%m-%d")
    for r in cod_query(elements):
        if "has coordinates" not in (r.get("flags") or "") or (r.get("onhold") and r["onhold"] > today):
            continue
        if not args.include_organics and is_organic(r.get("formula", "")):
            counts["organic"] += 1
            continue
        rev = int(r["svnrevision"]) if (r.get("svnrevision") or "").isdigit() else None
        if cod_pressure(r) > HIGH_PRESSURE_KPA:
            hp[r["file"]] = rev
        else:
            usable[r["file"]] = rev
    if not args.dry_run:
        conn.execute("INSERT OR REPLACE INTO searches VALUES (?,?,?)",
                     ("-".join(elements), datetime.now().isoformat(timespec="seconds"),
                      json.dumps({"ids": list(usable), "high_pressure": list(hp)})))
        conn.commit()
    return usable, hp


def cod_matches(conn, systems, args):
    """COD ids matching every subsystem: a search younger than SEARCH_MAX_AGE_DAYS is reused (unless
    --refresh), others are queried. Returns ({id: COD revision or None}, high-pressure ids, counts);
    high-pressure ids are in the dict only with --include-high-pressure."""
    found, high_p = {}, {}
    counts = dict(organic=0, reused=0, queried=0)
    for s in systems:
        row = conn.execute("SELECT date, ids FROM searches WHERE system = ?", ("-".join(s),)).fetchone()
        if row and not args.refresh and search_age_days(row["date"]) <= SEARCH_MAX_AGE_DAYS:
            ids, hp = stored_ids(row["ids"])           # searched recently: COD is not asked again
            usable, hp = dict.fromkeys(ids), dict.fromkeys(hp)
            counts["reused"] += 1
        else:
            usable, hp = query_subsystem(conn, s, args, counts)
            counts["queried"] += 1
            time.sleep(args.pause)
        for i, rev in usable.items():
            if found.get(i) is None:
                found[i] = rev
        for i, rev in hp.items():
            if high_p.get(i) is None:
                high_p[i] = rev
    if args.include_high_pressure:
        for i, rev in high_p.items():
            found.setdefault(i, rev)
    return found, set(high_p), counts


def local_cif(clib, eid):
    """The path of a compressed library's entry's CIF when it is on this computer (loose or in a zip), else None."""
    i = clib.index.get(eid)
    path = clib.cif_file(i) if i is not None else None
    return path if path and Path(path).is_file() else None


def screen_cifs(path):
    """{COD number: CIF path} of the entries on a screen's shortlist whose CIFs are on this computer already."""
    sc = json.loads(Path(path).read_text(encoding="utf-8"))
    clib = None
    if sc.get("library_kind") == "compressed" and Path(sc["library"]).exists():
        clib = sm.PC.CompressedLib.load(sm.PC.resolve(sc["library"])[0])
    out = {}
    for s in sc["shortlist"]:
        for e in (s["representative"], *s["alternatives"]):
            p = local_cif(clib, e["entry_id"]) if clib else e.get("cif_path")
            if e["entry_id"].startswith("cod_") and p and Path(p).is_file():
                out[e["entry_id"][4:]] = p
    return out


def download(conn, lib, todo, found, pause):
    """Download and ingest the COD CIFs in todo; a failed download is retried by the next fetch."""
    outcomes = {}
    for n, cid in enumerate(todo, 1):
        try:
            raw = _get(f"{COD_BASE}/{cid}.cif")
        except Exception as e:  # keep going; a later run resumes
            print(f"  {cid}: download failed ({e}); will retry on the next fetch")
            continue
        for oc, _ in ingest(conn, lib, raw, f"{cid}.cif", "cod", "cod", cod_revision=found.get(cid)):
            outcomes[oc] = outcomes.get(oc, 0) + 1
        if n % 25 == 0:
            print(f"  downloaded {n}/{len(todo)}", flush=True)
        time.sleep(pause)
    print("Downloaded: " + ", ".join(f"{v} {k}" for k, v in sorted(outcomes.items())))


def fetch(conn, lib, inst, args, base=None):
    """Find the COD entries for the chemistry, report what would be downloaded, download the new
    ones (asking above --confirm-above) and process them. base: the CompressedLib being added to
    (open_target): its entries, and those its master had but it leaves out, are not downloaded
    (a left-out one is when named with --cod-ids)."""
    local = {}
    if getattr(args, "screen", None):
        local = screen_cifs(args.screen)
        args.cod_ids = [*(args.cod_ids or []), *screen_cod_ids(args.screen)]
    allowed = set(args.elements or [])
    for p in args.precursors or []:
        allowed |= set(parse_formula(p))
    allowed -= set(args.exclude or [])
    if len(allowed) > 8:
        raise SystemExit("More than 8 elements: COD queries take at most 8. Split the chemistry.")
    systems = list(subsystems(allowed, args.require or [])) if allowed else []
    found, high_p, counts = cod_matches(conn, systems, args)
    if systems:
        n_q = counts["queried"]
        print(f"{n_q} subsystem{'s' if n_q != 1 else ''} queried, {counts['reused']} reused "
              f"(searched within {SEARCH_MAX_AGE_DAYS} days; --refresh to query again)")
    pinned = set(map(str, args.cod_ids or []))
    for cid in pinned:                    # asked for by id: fetched whatever its pressure
        found.setdefault(cid, None)
    cached = {r[0] for r in conn.execute("SELECT entry_id FROM entries WHERE source = 'cod'")}
    if base is not None:
        cached |= base.index.keys() | (set(base.left_out) - {f"cod_{i}" for i in pinned})
    todo = [i for i in found if f"cod_{i}" not in cached]
    here = [i for i in todo if i in local]                # CIFs on this computer already: not downloaded
    todo = [i for i in todo if i not in local]
    n_hp = 0 if args.include_high_pressure else len(high_p - pinned)
    skips = ([f"{counts['organic']} organic"] if counts["organic"] else []) + \
            ([f"{n_hp} high-pressure"] if n_hp else [])
    print(f"{'-'.join(sorted(allowed)) or 'pinned'}: {len(found)} COD matches"
          + (f" ({', '.join(skips)} skipped)" if skips else "")
          + f", {len(found) - len(todo) - len(here)} already in the library"
          + (" or left out of it" if base is not None and base.left_out else "")
          + (f", {len(here)} with their CIFs on this computer" if here else "") + f", {len(todo)} to download "
            f"(about {len(todo) * (args.pause + 0.6) / 60:.0f} min)"
          + ("; --include-high-pressure to keep the high-pressure ones" if n_hp else ""))
    if args.dry_run:
        return
    for i in here:
        ingest(conn, lib, Path(local[i]).read_bytes(), f"{i}.cif", "cod", "cod")
    if len(todo) > args.confirm_above and not args.yes:
        ans = ""
        if sys.stdin and sys.stdin.isatty():
            ans = input(f"Download {len(todo)} CIFs from COD? [y/N] ").strip().lower()
        if ans != "y":
            print(f"Not downloading: more than {args.confirm_above} new files. Re-run with --yes to go ahead.")
            if here:
                process(conn, lib, inst, batch=args.batch)
            return
    if todo:
        download(conn, lib, todo, found, args.pause)
    process(conn, lib, inst, batch=args.batch)


def screen_cod_ids(path):
    """The COD numbers on a screen's shortlist (scoring.py's JSON), representatives and alternatives.
    The entries from elsewhere (the user's own CIFs) are named: they cannot be fetched."""
    try:
        slots = json.loads(Path(path).read_text(encoding="utf-8"))["shortlist"]
        ids = [e["entry_id"] for s in slots for e in (s["representative"], *s["alternatives"])]
    except (OSError, ValueError, KeyError, TypeError) as e:
        raise SystemExit(f"Cannot read a shortlist from {path}: {e}")
    own = [i for i in ids if not i.startswith("cod_")]
    if own:
        print("Not COD entries, so not fetched (import their CIFs with import_cifs.py): " + ", ".join(own))
    return list(dict.fromkeys(i[4:] for i in ids if i.startswith("cod_")))


# ==========================================================================
# Stick files
# ==========================================================================
def export_sticks(conn, eid, out_dir: Path, wavelength=None, min_rel=1.0, inst=None) -> Path:
    """Create_hklm_d_Th2_Ip_file layout (h k l m d 2Th I, I = I_no_scale_pks),
    one row per stored reflection (first hkl label, summed M), with # headers."""
    e = conn.execute("SELECT * FROM entries WHERE entry_id = ?", (eid,)).fetchone()
    if e is None or e["status"] != "ok":
        raise SystemExit(f"{eid}: not a simulated library entry")
    inst_row = conn.execute("SELECT * FROM instrument WHERE id = 1").fetchone()
    lam = wavelength or inst_row["wavelength"]
    ref = entry_reflections(conn, eid)
    if ref is None:
        raise SystemExit(f"{eid}: no reflections stored")
    d, inten = ref["d"], ref["i"]
    tth = sm.d_to_tth(d, lam)
    ok = np.isfinite(tth)
    corr = np.where(ok, inten * sm.lp_factor(np.where(ok, tth, 90), inst_row["mono_deg"], inst_row["slits"]), 0)
    rel = 100 * corr / corr.max() if corr.max() > 0 else corr
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{e['stem']}.txt"
    lines = [f"# entry_id {eid}", f"# formula {e['formula']}", f"# wavelength {lam}",
             "# intensity I_no_scale_pks", f"# lp_form {inst_row['lp_form']}",
             f"# mono_deg {inst_row['mono_deg']}", f"# slits {inst_row['slits']}"]
    for lab, m, dd, ii, t, x in zip(ref["hkl"], ref["m"], d, inten, tth, rel):
        if not np.isfinite(t) or x < min_rel:
            continue
        h, k, l = lab.split(";")[0].split()
        lines.append(f"{h:>3} {k:>3} {l:>3} {int(m):>3} {dd:11.5f} {t:11.5f} {ii:11.5f}")
    path.write_text("\n".join(lines) + "\n")
    return path


# ==========================================================================
# Batch-size timing
# ==========================================================================
def timing(conn, lib, inst, n):
    """Time the simulation of n entries in one, ten and n .inp files; returns {entries per file: seconds}. The
    entries are stored again from the new results."""
    rows = conn.execute("SELECT * FROM entries WHERE status = 'ok' ORDER BY entry_id LIMIT ?", (n,)).fetchall()
    if len(rows) < n:
        raise SystemExit(f"Only {len(rows)} simulated entries; need {n} for the timing run.")
    tdir = lib / "batches" / "timing"
    tdir.mkdir(exist_ok=True)
    res = {}
    for size in (n, max(n // 10, 1), 1):
        t0 = time.perf_counter()
        for k in range(0, n, size):
            inp = write_batch(lib, inst, rows[k:k + size], f"t{size}_{k}")
            r = sm.run_tc(inp, timeout=60 + 6 * size)
            if not r.ok:
                raise SystemExit(f"timing run failed: {r.error} {r.tail()}")
        res[size] = time.perf_counter() - t0
        print(f"  {n // size:>4} .inp x {size:>4} phases: {res[size]:7.1f} s", flush=True)
    for r in rows:      # timing runs rewrote the stick files; re-store from them
        store_simulation(conn, lib, inst, r)
    conn.commit()
    return res


# ==========================================================================
# CLI
# ==========================================================================
def main(argv=None):
    """The command line (the module's docstring lists the commands)."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lib", help="the full library's folder, or its pxrd_library.sqlite; fetch and process "
                                  "also take a compressed library's file (default "
                    "$TOPAS_SEARCH_LIB, else ~/topasaid/pxrd_library)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fetch")
    f.add_argument("--elements", nargs="*", default=[])
    f.add_argument("--require", nargs="*", default=[])
    f.add_argument("--exclude", nargs="*", default=[])
    f.add_argument("--precursors", nargs="*", default=[])
    f.add_argument("--cod-ids", nargs="*", default=[])
    f.add_argument("--screen", metavar="SCREEN.json",
                   help="also the COD entries on this screen's shortlist, with their alternatives: after a screen "
                        "with a compressed library, to have them in a full one for verify.py")
    f.add_argument("--dry-run", action="store_true")
    f.add_argument("--yes", action="store_true")
    f.add_argument("--confirm-above", type=int, default=sm.threshold("CONFIRM_ABOVE"))
    f.add_argument("--pause", type=float, default=COD_PAUSE_S,
                   help="seconds between requests to COD (default COD_PAUSE_S from the Thresholds table)")
    f.add_argument("--refresh", action="store_true")
    f.add_argument("--include-organics", action="store_true")
    f.add_argument("--include-high-pressure", action="store_true",
                   help="also download entries recorded above HIGH_PRESSURE_KPA")
    f.add_argument("--batch", type=int, default=sm.threshold("BATCH"))
    p = sub.add_parser("process")
    p.add_argument("--batch", type=int, default=sm.threshold("BATCH"))
    p.add_argument("--check-syntax", action="store_true",
                   help="check_inp_syntax on every batch before tc.exe (slow on large batches)")
    l = sub.add_parser("list")
    l.add_argument("--status")
    l.add_argument("--elements", nargs="*")
    s = sub.add_parser("show")
    s.add_argument("entry_id")
    sub.add_parser("remove").add_argument("entry_ids", nargs="+")
    pf = sub.add_parser("prefer")
    pf.add_argument("entry_ids", nargs="*")
    pf.add_argument("--note")
    pf.add_argument("--off", action="store_true")
    pf.add_argument("--list", action="store_true")
    nt = sub.add_parser("note")
    nt.add_argument("entry_id")
    nt.add_argument("text", nargs="?")
    x = sub.add_parser("export-sticks")
    x.add_argument("entry_ids", nargs="+")
    x.add_argument("--out", required=True)
    x.add_argument("--min-rel", type=float, default=1.0)
    x.add_argument("--wavelength", type=float)
    sub.add_parser("instrument")
    sub.add_parser("clean")
    sub.add_parser("pack-cifs")
    sub.add_parser("drop-high-pressure").add_argument("--dry-run", action="store_true")
    sub.add_parser("check-adp").add_argument("--dry-run", action="store_true")
    sub.add_parser("rename-stems").add_argument("--dry-run", action="store_true")
    sub.add_parser("labels").add_argument("--dry-run", action="store_true")
    rj = sub.add_parser("reject")
    rj.add_argument("entry_ids", nargs="+")
    rj.add_argument("--reason", required=True)
    t = sub.add_parser("timing")
    t.add_argument("--n", type=int, default=100)
    se = sub.add_parser("settings")
    se.add_argument("--compact", choices=["on", "off"])
    se.add_argument("--organic-tth-max", help="deg 2-theta (library instrument), or 'none'")
    se.add_argument("--organic-cut", help="%% of the strongest merged peak, or 'none'")
    sub.add_parser("compact")
    args = ap.parse_args(argv)

    inst = sm.load_instrument()
    if args.cmd in ("fetch", "process"):       # these add entries, to a full or a compressed library
        conn, lib, base = open_target(args.lib, inst)
        if args.cmd == "fetch":
            fetch(conn, lib, inst, args, base)
        else:
            process(conn, lib, inst, batch=args.batch, check_syntax=args.check_syntax)
        if not getattr(args, "dry_run", False):
            finish_target(conn, lib, base, inst)
        conn.close()
        return
    lib = sm.lib_dir(args.lib, work=False)
    conn = open_db(lib, inst)
    lib = sm.lib_dir(args.lib)                 # a full library: its work folders
    if args.cmd == "remove":
        for eid in args.entry_ids:
            if conn.execute("SELECT 1 FROM entries WHERE entry_id = ?", (eid,)).fetchone() is None:
                print(f"{eid}: not in the library")
                continue
            delete_entry(conn, lib, eid)
            print(f"{eid}: removed")
        conn.commit()
    elif args.cmd == "list":
        q, par = "SELECT entry_id, status, formula, sg, name, reason FROM entries", []
        if args.status:
            q += " WHERE status = ?"
            par.append(args.status)
        for r in conn.execute(q + " ORDER BY entry_id", par):
            els = set(parse_formula(r["formula"] or ""))
            # No formula = chemistry unknown: matches no element filter.
            if args.elements and (not els or not els <= set(args.elements)):
                continue
            print(f"{r['entry_id']:<20} {r['status']:<10} {r['formula'] or '':<24} {r['sg'] or '':<14} "
                  f"{(r['name'] or '')[:30]:<30} {r['reason'] or ''}")
    elif args.cmd == "prefer":
        if args.list:
            for r in conn.execute("SELECT entry_id, formula, sg, preferred, note FROM entries "
                                  "WHERE preferred = 1 OR note IS NOT NULL ORDER BY preferred DESC, entry_id"):
                print(f"{r['entry_id']:<20} {'preferred' if r['preferred'] else '':<9} {r['formula'] or '':<20} "
                      f"{r['sg'] or '':<12} {r['note'] or ''}")
        if not args.entry_ids and not args.list:
            raise SystemExit("prefer: give ENTRY_ID ..., or --list")
        for eid in args.entry_ids:
            if conn.execute("SELECT 1 FROM entries WHERE entry_id = ?", (eid,)).fetchone() is None:
                raise SystemExit(f"{eid}: not in the library")
            conn.execute("UPDATE entries SET preferred = ? WHERE entry_id = ?", (0 if args.off else 1, eid))
            if args.note is not None:
                conn.execute("UPDATE entries SET note = ? WHERE entry_id = ?", (args.note or None, eid))
            print(f"{eid}: {'not preferred' if args.off else 'preferred'}"
                  + (f"; note: {args.note}" if args.note else ""))
        conn.commit()
    elif args.cmd == "note":
        if conn.execute("SELECT 1 FROM entries WHERE entry_id = ?", (args.entry_id,)).fetchone() is None:
            raise SystemExit(f"{args.entry_id}: not in the library")
        conn.execute("UPDATE entries SET note = ? WHERE entry_id = ?", (args.text or None, args.entry_id))
        conn.commit()
        print(f"{args.entry_id}: " + (f"note: {args.text}" if args.text else "note cleared"))
    elif args.cmd == "show":
        r = conn.execute("SELECT * FROM entries WHERE entry_id = ?", (args.entry_id,)).fetchone()
        if r is None:
            raise SystemExit(f"{args.entry_id}: not in the library")
        for k in r.keys():
            print(f"{k:16} {r[k]}")
    elif args.cmd == "export-sticks":
        for eid in args.entry_ids:
            print(export_sticks(conn, eid, Path(args.out), args.wavelength, args.min_rel))
    elif args.cmd == "instrument":
        for k, v in dict(conn.execute("SELECT * FROM instrument").fetchone()).items():
            print(f"{k:18} {v}")
    elif args.cmd == "clean":
        n = clean(conn, lib)
        print(f"Removed {n['files']} files ({n['bytes'] / 1e6:.1f} MB): stick files, batches/, and the .str "
              "of simulated and rejected entries. Kept cif/, the database and the .str of failed entries.")
    elif args.cmd == "pack-cifs":
        n = pack_cifs(conn, lib)
        print(f"cif.zip: {n['added']} CIFs added, {n['removed']} loose CIFs removed "
              f"({n['bytes'] / 1e6:.1f} MB freed); kept loose: {n['kept']} of entries not yet simulated.")
    elif args.cmd == "drop-high-pressure":
        gone = drop_high_pressure(conn, lib, args.dry_run)
        for eid, p in gone:
            print(f"  {eid}  {p / 1e6:g} GPa")
        print(f"{len(gone)} entries above {HIGH_PRESSURE_KPA:g} kPa "
              + ("would be deleted (--dry-run)" if args.dry_run else
                 "deleted; their COD ids are marked high-pressure in the stored searches"))
    elif args.cmd == "check-adp":
        bad = check_adp(conn, lib, args.dry_run)
        for eid, f, why in bad:
            print(f"  {eid:<16} {f or '':<20} {why.split(' (')[0]}")
        print(f"{len(bad)} entries with a mean beq above {ADP_MAX_BEQ:g} A^2 "
              + ("would be rejected (--dry-run)" if args.dry_run else "rejected (status 'rejected', reason kept)"))
    elif args.cmd == "rename-stems":
        plan, out = rename_stems(conn, lib, args.dry_run)
        changed = [p for p in plan if p["changed"]]
        notes = {}
        for p in plan:
            for n in filter(None, p["notes"].split("; ")):
                notes.setdefault(n.split(":")[0], []).append(p)
        for p in changed[:15]:
            print(f"  {p['old_stem']:<44} -> {p['new_stem']}")
        if len(changed) > 15:
            print(f"  ... {len(changed) - 15} more")
        for n, ps in notes.items():
            print(f"{n}: {len(ps)}  (e.g. " + ", ".join(p["new_stem"] for p in ps[:3]) + ")")
        print(f"{len(changed)} of {len(plan)} stems " + ("would change (--dry-run)" if args.dry_run else
              "changed, with their cif/ and .str files") + f"; every entry listed in {out}")
    elif args.cmd == "labels":
        ch = fill_labels(conn, lib, args.dry_run)
        for eid, old, new in ch[:20]:
            print(f"  {eid:<18} {new}")
        if len(ch) > 20:
            print(f"  ... {len(ch) - 20} more")
        print(f"{len(ch)} labels " + ("would be set (--dry-run)" if args.dry_run else "set"))
    elif args.cmd == "reject":
        for eid in args.entry_ids:
            reject(conn, eid, args.reason)
            print(f"{eid}: rejected ({args.reason})")
    elif args.cmd == "timing":
        timing(conn, lib, inst, args.n)
    elif args.cmd == "settings":
        num = lambda v: None if v.lower() == "none" else float(v)
        if args.compact:
            set_setting(conn, "compact", 1 if args.compact == "on" else None)
        if args.organic_tth_max:
            set_setting(conn, "organic_tth_max", num(args.organic_tth_max))
        if args.organic_cut:
            set_setting(conn, "organic_cut_pct", num(args.organic_cut))
        for k, v in get_settings(conn).items():
            print(f"{k:16} {v}")
        n_org = conn.execute("SELECT COUNT(*) FROM entries WHERE organic = 1").fetchone()[0]
        n_blob = conn.execute("SELECT COUNT(*) FROM peak_blobs").fetchone()[0]
        print(f"organic entries  {n_org}\nblob entries     {n_blob}")
    elif args.cmd == "compact":
        n = compact_library(conn, inst)
        print(f"{n} entries moved to blobs; compact on. Running VACUUM ...", flush=True)
        conn.execute("VACUUM")
        print("done.")


if __name__ == "__main__":
    main()
