"""PXRD library entries and peak lists for topasaid_plotter.py.

The library is topas-search-match's pxrd_library.sqlite (read-only here), or a compressed
library made from it (pxrd_library_compressed.sqlite, read by pxrd_compressed.py): a library
"folder" may also be the path of either .sqlite file; a folder holding both means the master
(pxrd_compressed.resolve). Its usable entries
are searched (search_library) and loaded as LibPhase (a reflection list placed on a pattern's
x axis with LP at its wavelength). Stick files (Create_hklm_d_Th2_Ip_file layout) load as
LibPhase too, and peak lists (peak_search.py's <stem>_peaks.txt, or 2θ / 2θ I / d I columns)
as PeakPhase. find_peaks_file runs peak_search.py on a pattern. The entries list of the app
is st['lib_ids'] (one entry id or file path per line): lib_specs, lib_current, lib_shown.
"""
import copy
import functools
import math
import os
import re
import threading

import numpy as np

from read_riet import fnum
import pxrd_compressed as PC

STICK_EXTS = (".txt", ".dat", ".hkl", ".tic")
ELEMENTS = set("""H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn
Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd
Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf
Es Fm D""".split())


# --------------------------------------------------------------------------
# Library sticks (topas-search-match library entries, or stick files)
# --------------------------------------------------------------------------
LIB_ENV = "TOPAS_SEARCH_LIB"
LIB_DB = "pxrd_library.sqlite"
DEFAULT_LIB_DIR = os.path.join(os.path.expanduser("~"), "topasaid", "pxrd_library")   # as smcommon.DEFAULT_LIB
NO_LP = dict(form="LP_Factor", mono_deg=0.0, slits="fixed")
LIB_MIN_FRAC = 0.05     # a library entry's strongest stick is at least this fraction of the strongest
                        # observed peak (above background), so an entry that does not match still shows


def lp_factor(tth, form="LP_Factor", mono_deg=0.0, slits="fixed"):
    """TOPAS LP_Factor(2θm): (1 + cos²2θm cos²2θ) / (sin²θ cosθ); × sin θ for variable
    slits. form "none" gives 1. NaN where 2θ is NaN."""
    tth = np.asarray(tth, dtype=float)
    if str(form or "").lower() == "none":
        return np.where(np.isfinite(tth), 1.0, np.nan)
    th = np.radians(tth / 2)
    c2m = math.cos(math.radians(float(mono_deg or 0.0))) ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        lp = (1 + c2m * np.cos(2 * th) ** 2) / (np.sin(th) ** 2 * np.cos(th))
        if slits == "variable":
            lp = lp * np.sin(th)
    return lp


def compact_formula(f):
    """'Ca1 Cu1 O10 Si4' -> 'CaCuO10Si4'."""
    return "".join(re.sub(r"(?<=[A-Za-z])1$", "", t) for t in (f or "").split())


USER_DEFAULTS = os.path.join(os.path.expanduser("~"), ".topas_rplot_defaults.json")
LIB_DEFAULT_KEY = "lib_dir_default"     # in USER_DEFAULTS; not a DEFAULTS key, so no .inp's settings override it


def default_lib_dir():
    """The library saved by Set as default (USER_DEFAULTS): its file (full or compressed) or folder, or ''."""
    import json
    try:
        with open(USER_DEFAULTS, encoding="utf-8") as fh:
            return (json.load(fh).get(LIB_DEFAULT_KEY) or "").strip()
    except (OSError, ValueError, AttributeError):
        return ""


def set_default_lib_dir(folder):
    """Save folder (a library file, full or compressed, or its folder) as the default library in
    USER_DEFAULTS, keeping its other keys."""
    import json
    try:
        with open(USER_DEFAULTS, encoding="utf-8") as fh:
            d = json.load(fh)
    except (OSError, ValueError):
        d = {}
    if not isinstance(d, dict):
        d = {}
    d[LIB_DEFAULT_KEY] = folder
    write_json(USER_DEFAULTS, d)


LAST_FOLDER = os.path.join(os.path.expanduser("~"), ".topas_rplot_last_folder.json")    # not in USER_DEFAULTS: written unasked


def last_folder():
    """The folder last picked in an open dialog, in any session, if it is still there; or None."""
    import json
    try:
        with open(LAST_FOLDER, encoding="utf-8") as fh:
            d = json.load(fh)["folder"]
        return d if os.path.isdir(d) else None
    except (OSError, ValueError, KeyError, TypeError):
        return None


def save_last_folder(folder):
    """Keep folder for the next session's open dialogs (a home folder that cannot be written: not kept)."""
    try:
        write_json(LAST_FOLDER, {"folder": folder})
    except OSError:
        pass


def write_json(path, obj):
    """Write obj to path as JSON by way of a temporary file beside it, so that a crash or a full disk
    part-way leaves the old file whole."""
    import json
    tmp = f"{path}.{os.getpid()}.tmp"
    try:
        with open(tmp, "w", encoding="utf-8") as fh:
            json.dump(obj, fh, indent=1)
        os.replace(tmp, path)
    except BaseException:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise


def lib_dir_of(st):
    """The library (a file, full or compressed, or a folder; resolve reads it): the setting, else
    the saved default (Set as default), else $TOPAS_SEARCH_LIB, else DEFAULT_LIB_DIR."""
    return ((st.get("lib_dir") or "").strip() or default_lib_dir() or os.environ.get(LIB_ENV, "").strip()
            or DEFAULT_LIB_DIR)


def lib_specs(st):
    """The entries list (st['lib_ids']) as a list of library ids and file paths: one per line; ids can
    also be separated by commas. A line that is a path is kept whole: its folders may have commas."""
    out = []
    for line in (st.get("lib_ids") or "").split("\n"):
        whole = "," not in line or "/" in line or "\\" in line or os.path.isfile(line.strip())
        out += [line] if whole else line.split(",")
    return [s.strip() for s in out if s.strip()]


def is_tick_file(spec):
    """Whether an entries-list line is a file (stick file or peak list), not a library id."""
    return os.path.isfile(spec) or spec.lower().endswith(STICK_EXTS)


def lib_pos_of(st):
    """lib_pos as an int: blank = 1; 0 or below = no highlighted entry."""
    v = fnum(st.get("lib_pos"))
    return 1 if v is None else int(v)


def lib_current(st):
    """The current library entry (number lib_pos, 1-based, wrapping), or None if the list is empty
    or lib_pos is 0 (no highlighted entry: only ticked entries are drawn)."""
    specs, pos = lib_specs(st), lib_pos_of(st)
    return specs[(pos - 1) % len(specs)] if specs and pos >= 1 else None


def lib_shown(libs, st):
    """The library phases drawn: the ticked entries (lib_on) and the current one."""
    on, cur = set(st.get("lib_on") or []), lib_current(st)
    return [lp for lp in libs if lp.spec in on or lp.spec == cur]


# topas-search-match's compact storage (library.py REFL_DT): one peak_blobs row per entry,
# a record per reflection: d, I float32; h, k, l, m int16 (first hkl label only).
_REFL_DT = np.dtype([("d", "<f4"), ("i", "<f4"), ("h", "<i2"), ("k", "<i2"), ("l", "<i2"), ("m", "<i2")])


def _blob_rows(con, eid):
    """An entry's reflections from peak_blobs as peaks-table rows (dicts with d, hkl, m,
    i_no_scale_pks); None when the library has no blob for it (or no peak_blobs table)."""
    if not con.execute("SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'peak_blobs'").fetchone():
        return None
    b = con.execute("SELECT refl FROM peak_blobs WHERE entry_id = ?", (eid,)).fetchone()
    if b is None:
        return None
    r = np.frombuffer(b[0], _REFL_DT)
    return [dict(d=float(x["d"]), hkl=f"{x['h']} {x['k']} {x['l']}", m=int(x["m"]), i_no_scale_pks=float(x["i"]))
            for x in r]


def _one_at_a_time(f):
    """The library caches are filled by the warm-up's thread and by a search: the second waits."""
    @functools.wraps(f)
    def run(*a):
        with _LIB_LOCK:
            return f(*a)
    return run


_LIB_LOCK = threading.RLock()


def lib_file(lib_dir):
    """(database file, 'master' or 'compressed') of a library folder or file, or (None, None)."""
    try:
        return PC.resolve(lib_dir)
    except ValueError:
        return None, None


@_one_at_a_time
def compressed(lib_dir):
    """The loaded CompressedLib when lib_dir is a compressed library, else None."""
    db, kind = lib_file(lib_dir)
    return PC.CompressedLib.load(db) if kind == "compressed" else None


def _db_key(lib_dir):
    """Cache key of a library: its database file and modification time."""
    db = lib_file(lib_dir)[0] or os.path.join(lib_dir or "", LIB_DB)
    return db, (os.path.getmtime(db) if os.path.exists(db) else None)


def _open_db(lib_dir):
    """The full library, opened read-only (sqlite3, rows by name); ValueError if there is none."""
    import pathlib
    import sqlite3
    db, kind = lib_file(lib_dir)
    if not lib_dir or db is None:
        raise ValueError(f"no {LIB_DB} in {lib_dir or '(no library folder: --lib-dir or $' + LIB_ENV + ')'}")
    if kind != "master":
        raise ValueError(f"{db} is a compressed library (no SQL tables of entries)")
    con = sqlite3.connect(pathlib.Path(db).resolve().as_uri() + "?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    return con


def lib_wavelength(lib_dir):
    """The library's simulation wavelength, or None. A compressed library: its meta row only (a
    pattern opened at start must not wait 1-2 s for the whole library to load)."""
    db, kind = lib_file(lib_dir)
    if kind == "compressed":
        import json
        import pathlib
        import sqlite3
        try:
            con = sqlite3.connect(pathlib.Path(db).resolve().as_uri() + "?mode=ro", uri=True)
            try:
                r = con.execute("SELECT value FROM meta WHERE key = 'wavelength'").fetchone()
            finally:
                con.close()
            return float(json.loads(r[0]) or 0) or None if r else None
        except Exception:                   # noqa: BLE001 - as the full load would: no wavelength
            return None
    try:
        con = _open_db(lib_dir)
    except Exception:                       # noqa: BLE001 - no library is fine here
        return None
    try:
        r = con.execute("SELECT wavelength FROM instrument WHERE id = 1").fetchone()
        return float(r[0]) if r and r[0] else None
    finally:
        con.close()


_CATALOG = {}
AMBIENT_KPA = 200.0             # pressures above this are shown with the entry
AMBIENT_K = (250.0, 350.0)      # temperatures outside this are shown with the entry


def conditions_text(temperature=None, pressure=None):
    """' (3.31 GPa)', ' (10 K)', ' (900 K, 2 GPa)' for a non-ambient entry, else ''
    (pressure in kPa as COD gives it, temperature in K)."""
    out = []
    t, p = fnum(temperature), fnum(pressure)
    if t is not None and not AMBIENT_K[0] <= t <= AMBIENT_K[1]:
        out.append(f"{t:g} K")
    if p is not None and p > AMBIENT_KPA:
        out.append(f"{p / 1e6:.3g} GPa" if p >= 1e5 else f"{p / 1e3:.3g} MPa")
    return f" ({', '.join(out)})" if out else ""


def _label_col(con):
    """'label' if the library has topas-search-match's display labels (added 17 Dec 2026), else
    NULL, so older libraries still open."""
    cols = {r[1] for r in con.execute("PRAGMA table_info(entries)")}
    return "label" if "label" in cols else "NULL"


@_one_at_a_time
def lib_catalog(lib_dir):
    """[(entry_id, formula, sg, name, temperature, pressure, label, stem)] of the usable library
    entries, cached per database version. label is None in a library without labels."""
    key = _db_key(lib_dir)
    db = key[0]
    if key not in _CATALOG:
        for k in [k for k in _CATALOG if k[0] == db]:     # older versions of this database
            del _CATALOG[k]
        c = compressed(lib_dir)
        if c is not None:
            T, P, sg = c.T.tolist(), c.P.tolist(), c.sg_list
            _CATALOG[key] = [(c.ids[i], c.formula[i], sg[c.sg_idx[i]], None, None if T[i] != T[i] else T[i],
                              None if P[i] != P[i] else P[i], c.label(i), c.stem(i)) for i in range(c.n)]
            return _CATALOG[key]
        con = _open_db(lib_dir)
        try:
            _CATALOG[key] = [tuple(r) for r in con.execute(
                f"SELECT entry_id, formula, sg, name, temperature, pressure, {_label_col(con)}, stem "
                "FROM entries WHERE status = 'ok' ORDER BY entry_id")]
        finally:
            con.close()
    return _CATALOG[key]


_ORGANIC = {}


@_one_at_a_time
def organic_ids(lib_dir):
    """Entry ids of the library's organic entries (C and H, or D, in the formula), cached per
    database version: topas-search-match's 'organic' column where the library has it, else from
    the formulas (the same test, has_c_and_h in its library.py)."""
    key = _db_key(lib_dir)
    db = key[0]
    if key not in _ORGANIC:
        for k in [k for k in _ORGANIC if k[0] == db]:
            del _ORGANIC[k]
        c = compressed(lib_dir)
        if c is not None:
            org = c.organic()
            _ORGANIC[key] = {e for e, o in zip(c.ids, org) if o}
            return _ORGANIC[key]
        con = _open_db(lib_dir)
        try:
            cols = {r[1] for r in con.execute("PRAGMA table_info(entries)")}
            if "organic" in cols:
                ids = {r[0] for r in con.execute("SELECT entry_id FROM entries WHERE organic = 1")}
            else:
                ids = set()
                for eid, f in con.execute("SELECT entry_id, formula FROM entries WHERE status = 'ok'"):
                    els = set(re.findall(r"[A-Z][a-z]?", f or ""))
                    if "C" in els and ("H" in els or "D" in els):
                        ids.add(eid)
        finally:
            con.close()
        _ORGANIC[key] = ids
    return _ORGANIC[key]


@functools.lru_cache(maxsize=None)
def _composition(f):
    """'ZnO', 'O1 Zn1', 'Al2O3' -> normalised {element: fraction}, or None if f is not a formula.
    Cached (search_library parses every library formula per search): do not change the dict."""
    parts = re.findall(r"([A-Z][a-z]?)(\d+\.?\d*|\.\d+|)", f.replace(" ", ""))
    if not parts or "".join(e + n for e, n in parts) != f.replace(" ", "") or \
            any(e not in ELEMENTS for e, _ in parts):
        return None
    c = {}
    for e, n in parts:
        c[e] = c.get(e, 0.0) + (float(n) if n else 1.0)
    tot = sum(c.values())
    return {e: v / tot for e, v in c.items()} if tot > 0 else None          # ('Al0')


# --------------------------------------------------------------------------
# Chemistry queries (the search box; topas-search-match's scoring.py --chemistry)
# --------------------------------------------------------------------------
_LN = "La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu"
ELEMENT_GROUPS = {          # [name] in a query, any case
    "TM": "Sc Ti V Cr Mn Fe Co Ni Cu Zn Y Zr Nb Mo Tc Ru Rh Pd Ag Cd Hf Ta W Re Os Ir Pt Au Hg",
    "LN": _LN,
    "RE": "Sc Y " + _LN,
    "AN": "Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr",
    "AM": "Li Na K Rb Cs Fr",
    "AE": "Be Mg Ca Sr Ba Ra",
    "HAL": "F Cl Br I At",
    "CH": "O S Se Te Po",
    "PGM": "Ru Rh Pd Os Ir Pt",
}
GROUP_NAMES = {"TM": "transition metals", "LN": "lanthanides", "RE": "rare earths (Sc, Y, lanthanides)",
               "AN": "actinides", "AM": "alkali metals", "AE": "alkaline earths", "HAL": "halogens",
               "CH": "chalcogens", "PGM": "platinum-group metals"}
CHEMISTRY_HELP = (
    "Search by id, formula, name or chemistry.\n"
    "The top 200 are listed but more are stored in memory for the search.\n"
    "Ca F: contains Ca and F, others allowed (CaF2, Ca5(PO4)3F)\n"
    "Ca-F-O: made only of Ca, F, O (Ca, CaF2, CaO)\n"
    "Ca+F: Ca and F (CaF2 or CaF)\n"
    "CaF2: that specific composition\n"
    "Parts separated by spaces must all hold:\n"
    "!Pb or not Pb: no Pb\n"
    "n<=3 (or nelements<=3; also <, =, >=, >): number of elements\n"
    "[TM] [Ln] [RE] [An] [AM] [AE] [Hal] [Ch] [PGM]: an element group (transition metals, lanthanides, rare earths,"
    " actinides, alkali, alkaline earth, halogens, chalcogens, platinum group)\n"
    "Ba-Ti-*: Ba, Ti and at most one other element (each * one more)\n"
    "Examples: Ba-[TM]-O n<=3 !Co    [Ln] O !C    Zn O n<=2\n"
    "Wildcards * and ? in text: icsd_1*, *fluorite*, La?O3; * alone lists everything.\n"
    "Several searches: separate them with ; e.g. Al-O; Zn+O; CaF2")
_COUNT_RE = re.compile(r"^(?:n|nelements)(<=|>=|=|<|>)(\d+)$", re.I)
_COUNT_OPS = {"<=": np.less_equal, ">=": np.greater_equal, "=": np.equal, "<": np.less, ">": np.greater}


def _chem_unit(tok):
    """An element symbol or [group] as a frozenset of symbols, else None."""
    if tok in ELEMENTS or tok in PC.EL_INDEX:
        return frozenset([tok])
    m = re.fullmatch(r"\[(\w+)\]", tok)
    if m and m.group(1).upper() in ELEMENT_GROUPS:
        return frozenset(ELEMENT_GROUPS[m.group(1).upper()].split())
    return None


def parse_chemistry(q):
    """One search (no ';') as a list of clauses that must all hold, or None when q is not a
    chemistry query (then it is a text or wildcard search). Clauses:
      ('has', S)              contains an element of S (S one element, or a group)
      ('not', S)              contains none of S
      ('count', op, k)        number of distinct elements op k
      ('system', [S..], n)    every element in the union of the S, but at most n (the number
                              of '*') others
      ('exact', [S..], n)     as system, exactly n others, and an element of every S present
      ('formula', comp)       the same composition (fractions within 0.01)"""
    s = (q or "").strip()
    s = re.sub(r"(?i)\b(n|nelements)\s*(<=|>=|=|<|>)\s*(\d+)", r"\1\2\3", s)
    s = re.sub(r"(?i)(^|\s)not\s+", r"\1!", s)
    s = re.sub(r"\s*([-+])\s*", r"\1", s)
    toks = s.split()
    if not toks:
        return None
    out = []
    for t in toks:
        m = _COUNT_RE.match(t)
        if m:
            out.append(("count", m.group(1), int(m.group(2))))
            continue
        if t.startswith("!"):
            u = _chem_unit(t[1:])
            if u is None:
                return None
            out.append(("not", u))
            continue
        kind = "system" if "-" in t else "exact" if "+" in t else None
        if kind:
            parts = t.split("-" if kind == "system" else "+")
            units = [_chem_unit(p) for p in parts if p != "*"]
            if len(parts) < 2 or not units or any(u is None for u in units):
                return None
            out.append((kind, units, sum(p == "*" for p in parts)))
            continue
        u = _chem_unit(t)
        if u is not None:
            out.append(("has", u))
            continue
        comp = _composition(t)
        if comp is None:
            return None
        out.append(("formula", comp))
    return out


def _popcount(v):
    """The number of set bits of each uint64."""
    if hasattr(np, "bitwise_count"):
        return np.bitwise_count(v).astype(np.int64)
    v, out = v.copy(), np.zeros(len(v), np.int64)
    while v.any():
        out += (v & np.uint64(1)).astype(np.int64)
        v >>= np.uint64(1)
    return out


def chemistry_mask(clauses, emask, max_elements=None):
    """Boolean array: the entries (rows of emask, (N, 2) uint64 element bit masks) that every
    clause holds for (and with at most max_elements elements, when given). Entries with no
    elements (no formula) never match. 'formula' checks the elements only: the caller compares
    the fractions."""
    e0, e1 = emask[:, 0], emask[:, 1]
    ok = (e0 | e1) != 0
    nel = None

    def count():
        nonlocal nel
        if nel is None:
            nel = _popcount(e0) + _popcount(e1)
        return nel
    if max_elements is not None:
        ok &= count() <= int(max_elements)
    for c in clauses:
        kind = c[0]
        if kind in ("has", "not"):
            m = PC.element_mask(c[1])
            hit = ((e0 & m[0]) | (e1 & m[1])) != 0
            ok &= hit if kind == "has" else ~hit
        elif kind == "count":
            ok &= _COUNT_OPS[c[1]](count(), c[2])
        elif kind in ("system", "exact"):
            units, stars = c[1], c[2]
            a = PC.element_mask(frozenset().union(*units))
            others = _popcount(e0 & ~a[0]) + _popcount(e1 & ~a[1])
            if kind == "system":
                ok &= others <= stars
            else:
                ok &= others == stars
                for u in units:
                    m = PC.element_mask(u)
                    ok &= ((e0 & m[0]) | (e1 & m[1])) != 0
        elif kind == "formula":
            m = PC.element_mask(c[1])
            ok &= (e0 == m[0]) & (e1 == m[1])
    return ok


def chemistry_matches(clauses, elements, max_elements=None, comp=None):
    """chemistry_mask for one entry given as its set of element symbols (and its composition,
    for 'formula' clauses: {element: fraction}, as _composition)."""
    em = PC.element_mask(elements)[None, :]
    if not chemistry_mask(clauses, em, max_elements)[0]:
        return False
    return all(_same_composition(c[1], comp or {}) for c in clauses if c[0] == "formula")


def _same_composition(a, b):
    """Whether two compositions have the same elements, each fraction within 0.01."""
    return set(a) == set(b) and all(abs(a[e] - b[e]) < 0.01 for e in a)


_MASKS = {}


@_one_at_a_time
def _element_masks(lib_dir):
    """(N, 2) uint64 element masks of lib_catalog's rows, cached per database version: the
    compressed library's own, else from each formula (_composition; none when it is not one)."""
    key = _db_key(lib_dir)
    if key not in _MASKS:
        for k in [k for k in _MASKS if k[0] == key[0]]:
            del _MASKS[k]
        c = compressed(lib_dir)
        if c is not None:
            _MASKS[key] = c.emask
        else:
            cache, cat = {}, lib_catalog(lib_dir)
            em = np.zeros((len(cat), 2), np.uint64)
            for i, row in enumerate(cat):
                comp = _composition(row[1] or "")
                if comp:
                    ks = frozenset(comp)
                    if ks not in cache:
                        cache[ks] = PC.element_mask(ks)
                    em[i] = cache[ks]
            _MASKS[key] = em
    return _MASKS[key]


def _wild_fields(eid, formula, sg, name, label, stem):
    """The texts a wildcard pattern is matched against, lower case: id, formula (compacted), the
    stem's formula ('BaTiO3'; '0p5' read as '0.5'), space group, name, label, and all of them
    joined (so '*fluorite*' finds the word anywhere)."""
    sf = stem[len(eid) + 1:] if stem and stem.startswith(eid + "_") else ""
    sf = re.sub(r"(?<=\d)p(?=\d)", ".", sf)
    fields = [eid, compact_formula(formula), sf, sg or "", name or "", label or ""]
    return [f.lower() for f in fields + [" ".join(fields)] if f]


def search_library(lib_dir, query, limit=50, max_elements=None):
    """[(entry id, label)] of the library entries matching query, at most limit (None: all).
    A chemistry query (parse_chemistry; CHEMISTRY_HELP) is parts separated by spaces that must
    all hold:
      'Ca'     contains Ca ('Ca F': Ca and F, others allowed: CaF2, Ca5(PO4)3F);
      'Ca-F'   a chemical system: made only of these elements, any of them (Ca, F, CaF2, CaF3);
      'Ca+F'   exactly these elements, all of them (CaF2, CaF3; not Ca or F alone, nor Ca5(PO4)3F);
      'CaF2'   a formula: the same composition;
      '!Pb', 'not Pb'   no Pb;   'n<=3', 'nelements<=3' (<, =, >=, >)   number of elements;
      '[TM]' etc. (ELEMENT_GROUPS) wherever an element may stand: any element of the group;
      '*' in a system or exact set ('Ba-Ti-*'): one other element each.
    Otherwise:
      '*', '?' a wildcard pattern (any characters, one character), ignoring case, matched against
               the whole id, formula, space group, name or label: 'icsd_1*', '*fluorite*',
               'La?O3' (La2O3, LaVO3); '*' alone lists every entry;
      else     text in the id, formula, space group, name or label.
    max_elements (the plotter's n box): only entries with at most that many elements, for every
    kind of search. Several searches separated by ';' ('Al-O; Zn-O; CaF2'): their matches in
    turn, each once."""
    parts = [s for s in (query or "").split(";") if s.strip()]
    if len(parts) > 1:
        out, seen = [], set()
        for part in parts:
            for eid, lab in search_library(lib_dir, part, limit, max_elements):
                if eid not in seen and (limit is None or len(out) < limit):
                    seen.add(eid)
                    out.append((eid, lab))
        return out
    q = (query or "").strip()
    if not q:
        return []
    nmax = None if max_elements in (None, "") else int(max_elements)
    clauses = parse_chemistry(q)
    if clauses is not None or (nmax is not None and q == "*"):
        cat = lib_catalog(lib_dir)
        ok = chemistry_mask(clauses or [], _element_masks(lib_dir), nmax)
        forms = [c[1] for c in clauses or [] if c[0] == "formula"]
        out = []
        for i in np.flatnonzero(ok):
            eid, formula, sg, name, temp, press, label, _stem = cat[i]
            if forms:
                ec = _composition(formula or "") or {}
                if not all(_same_composition(f, ec) for f in forms):
                    continue
            out.append((eid, _hit_label(eid, formula, sg, name, label, temp, press)))
            if limit is not None and len(out) >= limit:
                break
        return out
    if nmax is not None:                # a text or wildcard search, limited by the n box
        em = _element_masks(lib_dir)
        allowed = {r[0] for r, k in zip(lib_catalog(lib_dir), chemistry_mask([], em, nmax)) if k}
        return [h for h in search_library(lib_dir, q, None) if h[0] in allowed][:limit]
    if q == "*":                     # every entry matches (its id does): no need to test each one
        cat = lib_catalog(lib_dir)
        return [(eid, _hit_label(eid, formula, sg, name, label, temp, press))
                for eid, formula, sg, name, temp, press, label, _stem in (cat if limit is None else cat[:limit])]
    if "*" in q or "?" in q:
        import fnmatch
        pat = q.lower()
        out = []
        for eid, formula, sg, name, temp, press, label, stem in lib_catalog(lib_dir):
            if any(fnmatch.fnmatchcase(f, pat) for f in _wild_fields(eid, formula, sg, name, label, stem)):
                out.append((eid, _hit_label(eid, formula, sg, name, label, temp, press)))
                if limit is not None and len(out) >= limit:
                    break
        return out
    out = []
    for eid, formula, sg, name, temp, press, label, _stem in lib_catalog(lib_dir):
        if q.lower() in f"{eid} {compact_formula(formula)} {sg or ''} {name or ''} {label or ''}".lower():
            out.append((eid, _hit_label(eid, formula, sg, name, label, temp, press)))
            if limit is not None and len(out) >= limit:
                break
    return out


def warm_library(lib_dir):
    """Fill the caches the first search would (catalogue, every formula's composition, the
    organic ids), so that search is quick; the plotter runs it in a thread when the Search match
    panel opens. Quietly does nothing without a library."""
    try:
        if compressed(lib_dir) is not None:     # element masks: no formulas to parse
            lib_catalog(lib_dir)
            organic_ids(lib_dir)
            return
        for row in lib_catalog(lib_dir):
            _composition(row[1] or "")
        _element_masks(lib_dir)
        organic_ids(lib_dir)
    except Exception:                       # noqa: BLE001 - no library: the search says so
        pass


def _hit_label(eid, formula, sg, name, label, temp, press):
    """A match as listed: id, label (it holds the formula and the mineral name) or formula and
    name, space group, and any non-ambient conditions."""
    shown = f"{label}  {sg or ''}" if label else f"{compact_formula(formula)}  {sg or ''}  {(name or '')[:40]}"
    return f"{eid}  {shown}".strip() + conditions_text(temp, press)


class LibPhase:
    """A library pattern, drawn as sticks and/or a tick lane. Never part of Ycalc,
    the background or the pie. Exposes what the drawing code reads from Phase:
    .name .xo .I .d .h .k .l .m .y .wt (positions and heights are set by placed())."""
    lib = True
    peaks = False                                      # True: a peak list (PeakPhase)

    def __init__(self, ident, formula, d, hkl, m, i0, lam=None, lp=None, stem=None, source="",
                 temperature=None, pressure=None, display=None):
        o = np.argsort(-np.asarray(d, dtype=float))
        self.conditions = conditions_text(temperature, pressure)     # '' at ambient
        self.id = self.name = self.spec = ident        # spec: the lib_ids line (set by Dataset.library)
        self.formula = formula or ""
        self.display = display or ""                   # the library's label (formula, mineral, polymorph)
        self.stem = stem or ident
        self.source = source
        self.d = np.asarray(d, dtype=float)[o]
        self.hkl = [hkl[i] for i in o]                    # "h k l;h k l" (merged labels)
        self.m = np.asarray(m, dtype=int)[o]
        self.i0 = np.asarray(i0, dtype=float)[o]          # I_no_scale_pks
        first = [s.split(";")[0].split() for s in self.hkl]
        self.h, self.k, self.l = np.array([f if len(f) == 3 else (0, 0, 0) for f in first],
                                          dtype=float).reshape(-1, 3).astype(int).T
        self.lam = lam                                    # simulation wavelength, if known
        self.lp = dict(lp or NO_LP)
        self.wt = self.wt_esd = None
        self.xo = np.full(len(self.d), np.nan)
        self.I = np.zeros(len(self.d))
        self.rel = np.zeros(len(self.d))
        self.y = np.zeros(0)

    @property
    def label(self):
        """As listed (entries list, legend): the chemistry first, so a narrow panel still shows it,
        then the entry id and any non-ambient conditions."""
        return f"{self.display or compact_formula(self.formula)} {self.id}".strip() + self.conditions

    @classmethod
    def from_db(cls, lib_dir, eid):
        """Entry, its peaks rows and the instrument row, from library.sqlite (read-only); for a
        compressed library its lines (each a merged peak; hkl when the library keeps it)."""
        c = compressed(lib_dir)
        if c is not None:
            i = c.index.get(eid)
            if i is None:
                raise ValueError(f"{eid}: not in the library {lib_dir}")
            d, i0, hkl = c.entry_lines(i)
            if not len(d):
                raise ValueError(f"{eid}: no peaks in the library")
            m = c.meta
            return cls(c.ids[i], c.formula[i], d, hkl or [""] * len(d), np.ones(len(d), int), i0,
                       lam=float(m.get("wavelength") or 0) or None,
                       lp=dict(form=m.get("lp_form", "LP_Factor"), mono_deg=m.get("mono_deg", 0.0),
                               slits=m.get("slits", "fixed")),
                       stem=c.stem(i), source=c.ids[i].split("_")[0], temperature=c.value("temperature", i),
                       pressure=c.value("pressure", i), display=c.label(i))
        con = _open_db(lib_dir)
        try:
            cols = (f"SELECT entry_id, formula, stem, source, status, temperature, pressure, "
                    f"{_label_col(con)} AS label FROM entries WHERE ")
            # by id first (the primary key's index); 'entry_id = ? OR stem = ?' would scan the whole
            # table (~1 s an entry in a full library); stem (no index) only when the id is not found
            e = (con.execute(cols + "entry_id = ?", (eid,)).fetchone()
                 or con.execute(cols + "stem = ?", (eid,)).fetchone())
            if e is None:
                raise ValueError(f"{eid}: not in the library {lib_dir}")
            if e["status"] != "ok":
                raise ValueError(f"{eid}: library status {e['status']}, no simulated peaks")
            rows = _blob_rows(con, e["entry_id"])
            if rows is None:
                rows = con.execute("SELECT d, hkl, m, i_no_scale_pks FROM peaks WHERE entry_id = ?",
                                   (e["entry_id"],)).fetchall()
            ins = con.execute("SELECT wavelength, lp_form, mono_deg, slits FROM instrument WHERE id = 1").fetchone()
        finally:
            con.close()
        if not rows:
            raise ValueError(f"{eid}: no peaks in the library")
        lp = dict(form=ins["lp_form"], mono_deg=ins["mono_deg"], slits=ins["slits"]) if ins else None
        return cls(e["entry_id"], e["formula"], [r["d"] for r in rows], [r["hkl"] for r in rows],
                   [r["m"] for r in rows], [r["i_no_scale_pks"] for r in rows],
                   lam=ins["wavelength"] if ins else None, lp=lp, stem=e["stem"], source=e["source"] or "",
                   temperature=e["temperature"], pressure=e["pressure"], display=e["label"])

    @classmethod
    def from_tick_file(cls, path):
        """h k l m d 2Th I rows (Create_hklm_d_Th2_Ip_file layout), with optional '# key value'
        headers: entry_id, formula, wavelength, lp_form, mono_deg, slits, temperature (K),
        pressure (kPa)."""
        meta, rows = {}, []
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                s = line.strip()
                if s.startswith("#"):
                    parts = s[1:].split(None, 1)
                    if len(parts) == 2:
                        meta[parts[0]] = parts[1].strip()
                    continue
                f = s.split()
                if len(f) >= 7:
                    try:
                        rows.append([float(v) for v in f[:7]])
                    except ValueError:
                        continue
        if not rows:
            raise ValueError(f"{path}: no 'h k l m d 2Th I' rows")
        a = np.array(rows)
        lam = fnum(meta.get("wavelength"))
        if lam is None:                                    # from d and 2Th
            ok = (a[:, 4] > 0) & (a[:, 5] > 0) & (a[:, 5] < 180)
            lam = float(np.median(2 * a[ok, 4] * np.sin(np.radians(a[ok, 5]) / 2))) if ok.any() else None
        lp = dict(form=meta.get("lp_form", NO_LP["form"]), mono_deg=fnum(meta.get("mono_deg")) or 0.0,
                  slits=meta.get("slits", "fixed"))
        stem = os.path.splitext(os.path.basename(path))[0]
        hkl = [f"{int(r[0])} {int(r[1])} {int(r[2])}" for r in a]
        return cls(meta.get("entry_id", stem), meta.get("formula", ""), a[:, 4], hkl, a[:, 3], a[:, 6],
                   lam=lam, lp=lp, stem=stem, source=os.path.abspath(path),
                   temperature=meta.get("temperature"), pressure=meta.get("pressure"))

    def placed(self, pat):
        """A copy with positions on pat's x axis and heights I_no_scale_pks × LP at pat's
        wavelength (lab 2θ: Kα1 only). rel = % of the strongest placed stick."""
        q = copy.copy(self)
        q.xo = np.full(len(self.d), np.nan)
        if pat.axis == "2theta" and pat.lam:
            s = pat.lam / (2 * self.d)
            ok = s < 1
            q.xo[ok] = np.degrees(2 * np.arcsin(s[ok]))
            fac = lp_factor(q.xo, **self.lp)
        elif pat.axis == "tof":
            z, a, b = pat.tof
            q.xo = z + a * self.d + b * self.d ** 2
            fac = np.ones(len(self.d))
        else:
            fac = np.full(len(self.d), np.nan)
        inside = np.isfinite(q.xo) & (q.xo >= pat.x[0]) & (q.xo <= pat.x[-1])
        q.I = np.where(inside & np.isfinite(fac), self.i0 * np.nan_to_num(fac), 0.0)
        mx = q.I.max() if q.I.size else 0.0
        q.rel = 100 * q.I / mx if mx > 0 else np.zeros_like(q.I)
        q.y = np.zeros_like(pat.x)
        return q


PEAKS_SUFFIX = "_peaks.txt"         # peak_search.py's output; Read or find peaks (folder) takes only these
TUBE_NAMES = {"Cu Kb": "Cu Kβ", "W La": "W Lα"}      # peak_search.TUBE_LINES, as shown
PEAK_OWN_TOL = 0.01                 # a peak file's heights within 1% (+1 count) of Yobs: from this pattern


def read_peak_file(path):
    """A peak list -> dict(x, I, height, bkg, is_d, lam, source). Accepted layouts ('#' lines are
    comments; '# wavelength x', '# source path', a '# d' line and '# removed' lines are read):
      peak_search.py:  pos2th height localbkg area flank  -> I = height - localbkg (net height)
      2θ I  (or d I after a '# d' line)
      2θ    (or d): every peak the same height."""
    meta, rows, ps_layout, is_d, removed = {}, [], False, False, []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith("#"):
                body = s[1:].strip()
                low = body.lower()
                if low.startswith("peaks from peak_search") or low.startswith("pos2th"):
                    ps_layout = True
                if re.fullmatch(r"d(\s+i)?", low):
                    is_d = True
                parts = body.split()
                if len(parts) == 6 and parts[0] == "removed":       # peak_search.tube_lines, left out of the list
                    try:
                        removed.append((parts[1].replace("_", " "), *map(float, parts[2:])))
                    except ValueError:
                        pass
                    continue
                parts = body.split(None, 1)
                if len(parts) == 2 and parts[0].lower() in ("wavelength", "source", "shift"):
                    meta[parts[0].lower()] = parts[1].strip()
                continue
            try:                                            # (after a #: a remark, e.g. a label's text)
                vals = [float(v) for v in re.split(r"[\s,;]+", s.split("#", 1)[0]) if v]
            except ValueError:
                continue                                    # a text line: not a peak
            if vals:
                rows.append(vals)
    if not rows:
        raise ValueError(f"{path}: no peak rows (2θ, 2θ I, d I or peak_search.py columns)")
    x = np.array([r[0] for r in rows])
    height = bkg = None
    if ps_layout and all(len(r) >= 3 for r in rows):
        height, bkg = np.array([r[1] for r in rows]), np.array([r[2] for r in rows])
        inten = height - bkg
    else:
        inten = np.array([r[1] if len(r) >= 2 else 1.0 for r in rows])
    return dict(x=x, I=np.clip(inten, 0.0, None), height=height, bkg=bkg, is_d=is_d,
                lam=fnum(meta.get("wavelength")), source=meta.get("source", ""), shift=meta.get("shift", ""),
                removed=removed)


def is_peak_file(path):
    """A peak list rather than a stick file (h k l m d 2Th I, 7 columns): named *_peaks.txt, or
    its first data row has fewer than 7 numbers."""
    if path.lower().endswith(PEAKS_SUFFIX):
        return True
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                s = line.strip()
                if s and not s.startswith("#"):
                    try:
                        return len([float(v) for v in re.split(r"[\s,;]+", s) if v]) < 7
                    except ValueError:
                        continue
    except OSError:
        return False
    return False


class PeakPhase(LibPhase):
    """A peak list (peak_search.py output or a prewritten list), drawn like a library entry
    but with no hkl and no LP: heights are the list's own intensities. Peaks from the pattern
    shown (heights matching Yobs) are drawn at their observed heights (own=True)."""
    peaks = True

    def __init__(self, path):
        p = read_peak_file(path)
        stem = os.path.splitext(os.path.basename(path))[0]
        n = len(p["x"])
        o = np.argsort(p["x"])
        self.conditions, self.formula, self.stem = "", "", stem
        self.id = self.name = self.spec = stem
        self.source = os.path.abspath(path)
        self.found_in, self.found_shift = p["source"], p["shift"]
        self.x_in, self.i0, self.is_d = p["x"][o], p["I"][o], p["is_d"]
        self.height = p["height"][o] if p["height"] is not None else None
        self.lam, self.lp = p["lam"], dict(NO_LP)
        self.hkl, self.m = [""] * n, np.ones(n, dtype=int)
        self.h = self.k = self.l = np.zeros(n, dtype=int)
        self.d = self.x_in if self.is_d else np.full(n, np.nan)
        self.wt = self.wt_esd = None
        self.own = False
        self.xo, self.I, self.rel, self.y = np.full(n, np.nan), np.zeros(n), np.zeros(n), np.zeros(0)
        self.tube = ""                                  # what the lines are, in a list tube_lists() makes
        self.removed = p["removed"]

    @property
    def label(self):
        """The name shown in the list and legend."""
        return self.id

    def tube_lists(self):
        """The Cu Kβ and W Lα lines Find peaks left out of this list, a PeakPhase each, to draw them."""
        out = []
        for name in sorted({r[0] for r in self.removed}):
            q = copy.copy(self)
            x, height, bkg, q.ka = np.array(sorted(r[1:] for r in self.removed if r[0] == name)).T
            n = len(x)
            q.tube, q.removed = TUBE_NAMES.get(name, name), []
            q.id, q.name = f"{q.tube} (removed)", f"{self.name} {name}"
            q.x_in, q.height, q.i0 = x, height, np.clip(height - bkg, 0.0, None)
            q.hkl, q.m, q.h, q.k, q.l = [""] * n, np.ones(n, dtype=int), *[np.zeros(n, dtype=int)] * 3
            out.append(q)
        return out

    def placed(self, pat):
        """A copy on pat's x axis: 2θ as given (converted through d when the file's wavelength
        differs from the pattern's), d through the pattern's wavelength (or TOF calibration)."""
        q = copy.copy(self)
        self = q                                        # (x_in below: moved with the data)
        q.x_in = self.follow(pat)
        n = len(self.x_in)
        d = self.x_in if self.is_d else (
            self.lam / (2 * np.sin(np.radians(self.x_in) / 2)) if self.lam else None)
        same_lam = not self.lam or not pat.lam or abs(self.lam / pat.lam - 1) < 1e-4
        q.xo = np.full(n, np.nan)
        if not self.is_d and (pat.axis == "other" or (pat.axis == "2theta" and same_lam)):
            q.xo = self.x_in.copy()
        elif pat.axis == "2theta" and pat.lam and d is not None:
            with np.errstate(divide="ignore", invalid="ignore"):
                s = pat.lam / (2 * d)
                ok = np.isfinite(s) & (s < 1)
                q.xo[ok] = np.degrees(2 * np.arcsin(s[ok]))
        elif pat.axis == "tof" and d is not None:
            z, a, b = pat.tof
            q.xo = z + a * d + b * d ** 2
        q.d = d if d is not None else (pat.x_to_d(q.xo) if pat.axis == "2theta" else np.full(n, np.nan))
        inside = np.isfinite(q.xo) & (q.xo >= pat.x[0]) & (q.xo <= pat.x[-1])
        q.I = np.where(inside, self.i0, 0.0)
        mx = q.I.max() if q.I.size else 0.0
        q.rel = 100 * q.I / mx if mx > 0 else np.zeros_like(q.I)
        q.y = np.zeros_like(pat.x)
        q.own = False
        return q

    def follow(self, pat):
        """The peak positions, moved with the pattern they were found in when Manipulate has shifted
        it since (or put it back): a peak stays on the data point it was found at."""
        now = getattr(pat, "_shift", None)
        was = self.found_shift.split()
        if self.is_d or not (now or was) or [str(v) for v in now or ()] == was \
                or os.path.normcase(self.found_in) != os.path.normcase(os.path.abspath(pat.file or "")):
            return self.x_in
        from pattern_ops import shift_of
        raw = pat._raw["x"] if hasattr(pat, "_raw") else pat.x
        then = raw + shift_of(raw, was[0], float(was[1]), *([was[2], float(was[3])] if len(was) == 4 else [])) \
            if was else raw
        o = np.argsort(then)
        return np.interp(self.x_in, then[o], pat.x[o], left=np.nan, right=np.nan)

    def match_own(self, pat):
        """Placed copy: True if its heights are this pattern's Yobs (a peak search of it)."""
        if self.height is None or not pat.has_obs or getattr(pat, "yobs", None) is None:
            return False
        ok = np.isfinite(self.xo) & (self.xo >= pat.x[0]) & (self.xo <= pat.x[-1])
        if not ok.any():
            return False
        yo = np.interp(self.xo[ok], pat.x, pat.yobs)
        h = self.height[ok]
        return float(np.mean(np.abs(yo - h) <= PEAK_OWN_TOL * np.abs(h) + 1.0)) >= 0.8


def find_peaks_file(pat, sig_mult=5.0, remove=()):
    """Peak search (peak_search.py, its defaults but sig_mult) of pattern pat's Yobs; writes
    <stem>_peaks.txt next to the pattern's file, overwriting an older one. remove: names in
    peak_search.TUBE_LINES, the lines to leave out of the list. Returns (path, n peaks, what was removed, as text)."""
    import peak_search as ps
    if not getattr(pat, "has_obs", False) or getattr(pat, "yobs", None) is None:
        raise ValueError("no observed pattern to search")
    if not pat.file:
        raise ValueError("the pattern has no file to write the peaks beside")
    cands, smooth, strip_from = ps.search(pat.x, pat.yobs, sig_mult=sig_mult)
    step, removed, note = float(np.median(np.diff(pat.x))), [], ""
    if remove and not (pat.axis == "2theta" and ps.is_cu(pat.lam)):
        note = "; nothing removed: the pattern's wavelength is not Cu Kα"
    elif remove:
        tube = {k: v for k, v in ps.tube_lines(pat.x, pat.yobs, cands).items() if v[0] in remove}
        removed = [(name, ka, cands[k]) for k, (name, ka) in sorted(tube.items())]
        cands = [c for k, c in enumerate(cands) if k not in tube]
        note = "; removed " + ", ".join(f"{sum(r[0] == n for r in removed)} {TUBE_NAMES[n]}" for n in remove)
    text = ps.peaks_text(cands, source=pat.file, step=step, smooth_used=smooth, sig_mult=sig_mult,
                         strip_from=strip_from, wavelength=pat.lam if pat.axis == "2theta" else None, removed=removed)
    move = getattr(pat, "_shift", None)               # Manipulate's: the positions are the shifted ones
    if move:
        line = "# shift " + " ".join(str(v) for v in move)
        text = text.replace("\n# source", "\n" + line + "\n# source", 1)
    path = ps.peaks_path(pat.file)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    return path, len(cands), note


def load_lib_file(path):
    """A stick file (LibPhase) or a peak list (PeakPhase)."""
    return PeakPhase(path) if is_peak_file(path) else LibPhase.from_tick_file(path)


def peak_files(folder, recursive):
    """The *_peaks.txt files in folder (and its subfolders), sorted."""
    out = []
    for root, dirs, files in os.walk(folder):
        out += [os.path.join(root, f) for f in files if f.lower().endswith(PEAKS_SUFFIX)]
        if not recursive:
            break
        dirs.sort()
    return sorted(os.path.abspath(p) for p in out)


def is_peak_spec(spec):
    """A line of the entries list that is a peak list (a file, not a library id or stick file)."""
    return is_tick_file(spec) and is_peak_file(spec)


def without(specs, drop):
    """The entries list text with the specs in drop left out."""
    return "\n".join(s for s in specs if s not in drop)
