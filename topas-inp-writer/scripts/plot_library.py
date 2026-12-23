"""PXRD library entries and peak lists for topasaid_plotter.py.

The library is topas-search-match's pxrd_library.sqlite (read-only here): its usable entries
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

import numpy as np

from read_riet import fnum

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
    """The library folder saved by Set as default (USER_DEFAULTS), or ''."""
    import json
    try:
        with open(USER_DEFAULTS, encoding="utf-8") as fh:
            return (json.load(fh).get(LIB_DEFAULT_KEY) or "").strip()
    except (OSError, ValueError, AttributeError):
        return ""


def set_default_lib_dir(folder):
    """Save folder as the default library folder in USER_DEFAULTS, keeping its other keys."""
    import json
    try:
        with open(USER_DEFAULTS, encoding="utf-8") as fh:
            d = json.load(fh)
    except (OSError, ValueError):
        d = {}
    d[LIB_DEFAULT_KEY] = folder
    with open(USER_DEFAULTS, "w", encoding="utf-8") as fh:
        json.dump(d, fh, indent=1)


def lib_dir_of(st):
    """The library folder: the setting, else the saved default (Set as default), else
    $TOPAS_SEARCH_LIB, else DEFAULT_LIB_DIR."""
    return ((st.get("lib_dir") or "").strip() or default_lib_dir() or os.environ.get(LIB_ENV, "").strip()
            or DEFAULT_LIB_DIR)


def lib_specs(st):
    return [s.strip() for s in re.split(r"[\n,]", st.get("lib_ids") or "") if s.strip()]


def is_tick_file(spec):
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


def _open_db(lib_dir):
    import pathlib
    import sqlite3
    db = os.path.join(lib_dir, LIB_DB)
    if not lib_dir or not os.path.exists(db):
        raise ValueError(f"no {LIB_DB} in {lib_dir or '(no library folder: --lib-dir or $' + LIB_ENV + ')'}")
    con = sqlite3.connect(pathlib.Path(db).resolve().as_uri() + "?mode=ro", uri=True)
    con.row_factory = sqlite3.Row
    return con


def lib_wavelength(lib_dir):
    """The library's simulation wavelength, or None."""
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


def lib_catalog(lib_dir):
    """[(entry_id, formula, sg, name, temperature, pressure, label, stem)] of the usable library
    entries, cached per database version. label is None in a library without labels."""
    db = os.path.join(lib_dir or "", LIB_DB)
    key = (db, os.path.getmtime(db) if os.path.exists(db) else None)
    if key not in _CATALOG:
        for k in [k for k in _CATALOG if k[0] == db]:     # older versions of this database
            del _CATALOG[k]
        con = _open_db(lib_dir)
        try:
            _CATALOG[key] = [tuple(r) for r in con.execute(
                f"SELECT entry_id, formula, sg, name, temperature, pressure, {_label_col(con)}, stem "
                "FROM entries WHERE status = 'ok' ORDER BY entry_id")]
        finally:
            con.close()
    return _CATALOG[key]


_ORGANIC = {}


def organic_ids(lib_dir):
    """Entry ids of the library's organic entries (C and H, or D, in the formula), cached per
    database version: topas-search-match's 'organic' column where the library has it, else from
    the formulas (the same test, has_c_and_h in its library.py)."""
    db = os.path.join(lib_dir or "", LIB_DB)
    key = (db, os.path.getmtime(db) if os.path.exists(db) else None)
    if key not in _ORGANIC:
        for k in [k for k in _ORGANIC if k[0] == db]:
            del _ORGANIC[k]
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
    parts = re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", f.replace(" ", ""))
    if not parts or "".join(e + n for e, n in parts) != f.replace(" ", "") or \
            any(e not in ELEMENTS for e, _ in parts):
        return None
    c = {}
    for e, n in parts:
        c[e] = c.get(e, 0.0) + (float(n) if n else 1.0)
    tot = sum(c.values())
    return {e: v / tot for e, v in c.items()}


def _wild_fields(eid, formula, sg, name, label, stem):
    """The texts a wildcard pattern is matched against, lower case: id, formula (compacted), the
    stem's formula ('BaTiO3'; '0p5' read as '0.5'), space group, name, label, and all of them
    joined (so '*fluorite*' finds the word anywhere)."""
    sf = stem[len(eid) + 1:] if stem and stem.startswith(eid + "_") else ""
    sf = re.sub(r"(?<=\d)p(?=\d)", ".", sf)
    fields = [eid, compact_formula(formula), sf, sg or "", name or "", label or ""]
    return [f.lower() for f in fields + [" ".join(fields)] if f]


def search_library(lib_dir, query, limit=50):
    """[(entry id, label)] of the library entries matching query, at most limit (None: all):
      'Ca F'   element symbols: contains all of them, other elements allowed (CaF2, Ca5(PO4)3F);
      'Ca-F'   a chemical system: made only of these elements, any of them (Ca, F, CaF2, CaF3);
      'Ca+F'   exactly these elements, all of them (CaF2, CaF3; not Ca or F alone, nor Ca5(PO4)3F);
      'CaF2'   a formula: the same composition;
      '*', '?' a wildcard pattern (any characters, one character), ignoring case, matched against
               the whole id, formula, space group, name or label: 'icsd_1*', '*fluorite*',
               'La?O3' (La2O3, LaVO3); '*' alone lists every entry;
      else     text in the id, formula, space group, name or label.
    Several searches separated by ';' ('Al-O; Zn-O; CaF2'): their matches in turn, each once."""
    parts = [s for s in (query or "").split(";") if s.strip()]
    if len(parts) > 1:
        out, seen = [], set()
        for part in parts:
            for eid, lab in search_library(lib_dir, part, limit):
                if eid not in seen and (limit is None or len(out) < limit):
                    seen.add(eid)
                    out.append((eid, lab))
        return out
    q = (query or "").strip()
    if not q:
        return []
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
    toks, parts = q.split(), [t.strip() for t in q.split("-")]
    plus = [t.strip() for t in q.split("+")]
    exact = set(plus) if len(plus) > 1 and all(t in ELEMENTS for t in plus) else None
    system = set(parts) if exact is None and len(parts) > 1 and all(t in ELEMENTS for t in parts) else None
    els = set(toks) if exact is None and system is None and all(t in ELEMENTS for t in toks) else None
    comp = _composition(q) if els is None and system is None and exact is None else None
    out = []
    for eid, formula, sg, name, temp, press, label, _stem in lib_catalog(lib_dir):
        ec = _composition(formula or "") or {}
        if exact is not None:
            hit = set(ec) == exact
        elif system is not None:
            hit = bool(ec) and set(ec) <= system
        elif els is not None:
            hit = els <= set(ec)
        elif comp is not None:
            hit = set(comp) == set(ec) and all(abs(comp[e] - ec[e]) < 0.01 for e in comp)
        else:
            hit = q.lower() in f"{eid} {compact_formula(formula)} {sg or ''} {name or ''} {label or ''}".lower()
        if hit:
            out.append((eid, _hit_label(eid, formula, sg, name, label, temp, press)))
            if limit is not None and len(out) >= limit:
                break
    return out


def warm_library(lib_dir):
    """Fill the caches the first search would (catalogue, every formula's composition, the
    organic ids), so that search is quick; the plotter runs it in a thread when the Search match
    panel opens. Quietly does nothing without a library."""
    try:
        for row in lib_catalog(lib_dir):
            _composition(row[1] or "")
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
        self.h, self.k, self.l = (np.array([int(float(f[i])) if len(f) == 3 else 0 for f in first], dtype=int)
                                  for i in range(3))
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
        """Entry, its peaks rows and the instrument row, from library.sqlite (read-only)."""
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
PEAK_OWN_TOL = 0.01                 # a peak file's heights within 1% (+1 count) of Yobs: from this pattern


def read_peak_file(path):
    """A peak list -> dict(x, I, height, bkg, is_d, lam, source). Accepted layouts ('#' lines are
    comments; '# wavelength x', '# source path' and a '# d' line are read):
      peak_search.py:  pos2th height localbkg area flank  -> I = height - localbkg (net height)
      2θ I  (or d I after a '# d' line)
      2θ    (or d): every peak the same height."""
    meta, rows, ps_layout, is_d = {}, [], False, False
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
                parts = body.split(None, 1)
                if len(parts) == 2 and parts[0].lower() in ("wavelength", "source"):
                    meta[parts[0].lower()] = parts[1].strip()
                continue
            try:
                vals = [float(v) for v in re.split(r"[\s,;]+", s) if v]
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
                lam=fnum(meta.get("wavelength")), source=meta.get("source", ""))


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
        self.x_in, self.i0, self.is_d = p["x"][o], p["I"][o], p["is_d"]
        self.height = p["height"][o] if p["height"] is not None else None
        self.lam, self.lp = p["lam"], dict(NO_LP)
        self.hkl, self.m = [""] * n, np.ones(n, dtype=int)
        self.h = self.k = self.l = np.zeros(n, dtype=int)
        self.d = self.x_in if self.is_d else np.full(n, np.nan)
        self.wt = self.wt_esd = None
        self.own = False
        self.xo, self.I, self.rel, self.y = np.full(n, np.nan), np.zeros(n), np.zeros(n), np.zeros(0)

    @property
    def label(self):
        return self.id

    def placed(self, pat):
        """A copy on pat's x axis: 2θ as given (converted through d when the file's wavelength
        differs from the pattern's), d through the pattern's wavelength (or TOF calibration)."""
        q = copy.copy(self)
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


def find_peaks_file(pat, sig_mult=5.0):
    """Peak search (peak_search.py, its defaults but sig_mult) of pattern pat's Yobs; writes
    <stem>_peaks.txt next to the pattern's file, overwriting an older one. Returns (path, n peaks)."""
    import peak_search as ps
    if not getattr(pat, "has_obs", False) or getattr(pat, "yobs", None) is None:
        raise ValueError("no observed pattern to search")
    if not pat.file:
        raise ValueError("the pattern has no file to write the peaks beside")
    cands, smooth, strip_from = ps.search(pat.x, pat.yobs, sig_mult=sig_mult)
    step = float(np.median(np.diff(pat.x)))
    text = ps.peaks_text(cands, source=pat.file, step=step, smooth_used=smooth, sig_mult=sig_mult,
                         strip_from=strip_from, wavelength=pat.lam if pat.axis == "2theta" else None)
    path = ps.peaks_path(pat.file)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    return path, len(cands)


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
