"""
pxrd_compressed.py -- read a compressed PXRD library (pxrd_library_compressed.sqlite), the small
stand-alone library made from a master pxrd_library.sqlite by topas-search-match's
compress_library.py.

The file is SQLite with two tables: meta (key, value) and arrays (name, dtype, shape, data:
zlib-compressed bytes). Everything is loaded at once into numpy (CompressedLib.load, cached per
file and modification time), so a chemistry search over every entry is an array operation.

Per entry (N): ids, formula, stem suffix (stem = id + '_' + suffix), label (empty: the stem
suffix), space-group index into sg_list, cell (a b c al be ga, float16: display and the
uniaxial a/c split only), T (K) and P (kPa)
(float32, NaN unknown), flags (bit 0 organic, bit 1 uniaxial), element bit mask (two uint64:
ELEMENTS order), n_dup (entries of the master folded into this one as close duplicates), n_lines.
Optional, for semiquant.py: rir = strongest I0 / (cell mass x cell volume), stored as log10 (float16, 0.4 %; NaN
unknown), which makes the relative intensities absolute, for equal weights. Not the published I/Ic. Files made
before 31 Dec 2026 have none.
Per line, entries one after another, d descending: q = 1/d in steps of QSTEP (uint16, stored as
differences within each entry), I0 = the line's summed i_no_scale_pks (no Lorentz-polarisation:
re-applied for the pattern's instrument) as a uint8 log code relative to the entry's strongest
(I0 = 10^(-code * LOG_DECADES / 255)); optional hkl (int8 x 3, the strongest reflection of the
merged line) or l only for uniaxial entries (int8, for the wide-cell pass).
A line is a merged peak of the master for its instrument (meta inst_name); a pattern on another
instrument re-weights the lines by its LP but keeps the master's merging.

CIFs: each entry's file name is stored (stem); meta cif_zip names the zip beside the file that
holds them (default cif.zip, usually the master's own). Entries added to the compressed file
itself (compress_library.add: import_cifs.py or library.py fetch with --lib FILE) are listed in
meta added, and their CIFs are in the file's side folder (added_folder). left_out (optional): ids
of master entries not in this file (duplicates, excluded, failed), so a fetch does not download them.

Used by plot_library (catalogue, search, sticks) and topas-search-match's scoring.py (the screen).
"""
from __future__ import annotations

import json
import os
import re
import sqlite3
import zipfile
import zlib
from pathlib import Path

import numpy as np

FORMAT = "pxrd_compressed"
VERSION = 1
COMPRESSED_DB = "pxrd_library_compressed.sqlite"
MASTER_DB = "pxrd_library.sqlite"
CIF_ZIP = "cif.zip"                  # a library's CIFs, beside it (a compressed file can name another)
ADDED_CIF_ZIP = "cif_added.zip"      # the CIFs of entries added to a compressed file, in its side folder
QSTEP = 2e-5                 # 1/A per q unit: d >= 1 / (65535 * QSTEP) = 0.763 A
LOG_DECADES = 4.0            # intensity codes 0..255 span 10^0 .. 10^-4 of the entry's strongest
ELEMENTS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se "
            "Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho "
            "Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm "
            "Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og D").split()
EL_INDEX = {e: i for i, e in enumerate(ELEMENTS)}
F_ORGANIC, F_UNIAXIAL = 1, 2
_FORMULA_RE = re.compile(r"([A-Z][a-z]?)\s*(\d*\.?\d*)")


# --------------------------------------------------------------------------
# Finding the library file
# --------------------------------------------------------------------------
_FORMATS: dict = {}


def file_format(path) -> str | None:
    """FORMAT for a compressed library file, 'master' for any other SQLite file with an entries
    table, None when it is neither (or missing). Cached per file version."""
    path = os.path.abspath(str(path))
    try:
        st = os.stat(path)
    except OSError:
        return None
    key = (path, st.st_mtime, st.st_size)
    if key in _FORMATS:
        return _FORMATS[key]
    out = None
    try:
        con = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)
        try:
            names = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type = 'table'")}
            if "meta" in names and "arrays" in names:
                r = con.execute("SELECT value FROM meta WHERE key = 'format'").fetchone()
                if r and json.loads(r[0]) == FORMAT:
                    out = FORMAT
            if out is None and "entries" in names:
                out = "master"
        finally:
            con.close()
    except (sqlite3.Error, ValueError):
        out = None
    _FORMATS[key] = out
    return out


def resolve(lib, compressed: bool | None = None) -> tuple[str, str]:
    """(database file, kind) for a library given as a folder or a .sqlite file. kind is
    'compressed' or 'master'. A file is taken as it is (its kind read from it). A folder: the
    master pxrd_library.sqlite, or pxrd_library_compressed.sqlite when compressed is True or the
    folder holds only that one. Raises ValueError when there is no library."""
    lib = str(lib or "").strip()
    if not lib:
        raise ValueError("no library folder given")
    if os.path.isfile(lib):
        kind = file_format(lib)
        if kind is None:
            raise ValueError(f"{lib} is not a PXRD library")
        return lib, ("compressed" if kind == FORMAT else "master")
    master, comp = os.path.join(lib, MASTER_DB), os.path.join(lib, COMPRESSED_DB)
    has_m, has_c = os.path.isfile(master), os.path.isfile(comp)
    if not has_m and not has_c:              # a compressed library under another name, if only one
        found = [str(p) for p in sorted(Path(lib).glob("*.sqlite")) if file_format(p) == FORMAT]
        if len(found) == 1:
            return found[0], "compressed"
        if found:
            raise ValueError(f"several compressed libraries in {lib}: give the file ("
                             + ", ".join(os.path.basename(f) for f in found) + ")")
    if has_c and (compressed or not has_m):
        return comp, "compressed"
    if has_m:
        return master, "master"
    raise ValueError(f"no {MASTER_DB} or {COMPRESSED_DB} in {lib}")


def folder_of(lib) -> str:
    """The library folder (cif/, cif.zip) of a library given as a folder or a file."""
    lib = str(lib or "")
    return os.path.dirname(os.path.abspath(lib)) if os.path.isfile(lib) else lib


def added_folder(path) -> str:
    """The side folder of a compressed library file: FILE.sqlite -> FILE_added (it need not exist)."""
    return os.path.splitext(os.path.abspath(str(path)))[0] + "_added"


def database_root() -> str:
    """The usual folder of downloaded databases (get_database.py): ~/topasaid_database."""
    return os.path.join(os.path.expanduser("~"), "topasaid_database")


def zip_places(folder, name=CIF_ZIP) -> tuple:
    """Where a compressed library's CIF zip may be, the first choice first: beside the library, in the folder
    above, in database_root(), beside another database there (one zip can serve them all)."""
    folder, root = os.path.abspath(str(folder)), database_root()
    places = [folder, os.path.dirname(folder), root]
    if os.path.isdir(root):
        places += sorted(e.path for e in os.scandir(root) if e.is_dir())
    return tuple(dict.fromkeys(os.path.join(d, name) for d in places))


_zips: dict = {}


def _open_zip(path):
    """The open ZipFile for path, kept for the process while the file is unchanged (listing the
    480,000 members of the full cif.zip takes seconds)."""
    st = os.stat(path)
    version = (st.st_mtime, st.st_size)
    if _zips.get(path, (None,))[0] != version:
        close_zip(path)
        _zips[path] = (version, zipfile.ZipFile(path))
    return _zips[path][1]


def close_zip(path):
    """Close a zip _open_zip keeps open (before writing to it)."""
    old = _zips.pop(os.path.abspath(str(path)), None)
    if old:
        old[1].close()


def cif_file(folder, rel, zips=(CIF_ZIP, ADDED_CIF_ZIP)) -> str:
    """Absolute path of a library CIF (rel: 'cif/<stem>.cif') in a library folder: the loose file
    when it exists, else extracted there from the first of zips that holds it (so each CIF is read
    from the zip once). zips: names in the folder, or whole paths. A CIF in none gives the path anyway: the caller's open reports it missing."""
    path = os.path.abspath(os.path.join(str(folder), rel))
    if os.path.exists(path):
        return path
    for name in zips:
        zpath = os.path.abspath(os.path.join(str(folder), name))
        if not os.path.exists(zpath):
            continue
        try:
            data = _open_zip(zpath).read(os.path.basename(rel))
        except KeyError:
            continue
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as fh:
            fh.write(data)
        break
    return path


# --------------------------------------------------------------------------
# Element masks
# --------------------------------------------------------------------------
def formula_elements(formula) -> set:
    """The set of elements in a formula."""
    return {e for e, _ in _FORMULA_RE.findall(formula or "") if e in EL_INDEX}


def element_mask(elements) -> np.ndarray:
    """Two uint64 words with the bits of the given element symbols set (unknown symbols ignored)."""
    m = np.zeros(2, np.uint64)
    for e in elements:
        i = EL_INDEX.get(e)
        if i is not None:
            m[i // 64] |= np.uint64(1) << np.uint64(i % 64)
    return m


def masks_of(formulas) -> np.ndarray:
    """(N, 2) uint64 element masks of formulas."""
    out = np.zeros((len(formulas), 2), np.uint64)
    for k, f in enumerate(formulas):
        out[k] = element_mask(formula_elements(f))
    return out


def cell_volume(a, b, c, al, be, ga) -> float:
    """The volume of a cell (A, degrees; a missing angle is 90); NaN without its lengths."""
    if not (a and b and c):
        return float("nan")
    x, y, z = np.cos(np.radians([v or 90.0 for v in (al, be, ga)]))
    return float(a * b * c * np.sqrt(max(1 - x * x - y * y - z * z + 2 * x * y * z, 0.0)))


# --------------------------------------------------------------------------
# The library in memory
# --------------------------------------------------------------------------
def _pack(a: np.ndarray, level=9) -> tuple[str, str, bytes]:
    """An array as (dtype, shape, compressed bytes), to store in the database."""
    a = np.ascontiguousarray(a)
    return a.dtype.str, json.dumps(list(a.shape)), zlib.compress(a.tobytes(), level)


def _unpack(dtype, shape, data) -> np.ndarray:
    """The array that _pack stored."""
    return np.frombuffer(zlib.decompress(data), np.dtype(dtype)).reshape(json.loads(shape))


def _texts(a: np.ndarray) -> list[str]:
    """The list of texts stored as one array of UTF-8 bytes, a line each."""
    return a.tobytes().decode("utf-8").split("\n") if a.size else []


def text_array(strings) -> np.ndarray:
    """Strings as one uint8 array, newline-joined (the strings hold no newline)."""
    return np.frombuffer("\n".join(s.replace("\n", " ") for s in strings).encode("utf-8"), np.uint8)


def read_file(path) -> tuple[dict, dict]:
    """(meta, {name: array}) of a compressed library file, as stored."""
    con = sqlite3.connect(Path(path).resolve().as_uri() + "?mode=ro", uri=True)
    try:
        meta = {k: json.loads(v) for k, v in con.execute("SELECT key, value FROM meta")}
        arr = {n: _unpack(t, s, d) for n, t, s, d in con.execute("SELECT name, dtype, shape, data FROM arrays")}
    finally:
        con.close()
    return meta, arr


class Row:
    """One entry as the screen and the plotter read a library row: row['formula'] etc., keys().
    Pickled as a plain dict (worker processes get the values, not the library)."""
    __slots__ = ("lib", "i")
    KEYS = ("entry_id", "formula", "stem", "sg", "a", "b", "c", "al", "be", "ga", "temperature", "pressure",
            "label", "name", "cif_path", "organic", "preferred", "note", "status", "source", "n_dup")

    def __init__(self, lib, i):
        self.lib, self.i = lib, int(i)

    def __getitem__(self, k):
        return self.lib.value(k, self.i)

    def get(self, k, default=None):
        """The value of column k, or default if there is no such column."""
        try:
            return self[k]
        except KeyError:
            return default

    def keys(self):
        """The column names."""
        return self.KEYS

    def __contains__(self, k):
        return k in self.KEYS

    def __iter__(self):
        return iter(self.KEYS)

    def __reduce__(self):
        return dict, ({k: self[k] for k in self.KEYS},)


class CompressedLib:
    """A compressed library file read into memory: the entries' data as arrays, one element an entry, and all
    their lines end to end. Get one with load()."""
    _cache: dict = {}

    @classmethod
    def load(cls, path) -> "CompressedLib":
        """The library in the file, loaded once per file version (path, mtime, size)."""
        path = os.path.abspath(str(path))
        st = os.stat(path)
        key = (path, st.st_mtime, st.st_size)
        lib = cls._cache.get(key)
        if lib is None:
            for k in [k for k in cls._cache if k[0] == path]:
                del cls._cache[k]
            lib = cls._cache[key] = cls(path)
        return lib

    def __init__(self, path):
        self.path = str(path)
        self.folder = os.path.dirname(self.path)
        self.meta, arr = read_file(self.path)
        if self.meta.get("format") != FORMAT:
            raise ValueError(f"{self.path}: not a compressed PXRD library")
        if int(self.meta.get("version", 0)) > VERSION:
            raise ValueError(f"{self.path}: format version {self.meta['version']} is newer than this reader")
        self.ids = _texts(arr["ids"])
        self.n = len(self.ids)
        self.formula = _texts(arr["formula"])
        self.stem_suffix = _texts(arr["stem"])
        self.label_text = _texts(arr["label"])
        self.sg_list = _texts(arr["sg_list"])
        self.sg_idx = arr["sg_idx"].astype(np.intp)
        self.cell = arr["cell"]
        self.T, self.P = arr["T"], arr["P"]
        self.flags = arr["flags"]
        self.emask = arr["emask"]
        self.n_dup = arr["n_dup"]
        self.n_lines = arr["n_lines"].astype(np.int64)
        self.off = np.zeros(self.n + 1, np.int64)
        np.cumsum(self.n_lines, out=self.off[1:])
        dq = arr["dq"].astype(np.int64)
        c = np.cumsum(dq)
        starts = self.off[:-1][self.n_lines > 0]
        base = np.zeros(self.n, np.int64)
        base[self.n_lines > 0] = c[starts] - dq[starts]
        self.q = (c - np.repeat(base, self.n_lines)).astype(np.uint32)
        self.icode = arr["icode"]
        self.hkl = arr.get("hkl")                       # (L, 3) int8 or None
        self.l_uni = arr.get("l_uni")                   # int8 over the uniaxial entries' lines, or None
        if self.l_uni is not None:
            uni = (self.flags & F_UNIAXIAL) != 0
            self.l_off = np.full(self.n, -1, np.int64)  # start of each uniaxial entry's l values
            self.l_off[uni] = np.concatenate([[0], np.cumsum(self.n_lines[uni])[:-1]]) if uni.any() else []
        self.rir = 10.0 ** arr["rir"].astype(np.float64) if "rir" in arr else None      # semi-quant
        self._index = None
        self.added = self.meta.get("added") or {}       # {entry id: fingerprint} of entries added here
        self.left_out = _texts(arr["left_out"]) if "left_out" in arr else []

    # ---- per-entry values -------------------------------------------------
    @property
    def index(self) -> dict:
        """{entry_id: entry number}, made when first asked for."""
        if self._index is None:
            self._index = {e: i for i, e in enumerate(self.ids)}
        return self._index

    def stem(self, i) -> str:
        """Entry i's stem: its id and, if it has one, its suffix."""
        s = self.stem_suffix[i]
        return f"{self.ids[i]}_{s}" if s else self.ids[i]

    def label(self, i) -> str:
        """Entry i's label, else its stem's suffix."""
        return self.label_text[i] or self.stem_suffix[i]

    def value(self, k, i):
        """Column k of entry i, as the full library's entries table would give it."""
        if k == "entry_id":
            return self.ids[i]
        if k == "formula":
            return self.formula[i]
        if k == "stem":
            return self.stem(i)
        if k == "sg":
            return self.sg_list[self.sg_idx[i]]
        if k in ("a", "b", "c", "al", "be", "ga"):
            v = float(self.cell[i, ("a", "b", "c", "al", "be", "ga").index(k)])
            return None if np.isnan(v) else v
        if k in ("temperature", "pressure"):
            v = float((self.T if k == "temperature" else self.P)[i])
            return None if np.isnan(v) else v
        if k == "label":
            return self.label(i)
        if k == "cif_path":
            return f"cif/{self.stem(i)}.cif"
        if k == "organic":
            return int(self.flags[i] & F_ORGANIC)
        if k == "n_dup":
            return int(self.n_dup[i])
        if k == "source":
            return self.ids[i].split("_")[0]
        if k == "status":
            return "ok"
        if k in ("name", "note"):
            return None
        if k == "preferred":
            return 0
        raise KeyError(k)

    def row(self, i) -> Row:
        """Entry i as a Row, which reads like a row of the full library's entries table."""
        return Row(self, i)

    def rows_with(self, elements) -> list[Row]:
        """The rows of the entries made of exactly these elements."""
        return [Row(self, i) for i in np.flatnonzero(self.select(exact=elements))]

    def cif_file(self, i) -> str:
        """Absolute path of entry i's CIF (cif_file): in the side folder for an added entry, else
        beside the library, from the zip its meta names (zip_places)."""
        rel = self.value("cif_path", i)
        if self.ids[i] in self.added:
            return cif_file(added_folder(self.path), rel)
        return cif_file(self.folder, rel, zip_places(self.folder, self.meta.get("cif_zip") or CIF_ZIP))

    def uniaxial(self) -> np.ndarray:
        """Which entries are flagged uniaxial (a boolean array)."""
        return (self.flags & F_UNIAXIAL) != 0

    def organic(self) -> np.ndarray:
        """Which entries are flagged organic (a boolean array)."""
        return (self.flags & F_ORGANIC) != 0

    # ---- lines ------------------------------------------------------------
    def line_index(self, idx) -> np.ndarray:
        """Line indices of the entries idx, one entry after another."""
        idx = np.asarray(idx, np.int64)
        n = self.n_lines[idx]
        if not n.sum():
            return np.zeros(0, np.int64)
        starts = np.repeat(self.off[idx] - np.concatenate([[0], np.cumsum(n)[:-1]]), n)
        return starts + np.arange(n.sum())

    def d_of(self, li) -> np.ndarray:
        """The d spacings (A) of lines li."""
        return 1.0 / (self.q[li].astype(np.float64) * QSTEP)

    def i0_of(self, li) -> np.ndarray:
        """The relative intensities of lines li, 1 the strongest."""
        return 10.0 ** (-self.icode[li].astype(np.float64) * (LOG_DECADES / 255.0))

    def l_of(self, i) -> np.ndarray | None:
        """l of each line of entry i (hkl's, or the uniaxial l values), or None."""
        a, b = self.off[i], self.off[i + 1]
        if self.hkl is not None:
            return self.hkl[a:b, 2].astype(np.float64)
        if self.l_uni is not None and self.l_off[i] >= 0:
            s = self.l_off[i]
            return self.l_uni[s:s + (b - a)].astype(np.float64)
        return None

    def entry_lines(self, i):
        """(d, I0, hkl strings or None) of entry i, d descending."""
        li = np.arange(self.off[i], self.off[i + 1])
        hkl = None
        if self.hkl is not None:
            hkl = [f"{h} {k} {l}" for h, k, l in self.hkl[li]]
        return self.d_of(li), self.i0_of(li), hkl

    # ---- chemistry --------------------------------------------------------
    def select(self, elements=None, require=None, exact=None) -> np.ndarray:
        """Boolean mask of entries made only of `elements` (when given), containing every one of
        `require`, and made of exactly the elements `exact` (when given). Entries with no
        recognised element match only when no elements are given."""
        e0, e1 = self.emask[:, 0], self.emask[:, 1]
        ok = np.ones(self.n, bool)
        if elements:
            m = element_mask(elements)
            ok &= ((e0 & ~m[0]) == 0) & ((e1 & ~m[1]) == 0) & ((e0 | e1) != 0)
        if require:
            m = element_mask(require)
            ok &= ((e0 & m[0]) == m[0]) & ((e1 & m[1]) == m[1])
        if exact:
            m = element_mask(exact)
            ok &= (e0 == m[0]) & (e1 == m[1])
        return ok

    def n_elements(self) -> np.ndarray:
        """Number of distinct elements of each entry."""
        out = np.zeros(self.n, np.int64)
        for w in (0, 1):
            v = self.emask[:, w].copy()
            while v.any():
                out += (v & np.uint64(1)).astype(np.int64)
                v >>= np.uint64(1)
        return out

    def describe(self) -> str:
        """One line: the file's name, its entries and lines, and the limits it was made with."""
        m = self.meta
        return (f"compressed library {os.path.basename(self.path)}: {self.n} entries "
                f"({int(self.organic().sum())} organic), {int(self.n_lines.sum())} lines, "
                f"<= {m.get('k')} lines an entry, d >= {m.get('dmin')} A, hkl {m.get('hkl')}"
                + (f"; {len(self.added)} added here" if self.added else ""))
