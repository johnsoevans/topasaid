"""smcommon.py -- shared helpers for topas-search-match.

Locates topas-inp-writer's scripts and puts them on sys.path; reads the
Thresholds table of references/search-match-conventions.md; runs tc.exe with
a timeout; builds file stems; loads the instrument (instrument.toml, or the
file named by $TOPAS_SEARCH_INSTRUMENT). No crystallography,
background, peak-search or CIF-to-str code lives here: that all comes from
topas-inp-writer.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tomllib
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent.parent


def _find_tiw() -> Path:
    """topas-inp-writer's scripts folder: $TOPAS_INP_WRITER_DIR, a sibling
    skill folder, or ~/.claude/skills/topas-inp-writer."""
    cands = []
    if os.environ.get("TOPAS_INP_WRITER_DIR"):
        cands.append(Path(os.environ["TOPAS_INP_WRITER_DIR"]))
    cands += [SKILL_DIR.parent / "topas-inp-writer",
              Path.home() / ".claude" / "skills" / "topas-inp-writer"]
    for c in cands:
        if (c / "scripts" / "cif_to_str.py").exists():
            return c
    raise SystemExit("Cannot find the topas-inp-writer skill. Set TOPAS_INP_WRITER_DIR "
                     "to its folder (the one holding scripts/cif_to_str.py).")


TIW_DIR = _find_tiw()
TIW_SCRIPTS = TIW_DIR / "scripts"
if str(TIW_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(TIW_SCRIPTS))

import topas_install  # noqa: E402  (topas-inp-writer)
import pxrd_compressed as PC  # noqa: E402  (topas-inp-writer)

TC_TIMEOUT = 600          # default seconds for one tc.exe run
DB_NAME = "pxrd_library.sqlite"   # inside the library folder (pxrd_library/ by convention)
# compress_library.py's output is for the screen, the plotter and for adding entries (write_target)
COMPRESSED_ONLY = ("of the library.py commands, only fetch and process (and import_cifs.py) work on a "
                   "compressed library; the others need a full library "
                   "(" + DB_NAME + " and its folder). The entries added to a compressed library are in a "
                   "full library of their own, the folder FILE_added beside it")


CONVENTIONS = SKILL_DIR / "references" / "search-match-conventions.md"


def cif_file(lib, rel) -> Path:
    """Absolute path of a CIF of a full library, extracted from its zip if need be
    (pxrd_compressed.cif_file)."""
    return Path(PC.cif_file(lib, rel))


def read_ids(path) -> set:
    """The entry ids in a file: the first word of each line, # starting a comment; none without a file."""
    out = set()
    for line in Path(path).read_text(encoding="utf-8").splitlines() if path else ():
        s = line.split("#")[0].strip()
        if s:
            out.add(s.split()[0].split(",")[0])
    return out


_NUMBER = re.compile(r"-?\d*\.?\d+(?:[eE][-+]?\d+)?")


def thermal_in_cif(text):
    """Whether a CIF's text gives any atom a thermal parameter (U or B) above zero."""
    for loop in re.split(r"(?m)^\s*loop_", text):
        head = re.findall(r"(?m)^\s*(_atom_site_\S+)", loop)
        cols = [i for i, h in enumerate(head) if re.search(r"_(U|B)_(iso|equiv|11)|aniso_(U|B)_11", h)]
        for ln in loop.splitlines() if cols else ():
            w = ln.split()
            if len(w) == len(head) and not w[0].startswith("_") \
                    and any((m := _NUMBER.match(w[i])) and float(m[0]) > 0 for i in cols):
                return True
    return False


# --------------------------------------------------------------------------
# Thresholds
# --------------------------------------------------------------------------
_THRESHOLDS: dict | None = None


def thresholds() -> dict:
    """{NAME: value} from the '## Thresholds' table of
    references/search-match-conventions.md (rows '| `NAME` | value | ...').
    A value without '.' or 'e' is an int, otherwise a float. Read once."""
    global _THRESHOLDS
    if _THRESHOLDS is None:
        try:
            text = CONVENTIONS.read_text(encoding="utf-8")
        except OSError as e:
            raise SystemExit(f"Cannot read the thresholds: {e}")
        part = text.split("## Thresholds", 1)
        if len(part) < 2:
            raise SystemExit(f"No '## Thresholds' section in {CONVENTIONS}")
        vals = {}
        for name, v in re.findall(r"^\|\s*`(\w+)`\s*\|\s*([-+0-9.eE]+)\s*\|", part[1], re.M):
            vals[name] = float(v) if re.search(r"[.eE]", v) else int(v)
        _THRESHOLDS = vals
    return _THRESHOLDS


def threshold(name: str):
    """One value of the Thresholds table; a clear error if the row is missing."""
    t = thresholds()
    if name not in t:
        raise SystemExit(f"Threshold {name} is missing from the Thresholds table in {CONVENTIONS}")
    return t[name]


# --------------------------------------------------------------------------
# Library folder
# --------------------------------------------------------------------------
# The user's library: --lib, else $TOPAS_SEARCH_LIB, else this folder in the user's home (never
# inside the skill, which an update replaces). The same default is in topas-inp-writer's
# plot_library.py and topasaid_wizard.py.
DEFAULT_LIB = Path.home() / "topasaid" / "pxrd_library"


def plotter_default() -> str:
    """The default library saved by the TopasAId plotter (Set as default, Download database), or '' when
    there is none or it has gone. The file and key are plot_library.py's USER_DEFAULTS, LIB_DEFAULT_KEY."""
    try:
        p = json.loads((Path.home() / ".topas_rplot_defaults.json").read_text(encoding="utf-8")).get("lib_dir_default")
        return p if p and Path(p).exists() else ""
    except (OSError, ValueError, AttributeError, TypeError):
        return ""


def lib_dir(arg: str | None, work: bool = True, saved: bool = False) -> Path:
    """The library given (--lib, else $TOPAS_SEARCH_LIB, else with saved the plotter's default, else
    DEFAULT_LIB), resolved: a folder, or
    a .sqlite file. The full library's own file (DB_NAME) gives its folder; a compressed library's
    file stays a file. saved: for the screen, which only reads; adding entries never picks the plotter's
    default by itself. work: make the
    build's work folders (cif/, str/, batches/, sticks/) in a folder, for library.py and
    import_cifs.py; the screen only reads, so it passes False."""
    p = arg or os.environ.get("TOPAS_SEARCH_LIB", "").strip() or (saved and plotter_default()) or str(DEFAULT_LIB)
    d = Path(p).resolve()
    if d.is_file() and d.name == DB_NAME:
        d = d.parent
    if work and not d.is_file():
        for sub in ("cif", "str", "batches", "sticks"):
            (d / sub).mkdir(parents=True, exist_ok=True)
    return d


def write_target(arg: str | None) -> tuple[Path, Path | None]:
    """Where to add entries: (full library folder to work in, compressed file to update or None).
    The kind is read from the file's contents (PC.resolve), not its name.
    A full library is its own folder. A compressed one keeps too little to import into (no file
    hashes, failures, searches or full reflection lists), so new entries go through the usual code
    into a small full library in its side folder (PC.added_folder), and compress_library.add then
    copies them into the file. That folder is kept: it stops anything being fetched twice, and
    the additions can be put back when the compressed file is rebuilt.
    Where there is no library yet, a full one is started in the folder."""
    p = lib_dir(arg, work=False)
    try:
        path, kind = PC.resolve(p)
    except ValueError as e:
        if p.is_file() or p.suffix.lower() == ".sqlite" or any(p.glob("*.sqlite")):
            raise SystemExit(f"Cannot add to {p}: {e}")
        return lib_dir(arg), None
    path = Path(path)
    if kind == "compressed":
        return lib_dir(PC.added_folder(path)), path
    if path.name != DB_NAME:
        raise SystemExit(f"{path}: a full library's file must be called {DB_NAME}")
    return lib_dir(path), None


# --------------------------------------------------------------------------
# Formulas and names
# --------------------------------------------------------------------------
# The IUPAC 2005 element sequence (Red Book, Table VI), most electropositive first: the order of
# the elements in an entry's name. Identical to pymatgen's Element.iupac_ordering (ascending),
# with D placed after H.
IUPAC_SEQUENCE = (
    "Rn Xe Kr Ar Ne He Fr Cs Rb K Na Li Ra Ba Sr Ca Mg Be "
    "Lr No Md Fm Es Cf Bk Cm Am Pu Np U Pa Th Ac Lu Yb Tm Er Ho Dy Tb Gd Eu Sm Pm Nd Pr Ce La "
    "Y Sc Hf Zr Ti Ta Nb V W Mo Cr Re Tc Mn Os Ru Fe Ir Rh Co Pt Pd Ni Au Ag Cu Hg Cd Zn "
    "Tl In Ga Al B Pb Sn Ge Si C Bi Sb As P N H D Po Te Se S O At I Br Cl F").split()
_IUPAC_RANK = {e: i for i, e in enumerate(IUPAC_SEQUENCE)}
NAME_MAX = 40     # longest formula part of a stem; longer ones are cut (few fractional formulas)
_TOKEN = re.compile(r"([A-Za-z]{1,2})([\d.]*)")      # one element and its count in a CIF sum


def _symbol(s: str) -> str:
    """An element symbol in its proper case ('TI' -> 'Ti')."""
    return s[0].upper() + s[1:].lower()


def parse_formula(formula: str | None) -> dict:
    """'Fe2 O3' / '- O2 Zn2 -' / 'O2 TI1' / 'Fe2O3' -> {element: count}.
    CIF sums separate elements by spaces, so each token is read on its own
    and its symbol case-normalised ('TI' -> 'Ti')."""
    out = {}
    f = (formula or "").replace("-", " ").strip()
    toks = f.split() if " " in f else re.findall(r"[A-Z][a-z]?[\d.]*", f)
    for tok in toks:
        m = _TOKEN.fullmatch(tok)
        if not m:
            continue
        el = _symbol(m.group(1))
        try:
            out[el] = out.get(el, 0.0) + (float(m.group(2)) if m.group(2) else 1.0)
        except ValueError:
            continue
    return out


def is_organic(formula: str | None) -> bool:
    """Heuristic: C and H present and fewer than 3 O per C (so carbonates and
    hydrated carbonates stay; molecular organics, acetates, oxalates go)."""
    f = parse_formula(formula)
    c = f.get("C", 0)
    return c > 0 and f.get("H", 0) > 0 and f.get("O", 0) < 3 * c


def fix_symbol_case(formula: str | None) -> str | None:
    """A CIF formula sum with each element symbol in its proper case ('O2 TI1' -> 'O2 Ti1').
    Only space-separated sums are touched; anything else is returned as it is."""
    if not formula or " " not in formula.strip():
        return formula
    toks = []
    for tok in formula.split():
        m = _TOKEN.fullmatch(tok)
        toks.append(_symbol(m.group(1)) + m.group(2) if m else tok)
    return " ".join(toks)


def _count_text(n: float) -> str:
    """1 -> '', 2.0 -> '2', 0.985 -> '0p985' (no dots: TOPAS cuts output names at the first one)."""
    if abs(n - 1) < 1e-9:
        return ""
    if abs(n - round(n)) < 1e-9:
        return str(int(round(n)))
    return f"{n:.6g}".replace(".", "p")


def formula_name(formula: str | None, z: float | None = None) -> str | None:
    """The formula part of an entry's name, from its formula sum and Z:
    1. Z = 1 (the formula is the whole cell) and whole-number counts: divide by their greatest
       common divisor ('O192 Si96' -> SiO2); otherwise the counts stay as the CIF gives them;
    2. order: Hill (C, H, then alphabetical) for organics (is_organic), else the IUPAC sequence
       ('O3 W1' -> WO3, 'C1 Na2 O3' -> Na2CO3);
    3. a count of 1 is dropped, a decimal point is written 'p'.
    None when the formula is empty or holds a symbol that is not an element."""
    counts = parse_formula(formula)
    if not counts or any(e not in _IUPAC_RANK for e in counts):
        return None
    if z is not None and abs(z - 1) < 1e-9 and all(abs(n - round(n)) < 1e-9 for n in counts.values()):
        g = 0
        for n in counts.values():
            g = math.gcd(g, int(round(n)))
        if g > 1:
            counts = {e: n / g for e, n in counts.items()}
    if is_organic(formula):
        order = sorted(counts, key=lambda e: (e != "C", e != "H", e))
    else:
        order = sorted(counts, key=lambda e: _IUPAC_RANK[e])
    return "".join(e + _count_text(counts[e]) for e in order)


def formula_tag(formula: str | None, z: float | None = None) -> str:
    """The formula part of a file stem: formula_name, cut to NAME_MAX characters. A formula that
    formula_name cannot read keeps the old form: its letters and digits, '.' written 'p'."""
    if not formula:
        return "noformula"
    name = formula_name(formula, z)
    if name is None:
        name = re.sub(r"[^A-Za-z0-9_]", "", formula.replace(" ", "").replace(".", "p"))
    return name[:NAME_MAX] or "noformula"


def file_stem(entry_id: str, formula: str | None, z: float | None = None) -> str:
    """An entry's file stem and phase_name: '<entry id>_<formula_tag>'."""
    return f"{entry_id}_{formula_tag(formula, z)}"


def sha256_bytes(b: bytes) -> str:
    """The SHA-256 of b, as hex."""
    return hashlib.sha256(b).hexdigest()


# --------------------------------------------------------------------------
# tc.exe
# --------------------------------------------------------------------------
class TcResult:
    """What a TOPAS run gave: ok, the .out file's path, the text it printed, and error (a message)."""
    def __init__(self, ok, out_path, stdout, error=None):
        self.ok, self.out_path, self.stdout, self.error = ok, out_path, stdout, error

    def tail(self, n=6):
        """The last n lines TOPAS printed, on one line."""
        return " | ".join((self.stdout or "").strip().splitlines()[-n:])


def run_tc(inp: Path, timeout: float = TC_TIMEOUT) -> TcResult:
    """Run tc.exe on an absolute .inp path, serially, with a timeout.
    A timeout is a failure. The .out must exist and be newer than the start."""
    inp = Path(inp).resolve()
    if "." in inp.stem:
        raise ValueError(f"generated .inp name contains a dot: {inp.name}")
    tc = topas_install.find_tc("topas-search-match runs TOPAS to simulate and verify.")
    out = inp.with_suffix(".out")
    if out.exists():
        out.unlink()
    try:
        p = subprocess.run([tc, str(inp)], capture_output=True, text=True,
                           env=topas_install.tc_env(tc), cwd=str(inp.parent),
                           timeout=timeout)
    except subprocess.TimeoutExpired:
        return TcResult(False, out, "", f"tc.exe timed out after {timeout} s")
    text = (p.stdout or "") + (p.stderr or "")
    if "single instance" in text.lower():
        return TcResult(False, out, text, "another TOPAS run is in progress (single-instance)")
    if not out.exists():
        return TcResult(False, out, text, "tc.exe wrote no .out")
    return TcResult(True, out, text)


def check_syntax(paths) -> dict:
    """Run topas-inp-writer's check_inp_syntax.py on all paths in one call.
    Returns {path: (status, issue_lines)}."""
    paths = [str(Path(p).resolve()) for p in paths]
    if not paths:
        return {}
    p = subprocess.run([sys.executable, str(TIW_SCRIPTS / "check_inp_syntax.py"), *paths],
                       capture_output=True, text=True, timeout=600)
    res, cur = {}, None
    for line in (p.stdout or "").splitlines():
        m = re.match(r"=== (.*) \[(\w+)\] ===", line)
        if m:
            cur = str(Path(m.group(1)).resolve())
            res[cur] = [m.group(2), []]
        elif cur and line.strip() and "No issues found" not in line:
            res[cur][1].append(line.strip())
    return {k: tuple(v) for k, v in res.items()}


# --------------------------------------------------------------------------
# Instrument
# --------------------------------------------------------------------------
def _lam_lines(emission: str):
    """Emission lines (la, lo) from the install's .lam file named by a
    Load_Lam-style macro, e.g. CuKa2_analyt(0.0001) -> lam/cuka2_analyt.lam,
    or from an inline 'la .. lo ..' string."""
    inline = re.findall(r"la\s+([\d.]+)\s+lo\s+([\d.]+)", emission)
    if inline:
        return [(float(a), float(b)) for a, b in inline]
    m = re.match(r"\s*(\w+)\s*\(", emission)
    if not m:
        raise ValueError(f"cannot read the emission line from {emission!r}")
    root, found = topas_install.get_topas_dir()
    if not found:
        raise SystemExit("TOPAS_DIR is not set: needed to read the emission profile.")
    lam = Path(root) / "lam" / (m.group(1).lower() + ".lam")
    txt = re.sub(r"'[^\n]*", "", lam.read_text(errors="replace"))
    lines = [(float(a), float(b)) for a, b in re.findall(r"la\s+([\d.]+)\s+lo\s+([\d.]+)", txt)]
    # the table form: Lam_recs { la lo lh [lg] ... }, one line per row
    for block in re.findall(r"Lam_recs\s*\{([^}]*)\}", txt):
        for row in block.splitlines():
            v = row.split()
            if len(v) >= 2:
                lines.append((float(v[0]), float(v[1])))
    if not lines:
        raise SystemExit(f"no emission lines read from {lam}")
    return lines


def template_slits(template: Path) -> str | None:
    """Slit mode answered in the verification template, if it exists."""
    if not template.exists():
        return None
    txt = re.sub(r"'[^\n]*", "", template.read_text(errors="replace"))
    return "variable" if re.search(r"\bVariable_Divergence", txt) else "fixed"


TEMPLATE = SKILL_DIR / "templates" / "verify_template.inp"


INSTRUMENT_ENV = "TOPAS_SEARCH_INSTRUMENT"


def instrument_file() -> Path:
    """The instrument file: $TOPAS_SEARCH_INSTRUMENT (another file laid out like
    instrument.toml, e.g. for synchrotron data) if set, else the skill's instrument.toml."""
    alt = os.environ.get(INSTRUMENT_ENV)
    return Path(alt) if alt else SKILL_DIR / "instrument.toml"


def instrument_entries() -> list[dict]:
    """The instrument entries of topas-inp-writer's instrument_descriptions.toml."""
    return tomllib.loads((TIW_SCRIPTS / "instrument_descriptions.toml").read_text()).get("instrument", [])


def load_instrument(entry_name: str | None = None, slits: str | None = None,
                    wavelength: float | None = None) -> dict:
    """The instrument a pattern was measured on. The peak shape, merge fraction and simulation
    range always come from the instrument file (instrument.toml, or $TOPAS_SEARCH_INSTRUMENT);
    the radiation, monochromator (LP) angle and offset correction come from an entry of
    topas-inp-writer's instrument_descriptions.toml: entry_name if given (the pattern's own
    instrument, e.g. "BB_CuKa1_Ge111_PSD Durham d8"), else the file's `entry`. entry_name may
    instead be the path of a .toml file laid out like instrument.toml: then everything,
    peak shape included, comes from that file (e.g. a synchrotron's narrow shape).
    slits: "fixed" or "variable" (default: the verification template's answer, else the file's
    slits_default). wavelength: for an entry with {wavelength} in its emission (Synchrotron);
    default the file's `wavelength`."""
    src = instrument_file()
    if entry_name and str(entry_name).lower().endswith(".toml"):
        src, entry_name = Path(entry_name), None
        if not src.exists():
            raise SystemExit(f"instrument file {src} not found")
    cfg = tomllib.loads(src.read_text(encoding="utf-8"))
    name = entry_name or cfg["entry"]
    entries = instrument_entries()
    entry = next((e for e in entries if e["name"] == name), None)
    if entry is None:
        raise SystemExit(f"instrument {name!r} is not in topas-inp-writer's instrument_descriptions.toml; "
                         "entries: " + ", ".join(repr(e["name"]) for e in entries))
    entry = dict(entry)
    if "{wavelength}" in entry["emission"]:          # e.g. "Synchrotron": the user gives λ
        lam = wavelength or (cfg.get("wavelength") if name == cfg["entry"] else None)
        if not lam:
            raise SystemExit(f"instrument {name!r} needs a wavelength (--wavelength, or wavelength = ... "
                             f"in {src})")
        entry["emission"] = entry["emission"].replace("{wavelength}", repr(float(lam)))
    lines = _lam_lines(entry["emission"])
    la, lo = max(lines)                       # strongest line = Ka1
    slits = slits or template_slits(TEMPLATE) or cfg["slits_default"]
    if slits not in ("fixed", "variable"):
        raise SystemExit(f"slits must be fixed or variable, not {slits!r}")
    t = cfg["tchz"]
    block = "\n".join([
        f"LP_Factor(!th2_monochromator, {entry['lp_factor']})",
        entry["emission"],
        f"Simple_Axial_Model(!axial, {cfg['axial']})   ' {cfg['peak_shape_source']}",
    ] + (["Variable_Divergence_Intensity"] if slits == "variable" else []))
    tchz_line = (f"TCHZ_Peak_Type(!pku, {t['u']}, !pkv, {t['v']}, !pkw, {t['w']}, "
                 f"!pkz, {t['z']}, !pky, {t['y']}, !pkx, {t['x']})")
    inst = dict(
        name=entry["name"], block=block, tchz_line=tchz_line, tchz=t, axial=cfg["axial"],
        wavelength=lo, lam_lines=lines, lp_form="LP_Factor", mono_deg=float(entry["lp_factor"]),
        slits=slits, merge_fraction=float(cfg["merge_fraction"]),
        peak_shape_source=cfg["peak_shape_source"], emission=entry["emission"],
        offset_correction=entry.get("offset_correction", "height"),
        sim_min=cfg["sim_min"], sim_max=cfg["sim_max"], sim_step=cfg["sim_step"],
        file=str(src.resolve()),
    )
    inst["hash"] = sha256_bytes((block + tchz_line + repr(inst["merge_fraction"])).encode())[:16]
    return inst


def lp_factor(tth_deg, mono_deg: float, slits: str = "fixed"):
    """TOPAS's LP_Factor: (1 + cos^2(2θm) cos^2(2θ)) / (sin^2 θ cos θ),
    times sin θ for variable slits (Variable_Divergence_Intensity)."""
    import numpy as np
    th = np.radians(np.asarray(tth_deg, dtype=float) / 2)
    c2m = math.cos(math.radians(mono_deg)) ** 2
    lp = (1 + c2m * np.cos(2 * th) ** 2) / (np.sin(th) ** 2 * np.cos(th))
    if slits == "variable":
        lp = lp * np.sin(th)
    return lp


def tchz_fwhm(tth_deg, t: dict):
    """FWHM (deg) of a TCHZ peak: Thompson-Cox-Hastings combination of the
    Gaussian (U tan^2 + V tan + W + Z/cos^2) and Lorentzian (X tan + Y/cos)
    widths; a negative Gaussian variance is taken as zero."""
    import numpy as np
    th = np.radians(np.asarray(tth_deg, dtype=float) / 2)
    tan, cos = np.tan(th), np.cos(th)
    g = np.sqrt(np.maximum(t["u"] * tan * tan + t["v"] * tan + t["w"] + t["z"] / (cos * cos), 0))
    l = np.maximum(t["x"] * tan + t["y"] / cos, 0)
    # the TCH polynomial with products, not powers (called on every line of every grid point)
    g2, l2 = g * g, l * l
    return (g2 * g2 * g + 2.69269 * g2 * g2 * l + 2.42843 * g2 * g * l2
            + 4.47163 * g2 * l2 * l + 0.07842 * g * l2 * l2 + l2 * l2 * l) ** 0.2


def d_to_tth(d, lam):
    """2theta in degrees for spacings d at wavelength lam; NaN where there is no reflection."""
    import numpy as np
    s = lam / (2 * np.asarray(d, dtype=float))
    with np.errstate(invalid="ignore"):
        return np.where(s < 1, 2 * np.degrees(np.arcsin(np.clip(s, -1, 1))), np.nan)
