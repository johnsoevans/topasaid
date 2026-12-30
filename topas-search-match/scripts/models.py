#!/usr/bin/env python
"""
models.py -- the TOPAS models of verify.py, as .inp text.

Every model is the verification template (templates/verify_template.inp, made
once with /topasaid-build) filled in:
  * the xdd's data file, start_X (2 deg below the first library reflection,
    the start_X rule of topas-inp-writer's references/27) and finish_X;
  * per phase, the structure lines from topas-inp-writer's
    cif_to_str.convert(refine=True), atoms fixed, ADPs rewritten to the
    template's ADP answer ('ADP: fixed' or 'ADP: shared NAME', or the beq of
    its placeholder site);
  * every other line of the template's placeholder str, with the parameter
    names it declares suffixed by the entry id;
  * phase_name = the library file stem; Rietveld_Plot_Pattern and every phase's
    plot macro call (Rietveld_Plot_*, or the older RP_*) write one <model>.riet.
Each .inp is checked with check_inp_syntax.py.

The text transforms (keep_phases, fix_all_but_scale, append_phase, compose)
make run_variants variants of a model; they work on .inp or .out text.
"""
from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np

import smcommon as sm
import cif_to_str                 # topas-inp-writer
from topas_install import read_topas_text, topas_path, write_inp   # topas-inp-writer

SCREEN_FINISH = sm.threshold("SCREEN_FINISH")   # Thresholds table, search-match-conventions.md

STRUCT_RE = re.compile(r"^\s*(phase_name|a|b|c|al|be|ga|space_group|site|volume)\b")
STR_START = re.compile(r"^\s*str\b")
BLOCK_END = re.compile(r"^\s*(str|for\s+strs|hkl_Is|xo_Is|d_Is|xdd)\b")
FUNCS = {"Get", "Cos", "Sin", "Tan", "Rad", "Deg", "Sqrt", "Exp", "Ln", "Min", "Max", "Abs",
         "If", "Val", "Error", "ArcSin", "ArcCos", "ArcTan", "Sign", "Mod", "Round", "Out",
         "Out_String", "Th", "Lam", "Pi", "X", "D_spacing"}
# the plot macros, new names and the older RP_ synonyms
PLOT_MACRO = r"(?:Rietveld_Plot|RP)_"
PLOT_PHASE_CALL = re.compile(r'(' + PLOT_MACRO + r'(?:Phase|Cell|Str|hkl))\(\s*"[^"]*"\s*\)')
PLOT_PATTERN_CALL = re.compile(r'(' + PLOT_MACRO + r'Pattern)\(\s*"([^"]*)"\s*\)')


# ==========================================================================
# Template
# ==========================================================================
class Template:
    """The verification template: its text split at the placeholder str, and the names in that block to rename
    for each phase."""
    def __init__(self, path: Path = sm.TEMPLATE):
        if not path.exists():
            raise SystemExit(f"No verification template at {path}. Make it once with /topasaid-build "
                             "and save it there (SKILL.md, Setup).")
        self.path = path
        self.text = read_topas_text(path)          # UTF-8 or the Windows code page
        self.provisional = "PROVISIONAL" in self.text
        lines = self.text.splitlines()
        i0 = next((i for i, ln in enumerate(lines) if STR_START.match(ln)), None)
        if i0 is None:
            raise SystemExit("The template has no placeholder str.")
        i1 = next((i for i in range(i0 + 1, len(lines)) if BLOCK_END.match(lines[i])), len(lines))
        self.pre, self.block, self.post = lines[:i0], lines[i0 + 1:i1], lines[i1:]
        self.kept = [ln for ln in self.block
                     if ln.strip() and not ln.strip().startswith("'") and not STRUCT_RE.match(ln)]
        outside = "\n".join(self.pre + self.post)
        self.names = sorted(n for n in self._declared(self.kept)
                            if not re.search(rf"\b{re.escape(n)}\b", outside))
        self.adp_mode, self.adp_name = self._adp()
        self.slits = sm.template_slits(path)
        # the size parameter: a declared name used on a lor_fwhm / CS_L line
        size_lines = [ln for ln in self.kept if re.search(r"lor_fwhm|CS_L", ln)]
        self.size_name = next((n for n in self.names
                               if any(re.search(rf"\b{re.escape(n)}\b", ln) for ln in size_lines)), None)
        # the strain parameter: a declared name used on a gauss_fwhm / Strain_G line (optional)
        strain_lines = [ln for ln in self.kept if re.search(r"gauss_fwhm|Strain_G", ln)]
        self.strain_name = next((n for n in self.names if n != self.size_name and
                                 any(re.search(rf"\b{re.escape(n)}\b", ln) for ln in strain_lines)), None)

    @staticmethod
    def _declared(lines):
        """The parameter names declared in lines, to be made different for each phase."""
        names = set()
        for ln in lines:
            code = ln.split("'")[0]
            for m in re.finditer(r"\b(?:prm|local)\s+!?([A-Za-z_]\w*)", code):
                names.add(m.group(1))
            head = code.split("=")[0]
            for m in re.finditer(r"\b([A-Za-z_]\w*)\s*\(([^()]*)\)", head):
                if m.group(1) in FUNCS or re.match(PLOT_MACRO, m.group(1)):
                    continue
                for arg in m.group(2).split(","):
                    a = arg.strip()
                    if re.fullmatch(r"!?[A-Za-z_]\w*", a) and a.lstrip("!") not in FUNCS:
                        names.add(a.lstrip("!"))
            m = re.match(r"^\s*[a-z_]\w*\s+!?([A-Za-z_]\w*)\s+[-+]?\d", code)
            if m:
                names.add(m.group(1))
        return names

    def _adp(self):
        """How the template treats ADPs: ('fixed', None) or ('shared', the parameter's name)."""
        m = re.search(r"'[ \t]*ADP:[ \t]*(fixed|shared)[ \t]*([A-Za-z_]\w*)?", self.text)
        if m:
            return m.group(1), (m.group(2) if m.group(1) == "shared" else None)
        site = next((ln for ln in self.block if re.match(r"^\s*site\b", ln)), "")
        m = re.search(r"\bbeq\s*=\s*([A-Za-z_]\w*)\s*;", site)
        if m:
            return "shared", m.group(1)
        return "fixed", None

    def phase_lines(self, suffix: str, riet: str) -> list[str]:
        """The placeholder's lines for one phase: names given _suffix, the plot macro writing to riet."""
        out = []
        for ln in self.kept:
            parts = re.split(r'("[^"]*")', ln)
            for i in range(0, len(parts), 2):
                for n in self.names:
                    parts[i] = re.sub(rf"\b{re.escape(n)}\b", f"{n}_{suffix}", parts[i])
            ln = "".join(parts)
            ln = PLOT_PHASE_CALL.sub(lambda m: f'{m.group(1)}("{riet}")', ln)
            out.append("      " + ln.strip())
        return out


# ==========================================================================
# Phases and models
# ==========================================================================
def phase_block(entry: dict, tmpl: Template, riet: str) -> str:
    """The entry's str block; its plot macro writes to riet, the model's Rietveld_Plot_Pattern file."""
    # refine=True: '@' on the free cell parameters only; coordinates and ADPs come without '@'
    # (cif_to_str's refine_atoms is off). The '@' removal below is kept for an older
    # topas-inp-writer whose cif_to_str flagged them always.
    text, warns = cif_to_str.convert(entry["cif_path"], refine=True)
    lines = [ln for ln in text.splitlines()[1:] if ln.strip()]
    struct = []
    for ln in lines:
        if re.match(r"^\s*site\b", ln):
            ln = re.sub(r"'.*$", "", ln)
            ln = re.sub(r"\b([xyz])\s+@\s+", r"\1 ", ln)                    # atoms fixed
            if tmpl.adp_mode == "shared":
                ln = re.sub(r"\s(beq|u11|u22|u33|u12|u13|u23)\b.*$", "", ln) + f"  beq = {tmpl.adp_name};"
            else:                                                            # fixed at the CIF value
                ln = re.sub(r"\b(beq|u11|u22|u33|u12|u13|u23)\s+@\s+", r"\1 ", ln)
                ln = re.sub(r"\s+min\s+[-\d.eE+]+\s+max\s+[-\d.eE+]+", "", ln)
        struct.append("      " + ln.strip())
    seed = entry.get("cell_seed")
    if seed:                     # the screen's wide-cell match: start from its cell
        struct = [seed_cell(ln, seed) for ln in struct]
    return "\n".join(["   str", f'      phase_name "{entry["stem"]}"'] + struct
                     + tmpl.phase_lines(entry["entry_id"], riet))


CELL_LINE = re.compile(r"^(\s*)(a|b|c)(\s+@?\s*)([-\d.eE+]+)(.*)$")


def seed_cell(line, seed):
    """Scale a refined a / b / c line by the seed (fractions: a by seed['a'], b by seed['b'] when
    given, else seed['a'], c by seed['c'])."""
    m = CELL_LINE.match(line)
    if not m:
        return line
    f = seed["c"] if m.group(2) == "c" else seed.get("b", seed["a"]) if m.group(2) == "b" else seed["a"]
    return f"{m.group(1)}{m.group(2)}{m.group(3)}{float(m.group(4)) * (1 + f):.5f}{m.group(5)}"


def refined_values(text, stem):
    """{'a': .., 'b': .., 'c': .., 'al': .., 'be': .., 'ga': .., <prm name>: ..} refined in one str of
    a run's .out (values without esd); {} if the phase is not there."""
    for name, s, e in str_blocks(text):
        if name != stem:
            continue
        vals = {}
        for m in re.finditer(r"^\s*(a|b|c|al|be|ga)\s+@\s*([-\d.eE+]+)", text[s:e], re.M):
            vals[m.group(1)] = float(m.group(2))
        for m in re.finditer(r"\b(?:prm|local)\s+!?([A-Za-z_]\w*)\s+([-\d.eE+]+)", text[s:e]):
            vals[m.group(1)] = float(m.group(2))
        return vals
    return {}


def apply_values(block, vals):
    """Put refined values (refined_values) into a str block: cell lines and prm/local values."""
    def cell(m):
        k = m.group(2)
        return f"{m.group(1)}{k}{m.group(3)}{vals[k]:.6g}{m.group(5)}" if k in vals else m.group(0)
    block = re.sub(r"^(\s*)(a|b|c|al|be|ga)(\s+@\s*)([-\d.eE+]+)(.*)$", cell, block, flags=re.M)

    def prm(m):
        return f"{m.group(1)}{m.group(2)} {vals[m.group(2)]:.6g}" if m.group(2) in vals else m.group(0)
    return re.sub(r"(\b(?:prm|local)\s+!?)([A-Za-z_]\w*)\s+([-\d.eE+]+)", prm, block)


def first_reflection_tth(conn, eids, lam):
    """The lowest 2theta at which any of the entries has a reflection, or None."""
    import library as L
    ds = [ref["d"].max() for e in eids if (ref := L.entry_reflections(conn, e)) is not None]
    dmax = float(max(ds)) if ds else None
    return float(sm.d_to_tth(dmax, lam)) if dmax else None


def build_model(tmpl: Template, data: Path, entries: list, rundir: Path, name: str, conn,
                lam: float, finish_x=SCREEN_FINISH) -> Path:
    """Write <rundir>/<name>.inp from the template and check it."""
    rundir.mkdir(parents=True, exist_ok=True)
    riet = topas_path(rundir / f"{name}.riet")
    first = first_reflection_tth(conn, [e["entry_id"] for e in entries], lam)
    start_x = math.floor(first - 2) if first else None      # start-X rule in references/27
    pre = []
    for ln in tmpl.pre:
        if re.match(r"^\s*xdd\b", ln):
            ln = re.sub(r"^(\s*xdd\s+)(\"[^\"]*\"|\S+)", lambda m: f'{m.group(1)}"{topas_path(data)}"', ln)
        elif re.match(r"^\s*start_X\b", ln):
            if start_x is None:
                continue
            ln = re.sub(r"start_X\s+\S+", f"start_X {start_x}", ln)
        elif re.match(r"^\s*finish_X\b", ln):
            if finish_x is None:
                continue
            ln = re.sub(r"finish_X\s+\S+", f"finish_X {finish_x:g}", ln)
        ln = PLOT_PATTERN_CALL.sub(lambda m: f'{m.group(1)}("{riet}")', ln)
        pre.append(ln)
    body = "\n".join(pre) + "\n" + "\n\n".join(phase_block(e, tmpl, riet) for e in entries) \
        + "\n\n" + "\n".join(tmpl.post) + "\n"
    path = rundir / f"{name}.inp"
    write_inp(path, body)                        # the code page: TOPAS does not read UTF-8
    chk = sm.check_syntax([path]).get(str(path.resolve()))
    if chk and chk[0] == "FAIL":
        raise SystemExit(f"check_inp_syntax FAIL on {path}:\n  " + "\n  ".join(chk[1]))
    return path


# ==========================================================================
# Text transforms (run_variants variants)
# ==========================================================================
def str_blocks(text):
    """[(phase_name, start, end)] of each str block in .inp/.out text."""
    lines = text.splitlines(keepends=True)
    offs = np.cumsum([0] + [len(l) for l in lines])
    out, i = [], 0
    while i < len(lines):
        if STR_START.match(lines[i]):
            j = i + 1
            while j < len(lines) and not BLOCK_END.match(lines[j]):
                j += 1
            m = re.search(r'phase_name\s+"([^"]+)"', "".join(lines[i:j]))
            out.append((m.group(1) if m else None, int(offs[i]), int(offs[j])))
            i = j
        else:
            i += 1
    return out


def keep_phases(stems):
    """A transform (text to text) that removes every str block but those named."""
    stems = set(stems)
    def tf(text):
        for name, s, e in reversed(str_blocks(text)):
            if name not in stems:
                text = text[:s] + text[e:]
        return text
    return tf


def fix_all_but_scale(stem):
    """Trial form of one phase: cell, size and every other parameter fixed;
    only its scale (and so its weight percent) refines."""
    def tf(text):
        for name, s, e in str_blocks(text):
            if name == stem:
                blk = text[s:e]
                blk = re.sub(r"^(\s*(?:a|b|c|al|be|ga)\s+)@\s*", r"\1", blk, flags=re.M)
                blk = re.sub(r"\b(prm|local)\s+(?!!)([A-Za-z_]\w*)", r"\1 !\2", blk)
                return text[:s] + blk + text[e:]
        return text
    return tf


def trial_form(stem, cell_range):
    """Add-a-phase trial form of one phase: its scale refines, and its refined cell lengths
    (and angles) within +-cell_range of their start; size and every other parameter fixed."""
    # "   a @  10.1391`_0.0003 min 9 max 11 ..." -> lead, value; any esd and old limits dropped
    cell_re = re.compile(r"^(\s*(?:a|b|c|al|be|ga)\s+)@\s*([-\d.eE+]+)\S*(?:\s+min\s+\S+\s+max\s+\S+)?(.*)$", re.M)

    def bound(m):
        v = float(m.group(2))
        lo, hi = sorted((v * (1 - cell_range), v * (1 + cell_range)))
        return f"{m.group(1)}@ {v:.6g} min {lo:.6g} max {hi:.6g}{m.group(3)}"

    def tf(text):
        for name, s, e in str_blocks(text):
            if name == stem:
                blk = text[s:e]
                blk = re.sub(r"\b(prm|local)\s+(?!!)([A-Za-z_]\w*)", r"\1 !\2", blk)
                blk = cell_re.sub(bound, blk)
                return text[:s] + blk + text[e:]
        return text
    return tf


def append_phase(block):
    """A transform that adds a str block after the last one."""
    def tf(text):
        blocks = str_blocks(text)
        at = blocks[-1][2] if blocks else len(text)
        return text[:at] + block + "\n\n" + text[at:]
    return tf


def compose(*fs):
    """One transform that applies fs in turn."""
    def tf(text):
        for f in fs:
            text = f(text)
        return text
    return tf


def set_scales(text, scales: dict):
    """text with the refined scales of the phases in scales ({name: value}) set."""
    for name, s, e in reversed(str_blocks(text)):
        if name in scales:
            blk = re.sub(r"(\bscale\s+@\s*)[-\d.eE+]+", lambda m: f"{m.group(1)}{scales[name]:.6g}", text[s:e])
            text = text[:s] + blk + text[e:]
    return text


def riet_of(text):
    """The .riet file named by Rietveld_Plot_Pattern (or RP_Pattern) in an .inp/.out, or None."""
    m = PLOT_PATTERN_CALL.search(text)
    return Path(m.group(2)) if m and m.group(2) else None
