#!/usr/bin/env python
"""
scoring.py -- the Python screen: rank library entries against one observed pattern.

    scoring.py PATTERN [--lib LIB] [--elements Fe Ti O] [--require O] [--chemistry "Fe-[TM]-O n<=3 !Co"]
               [--out DIR] [--sample-t 293] [--shortlist 20] [--rounds 3] [--quick | --exact]

LIB is the full library (its folder, or its pxrd_library.sqlite) or a compressed one
(pxrd_library_compressed.sqlite from compress_library.py, or a folder holding only that file);
default $TOPAS_SEARCH_LIB, else the plotter's default library, else ~/topasaid/pxrd_library. verify.py takes either.

PATTERN is .xy, .xye or Bruker .raw (read by topas-inp-writer's
peak_search.load_pattern, with a timeout; a .raw is copied into the work
folder first, so nothing is written next to the data).

Steps:
  1. peaks: peak_search.search(), with Rachinger Ka2 stripping using the
     instrument's own Ka2/Ka1 doublet (none for Ka1-only data); observed peaks
     at the anode's Kb or W La position of a strong line are flagged as
     satellites and take no part in scoring;
  2. each entry's merged peaks are scored over a grid of specimen
     displacement (shift proportional to cos theta) and cell scale (+-0.5%,
     penalised): score_phase scores grid points in numpy arrays (grid_scores,
     peak widths and detection limits read from tables), coarse first and then
     the full grid around the best coarse points, and re-scores the best point
     exactly with the scalar _score_one, which gives every number reported;
     PARALLEL_MIN (1000) or more entries are scored in worker processes (Workers, same
     results);
     Entries that cannot matter are not scored at all: score_bounds gives every entry an
     upper bound on its score from cheap array passes (lines in reach of the peaks, lines
     surely absent, least unexplained area), and round 1 scores only what its first groups
     need (score_first), the later rounds and the wide-cell pass only what can reach their
     best score or resembles it (score_best). The results are the same as scoring every
     entry (BOUND = False does that). The quick screen (quick=True; the command line uses it
     above QUICK_AUTO candidates unless --exact) instead ranks the entries by an approximate
     score (quick_scores: each entry's strongest lines on a coarse grid, many entries per array
     pass) and scores only the highest (QUICK_FIRST, QUICK_LATER): faster on a large library,
     the same picks in every test so far, not guaranteed;
  3. look-alikes are grouped by peak-list similarity (one slot, ranked
     alternatives; representative = an entry the user flagged preferred,
     else, among the near-best, one whose CIF has thermal
     parameters, measured near the sample temperature);
  4. iterative residual subtraction (best group's peaks explained, everything
     re-scored on what is left), 3 rounds;
  5. wide-cell pass: if more than WIDE_TRIGGER of the peak area is still
     unexplained, up to 2 more rounds with the cell free over +-WIDE_CELL_RANGE
     (a and c apart for tetragonal/hexagonal/trigonal cells); a match carries
     its cell as cell_seed, which the TOPAS models start from. Not run when
     the coverage factor is on (WIDE_WITH_COVER), the default: a library with
     hkl refits the best cells each round instead (REFIT);
  6. main phase missing: if more than MAIN_MISSING_FRACTION is still
     unexplained, a warning, a cubic indexing of the unexplained peaks, and up
     to 5 structure-type analogues from other chemistries (suggestions only);
  7. shortlist of groups; high-pressure entries and solids of one gaseous
     element (O2, O3, N2, ...; --include-molecular keeps them) excluded and
     logged, high-temperature flagged; satellites reported, not counted.

The pattern's instrument (--instrument, --slits, --wavelength; SKILL.md "The instrument")
sets the Ka2 stripping, satellite lines, wavelength and LP intensities; the library's
merged peaks for it come from library.merged_for (stored for instrument.toml's entry, else
computed in memory).

Writes <out>/<stem>_screen.json (read by verify.py, which uses the same instrument) and
prints a table. The
weights and limits come from the Thresholds table of
references/search-match-conventions.md.

screen() is also called from topasaid_plotter (Score entries, Score+add): there
it takes the pattern as xy, only the listed entry_ids, sig_mult (the Find peaks
threshold instead of the default), rounds, write=False and readonly=True (nothing
written, the library opened read-only), and progress(stage, done, total), called
while entries are scored (every 10, or every batch of the workers) and grouped;
progress returning False stops the run (ScreenStopped).
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import sys
from pathlib import Path

import numpy as np

import smcommon as sm


def _ps():
    """topas-inp-writer's peak_search, imported when first needed: it loads scipy, which the
    worker processes (scoring only) never use, so they start faster."""
    import peak_search
    return peak_search

# Values from the Thresholds table of references/search-match-conventions.md
W_ABSENT = sm.threshold("W_ABSENT")
W_UNEXPLAINED = sm.threshold("W_UNEXPLAINED")
CELL_RANGE = sm.threshold("CELL_RANGE")
CELL_PENALTY = sm.threshold("CELL_PENALTY")
DISP_RANGE = sm.threshold("DISP_RANGE")
DETECT_MARGIN = sm.threshold("DETECT_MARGIN")
GROUP_SIMILARITY = sm.threshold("GROUP_SIMILARITY")
GROUP_SHIFT = sm.threshold("GROUP_SHIFT")
EXPLAINED_FRACTION = sm.threshold("EXPLAINED_FRACTION")
HIGH_PRESSURE_KPA = sm.threshold("HIGH_PRESSURE_KPA")
HIGH_T_K = sm.threshold("HIGH_T_K")
SIG_MULT = sm.threshold("SIG_MULT")
WIDE_TRIGGER = sm.threshold("WIDE_TRIGGER")
WIDE_CELL_RANGE = sm.threshold("WIDE_CELL_RANGE")
WIDE_MIN_HITS = sm.threshold("WIDE_MIN_HITS")
WIDE_MIN_SCORE = sm.threshold("WIDE_MIN_SCORE")
MAIN_MISSING_FRACTION = sm.threshold("MAIN_MISSING_FRACTION")
INDEX_TOL_DEG = sm.threshold("INDEX_TOL_DEG")
INDEX_MIN_FRACTION = sm.threshold("INDEX_MIN_FRACTION")
# elements that are gases at ambient: a library entry made of one of them alone (O2, O3, N2, ...)
# is a low-temperature molecular solid and cannot be in an ambient powder (excluded, logged)
GAS_ELEMENTS = {"H", "He", "N", "O", "F", "Ne", "Cl", "Ar", "Kr", "Xe", "Rn"}
# Satellite lines of a lab tube: the anode's Kb (anode found from its Ka1, within 0.3%) and W La
# from tube contamination, wavelengths in A (Ka1, Kb1)
ANODES = {"Cr": (2.28970, 2.08487), "Mn": (2.10182, 1.91021), "Fe": (1.93604, 1.75661),
          "Co": (1.78897, 1.62079), "Ni": (1.65791, 1.50014), "Cu": (1.540598, 1.39222),
          "Mo": (0.709319, 0.632288), "Ag": (0.559421, 0.497082)}
W_LA = 1.47642
FULL_LINES = 3      # lines matched for a full score; fewer scale it by n / FULL_LINES (1 or 2 lines are weak evidence)
FULL_LINES_WIDE = 5  # the same for a search with no chemistry over more than WIDE_SEARCH entries, where
WIDE_SEARCH = 500    # 3-line coincidences are common (benchmark 17 Dec 2026: false picks at 0.95 gone)
CHEM_COVER = sm.threshold("CHEM_COVER")  # the coverage exponent (NOCHEM_COVER) for searches with chemistry too
WIDE_WITH_COVER = False  # the wide-cell pass when the coverage factor is on: off (benchmark 25 Dec 2026,
                     # inorganic, chemistry: majors kept, false picks 20 -> 13; no chemistry: its 20 picks
                     # in 12 cases all false; one minor phase lost, Ti9O17 1.2 %)
ORGANIC_COLD = True  # organic entries measured below ORGANIC_COLD_K: the cell grid centred on the expected
ORGANIC_COLD_K = sm.threshold("ORGANIC_COLD_K")  # thermal expansion to the sample temperature (ORGANIC_ALPHA per K, isotropic) and each
ORGANIC_ALPHA = sm.threshold("ORGANIC_ALPHA")  # line's tolerance widened by 2 tan(theta) ORGANIC_SPREAD dT (radians) for the
ORGANIC_SPREAD = sm.threshold("ORGANIC_SPREAD")  # anisotropic part (organic expansion: 0-200 ppm/K per axis; 25 Dec 2026)
SLACK_CROWD = 1.0    # the crowd (peaks within 3 tolerances, which divides a hit's credit) counted over a
                     # window this many slacks wider: a hit in a wider window is likelier by chance
NOCHEM_COVER = sm.threshold("NOCHEM_COVER")  # the same searches: each score (when positive) times (share of the active peak area
                     # explained) ** this; 0 = off. A candidate's few strongest lines on weak peaks
                     # otherwise score ~0.95 while the strong peaks stay unexplained (organics, 25 Dec 2026)


def satellite_lines(lam):
    """{name: wavelength} of the satellites to flag for a primary wavelength lam (Ka1);
    none when lam is not a lab anode's Ka1 (e.g. synchrotron)."""
    out = {f"{a} Kb": kb for a, (ka1, kb) in ANODES.items() if abs(lam / ka1 - 1) < 0.003}
    if out:
        out["W La"] = W_LA
    return out


def ka2_doublet(lines):
    """(lam_ratio, i_ratio) of the Ka2/Ka1 doublet from the instrument's emission lines
    [(la, lo), ...], or None when there is no Ka2 to strip (Ka1-only data). Ka1 = lines
    within 0.1% of the strongest; Ka2 = lines 0.1-1% longer, at least 5% of Ka1.
    i_ratio is the usual Rachinger 0.5 for every anode (the emission files give
    0.46-0.54, and the screen's calibration was made with 0.5)."""
    la1, lo1 = max(lines)
    k1 = [(a, o) for a, o in lines if abs(o / lo1 - 1) < 0.001]
    k2 = [(a, o) for a, o in lines if 0.001 <= o / lo1 - 1 < 0.01]
    i1, i2 = sum(a for a, _ in k1), sum(a for a, _ in k2)
    if not k2 or i2 < 0.05 * i1:
        return None
    w1 = sum(a * o for a, o in k1) / i1
    w2 = sum(a * o for a, o in k2) / i2
    return w2 / w1, 0.5


# --------------------------------------------------------------------------
# Observed pattern
# --------------------------------------------------------------------------
def read_pattern(path: Path, work: Path, timeout=120):
    """(x, y) of a pattern file. A .raw is copied to work first, as TOPAS may be needed to read it."""
    path = Path(path).resolve()
    if path.suffix.lower() == ".raw":
        work.mkdir(parents=True, exist_ok=True)
        local = work / path.name
        if not local.exists():
            shutil.copy2(path, local)
        path = local
    ps = _ps()
    try:
        return ps.load_pattern(str(path), timeout=timeout)
    except getattr(ps, "PatternError", ()) as e:       # tc.exe missing or failed: an exit message
        raise SystemExit(str(e)) from None


class Observed:
    """The pattern as the screen sees it: its peaks (pos, net height, area), background and satellite lines.
    sig_mult: the peak search's threshold."""
    def __init__(self, x, y, lam, mono_deg, lines=None, sig_mult=None):
        self.sig = sig_mult or SIG_MULT
        self.full_lines = FULL_LINES     # the screen raises it for a wide search with no chemistry
        self.cover = 0.0                 # and sets this (NOCHEM_COVER): coverage exponent of the score
        self.x, self.y = np.asarray(x, float), np.asarray(y, float)
        self.step = float(np.median(np.diff(self.x)))
        # Ka2 stripping with the instrument's own doublet; none for Ka1-only data
        dbl = ka2_doublet(lines) if lines else None
        if dbl:
            cands, _, self.strip_from = _ps().search(self.x, self.y, rachinger=True, sig_mult=self.sig,
                                                  lam_ratio=dbl[0], i_ratio=dbl[1])
        else:
            cands, _, self.strip_from = _ps().search(self.x, self.y, sig_mult=self.sig)
        c = np.array(cands, dtype=float).reshape(-1, 4)
        self.pos, self.height, self.lbkg, self.area = c.T if len(c) else (np.zeros(0),) * 4
        self.net = np.maximum(self.height - self.lbkg, 1e-9)
        self.area = np.maximum(self.area, 1e-9)
        self.bkg = _ps().rolling_percentile_bkg(self.y, self.step, 2.0)
        self.lam = lam
        self.satellite = np.full(len(self.pos), "", dtype=object)
        self._flag_satellites()

    def __getstate__(self):
        """Pickled for the worker processes without the table caches (rebuilt there)."""
        return {k: v for k, v in self.__dict__.items() if k not in ("_near", "_tables", "_btab")}

    def detect_limit(self, tth):
        """The lowest peak height that would be found at tth, from the background there."""
        return self.sig * np.sqrt(np.maximum(np.interp(tth, self.x, self.bkg), 1.0))

    TABLE_STEP = 0.005      # deg

    def width_limit(self, tth, tchz):
        """Approximate (FWHM + 0.03, detect_limit) at tth, read from tables on a TABLE_STEP grid
        over the pattern (nearest point): the grid search calls them on every line of every grid
        point. The best point is then re-scored exactly (_score_one)."""
        tab = getattr(self, "_tables", None)
        if tab is None or tab[0] != tchz:
            g = np.arange(self.x[0], self.x[-1] + self.TABLE_STEP, self.TABLE_STEP)
            tab = self._tables = (dict(tchz), g[0], sm.tchz_fwhm(g, tchz) + 0.03, self.detect_limit(g))
        _, g0, w, lim = tab
        i = np.clip(np.rint((tth - g0) / self.TABLE_STEP).astype(np.intp), 0, len(w) - 1)
        return w[i], lim[i], i

    def near_table(self, peaks_sorted):
        """On the width_limit grid: for each grid point, a lower bound on the distance from any
        2-theta that width_limit maps to it to the nearest of peaks_sorted (inf when there are
        none). A line farther than its tolerance by this bound cannot hit, so the exact nearest
        peak is looked up only where it can (grid_scores; the results are unchanged). Cached
        per peak set (one per residual round)."""
        key = peaks_sorted.tobytes()
        cache = self.__dict__.setdefault("_near", {})
        if key not in cache:
            g0, n = self._tables[1], len(self._tables[2])
            g = g0 + self.TABLE_STEP * np.arange(n)
            if len(peaks_sorted):
                lb = _nearest(peaks_sorted, g)[1] - (0.5 * self.TABLE_STEP + 1e-6)
                lb[0] = lb[-1] = -np.inf             # the end points also take clipped values
            else:
                lb = np.full(n, np.inf)
            if len(cache) > 8:
                cache.clear()
            cache[key] = lb
        return cache[key]

    def _flag_satellites(self, tol=0.06, max_ratio=0.2):
        """A weak peak at the Kb / W La position of a strong observed line."""
        if not len(self.pos):
            return
        strong = self.net > 0.1 * self.net.max()
        for name, lam_s in satellite_lines(self.lam).items():
            r = lam_s / self.lam
            for j in np.where(strong)[0]:
                s = r * np.sin(np.radians(self.pos[j] / 2))
                t = 2 * np.degrees(np.arcsin(s))
                k = np.argmin(np.abs(self.pos - t))
                if abs(self.pos[k] - t) <= tol and self.net[k] <= max_ratio * self.net[j] and k != j:
                    self.satellite[k] = f"{name} of {self.pos[j]:.3f}"


# --------------------------------------------------------------------------
# Library candidates
# --------------------------------------------------------------------------
def parse_chemistry(chemistry):
    """A --chemistry query as [clauses of each ';' part] (topas-inp-writer's
    plot_library.parse_chemistry, the plotter's search syntax: 'Ba-[TM]-O n<=3 !Co; Zn+O'), or
    None when not given. Text and wildcard searches are refused: the screen needs chemistry."""
    if not (chemistry or "").strip():
        return None
    import plot_library as PL
    out = []
    for part in [p for p in chemistry.split(";") if p.strip()]:
        c = PL.parse_chemistry(part)
        if c is None:
            raise SystemExit(f"--chemistry: '{part.strip()}' is not a chemistry query (elements, systems "
                             "such as Zn-V-O, exact sets such as Zn+O, formulas, !X, n<=k, [TM] ...)")
        out.append(c)
    return out


def chemistry_ok(parts, els, formula):
    """Whether an entry (its element set and formula) matches any part of a parsed query."""
    import plot_library as PL
    comp = PL._composition(formula or "") if any(c[0] == "formula" for p in parts for c in p) else None
    return any(PL.chemistry_matches(p, els, comp=comp) for p in parts)


_LOADED = {}                # load_candidates(keep=True): the last search's candidates, and its arguments


def left_out(row, leave_out, no_organic):
    """Whether the user's choices leave an entry out of the search: named (leave_out: ids), or organic
    (no_organic; smcommon.is_organic, so hydrated carbonates stay)."""
    return row["entry_id"] in leave_out or (no_organic and sm.is_organic(row["formula"]))


def load_candidates(conn, inst, elements=None, require=None, excluded=None, include_molecular=False,
                    entry_ids=None, chemistry=None, leave_out=(), no_organic=False, keep=False):
    """Entries whose chemistry fits. An entry with no formula has unknown
    chemistry: it is searched only when the search names no elements at all
    (every structure), and otherwise logged in `excluded`, never dropped silently.
    A solid of one gaseous element (O2, O3, N2, ...) is excluded and logged unless
    include_molecular. entry_ids: only these entries (the chemistry filters still apply).
    chemistry: a query in the plotter's syntax (parse_chemistry), as well as elements/require.
    The peaks are the merged peaks for inst (library.merged_for: stored, or computed when the
    pattern's instrument is not the library's).
    leave_out, no_organic: entries not to search (left_out). keep: keep the candidates in memory for the
    next call with the same arguments (many patterns of one kind: large_set.py)."""
    import library as L
    if keep:
        key = (conn.execute("PRAGMA database_list").fetchone()[2], inst["hash"], *(repr(v) for v in (
            elements, require, include_molecular, entry_ids, chemistry, sorted(leave_out), no_organic)))
        if _LOADED.get("key") != key:
            _LOADED.clear()
            ex = []
            got = load_candidates(conn, inst, elements, require, ex, include_molecular, entry_ids, chemistry,
                                  leave_out, no_organic)
            _LOADED.update(key=key, cands=got, excluded=ex)
        if excluded is not None:
            excluded += _LOADED["excluded"]
        return list(_LOADED["cands"])
    leave_out = set(leave_out)
    parts = parse_chemistry(chemistry)
    rows = conn.execute("SELECT * FROM entries WHERE status = 'ok'").fetchall()
    if entry_ids is not None:
        keep = set(entry_ids)
        rows = [r for r in rows if r["entry_id"] in keep]
    if leave_out or no_organic:
        rows = [r for r in rows if not left_out(r, leave_out, no_organic)]
    keep_rows = []
    for r in rows:
        els = set(L.parse_formula(r["formula"] or ""))
        if not els and (elements or require or parts):
            if excluded is not None:
                excluded.append(dict(entry_id=r["entry_id"], formula=None,
                                     reason="no formula: chemistry unknown (searched only "
                                            "when no elements are given)"))
            continue
        if elements and not els <= set(elements):
            continue
        if require and not set(require) <= els:
            continue
        if parts and not chemistry_ok(parts, els, r["formula"]):
            continue
        if len(els) == 1 and els <= GAS_ELEMENTS and not include_molecular:
            if excluded is not None:
                excluded.append(dict(entry_id=r["entry_id"], formula=r["formula"],
                                     reason="solid of a gaseous element (low-temperature molecular "
                                            "solid; --include-molecular keeps it)"))
            continue
        keep_rows.append(r)
    mp = L.merged_for(conn, [r["entry_id"] for r in keep_rows], inst)
    folder = Path(conn.execute("PRAGMA database_list").fetchone()[2]).parent      # for has_thermal
    return [dict(row=dict(r), d=mp[r["entry_id"]][1], I=mp[r["entry_id"]][2], folder=folder)
            for r in keep_rows if r["entry_id"] in mp]


def compressed_lib(lib):
    """The CompressedLib when lib (a folder or a .sqlite file) is a compressed library
    (pxrd_compressed.resolve: a compressed file, or a folder holding only
    one), else None."""
    import pxrd_compressed as PC
    try:
        path, kind = PC.resolve(lib)
    except ValueError:
        return None
    return PC.CompressedLib.load(path) if kind == "compressed" else None


def compressed_candidates(clib, inst, elements=None, require=None, excluded=None, include_molecular=False,
                          entry_ids=None, chemistry=None):
    """load_candidates for a compressed library (pxrd_compressed.CompressedLib): the same
    chemistry rules, by element bit masks. Each line's intensity is its stored I0 (no LP) times
    the LP of inst at its 2-theta, as % of the entry's strongest; uniaxial entries carry their
    lines' l (lines_l) when the library stores it, for uniaxial_form."""
    import pxrd_compressed as PC
    parts = parse_chemistry(chemistry)
    ok = clib.select(elements, require)
    if parts:
        import plot_library as PL
        anyp = np.zeros(clib.n, bool)
        for p in parts:
            m = PL.chemistry_mask(p, clib.emask)
            forms = [c[1] for c in p if c[0] == "formula"]
            if forms:                   # fractions too, on the few with the right elements
                for i in np.flatnonzero(m):
                    ec = PL._composition(clib.formula[i] or "") or {}
                    m[i] = all(PL._same_composition(f, ec) for f in forms)
            anyp |= m
        ok &= anyp
    if entry_ids is not None:
        want = np.zeros(clib.n, bool)
        idx = [clib.index[e] for e in entry_ids if e in clib.index]
        want[idx] = True
        ok &= want
    none = (clib.emask[:, 0] | clib.emask[:, 1]) == 0
    if excluded is not None and (elements or require or parts):
        scope = want if entry_ids is not None else np.ones(clib.n, bool)
        for i in np.flatnonzero(none & scope):
            excluded.append(dict(entry_id=clib.ids[i], formula=None,
                                 reason="no formula: chemistry unknown (searched only when no elements are given)"))
    if not include_molecular:
        gas = PC.element_mask(GAS_ELEMENTS)
        nel = clib.n_elements()
        single_gas = ok & (nel == 1) & ((clib.emask[:, 0] & ~gas[0]) == 0) & ((clib.emask[:, 1] & ~gas[1]) == 0)
        if excluded is not None:
            for i in np.flatnonzero(single_gas):
                excluded.append(dict(entry_id=clib.ids[i], formula=clib.formula[i],
                                     reason="solid of a gaseous element (low-temperature molecular "
                                            "solid; --include-molecular keeps it)"))
        ok &= ~single_gas
    idx = np.flatnonzero(ok)
    # kept for the next screen unless that would take the cache past CAND_CACHE_MAX (then emptied
    # first) or this call alone needs more (then made here and dropped)
    cache = _cand_cache(clib, inst) if CAND_CACHE and len(idx) <= CAND_CACHE_MAX else {}
    need = np.array([i for i in idx if i not in cache], dtype=np.intp)
    if len(cache) + len(need) > CAND_CACHE_MAX:
        cache.clear()
        need = idx
    if len(need):
        li = clib.line_index(need)
        d = clib.d_of(li)
        tth = sm.d_to_tth(d, inst["wavelength"])
        fin = np.isfinite(tth)
        inten = np.where(fin, clib.i0_of(li) * sm.lp_factor(np.where(fin, tth, 90.0), inst["mono_deg"], inst["slits"]), 0.0)
        n = clib.n_lines[need]
        ends = np.cumsum(n)
        starts = ends - n
        top = np.maximum.reduceat(inten, starts[n > 0]) if len(inten) else np.zeros(0)
        tops = np.zeros(len(need))
        tops[n > 0] = top
        inten = 100.0 * inten / np.repeat(np.where(tops > 0, tops, 1.0), n)
        uni = clib.uniaxial()
        for k, i in enumerate(need):
            a, b = starts[k], ends[k]
            sel = fin[a:b]
            if not sel.any():
                cache[i] = None
                continue
            c = dict(row=clib.row(i), d=d[a:b][sel], I=inten[a:b][sel])
            if clib.hkl is not None:            # for refit_cell
                c["hkl"] = clib.hkl[li[a:b]][sel]
            if uni[i]:
                lv = clib.l_of(i)
                if lv is not None:
                    c["lines_l"] = lv[sel]
            cache[i] = c
    return [cache[i] for i in idx if cache[i] is not None]


CAND_CACHE = True           # compressed_candidates keeps each entry's candidate for the next screen
CAND_CACHE_MAX = 100_000    # (same library file and instrument); at most this many (~1.5 kB each)
_CANDS = {}


def _cand_cache(clib, inst):
    """{entry index: candidate dict or None (no line in reach)} for this compressed library file
    (path and modification time) and the instrument's wavelength, LP and slits; one kept at a time.
    The screen never changes a candidate dict, so they are shared between screens."""
    try:
        mt = os.path.getmtime(clib.path)
    except OSError:
        mt = None
    key = (os.path.abspath(clib.path), mt, float(inst["wavelength"]), float(inst["mono_deg"] or 0.0), inst["slits"])
    if key not in _CANDS:
        _CANDS.clear()
        _CANDS[key] = {}
    return _CANDS[key]


# --------------------------------------------------------------------------
# Single-phase score
# --------------------------------------------------------------------------
def cand_d(cand, fa, fc):
    """The entry's d-spacings with its cell scaled: a (and b) by 1+fa, c by 1+fc. Uniaxial
    entries prepared by uniaxial_form() carry the 1/d^2 split into its in-plane and l^2/c^2
    parts (A, C); every other entry scales isotropically by fa."""
    if "A" in cand:
        return 1.0 / np.sqrt(cand["A"] / (1 + fa) ** 2 + cand["C"] / (1 + fc) ** 2)
    return cand["d"] * (1 + fa)


def _slack(cand, t):
    """Extra tolerance (deg) of each line at 2-theta t: 2 tan(theta) times the candidate's
    anisotropic cell spread (cand['slack'], a fraction; 0 for most entries)."""
    e = cand.get("slack", 0.0)
    if not e:
        return 0.0
    return np.degrees(2 * e * np.tan(np.radians(np.asarray(t, float) / 2)))


REFIT = True         # after each round's scoring, the best REFIT_N entries with hkl (a library that stores
REFIT_N = sm.threshold("REFIT_N")  # them) get their cell refined against the peaks (refit_cell) and rescored, each keeping
REFIT_KAPPA = sm.threshold("REFIT_KAPPA")  # the better score; the other entries that could have been are scaled by REFIT_KAPPA
REFIT_ORGANIC = True # (25-26 Dec 2026). Organic entries only: on inorganics (cells within the +-0.5 % grid)
                     # it let a refitted chance cell take a true phase's slot (syn_10, whole library);
                     # on organics it widens the true phase's lead (no pick changed, no time cost)
REFIT_WINDOWS = (0.02, 0.012, 0.008, 0.005, 0.004)   # per pass: line-to-peak window, tol + 2 tan(th) x this
REFIT_PRIOR = 0.03   # ridge: a relative change of the metric this large costs as much as
REFIT_RIDGE_DEG = 0.03   # one line misfit by this (deg)
REFIT_MAX = 0.08     # fits moving any 1/d^2 axis term more than this (about 4 % in d) are refused
REFIT_EXTRA = 3      # lines matched beyond the number of fitted parameters


def _recip(cell):
    """The reciprocal metric tensor of a cell (a, b, c, alpha, beta, gamma)."""
    a, b, c, al, be, ga = cell
    al, be, ga = np.radians([al, be, ga])
    G = np.array([[a * a, a * b * np.cos(ga), a * c * np.cos(be)],
                  [a * b * np.cos(ga), b * b, b * c * np.cos(al)],
                  [a * c * np.cos(be), b * c * np.cos(al), c * c]])
    return np.linalg.inv(G)


def _metric_design(cell, hkl):
    """(X, p0, kind): q = 1/d^2 = X @ p, linear in the free reciprocal-metric terms p allowed by the
    cell (a = b tied for tetragonal/hexagonal cells; off-diagonals only where an angle is not
    90), their library values p0, and 'uni' or 'gen' (p0[:3] then the diagonal)."""
    a, b, c, al, be, ga = cell
    Gs = _recip(cell)
    h, k, l = (hkl[:, i].astype(float) for i in range(3))
    if abs(a - b) < 1e-3 * a and (abs(ga - 90) < 0.01 or abs(ga - 120) < 0.01) \
            and abs(al - 90) < 0.01 and abs(be - 90) < 0.01:
        first = h * h + k * k + h * k if abs(ga - 120) < 0.01 else h * h + k * k
        return np.stack([first, l * l], 1), np.array([Gs[0, 0], Gs[2, 2]]), "uni"
    cols, p0 = [h * h, k * k, l * l], [Gs[0, 0], Gs[1, 1], Gs[2, 2]]
    for ang, col, g in ((ga, 2 * h * k, Gs[0, 1]), (be, 2 * h * l, Gs[0, 2]), (al, 2 * k * l, Gs[1, 2])):
        if abs(ang - 90) > 0.01:
            cols.append(col)
            p0.append(g)
    return np.stack(cols, 1), np.array(p0), "gen"


def refit_cell(cand, obs, inst, active):
    """The candidate with its cell refined against the active peaks, or None: from its lines' hkl
    (cand['hkl']), the free reciprocal-metric terms and the specimen displacement by Gauss-Newton
    in 2-theta, each line matched to its nearest peak within a window that narrows over
    REFIT_WINDOWS (one line per peak, strongest first), held near the start cell by a ridge. The
    start is the library cell (scaled by cell0 for cold organics). The copy has the fitted d and
    no slack; 'refit' holds per-axis fractions (a, b, c) relative to the library cell."""
    hkl = cand.get("hkl")
    r = cand["row"]
    try:
        cell = tuple(float(r[k]) for k in ("a", "b", "c", "al", "be", "ga"))
    except (TypeError, KeyError):
        return None
    if hkl is None or len(hkl) != len(cand["d"]) or not all(np.isfinite(cell)) or min(cell[:3]) <= 0:
        return None
    P = np.sort(obs.pos[active])
    if len(P) < 3:
        return None
    I = np.asarray(cand["I"], float)
    X, p_lib, kind = _metric_design(cell, hkl)
    if np.any(X @ p_lib <= 0):
        return None
    c0 = cand.get("cell0", 0.0)
    p = p_lib / (1 + c0) ** 2
    p_start = p.copy()
    lam, disp = obs.lam, 0.0
    lo, hi = obs.x[0] + 0.3, obs.x[-1] - 0.3
    order = np.argsort(-I, kind="stable")
    kreg = REFIT_RIDGE_DEG / REFIT_PRIOR
    for win in REFIT_WINDOWS:
        q = X @ p
        if np.any(q <= 0):
            return None
        th = np.arcsin(np.clip(lam * np.sqrt(q) / 2, 0, 0.999999))
        t = np.degrees(2 * th) + disp * np.cos(th)
        ok = (t > lo) & (t < hi)
        w = sm.tchz_fwhm(t, inst["tchz"]) + 0.03
        tol = np.maximum(0.06, w) + np.degrees(2 * win * np.tan(th))
        j, dist = _nearest(P, np.where(ok, t, lo))
        use = ok & (dist <= tol)
        keep = np.zeros(len(t), bool)
        taken = set()
        for i in order:
            if use[i] and j[i] not in taken:
                taken.add(int(j[i]))
                keep[i] = True
        if keep.sum() < X.shape[1] + 1 + REFIT_EXTRA:
            return None
        dt_dq = np.degrees(lam / (2 * np.sqrt(q) * np.cos(th)))
        J = np.column_stack([X * dt_dq[:, None], np.cos(th)])[keep]
        wts = np.sqrt(np.maximum(I[keep], 1e-3) / I.max())
        scale = np.append(np.abs(p_start), 1.0)
        reg = np.diag(np.append(np.full(len(p), kreg), 0.0)) / scale
        A = np.vstack([J * wts[:, None], reg])
        b = np.concatenate([(P[j] - t)[keep] * wts, -kreg * np.append(p - p_start, 0.0) / scale])
        dx = np.linalg.lstsq(A, b, rcond=None)[0]
        p = p + dx[:-1]
        disp = float(np.clip(disp + dx[-1], -DISP_RANGE, DISP_RANGE))
    q = X @ p
    diag = p[:2] / p_lib[:2] if kind == "uni" else p[:3] / p_lib[:3]
    if np.any(q <= 0) or np.any(np.abs(diag - 1) > REFIT_MAX):
        return None
    f = 1 / np.sqrt(diag) - 1                  # axis fractions (exact for orthogonal axes)
    fr = dict(a=float(f[0]), b=float(f[0]), c=float(f[1])) if kind == "uni" else \
        dict(a=float(f[0]), b=float(f[1]), c=float(f[2]))
    out = {k: v for k, v in cand.items() if k not in ("slack", "cell0")}
    out.update(d=1 / np.sqrt(q), refit=fr)
    return out


def cold_organics(cands, sample_t, clib=None):
    """cold_organic of each of cands (the same dicts); on a compressed library (clib) the tests
    are read from its arrays, and only the entries that need it are copied."""
    if not ORGANIC_COLD or clib is None:
        return [cold_organic(c, sample_t) for c in cands]
    idx = np.array([c["row"].i for c in cands], dtype=np.intp)
    if not len(idx):
        return list(cands)
    T = clib.T[idx].astype(float)
    with np.errstate(invalid="ignore"):
        want = (T < ORGANIC_COLD_K) & (sample_t > T) & clib.organic()[idx]
    sel = np.flatnonzero(want)
    sel = sel[~is_uniaxial_array(clib.cell[idx[sel]])]
    out = list(cands)
    for k in sel:
        c = cands[k]
        dT = sample_t - float(T[k])
        e0 = ORGANIC_ALPHA * dT
        out[k] = dict(c, d=np.asarray(c["d"], float) * (1 + e0), cell0=e0, slack=ORGANIC_SPREAD * dT)
    return out


def cold_organic(cand, sample_t):
    """For an organic entry measured below ORGANIC_COLD_K (not uniaxial): a copy with d scaled by
    the expected thermal expansion to sample_t (cell0) and a per-line slack (_slack); else cand."""
    r = cand["row"]
    T = r["temperature"]
    if not ORGANIC_COLD or T is None or T >= ORGANIC_COLD_K or sample_t <= T or not organic_row(r) \
            or is_uniaxial(r):
        return cand
    dT = sample_t - T
    e0 = ORGANIC_ALPHA * dT
    return dict(cand, d=np.asarray(cand["d"], float) * (1 + e0), cell0=e0, slack=ORGANIC_SPREAD * dT)


def _score_one(cand, obs: Observed, inst, active, masked, grid, disps, cell_range=CELL_RANGE):
    """The score and its details (score_phase's dict) at the best of the given grid points, one
    point at a time. score_phase calls it for the point its array pass found best, so every
    number reported is computed here."""
    lo, hi = obs.x[0] + 0.3, obs.x[-1] - 0.3
    P, A, N = obs.pos[active], obs.area[active], obs.net[active]
    if not len(P):
        return None
    order = np.argsort(P)
    P, A, N = P[order], A[order], N[order]
    total_area = A.sum()
    best = None
    for fa, fc in grid:
        base = sm.d_to_tth(cand_d(cand, fa, fc), obs.lam)
        cos_t = np.cos(np.radians(base / 2))
        pen = CELL_PENALTY * (max(abs(fa), abs(fc)) / cell_range) ** 2
        for dlt in disps:
            t = base + dlt * cos_t
            ok = np.isfinite(t) & (t > lo) & (t < hi)
            if ok.sum() == 0:
                continue
            t, I = t[ok], cand["I"][ok]
            w = sm.tchz_fwhm(t, inst["tchz"]) + 0.03
            tol0 = np.maximum(0.06, w)
            tol = tol0 + _slack(cand, t)
            j = np.clip(np.searchsorted(P, t), 1, len(P) - 1)
            jl = np.where(np.abs(P[j - 1] - t) < np.abs(P[j] - t), j - 1, j)
            dist = np.abs(P[jl] - t)
            hit = dist <= tol
            neutral = np.zeros(len(t), bool)
            if len(masked):
                neutral = (np.min(np.abs(masked[None, :] - t[:, None]), axis=1) <= tol) & ~hit
            if hit.sum() == 0:
                continue
            k_h = np.median(N[jl[hit]] * w[hit] / I[hit])
            pred_h = k_h * I / w
            detectable = (pred_h > DETECT_MARGIN * obs.detect_limit(t)) & ~neutral
            absent = detectable & ~hit
            counted = (detectable | hit) & ~neutral
            if I[counted].sum() <= 0:
                continue
            fk = I / I[counted].sum()
            # observed peaks within 3 tol of each predicted line (P is sorted), at least 1
            tc = 3 * tol0 + SLACK_CROWD * (tol - tol0)
            crowd = np.maximum(np.searchsorted(P, t + tc, "right") - np.searchsorted(P, t - tc, "left"), 1)
            explained = float(np.sum((fk / crowd)[hit]))
            absent_pen = float(np.sum(fk[absent]))
            hit_obs = np.zeros(len(P), bool)
            hit_obs[jl[hit]] = True
            unexpl = float(A[~hit_obs].sum() / total_area)
            n_hit = int(hit.sum())
            s = (explained - W_ABSENT * absent_pen - W_UNEXPLAINED * unexpl - pen) * min(1.0, n_hit / obs.full_lines)
            if obs.cover and s > 0:
                s *= (1 - unexpl) ** obs.cover
            if best is None or s > best["score"]:
                k_a = float(np.median(A[jl[hit]] / I[hit]))
                best = dict(score=float(s), cell_scale=float(fa), cell_scale_c=float(fc),
                            displacement=float(dlt),
                            n_hit=n_hit, n_absent=int(absent.sum()), explained=explained,
                            absent=absent_pen, unexplained=unexpl,
                            _hits=[(float(P[jl[q]]), float(k_a * I[q])) for q in np.where(hit)[0]])
    return best


CHUNK = 512          # grid rows per array pass (bounds memory for the 441-cell uniaxial grid)
COARSE = True        # score_phase searches an isotropic grid coarse, then fine around the best points
COARSE_CELL = 2      # coarse steps, in grid points (cell, displacement)
COARSE_DISP = 3
COARSE_TOP = 8       # coarse points refined (CPD-1D, 600 entries: no score > 0 changed; 3 changed 7)


def _nearest(sorted_vals, t):
    """Index of the nearest value in sorted_vals to each t, and the distance."""
    if len(sorted_vals) == 1:
        return np.zeros(len(t), int), np.abs(sorted_vals[0] - t)
    j = np.clip(np.searchsorted(sorted_vals, t), 1, len(sorted_vals) - 1)
    jl = np.where(np.abs(sorted_vals[j - 1] - t) < np.abs(sorted_vals[j] - t), j - 1, j)
    return jl, np.abs(sorted_vals[jl] - t)


def _group_median(rows, vals, n_rows):
    """np.median of vals within each row (NaN for a row with none). rows must be non-decreasing
    (grid_scores' hits are in row order): the values are sorted per row in a padded matrix."""
    out = np.full(n_rows, np.nan)
    if not len(vals):
        return out
    cnt = np.bincount(rows, minlength=n_rows)
    start = np.concatenate([[0], np.cumsum(cnt)[:-1]])
    m = np.full((n_rows, int(cnt.max())), np.nan)   # NaN pads sort last, as lexsort put NaN
    m[rows, np.arange(len(rows)) - start[rows]] = vals
    m.sort(axis=1)
    have = np.flatnonzero(cnt)
    lo, hi = m[have, (cnt[have] - 1) // 2], m[have, cnt[have] // 2]
    out[have] = np.where(cnt[have] % 2 == 1, lo, (lo + hi) / 2)
    return out


def grid_scores(cand, obs, inst, P, A, N, total_area, masked_sorted, lo, hi, cb, ccos, cell, dlts, pens):
    """Scores of grid points (cell index, displacement, cell penalty per row), computed as
    _score_one computes them but with the widths and detection limits from tables
    (Observed.width_limit), over the lines in range only; -inf where _score_one would skip the
    point (no line in range or hit, nothing counted). cb, ccos: each cell's line positions and
    cos(theta) (score_phase computes them once per entry; the same values as per row)."""
    R = len(cell)
    with np.errstate(invalid="ignore"):
        T = cb[cell] + dlts[:, None] * ccos[cell]
        ok = (T > lo) & (T < hi)                    # NaN (no reflection) compares False
    row, col = np.nonzero(ok)                       # the lines in range, row by row
    t = T[row, col]
    I = np.asarray(cand["I"], float)[col]
    w, limit, gi = obs.width_limit(t, inst["tchz"])
    tol0 = np.maximum(0.06, w)
    tol = tol0 + _slack(cand, t)
    # nearest active peak, looked up only where the table's distance bound allows a hit
    near = np.flatnonzero(obs.near_table(P)[gi] <= tol)
    jn, dn = _nearest(P, t[near])
    ok_n = dn <= tol[near]
    hit = np.zeros(len(t), bool)
    hit[near[ok_n]] = True
    jh = jn[ok_n]                                   # the peak each hit line hits, in line order
    neutral = np.zeros(len(t), bool)
    if len(masked_sorted):
        near = np.flatnonzero(obs.near_table(masked_sorted)[gi] <= tol)
        neutral[near[_nearest(masked_sorted, t[near])[1] <= tol[near]]] = True
        neutral &= ~hit
    rh, th, Ih = row[hit], t[hit], I[hit]
    toh = 3 * tol0[hit] + SLACK_CROWD * (tol - tol0)[hit] if np.ndim(tol) and SLACK_CROWD else 3 * tol0[hit]
    nh = np.bincount(rh, minlength=R)
    k_h = _group_median(rh, N[jh] * w[hit] / Ih, R)
    with np.errstate(invalid="ignore"):
        pred_h = k_h[row] * I / w
        det = (pred_h > DETECT_MARGIN * limit) & ~neutral
    absent = det & ~hit
    counted = (det | hit) & ~neutral
    isum = np.bincount(row[counted], weights=I[counted], minlength=R)
    valid = (nh > 0) & (isum > 0)
    # crowd (observed peaks within 3 tol of a line) only matters for the lines that hit
    crowd = np.maximum(np.searchsorted(P, th + toh, "right") - np.searchsorted(P, th - toh, "left"), 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        explained = np.bincount(rh, weights=Ih / isum[rh] / crowd, minlength=R)
        ra = row[absent]
        absent_pen = np.bincount(ra, weights=I[absent] / isum[ra], minlength=R)
    hp = np.zeros((R, len(P)), bool)                # each observed peak hit, once per row
    hp[rh, jh] = True
    pr, pp = np.nonzero(hp)
    hit_area = np.bincount(pr, weights=A[pp], minlength=R)
    unexpl = (total_area - hit_area) / total_area
    s = (explained - W_ABSENT * absent_pen - W_UNEXPLAINED * unexpl - pens) * np.minimum(1.0, nh / obs.full_lines)
    if obs.cover:
        s = np.where(s > 0, s * np.maximum(1 - unexpl, 0.0) ** obs.cover, s)
    return np.where(valid, s, -np.inf)


def score_phase(cand, obs: Observed, inst, active, masked, grid=None, disps=None, cell_range=CELL_RANGE):
    """Best score over the displacement x cell-scale grid, or None.

    active: bool mask of observed peaks that can be matched (not satellites,
    not already explained). masked: positions of explained peaks; predicted
    peaks landing there are neutral (neither hit nor absent).
    grid: (fa, fc) cell scales (default: isotropic, +-CELL_RANGE in 11 steps); disps: specimen
    displacements (default +-DISP_RANGE in 0.025 deg steps). The cell penalty grows
    quadratically to CELL_PENALTY at the edge of cell_range.
    Grid points are scored in arrays (grid_scores, in chunks of CHUNK): an isotropic grid coarse
    then fine around the best coarse points (COARSE...), any other grid whole. The best (the
    first of equal scores, cell outer and displacement inner, as a loop would find it) is then
    evaluated by _score_one, which gives the details."""
    lo, hi = obs.x[0] + 0.3, obs.x[-1] - 0.3
    P, A, N = obs.pos[active], obs.area[active], obs.net[active]
    if not len(P):
        return None
    order = np.argsort(P)
    P, A, N = P[order], A[order], N[order]
    if grid is None:
        grid = [(f, f) for f in np.linspace(-CELL_RANGE, CELL_RANGE, 11)]
    if disps is None:
        disps = np.arange(-DISP_RANGE, DISP_RANGE + 1e-9, 0.025)
    fa, fc, dl, pen = _grid_points(grid, disps, cell_range)
    ms, total = np.sort(np.asarray(masked, float)), A.sum()
    nc, nd = len(grid), len(dl) // max(len(grid), 1)
    g = np.asarray(grid, float).reshape(-1, 2)
    with np.errstate(invalid="ignore"):
        cb = sm.d_to_tth(cand_d(cand, g[:, :1], g[:, 1:]), obs.lam)     # each cell's line positions
        ccos = np.cos(np.radians(cb / 2))

    def scores(idx):
        out = [grid_scores(cand, obs, inst, P, A, N, total, ms, lo, hi, cb, ccos, ix // nd, dl[ix], pen[ix])
               for ix in (np.asarray(idx[c0:c0 + CHUNK], dtype=np.intp) for c0 in range(0, len(idx), CHUNK))]
        return np.concatenate(out) if out else np.zeros(0)

    if COARSE and nc * nd > 60 and all(fa == fc for fa, fc in grid):
        # coarse to fine: every COARSE_CELL-th cell and COARSE_DISP-th displacement, then the full
        # grid around the COARSE_TOP best coarse points (all the points between their neighbours)
        cs = sorted(set(range(0, nc, COARSE_CELL)) | {nc - 1})
        ds = sorted(set(range(0, nd, COARSE_DISP)) | {nd - 1})
        idx = [c * nd + d for c in cs for d in ds]
        s = scores(idx)
        fine = set()
        for k in np.argsort(-s, kind="stable")[:COARSE_TOP]:
            if not np.isfinite(s[k]):
                break
            c, d = divmod(idx[k], nd)
            fine.update(cc * nd + dd for cc in range(max(c - COARSE_CELL + 1, 0), min(c + COARSE_CELL, nc))
                        for dd in range(max(d - COARSE_DISP + 1, 0), min(d + COARSE_DISP, nd)))
        idx2 = sorted(fine - set(idx))
        idx, s = idx + idx2, np.concatenate([s, scores(idx2)])
    else:
        idx = list(range(len(dl)))
        s = scores(idx)
    if not len(s) or not np.isfinite(s.max()):
        return None
    best_i = int(np.asarray(idx)[s == s.max()].min())     # the first of equal scores, in grid order
    return _score_one(cand, obs, inst, active, masked, grid=[(fa[best_i], fc[best_i])], disps=[dl[best_i]],
                      cell_range=cell_range)


# --------------------------------------------------------------------------
# Upper bounds: entries that cannot reach the best score are not scored
# --------------------------------------------------------------------------
BOUND = True            # rounds after the first and the wide-cell pass score only the entries whose
                        # bound reaches the best score (same results; False: score every entry)
BOUND_LINES = 300_000   # lines per array pass of score_bounds (bounds memory)
BOUND_FIRST = 8         # entries of highest bound scored first, for the first threshold
BOUND_PROBE = 256       # wide-cell pass: entries of highest coarse bound given the finest bound
BOUND_KEEP = 0.75       # wide-cell pass: no finer blocks once a level keeps more than this share
BOUND_MIN = 50          # fewer entries are scored without bounds


def _range_table(v, fn):
    """Sparse table of v for range queries of fn (np.minimum or np.maximum), as one array:
    row j holds fn over v[i : i + 2**j] (padded at the end)."""
    v = np.asarray(v, float)
    rows = [v]
    k = 1
    while 2 * k <= len(v):
        p = rows[-1]
        rows.append(np.concatenate([fn(p[:-k], p[k:]), p[len(p) - k:]]))
        k *= 2
    return np.vstack(rows)


def _range_query(t, i, j, fn):
    """fn over v[i..j] (inclusive, i <= j) for index arrays i, j (t from _range_table)."""
    lev = np.frexp(np.maximum(j - i + 1, 1).astype(float))[1] - 1      # floor(log2 n), exact
    return fn(t[lev, i], t[lev, j - (1 << lev) + 1])


def _bound_tables(obs, inst):
    """Tables of the pattern for score_bounds, on width_limit's grid (cached on obs): range tables
    of the width (min, max) and of the detection limit (max), the limit over a grid interval
    covering both the table's values and the exact ones (interpolated between data points)."""
    obs.width_limit(np.array([obs.x[0]]), inst["tchz"])        # makes obs._tables
    key = (obs._tables[1], len(obs._tables[2]), tuple(sorted(dict(inst["tchz"]).items())))
    tab = getattr(obs, "_btab", None)
    if tab is None or tab[0] != key:
        _, g0, w, lim = obs._tables
        ng = len(w)
        g = g0 + obs.TABLE_STEP * np.arange(ng + 1)
        limd = obs.detect_limit(obs.x)
        nx = len(obs.x)
        jb = np.clip(np.searchsorted(obs.x, g[:-1], "right") - 1, 0, nx - 1)   # data point at or before g_i
        ja = np.clip(np.searchsorted(obs.x, g[1:], "left"), 0, nx - 1)         # at or after g_i+1
        limx = _range_query(_range_table(limd, np.maximum), jb, np.maximum(ja, jb), np.maximum)
        tab = obs._btab = (key, g0, ng, _range_table(w, np.minimum), _range_table(w, np.maximum),
                           _range_table(np.maximum(lim, limx), np.maximum))
    return tab


def _seg_sort(seg, val):
    """Indices that sort by seg (small non-negative ints, sorted stably: a radix sort), then val
    (equal values in any order)."""
    o = np.argsort(val)
    return o[np.argsort(seg[o], kind="stable")]


def score_bounds(cands, obs, inst, active, masked, blocks, disp, min_hits=1, wide=False):
    """An upper bound on each entry's score (score_phase; score_wide when wide), from array
    passes over all the entries' lines at once; -inf where the entry cannot score at all.

    Over a block of cell scales (fa0, fa1, fc0, fc1) and displacements within +-disp, a line
    lies within [t_lo, t_hi]; with the widest tolerance there it can hit only the active peaks
    in reach, and a line that can reach no active and no masked peak and stays in the pattern
    range is never hit nor neutral, so it is absent whenever it is detectable. For m lines hit:
    k_h is at least the median of the m smallest (lowest peak in reach x narrowest width /
    intensity) of the lines in reach, so each such line with DETECT_MARGIN x its highest limit
    x its widest width / intensity below that bound is surely absent (intensity F); the hit
    intensity is at most H, the sum of the m strongest lines in reach; then explained - W_ABSENT
    x absent is at most (H - F / 2) / (H + F), the unexplained area is at least that of the
    active peaks no line can reach, the cell penalty at least 0, and the line credit is
    min(1, m / full_lines). The bound is the best over m >= min_hits and over the blocks; for
    the wide-cell pass (n_hit >= min_hits at the best point) it is weighted by 1 - that least
    unexplained area. Every width and limit the score uses (tables and exact values) lies
    within the ranges taken, intensity sums are exact integers (hit lines rounded up, absent
    ones down), and the comparisons carry small margins, so no score exceeds its bound.
    cands may carry A, C (uniaxial_form): d from cand_d; else d scales isotropically by fa."""
    n_e = len(cands)
    ub = np.full(n_e, -np.inf)
    P, A, N = obs.pos[active], obs.area[active], obs.net[active]
    if not n_e or not len(P):
        return ub
    o = np.argsort(P)
    P, A, N = P[o], A[o], N[o]
    nP, total = len(P), A.sum()
    ms = np.sort(np.asarray(masked, float))
    lo, hi = obs.x[0] + 0.3, obs.x[-1] - 0.3
    _, g0, ng, wmin_t, wmax_t, lim_t = _bound_tables(obs, inst)
    st = obs.TABLE_STEP
    gg = g0 + st * np.arange(ng)
    pa, pb = np.searchsorted(P, gg, "left"), np.searchsorted(P, gg, "right")
    ma, mb = np.searchsorted(ms, gg, "left"), np.searchsorted(ms, gg, "right")
    nmin_t = _range_table(N, np.minimum)
    eps = 1e-6
    lam = obs.lam
    lens = np.array([len(c["d"]) for c in cands])
    cuts, acc = [0], 0
    for k, n in enumerate(lens):          # chunks of entries, about BOUND_LINES lines each
        acc += n
        if acc >= BOUND_LINES or k + 1 - cuts[-1] >= 30000:
            cuts.append(k + 1)
            acc = 0
    if cuts[-1] != n_e:
        cuts.append(n_e)

    def gidx(t, up):
        """Grid index at or below (up: at or above) t, clipped to the grid."""
        f = (t - g0) / st
        return np.clip(np.ceil(f) if up else np.floor(f), 0, ng - 1).astype(np.intp)

    for c0, c1 in zip(cuts[:-1], cuts[1:]):
        part, ln, ne = cands[c0:c1], lens[c0:c1], c1 - c0
        if not ln.sum():
            continue
        e = np.repeat(np.arange(ne, dtype=np.int16), ln)
        lstart = np.concatenate([[0], np.cumsum(ln)[:-1]])
        I = np.concatenate([np.asarray(c["I"], float) for c in part])
        sl = np.array([c.get("slack", 0.0) for c in part])
        SL = np.repeat(sl, ln) if sl.any() else None
        if any("A" in c for c in part):
            Ah = np.concatenate([np.asarray(c["A"], float) if "A" in c else np.asarray(c["d"], float) ** -2.0
                                 for c in part])
            Ch = np.concatenate([np.asarray(c["C"], float) if "A" in c else np.zeros(len(c["d"])) for c in part])
            d = None
        else:
            d = np.concatenate([np.asarray(c["d"], float) for c in part])
        # intensities as integers relative to the entry's strongest line (2**32), up and down
        has = ln > 0
        imax = np.zeros(ne)
        imax[has] = np.maximum.reduceat(I, lstart[has])
        scale = np.where(imax > 0, 2.0 ** 32 / np.where(imax > 0, imax, 1.0), 0.0)[e]
        Iu = np.ceil(I * scale).astype(np.int64)
        Id = np.floor(I * scale).astype(np.int64)
        best_e = np.full(ne, -np.inf)
        for fa0, fa1, fc0, fc1 in blocks:
            with np.errstate(invalid="ignore", divide="ignore"):
                if d is None:
                    dmax = 1 / np.sqrt(Ah / (1 + fa1) ** 2 + Ch / (1 + fc1) ** 2)
                    dmin = 1 / np.sqrt(Ah / (1 + fa0) ** 2 + Ch / (1 + fc0) ** 2)
                else:
                    dmax, dmin = d * (1 + fa1), d * (1 + fa0)
                s_lo = lam / (2 * dmax * (1 + eps))            # larger d, smaller angle
                s_hi = lam / (2 * dmin * (1 - eps))
                t_lo = 2 * np.degrees(np.arcsin(s_lo)) - disp * np.sqrt(1 - s_lo * s_lo) - eps
                t_hi = 2 * np.degrees(np.arcsin(s_hi)) + disp * np.sqrt(1 - s_hi * s_hi) + eps
            t_hi = np.where(np.isnan(t_hi), np.inf, t_hi)      # vanishes (past 180 deg) at some scales
            with np.errstate(invalid="ignore"):
                live = (t_lo < hi) & (t_hi > lo)               # NaN t_lo (no reflection): False
            surely_in = live & (t_lo > lo) & (t_hi < hi)
            u_lo = np.where(live, np.maximum(t_lo, lo), lo)    # where the line can be counted
            u_hi = np.where(live, np.minimum(t_hi, hi), lo)
            i0 = gidx(u_lo, False) - 1
            i1 = gidx(u_hi, True) + 1
            i0, i1 = np.maximum(i0, 0), np.minimum(i1, ng - 1)
            wmax = _range_query(wmax_t, i0, i1, np.maximum) * (1 + 1e-4) + 1e-9
            tol = np.maximum(0.06, wmax)
            if SL is not None:                                 # _slack at the highest 2-theta in reach
                tol = tol + np.degrees(2 * SL * np.tan(np.radians(np.minimum(u_hi, 179.0) / 2))) * (1 + 1e-6)
            ia = pa[gidx(u_lo - tol - eps, False)]
            ib = pb[gidx(u_hi + tol + eps, True)]
            reach = live & (ib > ia)
            if len(ms):
                mreach = mb[gidx(u_hi + tol + eps, True)] > ma[gidx(u_lo - tol - eps, False)]
            else:
                mreach = np.zeros(len(I), bool)
            ir = np.flatnonzero(reach)
            if not len(ir):
                continue
            er = e[ir]
            # k_h bound of each line in reach, sorted per entry; q = the median of the m smallest
            vmin = _range_query(nmin_t, ia[ir], ib[ir] - 1, np.minimum) \
                * _range_query(wmin_t, i0[ir], i1[ir], np.minimum) * (1 - 1e-3)
            with np.errstate(divide="ignore", invalid="ignore"):
                vmin = vmin / I[ir]
            vmin = np.where(np.isfinite(vmin), vmin, 0.0)
            nr = np.bincount(er, minlength=ne)
            rstart = np.concatenate([[0], np.cumsum(nr)[:-1]])
            o1 = _seg_sort(er, vmin)
            es = er[o1]                                        # entry of each sorted position
            a_s = vmin[o1]
            base = rstart[es]
            rank = np.arange(len(ir)) - base
            q = 0.5 * (a_s[base + rank // 2] + a_s[base + (rank + 1) // 2]) * (1 - 1e-9)
            # H: the m strongest lines in reach (prefix sums per entry, exact integers)
            cH = np.cumsum(Iu[ir][_seg_sort(er, -I[ir])])
            H = cH - np.concatenate([[0], cH])[base]
            # F: lines surely absent once k_h exceeds kappa; per query q, the kappas below it
            iu = np.flatnonzero(surely_in & ~reach & ~mreach)
            limmax = _range_query(lim_t, i0[iu], i1[iu], np.maximum) * (1 + 1e-6)
            with np.errstate(divide="ignore", invalid="ignore"):
                kap = DETECT_MARGIN * limmax * wmax[iu] / I[iu]
            # nudged up, so a kappa sorted before a query of equal value is still below it
            kap = np.nextafter(np.where(np.isnan(kap), np.inf, kap), np.inf)
            eu = e[iu]
            ent = np.concatenate([es, eu])
            val = np.concatenate([q, kap])
            wgt = np.concatenate([np.zeros(len(q), np.int64), Id[iu]])
            om = _seg_sort(ent, val)
            cw = np.cumsum(wgt[om])
            uw = np.concatenate([[0], np.cumsum(np.bincount(eu, weights=Id[iu], minlength=ne).astype(np.int64))])
            isq = om < len(q)
            F = np.empty(len(q), np.int64)
            F[om[isq]] = cw[isq] - uw[es[om[isq]]]
            # least unexplained area: active peaks no line in reach can hit
            cov = np.bincount(er.astype(np.int64) * (nP + 1) + ia[ir], minlength=ne * (nP + 1)) \
                - np.bincount(er.astype(np.int64) * (nP + 1) + ib[ir], minlength=ne * (nP + 1))
            cov = np.cumsum(cov.reshape(ne, nP + 1), axis=1)[:, :nP] > 0
            umin = np.maximum((~cov) @ A / total - 1e-9, 0.0)
            Hf, Ff = H.astype(float), F.astype(float)
            with np.errstate(invalid="ignore", divide="ignore"):
                f = np.where(Hf + Ff > 0, (Hf - 0.5 * Ff) / (Hf + Ff), 0.0)
            m = rank + 1
            u = (np.maximum(f, 0.0) - W_UNEXPLAINED * umin[es]) * np.minimum(1.0, m / obs.full_lines)
            if obs.cover:            # a positive score is at most this times (1 - least unexplained)^cover
                u = np.where(u > 0, u * (1 - umin[es]) ** obs.cover, u)
            u = np.where(m >= min_hits, u, -np.inf)
            nz = nr > 0
            b = np.full(ne, -np.inf)
            b[nz] = np.maximum.reduceat(u, rstart[nz])
            if wide:
                wx = max(0.0, 1.0 - obs.cover)
                b = np.where(b > 0, b * (1 - umin) ** wx, np.where(np.isfinite(b), 0.0, -np.inf))
            best_e = np.maximum(best_e, b)
        ub[c0:c1] = best_e + 1e-7
    return ub


def _grid_points(grid, disps, cell_range):
    """Arrays (fa, fc, displacement, cell penalty) of every grid point, cell outer and
    displacement inner (the order a loop would take), for score_phase."""
    g = np.asarray(grid, float).reshape(-1, 2)
    d = np.asarray(disps, float)
    fa, fc, dl = np.repeat(g[:, 0], len(d)), np.repeat(g[:, 1], len(d)), np.tile(d, len(g))
    return fa, fc, dl, CELL_PENALTY * (np.maximum(np.abs(fa), np.abs(fc)) / cell_range) ** 2


# --------------------------------------------------------------------------
# Wide-cell pass, cubic indexing, analogues
# --------------------------------------------------------------------------
def is_uniaxial_array(cell):
    """is_uniaxial of rows with these cells (n x 6: a b c al be ga, NaN for none), as an array:
    the same comparisons on the same values."""
    cell = np.asarray(cell, float)
    a, b, c = (np.nan_to_num(cell[:, k], nan=0.0) for k in range(3))
    al, be, ga = (np.where(np.isnan(cell[:, k]) | (cell[:, k] == 0), 90.0, cell[:, k]) for k in (3, 4, 5))
    have = (a != 0) & (b != 0) & (c != 0)
    with np.errstate(invalid="ignore"):
        return have & (np.abs(a - b) < 1e-3 * a) & (np.abs(al - 90) < 0.01) & (np.abs(be - 90) < 0.01) \
            & ((np.abs(ga - 90) < 0.01) | (np.abs(ga - 120) < 0.01)) & (np.abs(c - a) > 0.005 * a)


def is_uniaxial(row) -> bool:
    """Tetragonal, hexagonal or trigonal (hexagonal axes): a = b, alpha = beta = 90,
    gamma 90 or 120, and c not equal to a."""
    a, b, c = row["a"], row["b"], row["c"]
    al, be, ga = row["al"] or 90, row["be"] or 90, row["ga"] or 90
    if not (a and b and c):
        return False
    return (abs(a - b) < 1e-3 * a and abs(al - 90) < 0.01 and abs(be - 90) < 0.01
            and (abs(ga - 90) < 0.01 or abs(ga - 120) < 0.01) and abs(c - a) > 0.005 * a)


def uniaxial_form(conn, cand, inst):
    """A copy of a uniaxial candidate on its reflection list (not merged; relative intensity
    above 0.5 for inst), with each 1/d^2 split into its in-plane part A and its l^2/c^2 part C,
    so a and c can scale apart. A compressed library's candidate has no reflection list: its own
    lines with their stored l (lines_l) are split instead; without l (conn None) the candidate
    is returned as it is (isotropic cell only)."""
    import library as L
    if "lines_l" in cand:
        l, d = np.asarray(cand["lines_l"], float), np.asarray(cand["d"], float)
        C = l ** 2 / cand["row"]["c"] ** 2
        return dict(cand, A=np.maximum(1 / d ** 2 - C, 0.0), C=C)
    if conn is None:
        return cand
    ref = L.entry_reflections(conn, cand["row"]["entry_id"])
    if ref is None:
        return cand
    stored = ref["rel"] is not None and L.stored_hash(conn) == inst["hash"]
    return _uniaxial_from(cand, ref, inst, stored)


def _uniaxial_from(cand, ref, inst, stored):
    """uniaxial_form from the entry's reflections ref (library.entry_reflections; stored: use its
    stored relative intensities)."""
    import library as L
    d = ref["d"]
    rel = ref["rel"] if stored else L.relative_intensity(d, ref["i"], inst)[1]
    keep = rel > 0.5
    if not keep.any():
        return cand
    if ref.get("l") is not None:
        l = ref["l"][keep]
    else:
        l = np.array([float(x.split(";")[0].split()[2]) for x, k in zip(ref["hkl"], keep) if k])
    d = d[keep]
    C = l ** 2 / cand["row"]["c"] ** 2
    return dict(cand, d=d, I=rel[keep], A=1 / d ** 2 - C, C=C)


def uniaxial_forms(conn, cands, inst):
    """uniaxial_form of each of cands (the same values), blob entries read in batches."""
    import library as L
    if conn is None:
        return [uniaxial_form(None, c, inst) for c in cands]
    blobs = L._blobs(conn, [c["row"]["entry_id"] for c in cands])
    out = []
    for c in cands:
        b = blobs.get(c["row"]["entry_id"])
        if b is None:
            out.append(uniaxial_form(conn, c, inst))
            continue
        r = np.frombuffer(b[0], L.REFL_DT)
        if not len(r):
            out.append(c)
            continue
        ref = dict(d=r["d"].astype(float), i=r["i"].astype(float), rel=None, l=r["l"].astype(float))
        out.append(_uniaxial_from(c, ref, inst, False))
    return out


def wide_grid(uniaxial: bool):
    """The cell changes tried over WIDE_CELL_RANGE, (along a, along c): independent if uniaxial, else equal."""
    fs = np.linspace(-WIDE_CELL_RANGE, WIDE_CELL_RANGE, 21)
    return [(fa, fc) for fa in fs for fc in fs] if uniaxial else [(f, f) for f in fs]


def score_wide(conn, cand, obs, inst, active, masked, form=None):
    """Score over +-WIDE_CELL_RANGE: an isotropic cell over the whole displacement range
    (0.05 deg steps), then, for uniaxial cells, a and c apart near the best displacement.
    form: the cand's uniaxial_form, when already made."""
    uni = is_uniaxial(cand["row"])
    c = (form if form is not None else uniaxial_form(conn, cand, inst)) if uni else cand
    s = score_phase(c, obs, inst, active, masked, grid=wide_grid(False),
                    disps=np.arange(-DISP_RANGE, DISP_RANGE + 1e-9, 0.05), cell_range=WIDE_CELL_RANGE)
    if s is not None and uni:
        s2 = score_phase(c, obs, inst, active, masked, grid=wide_grid(True),
                         disps=s["displacement"] + np.array([-0.025, 0.0, 0.025]), cell_range=WIDE_CELL_RANGE)
        if s2 is not None and s2["score"] > s["score"]:
            s = s2
    # a free cell lets a few lines fit anything: at least WIDE_MIN_HITS lines, and the score
    # weighted by the share of the unexplained area it explains
    if s is None or s["n_hit"] < WIDE_MIN_HITS:
        return None
    # (the coverage factor of a search with no chemistry, obs.cover, counts towards this weight)
    s["score"] *= (1 - s["unexplained"]) ** max(0.0, 1.0 - obs.cover)
    s["wide"] = True
    return s


def unexplained_fraction(obs, active, area0):
    """Share of the observed (non-satellite) peak area still unexplained."""
    real = obs.satellite == ""
    tot = float(area0[real].sum()) or 1.0
    return float(area0[active & real].sum()) / tot


def index_cubic(pos, height, lam):
    """Cubic cell of the strongest unexplained peaks: the smallest a in 3-25 A whose allowed
    reflections (N = h^2+k^2+l^2) fall within INDEX_TOL_DEG of at least INDEX_MIN_FRACTION of
    them. Returns dict(a, n_indexed, n_peaks, lattice, N) or None."""
    order = np.argsort(-np.asarray(height))[:20]
    tth = np.sort(np.asarray(pos)[order])
    if len(tth) < 6:
        return None
    d = lam / (2 * np.sin(np.radians(tth / 2)))
    allowed = np.array([n for n in range(1, 400) if not _four_squares_only(n)])
    need = int(np.ceil(INDEX_MIN_FRACTION * len(tth)))
    for a in np.arange(3.0, 25.0, 0.0005):
        N = np.round((a / d) ** 2)
        ok = np.isin(N, allowed) & (N > 0)
        s = np.where(ok, lam * np.sqrt(N) / (2 * a), np.nan)
        t = 2 * np.degrees(np.arcsin(np.clip(s, -1, 1)))
        hit = ok & (np.abs(t - tth) <= INDEX_TOL_DEG)
        if hit.sum() >= need:
            # refine a on the indexed lines, then name the lattice from the N that occur
            a_fit = float(np.median(d[hit] * np.sqrt(N[hit])))
            Ns = sorted(set(int(n) for n in N[hit]))
            if all(n % 2 == 0 for n in Ns):
                lat = "F" if all(n % 4 == 0 or n % 8 == 3 for n in Ns) else "I"
            elif all(n % 4 == 0 or n % 8 == 3 for n in Ns):
                lat = "F"
            else:
                lat = "P"
            return dict(a=round(a_fit, 4), n_indexed=int(hit.sum()), n_peaks=len(tth), lattice=lat, N=Ns)
    return None


def _four_squares_only(n):
    """True if n is not a sum of three squares (n = 4^a (8b + 7))."""
    while n % 4 == 0 and n:
        n //= 4
    return n % 8 == 7


# --------------------------------------------------------------------------
# Quick screen: an approximate score ranks the entries, only the highest are scored
# --------------------------------------------------------------------------
QUICK_LINES = 20        # strongest lines of each entry in the approximate score
QUICK_CELLS = 3         # its grid: cell scales over +-CELL_RANGE; the wide-cell pass's over
QUICK_WIDE_CELLS = 13   # +-WIDE_CELL_RANGE (uniaxial entries: QUICK_WIDE_AC for a and for c);
QUICK_WIDE_AC = 7       # displacements over +-DISP_RANGE; each tolerance widened by half a step
QUICK_DISPS = 5
QUICK_FIRST = (0.03, 1000)     # round 1 scores batches of this share of the entries (at least this
QUICK_LATER = (0.01, 300)      # many), the later rounds and the wide-cell pass of this
QUICK_CHUNK = 400       # entries per array pass
QUICK_STABLE = 10       # round 1 stops when a batch changes none of this many best groups' leaders
QUICK_AUTO = sm.threshold("QUICK_AUTO")  # screen(quick=None), the command line's default: quick above this many candidates
                        # (26 Dec 2026: the same picks as exact at 2k-80k entries; equal time at ~5k)
ANALOGUE_TOP = 2000     # main phase missing: entries scored exactly for analogues (best by wide_rank)
ANALOGUE_N = 5          # analogue groups reported


def organic_row(r):
    """Whether a master-library row is organic: its `organic` column, else C with H or D."""
    if r.get("organic") is not None:
        return bool(r["organic"])
    import library as L
    els = set(L.parse_formula(r.get("formula") or ""))
    return "C" in els and bool(els & {"H", "D"})


def quick_lines(cands, obs, K=QUICK_LINES, chunk=5000):
    """(Q, C, I): each entry's K strongest lines (by stored intensity) within 1 deg of the
    pattern's range, as rows of 1/d^2 (NaN padded), its l^2/c^2 part (uniaxial_form's C; 0 for
    other entries) and intensity (0 padded)."""
    lo, hi = obs.x[0] - 1, obs.x[-1] + 1
    E = len(cands)
    Q, C, I = np.full((E, K), np.nan), np.zeros((E, K)), np.zeros((E, K))
    for e0 in range(0, E, chunk):
        part = cands[e0:e0 + chunk]
        lens = np.array([len(c["d"]) for c in part])
        if not lens.sum():
            continue
        d = np.concatenate([np.asarray(c["d"], float) for c in part])
        cc = np.concatenate([np.asarray(c["C"], float) if "C" in c else np.zeros(len(c["d"])) for c in part])
        inten = np.concatenate([np.asarray(c["I"], float) for c in part])
        seg = np.repeat(np.arange(len(part), dtype=np.int16), lens)     # int16: _seg_sort's radix sort
        with np.errstate(invalid="ignore", divide="ignore"):
            t = sm.d_to_tth(d, obs.lam)
        ok = np.flatnonzero((t > lo) & (t < hi))
        seg, d, cc, inten = seg[ok], d[ok], cc[ok], inten[ok]
        o = _seg_sort(seg, -inten)
        seg, d, cc, inten = seg[o], d[o], cc[o], inten[o]
        rank = np.arange(len(seg)) - np.searchsorted(seg, np.arange(len(part)))[seg]
        keep = rank < K
        rows, cols = e0 + seg[keep].astype(np.intp), rank[keep]
        Q[rows, cols] = 1 / d[keep] ** 2
        C[rows, cols] = cc[keep]
        I[rows, cols] = inten[keep]
    return Q, C, I


def quick_scores(Q, C, I, obs, inst, active, masked, grid, cell_range=CELL_RANGE, wide=False,
                 n_disps=QUICK_DISPS, chunk=QUICK_CHUNK, S=None):
    """Approximate scores of entries (rows of quick_lines), for ranking only: _score_one's score
    from the strongest lines at the cell scales grid ((fa, fc) pairs, regular in each) times
    n_disps displacements, each line hitting a peak within its tolerance plus half a grid step
    (the points between). wide: as score_wide weighs it (at least WIDE_MIN_HITS lines, times
    the share of the unexplained area explained)."""
    lo, hi = obs.x[0] + 0.3, obs.x[-1] - 0.3
    P, A, N = obs.pos[active], obs.area[active], obs.net[active]
    E, K = Q.shape
    out = np.full(E, -np.inf)
    if not len(P) or not E:
        return out
    o = np.argsort(P)
    P, A, N = P[o], A[o], N[o]
    ms = np.sort(np.asarray(masked, float))
    total = A.sum()
    g = np.asarray(grid, float).reshape(-1, 2)
    steps = [np.diff(np.unique(g[:, k])) for k in (0, 1)]
    cstep = max([float(v.max()) for v in steps if len(v)], default=0.0)
    disps = np.linspace(-DISP_RANGE, DISP_RANGE, n_disps)
    dstep = disps[1] - disps[0] if n_disps > 1 else 0.0
    pen = CELL_PENALTY * (np.abs(g).max(axis=1) / cell_range) ** 2
    G, Dn = len(g), n_disps
    for e0 in range(0, E, chunk):
        Qc, Cc, Ic = Q[e0:e0 + chunk, None, :], C[e0:e0 + chunk, None, :], I[e0:e0 + chunk]
        ec = len(Ic)
        with np.errstate(invalid="ignore", divide="ignore"):
            d = 1 / np.sqrt((Qc - Cc) / (1 + g[None, :, :1]) ** 2 + Cc / (1 + g[None, :, 1:]) ** 2)   # (e, G, K)
            base = sm.d_to_tth(d, obs.lam)
            th = np.radians(base / 2)
            cs = np.cos(th)
            slack = 0.5 * dstep * cs + 0.5 * cstep * 2 * np.degrees(np.tan(th))
            if S is not None and S[e0:e0 + ec].any():          # the entries' own slack (_slack)
                slack = slack + np.degrees(2 * S[e0:e0 + ec, None, None] * np.tan(th))
            T = (base[:, :, None, :] + disps[None, None, :, None] * cs[:, :, None, :]).reshape(-1, K)
            ok = (T > lo) & (T < hi)
        R = len(T)
        SL = np.broadcast_to(slack[:, :, None, :], (ec, G, Dn, K)).reshape(R, K)
        Ir = np.broadcast_to(Ic[:, None, None, :], (ec, G, Dn, K)).reshape(R, K)
        Tc = np.where(ok, T, lo)
        w, limit, _ = obs.width_limit(Tc, inst["tchz"])
        tw = np.maximum(0.06, w)
        tol = tw + SL
        j, dist = _nearest(P, Tc.ravel())
        j, dist = j.reshape(R, K), dist.reshape(R, K)
        hit = ok & (dist <= tol)
        neutral = np.zeros((R, K), bool)
        if len(ms):
            neutral = ok & (_nearest(ms, Tc.ravel())[1].reshape(R, K) <= tol) & ~hit
        nh = hit.sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            v = np.where(hit, N[j] * w / np.where(Ir > 0, Ir, 1), np.nan)
            v.sort(axis=1)
            rr = np.arange(R)
            a, b = np.clip((nh - 1) // 2, 0, K - 1), np.clip(nh // 2, 0, K - 1)
            k_h = np.where(nh % 2 == 1, v[rr, a], (v[rr, a] + v[rr, b]) / 2)
            det = ok & (k_h[:, None] * Ir / w > DETECT_MARGIN * limit) & ~neutral
            absent = det & ~hit
            isum = (Ir * ((det | hit) & ~neutral)).sum(1)
            hr, hc = np.nonzero(hit)                 # crowd only matters for the lines that hit
            th_, twh = Tc[hr, hc], tw[hr, hc]
            twh = 3 * twh
            if S is not None and SLACK_CROWD and S[e0:e0 + ec].any():
                twh = twh + SLACK_CROWD * np.broadcast_to(np.degrees(2 * S[e0:e0 + ec, None, None] * np.tan(th))[:, :, None, :],
                                                          (ec, G, Dn, K)).reshape(R, K)[hr, hc]
            crowd = np.maximum(np.searchsorted(P, th_ + twh, "right") - np.searchsorted(P, th_ - twh, "left"), 1)
            explained = np.bincount(hr, weights=Ir[hr, hc] / crowd, minlength=R) / isum
            absent_pen = (Ir * absent).sum(1) / isum
            Js = np.sort(np.where(hit, j, -1), axis=1)
            first = (Js >= 0) & np.concatenate([np.ones((R, 1), bool), Js[:, 1:] != Js[:, :-1]], axis=1)
            unexpl = (total - np.where(first, A[np.maximum(Js, 0)], 0).sum(1)) / total
            pens = np.broadcast_to(pen[None, :, None], (ec, G, Dn)).ravel()
            s = (explained - W_ABSENT * absent_pen - W_UNEXPLAINED * unexpl - pens) * np.minimum(1.0, nh / obs.full_lines)
            if obs.cover:
                s = np.where(s > 0, s * np.maximum(1 - unexpl, 0.0) ** obs.cover, s)
            if wide:
                s = np.where(nh >= WIDE_MIN_HITS, s * np.maximum(1 - unexpl, 0.0) ** max(0.0, 1.0 - obs.cover), -np.inf)
            s = np.where((nh > 0) & (isum > 0), s, -np.inf)
        out[e0:e0 + ec] = s.reshape(ec, -1).max(1)
    return out


# --------------------------------------------------------------------------
# Grouping
# --------------------------------------------------------------------------
def smeared(cand, d_range, step=0.0005, sigma=0.002):
    """Stick pattern smeared on a ln(d) grid: an isotropic cell scale is then a
    plain shift, so look-alikes measured at other T or by other authors still match."""
    u = np.arange(np.log(d_range[0]), np.log(d_range[1]), step)
    d = np.asarray(cand["d"], dtype=float)
    ok = (d > d_range[0]) & (d < d_range[1])
    v = np.zeros_like(u)
    ud, ii = np.log(d[ok]), np.asarray(cand["I"], dtype=float)[ok]
    if len(ud) and len(u):
        # each stick touches only the grid points within 4σ: index them directly, not the whole grid
        w = int(np.ceil(4 * sigma / step)) + 1
        j = np.floor((ud - u[0]) / step).astype(int)[:, None] + np.arange(-w, w + 2)
        jc = np.clip(j, 0, len(u) - 1)
        dist = u[jc] - ud[:, None]
        sel = (j >= 0) & (j < len(u)) & (np.abs(dist) < 4 * sigma)
        np.add.at(v, jc[sel], (ii[:, None] * np.exp(-0.5 * (dist / sigma) ** 2))[sel])
    n = np.linalg.norm(v)
    return v / n if n else v


def _smear_entry(cand, d_range, k, u, step=0.0005, sigma=0.002):
    """group()'s cache entry of cand: (v = smeared(cand, d_range) on the grid u (made once by
    the caller, as smeared makes it), the block sums of v^2 over k grid points, the norms of
    their 3-block windows, the grid points within k of a non-zero v). The same values as
    smeared and the per-entry arithmetic it replaces, bit for bit, with less work: the Gaussian
    only where it is used, the non-zero neighbourhood by running counts, no padding calls."""
    G = len(u)
    d = np.asarray(cand["d"], dtype=float)
    ok = (d > d_range[0]) & (d < d_range[1])
    v = np.zeros(G)
    ud, ii = np.log(d[ok]), np.asarray(cand["I"], dtype=float)[ok]
    if len(ud) and G:
        w = int(np.ceil(4 * sigma / step)) + 1
        j = np.floor((ud - u[0]) / step).astype(int)[:, None] + np.arange(-w, w + 2)
        jc = np.clip(j, 0, G - 1)
        dist = u[jc] - ud[:, None]
        sel = (j >= 0) & (j < G) & (np.abs(dist) < 4 * sigma)
        # bincount adds in the same order as np.add.at, from zero
        v = np.bincount(jc[sel], weights=np.broadcast_to(ii[:, None], sel.shape)[sel]
                        * np.exp(-0.5 * (dist[sel] / sigma) ** 2), minlength=G)
    n = np.linalg.norm(v)
    if n:
        v = v / n
    nb = -(-G // k)
    vv = np.zeros(nb * k)
    vv[:G] = v * v
    sq = vv.reshape(-1, k).sum(axis=1)
    win = sq.copy()
    win[:-1] += sq[1:]
    win[1:] += sq[:-1]
    win = np.sqrt(win)
    c = np.zeros(G + 2 * k + 1, np.int32)               # c[k + 1 + p]: non-zero points in 0..p
    np.cumsum(v != 0, out=c[k + 1:k + 1 + G])
    c[k + 1 + G:] = c[k + G]
    cols = np.flatnonzero(c[2 * k + 1:] > c[:G])
    return v, sq, win, cols


def _lags(step=0.0005):
    """GROUP_SHIFT as a number of grid steps."""
    return int(round(GROUP_SHIFT / step))


def _shifted(a, k):
    """Rows: a shifted by -k..k with zeros shifted in, so that rows @ b is a's overlap with b at each lag."""
    return np.lib.stride_tricks.sliding_window_view(np.pad(a, k), len(a))


def similarity(a, b, step=0.0005):
    """Best normalised overlap of two smeared patterns over shifts within GROUP_SHIFT."""
    return max(0.0, float((_shifted(a, _lags(step)) @ b).max()))


def is_preferred(m):
    """Whether the library marks a scored entry as preferred."""
    r = m["cand"]["row"]
    return "preferred" in r.keys() and bool(r["preferred"])


def group(scored, obs, sample_t, tick=None, cache=None, best_only=False, limit=None):
    """Greedy grouping of entries whose stick patterns look alike: best score first, each joins
    the first group whose leader (best member) it resembles, else leads a new one. An entry the
    user flagged preferred (library.py prefer) is its group's representative; otherwise
    _choose_reps picks it among the near-best members. tick: called as tick(what, done,
    total), what = 'patterns' (smearing the sticks) then 'look-alikes' (grouping); it may raise
    to stop. cache: a dict kept by the caller for one pattern, holding each entry's smeared
    pattern between calls. best_only: return only the best group (the first: its leader has the
    top score, and every entry like that leader joins it, as in the full grouping), for the
    residual rounds after the first, which use nothing else.
    limit: build only the first `limit` groups (the best: groups are made in score order). They
    come out exactly as in the full grouping, members included, since an entry joins the first
    group (in that order) whose leader it resembles: once `limit` groups exist, the other entries
    are compared with those leaders only, and the ones like none of them are left out. Without it
    every entry is compared with every group so far, which grows with the square of the number
    of entries (tens of thousands: minutes)."""
    tt = np.array([max(obs.x[0], 1.0), obs.x[-1]])      # data from 2θ = 0 would give d = ∞
    d_hi, d_lo = (float(v) for v in obs.lam / (2 * np.sin(np.radians(tt) / 2)))
    n = len(scored)
    k = _lags()
    cache = {} if cache is None else cache

    # A cheap upper bound first: on blocks of k grid points, v shifted by at most k and seen from
    # block B lies in blocks B-1..B+1, so (Cauchy-Schwarz) its overlap with a leader is at most
    # sum over B of |v on B-1..B+1| |leader on B|. Leaders whose bound is below GROUP_SIMILARITY
    # cannot match and are skipped; the rest get the exact comparison, so the groups are the same.
    u = np.arange(np.log(d_lo), np.log(d_hi), 0.0005)    # smeared's grid
    vecs = {}
    for i, c in enumerate(scored):
        if tick:
            tick("patterns", i, n)
        if c["id"] not in cache:
            cache[c["id"]] = _smear_entry(c["cand"], (d_lo, d_hi), k, u)
        vecs[c["id"]] = cache[c["id"]]

    def overlaps(v, cols, leaders):
        """v's best overlap with each leader row, at every lag in one product, over the grid
        points cols where some shift of v is non-zero (the rest add nothing)."""
        return (_shifted(v, k)[:, cols] @ leaders[:, cols].T).max(axis=0)

    ranked = sorted(scored, key=lambda c: -c["score"])
    if best_only and ranked:
        v0, sq0, _, _ = vecs[ranked[0]["id"]]
        lead0, bn0 = v0[None, :], np.sqrt(sq0)[None, :]
        members = [ranked[0]]
        for i, c in enumerate(ranked[1:], 1):
            if tick:
                tick("look-alikes", i, n)
            v, _, win, cols = vecs[c["id"]]
            if (bn0 @ win)[0] >= GROUP_SIMILARITY * (1 - 1e-9) and overlaps(v, cols, lead0)[0] >= GROUP_SIMILARITY:
                members.append(c)
        if tick:
            tick("look-alikes", n, n)
        groups = [dict(members=members)]
        _choose_reps(groups, sample_t)
        return groups

    groups, lead, lead_bn = [], None, None      # leaders' vectors and block norms, one row per group
    for i, c in enumerate(ranked):
        if tick:
            tick("look-alikes", i, n)
        v, sq, win, cols = vecs[c["id"]]
        hit = None
        if groups:
            maybe = np.flatnonzero(lead_bn[:len(groups)] @ win >= GROUP_SIMILARITY * (1 - 1e-9))
            if len(maybe):
                ok = np.flatnonzero(overlaps(v, cols, lead[maybe]) >= GROUP_SIMILARITY)
                hit = int(maybe[ok[0]]) if len(ok) else None
        if hit is not None:
            groups[hit]["members"].append(c)
            continue
        if limit is not None and len(groups) >= limit:     # would lead a group past the limit
            continue
        if lead is None or len(groups) == len(lead):
            size = max(64, 2 * len(groups))
            lead = np.vstack([lead, np.zeros((size - len(groups), len(v)))]) if lead is not None \
                else np.zeros((size, len(v)))
            lead_bn = np.vstack([lead_bn, np.zeros((size - len(groups), len(sq)))]) if lead_bn is not None \
                else np.zeros((size, len(sq)))
        lead[len(groups)] = v
        lead_bn[len(groups)] = np.sqrt(sq)
        groups.append(dict(members=[c]))
    if tick:
        tick("look-alikes", n, n)
    _choose_reps(groups, sample_t)
    return groups


NEAR_T = 30.0               # K: an entry measured this near the sample temperature counts as at it


def has_thermal(cand):
    """smcommon.thermal_in_cif of a candidate, read once; False when its CIF cannot be read."""
    if "thermal" not in cand:
        row = cand["row"]
        try:
            f = sm.cif_file(cand["folder"], row["cif_path"]) if "folder" in cand else row.lib.cif_file(row.i)
            cand["thermal"] = sm.thermal_in_cif(Path(f).read_text(encoding="utf-8", errors="replace"))
        except (OSError, AttributeError, TypeError):
            cand["thermal"] = False
    return cand["thermal"]


def _compound(row):
    """An entry's elements and space group: the entries that agree are taken as one compound."""
    return frozenset(sm.parse_formula(row["formula"] or "")), re.sub(r"\s+", "", (row["sg"] or "").split(":")[0]).lower()


def _choose_reps(groups, sample_t):
    """Each group's score (its leader's) and representative: a preferred entry, else of the members
    scoring within 20% of the best, those of the compound of the one nearest the sample temperature (no
    temperature given, or within NEAR_T, counts as at it), and of these the first whose CIF has
    thermal parameters above zero: an entry without them is often old, or its atoms are not refined."""
    for g in groups:
        top = g["members"][0]["score"]
        g["score"] = top
        pref = [m for m in g["members"] if is_preferred(m)]
        if pref:
            g["rep"] = max(pref, key=lambda m: m["score"])
            continue
        near = [m for m in g["members"] if m["score"] >= top - 0.2 * abs(top)]

        def tkey(m):
            t = m["cand"]["row"]["temperature"]
            return (0.0 if t is None else max(0.0, abs(t - sample_t) - NEAR_T), -m["score"])
        near.sort(key=tkey)
        kind = _compound(near[0]["cand"]["row"])
        same = [m for m in near if _compound(m["cand"]["row"]) == kind]
        g["rep"] = same[0] if len(same) == 1 else next((m for m in same if has_thermal(m["cand"])), same[0])
    return groups


# --------------------------------------------------------------------------
# Screen
# --------------------------------------------------------------------------
def high_pressure(r):
    """Whether an entry was measured above HIGH_PRESSURE_KPA."""
    return r["pressure"] is not None and r["pressure"] > HIGH_PRESSURE_KPA


def _connect_ro(lib):
    """Open the full library read-only, rows by name."""
    import sqlite3
    db = Path(lib) if Path(lib).is_file() else Path(lib) / sm.DB_NAME    # the master's file or its folder
    conn = sqlite3.connect(db.resolve().as_uri() + "?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    return conn


def open_readonly(lib, inst):
    """The library read-only, for callers that must not change it (e.g. the plotter): refused
    if its intensities were computed for another instrument (open_db would recompute them)."""
    conn = _connect_ro(lib)
    row = conn.execute("SELECT name, hash FROM instrument WHERE id = 1").fetchone()
    if row is None or row["hash"] != inst["hash"]:
        raise ValueError(f"the library's intensities are for {row['name'] if row else 'no instrument'}, "
                         f"not {inst['name']}: run scoring.py once to recompute them")
    return conn


class ScreenStopped(Exception):
    """Raised by screen() when its progress callback asks it to stop."""


# --------------------------------------------------------------------------
# Scoring many entries in worker processes
# --------------------------------------------------------------------------
N_WORKERS = max(1, (os.cpu_count() or 1) - 1)     # one core left for the caller (e.g. the plotter)
PARALLEL_MIN = 1000     # fewer entries are scored in this process: starting the workers costs more than
                        # they save (i7-1165G7, 18 Dec 2026: 333 entries 1.1 s here, 2.7 s in a new pool)
PARALLEL_WARM = 100     # as few as this once the workers are running (score_best's entries)
BATCH = 25              # entries per task: progress and Stop act between batches
_worker_conns = {}


def _worker_init():
    """Workers run below normal priority, so the machine (and the plotter) stays responsive, and end
    when the program that started them does, however it ends (the plotter's idle exit, a kill)."""
    import multiprocessing as mp
    import threading
    parent = mp.parent_process()

    def end_with_parent():
        """Wait for the parent process to go, then end this one."""
        parent.join()
        os._exit(0)
    if parent is not None:
        threading.Thread(target=end_with_parent, daemon=True, name="end-with-parent").start()
    try:
        if os.name == "nt":
            import ctypes
            k32 = ctypes.windll.kernel32
            k32.SetPriorityClass(k32.GetCurrentProcess(), 0x4000)    # BELOW_NORMAL_PRIORITY_CLASS
        else:
            os.nice(5)
    except Exception:                                # noqa: BLE001 - priority is a nicety
        pass


QUICK_PARALLEL = 20_000     # quick_scores of this many entries or more runs in the workers
QUICK_TASK = 8_000          # entries per task


def _quick_batch(Q, C, I, S, obs, inst, active, masked, grid, cell_range, wide):
    """In a worker: quick_scores of these rows."""
    return quick_scores(Q, C, I, obs, inst, active, masked, grid, cell_range, wide=wide, S=S)


_CELL_KEYS = ("entry_id", "a", "b", "c", "al", "be", "ga")


def _for_worker(cand, kind):
    """What a worker needs of a candidate (less to pickle): its lines, and of its row nothing for
    score_phase, the cell for score_wide (is_uniaxial, uniaxial_form)."""
    c = {k: v for k, v in cand.items() if k not in ("row", "hkl")}
    if kind == "wide":
        r = cand["row"]
        c["row"] = {k: r[k] for k in _CELL_KEYS}
    return c


def _score_batch(kind, lib, cands, obs, inst, active, masked):
    """In a worker: score_phase (kind 'normal') or score_wide ('wide', on the worker's own
    read-only connection) of each entry, None where it has no score."""
    if kind == "wide":
        if lib not in _worker_conns:     # a compressed library needs none (its lines carry l)
            _worker_conns[lib] = None if compressed_lib(lib) is not None else _connect_ro(lib)
        conn = _worker_conns[lib]
        return [score_wide(conn, c, obs, inst, active, masked) for c in cands]
    return [score_phase(c, obs, inst, active, masked) for c in cands]


class _main_not_reimported:
    """While worker processes start: a spawned process normally imports the parent's main script
    first (as __mp_main__), which for topasaid_plotter means dash and plotly, several seconds per
    worker. The workers run only scoring._score_batch, so the main script's name is hidden while
    they start and restored after (the parent's own code never reads it)."""

    def __enter__(self):
        import sys
        self.main = sys.modules.get("__main__")
        self.saved = {k: self.main.__dict__[k] for k in ("__file__", "__spec__")
                      if self.main is not None and k in self.main.__dict__}
        for k in self.saved:
            if k == "__file__":
                del self.main.__dict__[k]
            else:
                self.main.__dict__[k] = None
        return self

    def __exit__(self, *exc):
        if self.main is not None:
            self.main.__dict__.update(self.saved)
        return False


class WorkersFailed(Exception):
    """The worker processes could not be started or died: score in this process."""


class Workers:
    """The worker processes of one screen, started at its first large set of entries; scores
    come back in the entries' order, so the screen's results are the same as scoring here."""

    def __init__(self, lib):
        self.lib, self.ex, self.failed = str(lib), None, False

    def usable(self, n):
        """Worth using for n entries: PARALLEL_MIN or more, or PARALLEL_WARM once started."""
        return n >= (PARALLEL_MIN if self.ex is None else PARALLEL_WARM) and N_WORKERS > 1 and not self.failed

    def score(self, kind, cands, obs, inst, active, masked, report):
        """Scores of cands (score dicts or None); report(done) after each finished batch (it
        may raise ScreenStopped). Raises WorkersFailed if the processes cannot be used."""
        from concurrent.futures import ProcessPoolExecutor, as_completed
        try:
            if self.ex is None:
                import multiprocessing as mp
                self.ex = ProcessPoolExecutor(N_WORKERS, mp_context=mp.get_context("spawn"),
                                              initializer=_worker_init)
            cands = [_for_worker(c, kind) for c in cands]
            with _main_not_reimported():             # the workers start as the tasks are submitted
                futs = {self.ex.submit(_score_batch, kind, self.lib, cands[i:i + BATCH], obs, inst, active,
                                       masked): i
                        for i in range(0, len(cands), BATCH)}
        except Exception as e:                       # noqa: BLE001 - scored here instead
            self.failed = True
            raise WorkersFailed(str(e)) from e
        out, done = [None] * len(cands), 0
        try:
            report(0)
            for f in as_completed(futs):
                i = futs[f]
                try:
                    part = f.result()
                except Exception as e:                   # noqa: BLE001
                    from concurrent.futures.process import BrokenProcessPool
                    if isinstance(e, BrokenProcessPool):
                        self.failed = True
                        raise WorkersFailed(str(e)) from e
                    raise
                out[i:i + len(part)] = part
                done += len(part)
                report(done)
        except BaseException:
            for f in futs:                               # Stop (or an error): batches not started are
                f.cancel()                               # dropped, so a kept pool is free at once
            raise
        return out

    def quick(self, Q, C, I, S, obs, inst, active, masked, grid, cell_range, wide, report):
        """quick_scores of the rows of Q, C, I (S: their slack or None) in the workers, in tasks
        of QUICK_TASK rows: each row's score is computed on its own, so the values are the same
        as in this process. report(done) after each task. Raises WorkersFailed as score does."""
        from concurrent.futures import ProcessPoolExecutor, as_completed
        n = len(Q)
        try:
            if self.ex is None:
                import multiprocessing as mp
                self.ex = ProcessPoolExecutor(N_WORKERS, mp_context=mp.get_context("spawn"),
                                              initializer=_worker_init)
            with _main_not_reimported():
                futs = {self.ex.submit(_quick_batch, Q[i:i + QUICK_TASK], C[i:i + QUICK_TASK], I[i:i + QUICK_TASK],
                                       None if S is None else S[i:i + QUICK_TASK], obs, inst, active, masked,
                                       grid, cell_range, wide): i
                        for i in range(0, n, QUICK_TASK)}
        except Exception as e:                       # noqa: BLE001
            self.failed = True
            raise WorkersFailed(str(e)) from e
        out, done = np.full(n, -np.inf), 0
        try:
            report(0)
            for f in as_completed(futs):
                i = futs[f]
                try:
                    part = f.result()
                except Exception as e:                   # noqa: BLE001
                    from concurrent.futures.process import BrokenProcessPool
                    if isinstance(e, BrokenProcessPool):
                        self.failed = True
                        raise WorkersFailed(str(e)) from e
                    raise
                out[i:i + len(part)] = part
                done += len(part)
                report(done)
        except BaseException:
            for f in futs:
                f.cancel()
            raise
        return out

    def close(self):
        """Stop the workers; batches not started are cancelled (after Stop, say)."""
        if self.ex is not None:
            self.ex.shutdown(wait=False, cancel_futures=True)
            self.ex = None


_KEPT = {}                  # library -> Workers kept between screens (screen(keep_workers=True))


def close_workers():
    """Stop the worker processes kept between screens (keep_workers)."""
    for w in _KEPT.values():
        w.close()
    _KEPT.clear()


def screen(pattern, lib, elements=None, require=None, out=None, sample_t=293.0,
           shortlist=20, rounds=3, echo=True, include_molecular=False,
           xy=None, entry_ids=None, write=True, readonly=False, sig_mult=None, progress=None,
           parallel=True, instrument=None, slits=None, wavelength=None, fixed=None, round_done=None,
           quick=False, chemistry=None, keep_workers=False, leave_out=(), no_organic=False, keep_library=False,
           analogues=True):
    """The screen. keep_workers: keep the worker processes for the next screen of the same
    library (the plotter: saves starting them each Score; close_workers() stops them).
    chemistry: a query in the plotter's search syntax (parse_chemistry; with or instead of
    elements / require), e.g. 'Ba-[TM]-O n<=3 !Co'. xy: (x, y) arrays instead of reading
    `pattern` (then only its name is used);
    entry_ids: score only these entries (no analogue search outside them); write: write
    <stem>_screen.json; readonly: open the library read-only (open_readonly); sig_mult: the peak
    search threshold in sigma (default SIG_MULT); progress: called as progress(stage, done, total)
    while entries are scored and grouped; when it returns False the screen raises ScreenStopped.
    parallel: score PARALLEL_MIN or more entries at once in N_WORKERS processes (same results).
    instrument, slits, wavelength: the pattern's instrument (sm.load_instrument): an entry of
    topas-inp-writer's instrument_descriptions.toml, fixed / variable slits, and λ for an entry
    that needs one; default the skill's instrument.toml.
    fixed: entry ids taken as found before the rounds (the plotter's More rounds: the phases
    already picked or ticked), in order: each is scored on what is still unexplained and its
    matched peaks explained; it leads the shortlist with round 'fixed'. `rounds` then counts the
    rounds after them. round_done: called as round_done(n) after residual round n; when it
    returns False the rounds end there and the wide-cell pass is skipped (Stop after this round).
    quick: score only the entries ranked highest by an approximate score (quick_scores): much
    faster on a large library, usually the same picks, but not guaranteed; the report then says
    how many entries were scored (key 'quick').
    leave_out, no_organic: entries not to search (left_out); the report says so (key 'left_out'), and
    verify.py's weak-phase sweep leaves them out too. keep_library: keep a full library's candidates in
    memory for the next pattern searched in the same way. analogues: False: no analogue search when the
    main phase is missing (it reads the whole library)."""
    workers = None
    if parallel:
        workers = _KEPT.get(str(lib)) if keep_workers else None
        if workers is None or workers.failed:
            if workers is not None:
                workers.close()              # a kept pool that broke
            workers = Workers(lib)
            if keep_workers:
                close_workers()              # one kept pool: another library's goes
                _KEPT[str(lib)] = workers
    try:
        return _screen(pattern, lib, elements, require, out, sample_t, shortlist, rounds, echo,
                       include_molecular, xy, entry_ids, write, readonly, sig_mult, progress, workers,
                       sm.load_instrument(instrument, slits, wavelength), fixed, round_done, quick, chemistry,
                       set(leave_out), no_organic, keep_library, analogues)
    finally:
        if workers is not None and not keep_workers:
            workers.close()


def _screen(pattern, lib, elements, require, out, sample_t, shortlist, rounds, echo,
            include_molecular, xy, entry_ids, write, readonly, sig_mult, progress, workers, inst,
            fixed=None, round_done=None, quick=False, chemistry=None, leave_out=frozenset(), no_organic=False,
            keep_library=False, want_analogues=True):
    """The work of screen(), which documents the arguments; inst: the instrument, loaded; workers: the worker
    processes, or None. Returns the report."""
    lib = Path(lib)
    parse_chemistry(chemistry)          # a bad query stops here, before anything is loaded
    clib = compressed_lib(lib)           # a compressed library (pxrd_compressed), or None: the master
    if clib is None and lib.is_file():   # the master given as its file: the rest works on its folder
        lib = lib.parent
    if clib is None and not (lib / sm.DB_NAME).is_file():   # open_db would create an empty one
        raise SystemExit(f"No library in {lib}. Either:\n"
                         "  - pass --lib LIB (or set TOPAS_SEARCH_LIB), if you have one;\n"
                         "  - download a ready-made one (COD inorganic entries, 6 MB; 'all' for organic too, 48 MB):\n"
                         f'      python "{sm.TIW_SCRIPTS / "get_database.py"}" inorganic\n'
                         "  - build your own with library.py fetch / import_cifs.py.")
    import library as L
    # the library's stored intensities stay for the default instrument; another instrument's
    # are computed in memory (load_candidates, uniaxial_form)
    base = sm.load_instrument()
    if clib is not None:
        conn, libdir = None, Path(clib.folder)
    else:
        conn, libdir = (open_readonly(lib, base) if readonly else L.open_db(lib, base)), lib
    if xy is not None:
        x, y = (np.asarray(v, dtype=float) for v in xy)
    else:
        out = Path(out or Path.cwd()).resolve()
        out.mkdir(parents=True, exist_ok=True)
        x, y = read_pattern(pattern, out / "work")
    warnings, cut_note = [], None
    if clib is not None and clib.meta.get("dmin"):
        # the library has no lines below its dmin: peaks beyond it cannot be explained, so they
        # are left out instead of counting as unexplained for every entry
        top = float(sm.d_to_tth(float(clib.meta["dmin"]), inst["wavelength"]))
        if np.isfinite(top) and x[-1] > top + 0.5:
            keep = x <= top + 0.5
            x, y = x[keep], y[keep]
            cut_note = (f"pattern used to {top:.1f} deg 2-theta only: the compressed library's lines stop at "
                        f"d = {clib.meta['dmin']} A")
    obs = Observed(x, y, inst["wavelength"], inst["mono_deg"], inst["lam_lines"], sig_mult)
    area0 = obs.area.copy()

    cands, excluded = [], []
    loaded = (compressed_candidates(clib, inst, elements, require, excluded, include_molecular, entry_ids, chemistry)
              if clib is not None else
              load_candidates(conn, inst, elements, require, excluded, include_molecular, entry_ids, chemistry,
                              leave_out, no_organic, keep_library))
    if clib is not None and (leave_out or no_organic):
        loaded = [c for c in loaded if not left_out(c["row"], leave_out, no_organic)]
    if clib is not None and loaded:      # the same test from the library's array (no per-row reads)
        with np.errstate(invalid="ignore"):
            hp = clib.P[np.array([c["row"].i for c in loaded], dtype=np.intp)] > HIGH_PRESSURE_KPA
    else:
        hp = [high_pressure(c["row"]) for c in loaded]
    for c, h in zip(loaded, hp):
        if h:
            r = c["row"]
            excluded.append(dict(entry_id=r["entry_id"], formula=r["formula"],
                                 reason=f"recorded at high pressure ({r['pressure']:g} kPa)"))
            continue
        cands.append(c)
    cands = cold_organics(cands, sample_t, clib)
    if quick is None:                        # automatic
        quick = len(cands) > QUICK_AUTO
    if not elements and not chemistry and len(cands) > WIDE_SEARCH:   # no chemistry: few-line chance matches
        obs.full_lines = FULL_LINES_WIDE
        obs.cover = NOCHEM_COVER
    elif CHEM_COVER:
        obs.cover = CHEM_COVER

    sat = obs.satellite != ""
    active = ~sat
    masked = np.zeros(0)
    picked, all_first, first_scored = [], None, None
    # round 1's groups: the shortlist's slots, plus a margin for the groups that later picks take
    # (a group sharing an entry with a pick is skipped); more are built below if it runs short
    first_limit = shortlist + 2 * (rounds + 2) + len(fixed or ())
    smear_cache = {}                     # each entry's smeared stick pattern, for group()
    remaining = {c["row"]["entry_id"]: c for c in cands}

    def tick(stage, i, n, every=10):
        if progress is not None and (i % every == 0 or i == n) and progress(stage, i, n) is False:
            raise ScreenStopped(stage)

    forms = {}                           # uniaxial forms made for the wide-cell pass's bounds, by id

    def uni_flags(cs):
        """is_uniaxial of each candidate's row; on a compressed library from its cells at once."""
        if clib is not None:
            return is_uniaxial_array(clib.cell[np.array([c["row"].i for c in cs], dtype=np.intp)]) \
                if cs else np.zeros(0, bool)
        return np.array([is_uniaxial(c["row"]) for c in cs], bool)

    def qscores(Q, C, I, grid, cell_range=CELL_RANGE, wide=False, S=None, stage="ranking"):
        """quick_scores, in the workers for QUICK_PARALLEL entries or more (the same values)."""
        if workers is not None and len(Q) >= QUICK_PARALLEL and N_WORKERS > 1 and not workers.failed:
            try:
                return workers.quick(Q, C, I, S, obs, inst, active, masked, grid, cell_range, wide,
                                     lambda done: tick(stage, done, len(Q), every=1))
            except WorkersFailed:
                pass
        return quick_scores(Q, C, I, obs, inst, active, masked, grid, cell_range, wide=wide, S=S)

    def score_list(kind, items, stage):
        """Score dicts (None where no score) of the (id, cand) items, in their order: score_phase
        (kind 'normal') or score_wide ('wide'), in the workers when there are many."""
        n = len(items)
        res = None
        if workers is not None and workers.usable(n):
            try:
                res = workers.score(kind, [c for _, c in items], obs, inst, active, masked,
                                    lambda done: tick(stage, done, n, every=1))
            except WorkersFailed:
                res = None
        if res is None:
            res = []
            for i, (eid, c) in enumerate(items):
                tick(stage, i, n)
                res.append(score_wide(conn, c, obs, inst, active, masked, forms.get(eid)) if kind == "wide"
                           else score_phase(c, obs, inst, active, masked))
            tick(stage, n, n)
        return res

    def score_all(kind, items, stage):
        """[(id, cand, score dict)] of the (id, cand) items with a score, in their order."""
        return [(eid, c, s) for (eid, c), s in zip(items, score_list(kind, items, stage)) if s is not None]

    def bound_blocks(kind, uni, level):
        """Cell-scale blocks (fa0, fa1, fc0, fc1) for score_bounds: the normal grid whole; the
        wide-cell grid (21 steps) whole, in blocks of 7 steps, or of 3 (a and c apart: uniaxial)."""
        if kind == "normal":
            return [(-CELL_RANGE, CELL_RANGE, -CELL_RANGE, CELL_RANGE)]
        fs = np.linspace(-WIDE_CELL_RANGE, WIDE_CELL_RANGE, 21)
        size = (21, 7, 3)[level]
        spans = [(fs[i], fs[min(i + size, 21) - 1]) for i in range(0, 21, size)]
        return [(a0, a1, c0, c1) for a0, a1 in spans for c0, c1 in spans] if uni else \
            [(a0, a1, a0, a1) for a0, a1 in spans]

    def score_best(kind, items, stage, seed=()):
        """For the rounds after the first and the wide-cell pass, which use only the best
        look-alike group: score_all's list, but of the entries that can matter only: those whose
        bound (score_bounds) reaches the best score found, and those like the best entry (its
        group's members). group(..., best_only=True) on it gives the group the whole list gives:
        every entry left out scores below the best (its bound is lower), and resembles it not.
        When the best is below what the caller accepts (normal: 0; wide: WIDE_MIN_SCORE), the
        list holds the best found, and every entry left out scores below that limit.
        seed: ids scored first (the previous round's best), for a high first threshold."""
        n = len(items)
        if not BOUND or n < BOUND_MIN:
            return score_all(kind, items, stage)
        wide = kind == "wide"
        floor = WIDE_MIN_SCORE if wide else 0.0
        res = {}

        def exact(idx):
            idx = [i for i in idx if i not in res]
            for i, sc in zip(idx, score_list(kind, [items[i] for i in idx], stage)):
                res[i] = sc

        tick(stage, 0, n)
        if wide:
            uni = uni_flags([c for _, c in items])
            need = [items[i] for i in np.flatnonzero(uni) if items[i][0] not in forms]
            for (eid, _), f in zip(need, uniaxial_forms(conn, [c for _, c in need], inst)):
                forms[eid] = f
            cs = [forms[eid] if u else c for (eid, c), u in zip(items, uni)]
        else:
            uni = np.zeros(n, bool)
            cs = [c for _, c in items]
        pos = {eid: i for i, (eid, _) in enumerate(items)}
        exact([pos[eid] for eid in seed if eid in pos])

        def bounds(idx, level):
            """Upper bounds (score_bounds) of the items idx (others -inf) at a block level."""
            ub = np.full(n, -np.inf)
            for u in (False, True):
                sel = idx[uni[idx] == u]
                if len(sel):
                    ub[sel] = score_bounds([cs[i] for i in sel], obs, inst, active, masked,
                                           bound_blocks(kind, u, level), DISP_RANGE + (0.025 if wide and u else 0.0),
                                           WIDE_MIN_HITS if wide else 1, wide)
            return ub

        alive = np.arange(n)
        levels = (0, 1, 2) if wide else (0,)
        for level in levels:
            ub = bounds(alive, level)
            order = alive[np.argsort(-ub[alive], kind="stable")]
            if level != levels[-1]:
                # coarse bounds rank the entries poorly: the finest bounds of the highest few pick
                # the entries scored for the threshold
                head = order[:BOUND_PROBE]
                fine = bounds(head, levels[-1])
                exact([i for i in head[np.argsort(-fine[head], kind="stable")][:BOUND_FIRST] if np.isfinite(fine[i])])
            exact([i for i in order[:BOUND_FIRST] if np.isfinite(ub[i])])
            thr = max([floor] + [sc["score"] for sc in res.values() if sc is not None])
            before = len(alive)
            alive = np.array([i for i in order if ub[i] >= thr and i not in res], dtype=np.intp)
            if not len(alive) or len(alive) > BOUND_KEEP * before:
                break                    # finer blocks would cost more than they save
        exact(list(alive))
        found = [i for i in sorted(res) if res[i] is not None]
        top = max((res[i]["score"] for i in found), default=None)
        if top is not None and (top > floor or (wide and top >= floor)):
            # the entries like the best one, which its group takes whatever they score
            lead = next(i for i in found if res[i]["score"] == top)
            rest = [i for i in range(n) if i not in res]
            if rest:
                probe = [dict(id=items[lead][0], cand=items[lead][1], score=1.0)] + \
                    [dict(id=items[i][0], cand=items[i][1], score=-np.inf) for i in rest]
                alike = {m["id"] for m in group(probe, obs, sample_t, None, smear_cache, best_only=True)[0]["members"][1:]}
                exact([i for i in rest if items[i][0] in alike])
        tick(stage, n, n)
        return [(items[i][0], items[i][1], res[i]) for i in sorted(res) if res[i] is not None]

    first_state = {}                     # round 1 pruned: what complete_first needs
    qlines, qwide, quick_n = {}, {}, {}  # quick: quick_lines of every candidate, of the wide-cell
                                         # pass's (uniaxial forms), by id; entries scored per stage

    def wide_rank(items, fcache=None, qcache=None, stage="ranking"):
        """Approximate wide-cell scores (quick_scores, wide) of the (id, cand) items, for ranking;
        uniaxial entries by their uniaxial forms. fcache, qcache: the forms and quick lines made,
        by id (default: the screen's own, kept for its next pass)."""
        fcache = forms if fcache is None else fcache
        qcache = qwide if qcache is None else qcache
        n = len(items)
        uni = uni_flags([c for _, c in items])
        need = [items[i] for i in np.flatnonzero(uni) if items[i][0] not in fcache]
        for (eid, _), f in zip(need, uniaxial_forms(conn, [c for _, c in need], inst)):
            fcache[eid] = f
        need = [(eid, fcache[eid] if u else c) for (eid, c), u in zip(items, uni) if eid not in qcache]
        for (eid, _), q, cc, ii in zip(need, *quick_lines([c for _, c in need], obs)):
            qcache[eid] = (q, cc, ii)
        fs = np.linspace(-WIDE_CELL_RANGE, WIDE_CELL_RANGE, QUICK_WIDE_CELLS)
        fu = np.linspace(-WIDE_CELL_RANGE, WIDE_CELL_RANGE, QUICK_WIDE_AC)
        p = np.full(n, -np.inf)
        for u, grid in ((False, [(f, f) for f in fs]), (True, [(fa, fc) for fa in fu for fc in fu])):
            sel = np.flatnonzero(uni == u)
            if len(sel):
                q, cc, ii = (np.array([qcache[items[i][0]][k] for i in sel]) for k in range(3))
                sl = np.array([items[i][1].get("slack", 0.0) for i in sel])
                p[sel] = qscores(q, cc, ii, grid, WIDE_CELL_RANGE, wide=True, S=sl if sl.any() else None, stage=stage)
        return p

    def score_quick(kind, items, stage, share, seed=(), limit=None):
        """The quick screen's score_all list, of fewer entries: the seed ids, then batches of the
        entries of highest approximate score (quick_scores; batch = share: (fraction of the
        entries, at least)) until a batch changes nothing that matters: the leaders of the
        first QUICK_STABLE look-alike groups (round 1; `limit` groups are built), else the
        best score."""
        n = len(items)
        frac, least = share
        m = max(least, int(np.ceil(frac * n)))
        if m >= n:
            quick_n[stage] = n
            return score_all(kind, items, stage)
        wide = kind == "wide"
        tick(stage, 0, n)
        if wide:
            p = wide_rank(items, stage=f"{stage} ranking")
        else:
            if not qlines:
                q, cc, ii = quick_lines(cands, obs)
                sl = np.array([c.get("slack", 0.0) for c in cands])
                qlines.update(Q=q, C=cc, I=ii, S=sl if sl.any() else None,
                              row={c["row"]["entry_id"]: i for i, c in enumerate(cands)})
            rows = np.array([qlines["row"][eid] for eid, _ in items], dtype=np.intp)
            fs = np.linspace(-CELL_RANGE, CELL_RANGE, QUICK_CELLS)
            p = qscores(qlines["Q"][rows], qlines["C"][rows], qlines["I"][rows], [(f, f) for f in fs],
                        S=None if qlines["S"] is None else qlines["S"][rows], stage=f"{stage} ranking")
        order = np.argsort(-p, kind="stable")
        order = order[np.isfinite(p[order])]
        res = {}

        def exact(idx):
            idx = [i for i in idx if i not in res]
            for i, sc in zip(idx, score_list(kind, [items[i] for i in idx], stage)):
                res[i] = sc

        pos = {eid: i for i, (eid, _) in enumerate(items)}
        exact([pos[eid] for eid in seed if eid in pos])
        leaders = None
        for start in range(0, len(order), m):
            batch = [int(i) for i in order[start:start + m] if i not in res]
            exact(batch)
            found = [i for i in sorted(res) if res[i] is not None]
            if limit is not None:
                # round 1: stop when a batch changes none of the first QUICK_STABLE groups' leaders
                # (the shortlist's tail may differ from the full screen's)
                groups = group([dict(id=items[i][0], cand=items[i][1], **res[i]) for i in found],
                               obs, sample_t, None, smear_cache, limit=limit)
                now = [g["members"][0]["id"] for g in groups[:QUICK_STABLE]]
                if now == leaders and len(groups) >= min(limit, QUICK_STABLE):
                    break
                leaders = now
            else:
                thr = max((res[i]["score"] for i in found), default=np.inf)
                if not any(res[i] is not None and res[i]["score"] >= thr for i in batch):
                    break
        quick_n[stage] = len(res)
        tick(stage, n, n)
        return [(items[i][0], items[i][1], res[i]) for i in sorted(res) if res[i] is not None]

    def score_first(items, stage, limit):
        """Round 1, whose first `limit` look-alike groups are kept (group(..., limit=limit)):
        score_all's list, but of the entries those groups need only: the entries whose bound
        reaches the limit-th group's leader score, and the entries like one of the leaders (the
        groups' members). group(..., limit=limit) on it gives the groups the whole list gives:
        an entry left out scores below every leader and resembles none, so it leads no group and
        joins none. complete_first() scores the rest (the shortlist may need more groups)."""
        n = len(items)
        if not BOUND or n < BOUND_MIN or 4 * limit >= n:
            return score_all("normal", items, stage)
        res = {}

        def exact(idx):
            idx = [i for i in idx if i not in res]
            for i, sc in zip(idx, score_list("normal", [items[i] for i in idx], stage)):
                res[i] = sc

        def scored():
            return [dict(id=items[i][0], cand=items[i][1], **res[i]) for i in sorted(res) if res[i] is not None]

        tick(stage, 0, n)
        ub = score_bounds([c for _, c in items], obs, inst, active, masked,
                          [(-CELL_RANGE, CELL_RANGE, -CELL_RANGE, CELL_RANGE)], DISP_RANGE)
        order = np.argsort(-ub, kind="stable")
        order = order[np.isfinite(ub[order])]           # -inf: no line can hit, never scored
        size = max(4 * limit, BOUND_FIRST)
        exact(order[:size])
        while True:
            groups = group(scored(), obs, sample_t, None, smear_cache, limit=limit)
            if len(groups) >= limit:
                thr = groups[limit - 1]["members"][0]["score"]
                more = [i for i in order if ub[i] >= thr and i not in res]
            else:                        # too few groups yet: the next entries by bound
                size *= 4
                more = [i for i in order[:size] if i not in res]
                if len(more) == 0 and size >= len(order):
                    break
            if not more:
                break
            exact(more)
        rest = [i for i in order if i not in res]
        if rest:
            # the entries like a leader: each leader leads its group again (the leaders resemble
            # no earlier one), and every other entry joins the first it resembles
            probe = [dict(id=g["members"][0]["id"], cand=g["members"][0]["cand"], score=float(len(groups) - k))
                     for k, g in enumerate(groups)] + \
                [dict(id=items[i][0], cand=items[i][1], score=-np.inf) for i in rest]
            alike = {m["id"] for g in group(probe, obs, sample_t, None, smear_cache, limit=len(groups))
                     for m in g["members"][1:]}
            exact([i for i in rest if items[i][0] in alike])
        first_state.update(items=items, res=res, stage=stage,
                           state=(active, masked, obs.area.copy(), obs.net.copy()))
        tick(stage, n, n)
        return [(items[i][0], items[i][1], res[i]) for i in sorted(res) if res[i] is not None]

    def complete_first():
        """Round 1's list with every entry scored (after score_first left some out), on the
        pattern as it was in round 1."""
        nonlocal active, masked
        items, res = first_state["items"], first_state["res"]
        idx = [i for i in range(len(items)) if i not in res]
        now = (active, masked, obs.area, obs.net)
        active, masked, obs.area, obs.net = first_state["state"]
        try:
            for i, sc in zip(idx, score_list("normal", [items[i] for i in idx], first_state["stage"])):
                res[i] = sc
        finally:
            active, masked, obs.area, obs.net = now
        first_state.clear()
        return [dict(id=items[i][0], cand=items[i][1], **res[i]) for i in sorted(res) if res[i] is not None]

    def refit(scored):
        """REFIT: the best REFIT_N of a round's scored entries (dicts, changed in place) refitted
        (refit_cell) and rescored, each keeping the better of its own and refitted scores; the
        others that could have been refitted are scaled by REFIT_KAPPA. Only entries with hkl
        (a library that gives them) and, with REFIT_ORGANIC, organic ones."""
        if not REFIT or not any("hkl" in m["cand"] for m in scored[:1000]):
            return
        can = [m for m in scored if "hkl" in m["cand"] and (not REFIT_ORGANIC or organic_row(m["cand"]["row"]))]
        top = sorted(can, key=lambda m: -m["score"])[:REFIT_N]
        ids = {id(m) for m in top}
        for m in can:
            if id(m) not in ids:
                m["score"] *= REFIT_KAPPA
        for m in top:
            f = refit_cell(m["cand"], obs, inst, active)
            if f is None:
                continue
            s = score_phase(f, obs, inst, active, masked)
            if s is not None and s["score"] > m["score"]:
                for k in [k for k in m if k not in ("id", "cand")]:
                    del m[k]
                m.update(s)
                m["cand"] = f

    def explain(best):
        """Subtract the representative's predicted areas from its matched peaks."""
        nonlocal active, masked
        area_left = obs.area.copy()
        for pos, a in best["rep"]["_hits"]:
            k = np.argmin(np.abs(obs.pos - pos))
            area_left[k] -= a
        newly = active & (area_left < EXPLAINED_FRACTION * obs.area)
        masked = np.concatenate([masked, obs.pos[newly]])
        active = active & ~newly
        obs.area = np.where(active, np.maximum(area_left, 1e-9), obs.area)
        obs.net = np.where(active, obs.net * np.clip(area_left / np.maximum(obs.area, 1e-9), 0, 1), obs.net)

    for eid in fixed or ():                  # found already (More rounds): explained first, kept
        c = remaining.get(eid)
        s = score_phase(c, obs, inst, active, masked) if c is not None else None
        if s is None:                        # not a candidate, or no lines match: nothing to explain
            continue
        m = dict(id=eid, cand=c, **s)
        g = dict(members=[m], rep=m, score=m["score"], round="fixed")
        picked.append(g)
        remaining.pop(eid)
        explain(g)

    stopped = False
    seed = []                            # the last round's best entries (score_best scores them first)
    for rnd in range(rounds):
        # after the first round only the best group is used (all_first keeps round 1's groups,
        # only as many as the shortlist can need: see the shortlist below), so only the entries
        # that can reach the best score are scored (score_best)
        first = all_first is None
        items, stage = list(remaining.items()), f"round {rnd + 1}"
        scored = [dict(id=eid, cand=c, **s) for eid, c, s in
                  (score_quick("normal", items, stage, QUICK_FIRST if first else QUICK_LATER, seed,
                               first_limit if first else None) if quick
                   else score_first(items, stage, first_limit) if first else score_best("normal", items, stage, seed))]
        if not scored:
            break
        refit(scored)
        seed = [m["id"] for m in sorted(scored, key=lambda m: -m["score"])[:BOUND_FIRST]]
        groups = group(scored, obs, sample_t, lambda w, i, n: tick(f"round {rnd + 1} {w}", i, n), smear_cache,
                       best_only=not first, limit=first_limit if first else None)
        if first:
            all_first, first_scored = groups, scored
        best = max(groups, key=lambda g: g["score"])
        if best["score"] <= 0:
            break
        best["round"] = rnd + 1
        picked.append(best)
        for m in best["members"]:
            remaining.pop(m["id"], None)
        explain(best)
        if round_done is not None and round_done(rnd + 1) is False:
            stopped = True
            break

    # Wide-cell pass: much of the pattern still unexplained -> the phase may be in the library
    # with a cell further off (temperature, composition; a and c apart for uniaxial cells).
    warnings = []
    frac = unexplained_fraction(obs, active, area0)
    wide_note = None
    if frac > WIDE_TRIGGER and (remaining or picked) and not stopped and (WIDE_WITH_COVER or not obs.cover):
        wide_note = f"wide-cell pass run: {100 * frac:.0f}% of the peak area unexplained after {len(picked)} rounds"
        for wr in range(2):
            # the remaining entries, and the representatives already picked: a phase found with
            # a few lines in a normal round may explain much more with its own cell
            pool = dict(remaining)
            pool.update({g["rep"]["id"]: g["rep"]["cand"] for g in picked if not g["rep"].get("wide")})
            scored = [dict(id=eid, cand=c, **s)
                      for eid, c, s in (score_quick("wide", list(pool.items()), f"wide-cell pass {wr + 1}",
                                                    QUICK_LATER, seed) if quick else
                                        score_best("wide", list(pool.items()), f"wide-cell pass {wr + 1}", seed))]
            seed = [m["id"] for m in sorted(scored, key=lambda m: -m["score"])[:BOUND_FIRST]]
            groups = group(scored, obs, sample_t, lambda w, i, n: tick(f"wide-cell pass {wr + 1} {w}", i, n),
                           smear_cache, best_only=True) if scored else []
            best = max(groups, key=lambda g: g["score"], default=None)
            if best is None or best["score"] < WIDE_MIN_SCORE:
                break
            again = next((g for g in picked if g["rep"]["id"] in {m["id"] for m in best["members"]}), None)
            if again is not None:        # an earlier pick, now with its wide-cell match
                rep = next(m for m in best["members"] if m["id"] == again["rep"]["id"])
                again["members"] = [rep if m["id"] == rep["id"] else m for m in again["members"]]
                again["rep"], again["round"], again["score"] = rep, f"{again['round']}+w{wr + 1}", rep["score"]
                explain(dict(rep=rep))
            else:
                best["round"] = f"w{wr + 1}"
                picked.append(best)
                explain(best)
            for m in best["members"]:
                remaining.pop(m["id"], None)
            if unexplained_fraction(obs, active, area0) <= WIDE_TRIGGER:
                break
        frac = unexplained_fraction(obs, active, area0)

    def find_analogues():
        """Up to ANALOGUE_N look-alike groups of library entries outside the searched chemistry
        that match the unexplained peaks with a wide cell (structure-type analogues: suggestions
        only). The inorganic entries not searched are ranked by the approximate wide-cell score
        (wide_rank, its forms and lines not kept); only the best ANALOGUE_TOP are scored exactly
        and grouped."""
        searched = {k["row"]["entry_id"] for k in cands}
        if clib is not None:
            ok = ~clib.organic()
            ok[[clib.index[e] for e in searched if e in clib.index]] = False
            if not ok.any():
                return []
            others = compressed_candidates(clib, inst, entry_ids=[clib.ids[i] for i in np.flatnonzero(ok)])
        else:
            others = [c for c in load_candidates(conn, inst, leave_out=leave_out)
                      if c["row"]["entry_id"] not in searched and not organic_row(c["row"])]
        items = [(c["row"]["entry_id"], c) for c in others if not high_pressure(c["row"])]
        if not items:
            return []
        tick("analogues: ranking", 0, len(items))
        p = wide_rank(items, {}, {}, stage="analogues: ranking")
        top = [items[i] for i in np.argsort(-p, kind="stable")[:ANALOGUE_TOP] if np.isfinite(p[i])]
        scored = [dict(id=eid, cand=c, **s) for eid, c, s in score_all("wide", top, "analogues") if s["score"] > 0]
        found = group(scored, obs, sample_t, lambda w, i, n: tick(f"analogues {w}", i, n), smear_cache) \
            if scored else []
        return sorted(found, key=lambda g: -g["score"])[:ANALOGUE_N]

    # Main phase missing? Say so, index the leftovers (cubic), and look for the same structure
    # type in other chemistries (suggestions only: the chemistry is the user's). The plotter
    # (entry_ids) gets the warning only.
    index, analogues = None, []
    if frac > MAIN_MISSING_FRACTION and not stopped:
        if entry_ids is None:
            warnings.append(f"{100 * frac:.0f}% of the observed peak area is unexplained: a main phase is "
                            "probably not in the library (import its CIF, or see the analogues and cell below)")
            left = active & (obs.satellite == "")
            index = index_cubic(obs.pos[left], area0[left], obs.lam)
            analogues = find_analogues() if want_analogues else []
        else:                            # the plotter: only the entries it gave were scored
            warnings.append(f"{100 * frac:.0f}% of the observed peak area is unexplained: a main phase is "
                            "probably not among the entries scored (try other chemistry, or import its CIF)")

    # shortlist: residual-round picks first, then the first round's best other groups
    def build_short(first_groups):
        short, seen = list(picked), {m["id"] for g in picked for m in g["members"]}
        for g in sorted(first_groups or [], key=lambda g: -g["score"]):
            if len(short) >= shortlist:
                break
            if g["score"] <= 0 or any(m["id"] in seen for m in g["members"]):
                continue
            short.append(g)
            seen |= {m["id"] for m in g["members"]}
        return short

    short, lim = build_short(all_first), first_limit
    while len(short) < shortlist and all_first is not None and len(all_first) >= lim:
        lim *= 4                         # round 1's grouping stopped at lim: more groups exist
        if first_state:                  # round 1 scored only what its first groups needed
            first_scored = complete_first()
        all_first = group(first_scored, obs, sample_t, lambda w, i, n: tick(f"shortlist {w}", i, n),
                          smear_cache, limit=lim)
        short = build_short(all_first)

    def entry(m):
        r = m["cand"]["row"]
        flags = ["preferred"] if is_preferred(m) else []
        if r["temperature"] is not None and r["temperature"] > HIGH_T_K:
            flags.append(f"measured at {r['temperature']:g} K")
        c0 = m["cand"].get("cell0", 0.0)       # cold organic entry: its grid was centred on c0
        cs, csc = ((1 + m["cell_scale"]) * (1 + c0) - 1, (1 + m["cell_scale_c"]) * (1 + c0) - 1) if c0 else \
            (m["cell_scale"], m["cell_scale_c"])
        if c0:
            flags.append(f"organic measured at {r['temperature']:g} K: cell expansion {100 * c0:+.1f}% assumed")
        e = dict(entry_id=r["entry_id"], stem=r["stem"], formula=r["formula"], sg=r["sg"],
                 name=r["name"], cif_path=(clib.cif_file(clib.index[r["entry_id"]]) if clib is not None else
                                              str(sm.cif_file(libdir, r["cif_path"]))),
                 temperature=r["temperature"], score=round(m["score"], 4),
                 cell_scale=cs, displacement=m["displacement"],
                 n_hit=m["n_hit"], n_absent=m["n_absent"], flags=flags,
                 note=r["note"] if "note" in r.keys() else None)
        if m.get("unexplained") is not None:   # the two parts of the score, for people (the plotter)
            e["share"] = round(1 - m["unexplained"], 4)
            cov = e["share"] ** obs.cover if obs.cover else 1.0
            e["match"] = round(min(max(m["score"], 0.0) / cov, 1.0), 4) if cov > 0 else 0.0
        fit = m["cand"].get("refit")
        if fit:                                # refitted cell (per axis), from which TOPAS starts
            fa, fb, fc = ((1 + fit[k]) * (1 + m["cell_scale"]) - 1 for k in ("a", "b", "c"))
            e["cell_seed"] = dict(a=fa, b=fb, c=fc)
            e["cell_scale"] = (fa + fb + fc) / 3
            flags.append(f"cell refitted: a {100 * fa:+.1f}%, b {100 * fb:+.1f}%, c {100 * fc:+.1f}%")
        elif m.get("wide") or c0:
            # the TOPAS models start from this cell (models.phase_block)
            e["cell_seed"] = dict(a=cs, c=csc)
        if m.get("wide"):
            flags.append(f"wide-cell match: a {100 * cs:+.1f}%"
                         + (f", c {100 * csc:+.1f}%" if csc != cs else ""))
        return e

    slots = []
    for i, g in enumerate(short, 1):
        slots.append(dict(slot=i, score=round(g["score"], 4), round=g.get("round"),
                          representative=entry(g["rep"]),
                          alternatives=[entry(m) for m in g["members"] if m is not g["rep"]]))
    unexpl = [dict(pos=float(p), net_height=float(n)) for p, n, a in
              zip(obs.pos, obs.net, active) if a]
    sats = [dict(pos=float(p), label=s) for p, s in zip(obs.pos, obs.satellite) if s]
    if cut_note:
        warnings.append(cut_note)
    report = dict(pattern=str(Path(pattern).resolve()), library=str(lib),
                  library_kind="compressed" if clib is not None else "master",
                  instrument=inst["name"], wavelength=inst["wavelength"], slits=inst["slits"],
                  emission=inst["emission"], mono_deg=inst["mono_deg"], instrument_file=inst["file"],
                  elements=list(elements) if elements else None, require=list(require) if require else None,
                  chemistry=chemistry or None, include_molecular=bool(include_molecular),
                  x_range=[float(obs.x[0]), float(obs.x[-1])], n_observed=int(len(obs.pos)),
                  n_candidates=len(cands), full_lines=obs.full_lines, sample_t=sample_t, shortlist=slots,
                  unexplained_after_screen=unexpl, unexplained_area_fraction=round(frac, 4),
                  satellites=sats, excluded=excluded,
                  suggest_satellite_lines=len(sats) >= 3, wide_pass=wide_note, warnings=warnings,
                  cubic_index=index, analogues=[entry(g["rep"]) for g in analogues])
    if leave_out or no_organic:
        report["left_out"] = dict(organic=bool(no_organic), entries=sorted(leave_out))
    if quick:
        report["quick"] = dict(scored=quick_n, note="quick screen: only the entries ranked highest by an "
                               "approximate score were scored (the same picks as the full screen in tests)")
    if echo:
        print_report(report)
    if write:
        out = Path(out or Path.cwd()).resolve()
        out.mkdir(parents=True, exist_ok=True)
        path = out / f"{Path(pattern).stem.replace('.', 'p')}_screen.json"
        path.write_text(json.dumps(report, indent=1))
        if echo:
            print(f"\nWritten {path}")
    return report


def print_report(rep):
    """Print a screen's report: the shortlist, satellite lines, exclusions and what is unexplained."""
    print(f"{Path(rep['pattern']).name}: {rep['n_observed']} observed peaks, "
          f"{rep['n_candidates']} library candidates, {len(rep['satellites'])} satellite lines")
    if rep.get("left_out"):
        lo = rep["left_out"]
        print("Left out of the search, as asked: " + " and ".join(
            (["organic entries"] if lo["organic"] else []) + ([f"{len(lo['entries'])} named entries"] if lo["entries"] else [])))
    if rep.get("quick"):
        print(rep["quick"]["note"] + " (" + ", ".join(f"{k}: {v}" for k, v in rep["quick"]["scored"].items()) + ")")
    print(f"{'slot':>4} {'score':>7} {'rnd':>3}  {'representative':<28} {'formula':<16} {'sg':<12} "
          f"{'hit':>3} {'abs':>3} {'cell%':>6} {'disp':>6}  alternatives")
    for s in rep["shortlist"]:
        r = s["representative"]
        alts = ", ".join(a["entry_id"] for a in s["alternatives"][:4])
        more = f" +{len(s['alternatives']) - 4}" if len(s["alternatives"]) > 4 else ""
        print(f"{s['slot']:>4} {s['score']:7.3f} {s['round'] or '':>3}  {r['entry_id']:<28} "
              f"{(r['formula'] or '')[:16]:<16} {(r['sg'] or '')[:12]:<12} {r['n_hit']:>3} {r['n_absent']:>3} "
              f"{100 * r['cell_scale']:6.2f} {r['displacement']:6.3f}  {alts}{more}"
              + (f"  [{'; '.join(r['flags'])}]" if r["flags"] else "")
              + (f"  note: {r['note']}" if r.get("note") else ""))
    if rep["satellites"]:
        print("Satellite lines (not counted): " + "; ".join(f"{s['pos']:.3f} {s['label']}" for s in rep["satellites"]))
        if rep["suggest_satellite_lines"]:
            print("Several satellite lines: consider adding the anode's Kb / W La to the instrument block.")
    if rep["excluded"]:
        print(f"Excluded: {len(rep['excluded'])} (" + "; ".join(
            f"{e['entry_id']} {e['reason']}" for e in rep["excluded"][:5]) + ("..." if len(rep["excluded"]) > 5 else "") + ")")
    print(f"Unexplained after the screen: {len(rep['unexplained_after_screen'])} peaks, "
          f"{100 * rep['unexplained_area_fraction']:.0f}% of the peak area: "
          + ", ".join(f"{u['pos']:.2f}" for u in rep["unexplained_after_screen"][:30]))
    if rep.get("wide_pass"):
        print(rep["wide_pass"].capitalize())
    for w in rep.get("warnings") or []:
        print("WARNING: " + w)
    if rep.get("cubic_index"):
        ci = rep["cubic_index"]
        print(f"Unexplained peaks index as cubic {ci['lattice']}, a = {ci['a']:.4f} A "
              f"({ci['n_indexed']}/{ci['n_peaks']} strongest peaks)")
    elif rep["unexplained_area_fraction"] > MAIN_MISSING_FRACTION:      # indexing was tried (main phase missing)
        print("Unexplained peaks: no cubic cell found (index them with topas-inp-writer's indexing workflow)")
    for a in rep.get("analogues") or []:
        print(f"Analogue (other chemistry, suggestion only): {a['entry_id']} {a['formula']} {a['sg']} "
              f"score {a['score']:.3f}" + (f" [{'; '.join(a['flags'])}]" if a["flags"] else ""))


def main(argv=None):
    """The command line: screen the pattern and write <stem>_screen.json."""
    for stream in (sys.stdout, sys.stderr):      # a console that cannot show λ must not stop --help or the table
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("pattern")
    ap.add_argument("--lib", help="the library: a full one (folder or pxrd_library.sqlite) or a compressed one")
    ap.add_argument("--elements", nargs="*")
    ap.add_argument("--require", nargs="*")
    ap.add_argument("--chemistry", help="a chemistry query in the plotter's search syntax, e.g. "
                    "\"Ba-[TM]-O n<=3 !Co\" or \"Zn-V-O; Zn O n<=2\" (with or instead of --elements/--require)")
    ap.add_argument("--out", help="output folder (default: current folder)")
    ap.add_argument("--sample-t", type=float, default=293.0)
    ap.add_argument("--shortlist", type=int, default=20)
    ap.add_argument("--rounds", type=int, default=3)
    ap.add_argument("--include-molecular", action="store_true",
                    help="keep solids of one gaseous element (O2, O3, N2, ...)")
    ap.add_argument("--instrument", help="the pattern's instrument: an entry name of topas-inp-writer's "
                    "instrument_descriptions.toml (radiation, monochromator); default instrument.toml's")
    ap.add_argument("--slits", choices=("fixed", "variable"), help="divergence slits of the pattern")
    ap.add_argument("--wavelength", type=float, help="λ in Å, for an instrument entry that needs one "
                    "(Synchrotron)")
    ap.add_argument("--no-organic", action="store_true",
                    help="leave organic entries out (C and H, fewer than 3 O per C): an inorganic sample whose elements include C and H")
    ap.add_argument("--leave-out", metavar="FILE", help="a file of entry ids not to search (one a line, # comments)")
    ap.add_argument("--quick", action="store_true",
                    help="quick screen whatever the size (default: quick above QUICK_AUTO candidates)")
    ap.add_argument("--exact", action="store_true",
                    help="normal screen whatever the size (every candidate scored exactly)")
    a = ap.parse_args(argv)
    screen(a.pattern, sm.lib_dir(a.lib, work=False, saved=True), a.elements, a.require, a.out, a.sample_t, a.shortlist, a.rounds,
           include_molecular=a.include_molecular, instrument=a.instrument, slits=a.slits,
           wavelength=a.wavelength, quick=True if a.quick else False if a.exact else None,
           chemistry=a.chemistry, no_organic=a.no_organic, leave_out=sm.read_ids(a.leave_out))


if __name__ == "__main__":
    # run as the module scoring, not as __main__: the worker processes look their functions up by module
    # name, and the main script is hidden from them (_main_not_reimported)
    import scoring
    scoring.main()
