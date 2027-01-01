#!/usr/bin/env python
"""semiquant.py -- estimate wt% from a powder pattern and chosen PXRD library entries, in about a second, without TOPAS.

    python semiquant.py PATTERN --lib LIBRARY --ids cod_1000017,cod_1000043 [--instrument NAME] [--slits variable]
                        [--wavelength 1.5406] [--json]

A reference-intensity-ratio (RIR) type estimate (Chung, J. Appl. Cryst. 7, 519 (1974); Hubbard & Snyder, Powder Diffr.
3, 74 (1988)) from the whole pattern:
1. The background is taken off (AsLS, pattern_ops).
2. Every phase's library lines, x LP for the instrument, become a profile. All phases are fitted together with one scale
   each, never negative (non-negative least squares), so overlapping peaks are shared out. One sample displacement, and
   for each phase the cell size (c apart from a in tetragonal and hexagonal cells, when that helps) and the peak width,
   are found by trial, so the lines sit on the sample's peaks.
3. wt% is proportional to scale x cell mass x cell volume, and is made to add up to 100.

The library must hold absolute intensities: the full library does; a compressed one does if it has the `rir` array
(topas-search-match's compress_library.py). Without it a ValueError says so.

Not allowed for: preferred orientation, microabsorption, solid solution, missing phases, amorphous content. A TOPAS
Rietveld refinement is the real answer. No Dash here: the plotter and the command line both use estimate().
"""
import argparse
import json
import os
import sys

import numpy as np

import pxrd_compressed as PC
from pattern_ops import asls_background
from plot_library import _composition, _open_db, compressed, lib_file, LibPhase, lp_factor

WARNING = ("A quick estimate from library intensities. For quantitative analysis use TOPAS. Preferred orientation, "
           "microabsorption, solid solution, missing phases, amorphous content will lead to significant errors.")
NO_RIR = ("this library has no absolute intensities (rir), so amounts cannot be estimated: use the full library or a "
          "compressed one that has them")
KA2 = (1.544390 / 1.540598, 0.5)            # Cu Ka2: its wavelength and intensity, over Ka1's
D_MAX = 8.84                                # A: larger d is left out (10 deg for Cu: axial shape, beam overflow)
CELL = np.arange(-0.0120, 0.01201, 0.0005)  # cell sizes tried, relative to the entry's
DISP = np.arange(-0.20, 0.2001, 0.02)       # displacements tried, deg 2theta at 2theta = 0 (x cos theta)
WIDTH = (0.7, 1.0, 1.5, 2.2, 3.2)           # peak widths tried, x the pattern's own
CELL_SD, PRICE = 0.006, 0.005               # a cell this far out costs this fraction of the pattern's sum of squares
AXES = 0.004                                # c is scaled apart from a if that takes this fraction off the sum of squares
ALIKE = 0.97                                # profiles that correlate more than this cannot be told apart
MAX_POINTS = 12000


# --------------------------------------------------------------------------
# What is fitted: library entries, instrument
# --------------------------------------------------------------------------
def can_estimate(lib):
    """Whether library lib (a file or folder) has the absolute intensities an estimate needs. Quick: a compressed
    library is not loaded for it."""
    import pathlib
    import sqlite3
    db, kind = lib_file(lib)
    if kind != "compressed":
        return db is not None
    try:
        con = sqlite3.connect(pathlib.Path(db).resolve().as_uri() + "?mode=ro", uri=True)
        try:
            return con.execute("SELECT 1 FROM arrays WHERE name = 'rir'").fetchone() is not None
        finally:
            con.close()
    except sqlite3.Error:
        return False


def library_phases(lib, ids):
    """The entries ids of library lib, as estimate() takes them: dicts with id, label, comp, sg, d and i
    (intensity without LP for equal weights), dmin (no lines are known below it; None: no limit) and, for a
    tetragonal or hexagonal cell whose l are known, c and l."""
    c, out = compressed(lib), []
    if c is not None and c.rir is None:
        raise ValueError(NO_RIR)
    con = None if c is not None else _open_db(lib)
    try:
        for eid in ids:
            p = LibPhase.from_db(lib, eid)
            if c is not None:
                k = c.index[p.id]
                cell, sg = [c.value(x, k) for x in ("a", "b", "c", "al", "be", "ga")], c.value("sg", k)
                per, ls, dmin = float(c.rir[k]), c.l_of(k), float(c.meta.get("dmin") or 0) or None
            else:
                r = con.execute("SELECT a, b, c, al, be, ga, sg, cell_mass FROM entries WHERE entry_id = ?",
                                (p.id,)).fetchone()
                cell, sg = list(r)[:6], r["sg"]
                mv = (r["cell_mass"] or 0) * PC.cell_volume(*cell)
                per, ls, dmin = 1 / mv if mv > 0 else np.nan, p.l.astype(float), None
            if not np.isfinite(per) or not per > 0:
                raise ValueError(f"{p.label}: the library has no cell or cell mass for it")
            q = dict(id=p.id, label=p.label, comp=_composition(p.formula) or {},
                     sg=(sg or "").split(":")[0].replace(" ", "").lower(), d=p.d, i=p.i0 * per, dmin=dmin)
            if ls is not None and _uniaxial(cell):
                q.update(c=cell[2], l=ls)
            out.append(q)
    finally:
        if con is not None:
            con.close()
    return out


def _uniaxial(cell):
    """Whether a cell has tetragonal or hexagonal axes, with a and c different."""
    if not all(cell[:3]):
        return False
    a, b, c, al, be, ga = [v or 90 for v in cell]
    return (abs(a - b) < 1e-3 * a and abs(al - 90) < 0.02 and abs(be - 90) < 0.02
            and min(abs(ga - 90), abs(ga - 120)) < 0.02 and abs(c - a) > 0.005 * a)


def instrument(name=None, slits=None):
    """dict(lp, ka2) of an entry of instrument_descriptions.toml (None: Cu Ka1+Ka2, no monochromator)."""
    from plot_search_match import tomllib
    lp = dict(form="LP_Factor", mono_deg=0.0, slits=slits or "fixed")
    if not name:
        return dict(lp=lp, ka2=True)
    if tomllib is None:
        raise ValueError("this Python cannot read the instrument list (it needs 3.11, or tomli)")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "instrument_descriptions.toml"), "rb") as fh:
        e = {e["name"]: e for e in tomllib.load(fh)["instrument"]}.get(name)
    if e is None:
        raise ValueError(f"no instrument '{name}' in instrument_descriptions.toml")
    if "neutron" in e["geometry"]:
        raise ValueError("the library's intensities are for X-rays, not neutrons")
    return dict(lp=dict(lp, mono_deg=float(e.get("lp_factor") or 0)), ka2="CuKa2" in e.get("emission", ""))


# --------------------------------------------------------------------------
# The fit
# --------------------------------------------------------------------------
def nonneg(G, g):
    """The s >= 0 with the least s.G.s - 2 g.s (non-negative least squares from its normal equations)."""
    from scipy.optimize import nnls
    e, V = np.linalg.eigh(G)
    e = np.maximum(e, 1e-12 * max(e.max(), 1e-300))
    return nnls((V * np.sqrt(e)).T, (V.T @ g) / np.sqrt(e))[0]


def peak_width(x, net):
    """The median FWHM of the strongest separate peaks of net (even steps of x)."""
    out, y, step, top = [], net.copy(), x[1] - x[0], net.max()
    for _ in range(12):
        k = int(np.argmax(y))
        if y[k] <= 0.03 * top:
            break
        i = j = k
        while i > 0 and net[i] > net[k] / 2:
            i -= 1
        while j < len(net) - 1 and net[j] > net[k] / 2:
            j += 1
        out.append((j - i - 1) * step)
        y[max(0, k - 4 * (j - i)):k + 4 * (j - i)] = 0
    return float(max(np.median(out) if out else 0, 3 * step))


class Fit:
    """A pattern and its phases on one even grid. After run(): scale (for equal weights) and profiles, the cell and
    split (a and c changes) of each phase, and disp, the displacement."""

    def __init__(self, x, y, bkg, phases, lam, lp, ka2):
        ok = np.isfinite(y) & np.isfinite(bkg) & (x >= np.degrees(2 * np.arcsin(min(lam / 2 / D_MAX, 1))))
        dmin = max(p["dmin"] or 0 for p in phases)
        if dmin and lam / 2 / dmin < 1:
            ok &= x <= np.degrees(2 * np.arcsin(lam / 2 / dmin))        # lines past there are not known
        if ok.sum() < 50:
            raise ValueError("too few points in the range where the library's lines are known")
        x, y, bkg = x[ok], y[ok], bkg[ok]
        self.step = max(float(np.median(np.diff(x))), (x[-1] - x[0]) / MAX_POINTS)
        self.x = np.arange(x[0], x[-1], self.step)
        self.lam, self.lp, self.ka2, self.phases = lam, lp, ka2, phases
        self.net = np.interp(self.x, x, y - bkg)
        if not self.net.max() > 0:
            raise ValueError("no peaks above the background")
        self.fwhm = peak_width(self.x, np.clip(self.net, 0, None))
        y = np.interp(self.x, x, y)
        self.w = 1 / np.sqrt(np.maximum(y, 0.002 * y.max()) + 0.0004 * y.max())
        self.n = 2 ** int(np.ceil(np.log2(len(self.x) + 40 * self.fwhm / self.step)))
        f = np.pi * self.fwhm * np.fft.rfftfreq(self.n, self.step)      # the transform of a peak of area 1, half of
        self.shape = {w: 0.5 * np.exp(-w * f) + 0.5 * np.exp(-(w * f) ** 2 / (4 * np.log(2)))     # it Lorentzian
                      for w in WIDTH}

    def sticks(self, p, cell=0.0, disp=0.0, split=0.0):
        """Phase p's lines on the grid, for a cell size and displacement; split: c longer by this fraction, a
        shorter by half of it."""
        out, d = np.zeros(self.n), p["d"] * (1 + cell)
        if split:
            z = np.minimum((p["l"] / p["c"] * d) ** 2, 1)               # the part of 1/d2 that comes from c
            d = d / np.sqrt(z / (1 + split) ** 2 + (1 - z) / (1 - split / 2) ** 2)
        for ratio, part in ((1.0, 1.0), KA2) if self.ka2 else ((1.0, 1.0),):
            s = self.lam * ratio / (2 * d)
            ok = s < 0.999
            t = np.degrees(2 * np.arcsin(s[ok]))
            a = p["i"][ok] * lp_factor(t, **self.lp) * part
            k = (t + disp * np.sqrt(1 - s[ok] ** 2) - self.x[0]) / self.step
            use = (k >= 0) & (k < len(self.x) - 1)
            k, a = k[use], a[use]
            i = k.astype(int)
            np.add.at(out, i, a * (i + 1 - k))
            np.add.at(out, i + 1, a * (k - i))
        return out / self.step

    def columns(self, sticks, widths):
        """The weighted profiles of rows of sticks: all of them for the first width, then for the next ..."""
        F = np.fft.rfft(np.atleast_2d(sticks), axis=1)
        return np.concatenate([np.fft.irfft(F * self.shape[w], self.n, axis=1)[:, :len(self.x)] for w in widths]) * self.w

    def run(self, cells=None, rounds=3):
        """Find the positions and widths, one after another, and the scales, which are returned. cells: cell changes
        known already (the screen's), used where one is near or past the ends of CELL."""
        P, b = self.phases, self.net * self.w
        bb, N = b @ b, range(len(P))
        home = [c if abs(c) > 0.8 * CELL[-1] else 0.0 for c in (cells or [0.0] * len(P))]
        cell, split, width, disp = list(home), [0.0] * len(P), [1.0] * len(P), 0.0
        unit = []
        for p in P:
            total = self.sticks(p).sum()
            if not total > 0:
                raise ValueError(f"{p['label']}: no lines in the range of the pattern")
            unit.append(1 / total)

        def columns(k, cs, z, widths, splits):
            return self.columns(np.array([self.sticks(P[k], c, z, sp) for sp in splits for c in cs]) * unit[k], widths)

        def solve(M):
            G, g = M @ M.T, M @ b
            s = nonneg(G, g)
            return s, (bb - 2 * s @ g + s @ G @ s) / bb

        def tried(rest, C):
            """What is left (fraction) with each column of C in turn beside those of rest."""
            G, g, A, a, aa = rest @ rest.T, rest @ b, rest @ C.T, C @ b, (C * C).sum(1)
            left = np.empty(len(C))
            for j in range(len(C)):
                H, h = np.block([[G, A[:, j:j + 1]], [A[:, j:j + 1].T, aa[j:j + 1, None]]]), np.append(g, a[j])
                s = nonneg(H, h)
                left[j] = (bb - 2 * s @ h + s @ H @ s) / bb
            return left

        for turn in range(rounds):
            best = None                                                 # one displacement for the sample
            for z in DISP if not turn else disp + np.arange(-0.04, 0.041, 0.01):
                M = np.concatenate([columns(k, [cell[k]], z, [width[k]], [split[k]]) for k in N])
                r = solve(M)[1] + PRICE * (z / 0.15) ** 2
                if best is None or r < best[0]:
                    best = r, z, M
            disp, M = best[1:]
            for k in np.argsort(-solve(M)[0] * np.sqrt((M * M).sum(1))):     # each phase, the largest first
                rest = np.delete(M, k, 0)
                cs = cell[k] + np.arange(-0.0010, 0.00101, 0.00025) if turn else home[k] + CELL
                C = columns(k, cs, disp, WIDTH, [split[k]])
                left, cc = tried(rest, C), np.tile(cs, len(WIDTH))
                j = int(np.argmin(left + PRICE * ((cc - home[k]) / CELL_SD) ** 2))
                cell[k], width[k], M[k] = float(cc[j]), WIDTH[j // len(cs)], C[j]
                if turn and P[k].get("l") is not None:
                    sps = split[k] + (np.arange(-0.016, 0.0161, 0.001) if turn == 1 else np.arange(-0.001, 0.0011, 0.00025))
                    cs = cell[k] + np.arange(-0.003, 0.0031, 0.0005 if turn == 1 else 0.001)
                    C = columns(k, cs, disp, [width[k]], sps)
                    left2, ss = tried(rest, C), np.repeat(sps, len(cs))
                    i = int(np.argmin(left2 + PRICE * (ss / CELL_SD) ** 2))
                    if left2[i] < left[j] - AXES:
                        cell[k], split[k], M[k] = float(np.tile(cs, len(sps))[i]), float(ss[i]), C[i]
        s = solve(M)[0]
        self.fitted, self.cell, self.split, self.disp, self.width = M, cell, split, disp, width
        self.profiles = M / self.w * s[:, None]
        self.scale = s * np.array(unit)
        return self.scale

    def unexplained(self):
        """The fraction of the peak area the phases leave, over windows of three peak widths (so that peaks of
        another shape do not count)."""
        m = max(int(3 * self.fwhm / self.step), 1)
        net, calc = (np.convolve(v, np.ones(m) / m, "same") for v in (self.net, self.profiles.sum(0)))
        noise = 3 / self.w / np.sqrt(m)
        over = np.where(net - calc > noise, net - calc, 0).sum()
        return float(min(over / max(np.where(net > noise, net, 0).sum(), 1e-300), 1.0))

    def groups(self):
        """[(phase numbers, 'same' or 'alike')]: the entries of one phase (same composition, and same space group
        symbol or nearly the same lines), and different phases whose lines are too alike to be told apart."""
        P, size = self.phases, np.linalg.norm(self.fitted, axis=1)
        like, out = (self.fitted @ self.fitted.T) / np.outer(size, size), []
        for k, p in enumerate(P):
            for g in out:
                j = g[0][0]
                comp = p["comp"] and set(p["comp"]) == set(P[j]["comp"]) and all(
                    abs(v - P[j]["comp"][e]) < 0.01 for e, v in p["comp"].items())
                same = comp and ((p["sg"] and p["sg"] == P[j]["sg"]) or like[j, k] > 0.9)
                if same or like[j, k] > ALIKE:
                    g[0].append(k)
                    g[1] = g[1] if same else "alike"
                    break
            else:
                out.append([[k], "same"])
        return [(g, kind) for g, kind in out]


def estimate(x, y, phases, lam, inst=None, bkg=None, cells=None):
    """The estimate for a pattern (x in deg 2theta, y counts) and phases (library_phases). bkg: its background, else
    AsLS. cells: each entry's relative cell change, if known. Returns dict(groups: [dict(ids, label, wt, kind)]
    largest first, unexplained (fraction), displacement, phases: [dict(id, wt, cell and c_apart in %)], notes)."""
    if not phases:
        raise ValueError("no library entries to estimate")
    if not lam:
        raise ValueError("the pattern has no wavelength")
    x, y = np.asarray(x, float), np.asarray(y, float)
    bkg = asls_background(x, y, 4.0) if bkg is None else np.asarray(bkg, float)
    inst = inst or instrument()
    f = Fit(x, y, bkg, phases, lam, inst["lp"], inst["ka2"])
    s = f.run(cells)
    if not s.sum() > 0:
        raise ValueError("none of the entries fits the pattern")
    wt, groups, notes = 100 * s / s.sum(), [], []
    for g, kind in f.groups():
        names = [phases[k]["label"] for k in g]
        groups.append(dict(ids=[phases[k]["id"] for k in g], label=names[0] if kind == "same" else " / ".join(names),
                           wt=float(wt[g].sum()), kind=kind))
        if kind == "alike":
            notes.append(f"{' and '.join(names)} have nearly the same lines: one figure for them together")
    groups.sort(key=lambda g: -g["wt"])
    return dict(groups=groups, unexplained=f.unexplained(), displacement=float(f.disp), notes=notes,
                phases=[dict(id=p["id"], wt=float(w), cell=100 * c, c_apart=100 * u)
                        for p, w, c, u in zip(phases, wt, f.cell, f.split)])


def wt_text(wt):
    """A weight as shown: a whole number, '<1' below 1 (0 when nothing was found)."""
    return "0" if wt < 0.05 else "<1" if wt < 1 else f"{wt:.0f}"


def main(argv=None):
    """The command line: prints the table, or JSON."""
    ap = argparse.ArgumentParser(description="Estimate wt% from a pattern and library entries, without TOPAS.")
    ap.add_argument("pattern")
    ap.add_argument("--lib", required=True, help="the library: its .sqlite file (full or compressed) or its folder")
    ap.add_argument("--ids", required=True, help="entry ids, separated by commas")
    ap.add_argument("--instrument", help="a name in instrument_descriptions.toml (default: Cu Ka1+Ka2, no monochromator)")
    ap.add_argument("--slits", choices=("fixed", "variable"), default="fixed")
    ap.add_argument("--wavelength", type=float, help="A (default: 1.540598)", default=1.540598)
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)
    from read_riet import Pattern
    try:
        pat = Pattern.from_xy_ranges(a.pattern, a.wavelength)[0]
        r = estimate(pat.x, pat.yobs, library_phases(a.lib, [i.strip() for i in a.ids.split(",") if i.strip()]),
                     a.wavelength, instrument(a.instrument, a.slits))
    except (ValueError, OSError) as e:
        sys.exit(f"semiquant: {e}")
    if a.json:
        print(json.dumps(dict(r, warning=WARNING), indent=1))
        return
    for g in r["groups"]:
        more = f"  ({len(g['ids'])} entries added together)" if len(g["ids"]) > 1 and g["kind"] == "same" else ""
        print(f"{wt_text(g['wt']):>4} wt%  {g['label']}{more}")
    print(f"{100 * r['unexplained']:.0f}% of the peak area is not explained by these phases")
    for n in r["notes"]:
        print("Note: " + n)
    print(WARNING)


if __name__ == "__main__":
    main()
