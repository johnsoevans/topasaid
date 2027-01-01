#!/usr/bin/env python
"""nmf_patterns.py -- non-negative matrix factorisation (NMF) of a series of powder patterns.

Each pattern (after background subtraction, optionally normalised by area) is treated as a sum
of k component patterns: Y ~ W.H, with Y the n patterns x m points, H the k components and W each
pattern's amounts of them. Nothing may be negative. The components are not phases: a phase whose
peaks move (thermal expansion) can need two or more. The fractions are shares of each pattern's
net intensity, not weight fractions.

    python nmf_patterns.py FOLDER --k 3                 # every .riet (else .xy/.xye/.raw) in FOLDER
    python nmf_patterns.py a.xye b.xye c.xye --k 2      # these files, in this order
    python nmf_patterns.py --list files.list --elbow    # an ordered list; suggest k (elbow)
    python nmf_patterns.py FOLDER --k 3 --x 3 15.5 --background topas --no-normalise --out res

A file list: the first word of each line is a file (relative to the list's folder); a number
after it (time, temperature) becomes the 'value' column; blank lines and lines starting ' or #
are skipped. A multi-range Bruker .raw gives one pattern per range.

--shifts height | zero: the sample height (default) or 2theta zero of each pattern, against similar
patterns, is found and taken out first (cluster_patterns.align; the files are not changed).

Writes, in --out (default nmf\\ beside the first file):
    nmf_results.txt     one row per pattern: order file [value] Rp C1_pc.. (fractions, %)
                        C1_w.. (amounts: net intensity) dominant [height_mm or zero_deg: the
                        shift taken out]; with an elbow also Rp_k1..
                        (each pattern's Rp with that many components) and, on rows of their own
                        after the patterns (file elbow_k1..), k error_pc singular_value. A results
                        table: the plotter's Trends reads it
    nmf_components.xy   x C1..Ck (each scaled to 100 at its strongest point)
    nmf_elbow.txt       k error_pc singular_value (with --elbow, or without --k)
    nmf_run.json        the settings and files; nmf_run.npz the numbers (the plotter reloads it)
    fits\\<name>_nmf.xy  with --write-fits: x yobs bkg ycalc C1..Ck in counts

Needs numpy and scipy. Used by cluster_patterns.py and by the plotter's Multivariate panel
(topasaid_plotter_nmf.py). In development: not part of a release yet.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
import time
import zipfile

import numpy as np

PATTERN_EXTS = (".riet", ".xy", ".xye", ".raw")
RUN_JSON, RUN_NPZ = "nmf_run.json", "nmf_run.npz"
RESULTS, COMPONENTS, ELBOW = "nmf_results.txt", "nmf_components.xy", "nmf_elbow.txt"
EPS = 1e-12


# --------------------------------------------------------------------------
# Files
# --------------------------------------------------------------------------
def natural_key(name):
    """Sort key putting run2 before run10 (and 6422s before 40517s)."""
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", name)]


def read_list(path):
    """An ordered file list -> [(file path, value or None)]: the first word of each line (relative
    to the list's folder), the second word as a number if it is one. Blank lines and lines starting
    ' or # are skipped, and so are files without a pattern extension."""
    base = os.path.dirname(os.path.abspath(path))
    out = []
    with open(path, encoding="utf-8-sig", errors="replace") as fh:
        for line in fh:
            words = line.split()
            if not words or words[0].startswith(("'", "#")):
                continue
            f = words[0].strip('"')
            if not f.lower().endswith(PATTERN_EXTS):
                continue
            f = f if os.path.isabs(f) else os.path.join(base, f)
            val = None
            if len(words) > 1:
                try:
                    val = float(words[1])
                except ValueError:
                    val = None
            out.append((os.path.normpath(f), val))
    return out


def folder_patterns(folder):
    """The .riet files of a folder, else its .xy/.xye/.raw files, in natural order. As the plotter's Open
    folder…: files the plotter or a run wrote are left out unless there is nothing else."""
    names = sorted(os.listdir(folder), key=natural_key)
    riet = [n for n in names if n.lower().endswith(".riet")]
    data = [n for n in names if n.lower().endswith((".xy", ".xye", ".raw"))]
    own = [n for n in data if not os.path.splitext(n)[0].endswith(("_manipulated", "nmf_components", "_nmf"))]
    return [os.path.join(folder, n) for n in (riet or own or data)]


def item_key(path, n):
    """The plotter's key of pattern n of a file ('<normcase abspath>|n')."""
    return f"{os.path.normcase(os.path.abspath(path))}|{n}"


def load_patterns(paths, wavelength=None):
    """[(key, label, Pattern)] for the files, one per pattern (a multi-range .raw: per range)."""
    from read_riet import Pattern
    out = []
    for path in paths:
        stem = os.path.splitext(os.path.basename(path))[0]
        if path.lower().endswith(".riet"):
            pats = [Pattern.from_riet(path)]
        else:
            pats = Pattern.from_xy_ranges(path, wavelength)
        for k, p in enumerate(pats):
            out.append((item_key(path, k), stem if len(pats) == 1 else f"{stem} · {p.name}", p))
    return out


# --------------------------------------------------------------------------
# Preparing the matrix
# --------------------------------------------------------------------------
def asls(pat, width, p):
    """The plotter's AsLS background of the whole pattern (pattern_ops.asls_of: Manipulate's
    smoothness in degrees and asymmetry p), so NMF subtracts what the plot shows."""
    from pattern_ops import asls_of
    return asls_of(pat, width, p)


class Prepared:
    """The patterns on one x grid: raw (Yobs), bkg (subtracted), area (the normalisation: net =
    Y * area), Y (n x m, the matrix NMF factorises, >= 0); keys, labels, paths, values per row."""

    def __init__(self, x, raw, bkg, Y, area, keys, labels, paths, values, settings, src=None):
        self.x, self.raw, self.bkg, self.Y, self.area = x, raw, bkg, Y, area
        self.keys, self.labels, self.paths, self.values = keys, labels, paths, values
        self.settings, self.src = settings, src or {}

    @property
    def n(self):
        """The number of patterns."""
        return self.Y.shape[0]


class Stopped(Exception):
    """A progress callback asked to stop."""


def prepare(items, x_range=None, background="asls", width=4.0, p=0.01, normalise=True, values=None,
            progress=None):
    """items: [(key, label, Pattern)] in series order. The grid is the first pattern's points
    inside x_range (None: everything) and inside every pattern's range; each pattern is put on it
    by linear interpolation. background: 'asls' (each pattern's own AsLS, of its whole range), 'topas'
    (a fit's refined background; AsLS for plain patterns), 'none'. Negative values after
    subtraction are set to 0. normalise: each pattern divided by its net area. progress(i, n),
    if given, is called before each pattern; it returns True to stop (raises Stopped). values: one per
    item (or None). Patterns without Yobs are left out."""
    values = [None] * len(items) if values is None else list(values)
    kept = [(it, v) for it, v in zip(items, values) if getattr(it[2], "has_obs", True) and it[2].yobs is not None]
    items, values = [it for it, _ in kept], [v for _, v in kept]
    if len(items) < 2:
        raise ValueError("two or more patterns are needed")
    notes = set()
    if len({getattr(p, "axis", "2theta") for _, _, p in items} - {"other"}) > 1:
        raise ValueError("the patterns have different x axes (2theta, TOF): compare one kind at a time")
    lams = [p.lam for _, _, p in items if getattr(p, "axis", "2theta") == "2theta" and getattr(p, "lam", None)]
    if lams and max(lams) / min(lams) - 1 > 1e-3:
        notes.add(f"different wavelengths ({min(lams):.4g} to {max(lams):.4g} A) compared on 2theta: the same phase "
                  "does not line up")
    lo = max(float(np.nanmin(p.x)) for _, _, p in items)
    hi = min(float(np.nanmax(p.x)) for _, _, p in items)
    if x_range is not None:
        a, b = sorted(float(v) for v in x_range)
        lo, hi = max(lo, a), min(hi, b)
    x0 = np.sort(np.asarray(items[0][2].x, dtype=float))
    grid = x0[(x0 >= lo) & (x0 <= hi)]
    if grid.size < 10:
        raise ValueError(f"the patterns share too little x range ({lo:g} to {hi:g})")
    n, m = len(items), grid.size
    raw, bkg = np.zeros((n, m)), np.zeros((n, m))
    for i, (_, _, pat) in enumerate(items):
        if progress is not None and progress(i, n):
            raise Stopped()
        x, y = np.asarray(pat.x, dtype=float), np.asarray(pat.yobs, dtype=float)
        o = np.argsort(x)
        o = o[np.isfinite(x[o]) & np.isfinite(y[o])]            # (a gap in the data: bridged)
        x, y = x[o], y[o]
        raw[i] = np.interp(grid, x, y)
        if background == "none":
            continue
        if background == "topas" and getattr(pat, "has_calc", False):
            bkg[i] = np.interp(grid, x, np.asarray(pat.bkg, dtype=float)[o])
            continue
        if background == "topas":
            notes.add("plain patterns have no TOPAS background: AsLS used for them")
        bkg[i] = np.interp(grid, x, asls(pat, width, p)[o])
    net = np.clip(raw - bkg, 0.0, None)
    area = np.ones(n)
    if normalise:
        a = np.trapezoid(net, grid, axis=1) if hasattr(np, "trapezoid") else np.trapz(net, grid, axis=1)
        area = np.where(a > 0, a, 1.0)
    Y = net / area[:, None]
    settings = {"x_range": [float(grid[0]), float(grid[-1])], "background": background, "width": width,
                "p": p, "normalise": bool(normalise), "notes": sorted(notes)}
    return Prepared(grid, raw, bkg, Y, area, [it[0] for it in items], [it[1] for it in items],
                    [getattr(it[2], "file", None) or "" for it in items],
                    values, settings,
                    src={it[0]: it[2] for it in items})


# --------------------------------------------------------------------------
# NMF
# --------------------------------------------------------------------------
def nndsvda(Y, k, svd=None):
    """NNDSVD start (Boutsidis & Gallopoulos 2008), zeros filled with the mean (the 'a' variant,
    as sklearn's init='nndsvda'): deterministic, so the same data give the same answer. svd: Y's
    singular value decomposition, if known (it does not depend on k)."""
    U, S, Vt = np.linalg.svd(Y, full_matrices=False) if svd is None else svd
    n, m = Y.shape
    W, H = np.zeros((n, k)), np.zeros((k, m))
    W[:, 0] = np.sqrt(S[0]) * np.abs(U[:, 0])
    H[0] = np.sqrt(S[0]) * np.abs(Vt[0])
    for j in range(1, min(k, len(S))):
        x, y = U[:, j], Vt[j]
        xp, xn, yp, yn = np.maximum(x, 0), np.maximum(-x, 0), np.maximum(y, 0), np.maximum(-y, 0)
        nxp, nyp, nxn, nyn = (np.linalg.norm(v) for v in (xp, yp, xn, yn))
        if nxp * nyp >= nxn * nyn:
            u, v, s = xp / max(nxp, EPS), yp / max(nyp, EPS), nxp * nyp
        else:
            u, v, s = xn / max(nxn, EPS), yn / max(nyn, EPS), nxn * nyn
        W[:, j] = np.sqrt(S[j] * s) * u
        H[j] = np.sqrt(S[j] * s) * v
    avg = Y.mean()
    W[W < EPS] = avg
    H[H < EPS] = avg
    return W, H


FINAL_TOL, FINAL_ITER, FINAL_SECONDS = 1e-9, 30000, 60.0     # a run's NMF: converged (see run)
ELBOW_TOL, ELBOW_ITER = 1e-6, 1000                           # the elbow's: the error is what matters


def nmf(Y, k, max_iter=1000, tol=1e-6, max_seconds=None, converged=None, progress=None, svd=None):
    """Y ~ W.H with W, H >= 0, by HALS (hierarchical alternating least squares: each component's
    row of H, then column of W, solved exactly in turn; Cichocki & Phan 2009) from NNDSVDa.
    Stops when the relative error changes by less than tol (or after max_seconds). Returns (W, H,
    relative error ||Y - WH|| / ||Y||, iterations); converged (a dict) gets 'ok': whether it
    stopped on tol. progress(it, err, change), if given, is called every 25 iterations (change:
    the last relative change of the error); it returns True to stop there (not converged). svd: as nndsvda's."""
    Y = np.asarray(Y, dtype=float)
    W, H = nndsvda(Y, k, svd)
    WtW = W.T @ W
    ny2 = float(np.sum(Y * Y)) or 1.0
    prev, it, ok = None, 0, False
    t_end = time.monotonic() + max_seconds if max_seconds else None
    for it in range(1, max_iter + 1):
        WtY = W.T @ Y
        for j in range(k):
            H[j] = np.maximum(H[j] + (WtY[j] - WtW[j] @ H) / max(WtW[j, j], EPS), 0.0)
        HHt, YHt = H @ H.T, Y @ H.T
        for j in range(k):
            W[:, j] = np.maximum(W[:, j] + (YHt[:, j] - W @ HHt[:, j]) / max(HHt[j, j], EPS), 0.0)
        # ||Y - WH||^2 = ||Y||^2 - 2 tr(W' Y H') + tr(W'W HH')
        WtW = W.T @ W
        err2 = ny2 - 2.0 * float(np.sum(W * YHt)) + float(np.sum(WtW * HHt))
        err = np.sqrt(max(err2, 0.0) / ny2)
        change = abs(prev - err) / max(prev, EPS) if prev is not None else 1.0
        if prev is not None and change <= tol:
            ok = True
            break
        prev = err
        if progress is not None and it % 25 == 0 and progress(it, err, change):
            break
        if t_end is not None and it % 50 == 0 and time.monotonic() > t_end:
            break
    if converged is not None:
        converged["ok"] = ok
    err = float(np.linalg.norm(Y - W @ H) / np.sqrt(ny2))
    return W, H, err, it


def knee(ks, errors):
    """The elbow of a falling curve: the point furthest below the straight line from its first to
    its last point (both axes scaled 0-1; as the Kneedle method). None with fewer than 3 points."""
    ks, e = np.asarray(ks, dtype=float), np.asarray(errors, dtype=float)
    if len(ks) < 3 or not np.all(np.isfinite(e)) or e[0] == e[-1]:
        return None
    xs = (ks - ks[0]) / (ks[-1] - ks[0])
    ys = (e - e[-1]) / (e[0] - e[-1])
    d = (1.0 - xs) - ys                      # the chord runs from (0, 1) to (1, 0)
    j = int(np.argmax(d))
    return int(ks[j]) if d[j] > 0 else None


def elbow(Y, k_max=8, max_iter=ELBOW_ITER, tol=ELBOW_TOL, progress=None):
    """For k = 1..k_max: the relative error (%) of an NMF with k components, each pattern's Rp
    (%) with k components ('rp': one list per k), the singular values of Y (each / the largest)
    and the suggested k (knee of the error). k_max is cut to the number of patterns.
    progress(k, k_max, it), if given, is called before each k and every 25 iterations; it returns
    True to stop (raises Stopped). The loose tolerance is enough for errors and Rp, which settle
    long before the fractions do."""
    Y = np.asarray(Y, dtype=float)
    k_max = max(1, min(int(k_max), Y.shape[0]))
    ks = list(range(1, k_max + 1))
    den = np.sum(Y * Y, axis=1)
    den = np.where(den > 0, den, 1.0)
    errs, rps = [], []
    svd = np.linalg.svd(Y, full_matrices=False)         # once for every k: with many patterns it is the slowest part
    for k in ks:
        if progress is not None and progress(k, k_max, 0):
            raise Stopped()
        inner = None if progress is None else (lambda it, _e, _c, k=k: progress(k, k_max, it))
        W, H, err, _ = nmf(Y, k, max_iter, tol, progress=inner, svd=svd)
        errs.append(100.0 * err)
        rps.append([float(v) for v in 100.0 * np.sqrt(np.sum((Y - W @ H) ** 2, axis=1) / den)])
        if progress is not None and progress(k, k_max, max_iter):
            raise Stopped()
    sv = svd[1] / (svd[1][0] or 1.0)
    return {"k": ks, "error_pc": errs, "singular_value": [float(v) for v in sv[:k_max]],
            "knee": knee(ks, errs), "rp": rps}


SAME_R, SAME_REACH, SAME_MIN = 0.97, 1.0, 0.03       # shifted_copies: least r; largest and smallest shift, degrees


def shifted_copies(prep, H):
    """Components that look like one phase split in two by a small move of its peaks: groups
    [([component numbers, from 1], the largest shift between them in degrees 2theta)]. Two belong together when
    one, moved by a single 2theta shift, matches the other with a Pearson r of SAME_R or more (Stanev et al. 2018).
    A pair that matches best unmoved is left out: in a gradual series real components are that alike. Only for a
    2theta axis."""
    from cluster_patterns import _between, _taken, _unit
    axes = {getattr(p, "axis", "2theta") for p in prep.src.values()}
    k, x = len(H), prep.x
    if k < 2 or axes - {"2theta", "other"} or not 0 <= x[0] < x[-1] <= 180:
        return []
    grid = np.linspace(-SAME_REACH, SAME_REACH, 101)
    U = _unit(H)
    R = np.array([U @ _unit(_taken(H, *_between(x, x - v))).T for v in grid])      # shift x fixed x moved
    top, best = R.argmax(axis=0), R.max(axis=0)
    group = list(range(k))
    apart = {}
    for i in range(k):
        for j in range(i + 1, k):
            v = abs(float(grid[top[i, j]]))
            if best[i, j] >= SAME_R and v >= SAME_MIN:
                apart[i, j] = v
                a, b = group[i], group[j]
                group = [a if g == b else g for g in group]
    out = []
    for g in dict.fromkeys(group):
        m = [i for i in range(k) if group[i] == g]
        if len(m) > 1:
            out.append(([i + 1 for i in m], max(v for (i, _), v in apart.items() if i in m)))
    return out


def copies_text(copies):
    """shifted_copies' groups in words, '' for none."""
    names = lambda m: ", ".join(f"C{i}" for i in m[:-1]) + f" and C{m[-1]}"               # noqa: E731
    return " ".join(f"{names(m)} look like one phase, {'up to ' if len(m) > 2 else ''}{v:.2f}° apart: add their fractions together."
                    for m, v in copies)


class Result:
    """An NMF of a Prepared series: W (n x k amounts), H (k x m components, each summing to 1, so
    a row of W is the net intensity of each component in that pattern), fractions (% of each
    pattern's), dominant (1-based), rp (%) per pattern, error (% of ||Y||). Components are numbered
    in order of where they come in the series (C1 the one whose amounts peak earliest)."""

    def __init__(self, prep, W, H, error, iterations, elbow_=None, converged=True):
        self.converged = bool(converged)
        s = H.sum(axis=1)
        s = np.where(s > 0, s, 1.0)
        W, H = W * s[None, :], H / s[:, None]
        tot = W.sum(axis=1, keepdims=True)
        frac = np.where(tot > 0, W / np.where(tot > 0, tot, 1.0), 0.0)
        idx = np.arange(W.shape[0], dtype=float)
        cen = [(idx * frac[:, j]).sum() / max(frac[:, j].sum(), EPS) for j in range(W.shape[1])]
        o = np.argsort(cen, kind="stable")
        self.prep, self.W, self.H, self.frac = prep, W[:, o], H[o], 100.0 * frac[:, o]
        self.error, self.iterations, self.elbow = float(error), int(iterations), elbow_
        self.k = self.W.shape[1]
        rec = self.W @ self.H
        Y = prep.Y
        den = np.sum(Y * Y, axis=1)
        self.rp = np.where(den > 0, 100.0 * np.sqrt(np.sum((Y - rec) ** 2, axis=1) / np.where(den > 0, den, 1.0)), 0.0)
        self.dominant = np.argmax(self.frac, axis=1) + 1
        self.copies = shifted_copies(prep, self.H)
        self.folder = None

    @property
    def names(self):
        """The components' names: C1, C2 ..."""
        return [f"C{j + 1}" for j in range(self.k)]

    def row(self, key):
        """The row of the pattern with this key, or None."""
        try:
            return self.prep.keys.index(key)
        except ValueError:
            return None

    def contributions(self, i):
        """Pattern i's components in counts: [k x m] (W_ij H_j times its area), put back where the pattern
        was measured when its sample height or zero was taken out (prep.shift)."""
        c = self.W[i][:, None] * self.H * self.prep.area[i]
        v = 0.0 if getattr(self.prep, "shift", None) is None else float(self.prep.shift[i])
        if v:
            from cluster_patterns import put_at
            s = self.prep.settings
            c = put_at(self.prep.x, c, s["shifts"], -v, s.get("geom", "bb"), s.get("radius", 217.5))
        return c

    def fit_pattern(self, i, src=None):
        """Pattern i as a fitted pattern for the plotter: Ycalc = background + the NMF reconstruction,
        the components as 'phases' C1..Ck (no reflections). With its source pattern src: the whole
        measured pattern, fit_span the points (first, last + 1) the NMF used (outside them Ycalc is
        the background and is not drawn). Without: only the points used."""
        from read_riet import Pattern, Phase
        p = self.prep
        comps = self.contributions(i)
        x, yobs, bkg, span, o = p.x, p.raw[i] if p.raw is not None else None, p.bkg[i], None, None
        if src is not None and getattr(src, "yobs", None) is not None:
            o = np.argsort(src.x)
            sx, eps = np.asarray(src.x, dtype=float)[o], 1e-6 * (p.x[-1] - p.x[0])
            a, b = (int(np.searchsorted(sx, v, side)) for v, side in ((p.x[0] - eps, "left"), (p.x[-1] + eps, "right")))
            if b - a > 1:
                inside = sx[a:b]
                full = np.zeros((self.k, len(sx)))
                full[:, a:b] = [np.interp(inside, p.x, c) for c in comps]
                bkg = self._bkg_of(src, o)
                bkg[a:b] = np.interp(inside, p.x, p.bkg[i])
                x, yobs, comps, span = sx, np.asarray(src.yobs, dtype=float)[o], full, (a, b)
        phases = [Phase(name, None, None, comps[j], np.zeros((0, 8))) for j, name in enumerate(self.names)]
        for j, ph in enumerate(phases):
            ph.info = {"fraction": float(self.frac[i, j])}
        w = np.ones_like(x)
        if o is not None and getattr(src, "w", None) is not None and len(src.w) == len(src.x):
            w = np.interp(x, np.asarray(src.x)[o], np.asarray(src.w, dtype=float)[o])
        fit = Pattern(p.labels[i], x, yobs, bkg + comps.sum(axis=0), w, None, None, phases,
                      file=(getattr(src, "file", None) or p.paths[i] or None),
                      info={"nmf_rp": float(self.rp[i])})
        if src is not None:
            fit.axis, fit.lam, fit.tof = src.axis, src.lam, src.tof
        fit.nmf, fit.fit_span = True, span
        return fit

    def _bkg_of(self, src, o):
        """The run's kind of background of the whole pattern src, its points in the order o."""
        s = self.prep.settings
        if s["background"] == "none":
            return np.zeros(len(o))
        if s["background"] == "topas" and getattr(src, "has_calc", False):
            return np.array(src.bkg, dtype=float)[o]
        return np.array(asls(src, float(s.get("width", 4.0)), float(s.get("p", 0.01))))[o]

    def summary(self):
        """One line: k, the error, the fits' Rp, and a warning if the run did not converge."""
        mean_rp = float(np.mean(self.rp)) if len(self.rp) else 0.0
        return (f"k = {self.k}: {self.prep.n} patterns, error {100 * self.error:.2f}% of the data, "
                f"Rp mean {mean_rp:.2f}% (worst {float(np.max(self.rp)):.2f}%)"
                + ("" if getattr(self, "converged", True) else
                   f"; NOT fully converged ({self.iterations} iterations): fractions may still move"))


def run(prep, k, max_iter=FINAL_ITER, tol=FINAL_TOL, elbow_k=None, max_seconds=FINAL_SECONDS, progress=None):
    """NMF of a Prepared series with k components (and the elbow up to elbow_k first, if given).

    Converged tightly on purpose: along a series the error is often nearly flat while the
    fractions still move (Tom's AMM70 set, k = 2: the error goes from 8.227 % to 8.216 % while the
    last pattern's C1:C2 goes from 51:49 at 200 iterations to 1:99 converged), so where an NMF
    stops decides its fractions. Converged, the answer is the minimum and the same every time;
    with the right k that takes well under a second (it is slow only when k is too large).
    progress: as nmf's (stopping keeps the result so far, marked not converged)."""
    el = elbow(prep.Y, elbow_k) if elbow_k else None
    k = max(1, min(int(k), prep.n))
    conv = {}
    W, H, err, it = nmf(prep.Y, k, max_iter, tol, max_seconds, conv, progress)
    return Result(prep, W, H, err, it, el, conv.get("ok", True))


# --------------------------------------------------------------------------
# Writing and reading a run
# --------------------------------------------------------------------------
def _word(text):
    """A file name as one word of a results table (spaces would split it into columns)."""
    return re.sub(r"\s+", "_", text.strip()) or "-"


def write_elbow(folder, el):
    """Write the elbow (error and singular value for each k) to its file in folder; returns the path."""
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, ELBOW)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"# NMF elbow, nmf_patterns.py {time.strftime('%Y-%m-%d %H:%M')}; suggested k {el.get('knee')}\n")
        fh.write("k error_pc singular_value\n")
        for k, e, s in zip(el["k"], el["error_pc"], el["singular_value"]):
            fh.write(f"{k} {e:.6g} {s:.6g}\n")
    return path


COMPONENT_FILE = re.compile(r"nmf_k\d+_C\d+\.xy", re.I)       # write_components' files


def write_components(folder, res):
    """Each component as a pattern file nmf_k<k>_C<j>.xy in folder, in counts: its part of the pattern that has
    most of it. Returns the paths."""
    from read_riet import NO_BKG_MARK
    os.makedirs(folder, exist_ok=True)
    amounts, paths = res.W * res.prep.area[:, None], []
    for j, name in enumerate(res.names):
        i = int(np.argmax(amounts[:, j]))
        path = os.path.join(os.path.abspath(folder), f"nmf_k{res.k}_{name}.xy")
        np.savetxt(path, np.column_stack([res.prep.x, amounts[i, j] * res.H[j]]), fmt=["%.6f", "%.6g"], comments="",
                   header=f"{NO_BKG_MARK}: NMF component {name} of {res.k}, as in {res.prep.labels[i]}", encoding="utf-8")
        paths.append(path)
    return paths


def save_npz(path, **arrays):
    """np.savez_compressed at the quickest compression: about the same size for patterns, several times faster."""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED, compresslevel=1) as z:
        for name, a in arrays.items():
            with z.open(name + ".npy", "w", force_zip64=True) as fh:
                np.lib.format.write_array(fh, np.asanyarray(a), allow_pickle=False)


def write_run(folder, res, write_fits=False):
    """Write the run's files (see the module help) to folder; returns the folder."""
    p = res.prep
    os.makedirs(folder, exist_ok=True)
    stamp = time.strftime("%Y-%m-%d %H:%M")
    head = [f"# NMF of {p.n} patterns, nmf_patterns.py {stamp}",
            f"# k {res.k}; x {p.settings['x_range'][0]:g} to {p.settings['x_range'][1]:g}; background "
            f"{p.settings['background']}; normalised by area: {'yes' if p.settings['normalise'] else 'no'}; "
            f"shifts taken out: {p.settings.get('shifts', 'none')}",
            "# Rp: 100 sqrt(sum (y - ycalc)^2 / sum y^2) of the prepared pattern; Cj_pc: % of its net "
            "intensity in component j (not wt%); Cj_w: that net intensity in the data's units (its share "
            "times the pattern's net area)"]
    el = res.elbow if res.elbow and len((res.elbow.get("rp") or [[]])[0]) == p.n else None
    if el:
        head.append("# Rp_kN: each pattern's Rp with N components (the elbow's runs). k, error_pc, "
                    "singular_value: the elbow, on rows of their own after the patterns (file elbow_kN)")
    if not getattr(res, "converged", True):
        head.append(f"# NOT fully converged ({res.iterations} iterations): the fractions may still move")
    if res.copies:
        head.append("# " + copies_text(res.copies))
    has_val = any(v is not None for v in p.values)
    cols = ["order", "file"] + (["value"] if has_val else []) + ["Rp"] + [f"{c}_pc" for c in res.names] \
        + [f"{c}_w" for c in res.names] + ["dominant"]
    shift = getattr(p, "shift", None)
    if shift is not None:
        cols.append({"height": "height_mm", "zero": "zero_deg"}[p.settings["shifts"]])
    if el:
        cols += [f"Rp_k{k}" for k in el["k"]] + ["k", "error_pc", "singular_value"]
    amounts = res.W * p.area[:, None]
    with open(os.path.join(folder, RESULTS), "w", encoding="utf-8") as fh:
        fh.write("\n".join(head) + "\n" + " ".join(cols) + "\n")
        for i in range(p.n):
            row = [str(i + 1), _word(p.labels[i])]
            if has_val:
                row.append("nan" if p.values[i] is None else f"{p.values[i]:.10g}")
            row += [f"{res.rp[i]:.4f}"] + [f"{v:.4f}" for v in res.frac[i]] + [f"{v:.6g}" for v in amounts[i]] \
                + [str(int(res.dominant[i]))] + ([f"{shift[i]:.4f}"] if shift is not None else [])
            if el:
                row += [f"{el['rp'][j][i]:.4f}" for j in range(len(el["k"]))] + ["nan"] * 3
            fh.write(" ".join(row) + "\n")
        # the elbow on rows of its own: a point there is not a pattern (Trends links a row's file name
        # to its pattern for a click and marks the pattern shown)
        for j, k in enumerate(el["k"] if el else []):
            row = ["nan", f"elbow_k{k}"] + (["nan"] if has_val else []) + ["nan"] * (2 + 2 * res.k + (shift is not None)) \
                + ["nan"] * len(el["k"]) + [str(k), f"{el['error_pc'][j]:.6g}", f"{el['singular_value'][j]:.6g}"]
            fh.write(" ".join(row) + "\n")
    peak = res.H.max(axis=1, keepdims=True)
    comp = 100.0 * res.H / np.where(peak > 0, peak, 1.0)
    with open(os.path.join(folder, COMPONENTS), "w", encoding="utf-8") as fh:
        fh.write(f"' NMF components, nmf_patterns.py {stamp}: each scaled to 100 at its strongest point\n")
        fh.write("' x " + " ".join(res.names) + "\n")
        np.savetxt(fh, np.column_stack([p.x, comp.T]), fmt="%.6g")
    if res.elbow:
        write_elbow(folder, res.elbow)
    meta = {"format": 1, "written": stamp, "k": res.k, "error": res.error, "iterations": res.iterations,
            "converged": getattr(res, "converged", True), "settings": p.settings, "files": p.paths, "labels": p.labels, "keys": p.keys, "values": p.values,
            "elbow": res.elbow, "copies": res.copies}
    with open(os.path.join(folder, RUN_JSON), "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=1)
    save_npz(os.path.join(folder, RUN_NPZ), x=p.x, raw=p.raw, bkg=p.bkg, Y=p.Y, area=p.area,
             W=res.W, H=res.H, **({"shift": shift} if shift is not None else {}))
    if write_fits:
        fd = os.path.join(folder, "fits")
        os.makedirs(fd, exist_ok=True)
        for i in range(p.n):
            comps = res.contributions(i)
            data = np.column_stack([p.x, p.raw[i], p.bkg[i], p.bkg[i] + comps.sum(axis=0), comps.T])
            name = re.sub(r"[^\w.-]+", "_", p.labels[i]).replace(".", "_")
            with open(os.path.join(fd, name + "_nmf.xy"), "w", encoding="utf-8") as fh:
                fh.write(f"' {p.labels[i]}: x yobs bkg ycalc {' '.join(res.names)} (counts)\n")
                np.savetxt(fh, data, fmt="%.6g")
    res.folder = os.path.abspath(folder)
    return res.folder


def read_run(folder):
    """A run written by write_run, as a Result (its Prepared without the source patterns)."""
    with open(os.path.join(folder, RUN_JSON), encoding="utf-8") as fh:
        meta = json.load(fh)
    z = np.load(os.path.join(folder, RUN_NPZ))
    prep = Prepared(z["x"], z["raw"], z["bkg"], z["Y"], z["area"], meta["keys"], meta["labels"], meta["files"],
                    meta.get("values") or [None] * len(meta["keys"]), meta["settings"])
    if "shift" in z:
        prep.shift = z["shift"]
    res = Result.__new__(Result)
    W, H = z["W"], z["H"]
    res.prep, res.W, res.H, res.k = prep, W, H, W.shape[1]
    tot = W.sum(axis=1, keepdims=True)
    res.frac = 100.0 * np.where(tot > 0, W / np.where(tot > 0, tot, 1.0), 0.0)
    rec = W @ H
    den = np.sum(prep.Y ** 2, axis=1)
    res.rp = np.where(den > 0, 100.0 * np.sqrt(np.sum((prep.Y - rec) ** 2, axis=1) / np.where(den > 0, den, 1.0)), 0.0)
    res.dominant = np.argmax(res.frac, axis=1) + 1
    res.error, res.iterations, res.elbow = float(meta.get("error", 0)), int(meta.get("iterations", 0)), meta.get("elbow")
    res.converged = bool(meta.get("converged", True))
    res.copies = [(list(m), float(v)) for m, v in meta.get("copies") or []]
    res.folder = os.path.abspath(folder)
    return res


def default_folder(paths):
    """nmf\\ beside the first file."""
    return os.path.join(os.path.dirname(os.path.abspath(paths[0])), "nmf")


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------
def main(argv=None):
    """The command line: read and prepare the patterns, choose k if none is given, run the NMF, write the run
    and print the fractions."""
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="*", help="pattern files (.riet .xy .xye .raw) in series order, or one folder")
    ap.add_argument("--list", metavar="FILE", help="an ordered file list (first word a file, then an optional value)")
    ap.add_argument("--k", type=int, help="number of components (default: the elbow's suggestion)")
    ap.add_argument("--elbow", action="store_true", help="also run k = 1..--k-max and write nmf_elbow.txt")
    ap.add_argument("--k-max", type=int, default=8, help="largest k the elbow tries (default 8)")
    ap.add_argument("--x", nargs=2, type=float, metavar=("MIN", "MAX"), help="x range (default: all shared)")
    ap.add_argument("--background", choices=["asls", "topas", "none"], default="asls",
                    help="asls (default), topas (a .riet's refined background), none")
    ap.add_argument("--width", type=float, default=4.0, help="AsLS smoothness, degrees (default 4)")
    ap.add_argument("--p", type=float, default=0.01, help="AsLS asymmetry (default 0.01)")
    ap.add_argument("--no-normalise", action="store_true", help="do not divide each pattern by its area")
    ap.add_argument("--shifts", choices=["none", "height", "zero"], default="height",
                    help="sample height or 2theta zero taken out first, against similar patterns (default height)")
    ap.add_argument("--geometry", choices=["bb", "cap"], default="bb",
                    help="for a height: Bragg-Brentano (default) or capillary")
    ap.add_argument("--radius", type=float, default=217.5, help="goniometer radius, mm, for a height (default 217.5)")
    ap.add_argument("--wavelength", type=float, help="for plain patterns (only labels the axis)")
    ap.add_argument("--max-iter", type=int, default=FINAL_ITER,
                    help=f"most iterations of the final NMF (default {FINAL_ITER}; it stops sooner when converged)")
    ap.add_argument("--out", metavar="DIR", help="output folder (default nmf\\ beside the first file)")
    ap.add_argument("--write-fits", action="store_true", help="also write each pattern's fit (fits\\)")
    a = ap.parse_args(argv)
    values = None
    if a.list:
        listed = read_list(a.list)
        paths, values = [f for f, _ in listed], [v for _, v in listed]
    elif len(a.inputs) == 1 and os.path.isdir(a.inputs[0]):
        paths = folder_patterns(a.inputs[0])
    else:
        paths = list(a.inputs)
    missing = [f for f in paths if not os.path.isfile(f)]
    if missing:
        ap.error("not found: " + ", ".join(missing[:5]) + (" ..." if len(missing) > 5 else ""))
    if len(paths) < 1:
        ap.error("give pattern files, a folder or --list")
    items = load_patterns(paths, a.wavelength)
    if values is not None:                       # a list's value per file -> per pattern
        by_file = {os.path.normcase(os.path.abspath(f)): v for f, v in zip(paths, values)}
        values = [by_file.get(key.rpartition("|")[0]) for key, _, _ in items]
    from cluster_patterns import align
    prep = align(prepare(items, a.x, a.background, a.width, a.p, not a.no_normalise, values), a.shifts, a.geometry,
                 a.radius)
    for note in prep.settings["notes"]:
        print("note:", note)
    el = elbow(prep.Y, a.k_max) if (a.elbow or not a.k) else None
    k = a.k or (el["knee"] if el and el["knee"] else 2)
    res = run(prep, k, a.max_iter)
    res.elbow = el
    folder = write_run(a.out or default_folder(paths), res, a.write_fits)
    if el:
        print("elbow: k " + "  ".join(f"{kk}:{e:.2f}%" for kk, e in zip(el["k"], el["error_pc"]))
              + f"; suggested k {el['knee']}")
    print(res.summary())
    if res.copies:
        print("note:", copies_text(res.copies))
    for i in range(prep.n):
        fr = " ".join(f"{c} {f:5.1f}%" for c, f in zip(res.names, res.frac[i]))
        print(f"  {i + 1:3d} {prep.labels[i][:48]:48s} Rp {res.rp[i]:6.2f}%  {fr}")
    print(f"wrote {folder}")


if __name__ == "__main__":
    main()
