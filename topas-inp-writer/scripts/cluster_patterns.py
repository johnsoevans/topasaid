#!/usr/bin/env python
"""cluster_patterns.py -- sort powder patterns into clusters of similar ones (no structures needed).

Every pair of patterns is compared (after background subtraction, on one x grid); similar patterns
are joined into a tree, and the tree is cut at a distance: each branch below the cut is a cluster.
A cluster means "the same phases with similar peaks", not "the same composition". A solid solution
is cut into pieces, and a phase of a few wt% does not make a cluster of its own.

    python cluster_patterns.py FOLDER                    # every .riet (else .xy/.xye/.raw) in FOLDER
    python cluster_patterns.py a.xye b.xye c.xye --cut 0.16
    python cluster_patterns.py --list files.list --shifts zero --x 10 80 --out res

Distance = (1 - r) / 2, r the correlation of two patterns (0: the same, 0.5: nothing in common).
Patterns are first smoothed over about half a peak width, so that counting noise does not keep them apart.
The cut, if not given, is the one with the best mean silhouette: a suggestion, to be looked at. When a much
finer cut is nearly as good, the coarser one is suggested and the finer one named.
Clusters are numbered along the tree, so neighbours in number are alike.
Clustering whole patterns: Barr, Dong & Gilmore, J. Appl. Cryst. 37, 243 (2004). Silhouettes: Rousseeuw,
J. Comput. Appl. Math. 20, 53 (1987).

--shifts height | zero: the sample height or 2theta zero of each pattern against the most typical
pattern of its cluster is found and taken out before the clusters are made (the files are not
changed). It puts right a sample mounted high or low, not a cell that has changed.

Writes, in --out (default clusters\\ beside the first file):
    cluster_results.txt   one row per pattern: order file [value] cluster size typical (1: the most
                          typical of its cluster) distance (to it) silhouette map_x map_y [shift]. A
                          results table: the plotter's Trends reads it
    cluster_run.json      the settings and files; cluster_run.npz the numbers

Needs numpy and scipy. Used by the plotter's Multivariate panel. In development: not part of a
release yet.
"""
from __future__ import annotations

import argparse
import copy
import json
import os
import sys
import time
from concurrent.futures import as_completed, ThreadPoolExecutor

import numpy as np

import nmf_patterns as nm

RESULTS, RUN_JSON, RUN_NPZ = "cluster_results.txt", "cluster_run.json", "cluster_run.npz"
HOW = {"sqrt": "correlation of the square roots", "linear": "correlation",
       "ranks": "mean of the correlation and the rank correlation"}
METHODS = ("average", "complete", "single")
REACH = {"height": 0.26, "zero": 0.12}      # the largest shift looked for: mm at R = 217.5 mm, degrees 2theta
BLOCK = 32                                  # patterns lined up together (best_shifts)
ALIGN_CUT = 0.10                            # clusters for the shifts: tight, so only like is matched to like
MAX_SUGGEST = (40, 100)                     # most clusters the suggested cut may give: a tenth of the patterns, in these limits
NEAR, FINER = 0.03, 1.5                     # suggest_cut: silhouettes this close are as good; a finer cut has this many times the clusters
ALIKE_SMOOTH = 0.077                        # ALIKE for smoothed patterns, whose distances are about a quarter smaller
ALIKE, WEAK = 0.10, 0.50                    # caution(): the whole tree this low; a mean silhouette below this


# --------------------------------------------------------------------------
# Comparing patterns
# --------------------------------------------------------------------------
def _unit(A):
    """A's rows with their mean removed and scaled to unit length, so that their products are correlations."""
    A = A - A.mean(axis=-1, keepdims=True)
    n = np.linalg.norm(A, axis=-1, keepdims=True)
    return A / np.where(n > 0, n, 1.0)


def smooth_points(Y):
    """Half the base, in points, of the triangle smooth() runs over the rows of Y: about half the width of their
    peaks, from where the patterns' autocorrelation falls to half (noise is only in its first point). 1: none."""
    from scipy.fft import irfft, next_fast_len, rfft
    m = Y.shape[1]
    A = _unit(Y[np.linspace(0, len(Y) - 1, min(len(Y), 200)).astype(int)])
    n = next_fast_len(2 * m, real=True)
    a = irfft((np.abs(rfft(A, n, axis=1)) ** 2).mean(axis=0), n)[:m]
    low = np.flatnonzero(a[1:] < 0.5 * a[1])
    return int(np.clip(round(0.7 * (low[0] + 1)), 1, max(m // 100, 1))) if low.size else 1


def smooth(Y, r):
    """The rows of Y with a triangle of half-base r points run over them."""
    if r < 2:
        return Y
    from scipy.ndimage import convolve1d
    return convolve1d(Y, (r - np.abs(np.arange(1 - r, r))) / r ** 2, axis=1, mode="nearest")


def similarity(Y, how="sqrt"):
    """The n x n correlations of the rows of Y. sqrt: of the square roots (weak peaks count too);
    linear: of the intensities (the strongest peaks decide); ranks: the mean of the linear and the
    rank (Spearman) correlation, as PolySNAP."""
    Y = np.asarray(Y, dtype=float)
    if how == "sqrt":
        U = _unit(np.sqrt(np.clip(Y, 0, None)))
        return U @ U.T
    U = _unit(Y)
    R = U @ U.T
    if how == "ranks":
        from scipy.stats import rankdata
        V = _unit(rankdata(Y, axis=1))
        R = 0.5 * (R + V @ V.T)
    return R


def distances(R):
    """Distances (1 - R) / 2 from a correlation matrix R: 0 alike, 1 opposite; symmetric, zero diagonal."""
    D = np.clip((1.0 - R) / 2.0, 0.0, 1.0)
    D = 0.5 * (D + D.T)
    np.fill_diagonal(D, 0.0)
    return D


def link(D, method="average"):
    """The tree of a distance matrix D (scipy's linkage array), joined by method."""
    from scipy.cluster.hierarchy import linkage
    from scipy.spatial.distance import squareform
    # optimal_ordering: the tree turned so that neighbouring leaves are alike (slow for thousands)
    return linkage(squareform(D, checks=False), method, optimal_ordering=len(D) <= 1000)


def cut_tree(Z, cut):
    """Cluster number (1..) of each pattern for the tree cut at this distance, numbered along the tree."""
    from scipy.cluster.hierarchy import fcluster, leaves_list
    lab = fcluster(Z, cut, "distance")
    new = {}
    for i in leaves_list(Z):
        new.setdefault(lab[i], len(new) + 1)
    return np.array([new[c] for c in lab])


def _sums(D, lab):
    """n x k: each pattern's summed distance to every cluster."""
    M = np.zeros((len(lab), int(lab.max())))
    M[np.arange(len(lab)), lab - 1] = 1.0
    return D @ M


def silhouettes(D, lab, S=None):
    """Each pattern's silhouette: (b - a) / max(a, b), a its mean distance to its own cluster, b to the
    nearest other one. 1: well inside, 0: between two, 0 for a cluster of one. S: _sums(D, lab), if known."""
    k = int(lab.max())
    if k < 2:
        return np.zeros(len(lab))
    n = np.bincount(lab - 1, minlength=k).astype(float)
    S = _sums(D, lab) if S is None else S
    i = np.arange(len(lab))
    own = n[lab - 1]
    a = S[i, lab - 1] / np.maximum(own - 1, 1)
    B = S / n
    B[i, lab - 1] = np.inf
    b = B.min(axis=1)
    top = np.maximum(a, b)
    return np.where((own > 1) & (top > 0), (b - a) / np.where(top > 0, top, 1.0), 0.0)


def suggest_cut(D, Z, k_max=None):
    """(cut, {number of clusters: mean silhouette}): the cut with the best mean silhouette, half way
    between the two joins it lies between; at most k_max clusters (MAX_SUGGEST). When a cut with FINER to 3
    times fewer clusters is as good to within NEAR, that one: finer_cut gives the other."""
    h = Z[:, 2]
    n = len(D)
    if k_max is None:
        k_max = min(max(n // 10, MAX_SUGGEST[0]), MAX_SUGGEST[1])
    out, best, fine = {}, None, None
    for k in range(min(k_max, n - 1), 1, -1):       # from the finest cut: a coarser one only joins its clusters
        lo, hi = h[n - 1 - k], h[n - k]             # the join that made k clusters, and the next one up
        if hi - lo <= 1e-12:
            continue
        c = 0.5 * (lo + hi)
        lab = cut_tree(Z, c)
        if fine is None:
            fine, S0 = lab, _sums(D, lab)
            first = np.unique(fine, return_index=True)[1]       # a pattern of each of the finest clusters
        J = np.zeros((S0.shape[1], int(lab.max())))
        J[np.arange(len(J)), lab[first] - 1] = 1.0
        s = float(silhouettes(D, lab, S0 @ J).mean())
        out[k] = s
        if best is None or s >= best[0]:
            best = (s, c)
    if best is None:
        return float(h[-1]) * 0.5, {}
    k = max(out, key=lambda c: (out[c], -c))
    coarse = {c: s for c, s in out.items() if k / 3 <= c <= k / FINER and s >= out[k] - NEAR}
    return (_cut_for(Z, max(coarse, key=coarse.get)) if coarse else best[1]), dict(sorted(out.items()))


def _cut_for(Z, k):
    """The distance that cuts the tree into k clusters: half way between two joins."""
    n = len(Z) + 1
    return 0.5 * float(Z[n - 1 - k, 2] + Z[n - k, 2])


def finer_cut(Z, scores, k):
    """(number of clusters, cut) of the best cut with at least FINER times k clusters, if its mean silhouette is
    within NEAR of the one for k or better; else None. scores: suggest_cut's."""
    fine = {c: s for c, s in scores.items() if c >= FINER * k and s >= scores.get(k, 2.0) - NEAR}
    c = max(fine, key=fine.get) if fine else None
    return (c, _cut_for(Z, c)) if fine else None


def medoids(D, lab):
    """{cluster: its most typical pattern}: the smallest summed distance to the others in it."""
    out = {}
    for c in range(1, int(lab.max()) + 1):
        m = np.flatnonzero(lab == c)
        out[c] = int(m[D[np.ix_(m, m)].sum(axis=1).argmin()])
    return out


def scaling(D):
    """Classical multidimensional scaling: n x 2 map coordinates, distances kept as well as two
    dimensions can. Returns (xy, the fraction of the spread the two axes hold)."""
    n = len(D)
    if n < 3:
        return np.column_stack([np.arange(n) * (D[0, -1] if n else 0.0), np.zeros(n)]), 1.0
    Q = D ** 2
    B = -0.5 * (Q - Q.mean(axis=0) - Q.mean(axis=1)[:, None] + Q.mean())
    if n > 600:
        from scipy.sparse.linalg import eigsh
        w, v = eigsh(B, k=2, which="LA", v0=np.ones(n) + 1e-3 * np.arange(n))
    else:
        w, v = np.linalg.eigh(B)
    o = np.argsort(w)[::-1][:2]
    w, v = np.maximum(w[o], 0.0), v[:, o]
    v = v * np.where(v[np.abs(v).argmax(axis=0), [0, 1]] < 0, -1.0, 1.0)        # the same way up every time
    total = float(np.abs(np.diag(B)).sum()) or 1.0
    return v * np.sqrt(w), min(float(w.sum()) / total, 1.0)


def tree_layout(Z):
    """(leaf order, x and height of every node): leaves at x = 0, 1, 2 .. along the tree, a join half
    way between its two branches. Nodes 0 .. n-1 are the patterns, n + i the join of row i of Z."""
    from scipy.cluster.hierarchy import leaves_list
    order = leaves_list(Z)
    n = len(order)
    x, h = np.zeros(2 * n - 1), np.zeros(2 * n - 1)
    x[order] = np.arange(n)
    for i, (a, b, d, _) in enumerate(Z):
        x[n + i], h[n + i] = 0.5 * (x[int(a)] + x[int(b)]), d
    return order, x, h


# --------------------------------------------------------------------------
# Taking out the sample height or zero
# --------------------------------------------------------------------------
def _between(x, u):
    """Where the points u lie on grid x: (the point before each, the fraction of the way to the next)."""
    j = np.clip(np.searchsorted(x, u) - 1, 0, len(x) - 2)
    return j, np.clip((u - x[j]) / (x[j + 1] - x[j]), 0.0, 1.0)


def _taken(Y, j, f):
    """The rows of Y at the places _between gives."""
    a, b = np.take(Y, j, axis=-1), np.take(Y, j + 1, axis=-1)
    a *= 1.0 - f
    b *= f
    a += b
    return a


def put_at(x, Y, kind, v, geom="bb", radius=217.5):
    """The pattern(s) Y on grid x moved by a shift of v (pattern_ops.shift_of: the value Manipulate would
    take), still on grid x."""
    from pattern_ops import shift_of
    return _taken(Y, *_between(x, x - shift_of(x, kind, v, geom, radius))) if v else Y


def best_shifts(x, Y, ref, kind, geom="bb", radius=217.5, progress=None):
    """The shift of each row of Y that makes it most like its row of ref (correlation of the square roots;
    top of a parabola through the best three). Returns (shifts, whether each is at the end of the range).
    progress(patterns done, patterns), if given, returns True to stop (raises nmf_patterns.Stopped)."""
    from pattern_ops import shift_of
    vmax = REACH[kind] * (radius / 217.5 if kind == "height" else 1.0)
    grid = np.linspace(-vmax, vmax, 81)
    C = np.zeros((len(grid), len(Y)))
    to = [_between(x, x - shift_of(x, kind, v, geom, radius)) for v in grid]

    def block(a):
        """The correlations of BLOCK patterns from a on, at every trial shift."""
        s = np.sqrt(np.clip(Y[a:a + BLOCK], 0, None))
        u = _unit(np.sqrt(np.clip(ref[a:a + BLOCK], 0, None)))
        for g, (j, f) in enumerate(to):
            t = _taken(s, j, f)
            t -= t.mean(axis=1, keepdims=True)
            n = np.sqrt(np.einsum("ij,ij->i", t, t))
            C[g, a:a + BLOCK] = np.einsum("ij,ij->i", t, u) / np.where(n > 0, n, 1.0)

    starts = range(0, len(Y), BLOCK)                # small blocks stay in the processor's cache, and share its cores
    with ThreadPoolExecutor(min(len(starts), max(1, (os.cpu_count() or 2) // 2))) as ex:
        jobs = [ex.submit(block, a) for a in starts]
        for i, job in enumerate(as_completed(jobs), 1):
            job.result()
            if progress is not None and progress(min(i * BLOCK, len(Y)), len(Y)):
                ex.shutdown(wait=False, cancel_futures=True)
                raise nm.Stopped()
    top = C.argmax(axis=0)
    k = np.clip(top, 1, len(grid) - 2)
    i = np.arange(len(Y))
    a, b, c = C[k - 1, i], C[k, i], C[k + 1, i]
    den = a - 2 * b + c
    d = np.where(den < 0, 0.5 * (a - c) / np.where(den < 0, den, -1.0), 0.0)
    return grid[k] + (grid[1] - grid[0]) * np.clip(d, -1, 1), (top == 0) | (top == len(grid) - 1)


def align(prep, kind="height", geom="bb", radius=217.5, how="sqrt", progress=None):
    """A copy of prep (nmf_patterns.Prepared) with each pattern's sample height or zero taken out of the
    matrix, against the most typical pattern of its (tight) cluster; a pattern alone in its cluster
    stays, and so does a series whose patterns are all alike. raw, bkg and area stay as measured.
    shift: the values. x must be 2theta; else unchanged, with a note."""
    out = copy.copy(prep)
    out.settings = dict(prep.settings, shifts="none", shifts_asked=kind)
    if kind == "none":
        return out
    axes = {getattr(p, "axis", "2theta") for p in prep.src.values()} or {"2theta"}
    if axes - {"2theta", "other"} or not 0 <= prep.x[0] < prep.x[-1] <= 180:
        out.settings["notes"] = list(prep.settings.get("notes") or []) + [
            "shifts not taken out (they need a 2theta axis)"]
        return out
    # 'other': a plain pattern whose file does not say what its x is
    if "other" in axes:
        out.settings["notes"] = list(prep.settings.get("notes") or []) + ["x taken to be 2theta for the shifts"]
    D = distances(similarity(prep.Y, how))
    Z = link(D)
    if Z[-1, 2] < ALIKE:
        # a gradual series: the small moves of its peaks are what changes, and taking them out against
        # one or another reference puts steps in it
        out.settings["notes"] = list(prep.settings.get("notes") or []) + [
            "shifts not taken out (the patterns are all alike: small moves may be real)"]
        return out
    lab = cut_tree(Z, ALIGN_CUT)
    med = medoids(D, lab)
    ref = np.array([med[c] for c in lab])
    v, at_end = best_shifts(prep.x, prep.Y, prep.Y[ref], kind, geom, radius, progress)
    v[ref == np.arange(prep.n)] = 0.0
    # at the end of the range it is not a sample height: another phase's peak, or a cell that has changed
    bad = at_end & (ref != np.arange(prep.n))
    v[bad] = 0.0
    out.shift = v
    out.Y = np.array([put_at(prep.x, y, kind, s, geom, radius) for y, s in zip(prep.Y, v)])
    out.settings.update(shifts=kind, geom=geom, radius=float(radius))
    if bad.any():
        names = [prep.labels[i] for i in np.flatnonzero(bad)]
        out.settings["notes"] = list(out.settings.get("notes") or []) + [
            f"no believable {kind} shift for {len(names)} patterns, left as measured: " + ", ".join(names[:5])
            + (" ..." if len(names) > 5 else "")]
    return out


# --------------------------------------------------------------------------
# The clusters
# --------------------------------------------------------------------------
class Clusters:
    """The tree of a Prepared series and its clusters at the present cut: labels (1.., along the tree),
    medoid {cluster: row}, sil (silhouettes), size {cluster: n}, xy (the map), order (rows along the
    tree). recut() changes the cut; everything else stays."""

    def __init__(self, prep, how="sqrt", method="average", cut=None):
        self.prep, self.how, self.method = prep, how, method
        self.smooth = smooth_points(prep.Y)
        self.D = distances(similarity(smooth(prep.Y, self.smooth), how))
        self.Z = link(self.D, method)
        self.xy, self.map_share = scaling(self.D)
        self.suggested, self.scores = suggest_cut(self.D, self.Z)
        self.folder = None
        self._layout()
        self.recut(self.suggested if cut is None else cut)

    def _layout(self):
        """Work out where the tree's leaves and nodes are drawn."""
        self.order, self.node_x, self.node_h = tree_layout(self.Z)
        self.finer = None                       # (number of clusters, cut) of a finer cut as good as the suggested one
        if not self.alike:
            self.finer = finer_cut(self.Z, self.scores, int(cut_tree(self.Z, self.suggested).max()))

    def recut(self, cut):
        """Cut the tree at distance cut and set what follows from it: labels, k, the typical pattern,
        silhouettes and size of each cluster. Returns self."""
        self.cut = float(cut)
        self.labels = cut_tree(self.Z, self.cut)
        self.k = int(self.labels.max())
        self.medoid = medoids(self.D, self.labels)
        self.sil = silhouettes(self.D, self.labels)
        self.size = {c: int((self.labels == c).sum()) for c in range(1, self.k + 1)}
        self.to_typical = self.D[np.arange(len(self.D)), [self.medoid[c] for c in self.labels]]
        return self

    @property
    def top(self):
        """The distance of the last join: a cut above it gives one cluster."""
        return float(self.Z[-1, 2])

    @property
    def alike(self):
        """Whether the whole tree is so low that the patterns are all alike."""
        return self.top < (ALIKE_SMOOTH if self.smooth > 1 else ALIKE)

    def row(self, key):
        """The row of the pattern with this key, or None."""
        try:
            return self.prep.keys.index(key)
        except ValueError:
            return None

    def members(self, c):
        """The rows of cluster c, the most typical first."""
        m = np.flatnonzero(self.labels == c)
        return m[np.argsort(self.to_typical[m], kind="stable")]

    def caution(self):
        """Why the clusters should not be taken at face value, or ''. A tree can always be cut, so a series
        that changes gradually (heating, a solid solution) is cut too, where nothing sudden happens."""
        if self.alike:
            return "the patterns are all alike: these may not be real groups"
        if self.k > 1 and float(self.sil.mean()) < WEAK:
            return "the clusters are not well separated: a gradual change, or a cut in the wrong place"
        return ""

    def finer_text(self):
        """The finer cut in words while the clusters shown are coarser, or ''."""
        return (f"{self.finer[0]} clusters (cut {self.finer[1]:.3f}) separate the patterns about as well: the same groups, split further"
                if self.finer and self.k < self.finer[0] else "")

    def summary(self):
        """One line: the cut, how many clusters and of what size, and the mean silhouette."""
        big = sum(1 for n in self.size.values() if n >= 3)
        one = sum(1 for n in self.size.values() if n == 1)
        return (f"cut {self.cut:.3g}: {self.k} clusters of {self.prep.n} patterns ({big} of three or more, "
                f"{one} of one); mean silhouette {float(self.sil.mean()):.2f}")


def run(prep, how="sqrt", method="average", cut=None):
    """Cluster prepared patterns (nmf_patterns.prepare, align). cut None: the suggested cut. ValueError for
    fewer than three."""
    if prep.n < 3:
        raise ValueError("clustering needs three or more patterns")
    return Clusters(prep, how, method, cut)


def default_folder(paths):
    """The output folder when none is given: 'clusters' beside the first file."""
    return os.path.join(os.path.dirname(os.path.abspath(paths[0])), "clusters")


def write_results(folder, cl):
    """cluster_results.txt for the present cut."""
    p, s = cl.prep, cl.prep.settings
    has_val = any(v is not None for v in p.values)
    shift = getattr(p, "shift", None)
    unit = {"height": "mm", "zero": "deg"}.get(s.get("shifts"), "")
    cols = ["order", "file"] + (["value"] if has_val else []) \
        + ["cluster", "size", "typical", "distance", "silhouette", "map_x", "map_y"] \
        + ([f"{s['shifts']}_{unit}"] if shift is not None else [])
    with open(os.path.join(folder, RESULTS), "w", encoding="utf-8") as fh:
        fh.write(f"# Clusters of {p.n} patterns, cluster_patterns.py {time.strftime('%Y-%m-%d %H:%M')}\n"
                 f"# {cl.summary()}; {HOW[cl.how]}, {cl.method} linkage; smoothed over {cl.smooth} points; x {s['x_range'][0]:g} to "
                 f"{s['x_range'][1]:g}; background {s['background']}; shifts taken out: {s.get('shifts', 'none')}\n"
                 "# distance: to the most typical pattern of the cluster (typical = 1), (1 - r) / 2\n")
        fh.write(" ".join(cols) + "\n")
        for i in range(p.n):
            c = int(cl.labels[i])
            row = [str(i + 1), nm._word(p.labels[i])]
            if has_val:
                row.append("nan" if p.values[i] is None else f"{p.values[i]:.10g}")
            row += [str(c), str(cl.size[c]), str(int(cl.medoid[c] == i)), f"{cl.to_typical[i]:.4f}",
                    f"{cl.sil[i]:.3f}", f"{cl.xy[i, 0]:.4f}", f"{cl.xy[i, 1]:.4f}"]
            if shift is not None:
                row.append(f"{shift[i]:.4f}")
            fh.write(" ".join(row) + "\n")


def write_cut(folder, cl):
    """The files that depend on the cut: cluster_results.txt and cluster_run.json."""
    p = cl.prep
    write_results(folder, cl)
    meta = {"format": 1, "written": time.strftime("%Y-%m-%d %H:%M"), "how": cl.how, "method": cl.method,
            "smooth": cl.smooth, "cut": cl.cut, "suggested": cl.suggested, "scores": cl.scores, "map_share": cl.map_share,
            "settings": p.settings, "files": p.paths, "labels": p.labels, "keys": p.keys, "values": p.values}
    with open(os.path.join(folder, RUN_JSON), "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=1)


def write_run(folder, cl):
    """Write the run's files (see the module help) to folder; returns the folder."""
    from scipy.spatial.distance import squareform
    p = cl.prep
    os.makedirs(folder, exist_ok=True)
    write_cut(folder, cl)
    extra = {"shift": p.shift} if getattr(p, "shift", None) is not None else {}
    np.savez_compressed(os.path.join(folder, RUN_NPZ), D=squareform(cl.D, checks=False).astype(np.float32), Z=cl.Z,
                        xy=cl.xy, **extra)
    cl.folder = os.path.abspath(folder)
    return cl.folder


def read_run(folder):
    """A run written by write_run, as Clusters (its Prepared without the patterns' numbers)."""
    from scipy.spatial.distance import squareform
    with open(os.path.join(folder, RUN_JSON), encoding="utf-8") as fh:
        meta = json.load(fh)
    z = np.load(os.path.join(folder, RUN_NPZ))
    n = len(meta["keys"])
    prep = nm.Prepared(np.zeros(0), None, None, np.zeros((n, 0)), None, meta["keys"], meta["labels"], meta["files"],
                       meta.get("values") or [None] * n, meta["settings"])
    if "shift" in z:
        prep.shift = z["shift"]
    cl = Clusters.__new__(Clusters)
    cl.prep, cl.how, cl.method = prep, meta["how"], meta["method"]
    cl.D, cl.Z, cl.xy = squareform(z["D"].astype(float)), z["Z"], z["xy"]
    cl.map_share, cl.suggested = float(meta["map_share"]), float(meta["suggested"])
    cl.scores = {int(k): v for k, v in meta["scores"].items()}
    cl.smooth = int(meta.get("smooth", 1))
    cl._layout()
    cl.recut(meta["cut"])
    cl.folder = os.path.abspath(folder)
    return cl


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------
def main(argv=None):
    """The command line: read and align the patterns, cluster them, write the run and print the clusters."""
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(errors="replace")
        except (AttributeError, ValueError):
            pass
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("inputs", nargs="*", help="pattern files (.riet .xy .xye .raw), or one folder")
    ap.add_argument("--list", metavar="FILE", help="a file list (first word a file, then an optional value)")
    ap.add_argument("--cut", type=float, help="cut the tree at this distance (default: the best silhouette's)")
    ap.add_argument("--compare", choices=list(HOW), default="sqrt", help="how patterns are compared (default sqrt)")
    ap.add_argument("--linkage", choices=METHODS, default="average", help="how branches are joined (default average)")
    ap.add_argument("--shifts", choices=["none", "height", "zero"], default="height",
                    help="taken out first (default height)")
    ap.add_argument("--geometry", choices=["bb", "cap"], default="bb",
                    help="for a height: Bragg-Brentano (default) or capillary")
    ap.add_argument("--radius", type=float, default=217.5, help="goniometer radius, mm, for a height (default 217.5)")
    ap.add_argument("--x", nargs=2, type=float, metavar=("MIN", "MAX"), help="x range (default: all shared)")
    ap.add_argument("--background", choices=["asls", "topas", "none"], default="asls",
                    help="asls (default), topas (a .riet's refined background), none")
    ap.add_argument("--width", type=float, default=4.0, help="AsLS smoothness, degrees (default 4)")
    ap.add_argument("--p", type=float, default=0.01, help="AsLS asymmetry (default 0.01)")
    ap.add_argument("--wavelength", type=float, help="for plain patterns (only labels the axis)")
    ap.add_argument("--out", metavar="DIR", help="output folder (default clusters\\ beside the first file)")
    a = ap.parse_args(argv)
    values = None
    if a.list:
        listed = nm.read_list(a.list)
        paths, values = [f for f, _ in listed], [v for _, v in listed]
    elif len(a.inputs) == 1 and os.path.isdir(a.inputs[0]):
        paths = nm.folder_patterns(a.inputs[0])
    else:
        paths = list(a.inputs)
    missing = [f for f in paths if not os.path.isfile(f)]
    if missing:
        ap.error("not found: " + ", ".join(missing[:5]) + (" ..." if len(missing) > 5 else ""))
    if not paths:
        ap.error("give pattern files, a folder or --list")
    items = nm.load_patterns(paths, a.wavelength)
    if len(items) < 3:
        ap.error("clustering needs three or more patterns")
    if values is not None:
        by_file = {os.path.normcase(os.path.abspath(f)): v for f, v in zip(paths, values)}
        values = [by_file.get(key.rpartition("|")[0]) for key, _, _ in items]
    prep = align(nm.prepare(items, a.x, a.background, a.width, a.p, True, values), a.shifts, a.geometry, a.radius,
                 a.compare)
    for note in prep.settings["notes"]:
        print("note:", note)
    cl = run(prep, a.compare, a.linkage, a.cut)
    folder = write_run(a.out or default_folder(paths), cl)
    print(cl.summary() + ("" if a.cut is not None else "  (suggested cut)"))
    if cl.caution():
        print("caution:", cl.caution())
    if cl.finer_text() and a.cut is None:
        print("note:", cl.finer_text())
    for c in range(1, cl.k + 1):
        m = cl.members(c)
        far = f"; least typical {prep.labels[m[-1]]} ({cl.to_typical[m[-1]]:.3f})" if len(m) > 2 else ""
        print(f"  {c:3d}  {len(m):4d} patterns, typical {prep.labels[m[0]]}{far}")
    print(f"wrote {folder}")


if __name__ == "__main__":
    main()
