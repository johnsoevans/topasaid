#!/usr/bin/env python
"""
significance.py -- is a weak phase really there? Statistics from the .riet files.

A fixed Rwp drop is not a test of presence: the drop grows with the square of a
phase's amount and depends on the fit, the phase and the pattern. Here the evidence
is measured against the pattern's own noise and misfit:

  * fit_stats: chi2 = sum w (Yobs - Ycalc)^2, and the variance per unit weight
    s2 = chi2 / (N - P) x (1 + rho) / (1 - rho), where rho is the lag-1
    autocorrelation of the weighted residuals. Powder residuals are serially
    correlated (peak-shape misfit), so neighbouring points are not independent
    evidence; the factor is the standard correction for that (Berar & Lelann).
  * z_between(with, without): sign(dchi2) sqrt(|dchi2| / s2_with): the
    significance, in sigma, of what one model explains beyond the other (same
    points and weights, so the same 2-theta range).
  * line_support: per resolved line group of a phase's curve, its amplitude in the
    residual of the model without it: lines that support it, lines expected to be
    clear that are absent (contradicted).
  * own lines: supported line groups where the other phases of the model give less than
    OVERLAP_FRACTION of the phase's line at its core: every phase needs one.
  * lod3: the wt% at which the phase would reach z = 3 on this pattern.
  * prefilter: a phase's matched-filter z on a model's residual from its library
    sticks (no TOPAS run), over a cell-scale grid: decides which candidates get a
    TOPAS trial, and drives the post-rank sweep of the whole library.

Thresholds come from the Thresholds table of references/search-match-conventions.md.
"""
from __future__ import annotations

import math

import numpy as np

import smcommon as sm

Z_ADD = sm.threshold("Z_ADD")
LINE_Z = sm.threshold("LINE_Z")
OVERLAP_FRACTION = sm.threshold("OVERLAP_FRACTION")
TRIAL_CELL_RANGE = sm.threshold("TRIAL_CELL_RANGE")
BOUND_MARGIN = 0.85          # z_bounds is trusted to this fraction (its binning; tested against z())
BINNED_MARGIN = 0.85         # and z_binned to this one (z was up to 1.09 times z_binned in the tests)


# --------------------------------------------------------------------------
# Residual statistics of one fit
# --------------------------------------------------------------------------
def fit_stats(fit, npar=None):
    """chi2, N, rho, inflation and corrected variance per unit weight (s2) of a
    read_riet.Pattern."""
    w, r = fit.w, fit.yobs - fit.ycalc
    n = len(w)
    p = int(npar if npar is not None else (fit.info.get("n_parameters") or 0))
    chi2 = float(np.sum(w * r * r))
    sr = np.sqrt(w) * r
    rho = float(np.sum(sr[1:] * sr[:-1]) / max(np.sum(sr * sr), 1e-30))
    rho = min(max(rho, 0.0), 0.99)
    infl = (1 + rho) / (1 - rho)
    s2 = chi2 / max(n - p, 1) * infl
    return dict(chi2=chi2, n=n, npar=p, rho=round(rho, 4), inflation=round(infl, 2), s2=s2)


def z_between(chi2_with, chi2_without, s2_with):
    """Significance (sigma) of the chi2 the 'with' model removes; negative if it is worse."""
    d = chi2_without - chi2_with
    return math.copysign(math.sqrt(abs(d) / s2_with), d) if s2_with > 0 else 0.0


# --------------------------------------------------------------------------
# One phase: line support and detection limit
# --------------------------------------------------------------------------
def _segments(f, frac=0.02):
    """Contiguous runs where curve f is above frac of its maximum: resolved line groups."""
    on = f > frac * f.max()
    idx = np.flatnonzero(np.diff(np.r_[0, on.astype(np.int8), 0]))
    return list(zip(idx[::2], idx[1::2]))


def line_support(x, w, resid_without, f, s2, other=None):
    """f is the phase's curve as refined (in the model with it); resid_without is
    Yobs - Ycalc of the model without it. Per line group k: amplitude
    a_k = sum w r f / sum w f^2 (1 if the residual holds the line as refined), its
    esd sigma_k = sqrt(s2 / sum w f^2), and the z it should show, 1 / sigma_k.
    Supporting: a_k / sigma_k >= LINE_Z. Contradicted: expected z >= 2 LINE_Z but
    a_k < 0.25 (a line that should be clear is essentially absent).
    other (the summed curves of the model's other phases): a supporting group is the
    phase's own when, over its core (f at half the group's maximum or more), the other
    phases stay below OVERLAP_FRACTION of the group's maximum."""
    out = dict(n_expected=0, supported=[], contradicted=[], own=[])
    if f is None or not np.any(f > 0):
        return out
    for i0, i1 in _segments(f):
        ww, ff, rr = w[i0:i1], f[i0:i1], resid_without[i0:i1]
        sff = float(np.sum(ww * ff * ff))
        if sff <= 0:
            continue
        ak = float(np.sum(ww * rr * ff)) / sff
        sk = math.sqrt(s2 / sff)
        pos = round(float(np.sum(x[i0:i1] * ff) / np.sum(ff)), 3)
        if 1 / sk >= LINE_Z:
            out["n_expected"] += 1
        if ak / sk >= LINE_Z:
            out["supported"].append(pos)
            if other is not None:
                fmax = float(ff.max())
                core = ff >= 0.5 * fmax
                if float(other[i0:i1][core].max()) < OVERLAP_FRACTION * fmax:
                    out["own"].append(pos)
        elif 1 / sk >= 2 * LINE_Z and ak < 0.25:
            out["contradicted"].append(pos)
    return out


def lines_ok(lines):
    """Line evidence for a phase: at least one supporting line, and contradicted lines no
    more than a quarter of the supporting ones beyond the first (none when only one line
    supports it). A few lines weaker than predicted (preferred orientation, wrong ADPs) do not
    veto a phase that many lines support."""
    s, c = len(lines["supported"]), len(lines["contradicted"])
    return s >= 1 and 4 * c <= s - 1


def lod3(w, f, s2, wt):
    """wt% at which a phase with curve f (refined at wt wt%) would reach z = 3 on
    this pattern: 3 sqrt(s2 / sum w f^2) x wt. None without a curve."""
    sff = float(np.sum(w * f * f)) if f is not None else 0.0
    if sff <= 0 or not wt or wt <= 0:
        return None
    return round(3 * math.sqrt(s2 / sff) * wt, 3)


def phase_evidence(fit_with, fit_without, stem, npar_with=None):
    """Everything about one phase from the model with it and the model without it (same
    range): z, line support, LOD3, the phase's wt% and its stats."""
    st = fit_stats(fit_with, npar_with)
    chi_wo = float(np.sum(fit_without.w * (fit_without.yobs - fit_without.ycalc) ** 2))
    z = z_between(st["chi2"], chi_wo, st["s2"])
    ph = next((p for p in fit_with.phases if p.name == stem), None)
    f = ph.y if ph is not None else None
    other = sum((p.y for p in fit_with.phases if p is not ph), np.zeros_like(fit_with.x))
    lines = line_support(fit_with.x, fit_with.w, fit_without.yobs - fit_without.ycalc, f, st["s2"], other)
    wt = ph.wt if ph is not None else None
    return dict(z=round(z, 2), lines=lines, lod3=lod3(fit_with.w, f, st["s2"], wt),
                single_line=len(lines["supported"]) == 1, rho=st["rho"], inflation=st["inflation"])


# --------------------------------------------------------------------------
# Prefilter: matched filter from library sticks, no TOPAS
# --------------------------------------------------------------------------
def model_shift(fit, lam, n_lines=12):
    """The model's peak-position shift (zero + specimen displacement, which the .riet's Xo
    leaves out) as c0 + c1 cos(theta): the maxima of each phase's curve near its strongest
    reflections against 2-theta from their refined d at the Ka1 wavelength."""
    x = fit.x
    step = float(np.median(np.diff(x)))
    obs, calc = [], []
    for ph in fit.phases:
        if not np.any(ph.y > 0):
            continue
        t_all = sm.d_to_tth(ph.d, lam)
        for k in np.argsort(-ph.I)[:n_lines]:
            t = t_all[k]
            if not np.isfinite(t) or t < x[0] + 0.5 or t > x[-1] - 0.5:
                continue
            win = np.flatnonzero(np.abs(x - t) < 0.3)
            if len(win) < 5:
                continue
            i = win[int(np.argmax(ph.y[win]))]
            if i in (win[0], win[-1]) or i <= 0 or i >= len(x) - 1:
                continue
            y0, y1, y2 = ph.y[i - 1], ph.y[i], ph.y[i + 1]
            den = y0 - 2 * y1 + y2
            obs.append(x[i] + (0.5 * (y0 - y2) / den * step if den < 0 else 0.0))
            calc.append(t)
    if len(obs) < 3:
        return 0.0, 0.0
    # one term: the template refines specimen displacement, and a zero error is nearly
    # collinear with it over a lab range; the median resists maxima pulled by overlaps
    obs, calc = np.array(obs), np.array(calc)
    c1 = float(np.median((obs - calc) / np.cos(np.radians(calc / 2))))
    return (0.0, c1) if abs(c1) < 1.0 else (0.0, 0.0)


def entry_peaks(conn, eids, inst):
    """{entry_id: (d, rel)}: every reflection with its relative intensity for inst (the
    pattern's instrument; library.rel_for)."""
    import library as L
    return L.rel_for(conn, eids, inst)


class Prefilter:
    """Matched-filter z of library entries on one model's residual."""

    def __init__(self, fit, inst, npar=None):
        self.x, self.w = fit.x, fit.w
        self.r = fit.yobs - fit.ycalc
        self.st = fit_stats(fit, npar)
        self.inst = inst
        self.lines = sorted(inst["lam_lines"], reverse=True)
        self.c0, self.c1 = model_shift(fit, inst["wavelength"])
        self.step = float(np.median(np.diff(self.x)))

    def curve(self, d, rel, scale, width_factor):
        """The lines (d, rel) as a pattern on x, not scaled to the data; scale: the cell's relative change;
        width_factor: times the instrument's peak width."""
        x = self.x
        f = np.zeros_like(x)
        d = d * (1 + scale)
        for la, lo in self.lines:
            t = sm.d_to_tth(d, lo)
            ok = np.isfinite(t)
            t = t[ok] + self.c0 + self.c1 * np.cos(np.radians(t[ok] / 2))
            ii = rel[ok] * la
            keep = (t > x[0] - 1) & (t < x[-1] + 1)
            t, ii = t[keep], ii[keep]
            if not len(t):
                continue
            fw = width_factor * (sm.tchz_fwhm(t, self.inst["tchz"]) + 0.03)
            nw = int(np.ceil(6 * fw.max() / self.step))
            k0 = np.searchsorted(x, t)
            idx = k0[:, None] + np.arange(-nw, nw + 1)[None, :]
            ok2 = (idx >= 0) & (idx < len(x))
            u = (x[np.clip(idx, 0, len(x) - 1)] - t[:, None]) / (fw[:, None] / 2)
            prof = ii[:, None] * (0.5 / (1 + u ** 2) + 0.5 * np.exp(-np.log(2) * u ** 2))
            np.add.at(f, idx[ok2], prof[ok2])
        return f

    def z(self, d, rel, start_scale=0.0, cell_range=TRIAL_CELL_RANGE, n_scale=21, widths=(1.0, 2.0)):
        """Best z over the cell-scale grid and peak widths, and the cell scale it was found at."""
        best = (-np.inf, start_scale)
        for s in start_scale + np.linspace(-cell_range, cell_range, n_scale):
            for wf in widths:
                f = self.curve(d, rel, s, wf)
                sff = float(np.sum(self.w * f * f))
                if sff <= 0:
                    continue
                z = float(np.sum(self.w * self.r * f)) / math.sqrt(sff * self.st["s2"])
                if z > best[0]:
                    best = (z, float(s))
        return (None, start_scale) if best[0] == -np.inf else (round(best[0], 2), round(best[1], 5))

    def z_bounds(self, lines, cell_range=TRIAL_CELL_RANGE, n_scale=21, widths=(1.0, 2.0), h=0.01, block=400):
        """At least the z that z() finds (to BOUND_MARGIN) for each of lines [(d, rel)], start scale 0, much
        faster. z = sum w r f / sqrt(s2 sum w f^2), f a sum of peaks a_i P_i: the numerator is
        sum a_i C(t_i), C the residual under one peak at t; and as no peak is negative, sum w f^2 >=
        sum a_i^2 S(t_i), S the sum w P^2 of one. Lines are added up in bins of h degrees."""
        x, wr = self.x, self.w * self.r
        t = np.arange(x[0] - 1, x[-1] + 1 + h, h)
        nb, C, S = len(t), [], []
        for wf in widths:
            fw = wf * (sm.tchz_fwhm(t, self.inst["tchz"]) + 0.03)
            nw = int(np.ceil(6 * fw.max() / self.step))
            idx = np.searchsorted(x, t)[:, None] + np.arange(-nw, nw + 1)[None, :]
            ok, idx = (idx >= 0) & (idx < len(x)), np.clip(idx, 0, len(x) - 1)
            u = (x[idx] - t[:, None]) / (fw[:, None] / 2)
            prof = np.where(ok, 0.5 / (1 + u ** 2) + 0.5 * np.exp(-np.log(2) * u ** 2), 0.0)
            C.append(np.sum(wr[idx] * prof, axis=1))
            S.append(np.sum(self.w[idx] * prof ** 2, axis=1))
        out = np.full(len(lines), -np.inf)
        for b in range(0, len(lines), block):
            part = lines[b:b + block]
            who = np.repeat(np.arange(len(part)), [len(d) for d, _ in part])
            d, rel = (np.concatenate([p[k] for p in part]) if part else np.zeros(0) for k in (0, 1))
            for s in np.linspace(-cell_range, cell_range, n_scale):
                A = np.zeros(len(part) * nb)
                for la, lo in self.lines:
                    tt = sm.d_to_tth(d * (1 + s), lo)
                    tt = tt + self.c0 + self.c1 * np.cos(np.radians(tt / 2))
                    with np.errstate(invalid="ignore"):
                        keep = np.isfinite(tt) & (tt > x[0] - 1) & (tt < x[-1] + 1)
                    j = np.minimum(np.rint((tt[keep] - t[0]) / h).astype(np.int64), nb - 1)
                    A += np.bincount(who[keep] * nb + j, weights=rel[keep] * la, minlength=len(A))
                A = A.reshape(len(part), nb)
                A2 = A * A
                for c, ss in zip(C, S):
                    num, den = A @ c, A2 @ ss
                    z = np.where(den > 0, num / np.sqrt(np.where(den > 0, den, 1.0) * self.st["s2"]), -np.inf)
                    out[b:b + block] = np.maximum(out[b:b + block], z)
        return out

    def z_binned(self, d, rel, cell_range=TRIAL_CELL_RANGE, n_scale=21, widths=(1.0, 2.0), h=0.01):
        """z() with start scale 0, its lines put in bins of h degrees: all the scales in one matrix product, several
        times as fast and within about 10% (BINNED_MARGIN)."""
        from scipy import sparse
        x = self.x
        if not hasattr(self, "_peaks"):         # one peak at each bin (rows) on the pattern's points, for each width
            t = np.arange(x[0] - 1, x[-1] + 1 + h, h)
            self._bins, self._peaks = t, []
            for wf in widths:
                fw = wf * (sm.tchz_fwhm(t, self.inst["tchz"]) + 0.03)
                nw = int(np.ceil(6 * fw.max() / self.step))
                idx = np.searchsorted(x, t)[:, None] + np.arange(-nw, nw + 1)[None, :]
                ok = (idx >= 0) & (idx < len(x))
                u = (x[np.clip(idx, 0, len(x) - 1)] - t[:, None]) / (fw[:, None] / 2)
                prof = 0.5 / (1 + u ** 2) + 0.5 * np.exp(-np.log(2) * u ** 2)
                rows = np.broadcast_to(np.arange(len(t))[:, None], idx.shape)
                self._peaks.append(sparse.csr_matrix((prof[ok], (rows[ok], idx[ok])), shape=(len(t), len(x))))
        t = self._bins
        S, J, V = [], [], []
        for i, s in enumerate(np.linspace(-cell_range, cell_range, n_scale)):
            for la, lo in self.lines:
                tt = sm.d_to_tth(d * (1 + s), lo)
                tt = tt + self.c0 + self.c1 * np.cos(np.radians(tt / 2))
                with np.errstate(invalid="ignore"):
                    keep = np.isfinite(tt) & (tt > x[0] - 1) & (tt < x[-1] + 1)
                J.append(np.minimum(np.rint((tt[keep] - t[0]) / h).astype(np.int64), len(t) - 1))
                V.append(rel[keep] * la)
                S.append(np.full(len(J[-1]), i))
        A = sparse.csr_matrix((np.concatenate(V), (np.concatenate(S), np.concatenate(J))), shape=(n_scale, len(t)))
        best = -np.inf
        for P in self._peaks:
            F = (A @ P).toarray()
            den = (F * F) @ self.w
            with np.errstate(invalid="ignore", divide="ignore"):
                z = np.where(den > 0, F @ (self.w * self.r) / np.sqrt(den * self.st["s2"]), -np.inf)
            best = max(best, float(z.max()))
        return best

    def best_entries(self, conn, entries, least, top, key, peaks=None):
        """The top entries of a large list, [(z, cell scale, entry_id)] best first: z of least or more, and only
        the best of each key(entry). The same as z_entries of them all, but the entries are taken in
        order of their z_bounds, until none left could get in, and those that z_binned rules out are passed over.
        peaks: {entry_id: (d, rel)} instead of conn's (a compressed library's)."""
        pk = entry_peaks(conn, [e["entry_id"] for e in entries], self.inst) if peaks is None else peaks
        entries = [e for e in entries if e["entry_id"] in pk]
        limit = self.z_bounds([pk[e["entry_id"]] for e in entries]) / BOUND_MARGIN
        best = {}
        for i in np.argsort(-limit, kind="stable"):
            got = sorted((v[0] for v in best.values()), reverse=True)
            need = got[top - 1] if len(got) >= top else least
            if limit[i] < need:
                break
            k = key(entries[i])
            if self.z_binned(*pk[entries[i]["entry_id"]]) / BINNED_MARGIN < max(need, best[k][0] if k in best else need):
                continue
            z, cs = self.z(*pk[entries[i]["entry_id"]])
            if z is not None and z >= least and (k not in best or z > best[k][0]):
                best[k] = (z, cs, entries[i]["entry_id"])
        return sorted(best.values(), reverse=True)[:top]

    def z_entries(self, conn, entries):
        """{entry_id: (z, cell scale)} for entries (dicts with entry_id; cell_scale used as start)."""
        pk = entry_peaks(conn, [e["entry_id"] for e in entries], self.inst)
        out = {}
        for e in entries:
            if e["entry_id"] not in pk:
                out[e["entry_id"]] = (None, 0.0)
                continue
            d, rel = pk[e["entry_id"]]
            out[e["entry_id"]] = self.z(d, rel, start_scale=float(e.get("cell_scale") or 0.0))
        return out
