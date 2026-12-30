"""PXRD library entries -> calculated powder patterns (.xy files), for the plotter's Entries to Powder.

Only the library's stored d-spacings and intensities (I_no_scale_pks) are used: no CIF, no TOPAS run.

- Radiation, monochromator angle and slits: an instrument of instrument_descriptions.toml.
- Peak shape: TCHZ and simple axial values of topas-search-match's instrument.toml (its general shape).
- Sample: a Lorentzian size (nm; TOPAS CS_L) and a Gaussian strain (TOPAS Strain_G: FWHM = c tan(theta), deg).
- Range: the x points given, cut to the 2theta range over which the entry's lines are known, or to the x min
  and x max asked for (the points then go on at the same step where they end too soon).

Every peak is TOPAS's: the TCHZ pseudo-Voigt of each emission line convoluted with the size and strain
(exactly: a sum of two Voigts) and with circles_conv of Simple_Axial_Model (by quadrature). The emission
lines' own widths (lh) are left out, as TOPAS does for a pseudo-Voigt peak_type.
No background and no noise; the highest point is TOP counts.

A peak list is different (calculate_list): its heights are measured ones, so no LP, one peak per listed position
(no Ka2: a list from data may hold the Ka2 peaks already), its top at that position and height.
"""
import math
import os
import re
import sys

import numpy as np
from scipy.special import wofz

from plot_library import _open_db, compact_formula, compressed, is_tick_file, lp_factor
from plot_search_match import scorer_dir
from read_riet import NO_BKG_MARK

TOP = 10000.0                   # counts at the highest point
RS = 173.0                      # mm: the Rs TOPAS uses in Simple_Axial_Model when the .inp gives no Radius (measured,
                                # V9), as in topas-search-match's files; not the instrument's real radius
MIN_REL = 1e-5                  # lines weaker than this fraction of the strongest are left out
REACH = 60.0                    # a peak is calculated this many FWHM either side (0.5% of a Lorentzian is beyond)
FOLDER = "entries_to_powder"
RAD = 180 / math.pi
G_SIGMA = 1 / (2 * math.sqrt(2 * math.log(2)))      # Gaussian FWHM -> sigma


def load_instrument(name=None, slits=None, wavelength=None):
    """topas-search-match's instrument (smcommon.load_instrument: radiation, LP, slits, peak shape,
    simulation range)."""
    d = scorer_dir()
    if d is None:
        raise ValueError("topas-search-match, which holds the peak shape, is not installed beside this skill")
    if d not in sys.path:
        sys.path.insert(0, d)
    import smcommon as sm
    try:
        inst = sm.load_instrument(name or None, slits or None, wavelength)
    except SystemExit as e:                             # its message (no TOPAS_DIR, no wavelength ...)
        raise ValueError(str(e)) from e
    if "neutron" in inst["name"].lower():
        raise ValueError("the library's intensities are for X-rays: pick an X-ray instrument")
    return inst


def known_range(lib_dir, phase, inst):
    """(largest d, smallest d) between which the entry's lines are known: the library's own limits (a
    compressed library: its dmin; a full one: its simulated 2theta range, which can end lower for
    organic entries), or for a stick file its first and last line."""
    if is_tick_file(phase.spec):
        return float(np.max(phase.d)), float(np.min(phase.d))
    lam = phase.lam or inst["wavelength"]
    d_at = lambda tth: lam / (2 * math.sin(math.radians(tth) / 2))                 # noqa: E731
    c = compressed(lib_dir)
    if c is not None:
        return d_at(inst["sim_min"]), float(c.meta.get("dmin") or np.min(phase.d))
    top = inst["sim_max"]
    con = _open_db(lib_dir)
    try:
        if "lines_tth_max" in {r[1] for r in con.execute("PRAGMA table_info(entries)")}:
            r = con.execute("SELECT lines_tth_max FROM entries WHERE entry_id = ?", (phase.id,)).fetchone()
            top = min(top, (r and r[0]) or top)
    finally:
        con.close()
    return d_at(inst["sim_min"]), d_at(top)


def _voigt(x, fwhm_g, fwhm_l):
    """Voigt of unit area with these Gaussian and Lorentzian FWHMs."""
    if fwhm_g < 1e-3 * fwhm_l:
        return (fwhm_l / (2 * math.pi)) / (x * x + fwhm_l * fwhm_l / 4)
    s = fwhm_g * G_SIGMA * math.sqrt(2)
    return wofz((x + 0.5j * fwhm_l) / s).real / (s * math.sqrt(math.pi))


def peak_widths(tth, tchz, lam, size, strain):
    """Widths (deg 2theta) at tth of topas.inc's TCHZ_Peak_Type, CS_L and Strain_G: (pseudo-Voigt FWHM,
    its Lorentzian fraction, size FWHM (Lorentzian), strain FWHM (Gaussian))."""
    th = math.radians(tth / 2)
    tan, cos = math.tan(th), math.cos(th)
    pl = tchz["x"] * tan + tchz["y"] / cos
    pg = math.sqrt(abs(tchz["u"] * tan ** 2 + tchz["v"] * tan + tchz["w"] + tchz["z"] / cos ** 2))
    p = (pg ** 5 + 2.69269 * pg ** 4 * pl + 2.42843 * pg ** 3 * pl ** 2 + 4.47163 * pg ** 2 * pl ** 3
         + 0.07842 * pg * pl ** 4 + pl ** 5) ** 0.2
    q = pl / p
    return (p, 1.36603 * q - 0.47719 * q ** 2 + 0.1116 * q ** 3,
            0.1 * RAD * lam / (cos * size), strain * tan)


def add_peak(x, y, tth, area, widths, axial):
    """Add one peak at tth to y (x ascending)."""
    p, eta, l, g = widths
    fwhm = p + l + g                                    # an upper estimate, for the reach
    em = -0.5 * RAD * (axial / RS) ** 2 / math.tan(math.radians(tth)) if abs(tth - 90) > 1e-6 else 0.0
    i, j = np.searchsorted(x, [tth - REACH * fwhm - abs(em), tth + REACH * fwhm + abs(em)])
    if i == j:
        return
    # circles_conv: weight sqrt(em/e) - 1 for e = 0 to em. With e = em u^2 it is 2(1 - u) du on 0..1, smooth
    n = int(min(max(3, math.ceil(6 * abs(em) / fwhm) + 2), 40)) if abs(em) > 0.01 * fwhm else 1
    if n == 1:
        nodes = [(em / 6, 1.0)]                         # its mean: negligibly wide
    else:
        t, w = np.polynomial.legendre.leggauss(n)
        u = (t + 1) / 2
        nodes = zip(em * u * u, w * (1 - u))
    xs, gg = x[i:j] - tth, math.hypot(p, g)
    for e, w in nodes:
        y[i:j] += area * w * (eta * _voigt(xs - e, g, p + l) + (1 - eta) * _voigt(xs - e, gg, l))


def calculate(phase, x, inst, size, strain):
    """The pattern of a LibPhase at the 2theta points x, highest point TOP. Areas: I_no_scale_pks x LP."""
    lam = inst["wavelength"]
    s = lam / (2 * phase.d)
    ok = s < 0.9999
    tth = np.degrees(2 * np.arcsin(s[ok]))
    lp = dict(form=inst["lp_form"], mono_deg=inst["mono_deg"], slits=inst["slits"])
    if is_tick_file(phase.spec):                        # a stick file says itself what its I needs
        lp = phase.lp
    area = phase.i0[ok] * lp_factor(tth, **lp)
    d = phase.d[ok]
    near = (tth > x[0] - 5) & (tth < x[-1] + 5)
    inside = (tth >= x[0]) & (tth <= x[-1])
    if not inside.any() or not area[inside].max() > 0:
        raise ValueError("no lines in the range")
    y = np.zeros_like(x)
    keep = near & (area > MIN_REL * area[inside].max())
    for di, a in zip(d[keep], area[keep]):
        for la, lo in inst["lam_lines"]:
            sl = lo / (2 * di)
            if sl < 1:
                t = math.degrees(2 * math.asin(sl))
                add_peak(x, y, t, a * la, peak_widths(t, inst["tchz"], lam, size, strain), inst["axial"])
    return y * (TOP / y.max())


def list_tth(phase, lam):
    """A peak list's 2theta positions at wavelength lam (NaN: out of reach). x_in is in d, or in 2theta at the
    list's own wavelength (none given: lam)."""
    if not phase.is_d and (not phase.lam or abs(phase.lam / lam - 1) < 1e-4):
        return np.array(phase.x_in, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = phase.x_in if phase.is_d else phase.lam / (2 * np.sin(np.radians(phase.x_in) / 2))
        s = lam / (2 * d)
        return np.where((s > 0) & (s < 0.9999), np.degrees(2 * np.arcsin(np.clip(s, 0, 1))), np.nan)


def calculate_list(tth, height, x, inst, size, strain):
    """The pattern of a peak list at the 2theta points x, highest point TOP: one peak for each tth, its top there
    and its height as given (before overlap)."""
    inside = (tth >= x[0]) & (tth <= x[-1])
    if not inside.any() or not height[inside].max() > 0:
        raise ValueError("no peaks in the range")
    y = np.zeros_like(x)
    keep = (tth > max(x[0] - 5, 0)) & (tth < min(x[-1] + 5, 180)) & (height > MIN_REL * height[inside].max())
    for t, h in zip(tth[keep], height[keep]):
        w = peak_widths(t, inst["tchz"], inst["wavelength"], size, strain)
        fwhm = w[0] + w[2] + w[3]
        near = t + fwhm * np.linspace(-2, 2, 801)       # the axial divergence moves the top by less than a FWHM
        one = np.zeros_like(near)
        add_peak(near, one, t, 1.0, w, inst["axial"])
        k = int(one.argmax())
        add_peak(x, y, 2 * t - near[k], h / one[k], w, inst["axial"])
    if not y.max() > 0:
        raise ValueError("no peaks in the range")
    return y * (TOP / y.max())


def file_name(phase, size, strain):
    """<formula>_<entry>_L<size>_G<strain>.xy; no other dots, as TOPAS cuts names at the first one."""
    num = lambda v: f"{v:.6f}".rstrip("0").rstrip(".").replace(".", "p")            # noqa: E731
    formula = "" if phase.peaks else (phase.display.split() or [compact_formula(phase.formula)])[0]    # the label's: ZnO, not OZn
    stem = "_".join(t for t in (formula, phase.id) if t)
    return re.sub(r"[^A-Za-z0-9_-]+", "_", stem)[:90] + f"_L{num(size)}_G{num(strain)}.xy"


def reach_to(x, lo, hi):
    """x (ascending) carried on at its end steps to lo and hi (None: that end as it is)."""
    if len(x) < 2:
        return x
    parts = [x]
    if lo is not None and lo < x[0]:
        dx = float(np.median(np.diff(x[:20])))
        parts.insert(0, x[0] - dx * np.arange(int((x[0] - lo) / dx + 1e-6), 0, -1))
    if hi is not None and hi > x[-1]:
        dx = float(np.median(np.diff(x[-20:])))
        parts.append(x[-1] + dx * np.arange(1, int((hi - x[-1]) / dx + 1e-6) + 1))
    return np.concatenate(parts)


def write_patterns(phases, x, lib_dir, folder, inst, size, strain, lam=None, xmin=None, xmax=None):
    """One .xy file in folder for each LibPhase, at the points of x (None: the instrument file's range
    and step) within the entry's known range, or from xmin to xmax (either
    may be None). lam: the wavelength of x, for the positions of a peak list (None: the instrument's).
    Returns ([path], [message for each entry left out])."""
    if x is None:
        n = int(round((inst["sim_max"] - inst["sim_min"]) / inst["sim_step"]))
        x = inst["sim_min"] + inst["sim_step"] * np.arange(n + 1)
    x = reach_to(np.unique(np.asarray(x, dtype=float)), xmin, xmax)
    x = x[(x > 0) & (x < 180)]
    os.makedirs(folder, exist_ok=True)
    paths, bad = [], []
    tth_of = lambda d: math.degrees(2 * math.asin(min(inst["wavelength"] / (2 * d), 1.0)))      # noqa: E731
    for ph in phases:
        try:
            if ph.peaks:
                tth = list_tth(ph, lam or inst["wavelength"])
                if not np.isfinite(tth).any():
                    raise ValueError("its peaks are outside the range")
                first, last = np.nanmin(tth), np.nanmax(tth)
            else:
                hi, lo = known_range(lib_dir, ph, inst)
                first, last = tth_of(hi), tth_of(lo)
            tail = 1.0 if ph.peaks or is_tick_file(ph.spec) else 1e-6      # a file: room for its first and last peak
            start = first - tail if xmin is None else xmin - 1e-6
            end = last + tail if xmax is None else xmax + 1e-6
            xs = x[(x >= start) & (x <= end)]
            if len(xs) < 10:
                raise ValueError("its lines are outside the range")
            y = calculate_list(tth, ph.i0, xs, inst, size, strain) if ph.peaks else calculate(ph, xs, inst, size, strain)
        except ValueError as e:
            bad.append(f"{ph.id}: {e}")
            continue
        path = os.path.join(folder, file_name(ph, size, strain))
        k, base = 2, path
        while ph.peaks and path in paths:                       # lists of the same name from two folders
            path, k = f"{base[:-3]}_{k}.xy", k + 1
        note = f"{NO_BKG_MARK}: {ph.label}; {inst['name']}; CS_L {size:g} nm, Strain_G {strain:g} (TopasAId Entries to Powder)"
        np.savetxt(path, np.column_stack([xs, y]), fmt=["%.6f", "%.4f"], header=note, comments="", encoding="utf-8")
        paths.append(path)
    return paths, bad
