"""What the plotter does to a powder pattern's numbers, without the app and without the figures (numpy;
scipy when a background is worked out). Used by the figures, the Manipulate panel, Write patterns as
shown, peak lists, and clustering and NMF.

- The shift: a zero offset or a sample height (shift_of), applied to a pattern in memory (apply_shift);
  the shift that best matches one pattern to another (align_shift).
- The background of plain data files: AsLS (asls_background) or rolling (set_bkg_estimate).
- The pattern as shown: subtract and scale (scaled), the x units (conv_x), written to a file (write_shown).

Patterns are read_riet.Pattern; settings (st) are the plotter's, topasaid_plotter_figure.DEFAULTS."""
import copy
import math
import time

import numpy as np

from read_riet import fnum

BKG_WIDTH, BKG_P = 4.0, 0.01                    # the AsLS background's defaults (settings bkg_width, bkg_p)


# --------------------------------------------------------------------------
# The shift
# --------------------------------------------------------------------------
def shift_of(x, kind, v, geom="bb", radius=217.5):
    """How far the points at x (2θ in degrees for a height) move for a shift of v.
    zero: v, everywhere. height, in mm on a goniometer of this radius: Bragg-Brentano 2 v cosθ / R (the
    flat sample above or below the focusing plane); capillary v cos2θ / R (the capillary off
    centre across the beam); both in radians, given in degrees."""
    x = np.asarray(x, dtype=float)
    if kind == "zero":
        return np.full_like(x, v)
    if geom == "cap":
        return np.degrees(v * np.cos(np.radians(x)) / radius)
    return np.degrees(2 * v * np.cos(np.radians(x) / 2) / radius)


def apply_shift(pat, kind="zero", v=0.0, geom="bb", radius=217.5):
    """Pattern pat with its x and its phases' reflections moved by the shift from where the file has
    them (not from where they are now); v = 0 puts them back. A height needs a 2θ axis."""
    if kind == "height" and pat.axis != "2theta":
        v = 0.0
    want = (kind, float(v)) + ((geom, float(radius)) if kind == "height" else ()) if v else None
    if getattr(pat, "_shift", None) == want:
        return
    raw = pat.__dict__.setdefault("_raw", {"x": pat.x, "ph": [(p.xo, p.d) for p in pat.phases]})
    move = (lambda x: x + shift_of(x, kind, v, geom, radius)) if v else (lambda x: x)
    pat.x = move(raw["x"])
    for p, (xo, d) in zip(pat.phases, raw["ph"]):
        p.xo, p.d = move(xo), d
        if v and pat.axis in ("2theta", "tof"):      # their d follows, for the d and Q axes
            with np.errstate(divide="ignore", invalid="ignore"):
                f = pat.x_to_d(p.xo) / pat.x_to_d(xo)
            p.d = np.where(np.isfinite(f), d * f, d)
    pat._shift = want


def _net_sqrt(pat):
    """√ of the counts above the background: weak peaks count too, one strong peak does not decide."""
    return np.sqrt(np.clip(np.nan_to_num(pat.yobs - pat.bkg), 0, None))


def align_shift(ref, pat, kind, vmax, geom="bb", radius=217.5):
    """The shift v (|v| <= vmax) of pat, from where its file has it, that best matches it to ref as
    shown: the highest correlation of the two whole patterns (√ net counts). Returns (v,
    correlation, whether v is at the end of the range), or None when they do not overlap."""
    x0 = pat._raw["x"] if hasattr(pat, "_raw") else pat.x
    reach = float(np.max(np.abs(shift_of(x0, kind, vmax, geom, radius))))
    lo, hi = max(ref.x[0], x0[0] + reach), min(ref.x[-1], x0[-1] - reach)
    step = float(np.median(np.diff(ref.x)))
    if not step > 0 or hi - lo < 20 * step:
        return None
    grid = np.linspace(lo, hi, int(min((hi - lo) / step, 20000)) + 1)
    unit = lambda y: (y - y.mean()) / (np.linalg.norm(y - y.mean()) or 1.0)          # noqa: E731
    r, y = unit(np.interp(grid, ref.x, _net_sqrt(ref))), _net_sqrt(pat)
    per_v = shift_of(x0, kind, 1.0, geom, radius)
    n = int(min(max(2 * reach / (step / 2), 20), 1200)) // 2 * 2 + 1               # half a data step apart
    vs = np.linspace(-vmax, vmax, n)
    c = np.array([float(r @ unit(np.interp(grid, x0 + v * per_v, y))) for v in vs])
    k = int(np.argmax(c))
    v = vs[k]
    if 0 < k < n - 1:                                 # the top of the parabola through the best three
        a = c[k - 1] - 2 * c[k] + c[k + 1]
        v += (vs[1] - vs[0]) * 0.5 * (c[k - 1] - c[k + 1]) / a if a < 0 else 0.0
    return float(v), float(c[k]), k in (0, n - 1)


def height_of_offset(disp, radius):
    """The Bragg-Brentano height (mm) that moves the data by disp·cosθ degrees."""
    return math.radians(disp) * radius / 2


# --------------------------------------------------------------------------
# The background of plain patterns
# --------------------------------------------------------------------------
def asls_background(x, y, width_deg, p=0.01, niter=10):
    """Asymmetric least squares background (Eilers & Boelens 2005; as in nmf_powder.py): a smooth
    curve z minimising sum w (y - z)^2 + lam sum (second difference of z)^2, re-weighted niter times
    with w = p above the curve and 1 - p below, so it settles under the peaks. lam comes from
    width_deg, the shortest period the curve can follow (half-power of the smoother):
    lam = (width / step / 2pi)^4, so one setting behaves the same at any step size
    (nmf_powder's lam = 1e6 is a period of ~200 points)."""
    from scipy.linalg import LinAlgError, solveh_banded
    y = np.asarray(y, dtype=float)
    n = len(y)
    if n < 5:
        return y.copy()
    step = float(np.median(np.abs(np.diff(x)))) or 1.0
    lam = (max(width_deg / step, 3.0) / (2 * np.pi)) ** 4
    # lam x (second differences)^T (second differences): five diagonals, the upper three as
    # solveh_banded takes them (about 9 times quicker than a general sparse solver)
    P = np.zeros((3, n))
    P[2] = 6.0
    P[2, [0, -1]], P[2, [1, -2]] = 1.0, 5.0
    P[1, 1:] = -4.0
    P[1, [1, -1]] = -2.0
    P[0, 2:] = 1.0
    P *= lam
    yy = np.nan_to_num(y)
    w = np.ones(n)
    z, above = yy, None
    for _ in range(niter):
        A = P.copy()
        A[2] += w
        try:
            z = solveh_banded(A, w * yy, overwrite_ab=True, check_finite=False)
        except LinAlgError:                 # a curve so stiff that rounding spoils the matrix
            from scipy import sparse
            from scipy.sparse.linalg import spsolve
            D = sparse.diags([1.0, -2.0, 1.0], [0, -1, -2], shape=(n, n - 2), format="csc")
            z = spsolve((sparse.diags(w, 0, format="csc") + lam * (D @ D.T)).tocsc(), w * yy)
        was, above = above, yy > z
        if was is not None and np.array_equal(was, above):
            break                           # the same weights again: every later round gives this z
        w = np.where(above, p, 1.0 - p)
    return z


def bkg_numbers(st):
    """(smoothness, p) of the AsLS background in settings st; a blank or invalid one is the default."""
    width, p = fnum(st.get("bkg_width")), fnum(st.get("bkg_p"))
    return BKG_WIDTH if width is None else width, BKG_P if p is None else p


def asls_of(pat, width, p):
    """The AsLS background of pat's whole Yobs, worked out once per smoothness and p (kept with it);
    zero for a pattern calculated without one (read_riet.NO_BKG_MARK)."""
    if getattr(pat, "no_bkg", False):
        return np.zeros_like(np.asarray(pat.yobs, dtype=float))
    cache = pat.__dict__.setdefault("_bkg_asls", {})
    key = (round(width, 4), round(p, 5))
    if key not in cache:
        cache[key] = asls_background(pat.x, pat.yobs, width, p)
    return cache[key]


def set_bkg_estimate(pat, st):
    """A plain pattern's background (pat.bkg) as bkg_est asks: AsLS (cached per smoothness and p)
    or the rolling percentile it was read with. A fit keeps TOPAS's refined background."""
    if not getattr(pat, "has_obs", False) or getattr(pat, "has_calc", False) or pat.yobs is None:
        return
    if not hasattr(pat, "_bkg_roll"):
        pat._bkg_roll = pat.bkg
    if st.get("bkg_est", "asls") != "asls":
        pat.bkg = pat._bkg_roll
        return
    width, p = bkg_numbers(st)
    pat.bkg = asls_of(pat, width, min(max(p, 1e-4), 0.5))


# --------------------------------------------------------------------------
# The pattern as shown
# --------------------------------------------------------------------------
def conv_x(pat, x, unit):
    """Native x of pat -> the x units shown (native, d or Q)."""
    if unit == "d":
        return pat.x_to_d(x)
    if unit == "Q":
        return 2 * np.pi / pat.x_to_d(x)
    return np.asarray(x, dtype=float)


def scaled(pat, sub=0.0, fac=1.0):
    """Pattern pat as Manipulate shows it, y = fac x (y - sub): a copy (Yobs, Ycalc, background and
    the phases' curves; weights to match), or pat itself when there is nothing to do."""
    if not sub and fac == 1:
        return pat
    q = copy.copy(pat)
    for k in ("yobs", "ycalc", "bkg"):
        y = getattr(pat, k, None)
        if y is not None:
            setattr(q, k, (y - sub) * fac)
    q.w = pat.w / fac ** 2
    q.phases = []
    for p in pat.phases:
        r = copy.copy(p)
        r.y = p.y * fac
        q.phases.append(r)
    return q


def bkg_text(pat, st):
    """How pat's background was made, for file headers."""
    if getattr(pat, "has_calc", False):
        return "TOPAS refined background (Ycalc - phases)"
    if getattr(pat, "no_bkg", False):
        return "none (a calculated pattern)"
    if st.get("bkg_est", "asls") == "asls":
        width, p = bkg_numbers(st)
        return f"AsLS, smoothness {width:g} deg, p {p:g}"
    return "rolling 10th percentile, 2 deg window"


def write_shown(path, pat, st, factor=1.0, unit="native", note="", sub=0.0, shift=""):
    """Write pat as shown to path (.xye: x y esd; header lines start with ', a TOPAS comment):
    Yobs minus the background when bkg_mode is subtract, times factor (normalisation x row scale);
    esd from the weighting (1/sqrt(w)) times the same factor. x native, or d / Q (unit). sub: counts
    taken off first (Manipulate; nothing more when the background is subtracted); shift: the
    shift x has already, in words, for the header."""
    set_bkg_estimate(pat, st)
    y = np.asarray(pat.yobs, dtype=float)
    w = np.asarray(pat.w, dtype=float)
    esd = np.where(w > 0, 1.0 / np.sqrt(np.where(w > 0, w, 1.0)), np.sqrt(np.maximum(y, 1.0)))
    lines = [f"' Written by topasaid_plotter.py, Write patterns as shown, {time.strftime('%Y-%m-%d %H:%M')}",
             f"' source: {pat.file or ''}" + (f" ({pat.name})" if pat.name and pat.file and pat.name not in str(pat.file) else "")]
    if st.get("bkg_mode") == "subtract":
        y = y - pat.bkg
        lines.append(f"' background subtracted: {bkg_text(pat, st)}")
    else:
        lines.append("' background not subtracted")
        if sub:
            y = y - sub
            lines.append(f"' {sub:g} counts subtracted")
    if shift:
        lines.append(f"' x shifted: {shift}")
    if factor != 1.0:
        lines.append(f"' intensities and esds multiplied by {factor:.6g}" + (f" ({note})" if note else ""))
    x = conv_x(pat, pat.x, unit) if unit != "native" else np.asarray(pat.x, dtype=float)
    o = np.argsort(x)
    xname = {"d": "d (A)", "Q": "Q (1/A)"}.get(unit) or {"2theta": "2theta (deg)", "tof": "TOF (us)"}.get(pat.axis, "x")
    lines.append(f"' columns: {xname}  intensity  esd")
    data = np.column_stack([x[o], (y * factor)[o], (esd * factor)[o]])
    data = data[np.isfinite(data).all(axis=1)]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
        np.savetxt(fh, data, fmt="%.6f %.6g %.6g")
    return len(data)
