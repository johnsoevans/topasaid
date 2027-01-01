"""
peak_search.py -- numerical peak search, substituting for TOPAS-GUI's
View/Search Peaks -> Add Peaks, which is not scriptable.

Pipeline
--------
1. Optional Rachinger Ka2 strip (--rachinger), for the search pass only.
2. Light Savitzky-Golay smoothing; unsmoothed step-scan counts are Poisson-noisy
   and yield many single-point maxima.
3. Rolling local background: a low percentile over a moving window, so the
   significance test is relative to local background rather than an absolute
   level.
4. Peaks by prominence relative to local Poisson noise, sqrt(local background),
   with a minimum-width filter rejecting single-point spikes.
5. Area by background-subtracted trapezoid integration, over a window clamped so
   it cannot reach into a neighbouring peak.

Output columns: pos2th  height  localbkg  area  flank

    AREA (column 4) is the intensity to use in a TOPAS `load xo I { }` block,
    not HEIGHT (column 2). Height is 5-10x too large and the peak shape then
    refines to an implausibly narrow width to reproduce it.

    FLANK (column 5) is each candidate's net height divided by that of the
    strongest candidate within 0.5 deg. Savitzky-Golay smoothing of a steep,
    high-dynamic-range tail rings slightly, so a strong reflection can throw
    small spurious maxima down a flank. A flank ratio below about 0.02 beside a
    much stronger line is usually tail structure of that line. The column is
    reported, never applied: every automatic filter tried against it also
    removed real lines, including weak superlattice reflections.

Usage
-----
    python peak_search.py yobs.xy [options]        # see --help

A Bruker .raw is read by read_pattern.py (any number of ranges; --range picks one), or
converted through TOPAS when read_pattern.py cannot read it (convert_raw).

The peaks are printed and written to <pattern stem>_peaks.txt next to the pattern
(overwritten if it exists; -o names another file). Its '#' header gives the source
pattern (and the wavelength, with --wavelength); topasaid_plotter.py reads it as a
peak list (Peak search section, Read or find peaks).

Threshold
---------
Run at the default --sig-mult 5. A raised threshold drops real lines, including
lines above 10 sigma, and the later fitting stages do not reliably recover them.
Weak lines matter disproportionately: superlattice reflections of a genuine
supercell are weak by definition, so a threshold tuned to reject noise rejects
the reflections that prove the true cell. If indexing succeeds suspiciously
cleanly on a small cell, re-run with a lower --sig-mult and check the extra
lines with scripts/compare_cells.py.

The peak positions produced here are limited to the data step and are search
estimates only. Accurate positions come from the TOPAS peak fit that follows;
see the peak-fitting rules in references/29-indexing-workflow-conventions.md.
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
# scipy (find_peaks, savgol_filter) is imported in search() only: reading a pattern and its
# background need numpy alone, so the plotter opens a file without loading scipy (1-9 s on Windows)

# the sibling modules (read_pattern, topas_install) import from this folder
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

class PatternError(RuntimeError):
    """A pattern could not be read or converted (tc.exe missing, failed or timed out; no such
    range). An exception, not SystemExit, so the plotter can show the message; main() turns it
    into an exit message."""


# numpy >= 2.0 renamed trapz -> trapezoid; support both.
_trapz = getattr(np, "trapezoid", None) or np.trapz

# Cu Ka2 / Ka1, matching CuKa2_analyt's dominant satellite pair.
CU_KA2_KA1 = 1.544426 / 1.540596


def rolling_percentile_bkg(y, step_deg, window_deg, pct=10):
    """Local background as a moving low percentile.

    The same values as scipy.ndimage.percentile_filter(y, percentile=pct, size=size,
    mode="nearest") (the order statistic int(size * pct / 100) of each centred window, the ends
    padded with the end values). Once scipy is loaded (Find peaks, search-match) that filter;
    before then numpy (windows of a strided view, np.partition in blocks of rows), so reading a
    pattern does not load scipy: ~0.03 s for a 5000-point scan, 0.4 s for 60000 points.
    """
    size = max(3, int(round(window_deg / step_deg)))
    if size % 2 == 0:
        size += 1
    y = np.asarray(y)
    if y.size == 0:
        return y.copy()
    if "scipy.ndimage" in sys.modules:                 # scipy loaded already: its C filter, ~40x faster
        from scipy.ndimage import percentile_filter
        return percentile_filter(y, percentile=pct, size=size, mode="nearest")
    rank = size - 1 if pct >= 100 else int(float(size) * pct / 100.0)
    win = np.lib.stride_tricks.sliding_window_view(np.pad(y, size // 2, mode="edge"), size)
    out = np.empty_like(y)
    step = max(1, 4_000_000 // size)                   # rows per block: ~32 MB of float64 at a time
    for i in range(0, len(y), step):
        out[i:i + step] = np.partition(win[i:i + step], rank, axis=1)[:, rank]
    return out


def integration_half_widths(positions, default_half, step_deg):
    """Per-peak integration half-width, clamped to avoid neighbouring peaks.

    Where two peaks sit closer together than twice a fixed window, the integral
    of the weaker one bleeds into its stronger neighbour and returns an area
    several times too large. Each window is therefore limited to half the
    distance to the nearest detected neighbour, with a floor of three data steps
    so very close pairs still get an approximate area.
    """
    pos = np.asarray(positions, dtype=float)
    n = len(pos)
    half = np.full(n, float(default_half))
    if n > 1:
        gaps = np.diff(pos)
        neighbour = np.empty(n)
        neighbour[0], neighbour[-1] = gaps[0], gaps[-1]
        if n > 2:
            neighbour[1:-1] = np.minimum(gaps[:-1], gaps[1:])
        half = np.minimum(half, 0.5 * neighbour)
    return np.maximum(half, 3.0 * step_deg)


def trapezoid_area(x, ysm, bkg, center, half_width):
    """The area above the background within half_width of center (negative points count as 0)."""
    mask = (x >= center - half_width) & (x <= center + half_width)
    if mask.sum() < 2:
        return 0.0
    net = np.clip(ysm[mask] - bkg[mask], 0.0, None)
    return float(_trapz(net, x[mask]))


def predicted_doublet_split(two_theta_deg, lam_ratio):
    """Ka1->Ka2 separation in degrees 2theta, from Bragg's law.

    Differentiating lambda = 2 d sin(theta) at fixed d:
        delta(2theta) = 2 * (delta_lambda / lambda) * tan(theta)
    """
    th = np.radians(two_theta_deg / 2.0)
    return np.degrees(2.0 * (lam_ratio - 1.0) * np.tan(th))


def rachinger_strip(x, y, lam_ratio=CU_KA2_KA1, i_ratio=0.5, n_iter=6,
                    bkg_window=2.0, bkg_percentile=10, min_split_steps=1.5):
    """Remove the Ka2 component, returning (stripped_y, first_stripped_2theta).

    Solved as a FIXED-POINT ITERATION, not as the textbook low-to-high recursive
    sweep:

        s_{n+1}(x) = net(x) - r * s_n(x - d(x))

    Two reasons. First, a single subtraction pass is not enough: writing the
    observed net as a1(x) + r*a1(x-d), one pass leaves -r^2*a1(x-2d), a NEGATIVE
    ghost of amplitude 0.25 at +2d from every strong peak -- large enough to
    swallow a genuine weak reflection. The iteration converges geometrically at
    ratio r, so six passes leave under 1%. Second, the in-place sweep propagates
    each point's error into every later point and rings; each pass here is an
    independent vectorised interpolation over the whole array, so nothing
    accumulates, and clipping at zero between passes stops negative excursions
    spreading.

    Operates on the BACKGROUND-SUBTRACTED signal. The background is not doubled
    by the Ka2 line, so stripping raw counts would scale a sloping background by
    (1-r) and tilt it.

    Below the angle where the predicted split falls under `min_split_steps` data
    steps the strip is meaningless and only adds noise, so it is not applied
    there; the crossover angle is returned so the caller can report it.
    """
    step = float(np.median(np.diff(x)))
    bkg = rolling_percentile_bkg(y.astype(float), step, bkg_window, pct=bkg_percentile)
    net = y.astype(float) - bkg

    d = predicted_doublet_split(x, lam_ratio)
    active = d >= min_split_steps * step
    first = float(x[active][0]) if active.any() else float("inf")

    # Interpolation is done on the unsmoothed net: the iteration amplifies noise
    # by only ~15% here, and smoothing first would blunt exactly the weak
    # shoulders the strip is meant to expose.
    s = net.copy()
    for _ in range(n_iter):
        shifted = np.interp(x - d, x, s, left=0.0)
        s = np.clip(net - i_ratio * shifted * active, 0.0, None)
    return s + bkg, first


def merge_doublets(cands, lam_ratio, step_deg, lo_frac=0.5, hi_frac=1.8):
    """Merge each Ka2 companion into its Ka1 parent.

    A companion qualifies when it lies at roughly the predicted splitting for its
    angle and is the weaker of the pair. The predicted splitting is used rather
    than a fixed or linearly-growing window: the true separation varies as
    tan(theta), from ~0.05 deg at 20 deg 2theta to ~0.28 deg at 90 deg for Cu, so
    a single window wide enough at high angle over-merges genuinely distinct
    reflections at low angle.
    """
    merged = []
    i = 0
    while i < len(cands):
        pos, height, lb, area = cands[i]
        split = predicted_doublet_split(pos, lam_ratio)
        tol_lo = max(lo_frac * split, 2.0 * step_deg)
        tol_hi = max(hi_frac * split, 3.0 * step_deg)
        while i + 1 < len(cands):
            gap = cands[i + 1][0] - pos
            if tol_lo <= gap <= tol_hi and cands[i + 1][1] < height:
                area += cands[i + 1][3]
                i += 1
            else:
                break
        merged.append([pos, height, lb, area])
        i += 1
    return merged


def flank_ratios(cands, neighbourhood=0.5):
    """Net height of each candidate relative to the strongest candidate near it.

    Reported, never applied as a filter -- see the FLANK note in the module
    docstring for how to read it and why it is not automatic.
    """
    pos = np.array([c[0] for c in cands])
    net = np.array([c[1] - c[2] for c in cands])
    out = []
    for i, p in enumerate(pos):
        near = np.abs(pos - p) <= neighbourhood
        strongest = net[near].max()
        out.append(net[i] / strongest if strongest > 0 else 1.0)
    return out


def search(x, y, *, bkg_window=2.0, sig_mult=5.0, smooth_pts=9, min_width_pts=3,
           merge_doublet=False, lam_ratio=CU_KA2_KA1, area_half_width=0.25,
           bkg_percentile=10, rachinger=False, i_ratio=0.5):
    """Run the peak search. Returns (candidates, smooth_pts_used, strip_from).

    `strip_from` is the 2theta above which Rachinger stripping was applied, or
    None if it was not requested.
    """
    from scipy.signal import find_peaks, savgol_filter
    step = float(np.median(np.diff(x)))

    strip_from = None
    if rachinger:
        y, strip_from = rachinger_strip(
            x, y, lam_ratio=lam_ratio, i_ratio=i_ratio,
            bkg_window=bkg_window, bkg_percentile=bkg_percentile)
        # The Ka2 companion is gone, so the doublet merge has nothing left to
        # do and would only merge genuinely distinct reflections.
        merge_doublet = False

    if smooth_pts >= 5:
        smooth_pts += smooth_pts % 2 == 0  # savgol needs an odd window
        ysm = savgol_filter(y, smooth_pts, 3)
    else:
        ysm = y.astype(float, copy=True)

    bkg = rolling_percentile_bkg(ysm, step, bkg_window, pct=bkg_percentile)
    net = ysm - bkg
    noise = np.sqrt(np.maximum(bkg, 1.0))

    idx, _ = find_peaks(net, prominence=sig_mult * noise, width=min_width_pts)
    if len(idx) == 0:
        return [], smooth_pts, strip_from

    positions = x[idx]
    halves = integration_half_widths(positions, area_half_width, step)
    cands = [
        [float(x[i]), float(y[i]), float(bkg[i]), trapezoid_area(x, ysm, bkg, x[i], h)]
        for i, h in zip(idx, halves)
    ]
    cands.sort(key=lambda row: row[0])

    if merge_doublet:
        cands = merge_doublets(cands, lam_ratio, step)
    return cands, smooth_pts, strip_from


# Extra lines of a copper tube, wavelengths in A (as topas-search-match's scoring.py)
CU_KA1, CU_KA2 = 1.540598, 1.544426
TUBE_LINES = {"Cu Kb": 1.39222, "W La": 1.47642}
TUBE_MAX = 0.1          # an extra line's height is at most this fraction of its Ka peak's ...
TUBE_SPREAD = 2.5       # ... and at most this many times the fraction the strong peaks allow
TUBE_TOL = 0.04         # deg 2theta, and at least 1.5 steps: how far it may be from its expected place


def is_cu(lam):
    """Whether lam (A) is copper Ka: Ka1, Ka2 or their mean."""
    return bool(lam) and abs(lam / CU_KA1 - 1) < 0.003


def tube_lines(x, y, cands, smooth_pts=9, bkg_window=2.0, bkg_percentile=10):
    """The candidates of search() that are Cu Kb or W La lines of a stronger Cu Ka peak:
    {index in cands: (name in TUBE_LINES, 2theta of that Ka peak)}. For copper data.

    A tube gives every reflection the same extra lines, at the same fraction of its Ka peak. So a peak is
    one only if it is (1) where Bragg's law puts the line of a stronger peak, (2) at most TUBE_MAX of
    that peak, and (3) no higher than the pattern allows: the data at the expected places of the strongest
    peaks' lines give the largest fraction possible, and a real peak that happens to lie at such a
    place is usually above it. An extra line under a stronger real peak is not found (the peak stays)."""
    from scipy.signal import savgol_filter
    if not cands:
        return {}
    step = float(np.median(np.diff(x)))
    if smooth_pts >= 5:
        y = savgol_filter(y, smooth_pts + (smooth_pts % 2 == 0), 3)
    bkg = rolling_percentile_bkg(y, step, bkg_window, pct=bkg_percentile)
    net, noise = y - bkg, np.sqrt(np.maximum(bkg, 1.0))
    pos = np.array([c[0] for c in cands])
    high = np.array([c[1] - c[2] for c in cands])
    tol = max(TUBE_TOL, 1.5 * step)

    def moved(p, lam, lam_to):
        """2theta of a peak at p (wavelength lam) for the wavelength lam_to."""
        return 2 * np.degrees(np.arcsin(np.minimum(np.sin(np.radians(p / 2)) * lam_to / lam, 1.0)))

    # the Ka peaks, strongest first, without the Ka2 half of a resolved doublet
    ka = [i for i in np.argsort(-high) if high[i] > 0 and not np.any(
        (np.abs(moved(pos, CU_KA1, CU_KA2) - pos[i]) <= tol) & (high[i] < 0.8 * high) & (pos < pos[i] - step))]
    hits = {}                                   # candidate: [(misfit, name, Ka peak)]
    for name, lam in TUBE_LINES.items():
        # the top of an unresolved doublet lies between Ka1 and the weighted mean
        lo, hi = moved(pos, (2 * CU_KA1 + CU_KA2) / 3, lam) - tol, moved(pos, CU_KA1, lam) + tol
        ratio, used = TUBE_MAX, 0
        for i in ka:
            a, b = np.searchsorted(x, [lo[i], hi[i]])
            if a == 0 or b >= len(x) or used == 8:
                continue
            k = a + int(np.argmax(net[a:b]))
            if 3 * noise[k] > 0.02 * high[i]:   # too weak to say anything about the fraction
                break
            ratio, used = min(ratio, (max(net[k], 0.0) + 2 * noise[k]) / high[i]), used + 1
        for i in ka:
            for k in np.where((pos >= lo[i]) & (pos <= hi[i]) & (high < min(TUBE_MAX, TUBE_SPREAD * ratio) * high[i]))[0]:
                expected = ratio * high[i]
                hits.setdefault(int(k), []).append((abs(np.log(max(high[k], 1e-9) / expected)), name, int(i)))
    found = {k: min(h) for k, h in hits.items()}
    return {k: (name, float(pos[i])) for k, (_, name, i) in found.items() if i not in found}


PEAKS_SUFFIX = "_peaks.txt"
PEAKS_HEADER = "# peaks from peak_search.py"


def peaks_path(pattern_path):
    """<pattern stem>_peaks.txt beside the pattern."""
    import os
    return os.path.splitext(os.path.abspath(pattern_path))[0] + PEAKS_SUFFIX


def peaks_text(cands, *, source, step, smooth_used, sig_mult, strip_from=None, i_ratio=0.5,
               wavelength=None, removed=()):
    """The peak file: '#' header (source pattern, wavelength if known, search settings,
    column names), then one row per peak: pos2th height localbkg area flank.
    removed: (name, Ka peak's 2theta, candidate) of the tube_lines left out, a '# removed' line each."""
    import os
    lines = [PEAKS_HEADER, f"# source {os.path.abspath(source)}"]
    if wavelength:
        lines.append(f"# wavelength {wavelength:.6f}")
    lines.append(f"# {os.path.basename(source)}: step={step:.5f} deg, smooth={smooth_used}, "
                 f"sig_mult={sig_mult}, {len(cands)} candidate peaks")
    if strip_from is not None:
        lines.append(
            f"# Ka2-stripped (Rachinger, r={i_ratio}) above {strip_from:.3f} deg; below "
            f"that the predicted split is under 1.5 data steps and no strip was applied. "
            f"Positions only -- refit on the ORIGINAL data.")
    lines += [
        "# pos2th      height      localbkg    area         flank",
        "#   (use AREA as I in load xo I { }; flank < ~0.02 next to a much stronger",
        "#    line is probably tail structure of that line -- inspect, do not auto-drop)",
    ]
    lines += [f"# removed {name.replace(' ', '_')} {c[0]:.4f} {c[1]:.2f} {c[2]:.2f} {ka:.4f}" for name, ka, c in removed]
    if removed:
        lines.append("#   (each removed: line, pos2th, height, localbkg, pos2th of its Ka peak)")
    fl = flank_ratios(cands) if cands else []
    lines += [f"{p:10.4f}  {h:10.2f}  {b:10.2f}  {a:12.3f}  {r:8.4f}"
              for (p, h, b, a), r in zip(cands, fl)]
    return "\n".join(lines) + "\n"


PROBE_MAX = 999     # ranges tried, one tc.exe run each, for a RAW version without a count


def is_bruker_raw(path):
    """A Bruker RAW file (any version): it starts with 'RAW'. ISIS neutron .raw files do not."""
    with open(path, "rb") as fh:
        return fh.read(3) == b"RAW"


def raw_range_count(path):
    """The number of ranges (scans) in a Bruker RAW file, from its header, or None for a version
    whose header has no count (v1, 'RAW ') or an unknown one. v2 'RAW2': uint16 at byte 4;
    v3 'RAW1.01': uint32 at 12; v4 'RAW4.00': uint32 at 40. v3 and v4 checked against TOPAS."""
    import struct
    with open(path, "rb") as fh:
        head = fh.read(48)
    for sig, fmt, off in ((b"RAW2", "<H", 4), (b"RAW1.01", "<I", 12), (b"RAW4.00", "<I", 40)):
        if head.startswith(sig) and len(head) >= off + struct.calcsize(fmt):
            n = struct.unpack_from(fmt, head, off)[0]
            return n if 0 < n < 100000 else None
    return None


def raw_range_xy(path, rng, n):
    """The cached text pattern of range rng (1-based) of n: <stem>_yobs.xy for a one-range file
    (as before), else <stem>_r01_yobs.xy ... (no dots: TOPAS cuts output names at the first)."""
    import os
    stem = os.path.splitext(os.path.abspath(path))[0]
    return stem + "_yobs.xy" if n == 1 else f"{stem}_r{rng:0{max(2, len(str(n)))}d}_yobs.xy"


def _tc_extract(path, pairs, timeout):
    """One zero-iteration tc.exe run writing Out_X_Yobs for each (range, xy) of path. TOPAS
    exits 0 even when a range does not exist, so the caller checks which files were written.
    Returns tc's output text."""
    import os
    import subprocess
    import tempfile
    import topas_install
    try:
        tc = topas_install.find_tc(
            f"{path} is a binary Bruker RAW file, which needs tc.exe to convert; "
            "or supply a text .xy/.xye instead.")
    except SystemExit as e:                     # find_tc's own way of saying so
        raise PatternError(str(e)) from None
    lines = ["iters 0"]
    for rng, xy in pairs:
        if os.path.exists(xy):
            os.remove(xy)
        # absolute: tc.exe runs in a temporary folder, where a relative path would point
        lines += [f'xdd "{os.path.abspath(path)}" range {rng}', "\tbkg 0", f'\tOut_X_Yobs("{xy}")']
    with tempfile.TemporaryDirectory(prefix="ps_conv_", ignore_cleanup_errors=True) as tmp:
        inp = os.path.join(tmp, "conv.inp")
        with open(inp, "w") as fh:
            fh.write("\n".join(lines) + "\n")
        try:
            r = subprocess.run([tc, inp[:-4]], capture_output=True, text=True,
                               env=topas_install.tc_env(tc), timeout=timeout)
        except subprocess.TimeoutExpired:
            raise PatternError(f"tc.exe timed out after {timeout} s converting {path}") from None
    return r.stdout + r.stderr


def convert_raw(path, timeout=None, only=None):
    """Convert a Bruker RAW file through TOPAS (xdd ... range #, Out_X_Yobs): the program that
    already reads every RAW version, so no reader is reimplemented here. Python reads only the
    range count (raw_range_count); every range is written in one tc.exe run, cached next to the
    file (raw_range_xy), so it happens once. A version without a count is probed one range at a
    time until TOPAS fails. A range TOPAS cannot read (an empty, aborted scan stops the whole run
    with 'x2 < x1') makes the one run fail; the ranges are then converted one run each and the
    unreadable ones skipped, with a message. only = a range number: convert just that one if it
    is not cached. Returns [(range, xy path)] of the ranges converted (only: just that one).
    `timeout` (seconds, None = no limit) bounds each tc.exe run."""
    import os
    n = raw_range_count(path)
    if n is None:                                           # no count in the header: probe
        got = []
        for rng in range(1, PROBE_MAX + 1):
            xy = raw_range_xy(path, rng, 2)                 # numbered until the count is known
            if not os.path.exists(xy):
                out = _tc_extract(path, [(rng, xy)], timeout)
                if not os.path.exists(xy):
                    if rng == 1:
                        raise PatternError("tc.exe could not convert " + path + ":\n" + out)
                    break
            got.append((rng, xy))
            if only and rng >= only:
                break
        if only and (not got or got[-1][0] != only):
            raise PatternError(f"{path} has {len(got)} range{'s' if len(got) != 1 else ''}; range {only} asked for")
        return got[-1:] if only else got
    if only and not 1 <= only <= n:
        raise PatternError(f"{path} has {n} range{'s' if n > 1 else ''}; range {only} asked for")
    want = [only] if only else range(1, n + 1)
    pairs = [(rng, raw_range_xy(path, rng, n)) for rng in want]
    todo = [(rng, xy) for rng, xy in pairs if not os.path.exists(xy)]
    if todo:
        out = _tc_extract_split(path, todo, timeout)
        bad = [rng for rng, xy in todo if not os.path.exists(xy)]
        if len(bad) == len(pairs):
            raise PatternError(f"tc.exe could not convert {path}:\n" + out)
        if len(bad) < len(todo):
            print(f"Converted {len(todo) - len(bad)} range{'s' if len(todo) - len(bad) != 1 else ''} of "
                  f"{os.path.basename(path)} via tc.exe"
                  + (f"; TOPAS could not read range{'s' if len(bad) > 1 else ''} {', '.join(map(str, bad))}"
                     " (skipped)" if bad else ""))
    return [(rng, xy) for rng, xy in pairs if os.path.exists(xy)]


def _tc_extract_split(path, todo, timeout):
    """_tc_extract for todo; when a range TOPAS cannot read stops the run, the batch is halved
    and each half run again, so the bad ranges are isolated in a few runs, not one per range."""
    import os
    out = _tc_extract(path, todo, timeout)
    if len(todo) > 1 and not all(os.path.exists(xy) for _, xy in todo):
        half = len(todo) // 2
        for part in (todo[:half], todo[half:]):
            part = [(rng, xy) for rng, xy in part if not os.path.exists(xy)]
            if part:
                out = _tc_extract_split(path, part, timeout)
    return out


def read_raw_python(path):
    """The ranges of a Bruker RAW file read by read_pattern.py (no TOPAS), or None when it
    cannot read the file; the callers then convert it through TOPAS (convert_raw)."""
    try:
        import read_pattern
        ranges = read_pattern.read_pattern(path)
    except Exception as e:                      # noqa: BLE001 - any failure: TOPAS reads it instead
        print(f"read_pattern could not read {os.path.basename(path)} ({e}); converting via tc.exe")
        return None
    for r in ranges:
        for w in r.warnings:
            print(f"{os.path.basename(path)}: {w}")
    return ranges


def range_name(path, rng, n):
    """The name a range of a multi-range file goes by (peaks file <name>_peaks.txt beside it):
    <stem>_r07, no dots (TOPAS cuts output names at the first). The file itself for one range."""
    import os
    if n == 1:
        return os.path.abspath(path)
    return f"{os.path.splitext(os.path.abspath(path))[0]}_r{rng:0{max(2, len(str(n)))}d}"


def _text_pattern(path):
    """A text pattern through read_pattern.read_text_columns: x, y [, esd] columns; header lines,
    '#' and TOPAS ' comments and commas are allowed. (x, y, esd or None)."""
    import read_pattern
    r = read_pattern.read_text_columns(path)[0]
    return r.x, r.y, r.esd


def load_pattern(path, timeout=None, rng=1):
    """Read a 2-column-or-more text pattern, or range rng (1-based) of a Bruker RAW file:
    read_pattern.py, else converted through TOPAS (convert_raw; `timeout` bounds tc.exe)."""
    if not is_bruker_raw(path):
        return _text_pattern(path)[:2]
    ranges = read_raw_python(path)
    if ranges is not None:
        for r in ranges:
            if r.number == rng:
                return r.x, r.y
        raise PatternError(f"{path}: no readable range {rng} (ranges {ranges[0].number}-{ranges[-1].number})")
    data = np.loadtxt(convert_raw(path, timeout, only=rng)[0][1])
    return data[:, 0], data[:, 1]


def load_ranges(path, timeout=None, with_esd=False):
    """Every range of a pattern file as (range, x, y, name): one for a text pattern (range 1,
    name the file itself), one per readable range of a Bruker RAW file (name: range_name, or
    the cached TOPAS conversion when read_pattern.py could not read the file).
    with_esd: (range, x, y, name, esd) instead, esd the text file's third column (.xye) or None."""
    def out_(rng, data, name):
        row = (rng, data[:, 0], data[:, 1], name)
        if with_esd:
            row += (data[:, 2] if data.ndim == 2 and data.shape[1] >= 3 else None,)
        return row

    if not is_bruker_raw(path):
        x, y, esd = _text_pattern(path)
        return [(1, x, y, path) + ((esd,) if with_esd else ())]
    ranges = read_raw_python(path)
    if ranges is not None:
        n = ranges[0].meta.get("range_count") or len(ranges)
        return [(r.number, r.x, r.y, range_name(path, r.number, n)) + ((None,) if with_esd else ())
                for r in ranges]
    return [out_(rng, np.loadtxt(xy, ndmin=2), xy) for rng, xy in convert_raw(path, timeout)]


def main(argv=None):
    """The command line: find the peaks, print the list and write it to <stem>_peaks.txt or --out."""
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("yobs_file")
    ap.add_argument("--bkg-window", type=float, default=2.0,
                    help="width (deg) of the rolling background window (default 2.0)")
    ap.add_argument("--sig-mult", type=float, default=5.0,
                    help="prominence threshold in units of sqrt(local background); LOWER finds "
                         "weak lines such as superlattice reflections (default 5.0)")
    ap.add_argument("--smooth-pts", type=int, default=9,
                    help="Savitzky-Golay window in points, <5 disables (default 9)")
    ap.add_argument("--min-width-pts", type=int, default=3,
                    help="reject maxima narrower than this many points (default 3)")
    ap.add_argument("--merge-doublet", action="store_true",
                    help="merge Ka2 companions into their Ka1 parent. Off by default: Rachinger\n"
                         "stripping (--rachinger) supersedes it for Ka1/Ka2 data, and monochromated\n"
                         "or single-wavelength data has no companion to merge. Use it only for\n"
                         "Ka1/Ka2 data left unstripped.")
    ap.add_argument("--lam-ratio", type=float, default=CU_KA2_KA1,
                    help=f"satellite/main wavelength ratio for the doublet merge "
                         f"(default {CU_KA2_KA1:.7f}, Cu Ka2/Ka1). Ignored unless "
                         f"--merge-doublet is given.")
    ap.add_argument("--area-half-width", type=float, default=0.25,
                    help="maximum half-width (deg) for area integration; automatically "
                         "reduced near neighbouring peaks (default 0.25)")
    ap.add_argument("--rachinger", action="store_true",
                    help="strip the Ka2 component before searching (Ka1/Ka2 data only). "
                         "Turns --merge-doublet off. Use the ORIGINAL data for every "
                         "later fitting stage -- this is a search aid, not a correction.")
    ap.add_argument("--i-ratio", type=float, default=0.5,
                    help="Ka2/Ka1 integrated intensity ratio for --rachinger (default 0.5). "
                         "Real tubes run 0.49-0.52; too high leaves a negative dip on the "
                         "high-2theta flank that the search may read as structure.")
    ap.add_argument("--bkg-percentile", type=float, default=10,
                    help="percentile taken as background within the window (default 10)")
    ap.add_argument("--wavelength", type=float,
                    help="the pattern's wavelength (A), recorded in the file's header so the plotter "
                         "can place the peaks on a pattern measured at another wavelength")
    ap.add_argument("-o", "--out",
                    help=f"peak file to write (default <pattern stem>{PEAKS_SUFFIX} next to the "
                         f"pattern, overwritten if it exists)")
    ap.add_argument("--range", type=int, default=1, dest="rng",
                    help="for a Bruker RAW file with several ranges (scans): the range to search, "
                         "1-based (default 1); its peaks go to <stem>_rNN_peaks.txt")
    args = ap.parse_args(argv)

    try:
        x, y = load_pattern(args.yobs_file, rng=args.rng)
    except PatternError as e:
        raise SystemExit(str(e)) from None
    n = raw_range_count(args.yobs_file) if is_bruker_raw(args.yobs_file) else 1
    if n != 1:                                   # peaks go to <stem>_rNN_peaks.txt
        args.yobs_file = range_name(args.yobs_file, args.rng, n or 2)
    cands, smooth_used, strip_from = search(
        x, y,
        bkg_window=args.bkg_window, sig_mult=args.sig_mult, smooth_pts=args.smooth_pts,
        min_width_pts=args.min_width_pts, merge_doublet=args.merge_doublet,
        lam_ratio=args.lam_ratio, area_half_width=args.area_half_width,
        bkg_percentile=args.bkg_percentile, rachinger=args.rachinger,
        i_ratio=args.i_ratio,
    )

    step = float(np.median(np.diff(x)))
    text = peaks_text(cands, source=args.yobs_file, step=step, smooth_used=smooth_used,
                      sig_mult=args.sig_mult, strip_from=strip_from, i_ratio=args.i_ratio,
                      wavelength=args.wavelength)
    out = args.out or peaks_path(args.yobs_file)
    with open(out, "w") as fh:
        fh.write(text)
    sys.stdout.write(text)
    print(f"Wrote {len(cands)} candidate peaks to {out}")


if __name__ == "__main__":
    sys.exit(main())
