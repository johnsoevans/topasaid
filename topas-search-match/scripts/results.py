#!/usr/bin/env python
"""
results.py -- read a verify.py run and apply the acceptance rules.

A run's .out names its .riet (Rietveld_Plot_Pattern); read_riet.py (topas-inp-writer) reads that
into x, Yobs, Ycalc, background and per-phase curves, reflections, wt%, scale
and cell. From these:
  * phase_results: wt%, scale, cell drift from the library cell, size, R_Bragg,
    parameters at a limit;
  * line_visible: the diagnostic-reflection check (strongest unoverlapped line
    above 3 sqrt(bkg) on background-subtracted data);
  * eliminations, confidence: the elimination and confidence rules;
  * residual_hump: a broad positive residual in the final fit.
The rules are in references/search-match-conventions.md; the numbers come from
its Thresholds table.
"""
from __future__ import annotations

import math
import re

import numpy as np

import smcommon as sm
from models import riet_of, str_blocks

Z_ADD = sm.threshold("Z_ADD")
HIGH_Z = sm.threshold("HIGH_Z")
WT_FLOOR = sm.threshold("WT_FLOOR")
CELL_DRIFT = sm.threshold("CELL_DRIFT")
SIZE_FLOOR_NM = sm.threshold("SIZE_FLOOR_NM")
OVERLAP_FRACTION = sm.threshold("OVERLAP_FRACTION")
HUMP_WIDTH = sm.threshold("HUMP_WIDTH")
HUMP_FRACTION = sm.threshold("HUMP_FRACTION")


def _num(s):
    """A TOPAS number without its error suffix, as a float, or None."""
    try:
        return float(s.split("`")[0])
    except (ValueError, AttributeError):
        return None


def read_fit(text):
    """The .riet named in a run's .inp/.out text, as a read_riet.Pattern (x, yobs, ycalc, bkg;
    phases with name, wt, scale, info, y on x, xo, I), or None if it is missing."""
    import read_riet                         # topas-inp-writer
    path = riet_of(text)
    if path is None or not path.exists():
        return None
    return read_riet.Pattern.from_riet(str(path))


def entry_of_stem(conn, stem):
    """The library entry (row) with this stem, or None. A stem starts with its entry id, the table's key;
    looking for the stem itself reads the whole table (1.6 s with 500 000 entries), so that is only for
    a stem that does not."""
    parts = stem.split("_")
    ids = ["_".join(parts[:i]) for i in range(1, len(parts) + 1)]
    row = conn.execute(f"SELECT * FROM entries WHERE entry_id IN ({','.join('?' * len(ids))}) AND stem = ?",
                       (*ids, stem)).fetchone()
    return row or conn.execute("SELECT * FROM entries WHERE stem = ?", (stem,)).fetchone()


def phase_results(out_text, conn, tmpl=None):
    """Per phase: wt%, scale, cell drift vs the library cell, size, strain, limits.
    tmpl (models.Template) names the size and strain parameters. A strain at its lower
    limit, or a size at its upper limit, means no broadening of that kind beyond the
    instrument's: normal, not listed in limits; strain_at_max is set when the strain
    reaches its upper bound (STRAIN_MAX)."""
    size_name = getattr(tmpl, "size_name", None)
    strain_name = getattr(tmpl, "strain_name", None)
    res = {}
    fit = read_fit(out_text)
    fitted = {ph.name: ph for ph in (fit.phases if fit else [])}
    for name, s, e in str_blocks(out_text):
        blk = out_text[s:e]
        row = entry_of_stem(conn, name)
        ph = fitted.get(name)
        info = ph.info if ph else {}
        cell = {k: info.get(k) for k in ("a", "b", "c")}           # the .riet's Rietveld_Plot_Str block
        for k in ("a", "b", "c") if "a" not in info else ():       # a template with plain Rietveld_Plot_Phase
            m = re.search(rf"^\s*{k}\s+(?:@\s*|!?[A-Za-z_]\w*\s+)?([-\d.eE+`_]+)", blk, re.M)
            cell[k] = _num(m.group(1)) if m else None
        drift = None
        if row:
            ds = [abs(cell[k] - row[k]) / row[k] for k in ("a", "b", "c") if cell[k] and row[k]]
            drift = max(ds) if ds else None
        size = None
        if size_name and row:
            m = re.search(rf"\b(?:prm|local)\s+!?{re.escape(size_name)}_{re.escape(row['entry_id'])}\s+([-\d.eE+`_]+)", blk)
            if m:
                size = _num(m.group(1))
        strain, strain_at_max = None, False
        own_strain = f"{strain_name}_{row['entry_id']}" if strain_name and row else None
        if own_strain:
            m = re.search(rf"\b(?:prm|local)\s+!?{re.escape(own_strain)}\s+([-\d.eE+`_]+)", blk)
            if m:
                strain = _num(m.group(1))
        # TOPAS tags a parameter that touched a bound at any point with _LIMIT_MIN_<min>, whichever
        # bound it was and even if it came back (seen 17 Dec 2026: a strain at 0.9995 of max 1
        # tagged LIMIT_MIN; a size ending at 2862 of 10..10000 tagged). Where the line gives
        # min / max, the final value decides: at a bound = within 5 % of the bound's value
        # (1 % of the range for a bound of 0), as SIZE_FLOOR_NM * 1.05 in eliminations.
        own_size = f"{size_name}_{row['entry_id']}" if size_name and row else None
        limits = []
        for m in re.finditer(r"^\s*(?:(?:prm|local)\s+!?(\w+)|(\w+))\s+@?\s*([-\d.eE+]+)`[^\s]*_LIMIT_(?:MIN|MAX)_"
                             r"\S*(.*)$", blk, re.M):
            pname, val = m.group(1) or m.group(2), float(m.group(3))
            lo = re.search(r"\bmin\s+([-\d.eE+]+)", m.group(4))
            hi = re.search(r"\bmax\s+([-\d.eE+]+)", m.group(4))
            lo, hi = (float(lo.group(1)) if lo else None), (float(hi.group(1)) if hi else None)
            span = (hi - lo) if lo is not None and hi is not None else None
            at_lo = span is not None and val <= lo + (0.05 * abs(lo) if lo else 0.01 * span)
            at_hi = span is not None and val >= hi - (0.05 * abs(hi) if hi else 0.01 * span)
            if span is not None and not (at_lo or at_hi):  # touched a bound, came back
                continue
            if pname == own_strain and at_lo:          # no broadening beyond the instrument's
                continue
            if pname == own_size and at_hi:            # no size broadening: crystallites large
                continue
            if pname == own_strain and at_hi:
                strain_at_max = True
            limits.append(pname)
        res[name] = dict(wt=ph.wt if ph else None, scale=ph.scale if ph else None, cell=cell, drift=drift,
                         size=size, strain=strain, strain_at_max=strain_at_max, limits=limits,
                         r_bragg=info.get("r_bragg"),
                         entry_id=row["entry_id"] if row else None)
    return res


def line_visible(text, stem):
    """Strongest unoverlapped line of `stem`, checked on background-subtracted
    data (the diagnostic-reflection check in references/27): visible if
    Yobs - bkg there exceeds 3 sqrt(bkg). `text` is the run's .out."""
    fit = read_fit(text)
    me = next((ph for ph in fit.phases if ph.name == stem), None) if fit else None
    if me is None:
        return dict(pos=None, visible=False, note="no .riet output")
    x, yobs, bkg, mine = fit.x, fit.yobs, fit.bkg, me.y
    other = sum((ph.y for ph in fit.phases if ph is not me), np.zeros_like(x))
    best = None
    for xo in me.xo[np.argsort(-me.I)]:
        if xo < x[0] or xo > x[-1]:
            continue
        k = int(np.argmin(np.abs(x - xo)))
        win = slice(max(k - 3, 0), k + 4)
        my = mine[win].max()
        if my <= 0 or other[win].max() >= OVERLAP_FRACTION * my:
            continue
        net = float((yobs - bkg)[win].max())
        sig = 3 * math.sqrt(max(float(bkg[k]), 1.0))
        best = dict(pos=round(float(xo), 4), net=round(net, 1), three_sigma=round(sig, 1),
                    visible=net > sig)
        break
    return best or dict(pos=None, visible=False, note="no unoverlapped line in range")


def eliminations(pr):
    """Elimination during refinement (references/27): cell drifted AND size
    at/below the ~10 nm floor (or the strain at its STRAIN_MAX bound: the same
    smearing out by the other broadening term); independently, below ~1 wt%.
    If the two criteria disagree for a phase, the user decides."""
    out = {}
    for stem, p in pr.items():
        smeared = (p["size"] is not None and p["size"] <= SIZE_FLOOR_NM * 1.05) or p.get("strain_at_max")
        a = (p["drift"] or 0) > CELL_DRIFT and bool(smeared)
        b = p["wt"] is not None and p["wt"] < WT_FLOOR
        if a and b:
            out[stem] = "eliminate"
        elif a or b:
            out[stem] = "ask: " + ("cell drift + size at floor (or strain at max), but wt% above the floor" if a
                                   else f"wt% {p['wt']:.2f} below the floor, but cell/size acceptable")
    return out


def confidence(eid, stem, acc):
    """High / Medium / Low from the removal test's significance (significance.phase_evidence):
    High = z >= HIGH_Z with two or more supporting lines and the line evidence acceptable
    (significance.lines_ok), at least WT_FLOOR wt%, no cell or limit flag; Medium = z >= Z_ADD,
    line evidence acceptable and at least WT_FLOOR wt%; otherwise Low. A phase alone in its model has no removal test: High
    unless flagged."""
    p = acc["final"]["phases"].get(stem, {})
    rm = acc["removal"].get(eid)
    flags = (p.get("drift") or 0) > CELL_DRIFT or bool(p.get("limits"))
    wt = p.get("wt") or 0
    if eid not in acc["removal"]:          # single-phase model
        return "High" if not flags else "Medium"
    if not isinstance(rm, dict):           # failed run, or a state from before significance: no evidence
        return "Low"
    from significance import lines_ok
    sup = rm["lines"]["supported"]
    if rm["z"] >= HIGH_Z and len(sup) >= 2 and lines_ok(rm["lines"]) and wt >= WT_FLOOR and not flags:
        return "High"
    if rm["z"] >= Z_ADD and lines_ok(rm["lines"]) and wt >= WT_FLOOR:
        return "Medium"
    return "Low"


def residual_hump(out_path):
    """A note if the final fit (its .out names the .riet) leaves one broad positive residual
    (possible amorphous or unknown content): wider than HUMP_WIDTH, above HUMP_FRACTION of
    the background and 3 sigma of the rolling median. None otherwise."""
    try:
        fit = read_fit(sm.topas_install.read_topas_text(out_path))
        x, yobs, ycalc = fit.x, fit.yobs, fit.ycalc
    except Exception:                      # noqa: BLE001 - no output: no flag
        return None
    from scipy.ndimage import median_filter, percentile_filter
    step = max(float(np.median(np.diff(x))), 1e-3)
    k = max(5, int(4.0 / step) | 1)
    # rolling median ignores peak-shape misfits, which are a small fraction of any 4 deg window
    med = median_filter(yobs - ycalc, size=k, mode="nearest")
    bkg = percentile_filter(ycalc, 10, size=k, mode="nearest")
    sig = 1.25 * np.sqrt(np.maximum(bkg, 1)) / math.sqrt(k)
    run = (med > 3 * sig) & (med > HUMP_FRACTION * bkg)
    # one contiguous excess (a hump), not a wavy background misfit summed over the range
    longest, cur = 0, 0
    for v in run:
        cur = cur + 1 if v else 0
        longest = max(longest, cur)
    width = longest * step
    if width > HUMP_WIDTH:
        return f"broad positive residual over about {width:.0f} deg: possible amorphous or unknown content"
    return None
