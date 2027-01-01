#!/usr/bin/env python
"""
verify.py -- TOPAS ranking and verification of the screen's shortlist.

    verify.py rank    SCREEN.json [--top 20]
    verify.py combos  SCREEN.json --combo 1,2,3 --combo 1,2 [--alt 3=cod_9008460] [--full-range]
    verify.py po      SCREEN.json --model 1,2,3 --phase 2
    verify.py accept  SCREEN.json --start 1,2 [--keep ID] [--eliminate ID]
    verify.py report  SCREEN.json

Slots are the screen's shortlist slot numbers; --alt N=ENTRY swaps a slot's
representative for one of its alternatives.

A screen made with a compressed library has no structures: the first command puts those on
the shortlist in a small full library, library/ in the run folder (structures.py), from the
library's cif.zip. If some are not on this computer it stops and says how many; --download
gets them from COD (ask the user first).

Run in the screen JSON's folder, one step folder per command (rank/, combos/,
po/, accept/; the report's files in final/). Models are built by models.py from
the verification template; each run writes one .riet, read by results.py. Runs
go through topas-inp-writer's run_variants.VariantRunner, serially, with a
timeout: a variant of base X is v_X_<variant>.inp/.out/.riet beside it.

    rank    one all-phase refinement of the shortlist at the reduced range
            (stage A scales only, stage B cells and bounded size), plus an
            NNLS share for comparison; prints "Start accept from:" (the top
            phase that the elimination rule would keep)
    combos  one variant per combination; the base is their union
    po      March-Dollase directions and order-4 spherical harmonics for one phase
    accept  the add-a-phase test from the start phases until no candidate
            qualifies; every phase needs a line of its own and start
            phases must survive removal; eliminations re-tested
    report  <stem>_report.md, final/<stem>_best.inp, .riet and a job.json for
            /topasaid-build

The rules are in references/search-match-conventions.md (and topas-inp-writer's
references/27); scripts produce every R value and decision. State is kept in
<stem>_verify.json.
"""
from __future__ import annotations

import argparse
import json
import shutil
from datetime import datetime
from pathlib import Path

import numpy as np

import smcommon as sm
from topas_install import read_topas_text, topas_path, write_inp   # topas-inp-writer
from run_variants import VariantRunner   # topas-inp-writer
from models import (Template, append_phase, apply_values, build_model, compose, fix_all_but_scale,
                    keep_phases, phase_block, refined_values, riet_of, set_scales, str_blocks, trial_form)
from results import (confidence, eliminations, line_visible, phase_results, read_fit, residual_hump)
from significance import Prefilter, fit_stats, lines_ok, phase_evidence, z_between

# Values from the Thresholds table of references/search-match-conventions.md
Z_ADD = sm.threshold("Z_ADD")
HIGH_Z = sm.threshold("HIGH_Z")
Z_TRIAL = sm.threshold("Z_TRIAL")
Z_SWEEP = sm.threshold("Z_SWEEP")
SWEEP_MAX = sm.threshold("SWEEP_MAX")
WT_FLOOR = sm.threshold("WT_FLOOR")
CELL_DRIFT = sm.threshold("CELL_DRIFT")
SCREEN_FINISH = sm.threshold("SCREEN_FINISH")
TRIAL_CELL_RANGE = sm.threshold("TRIAL_CELL_RANGE")
RANK_RWP_ALARM = sm.threshold("RANK_RWP_ALARM")
SWAP_GOF = sm.threshold("SWAP_GOF")
SWAP_GAIN = sm.threshold("SWAP_GAIN")
SWAP_MAX = sm.threshold("SWAP_MAX")
TIMEOUT = 900           # seconds for one tc.exe run of a verification model
RUN_NAMES_LEN = 60      # characters a run adds to its folder: accept\v_t01_rm_usr_180ebbaf8d.riet


def template_mismatch(text, inst):
    """How a template's instrument differs from the pattern's (inst): emission, LP angle, slits."""
    import re
    t = re.sub(r"'[^\n]*", "", text)                  # comments out
    out = []
    emi = re.match(r"\s*(\w+)\s*\(", inst["emission"])
    if emi and not re.search(rf"\b{emi.group(1)}\s*\(", t):
        out.append(f"has no {emi.group(1)}(...) emission line")
    m = re.search(r"LP_Factor\(\s*!?\w*\s*,\s*([-\d.]+)", t)
    if m and abs(float(m.group(1)) - inst["mono_deg"]) > 0.01:
        out.append(f"has LP_Factor {m.group(1)}, not the instrument's {inst['mono_deg']:g}")
    var = bool(re.search(r"\bVariable_Divergence", t))
    if var != (inst["slits"] == "variable"):
        out.append(f"has {'variable' if var else 'fixed'} slits, the pattern {inst['slits']}")
    return out


# ==========================================================================
# Session state
# ==========================================================================
class Session:
    """One pattern's verification: its screen, instrument, template and library, and the state saved between
    commands (state)."""
    keep_library = False        # True: the sweep's candidates stay in memory for the next pattern (large_set.py)

    def __init__(self, screen_path, template=None, download=False):
        import library as L
        self.screen_path = Path(screen_path).resolve()
        self.download = download
        if json.loads(self.screen_path.read_text()).get("library_kind") == "compressed":
            import structures
            structures.prepare([self.screen_path], self.screen_path.parent / "library", download, "the same command with --download")
        self.screen = json.loads(self.screen_path.read_text())
        self.lib = Path(self.screen["library"])
        # the pattern's instrument, as the screen used it (older screens: instrument.toml's)
        sc = self.screen
        own = sc.get("instrument_file")
        own = own if own and Path(own).resolve() != sm.instrument_file().resolve() else None
        self.inst = sm.load_instrument(own or sc.get("instrument"), sc.get("slits"), sc.get("wavelength"))
        self.conn = L.open_db(self.lib, sm.load_instrument())     # stored intensities: the default
        self.tmpl = Template(Path(template).resolve() if template else sm.TEMPLATE)
        for w in template_mismatch(self.tmpl.text, self.inst):
            print(f"WARNING: the template {self.tmpl.path.name} {w}: give the pattern's own template "
                  "(--template) or screen with the template's instrument (SKILL.md, The instrument)")
        self.data = Path(self.screen["pattern"])
        self.out = self.screen_path.parent
        self.stem = self.screen_path.stem.replace("_screen", "")
        # stop now, with the reason, on a data or run folder TOPAS cannot open (an apostrophe,
        # characters outside the code page, too long)
        for p in (self.data, self.out):
            try:
                topas_path(p)
            except sm.topas_install.TopasPathError as e:
                raise SystemExit(f"TOPAS cannot run here: {e}")
        n = len(str(self.out)) + RUN_NAMES_LEN       # the .inp itself is run from there by full path
        if n > sm.topas_install.TOPAS_PATH_MAX:
            raise SystemExit(f"TOPAS cannot run here: the run folder's path is {len(str(self.out))} "
                             f"characters and the run's file names add about {RUN_NAMES_LEN}; TOPAS "
                             f"cannot open a path longer than {sm.topas_install.TOPAS_PATH_MAX}: "
                             f"{self.out}\nUse a folder nearer the top of the drive.")
        if sm.topas_install.get_topas_dir()[1] and not sm.topas_install.get_rp_macros()[1]:
            print("WARNING: " + sm.topas_install.RP_MACROS_MISSING)
        self.state_path = self.out / f"{self.stem}_verify.json"
        self.state = json.loads(self.state_path.read_text()) if self.state_path.exists() else {}
        self.slots = {s["slot"]: s for s in self.screen["shortlist"]}

    def save(self):
        """Write the state to its file."""
        self.state_path.write_text(json.dumps(self.state, indent=1))

    def entry(self, eid):
        """An entry as a dict: the screen's, else from the library; stops if it is in neither."""
        for s in self.screen["shortlist"]:
            for e in [s["representative"]] + s["alternatives"]:
                if e["entry_id"] == eid:
                    return e
        r = self.conn.execute("SELECT * FROM entries WHERE entry_id = ? AND status = 'ok'", (eid,)).fetchone()
        if r is None:
            raise SystemExit(f"{eid}: not an ok library entry")
        return dict(entry_id=eid, stem=r["stem"], formula=r["formula"],
                    cif_path=str(sm.cif_file(self.lib, r["cif_path"])))

    def resolve(self, spec, alts=None):
        """'1,2,cod_9008460' -> entries (slot numbers use the representative
        unless --alt swaps it)."""
        alts = alts or {}
        out = []
        for tok in str(spec).split(","):
            tok = tok.strip()
            if not tok:
                continue
            if tok.isdigit():
                n = int(tok)
                if n not in self.slots:
                    raise SystemExit(f"slot {n} is not in the shortlist")
                out.append(self.entry(alts[n]) if n in alts else self.slots[n]["representative"])
            else:
                out.append(self.entry(tok))
        return out

    def runner(self, base: Path):
        """Variants of base run in base's own step folder: v_<base>_<variant>.inp/.out/.riet."""
        return VariantRunner(str(base), workdir=str(base.parent), timeout=TIMEOUT)


def run_and_check(runner, label):
    """Run a VariantRunner and check the syntax of its .inp files (failures are printed); returns {name:
    result}."""
    res = runner.run()
    inps = sorted(Path(runner.workdir).glob(f"v_{runner.stem}_*.inp"))
    bad = {p: v for p, v in sm.check_syntax(inps).items() if v[0] == "FAIL"}
    for p, v in bad.items():
        print(f"check_inp_syntax FAIL ({label}) {p}: {v[1][:2]}")
    return {r["name"]: r for r in res}


def out_text(r):
    """The text of a result's .out file, '' if there is none."""
    return Path(r["out"]).read_text(encoding="utf-8", errors="replace") if r.get("out") else ""


def fit_of(r):
    """The .riet fit of a run result (None if it is missing)."""
    return read_fit(out_text(r)) if r.get("out") and Path(r["out"]).exists() else None


def pair_z(a, b):
    """Significance of the better of two runs on the same range over the other
    (rows carrying chi2 and s2, see significance.fit_stats); 0 if either is missing."""
    if not a.get("chi2") or not b.get("chi2"):
        return 0.0
    hi, lo = (a, b) if a["chi2"] <= b["chi2"] else (b, a)
    return z_between(hi["chi2"], lo["chi2"], hi["s2"])


# ==========================================================================
# Commands
# ==========================================================================
def cmd_rank(S: Session, top: int):
    """One all-phase TOPAS run of the shortlisted representatives at the
    reduced screening range: scales first, then cells and bounded size. Also an
    NNLS ranking for comparison."""
    reps = [S.slots[k]["representative"] for k in sorted(S.slots)][:top]
    rundir = S.out / "rank"
    base = build_model(S.tmpl, S.data, reps, rundir, "rank_all", S.conn, S.inst["wavelength"])
    stems = [e["stem"] for e in reps]
    base_a = rundir / "rank_scales.inp"
    write_inp(base_a, compose(*[fix_all_but_scale(s) for s in stems])(read_topas_text(base)))
    a = run_and_check(S.runner(base_a), "rank stage A")["base"]
    if a.get("error"):
        raise SystemExit(f"rank stage A failed: {a['error']}")
    pr_a = phase_results(out_text(a), S.conn, S.tmpl)
    seeded = set_scales(read_topas_text(base), {k: v["scale"] for k, v in pr_a.items() if v["scale"]})
    base_b = rundir / "rank_cells.inp"
    write_inp(base_b, seeded)
    b = run_and_check(S.runner(base_b), "rank stage B")["base"]
    if b.get("error"):
        raise SystemExit(f"rank stage B failed: {b['error']}")
    pr = phase_results(out_text(b), S.conn, S.tmpl)
    ranking = sorted(pr.items(), key=lambda kv: -(kv[1]["wt"] or 0))
    nnls = nnls_rank(S, reps)
    alarm = None
    if b["rwp"] is not None and b["rwp"] > RANK_RWP_ALARM:
        alarm = (f"the all-phase run reaches only Rwp {b['rwp']:.1f} (> {RANK_RWP_ALARM:g}): a main phase is "
                 "probably not in the library; its ranking is not meaningful. Stop and ask.")
    # accept starts from the top phase that the elimination rule would keep
    dec = eliminations(pr)
    first = next((i for i, (k, _) in enumerate(ranking) if k not in dec), 0)
    start = ranking[first][1]["entry_id"] if ranking else None
    skipped = [(v["entry_id"], dec[k]) for k, v in ranking[:first]]
    S.state["rank"] = dict(rwp=b["rwp"], gof=b["gof"], npar=b["npar"], limits=b["limits"],
                           topas=[dict(stem=k, **{kk: v.get(kk) for kk in ("entry_id", "wt", "drift", "size", "strain",
                                                                             "limits")})
                                  for k, v in ranking],
                           nnls=nnls, inp=b["inp"], alarm=alarm, start=start,
                           start_skipped=[dict(entry_id=e, reason=d) for e, d in skipped])
    S.save()
    print(f"\nAll-phase run: Rwp {b['rwp']:.3f}, GoF {b['gof']:.3f}, {b['npar']} parameters")
    if alarm:
        print("WARNING: " + alarm)
    print(f"Start accept from: {start}" + "".join(f"\n  (skipped {e}: {d})" for e, d in skipped))
    print(f"{'slot':>4} {'phase':<34} {'wt%':>7} {'cell drift%':>11} {'size nm':>8} {'strain':>7}  flags   | NNLS share")
    slot_of = {S.slots[k]["representative"]["stem"]: k for k in S.slots}
    nn = {d["stem"]: d["share"] for d in nnls}
    for k, v in ranking:
        flags = []
        if v["drift"] is not None and v["drift"] > CELL_DRIFT:
            flags.append("cell>0.5%")
        if v["limits"]:
            flags.append("limit:" + ",".join(v["limits"]))
        print(f"{slot_of.get(k, ''):>4} {k:<34} {v['wt'] if v['wt'] is not None else float('nan'):7.2f} "
              f"{100 * (v['drift'] or 0):11.3f} {v['size'] or float('nan'):8.1f} "
              f"{v['strain'] if v.get('strain') is not None else float('nan'):7.3f}  {' '.join(flags):<7} | "
              f"{100 * nn.get(k, 0):5.1f}%")


def nnls_rank(S: Session, reps):
    """NNLS of the background-subtracted pattern on per-phase stick profiles
    (pseudo-Voigt at the screen's displacement/cell scale, Ka1+Ka2), with a
    per-phase width factor chosen from a short grid by coordinate search."""
    from scipy.optimize import nnls
    import library as L
    import peak_search as ps
    import scoring
    x, y = scoring.read_pattern(S.data, S.out / "work")
    x, y = np.asarray(x), np.asarray(y)
    sel = x <= SCREEN_FINISH
    x, y = x[sel], y[sel]
    step = float(np.median(np.diff(x)))
    yb = y - ps.rolling_percentile_bkg(y, step, 2.0)
    lam1 = S.inst["wavelength"]
    lines = sorted(S.inst["lam_lines"], reverse=True)

    pk = L.rel_for(S.conn, [e["entry_id"] for e in reps], S.inst)

    def profile(e, wf):
        d, rel = pk.get(e["entry_id"], (np.zeros(0), np.zeros(0)))
        d = d * (1 + e.get("cell_scale", 0))
        prof = np.zeros_like(x)
        for la, lo in lines:
            t = sm.d_to_tth(d, lo)
            t = t + e.get("displacement", 0) * np.cos(np.radians(t / 2))
            ok = np.isfinite(t) & (t > x[0] - 1) & (t < x[-1] + 1)
            for tt, ii in zip(t[ok], rel[ok]):
                fw = wf * (float(sm.tchz_fwhm(tt, S.inst["tchz"])) + 0.03)
                sel = np.abs(x - tt) < 8 * fw
                u = (x[sel] - tt) / (fw / 2)
                prof[sel] += la * ii * (0.5 / (1 + u ** 2) + 0.5 * np.exp(-np.log(2) * u ** 2))
        return prof

    grid = [1.0, 1.5, 2.0, 3.0, 4.0]
    wf = {e["stem"]: 1.5 for e in reps}
    cache = {}
    def prof(e, w):
        key = (e["stem"], w)
        if key not in cache:
            cache[key] = profile(e, w)
        return cache[key]
    for _ in range(2):
        for e in reps:
            best = None
            for w in grid:
                A = np.column_stack([prof(o, w if o is e else wf[o["stem"]]) for o in reps])
                coef, res = nnls(A, yb)
                if best is None or res < best[1]:
                    best = (w, res)
            wf[e["stem"]] = best[0]
    A = np.column_stack([prof(o, wf[o["stem"]]) for o in reps])
    coef, _ = nnls(A, yb)
    areas = coef * A.sum(axis=0)
    tot = areas.sum() or 1
    return sorted([dict(stem=e["stem"], entry_id=e["entry_id"], share=float(a / tot), width_factor=wf[e["stem"]])
                   for e, a in zip(reps, areas)], key=lambda d: -d["share"])


def insert_in_str(text, stem, line):
    """text with line added at the end of the str block of phase stem."""
    for name, s, e in str_blocks(text):
        if name == stem:
            return text[:e].rstrip("\n") + "\n      " + line + "\n" + text[e:]
    return text


def cmd_combos(S: Session, combos, alts, full_range, po=None):
    """One variant per combination; the base is the union of all. The accept model, if
    there is one, runs alongside as variant 'accept' on the same range, so every
    combination is compared with it like for like. A combination that beats it at
    Z_ADD or more (corrected significance), with every phase at WT_FLOOR or more,
    becomes the reported answer (after its own removal test). po: ['ENTRY=h k l', ...],
    March-Dollase PO chosen with the po command, added to that phase in every variant."""
    sets = [S.resolve(c, alts) for c in combos]
    acc = S.state.get("accept") or {}
    acc_set = [S.entry(eid) for eid in acc.get("model", [])] if acc.get("final") else []
    union, seen = [], set()
    for s in sets + [acc_set]:
        for e in s:
            if e["entry_id"] not in seen:
                union.append(e)
                seen.add(e["entry_id"])
    rundir = S.out / "combos"
    base = build_model(S.tmpl, S.data, union, rundir, "combos_union", S.conn, S.inst["wavelength"],
                       finish_x=None if full_range else SCREEN_FINISH)
    po_used = {}
    for spec in po or []:
        eid, _, hkl = spec.partition("=")
        e = S.entry(eid.strip())
        if e["entry_id"] not in seen:
            raise SystemExit(f"--po {spec}: {e['entry_id']} is in none of the combinations")
        hkl = " ".join(hkl.replace(",", " ").split())
        if len(hkl.split()) != 3:
            raise SystemExit(f"--po {spec}: give the direction as ENTRY='h k l'")
        write_inp(base, insert_in_str(read_topas_text(base), e["stem"], f"PO(po_{e['entry_id']}, 1, , {hkl})"))
        po_used[e["entry_id"]] = hkl
    r = S.runner(base)
    for i, s in enumerate(sets, 1):
        r.add(f"c{i}", keep_phases([e["stem"] for e in s]))
    if acc_set:
        r.add("accept", keep_phases([e["stem"] for e in acc_set]))
    res = run_and_check(r, "combos")
    rows = []
    named = [(f"c{i}", combos[i - 1], s) for i, s in enumerate(sets, 1)]
    if acc_set:
        named.append(("accept", "accept model", acc_set))
    for name, spec, s in named:
        v = res[name]
        row = dict(combo=spec, name=name, phases=[e["entry_id"] for e in s], stems=[e["stem"] for e in s],
                   rwp=v.get("rwp"), gof=v.get("gof"), npar=v.get("npar"), limits=v.get("limits"),
                   error=v.get("error"), inp=v.get("inp"), full_range=bool(full_range),
                   po={k: h for k, h in po_used.items() if k in {e["entry_id"] for e in s}})
        if not v.get("error"):
            row["phase"] = phase_results(out_text(v), S.conn, S.tmpl)
            fit = fit_of(v)
            if fit is not None:
                st = fit_stats(fit, v.get("npar"))
                row.update(chi2=st["chi2"], s2=st["s2"])
        rows.append(row)
    S.state["combos"] = rows
    S.state.pop("best", None)
    S.save()
    best = min((r_ for r_ in rows if r_["rwp"] is not None), key=lambda r_: r_["rwp"], default=None)
    print(f"\n{'combo':<8} {'Rwp':>8} {'dRwp':>7} {'z':>6} {'GoF':>6} {'Npar':>5}  phases (wt%, flags)"
          "    z: significance of the best combination over this one")
    for row in rows:
        if row["error"]:
            print(f"{row['name']:<8} FAILED  {row['error']}")
            continue
        parts = []
        for stem, p in row["phase"].items():
            fl = []
            if p["wt"] is not None and p["wt"] < WT_FLOOR:
                fl.append("<1wt%")
            if p["drift"] is not None and p["drift"] > CELL_DRIFT:
                fl.append("cell>0.5%")
            if p["limits"]:
                fl.append("limit")
            parts.append(f"{p['entry_id']} {p['wt'] or 0:.1f}" + (f" [{','.join(fl)}]" if fl else ""))
        print(f"{row['name']:<8} {row['rwp']:8.3f} {row['rwp'] - best['rwp']:+7.3f} {pair_z(row, best):6.1f} "
              f"{row['gof']:6.3f} {row['npar'] if row['npar'] is not None else '?':>5}  {'; '.join(parts)}")
    choose_best(S, rows)


def choose_best(S: Session, rows):
    """If a combination beats the accept model (same range) at Z_ADD or more and every
    phase in it refines to WT_FLOOR or more, it becomes the reported answer: its removal
    test runs here and it is stored as state['best']."""
    ref = next((r_ for r_ in rows if r_["name"] == "accept" and r_.get("rwp") is not None), None)
    if ref is None:
        return
    ok = [r_ for r_ in rows if r_["name"] != "accept" and r_.get("rwp") is not None
          and set(r_["phases"]) != set(ref["phases"])
          and all((p["wt"] or 0) >= WT_FLOOR for p in r_["phase"].values())]
    better = min(ok, key=lambda r_: r_.get("chi2") or float("inf"), default=None)
    zb = pair_z(better, ref) if better is not None and (better.get("chi2") or 0) < (ref.get("chi2") or 0) else 0.0
    if better is None or zb < Z_ADD:
        print(f"\nThe accept model stands (Rwp {ref['rwp']:.3f} on this range; no combination with every "
              f"phase >= {WT_FLOOR:g} wt% is better at {Z_ADD:g} sigma or more"
              + (f"; best {better['name']} at {zb:.1f} sigma" if zb > 0 else "") + ").")
        return
    model = [S.entry(e) for e in better["phases"]]
    removal = removal_test(S, model, dict(out=str(Path(better["inp"]).with_suffix(".out"))),
                           folder="combos", name="removal_best")
    S.state["best"] = dict(source="combos", name=better["name"], combo=better["combo"],
                           model=better["phases"], model_stems=better["stems"],
                           final=dict(rwp=better["rwp"], gof=better["gof"], npar=better["npar"],
                                      limits=better["limits"], inp=better["inp"], phases=better["phase"]),
                           removal=removal, reference_rwp=ref["rwp"], reference_z=round(zb, 2),
                           full_range=better["full_range"])
    S.save()
    print(f"\nCombination {better['name']} ({better['combo']}) beats the accept model at {zb:.1f} sigma "
          f"(Rwp {better['rwp']:.3f} vs {ref['rwp']:.3f}): it is the reported answer. "
          "Removal test: " + ", ".join(f"{k} z {v['z']:.1f}" for k, v in removal.items() if v))


def cmd_po(S: Session, model, phase, alts):
    """March-Dollase directions for one phase (then order-4 spherical harmonics),
    as variants of the model: run_variants reports, Claude chooses."""
    ents = S.resolve(model, alts)
    target = S.resolve(phase, alts)[0]
    rundir = S.out / "po"
    base = build_model(S.tmpl, S.data, ents, rundir, "po_model", S.conn, S.inst["wavelength"])
    r = S.runner(base)
    eid = target["entry_id"]
    def add_line(line):
        return lambda text: insert_in_str(text, target["stem"], line)
    for hkl in ("0 0 1", "1 0 0", "0 1 0", "1 1 0", "1 0 1", "0 1 1", "1 1 1"):
        r.add("md" + hkl.replace(" ", ""), add_line(f"PO(po_{eid}, 1, , {hkl})"))
    r.add("sh4", add_line(f"PO_Spherical_Harmonics(sh_{eid}, 4)"))
    run_and_check(r, "po")
    print("March-Dollase first; spherical harmonics (order <= 4) only for a major phase where it fails.")


def composition(S: Session, e):
    """An entry's composition as element fractions (polymorphs share it), or None."""
    f = e.get("formula")
    if f is None:
        r = S.conn.execute("SELECT formula FROM entries WHERE entry_id = ?", (e["entry_id"],)).fetchone()
        f = r["formula"] if r else None
    c = sm.parse_formula(f)
    n = sum(c.values())
    return tuple(sorted((el, round(v / n, 3)) for el, v in c.items())) if n > 0 else None


def polymorphs_in(S: Session, e, model):
    """Entry ids of the model phases (other than e) with e's composition."""
    k = composition(S, e)
    return [o["entry_id"] for o in model if o["entry_id"] != e["entry_id"] and k is not None
            and composition(S, o) == k]


def no_own_line(lines):
    """Whether a phase's line evidence (significance.line_support) shows no supporting line of
    its own. False when own lines were not worked out (a failed .riet)."""
    return "own" in lines and not lines["own"]


def own_line_reason(poly):
    """Why the own-line rule turned a phase down; poly: the model phases sharing its composition."""
    return "no supporting line of its own" + (f" (polymorph of {', '.join(poly)})" if poly else "")


def full_run(S: Session, entries, name, base_text=None):
    """Fully refine a model; returns (result row, phase results, runner)."""
    rundir = S.out / "accept"
    base = build_model(S.tmpl, S.data, entries, rundir, name, S.conn, S.inst["wavelength"])
    if base_text:
        write_inp(base, base_text)
    r = S.runner(base)
    res = run_and_check(r, name)["base"]
    if res.get("error"):
        raise SystemExit(f"{name} failed: {res['error']}")
    return res, phase_results(out_text(res), S.conn, S.tmpl), r


def slot_of_entry(S: Session, eid):
    """The shortlist slot that holds an entry, as its representative or an alternative; None if none does."""
    return next((s for s in S.screen["shortlist"]
                 if any(m["entry_id"] == eid for m in [s["representative"]] + s["alternatives"])), None)


def other_compounds(S: Session, e):
    """Of e's look-alike slot, one entry of each other compound (elements and space group), the best-scoring
    compounds first, at most SWAP_MAX: the compound's best-scoring entry, or of those within 20% of it the
    first whose CIF has thermal parameters, as the screen chooses."""
    import scoring
    slot = slot_of_entry(S, e["entry_id"])
    if slot is None:
        return []
    by, members = {}, [slot["representative"]] + slot["alternatives"]
    for m in sorted(members, key=lambda m: -m["score"]):
        if m["score"] > 0:
            by.setdefault(scoring._compound(m), []).append(m)
    by.pop(scoring._compound(next(m for m in members if m["entry_id"] == e["entry_id"])), None)

    def thermal(m):
        try:
            return sm.thermal_in_cif(Path(m["cif_path"]).read_text(encoding="utf-8", errors="replace"))
        except OSError:
            return False
    return [next((m for m in ms if m["score"] >= 0.8 * ms[0]["score"] and thermal(m)), ms[0])
            for ms in list(by.values())[:SWAP_MAX]]


def swap_look_alikes(S: Session, model, res, pr, fixed, tried, rnd):
    """A poor fit (GoF above SWAP_GOF) may come from a look-alike of the right phase. Each phase of the
    model in turn, the largest first, is replaced by each of other_compounds and the model refined; the best
    replaces it if GoF falls by SWAP_GAIN or more (a fraction) and the elimination rule would keep it.
    fixed: ids never replaced (--keep, --alt); tried: ids already compared, added to here.
    Returns (model, [(old id, new id, GoF before, GoF after)])."""
    gof, swaps = res["gof"], []
    for e in sorted(model, key=lambda e: -((pr.get(e["stem"]) or {}).get("wt") or 0)):
        if e["entry_id"] in fixed or e["entry_id"] in tried:
            continue
        tried.add(e["entry_id"])
        got = []
        for a in other_compounds(S, e):
            if a["entry_id"] in {m["entry_id"] for m in model}:
                continue
            try:
                r, p, _ = full_run(S, [a if m is e else m for m in model], f"s{rnd:02d}_{len(tried)}{len(got)}")
            except SystemExit as err:                    # an entry TOPAS cannot refine
                print(f"  {a['entry_id']}: {err}")
                continue
            print(f"  {a['entry_id']} {a.get('formula')} in place of {e['entry_id']}: GoF {gof:.2f} -> {r['gof']:.2f}")
            if a["stem"] not in eliminations(p):
                got.append((r["gof"], a))
        best = min(got, key=lambda g: g[0], default=None)
        if best and best[0] <= (1 - SWAP_GAIN) * gof:
            swaps.append((e["entry_id"], best[1]["entry_id"], gof, best[0]))
            model = [best[1] if m is e else m for m in model]
            tried.add(best[1]["entry_id"])
            gof = best[0]
    return model, swaps


def sweep_candidates(S: Session, exclude, run=None):
    """The weak-phase sweep: every library entry in the screen's chemistry that is not in the
    shortlist (nor a look-alike of a slot) is scored by matched filter on the rank model's
    residual; those at Z_SWEEP or more (best per formula and space group, at most SWEEP_MAX)
    join the accept candidates. No TOPAS run. run: another run (inp, npar) whose residual to use."""
    import scoring
    rank = run or S.state.get("rank") or {}
    if "elements" not in S.screen:
        S.state["sweep"] = dict(note="skipped: the screen JSON predates the sweep (re-run the screen)")
        print("Weak-phase sweep skipped: the screen JSON has no element list (re-run the screen).")
        return []
    fit = fit_of(dict(out=str(Path(rank["inp"]).with_suffix(".out")))) if rank.get("inp") else None
    if fit is None:
        S.state["sweep"] = dict(note="skipped: no rank run")
        print("Weak-phase sweep skipped: run 'verify.py rank' first.")
        return []
    seen = set(exclude)
    for s in S.screen["shortlist"]:
        seen |= {e["entry_id"] for e in [s["representative"]] + s["alternatives"]}
    seen |= {e["entry_id"] for e in S.screen.get("excluded") or []}
    seen |= set(S.screen.get("no_structure") or [])
    lo = S.screen.get("left_out") or {}
    # a screen made with a compressed library: all of that is swept, not the small library of its shortlist
    clib = scoring.compressed_lib(S.screen["screened_with"]) if S.screen.get("screened_with") else None
    if S.screen.get("screened_with") and clib is None:
        print(f"WARNING: the library screened with has gone ({S.screen['screened_with']}): only the shortlists' entries are swept.")
    if clib is not None:
        cands = [c for c in scoring.compressed_candidates(clib, S.inst, S.screen["elements"], S.screen.get("require"), None,
                                                          S.screen.get("include_molecular", False), chemistry=S.screen.get("chemistry"))
                 if not scoring.left_out(c["row"], set(lo.get("entries", ())), lo.get("organic", False))]
    else:
        cands = scoring.load_candidates(S.conn, S.inst, S.screen["elements"], S.screen.get("require"),
                                        None, S.screen.get("include_molecular", False),
                                        chemistry=S.screen.get("chemistry"), leave_out=lo.get("entries", ()),
                                        no_organic=lo.get("organic", False), keep=S.keep_library)
    pool = [dict(entry_id=c["row"]["entry_id"], formula=c["row"]["formula"], sg=c["row"]["sg"])
            for c in cands
            if c["row"]["entry_id"] not in seen and not scoring.high_pressure(c["row"])]
    pf = Prefilter(fit, S.inst, rank.get("npar"))
    hits = pf.best_entries(S.conn, pool, Z_SWEEP, SWEEP_MAX, key=lambda e: (e["formula"], e["sg"]),
                           peaks={c["row"]["entry_id"]: (c["d"], c["I"]) for c in cands} if clib is not None else None)
    S.state["sweep"] = dict(n_scored=len(pool), hits=[dict(entry_id=eid, z=z, cell_scale=cs) for z, cs, eid in hits])
    print(f"Weak-phase sweep: {len(pool)} library entries outside the shortlist scored on the rank residual; "
          f"{len(hits)} at z >= {Z_SWEEP:g}" + (": " + ", ".join(f"{eid} {z:.1f}" for z, cs, eid in hits) if hits else ""))
    no = {}
    if clib is not None and hits:                        # their structures, into the small library
        import structures
        no = structures.add(S.conn, S.lib, clib, [eid for _, _, eid in hits], download=S.download)
        for eid, why in no.items():
            print(f"  {eid} is not tried: {why}")
        S.state["sweep"]["no_structure"] = no
    out = []
    for z, cs, eid in hits:
        if eid in no:
            continue
        e = dict(S.entry(eid), cell_scale=cs, cell_seed=dict(a=cs, c=cs), sweep_z=z)
        out.append(e)
    return out


def cmd_accept(S: Session, start, alts, keep, eliminate):
    """The add-a-phase test of references/27, repeated until no
    candidate qualifies; already-added phases re-checked after each addition;
    eliminated phases re-tested at the end. Candidates: the shortlist and the
    weak-phase sweep's hits."""
    S.state.pop("best", None)            # a new accept run: earlier combinations are not compared with it
    S.state.pop("combos", None)
    model = S.resolve(start, alts)
    cand = [S.slots[k]["representative"] for k in sorted(S.slots)
            if S.slots[k]["representative"]["entry_id"] not in {e["entry_id"] for e in model}]
    cand += sweep_candidates(S, {e["entry_id"] for e in model})
    log, eliminated, rnd, tried, again = [], [], 0, set(), set()
    keep, eliminate = set(keep or []), set(eliminate or [])
    while True:
        rnd += 1
        res, pr, r = full_run(S, model, f"m{rnd:02d}")
        dec = eliminations(pr)
        for stem, d in dec.items():
            eid = pr[stem]["entry_id"]
            if eid in keep:
                continue
            if d == "eliminate" or eid in eliminate:
                print(f"Eliminate {eid}: {d}")
                log.append(dict(round=rnd, action="eliminate", entry_id=eid, reason=d))
                eliminated.append(next(e for e in model if e["entry_id"] == eid))
                model = [e for e in model if e["entry_id"] != eid]
            else:
                S.state["accept"] = dict(model=[e["entry_id"] for e in model], log=log,
                                         decision_needed=dict(entry_id=eid, reason=d))
                S.save()
                print(f"\nDECISION NEEDED for {eid}: {d}.\nRe-run with --keep {eid} or --eliminate {eid}.")
                return
        if any(l["round"] == rnd and l["action"] == "eliminate" for l in log):
            continue
        base_text = out_text(res)
        trial = test_candidates(S, model, cand, base_text, res, f"t{rnd:02d}")
        log += [dict(round=rnd, action="test", **t) for t in trial]
        ok = [t for t in trial if t["qualifies"]]
        if not ok:
            swaps = []
            if (res.get("gof") or 0) > SWAP_GOF:
                model, swaps = swap_look_alikes(S, model, res, pr, keep | set(alts.values()), tried, rnd)
            if not swaps:
                break
            for a, b, g0, g1 in swaps:
                print(f"Replace {a} by its look-alike {b}: GoF {g0:.2f} -> {g1:.2f}")
                log.append(dict(round=rnd, action="replace", entry_id=a, by=b,
                                reason=f"look-alike {b} fits better, GoF {g0:.2f} -> {g1:.2f}"))
            # a poor fit hides weak phases and lets false ones in: look for them again, and
            # every phase must now earn its place (below)
            again = {e["entry_id"] for e in model}
            res, pr, r = full_run(S, model, f"w{rnd:02d}")
            known = {c["entry_id"] for c in cand} | again
            cand += [c for c in sweep_candidates(S, again, res) if c["entry_id"] not in known]
            continue
        best = max(ok, key=lambda t: t["z"])
        add = next(c for c in cand if c["entry_id"] == best["entry_id"])
        print(f"Add {add['entry_id']} (z {best['z']:.1f}, dRwp {best['drwp']:+.3f}, {best['wt']:.2f} wt%"
              + (", single line" if best.get("single_line") else "") + ")")
        log.append(dict(round=rnd, action="add", entry_id=add["entry_id"], drwp=best["drwp"], z=best["z"]))
        model.append(add)
        cand = [c for c in cand if c["entry_id"] != add["entry_id"]]
    # Start phases were never put through the add-a-phase test: they must earn their place the
    # same way, here as the significance of each when removed from the converged model.
    # Every phase of the final model needs a supporting line of its own (start phases never
    # took the add test; later additions can cover a line).
    started = ({e["entry_id"] for e in S.resolve(start, alts)} | again) - keep
    while True:
        removal = removal_test(S, model, res)
        weak = [e for e in model if e["entry_id"] in started and removal.get(e["entry_id"])
                and removal[e["entry_id"]]["z"] < Z_ADD]
        why = {e["entry_id"]: "start phase fails the add-a-phase test" for e in weak}
        for e in model:
            rm = removal.get(e["entry_id"])
            if (e["entry_id"] not in keep and e not in weak and isinstance(rm, dict)
                    and no_own_line(rm["lines"])):
                weak.append(e)
                why[e["entry_id"]] = own_line_reason(polymorphs_in(S, e, model))
        if not weak:
            break
        drop = min(weak, key=lambda e: removal[e["entry_id"]]["z"])
        rz = removal[drop["entry_id"]]
        print(f"Drop {drop['entry_id']}: {why[drop['entry_id']]} (removal z {rz['z']:.1f}, dRwp {rz['drwp']:+.3f})")
        log.append(dict(round="end", action="eliminate", entry_id=drop["entry_id"],
                        reason=f"{why[drop['entry_id']]} (removal z {rz['z']:.1f}, dRwp {rz['drwp']:+.3f})"))
        eliminated.append(drop)
        started.discard(drop["entry_id"])
        model = [e for e in model if e is not drop]
        rnd += 1
        res, pr, r = full_run(S, model, f"m{rnd:02d}")
    final_res, final_pr = res, pr
    retest = test_candidates(S, model, eliminated, out_text(res), res, "retest", prefilter=False) if eliminated else []
    log += [dict(round="end", action="retest", **t) for t in retest]
    S.state["accept"] = dict(model=[e["entry_id"] for e in model],
                             model_stems=[e["stem"] for e in model], log=log,
                             final=dict(rwp=final_res["rwp"], gof=final_res["gof"], npar=final_res["npar"],
                                        limits=final_res["limits"], inp=final_res["inp"],
                                        phases=final_pr),
                             removal=removal, retest=retest)
    S.save()
    print(f"\nFinal model: {', '.join(e['entry_id'] for e in model)}  Rwp {final_res['rwp']:.3f}")
    write_report(S)


def test_candidates(S, model, cands, base_text, base_res, label, prefilter=True):
    """Trial refinement per candidate: added with coordinates and size fixed; its
    scale (weight percent) refines, and its cell within +-TRIAL_CELL_RANGE of its
    start (a real sample's cell is rarely the CIF's). Its cell and size start from
    the rank run's refined values when it was in that run. With prefilter, only
    candidates whose matched-filter z on the current residual reaches Z_TRIAL are
    run; the rest are logged as skipped. A trial qualifies at z >= Z_ADD (corrected
    significance against the model without it), WT_FLOOR wt% or more, line evidence
    acceptable (significance.lines_ok) and a supporting line of its own."""
    if not cands:
        return []
    skipped, pz = [], {}
    if prefilter:
        bfit = fit_of(base_res)
        if bfit is not None:
            zs = Prefilter(bfit, S.inst, base_res.get("npar")).z_entries(S.conn, cands)
            keep_c = [c for c in cands if zs[c["entry_id"]][0] is not None and zs[c["entry_id"]][0] >= Z_TRIAL]
            skipped = [dict(entry_id=c["entry_id"], prefilter_z=zs[c["entry_id"]][0], qualifies=False, skipped=True)
                       for c in cands if c not in keep_c]
            if skipped:
                print(f"  {label}: {len(skipped)} of {len(cands)} candidates show no sign in the residual "
                      f"(prefilter z < {Z_TRIAL:g}); not run")
            pz = {c["entry_id"]: zs[c["entry_id"]][0] for c in keep_c}
            cands = keep_c
    if not cands:
        return skipped
    rundir = S.out / "accept"
    base = rundir / f"{label}.inp"
    write_inp(base, base_text)
    r = S.runner(base)
    riet = topas_path(riet_of(base_text))          # the added phase joins the model's .riet
    rank = S.state.get("rank") or {}
    rank_out = out_text(dict(out=str(Path(rank["inp"]).with_suffix(".out")))) if rank.get("inp") else ""
    for c in cands:
        # start from the rank run's refined cell and size, if the candidate was in it
        blk = apply_values(phase_block(c, S.tmpl, riet), refined_values(rank_out, c["stem"]))
        r.add(c["entry_id"].replace("-", "_"),
              compose(append_phase(blk), trial_form(c["stem"], TRIAL_CELL_RANGE)))
    res = run_and_check(r, label)
    bfit_run = fit_of(res["base"])
    out = []
    for c in cands:
        v = res[c["entry_id"].replace("-", "_")]
        if v.get("error") or v.get("rwp") is None or res["base"].get("rwp") is None:
            out.append(dict(entry_id=c["entry_id"], qualifies=False, error=v.get("error")))
            continue
        txt = out_text(v)
        pr = phase_results(txt, S.conn, S.tmpl)
        wt = (pr.get(c["stem"]) or {}).get("wt") or 0.0
        vis = line_visible(txt, c["stem"])
        drwp = v["rwp"] - res["base"]["rwp"]
        tfit = fit_of(v)
        ev = (phase_evidence(tfit, bfit_run, c["stem"], v.get("npar")) if tfit is not None and bfit_run is not None
              else dict(z=0.0, lines=dict(n_expected=0, supported=[], contradicted=[]), lod3=None, single_line=False))
        lines = ev["lines"]
        poly = polymorphs_in(S, c, model)
        q = ev["z"] >= Z_ADD and wt >= WT_FLOOR and lines_ok(lines) and not no_own_line(lines)
        row = dict(entry_id=c["entry_id"], drwp=round(drwp, 4), wt=round(wt, 3), z=ev["z"], lines=lines,
                   single_line=ev["single_line"], lod3=ev["lod3"], line=vis, qualifies=q)
        if poly:
            row["polymorph_of"] = poly
        if prefilter and c["entry_id"] in pz:
            row["prefilter_z"] = pz[c["entry_id"]]
        if c.get("sweep_z") is not None:
            row["sweep_z"] = c["sweep_z"]
        out.append(row)
        print(f"  {label} {c['entry_id']:<22} z {ev['z']:6.1f}  dRwp {drwp:+8.3f}  {wt:6.2f} wt%  "
              f"LOD3 {ev['lod3'] if ev['lod3'] is not None else '-'} wt%  lines {len(lines['supported'])} supported"
              + (f", {len(lines['contradicted'])} contradicted" if lines["contradicted"] else "")
              + f", {len(lines.get('own', []))} its own"
              + (f"; polymorph of {', '.join(poly)}" if poly else "")
              + f"  {'QUALIFIES' if q else ''}")
    return out + skipped


def removal_test(S, model, base_res, folder="accept", name="removal"):
    """Each final phase removed in turn: {entry_id: dict(z, drwp, lines, single_line, lod3)},
    the significance of the phase against the model without it (evidence for confidence)."""
    if len(model) < 2:
        return {}
    base_text = out_text(base_res)
    base = S.out / folder / f"{name}.inp"
    write_inp(base, base_text)
    r = S.runner(base)
    for e in model:
        r.add("rm_" + e["entry_id"], keep_phases([o["stem"] for o in model if o is not e]))
    res = run_and_check(r, "removal")
    wfit = fit_of(res["base"])
    out = {}
    for e in model:
        v = res["rm_" + e["entry_id"]]
        if v.get("rwp") is None or res["base"].get("rwp") is None:
            out[e["entry_id"]] = None
            continue
        wofit = fit_of(v)
        ev = (phase_evidence(wfit, wofit, e["stem"], res["base"].get("npar")) if wfit is not None and wofit is not None
              else dict(z=0.0, lines=dict(n_expected=0, supported=[], contradicted=[]), lod3=None, single_line=False))
        out[e["entry_id"]] = dict(z=ev["z"], drwp=round(v["rwp"] - res["base"]["rwp"], 4), lines=ev["lines"],
                                  single_line=ev["single_line"], lod3=ev["lod3"])
    return out


# ==========================================================================
# Report and job.json
# ==========================================================================
PLOT_SHOW = ["calc", "diff", "ticks", "sticks", "legend", "legend_ocd", "stats", "subs"]


def write_plot_settings(S: Session, final_riet: Path, model):
    """<stem>_best_rplot.json beside the final .riet, which topasaid_plotter.py loads with it: the
    refined phases drawn as sticks as well as hkl ticks, and the PXRD library list preloaded with
    the final phases' entries then the other shortlist representatives, none drawn until ticked
    (none ticked, none highlighted: lib_pos 0). Only search-match writes this file, so plain
    Rietveld plots keep the plotter's defaults."""
    others = [s["representative"]["entry_id"] for s in S.screen["shortlist"]
              if s["representative"]["entry_id"] not in model]
    ids = list(model) + others
    st = {"show": PLOT_SHOW, "lib_dir": str(Path(S.lib).resolve()), "lib_ids": "\n".join(ids),
          "lib_show": ["on"], "lib_mode": "both", "lib_on": [],
          "lib_pos": 0}
    path = final_riet.with_name(final_riet.stem + "_rplot.json")
    path.write_text(json.dumps(st, indent=1))
    return path


def weak_phase_lines(S: Session, acc):
    """Report section: the candidates of the last add-a-phase round that were not added,
    as possible (significant but failing another test), not detected (< LOD3 on this
    pattern) or not run (no sign in the residual); and the weak-phase sweep."""
    tests = [l for l in acc["log"] if l["action"] == "test" and isinstance(l["round"], int)]
    if not tests:
        return []
    last = max(l["round"] for l in tests)
    out = ["## Weak phases: tested and not added", "",
           f"Last add-a-phase round. z is the corrected significance (σ); LOD₃ the wt% at which the phase would "
           f"reach z = 3 on this pattern. Prefilter: matched filter of the library sticks on the residual, no TOPAS run.", ""]
    for l in sorted((l for l in tests if l["round"] == last and not l.get("qualifies")),
                    key=lambda l: -(l.get("z") if l.get("z") is not None else (l.get("prefilter_z") or -9) - 100)):
        e = S.entry(l["entry_id"])
        name = f"{l['entry_id']} {e.get('formula') or ''}"
        if l.get("skipped"):
            out.append(f"- {name}: not run, no sign in the residual (prefilter z {l.get('prefilter_z')})")
            continue
        if l.get("error"):
            out.append(f"- {name}: trial failed ({l['error']})")
            continue
        sup, con = l["lines"]["supported"], l["lines"]["contradicted"]
        why = []
        if l["z"] >= Z_ADD:
            if (l.get("wt") or 0) < WT_FLOOR:
                why.append(f"below {WT_FLOOR:g} wt%")
            if not sup:
                why.append("no supporting line")
            if con and 4 * len(con) > len(sup) - 1:
                why.append("contradicted at " + ", ".join(f"{x:.2f}" for x in con) + "°")
            if sup and no_own_line(l["lines"]):
                why.append(own_line_reason(l.get("polymorph_of")))
            out.append(f"- {name}: **possible**, z {l['z']:.1f}, {l['wt']} wt%, not added: {'; '.join(why)}")
        else:
            out.append(f"- {name}: not detected, z {l['z']:.1f} ({l['wt']} wt% refined)"
                       + (f"; detection limit on this pattern ≈ {l['lod3']:.1f} wt%" if l.get("lod3") else "")
                       + (f"; residual at its line(s) {', '.join(f'{x:.2f}' for x in sup)}° (one line is not "
                          "an identification)" if sup else ""))
    elim = {l["entry_id"]: l.get("reason") for l in acc["log"] if l["action"] == "eliminate"}
    for l in acc.get("retest") or []:
        e = S.entry(l["entry_id"])
        name = f"{l['entry_id']} {e.get('formula') or ''}"
        if l.get("z") is None:
            out.append(f"- {name}: eliminated ({elim.get(l['entry_id'])}); retest failed")
            continue
        sup = l["lines"]["supported"]
        out.append(f"- {name}: eliminated ({elim.get(l['entry_id'])}); at the end it "
                   + (f"still qualifies (z {l['z']:.1f}, {l['wt']} wt%"
                      + (f", one line at {sup[0]:.2f}°: **possible**, or another phase's line" if len(sup) == 1 else "")
                      + ")" if l.get("qualifies") else f"does not qualify (z {l['z']:.1f})"))
    sw = S.state.get("sweep") or {}
    if sw.get("note"):
        out += ["", f"Weak-phase sweep: {sw['note']}."]
    elif "hits" in sw:
        out += ["", f"Weak-phase sweep: {sw['n_scored']} library entries outside the shortlist scored on the rank "
                f"residual; {len(sw['hits'])} at z ≥ {Z_SWEEP:g}"
                + (": " + ", ".join(f"{h['entry_id']} (z {h['z']:.1f})" for h in sw["hits"]) if sw["hits"] else "")
                + "."]
    return out + [""]


def write_report(S: Session):
    """The report command: copy the best model to final/, and write the report and a job.json for the wizard."""
    acc = S.state.get("accept")
    if not acc or "final" not in acc:
        raise SystemExit("No completed accept run: run 'verify.py accept' first.")
    # the answer: a combination that beat the accept model (combos, choose_best), else the accept model
    best = S.state.get("best") or dict(acc, source="accept")
    best_c = dict(final=best["final"], removal=best["removal"], log=acc["log"])
    final_dir = S.out / "final"
    final_dir.mkdir(exist_ok=True)
    src = Path(best["final"]["inp"])
    final_inp = final_dir / f"{S.stem}_best.inp"
    out = read_topas_text(Path(src).with_suffix(".out"))
    write_inp(final_inp, out)
    final_riet = final_dir / f"{S.stem}_best.riet"
    if riet_of(out) and riet_of(out).exists():
        shutil.copyfile(riet_of(out), final_riet)
    phases, md = [], []
    for eid, stem in zip(best["model"], best["model_stems"]):
        e = S.entry(eid)
        conf = confidence(eid, stem, best_c)
        phases.append(dict(source="cif", path=topas_path(e["cif_path"], check=False), name=stem,
                           confidence="definite" if conf == "High" else "maybe"))
        p = best["final"]["phases"].get(stem, {})
        slot = slot_of_entry(S, eid)
        alts = ", ".join([m["entry_id"] for m in ([slot["representative"]] + slot["alternatives"] if slot else [])
                          if m["entry_id"] != eid][:6]) or "-"
        rm = best["removal"].get(eid)
        if isinstance(rm, dict):
            ev = f"z {rm['z']:.1f} (dRwp {rm['drwp']:+.2f})"
            sup = rm["lines"]["supported"]
            lines_txt = (f"{len(sup)}" + (f" ({', '.join(f'{x:.2f}' for x in sup[:4])}°)" if sup else "")
                         + ("; none its own" if sup and no_own_line(rm["lines"]) else "")
                         + (f"; {len(rm['lines']['contradicted'])} contradicted" if rm["lines"]["contradicted"] else ""))
        else:
            ev, lines_txt = ("-" if rm is None else f"dRwp {rm:+.2f}"), "-"
        lab = S.conn.execute("SELECT label FROM entries WHERE entry_id = ?", (eid,)).fetchone()
        shown = (lab["label"] if lab and lab["label"] else e.get("formula")) or ""
        md.append(f"| {eid} | {shown} | {p.get('wt') or 0:.1f} | {conf} | {ev} | {lines_txt} | "
                  f"{100 * (p.get('drift') or 0):.2f} | {'%.0f' % p['size'] if p.get('size') else '-'} | {alts} |")
    job = {"schema": 2, "workflows": ["rietveld"], "mode": "create_and_run",
           "created": datetime.now().isoformat(timespec="seconds"),
           "out": topas_path(final_dir / f"{S.stem}_rietveld.inp", check=False),
           "data": topas_path(S.data, check=False), "data_mode": "file", "rules": "quantitative",
           "instrument": S.inst["name"], "radiation_kind": "cw", "phases": phases}
    if not S.tmpl.provisional and S.tmpl.slits:
        job["variable_slits"] = S.tmpl.slits
    job_path = final_dir / f"{S.stem}_rietveld_job.json"
    job_path.write_text(json.dumps(job, indent=2))
    plot_settings = write_plot_settings(S, final_riet, best["model"])
    combos = S.state.get("combos") or []
    best_rwp = best["final"]["rwp"]
    # like for like: combinations are compared with the answer's Rwp on their own range
    chosen = best["name"] if best["source"] == "combos" else "accept"
    ref_row = next((c for c in combos if c["name"] == chosen and c.get("rwp") is not None), None)
    ref = ref_row["rwp"] if ref_row else best_rwp
    within = [c for c in combos if ref_row and c.get("rwp") is not None and c["name"] not in (chosen, "accept")
              and set(c["phases"]) != set(best["model"]) and pair_z(c, ref_row) < Z_ADD]
    rng = "full 2θ range" if best.get("full_range") else f"2θ ≤ {SCREEN_FINISH:g}°"
    how = (f"combination {best['combo']} from `verify.py combos`, better than the accept model on the same "
           f"range at z {best.get('reference_z', 0):.1f} (Rwp {best['reference_rwp'] - best_rwp:.3f} lower)"
           if best["source"] == "combos" else "the accept model")
    lines = [f"# Search-match report: {S.data.name}", "",
             f"Library {S.screen.get('screened_with') or S.lib}; instrument {S.inst['name']} (peak shape: {S.inst['peak_shape_source']}).",
             ("**Verification template is PROVISIONAL** (not yet made with /topasaid-build)." if S.tmpl.provisional else ""),
             ""]
    warn = list(S.screen.get("warnings") or []) + ([S.state["rank"]["alarm"]] if (S.state.get("rank") or {}).get("alarm") else [])
    if warn:
        lines += ["## Warnings", ""] + [f"- **{w}**" for w in warn] + [""]
    lines += [f"## Best combination (Rwp {best_rwp:.3f}, GoF {best['final']['gof']:.3f}; {rng})", "",
              f"Chosen: {how}.", "",
              "| entry | phase | wt% (indicative) | confidence | significance if removed | supporting lines | cell change % | size nm | alternatives |",
              "|---|---|---|---|---|---|---|---|---|"] + md + [
             "", f"Significance: z in σ against the model without the phase, corrected for serially correlated "
                 f"residuals. A phase needs z ≥ {Z_ADD:g} and a supporting line of its own; High confidence needs z ≥ {HIGH_Z:g} "
                 "and two supporting lines. A phase with one supporting line is *possible* (at most Medium).",
             "", f"Final .inp: {final_inp}",
             f"Final fit (opens in topasaid_plotter.py without the .inp): {final_riet}",
             f"Every run's .riet: the step folders (rank, accept, combos, po) in {S.out}", f"job.json for /topasaid-build: {job_path}",
             f"Plot settings (refined-phase sticks and hkl ticks, shortlist preloaded): {plot_settings}", ""]
    if within:
        lines += ["## Other combinations within the threshold", ""] + [
            f"- {', '.join(c['phases'])}: Rwp {c['rwp']:.3f}, z {pair_z(c, ref_row):.1f} from the answer "
            f"(answer on the same range: {ref:.3f})" for c in within] + [""]
    lines += ["## Decisions", ""] + [
        f"- {l['action']} {l.get('entry_id')}" + (f": z {l['z']:.1f}" if l.get("z") is not None else ":")
        + (f", dRwp {l['drwp']:+.3f}" if l.get("drwp") is not None else "")
        + (f", {l['wt']} wt%" if l.get("wt") is not None else "")
        + (f", LOD₃ {l['lod3']} wt%" if l.get("lod3") is not None else "")
        + (f", {len(l['lines']['supported'])} supporting line(s)" if l.get("lines") else "")
        + (f", {len(l['lines']['contradicted'])} contradicted" if l.get("lines") and l["lines"]["contradicted"] else "")
        + (f" ({l['reason']})" if l.get("reason") else "")
        for l in acc["log"] if l["action"] in ("add", "eliminate", "retest", "replace")
        or l.get("qualifies") is False and l.get("drwp") is not None]
    lines += [""] + weak_phase_lines(S, acc)
    lines += ["", "## Unexplained and unmodelled", ""]
    resid = residual_hump(Path(best["final"]["inp"]).with_suffix(".out"))
    if resid:
        lines.append(f"- {resid}")
    sats = S.screen.get("satellites") or []
    if sats:
        lines.append("- Satellite lines (not counted): " + "; ".join(f"{s['pos']:.2f} {s['label']}" for s in sats))
    un = S.screen.get("unexplained_after_screen") or []
    frac = S.screen.get("unexplained_area_fraction")
    lines.append(f"- Peaks unexplained after the screen: {len(un)}"
                 + (f" ({100 * frac:.0f}% of the peak area)" if frac is not None else "")
                 + (": " + ", ".join(f"{u['pos']:.2f}" for u in un) + " °2θ" if un else ""))
    if S.screen.get("wide_pass"):
        lines.append(f"- Screen: {S.screen['wide_pass']}")
    if S.screen.get("quick"):
        lines.append("- Screen: quick screen: only the entries an approximate score ranked "
                     "highest were scored (the same picks as the full screen in tests)")
    ci = S.screen.get("cubic_index")
    if ci:
        lines.append(f"- The unexplained peaks index as cubic {ci['lattice']}, a = {ci['a']:.4f} Å "
                     f"({ci['n_indexed']} of the {ci['n_peaks']} strongest)")
    elif S.screen.get("warnings"):
        lines.append("- The unexplained peaks do not index as cubic: index them with topas-inp-writer's indexing workflow")
    if S.screen.get("analogues"):
        lines += ["", "## Structure-type analogues (other chemistry; suggestions only)", "",
                  "Library entries outside the given elements that match the unexplained peaks with a "
                  "free cell: substitute the elements in the CIF and import it (`import_cifs.py`), or try "
                  "one as a stand-in with `verify.py combos --combo ID,...`.", ""] + [
            f"- {a['entry_id']} {a['formula']} {a['sg'] or ''}: score {a['score']:.3f}"
            + (f" ({'; '.join(a['flags'])})" if a["flags"] else "") for a in S.screen["analogues"]]
    if S.screen.get("excluded"):
        lines += ["", "## Exclusions", ""] + [f"- {e['entry_id']} {e.get('formula') or ''}: {e['reason']}"
                                              for e in S.screen["excluded"]]
    rep = S.out / f"{S.stem}_report.md"
    rep.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Report: {rep}\njob.json: {job_path}")


def main(argv=None):
    """The command line: rank, combos, po, accept or report."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("rank", "combos", "po", "accept", "report"):
        p = sub.add_parser(name)
        p.add_argument("screen")
        p.add_argument("--alt", action="append", default=[], help="SLOT=ENTRY_ID")
        p.add_argument("--template", help="verification template (default templates/verify_template.inp)")
        p.add_argument("--download", action="store_true", help="a screen made with a compressed library: get from COD the "
                       "structures that are not on this computer (ask the user first)")
    sub.choices["rank"].add_argument("--top", type=int, default=20)
    sub.choices["combos"].add_argument("--combo", action="append", required=True)
    sub.choices["combos"].add_argument("--full-range", action="store_true")
    sub.choices["combos"].add_argument("--po", action="append", default=[],
                                       help="ENTRY='h k l': March-Dollase PO (from the po command) on that phase")
    sub.choices["po"].add_argument("--model", required=True)
    sub.choices["po"].add_argument("--phase", required=True)
    sub.choices["accept"].add_argument("--start", required=True)
    sub.choices["accept"].add_argument("--keep", nargs="*")
    sub.choices["accept"].add_argument("--eliminate", nargs="*")
    a = ap.parse_args(argv)
    S = Session(a.screen, a.template, a.download)
    alts = {int(k): v for k, v in (x.split("=", 1) for x in a.alt)}
    if a.cmd == "rank":
        cmd_rank(S, a.top)
    elif a.cmd == "combos":
        cmd_combos(S, a.combo, alts, a.full_range, a.po)
    elif a.cmd == "po":
        cmd_po(S, a.model, a.phase, alts)
    elif a.cmd == "accept":
        cmd_accept(S, a.start, alts, a.keep, a.eliminate)
    elif a.cmd == "report":
        write_report(S)


if __name__ == "__main__":
    main()
