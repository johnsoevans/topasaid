#!/usr/bin/env python
"""
large_set.py -- identify and refine a large set of patterns: cluster, identify a few of each cluster, refine them all.

    large_set.py cluster  PATTERNS --out DIR --elements Zn O Al ... [--lib LIB] [--instrument "NAME"] [--slits ...] ...
    large_set.py identify DIR [--download] [--on-doubt ask|keep|drop] [--keep NAME=ID ...] [--eliminate NAME=ID ...]
    large_set.py nmf      DIR [--k N]            (a check on the phase list; can be left out)
    large_set.py refine   DIR [--only NAME ...]
    large_set.py report   DIR

PATTERNS: files, one folder, or --list FILE: .xy, .xye or .raw (one range a file). LIB: a full
library or a compressed one. A compressed one has no structures: identify puts those on the shortlists in a small full
library, DIR/library (structures.py), from the library's cif.zip if there is one, else from COD with --download. The options describe the patterns as in scoring.py and hold for the whole set; cluster writes them to
DIR/set.json, where the other steps read them. The rules are in references/large-sets.md.

cluster   topas-inp-writer's cluster_patterns.py; then the patterns to identify (picks.txt): the most and the
          least typical of each cluster, so every pattern that joins none too. No TOPAS.
identify  search-match of each: the screen (scoring.py), the phases it picked refined together, then verify.py's
          accept. When accept's elimination criteria disagree on a phase, the question is noted, the other patterns go
          on, and all the questions are listed at the end: answer them with --keep and --eliminate (only those patterns
          run again). --on-doubt keep or drop answers every question the same way, without asking.
nmf       does an NMF component match none of the structures found? No TOPAS.
refine    every pattern with its cluster's phases, one entry of each structure (alike). Phases under WT_FLOOR wt%
          or Z_ADD sigma, with no line of their own or smeared out are dropped, the weakest first, one at a time. Then
          the residual is looked at with every other structure found in the set: one at Z_LOOK sigma is tried,
          and kept by the same rules. A phase dropped from nearly all of a cluster's first patterns (EARLY, NEARLY) is
          left off the starting list of the rest; the residual can still bring it back.
report    DIR/large_set_report.md and large_set_results.txt (one row a pattern).

Each step skips what is done, so any of them can be stopped (Ctrl+C) and started again; a pattern that failed is
tried again. TOPAS runs one job at a time: start no other meanwhile.
"""
from __future__ import annotations

import argparse
import contextlib
import json
import os
import re
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

import smcommon as sm

WT_FLOOR, Z_ADD = sm.threshold("WT_FLOOR"), sm.threshold("Z_ADD")
Z_LOOK = sm.threshold("Z_LOOK")
SET_GOF = sm.threshold("SET_GOF")
ALIKE = sm.threshold("ALIKE")
ENTRY_WT = sm.threshold("ENTRY_WT")
EARLY, NEARLY = sm.threshold("EARLY"), sm.threshold("NEARLY")
MOST_DOUBTS = 20            # questions answered for one pattern (--on-doubt) before it is given up
KINDS = (".xy", ".xye", ".raw")
SCREEN_KEYS = ("elements", "require", "chemistry", "sample_t", "instrument", "slits", "wavelength")


# --------------------------------------------------------------------------
# The set
# --------------------------------------------------------------------------
def write_json(path, data):
    """Written whole or not at all, so that a stopped run leaves a file that can be read."""
    tmp = Path(path).with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=1), encoding="utf-8")
    os.replace(tmp, path)


def read_json(path, default=None):
    """The file's contents; default when there is none."""
    return json.loads(Path(path).read_text(encoding="utf-8")) if Path(path).exists() else default


class Set:
    """The work folder: its options and patterns (set.json), and where each step's results are."""
    def __init__(self, folder):
        self.dir = Path(folder).resolve()
        self.opt = read_json(self.dir / "set.json")
        if self.opt is None:
            raise SystemExit(f"{self.dir} has no set.json: run 'large_set.py cluster' first.")
        self.patterns = {n: Path(p) for n, p in self.opt["patterns"].items()}
        self.ids = self.dir / "ids"

    def clusters(self):
        """{pattern: its cluster}, {cluster: the patterns to identify}."""
        lines = (self.dir / "clusters/cluster_results.txt").read_text(encoding="utf-8").splitlines()
        rows = [ln.split() for ln in lines if not ln.startswith("#")]
        o, c = rows[0].index("order"), rows[0].index("cluster")
        names = list(self.patterns)
        ident = {}
        for ln in (self.dir / "picks.txt").read_text(encoding="utf-8").splitlines():
            ident.setdefault(int(ln.split()[0]), []).append(ln.split()[1])
        return {names[int(r[o]) - 1]: int(r[c]) for r in rows[1:]}, ident

    def picks(self):
        """The patterns to identify, in order."""
        return [n for pats in self.clusters()[1].values() for n in pats]

    def screen_file(self, name):
        """The pattern's screen, or None."""
        return next(iter((self.dir / "search" / name).glob("*_screen.json")), None)

    def session(self, name=None):
        """verify.py's Session on a pattern's screen; without a name, any one: the library, instrument and template."""
        import verify
        f = self.screen_file(name) if name else min((self.dir / "search").glob("*/*_screen.json"), default=None)
        if f is None:
            raise SystemExit("No pattern has been screened: run 'large_set.py identify' first.")
        S = verify.Session(f, self.opt.get("template"), bool(self.opt.get("download")))
        S.keep_library = True
        return S

    def identified(self):
        """{pattern: its identification} of those finished; stops while any is missing or in doubt."""
        got = {n: read_json(self.ids / f"{n}.json", {}) for n in self.picks()}
        for what, bad in (("not identified yet", [n for n, d in got.items() if not d.get("phases") and not d.get("doubt")]),
                          ("waiting for an answer", [n for n, d in got.items() if d.get("doubt")])):
            if bad:
                print(f"{len(bad)} patterns {what}: {', '.join(bad[:10])}{' ...' if len(bad) > 10 else ''}")
        if any(d.get("doubt") for d in got.values()):
            raise SystemExit("Answer the questions first (large_set.py identify lists them).")
        got = {n: d for n, d in got.items() if d.get("phases")}
        if not got:
            raise SystemExit("Nothing is identified: run 'large_set.py identify' first.")
        return got


def pattern_names(paths):
    """{name: path}: each file's stem without characters TOPAS or a list would trip on, told apart (by the
    folder, else a number) when two files share one."""
    clean = lambda s: re.sub(r"[^\w\-]+", "_", s.replace(".", "p")).strip("_") or "pattern"        # noqa: E731
    stems = [clean(Path(p).stem) for p in paths]
    out, taken = {}, set()
    for p, s in zip(paths, stems):
        if sum(s.lower() == t.lower() for t in stems) > 1:
            s = f"{clean(Path(p).resolve().parent.name)}_{s}"
        n, k = s, 2
        while n.lower() in taken:                       # (Windows file names: capitals do not count)
            n, k = f"{s}_{k}", k + 1
        taken.add(n.lower())
        out[n] = str(Path(p).resolve())
    return out


def cmd_cluster(a):
    """Write set.json, cluster the patterns and choose those to identify."""
    import nmf_patterns as nm                                # topas-inp-writer
    if a.list:
        paths = [f for f, _ in nm.read_list(a.list)]
    elif len(a.patterns) == 1 and Path(a.patterns[0]).is_dir():
        paths = sorted((str(p) for p in Path(a.patterns[0]).iterdir()), key=lambda p: nm.natural_key(Path(p).name))
        paths = [p for p in paths if p.lower().endswith(KINDS)]
    else:
        paths = a.patterns
    missing = [p for p in paths if not Path(p).is_file()]
    other = [p for p in paths if not str(p).lower().endswith(KINDS)]
    if missing or other:
        raise SystemExit(f"{'Not found' if missing else 'Not .xy, .xye or .raw'}: {', '.join(map(str, (missing or other)[:5]))}")
    if len(paths) < 3:
        raise SystemExit("Give three or more patterns: files, one folder, or --list FILE.")
    if not a.elements and not a.chemistry:
        raise SystemExit("Give the chemistry: --elements or --chemistry (ask the user, as for a single pattern).")
    lib = sm.lib_dir(a.lib, work=False, saved=True)
    try:
        print(f"Library: {' ('.join(sm.PC.resolve(lib))})")
    except ValueError as e:
        raise SystemExit(f"No library: {e}")
    out = Path(a.out).resolve()
    new = dict(patterns=pattern_names(paths), library=str(lib), no_organic=a.no_organic, leave_out=sorted(sm.read_ids(a.leave_out)),
               template=str(Path(a.template).resolve()) if a.template else None, **{k: getattr(a, k) for k in SCREEN_KEYS})
    sm.load_instrument(a.instrument, a.slits, a.wavelength)        # a wrong name stops here
    old = read_json(out / "set.json")
    if old and {k: v for k, v in old.items() if k not in ("made", "download")} != new:
        raise SystemExit(f"{out} holds another set, or this one with other options: use a new --out folder.")
    if (out / "ids").exists():
        raise SystemExit(f"{out} has identifications already; clustering again could change which patterns are needed. "
                         "Use a new --out folder.")
    out.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, str(sm.TIW_SCRIPTS / "cluster_patterns.py"), "--out", str(out / "clusters"), "--shifts", a.shifts,
           "--geometry", a.geometry]
    cmd += (["--cut", str(a.cut)] if a.cut else []) + (["--x", *map(str, a.x)] if a.x else [])
    # by a list, as a long command line fails; a list cannot hold a path with a space, a folder can
    if not any(" " in p for p in new["patterns"].values()):
        (out / "patterns.list").write_text("\n".join(new["patterns"].values()) + "\n", encoding="utf-8")
        cmd += ["--list", str(out / "patterns.list")]
    elif len(a.patterns) == 1 and Path(a.patterns[0]).is_dir():
        cmd += [a.patterns[0]]
    else:
        cmd += list(new["patterns"].values())
    if subprocess.run(cmd).returncode:
        raise SystemExit("clustering failed (see above)")
    write_json(out / "set.json", dict(new, made=time.strftime("%Y-%m-%d %H:%M")))
    S = Set(out)
    lines = [ln.split() for ln in (out / "clusters/cluster_results.txt").read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]
    col = {k: i for i, k in enumerate(lines[0])}
    if len(lines) - 1 != len(S.patterns):
        (out / "set.json").unlink()
        raise SystemExit(f"{len(S.patterns)} files gave {len(lines) - 1} patterns: a file with several ranges must be split into "
                         "one file a range, and a folder must hold no .riet files.")
    names, groups = list(S.patterns), {}
    for r in lines[1:]:
        groups.setdefault(int(r[col["cluster"]]), []).append((float(r[col["distance"]]), names[int(r[col["order"]]) - 1]))
    picks = []
    for k, m in sorted(groups.items()):
        m.sort()
        picks.append(f"{k} {m[0][1]} typical")
        if len(m) > 1:
            picks.append(f"{k} {m[-1][1]} least")
    (out / "picks.txt").write_text("\n".join(picks) + "\n", encoding="utf-8")
    print(f"\n{len(names)} patterns, {len(groups)} clusters: {len(picks)} patterns to identify, at about a minute or two each "
          f"(picks.txt). Next: large_set.py identify \"{out}\"")


# --------------------------------------------------------------------------
# Identify
# --------------------------------------------------------------------------
def topas_busy(error):
    """Stop the whole step when TOPAS is taken: every other pattern would fail the same way."""
    if "single instance" in str(error).lower() or "single-instance" in str(error).lower():
        raise SystemExit("Another TOPAS job is running (TOPAS runs one at a time): wait for it, then start this step again.")


def identify_one(S, on_doubt, keep, drop):
    """The TOPAS stage for one screened pattern: verify.py's accept, started from the phases the screen picked, not from
    its all-phase rank run: they are refined together, and accept's weak-phase sweep looks at that run's residual.
    keep, drop: entry ids, the answers given. Returns the record for ids/<name>.json."""
    import verify
    slots = [str(s["slot"]) for s in S.screen["shortlist"] if s["round"]]
    if not slots:
        return dict(error="the screen picked no phase")
    first = verify.full_run(S, S.resolve(",".join(slots)), "picked")[0]
    S.state["rank"] = dict(inp=first["inp"], npar=first["npar"], rwp=first["rwp"], start=slots[0])
    keep, drop, asked = list(keep), list(drop), []
    for _ in range(MOST_DOUBTS):
        verify.cmd_accept(S, ",".join(slots), {}, keep, drop)
        a = S.state["accept"]
        need = a.get("decision_needed")
        if not need:
            ph = {v["entry_id"]: v for v in a["final"]["phases"].values()}
            return dict(rwp=a["final"]["rwp"], gof=a["final"]["gof"], kept=keep, dropped=drop, dropped_on_doubt=asked if on_doubt == "drop" else [],
                        phases=[dict(id=i, formula=S.entry(i).get("formula"), stem=S.entry(i)["stem"], wt=ph[i]["wt"], size=ph[i]["size"],
                                     z=((a["removal"] or {}).get(i) or {}).get("z")) for i in a["model"]])
        e = need["entry_id"]
        if on_doubt == "ask":
            stem = S.entry(e)["stem"]
            wt = next((v.get("wt") for v in (verify.phase_results(p.read_text(errors="replace"), S.conn, S.tmpl).get(stem) or {}
                                             for p in sorted((S.out / "accept").glob("v_m*_base.out"), key=os.path.getmtime)[-1:])), None)
            return dict(doubt=dict(need, formula=S.entry(e).get("formula"), wt=wt), kept=keep, dropped=drop)
        (keep if on_doubt == "keep" else drop).append(e)
        asked.append(e)
    return dict(error=f"more than {MOST_DOUBTS} doubtful phases: identify it by hand (verify.py)")


def cmd_identify(a):
    """Screen and identify the picked patterns; list the open questions."""
    import scoring
    T = Set(a.dir)
    T.ids.mkdir(exist_ok=True)
    if a.download and not T.opt.get("download"):
        T.opt["download"] = True
        write_json(T.dir / "set.json", T.opt)
    answers = {}
    for what, given in (("keep", a.keep), ("drop", a.eliminate)):
        for s in given:
            n, _, e = s.partition("=")
            if n not in T.picks() or not e:
                raise SystemExit(f"{s}: give NAME=ENTRY_ID, NAME one of the patterns identified (picks.txt)")
            answers.setdefault(n, dict(keep=[], drop=[]))[what].append(e)
    todo = []
    for n in T.picks():
        d = read_json(T.ids / f"{n}.json", {})
        if n in answers or not d.get("phases") and not (d.get("doubt") and a.on_doubt == "ask"):
            todo.append(n)
    o = T.opt
    print(f"{len(T.picks())} patterns to identify, {len(todo)} left", flush=True)
    try:
        for n in todo:                                       # all the screens first: they keep the library and the workers
            if T.screen_file(n):
                continue
            t = time.time()
            rep = scoring.screen(T.patterns[n], o["library"], out=T.dir / "search" / n, echo=False, keep_workers=True, quick=None,
                                 leave_out=o["leave_out"], no_organic=o["no_organic"], keep_library=True, analogues=False,
                                 **{k: o[k] for k in SCREEN_KEYS})
            got = [s["representative"] for s in rep["shortlist"] if s["round"]]
            print(f"{n} screen {time.time() - t:.0f} s, {rep['n_candidates']} candidates, unexplained {100 * rep['unexplained_area_fraction']:.0f}%: "
                  + ", ".join(f"{r['entry_id']} {(r['formula'] or '').replace(' ', '')}" for r in got), flush=True)
            for w in rep["warnings"]:
                print(f"  WARNING: {w}", flush=True)
    finally:
        scoring.close_workers()
    import structures
    structures.prepare([f for n in T.picks() if (f := T.screen_file(n))], T.dir / "library", bool(o.get("download")),
                       f"large_set.py identify \"{T.dir}\" --download")
    for k, n in enumerate(todo, 1):
        t, was = time.time(), read_json(T.ids / f"{n}.json", {})
        ans = answers.get(n, dict(keep=[], drop=[]))
        keep = [e for e in was.get("kept", []) if e not in ans["drop"]] + ans["keep"]
        drop = [e for e in was.get("dropped", []) if e not in ans["keep"]] + ans["drop"]
        with open(T.ids / f"{n}.log", "w", encoding="utf-8") as fh, contextlib.redirect_stdout(fh):
            try:
                got = identify_one(T.session(n), a.on_doubt, keep, drop)
            except (SystemExit, Exception) as e:             # noqa: BLE001 - noted, and on to the next
                got = dict(error=f"{type(e).__name__}: {e}")
        if got.get("error"):
            topas_busy(got["error"])
        got = dict(name=n, **got, seconds=round(time.time() - t, 1))
        write_json(T.ids / f"{n}.json", got)
        print(f"{k}/{len(todo)} {n} {got['seconds']:.0f} s  " + (got.get("error") or (f"IN DOUBT: {got['doubt']['entry_id']}" if got.get("doubt") else
              f"GoF {got['gof']:.2f}  " + ", ".join(f"{(p['formula'] or '').replace(' ', '')} {p['wt']:.1f}" for p in got["phases"]))), flush=True)
    recs = [read_json(T.ids / f"{n}.json", {}) for n in T.picks()]
    bad, doubts = [d for d in recs if d.get("error")], [d for d in recs if d.get("doubt")]
    print(f"\n{sum(bool(d.get('phases')) for d in recs)} of {len(recs)} identified"
          + (f"; FAILED: " + "; ".join(f"{d['name']} ({d['error'][:80]})" for d in bad) if bad else ""))
    if doubts:
        print(f"{len(doubts)} questions for the user; each phase is refined as doubtful, and only they can say if it is plausible:")
        for d in doubts:
            q = d["doubt"]
            print(f"  {d['name']}: {q['entry_id']} {q['formula'] or ''}" + (f", {q['wt']:.1f} wt%" if q.get("wt") is not None else "") + f": {q['reason']}")
        print("Answer them all in one command: large_set.py identify DIR --keep NAME=ID ... --eliminate NAME=ID ...")
    elif not bad:
        print(f"Next: large_set.py refine \"{T.dir}\"   (nmf first, for a check on the phase list)")


# --------------------------------------------------------------------------
# The structures found
# --------------------------------------------------------------------------
def kind(conn, eid):
    """An entry's elements and space group, for the results."""
    r = conn.execute("SELECT formula, sg FROM entries WHERE entry_id = ?", (eid,)).fetchone()
    return " ".join(sorted(sm.parse_formula(r["formula"]))) + " | " + (r["sg"] or "").replace(" ", "").split(":")[0]


def profile(S, eid, memo={}):
    """sqrt of an entry's pattern on a ln d scale (d 1.2-6.0 A and 40 steps each side), peaks 0.4% wide: there a
    change of cell is a shift, one step 0.05%."""
    import significance as sg
    if eid not in memo:
        d, rel = sg.entry_peaks(S.conn, [eid], S.inst)[eid]
        lo, n = np.log(1.2) - 0.02, int(round((np.log(6.0) - np.log(1.2) + 0.04) / 0.0005))
        j = np.rint((np.log(d) - lo) / 0.0005).astype(int)
        ok = (j >= 0) & (j < n)
        memo[eid] = np.sqrt(np.convolve(np.bincount(j[ok], weights=rel[ok], minlength=n), np.exp(-(np.arange(-20, 21) / 5) ** 2), "same"))
    return memo[eid]


def alike(S, a, b, memo={}):
    """How well two entries' simulated patterns correlate, the best of cells up to 2% apart: at ALIKE they are taken
    as one structure."""
    if (a, b) not in memo:
        one, two = profile(S, a), profile(S, b)
        n = len(one)
        memo[a, b] = memo[b, a] = max(float(np.corrcoef(one[40:n - 40], two[40 + s:n - 40 + s])[0, 1]) for s in range(-40, 41))
    return memo[a, b]


def structures(T, S):
    """({cluster: entry ids to refine with}, [the entry of each structure found], {pattern: phases set aside}).
    Of entries alike, one from a pattern with ENTRY_WT wt% or more of it is used if any has, then that of the best fit; a
    pattern identified with GoF above SET_GOF lends its cluster no entry of its own if another is alike. Phases with no line of their own are set aside for a person."""
    ids, ident = T.identified(), T.clusters()[1]
    cl = {p: c for c, pats in ident.items() for p in pats}
    phases, every, aside = {}, [], {}
    removal = {p: read_json(next((T.dir / "search" / p).glob("*_verify.json")))["accept"]["removal"] or {} for p in ids}
    found = [(p, ph) for p in sorted(ids, key=lambda p: ids[p]["gof"]) for ph in ids[p]["phases"]]
    for p, ph in sorted(found, key=lambda v: v[1]["wt"] < ENTRY_WT):
        gone = removal[p].get(ph["id"])
        if gone and not gone["lines"]["own"]:
            aside.setdefault(p, []).append(dict(id=ph["id"], kind=kind(S.conn, ph["id"]), wt=ph["wt"], z=ph["z"]))
            continue
        same = next((i for i in every if alike(S, ph["id"], i) >= ALIKE), None)
        if same is None:
            every.append(ph["id"])
        use = same if same and ids[p]["gof"] > SET_GOF else ph["id"]
        here = phases.setdefault(cl[p], [])
        if all(alike(S, use, i) < ALIKE for i in here):
            here.append(use)
    return phases, every, aside


# --------------------------------------------------------------------------
# Refine
# --------------------------------------------------------------------------
def refine_with(T, S, name, ents, tag):
    """(result row, {entry id: (wt, z, own lines, smeared out)}, fit) of the pattern with these phases: verify.py's
    model, the atoms fixed, to SCREEN_FINISH."""
    import models
    import significance as sg
    import verify
    base = models.build_model(S.tmpl, T.patterns[name], ents, T.dir / "refine" / name, tag, S.conn, S.inst["wavelength"])
    r = S.runner(base).run()[0]
    if r.get("error"):
        raise RuntimeError(r["error"])
    fit = verify.fit_of(r)
    st = sg.fit_stats(fit, r.get("npar"))
    dec = verify.eliminations(verify.phase_results(verify.out_text(r), S.conn, S.tmpl))
    got = {}
    for ph in fit.phases:
        e = next(e for e in ents if e["stem"] == ph.name)
        lim = sg.lod3(fit.w, ph.y, st["s2"], ph.wt)
        other = sum((p.y for p in fit.phases if p is not ph), 0 * fit.x)
        own = sg.line_support(fit.x, fit.w, fit.yobs - fit.ycalc + ph.y, ph.y, st["s2"], other)["own"]
        got[e["entry_id"]] = (ph.wt or 0.0, 3 * ph.wt / lim if lim else 0.0, len(own),
                              dec.get(ph.name, "").startswith(("eliminate", "ask: cell drift")))
    return r, got, fit


def refine_one(T, S, name, ents, others):
    """One pattern: refined with ents, weak phases dropped, its residual searched for the structures in others."""
    import significance as sg
    n_runs, dropped, added = 0, [], []

    def settle(ents, tag):
        nonlocal n_runs
        while True:
            r, got, fit = refine_with(T, S, name, ents, f"{tag}{n_runs}")
            n_runs += 1
            weak = [e for e in ents if got[e["entry_id"]][0] < WT_FLOOR or got[e["entry_id"]][1] < Z_ADD
                    or not got[e["entry_id"]][2] or got[e["entry_id"]][3]]
            if not weak or len(ents) == 1:
                return ents, r, got, fit
            worst = min(weak, key=lambda e: got[e["entry_id"]][1])
            dropped.append(worst["entry_id"])
            ents = [e for e in ents if e is not worst]

    ents, r, got, fit = settle(ents, "c")
    look = {}
    for _ in range(3):
        cand = [e for e in others if e["entry_id"] not in added and all(alike(S, e["entry_id"], h["entry_id"]) < ALIKE for h in ents)]
        zs = sg.Prefilter(fit, S.inst, r.get("npar")).z_entries(S.conn, cand)
        z, best = max(((zs[e["entry_id"]][0] or 0, e["entry_id"]) for e in cand), default=(0, None))
        look = look or {"z": z, "entry": best}
        if z < Z_LOOK:
            break
        added.append(best)
        ents, r, got, fit = settle(ents + [next(e for e in cand if e["entry_id"] == best)], "a")
    return dict(name=name, rwp=r["rwp"], gof=r["gof"], runs=n_runs, dropped=dropped, added=[i for i in added if i in got],
                phases=[dict(id=i, kind=kind(S.conn, i), wt=round(w, 3), z=round(z, 1), own=o) for i, (w, z, o, _) in got.items()],
                look=look, riet=Path(r["out"]).with_suffix(".riet").name)


def usual(S, ents, others, done):
    """(starting phases, structures to look for in the residual, ids left off) for a cluster's next pattern; done:
    its results so far."""
    first = done[:EARLY]
    gone = [e for e in ents if sum(e["entry_id"] in r["dropped"] and all(p["id"] != e["entry_id"] for p in r["phases"]) for r in first) >= NEARLY] \
        if len(first) == EARLY else []
    if not gone or len(gone) == len(ents):
        return ents, others, []
    # looked for with the cluster's own entry of it, not another of the same structure
    look = gone + [o for o in others if all(alike(S, o["entry_id"], g["entry_id"]) < ALIKE for g in gone)]
    return [e for e in ents if e not in gone], look, [g["entry_id"] for g in gone]


def cmd_refine(a):
    """Refine every pattern."""
    T = Set(a.dir)
    S = T.session()
    phases, every, aside = structures(T, S)
    of = T.clusters()[0]
    start = dict(clusters={str(c): p for c, p in sorted(phases.items())}, structures=every)
    out, res = T.dir / "refine.json", {}
    if read_json(T.dir / "refine_start.json") == start:
        res = read_json(out, {})
    elif out.exists():
        print("The phases found have changed since the last refinement: every pattern is refined again.")
        os.replace(out, T.dir / "refine_before.json")
    write_json(T.dir / "refine_start.json", start)
    write_json(T.dir / "refine_set_aside.json", aside)
    names = list(T.patterns)
    if bad := [n for n in a.only or [] if n not in of]:
        raise SystemExit(f"not in the set: {', '.join(bad)}")
    order = [n for n in names if not a.only or n in a.only]
    left = [n for n in order if n not in res or res[n].get("error")]
    print(f"{len(every)} structures: " + "; ".join(kind(S.conn, i) for i in every))
    print(f"{len(order)} patterns, {len(left)} left", flush=True)
    others, done = [S.entry(e) for e in every], {}
    for n in order:
        c = of[n]
        if n not in left:
            done.setdefault(c, []).append(res[n])
            continue
        t = time.time()
        try:
            if not phases.get(c):
                raise RuntimeError(f"no phase was found for its cluster ({c}): identify it by hand")
            first, look, off = usual(S, [S.entry(e) for e in phases[c]], others, done.get(c, []))
            got = dict(refine_one(T, S, n, first, look), left_off=off)
            done.setdefault(c, []).append(got)
        except (Exception, SystemExit) as e:                 # noqa: BLE001 - noted, and on to the next
            topas_busy(e)
            got = dict(name=n, error=f"{type(e).__name__}: {e}")
        got.update(cluster=c, seconds=round(time.time() - t, 1))
        res[n] = got
        write_json(out, res)
        print(f"{n} cluster {c} {got['seconds']:.1f} s  " + (got.get("error") or f"GoF {got['gof']:.2f} " + ", ".join(
            f"{p['kind'].split(' |')[0].replace(' ', '')} {p['wt']:.1f}" for p in got["phases"])
            + (f"; dropped {len(got['dropped'])}" if got["dropped"] else "") + (f"; added {', '.join(got['added'])}" if got["added"] else "")), flush=True)
    bad = [n for n in order if res[n].get("error")]
    print(f"\n{len(order) - len(bad)} refined" + (f"; FAILED {len(bad)}: {', '.join(bad[:10])}" if bad else "")
          + f". Next: large_set.py report \"{T.dir}\"")


# --------------------------------------------------------------------------
# NMF check
# --------------------------------------------------------------------------
def cmd_nmf(a):
    """Each NMF component compared with the structures found: the best single one, and the best sum of them."""
    import cluster_patterns as C                             # topas-inp-writer
    import nmf_patterns as N
    from scipy.optimize import nnls
    T = Set(a.dir)
    S = T.session()
    found = structures(T, S)[1]
    prep = C.align(N.prepare(N.load_patterns([str(p) for p in T.patterns.values()])), "height")
    k = a.k or len(found) + 2
    W, H, err, _ = N.nmf(prep.Y, k, 3000, 1e-6, 45)
    u = np.log(1.2) - 0.02 + 0.0005 * np.arange(len(profile(S, found[0])))
    tth = 2 * np.degrees(np.arcsin(np.clip(S.inst["wavelength"] / 2 / np.exp(u), 0, 1)))
    inside = (tth > prep.x[0]) & (tth < prep.x[-1])
    lib = np.array([profile(S, i) for i in found])
    share = W.sum(0) / W.sum()
    lines, odd = [f"{len(found)} structures, {k} components, error {err:.1f}%"], 0
    for j in np.argsort(-share):
        y = np.sqrt(np.interp(tth, prep.x, H[j]))[inside]
        near = np.array([max((np.roll(p, s)[inside] for s in range(-10, 11)), key=lambda q: np.corrcoef(y, q)[0, 1]) for p in lib])
        one = [np.corrcoef(y, p)[0, 1] for p in near]
        both = np.corrcoef(y, np.sqrt(nnls((near ** 2).T, y ** 2)[0] @ near ** 2))[0, 1]
        b = int(np.argmax(one))
        odd += both < 0.7
        lines.append(f"  C{j + 1:<2} {100 * share[j]:4.1f}% of intensity, best {kind(S.conn, found[b]):<24} {one[b]:.2f}, sum of them {both:.2f}"
                     + ("   <- not explained" if both < 0.7 else ""))
    lines.append(f"{odd} components not explained" + (": a phase may be missing, or a false alarm (expect one or two)" if odd else ""))
    (T.dir / "nmf_check.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


# --------------------------------------------------------------------------
# Report
# --------------------------------------------------------------------------
def cmd_report(a):
    """large_set_report.md and large_set_results.txt."""
    T = Set(a.dir)
    res = read_json(T.dir / "refine.json")
    if not res:
        raise SystemExit("Nothing is refined: run 'large_set.py refine' first.")
    S = T.session()
    ids, (of, ident), o = T.identified(), T.clusters(), T.opt
    ok = {n: r for n, r in res.items() if not r.get("error")}
    label = {}
    for i in sorted({p["id"] for r in ok.values() for p in r["phases"]}):
        r = S.conn.execute("SELECT label, formula FROM entries WHERE entry_id = ?", (i,)).fetchone()
        label[i] = (r["label"] or r["formula"] or "").replace("|", "/")
    # one column for each structure, whichever entry of it a cluster used
    cols = []
    for i in sorted(label, key=lambda i: -sum(p["id"] == i for r in ok.values() for p in r["phases"])):
        same = next((c for c in cols if alike(S, i, c[0]) >= ALIKE), None)
        same.append(i) if same else cols.append([i])
    with open(T.dir / "large_set_results.txt", "w", encoding="utf-8") as fh:
        fh.write("# large_set.py report: wt% of each structure (nan: not found); the column's name is the entry most used\n")
        fh.write(" ".join(["order", "file", "cluster", "gof", "rwp", *(f"{c[0]}_wt" for c in cols)]) + "\n")
        for k, n in enumerate(T.patterns, 1):
            if n in ok:
                w = {p["id"]: p["wt"] for p in ok[n]["phases"]}
                fh.write(" ".join([str(k), n, str(of[n]), f"{ok[n]['gof']:.3f}", f"{ok[n]['rwp']:.3f}", *(
                    f"{sum(w[i] for i in c if i in w):.2f}" if any(i in w for i in c) else "nan" for c in cols)]) + "\n")
    head = [ln[2:] for ln in (T.dir / "clusters/cluster_results.txt").read_text(encoding="utf-8").splitlines() if ln.startswith("# cut")]
    gofs = sorted(r["gof"] for r in ok.values())
    changed = [n for n, r in ok.items() if r["added"]]
    organic = "left out" if o["no_organic"] else "searched"
    md = [f"# Large set: {len(T.patterns)} patterns", "",
          "The route was tested on simulated laboratory patterns only: take the results as a guide, and look at the fits.", "",
          f"- Library {o['library']}; organic entries {organic}" + (f"; {len(o['leave_out'])} named entries left out" if o["leave_out"] else "") + ".",
          f"- Chemistry: {' '.join(o['elements'] or []) or o['chemistry']}. Instrument {S.inst['name']}, {S.inst['slits']} slits.",
          f"- Clusters: {head[0] if head else len(ident)}.",
          f"- Identified by search-match: {len(ids)} of {len(T.picks())} patterns" + ("" if len(ids) == len(T.picks()) else
              " (not: " + ", ".join(n for n in T.picks() if n not in ids) + ")") + ".",
          f"- Refined: {len(ok)} of {len(T.patterns)}; median GoF {statistics.median(gofs):.2f}, above {SET_GOF:g}: {sum(g > SET_GOF for g in gofs)}."
          if gofs else "- Refined: none.",
          f"- Changed by the residual step: {len(changed)} patterns have a phase their cluster did not start with.", ""]
    md += ["## Clusters", "", "| Cluster | Patterns | Identified | Phases (patterns) | Median GoF |", "|---|---|---|---|---|"]
    for c in sorted(ident):
        rs = [ok[n] for n in of if of[n] == c and n in ok]
        n_ph = {}
        for r in rs:
            for p in r["phases"]:
                n_ph[p["id"]] = n_ph.get(p["id"], 0) + 1
        md.append(f"| {c} | {sum(v == c for v in of.values())} | {', '.join(ident[c])} | "
                  + ", ".join(f"{label[i]} `{i}` ({k})" for i, k in sorted(n_ph.items(), key=lambda v: -v[1]))
                  + f" | {statistics.median(r['gof'] for r in rs):.2f} |" if rs else f"| {c} | {sum(v == c for v in of.values())} | {', '.join(ident[c])} | - | - |")
    aside, drops = read_json(T.dir / "refine_set_aside.json", {}), [d for d in ids.values() if d.get("dropped") or d.get("kept")]
    md += ["", "## To look at", "", "GoF does not show which fits are wrong. Look for preferred orientation, an amorphous hump, and structures with nearly "
           "the same pattern.", ""]
    md += [f"- {n}: {p['kind']} `{p['id']}`, {p['wt']:.1f} wt%, set aside: no line of its own" for n, v in aside.items() for p in v]
    md += [f"- {d['name']}: doubtful phases " + "; ".join(f"{w} {', '.join(d[k])}" for w, k in (("kept", "kept"), ("dropped", "dropped")) if d.get(k)) for d in drops]
    md += [f"- {n}: added from the residual: " + ", ".join(f"{label[i]} `{i}`" for i in ok[n]["added"]) for n in changed[:50]]
    md += [f"- ... and {len(changed) - 50} more (refine.json)"] if len(changed) > 50 else []
    md += [f"- {n}: not refined: {r['error']}" for n, r in res.items() if r.get("error")]
    pairs = [(x[0], y[0], alike(S, x[0], y[0])) for i, x in enumerate(cols) for y in cols[:i]]
    md += [f"- nearly the same pattern ({v:.2f}): {label[x]} and {label[y]}" for x, y, v in pairs if v > ALIKE - 0.1]
    md += ["", "## Worst fits", "", "| Pattern | Cluster | GoF | Fit |", "|---|---|---|---|"]
    md += [f"| {r['name']} | {r['cluster']} | {r['gof']:.2f} | {T.dir / 'refine' / r['name'] / r['riet'] if r.get('riet') else ''} |"
           for r in sorted(ok.values(), key=lambda r: -r["gof"])[:15]]
    (T.dir / "large_set_report.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md[:11]))
    print(f"Report: {T.dir / 'large_set_report.md'}\nTable: {T.dir / 'large_set_results.txt'}")


def main(argv=None):
    """The command line: cluster, identify, nmf, refine or report."""
    for stream in (sys.stdout, sys.stderr):
        with contextlib.suppress(AttributeError, ValueError):
            stream.reconfigure(errors="replace")
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("cluster")
    p.add_argument("patterns", nargs="*", help="pattern files, or one folder")
    p.add_argument("--list", metavar="FILE", help="a file list (first word of each line a file)")
    p.add_argument("--out", required=True, help="the work folder (new)")
    p.add_argument("--lib", help="the library, full or compressed (default: as for scoring.py)")
    p.add_argument("--elements", nargs="*")
    p.add_argument("--require", nargs="*")
    p.add_argument("--chemistry", help="a query in the plotter's search syntax (with or instead of --elements)")
    p.add_argument("--no-organic", action="store_true", help="leave organic entries out of the search")
    p.add_argument("--leave-out", metavar="FILE", help="a file of entry ids not to search")
    p.add_argument("--sample-t", type=float, default=293.0)
    p.add_argument("--instrument", help="an entry of topas-inp-writer's instrument_descriptions.toml, or a .toml file")
    p.add_argument("--slits", choices=("fixed", "variable"))
    p.add_argument("--wavelength", type=float, help="λ in Å, for an instrument entry that needs one")
    p.add_argument("--template", help="verification template (default templates/verify_template.inp)")
    p.add_argument("--cut", type=float, help="cut the tree at this distance (default: the suggested cut)")
    p.add_argument("--shifts", choices=("none", "height", "zero"), default="height", help="shifts taken out before comparing")
    p.add_argument("--geometry", choices=("bb", "cap"), default="bb")
    p.add_argument("--x", nargs=2, type=float, metavar=("MIN", "MAX"), help="2theta range compared")
    p.set_defaults(run=cmd_cluster)
    p = sub.add_parser("identify")
    p.add_argument("dir")
    p.add_argument("--download", action="store_true",
                   help="get from COD the structures that are not on this computer (compressed library; ask the user first)")
    p.add_argument("--on-doubt", choices=("ask", "keep", "drop"), default="ask")
    p.add_argument("--keep", nargs="*", default=[], metavar="NAME=ID")
    p.add_argument("--eliminate", nargs="*", default=[], metavar="NAME=ID")
    p.set_defaults(run=cmd_identify)
    p = sub.add_parser("nmf")
    p.add_argument("dir")
    p.add_argument("--k", type=int, help="components (default: the number of structures found + 2)")
    p.set_defaults(run=cmd_nmf)
    p = sub.add_parser("refine")
    p.add_argument("dir")
    p.add_argument("--only", nargs="*", metavar="NAME")
    p.set_defaults(run=cmd_refine)
    p = sub.add_parser("report")
    p.add_argument("dir")
    p.set_defaults(run=cmd_report)
    a = ap.parse_args(argv)
    a.run(a)


if __name__ == "__main__":
    # as the module large_set, not __main__ (the screen's worker processes look modules up by name)
    import large_set
    large_set.main()
