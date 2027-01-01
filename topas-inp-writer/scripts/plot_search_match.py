"""The plotter's links to topas-search-match and topasaid.

Scoring: score_entries runs topas-search-match's screen (scoring.py, Python only, no TOPAS)
on a pattern with the listed library entries; ScoreJob runs it in a thread with progress and
Stop for the app. Rietveld set up: write_rietveld_job writes a /topasaid-build job (Rietveld,
quantitative rules) for chosen library entries; instruments, search_match_instrument and
data_file_of supply its instrument, slits and data file.
"""
import json
import os
import threading
import time

from read_riet import xdd_files
from plot_library import _open_db, is_tick_file, lib_wavelength

try:                                    # Python 3.11+; tomli (pip) on 3.10; else no instrument list
    import tomllib
except ImportError:                     # pragma: no cover - older Python
    try:
        import tomli as tomllib
    except ImportError:
        tomllib = None

# --------------------------------------------------------------------------
# Scoring the entries list with topas-search-match's screen (Python only, no TOPAS)
# --------------------------------------------------------------------------
def scorer_dir():
    """topas-search-match's scripts folder ($TOPAS_SEARCH_MATCH_DIR, else the skill beside
    this one), or None when it is not installed."""
    base = os.environ.get("TOPAS_SEARCH_MATCH_DIR") or os.path.join(
        os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "topas-search-match")
    d = os.path.join(base, "scripts")
    return d if os.path.isfile(os.path.join(d, "scoring.py")) else None


def score_entries(pat, lib_dir, specs, sig_mult=None, progress=None, best=None, keep=(), rounds=3, fixed=(),
                  round_done=None, quick=False, instrument=None, slits=None, fits=None):
    """Run the screen on the pattern shown with only the listed library entries (stick and
    peak files are skipped). Returns (order, ticked, info, note, alts): the entries list
    reordered (shortlist slots first, each representative followed by its alternatives; the
    rest after), the residual-round picks to tick, {entry: (short score text, hover text)}, a
    summary, and the look-alikes listed (the slots' alternatives).
    sig_mult: the screen's peak-search threshold (σ); None = its own default. progress: passed
    to the screen (progress(stage, done, total); False stops it). rounds: the screen's rounds
    (one pick each, so at most this many entries ticked). fixed (More rounds): entries taken as
    found, explained before the rounds and ticked again; rounds then counts the rounds after them.
    round_done: passed to the screen (round_done(n); False ends the rounds: Stop after this round).
    best (Score+add): list only the representatives of the first `best` slots (look-alike
    groups; the picks, which come first, always), naming each one's look-alikes in its hover,
    plus the entries in `keep` (those listed before); None = every entry scored. quick: the
    screen's quick mode (scores only the entries an approximate score ranks highest: much faster
    with many thousands of entries, and may miss a weak or wide-cell match; the same as the
    full screen below about 1000 entries). instrument, slits: the pattern's instrument (an entry of
    instruments()) and slits; None = the screen's default (search_match_instrument()); an entry
    that needs a wavelength takes the pattern's. fits: a dict filled with {entry: (cell scale,
    displacement in deg 2θ at 2θ = 0)} as the screen matched each entry (the sticks' heights are read there)."""
    d = scorer_dir()
    if d is None:
        raise ValueError("topas-search-match is not installed beside this skill")
    if not getattr(pat, "has_obs", False) or getattr(pat, "yobs", None) is None:
        raise ValueError("the pattern shown has no observed data")
    if pat.axis not in ("2theta", "other"):
        raise ValueError("scoring needs a 2θ pattern")
    lam = lib_wavelength(lib_dir)
    if pat.axis == "2theta" and pat.lam and lam and abs(pat.lam / lam - 1) > 1e-3:
        raise ValueError(f"the pattern's wavelength ({pat.lam:g} Å) is not the library's ({lam:g} Å)")
    ids = [s for s in specs if not is_tick_file(s)]
    if not ids:
        raise ValueError("no library entries in the list (stick and peak files are not scored)")
    import sys
    if d not in sys.path:
        sys.path.insert(0, d)
    import scoring                                      # topas-search-match
    # slots: every group for Score entries; for Score+add the best `best` plus the picks (at most
    # the fixed, one a round and two from the wide-cell pass), so the screen groups no more
    # (grouping tens of thousands of entries in full takes minutes)
    slots = len(ids) if best is None else best + len(fixed) + rounds + 2
    inst = {}
    if instrument:
        inst["instrument"] = instrument
        if slits:
            inst["slits"] = slits
        if dict(instruments()).get(instrument):         # needs a wavelength: the pattern's
            if not getattr(pat, "lam", None):
                raise ValueError(f"{instrument} needs a wavelength, and the pattern shown has none")
            inst["wavelength"] = pat.lam
    rep = scoring.screen(pat.file or "pattern", lib_dir, xy=(pat.x, pat.yobs), entry_ids=ids, **inst,
                         shortlist=slots, write=False, readonly=True, echo=False, rounds=rounds,
                         **({"sig_mult": sig_mult} if sig_mult else {}),
                         fixed=[s for s in fixed if s in ids], round_done=round_done,
                         **({"progress": progress} if progress else {}),
                         **({"quick": True} if quick else {}),   # an older screen has no quick mode
                         **({"keep_workers": True}                # the workers wait for the next Score
                            if "keep_workers" in scoring.screen.__code__.co_varnames else {}))
    keep = set(keep)
    order, info, ticked, alts, listed = [], {}, [], [], 0
    for s in rep["shortlist"]:
        picked = s.get("round") is not None
        kept = s.get("round") == "fixed"
        shown = best is None or picked or listed < best
        listed += shown
        members = [s["representative"]] + s["alternatives"]
        for k, e in enumerate(members):
            eid = e["entry_id"]
            hover = _score_hover(s["slot"], e, picked and not k, bool(k), kept)
            if best is not None and not k:
                hover += _not_listed([m["entry_id"] for m in members[1:] if m["entry_id"] not in keep])
            info[eid] = (_score_text(e), hover)
            if fits is not None:
                fits[eid] = (e["cell_scale"], e["displacement"])
            if not (best is None or (shown and not k) or eid in keep):
                continue
            order.append(eid)
            if picked and not k:
                ticked.append(eid)
            if k:
                alts.append(eid)
    why = {e["entry_id"]: e["reason"] for e in rep.get("excluded") or []}
    unscored = [s for s in ids if s not in info]
    for eid in unscored:                                # no score: say why on the row
        info[eid] = ("–", "not scored: " + why.get(eid, "no match (too few of its lines fit the pattern), "
                                                         "or not in the library" if best is None else
                                                    "not among the best look-alike groups, no match, or not "
                                                    "in the library"))
    done = set(order)
    order += [s for s in specs if s not in done and (best is None or s in keep or is_tick_file(s))]
    left = 100 * rep["unexplained_area_fraction"]
    note = (f"Scored {len(ids)} entries: {len(ticked)} explain the pattern (ticked), "
            f"{left:.0f}% of the peak area left unexplained"
            + (f"; the best {listed} look-alike groups listed"
               if best is not None else (f"; {len(unscored)} no match (–)" if unscored else "")))
    if rep.get("quick"):
        note += " (quick search)"
    note += f"; instrument {instrument or search_match_instrument()[0] or 'the default'}"
    if rep.get("warnings"):
        note += ". " + rep["warnings"][0]
    return order, ticked, info, note, alts


def _score_text(e):
    """A row's score: 'match · share' (the search ranks by their product). match: how well the entry's
    own lines agree (1 = all found, none missing); share: how much of the peak area still unexplained
    when it was scored falls on its lines. Neither is a probability."""
    if e.get("match") is None:                          # an older topas-search-match
        return f"{e['score']:.2f}"
    return f"{e['match']:.2f} · {100 * e['share']:.0f}%"


def _score_hover(slot, e, pick, alternative, kept=False):
    """The hover text of a scored entry: its slot, score, lines hit and absent, cell shift."""
    lines = lambda n, what: f"{n} line{'' if n == 1 else 's'} {what}"     # noqa: E731
    what = ' (kept from before: ticked)' if kept and pick else ' (residual pick)' if pick else ''
    return (f"slot {slot}{what}{', alternative' if alternative else ''}: "
            + (f"match {e['match']:.2f} (its own lines: 1 = all found, none missing), explains "
               f"{100 * e['share']:.0f}% of the peak area left when it was scored. Ranked by "
               if e.get("match") is not None else "")
            + f"score {e['score']:.3f}, {lines(e['n_hit'], 'hit')}, {lines(e['n_absent'], 'absent')}, "
            f"cell {100 * e['cell_scale']:+.2f}%")


def _not_listed(ids):
    """'; 3 look-alikes not listed: a, b, c' (at most 8 named), or '' for none."""
    if not ids:
        return ""
    return (f"; {len(ids)} look-alike{'' if len(ids) == 1 else 's'} not listed: " + ", ".join(ids[:8])
            + (", ..." if len(ids) > 8 else ""))


# --------------------------------------------------------------------------
# Rietveld set up: a topasaid job file for the ticked library entries
# --------------------------------------------------------------------------
DATA_EXTS = (".xy", ".xye", ".raw", ".xyd", ".dat", ".xrdml", ".brml", ".gsa", ".fxye")


def instruments():
    """[(name, needs_wavelength)] from instrument_descriptions.toml (beside this script); [] when it
    cannot be read (or Python has no TOML reader)."""
    if tomllib is None:
        return []
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "instrument_descriptions.toml")
    try:
        with open(path, "rb") as fh:
            return [(e["name"], bool(e.get("needs_wavelength"))) for e in tomllib.load(fh).get("instrument", [])]
    except (OSError, ValueError, KeyError):
        return []


def search_match_instrument():
    """(instrument name, slits) that topas-search-match is set up for ($TOPAS_SEARCH_INSTRUMENT,
    else its instrument.toml), or (None, 'fixed')."""
    d = scorer_dir()
    if tomllib is None:
        return None, "fixed"
    path = os.environ.get("TOPAS_SEARCH_INSTRUMENT") or (os.path.join(os.path.dirname(d), "instrument.toml")
                                                         if d else None)
    try:
        with open(path, "rb") as fh:
            cfg = tomllib.load(fh)
        return cfg.get("entry"), cfg.get("slits_default", "fixed")
    except (OSError, TypeError, ValueError):
        return None, "fixed"


def data_file_of(pat, inp=None):
    """The data file behind the pattern shown: its own file if that is a data file, else the xdd
    file of the .inp that wrote it (the .inp of the same stem beside a .riet), or None."""
    f = getattr(pat, "file", None) or ""
    if f.lower().endswith(DATA_EXTS) and os.path.isfile(f):
        return os.path.abspath(f)
    cand = [inp] if inp else []
    if f:
        cand.append(os.path.splitext(f)[0] + ".inp")
    for i in cand:
        if i and os.path.isfile(i):
            files = xdd_files(i)                # the .inp's xdd file names (quoted, comments removed)
            if files:
                return files[0]
    return None


def write_rietveld_job(folder, data, instrument, slits, phases, wavelength=None):
    """<data stem>_rietveld_job.json in folder for /topasaid-build: Rietveld (quantitative rules)
    of data with phases [(name, cif path)]. Returns the job's path."""
    from datetime import datetime
    from topas_install import topas_path
    stem = os.path.splitext(os.path.basename(data))[0].replace(".", "p")
    job = {"schema": 2, "workflows": ["rietveld"], "mode": "create_and_run",
           "created": datetime.now().isoformat(timespec="seconds"),
           "out": topas_path(os.path.join(folder, f"{stem}_rietveld.inp"), check=False),
           "data": topas_path(data, check=False), "data_mode": "file", "rules": "quantitative",
           "instrument": instrument, "radiation_kind": "cw",
           "phases": [{"source": "cif", "path": topas_path(c, check=False), "name": n, "confidence": "definite"}
                      for n, c in phases]}
    if slits:
        job["variable_slits"] = slits
    if wavelength:
        job["wavelength"] = wavelength
    path = os.path.join(folder, f"{stem}_rietveld_job.json")
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(job, fh, indent=2)
    return path


def lib_cifs(lib_dir, ids):
    """{entry id: (stem, absolute CIF path)} for library ids. (pxrd_compressed.cif_file)."""
    from plot_library import compressed
    import pxrd_compressed as PC
    c = compressed(lib_dir)
    if c is not None:
        return {eid: (c.stem(c.index[eid]), c.cif_file(c.index[eid])) for eid in ids if eid in c.index}
    con = _open_db(lib_dir)
    folder = PC.folder_of(lib_dir)              # the master given as its file or as its folder
    try:
        out = {}
        for eid in ids:
            r = con.execute("SELECT stem, cif_path FROM entries WHERE entry_id = ?", (eid,)).fetchone()
            if r and r["cif_path"]:
                out[eid] = (r["stem"], PC.cif_file(folder, r["cif_path"]))
        return out
    finally:
        con.close()


class JobRefused(Exception):
    """A scoring run that cannot go on (nothing to score, or stopped while preparing): the message."""


class ScoreJob:
    """score_entries in a background thread, for the app: start() it, read label (progress) and
    alive while it runs, stop() asks it to stop (the screen stops at its next progress call),
    stop_round() to end after the round going on (the picks so far kept; then `stopping` is True),
    then read result (score_entries' tuple) or error (a message; 'stopped' when stopped).
    first: entries the finished list starts with (the peaks found by Score+add); button: the
    button that shows the progress ('score' or 'add'); best, keep, rounds, fixed, quick: as
    score_entries. again: what More rounds needs to repeat the run (the app keeps it once the job
    is done). prepare: work to do first, in the thread, so the box and Stop are there at once (the
    library search and Find peaks): called with the job, it sets specs, first, note, quick ... on it;
    a JobRefused it raises ends the job with that message. before: rounds done by the runs this one goes on
    from (More rounds), added to the round numbers shown."""

    def __init__(self, pat, lib_dir, specs, sig_mult=None, first=(), note="", button="score", best=None, keep=(),
                 rounds=3, fixed=(), again=None, quick=False, instrument=None, slits=None, prepare=None, before=0):
        self.prepare, self.before = prepare, before
        self.pat, self.lib_dir, self.specs, self.sig_mult = pat, lib_dir, list(specs), sig_mult
        self.best, self.keep, self.rounds, self.fixed, self.again = best, list(keep), rounds, list(fixed), again
        self.quick, self.instrument, self.slits = quick, instrument, slits
        self.fits = {}                                  # entry -> (cell scale, displacement) as matched
        self.marks = []                                 # (stage, seconds from start): the timing log
        self.stopping, self.rounds_done = False, 0
        self.first, self.note, self.button = list(first), note, button
        self.label, self.result, self.error, self._stop = "", None, None, False
        self.frac = 0.0                                 # the stage's done / total (a progress bar)
        self.t0 = time.time()
        self.thread = threading.Thread(target=self._work, daemon=True)

    def start(self):
        """Start the thread; returns the job."""
        self.thread.start()
        return self

    @property
    def alive(self):
        """Whether the thread is still running."""
        return self.thread.is_alive()

    @property
    def elapsed(self):
        """Seconds since the start, as text."""
        return f"{time.time() - self.t0:.0f} s"

    def stop(self):
        """Ask the run to stop at its next progress call."""
        self._stop = True

    def stop_round(self):
        """Ask the run to end after the round going on, keeping the picks so far."""
        self.stopping = True

    def _round_done(self, n):
        """The screen's round_done: note the round; False ends the rounds."""
        self.rounds_done = n
        return not self.stopping

    def _progress(self, stage, done, total):
        """The screen's progress: update label, frac and the timing log; False stops the screen."""
        if not self.marks or self.marks[-1][0] != stage:
            self.marks.append((stage, time.time() - self.t0))
        if self.before and stage.startswith("round "):   # the screen counts from 1
            n, _, rest = stage[6:].partition(" ")
            stage = f"round {int(n) + self.before} {rest}".rstrip()
        self.label = f"{stage}: {done}/{total}"
        self.frac = min(max(done / total, 0.0), 1.0) if total else 0.0
        return not self._stop

    def stage(self, label):
        """prepare's progress: what it is doing; ends the job here when Stop was pressed."""
        self.label = label
        self.marks.append((label, time.time() - self.t0))
        if self._stop:
            raise JobRefused("Scoring stopped: the list is unchanged.")

    def _work(self):
        """The thread: prepare, then score_entries; sets result or error."""
        try:
            if self.prepare:
                self.prepare(self)
                self.stage("loading the library")
            self.result = score_entries(self.pat, self.lib_dir, self.specs, self.sig_mult, self._progress,
                                        self.best, self.keep, self.rounds, self.fixed, self._round_done,
                                        self.quick, self.instrument, self.slits, self.fits)
        except JobRefused as e:
            self.error = str(e)
        except Exception as e:                          # noqa: BLE001 - shown in the status line
            self.error = ("Scoring stopped: the list is unchanged." if type(e).__name__ == "ScreenStopped"
                          else f"Score failed: {e}")
        self.marks.append(("screen done", time.time() - self.t0))
        self.log()

    def log(self, extra=""):
        """The timing log (stage: seconds from the start) to the console; extra: added at the end."""
        n = len(self.specs)
        print(f"[score timing] {self.button}, {n} entries, quick {self.quick}, instrument "
              f"{self.instrument or 'default'}: " + ", ".join(f"{s} {t:.1f} s" for s, t in self.marks)
              + (f"; {extra}" if extra else ""), flush=True)

    def order(self):
        """The finished list: first, then the scored order."""
        return self.first + [s for s in self.result[0] if s not in self.first]
