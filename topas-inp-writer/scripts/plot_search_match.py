"""The plotter's links to topas-search-match and topasaid.

Scoring: score_entries runs topas-search-match's screen (scoring.py, Python only, no TOPAS)
on a pattern with the listed library entries; ScoreJob runs it in a thread with progress and
Stop for the app. Run Rietveld: write_rietveld_job writes a /topasaid-build job (Rietveld,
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


def score_entries(pat, lib_dir, specs, sig_mult=None, progress=None, best=None, keep=(), rounds=3):
    """Run the screen on the pattern shown with only the listed library entries (stick and
    peak files are skipped). Returns (order, ticked, info, note, alts): the entries list
    reordered (shortlist slots first, each representative followed by its alternatives; the
    rest after), the residual-round picks to tick, {entry: (short score text, hover text)}, a
    summary, and the look-alikes listed (the slots' alternatives).
    sig_mult: the screen's peak-search threshold (σ); None = its own default. progress: passed
    to the screen (progress(stage, done, total); False stops it). rounds: the screen's rounds
    (one pick each, so at most this many entries ticked).
    best (Score search): list only the representatives of the first `best` slots (look-alike
    groups; the picks, which come first, always), naming each one's look-alikes in its hover,
    plus the entries in `keep` (those listed before); None = every entry scored."""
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
    rep = scoring.screen(pat.file or "pattern", lib_dir, xy=(pat.x, pat.yobs), entry_ids=ids,
                         shortlist=len(ids), write=False, readonly=True, echo=False, rounds=rounds,
                         **({"sig_mult": sig_mult} if sig_mult else {}),
                         **({"progress": progress} if progress else {}))
    keep = set(keep)
    order, info, ticked, alts, listed = [], {}, [], [], 0
    for s in rep["shortlist"]:
        picked = s.get("round") is not None
        shown = best is None or picked or listed < best
        listed += shown
        members = [s["representative"]] + s["alternatives"]
        for k, e in enumerate(members):
            eid = e["entry_id"]
            hover = _score_hover(s["slot"], e, picked and not k, bool(k))
            if best is not None and not k:
                hover += _not_listed([m["entry_id"] for m in members[1:] if m["entry_id"] not in keep])
            info[eid] = (f"{e['score']:.2f}", hover)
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
                                                         "or not in the library"))
    done = set(order)
    order += [s for s in specs if s not in done and (best is None or s in keep or is_tick_file(s))]
    left = 100 * rep["unexplained_area_fraction"]
    note = (f"Scored {len(ids)} entries: {len(ticked)} explain the pattern (ticked), "
            f"{left:.0f}% of the peak area left unexplained"
            + (f"; the best {listed} of {len(rep['shortlist'])} look-alike groups listed"
               if best is not None else (f"; {len(unscored)} no match (–)" if unscored else "")))
    if rep.get("warnings"):
        note += ". " + rep["warnings"][0]
    return order, ticked, info, note, alts


def _score_hover(slot, e, pick, alternative):
    """The hover text of a scored entry: its slot, score, lines hit and absent, cell shift."""
    lines = lambda n, what: f"{n} line{'' if n == 1 else 's'} {what}"     # noqa: E731
    return (f"slot {slot}{' (residual pick)' if pick else ''}{', alternative' if alternative else ''}: "
            f"score {e['score']:.3f}, {lines(e['n_hit'], 'hit')}, {lines(e['n_absent'], 'absent')}, "
            f"cell {100 * e['cell_scale']:+.2f}%")


def _not_listed(ids):
    """'; 3 look-alikes not listed: a, b, c' (at most 8 named), or '' for none."""
    if not ids:
        return ""
    return (f"; {len(ids)} look-alike{'' if len(ids) == 1 else 's'} not listed: " + ", ".join(ids[:8])
            + (", ..." if len(ids) > 8 else ""))


# --------------------------------------------------------------------------
# Run Rietveld: a topasaid job file for the ticked library entries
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
    stem = os.path.splitext(os.path.basename(data))[0].replace(".", "p")
    job = {"schema": 2, "workflows": ["rietveld"], "mode": "create_and_run",
           "created": datetime.now().isoformat(timespec="seconds"),
           "out": os.path.join(folder, f"{stem}_rietveld.inp").replace("\\", "/"),
           "data": data.replace("\\", "/"), "data_mode": "file", "rules": "quantitative",
           "instrument": instrument, "radiation_kind": "cw",
           "phases": [{"source": "cif", "path": c.replace("\\", "/"), "name": n, "confidence": "definite"}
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
    """{entry id: (stem, absolute CIF path)} for library ids."""
    con = _open_db(lib_dir)
    try:
        out = {}
        for eid in ids:
            r = con.execute("SELECT stem, cif_path FROM entries WHERE entry_id = ?", (eid,)).fetchone()
            if r and r["cif_path"]:
                out[eid] = (r["stem"], os.path.abspath(os.path.join(lib_dir, r["cif_path"])))
        return out
    finally:
        con.close()


class ScoreJob:
    """score_entries in a background thread, for the app: start() it, read label (progress) and
    alive while it runs, stop() asks it to stop (the screen stops at its next progress call),
    then read result (score_entries' tuple) or error (a message; 'stopped' when stopped).
    first: entries the finished list starts with (the peaks found by Score search); button: the
    button that shows the progress ('score' or 'add'); best, keep, rounds: as score_entries."""

    def __init__(self, pat, lib_dir, specs, sig_mult=None, first=(), note="", button="score", best=None, keep=(),
                 rounds=3):
        self.pat, self.lib_dir, self.specs, self.sig_mult = pat, lib_dir, list(specs), sig_mult
        self.best, self.keep, self.rounds = best, list(keep), rounds
        self.first, self.note, self.button = list(first), note, button
        self.label, self.result, self.error, self._stop = "", None, None, False
        self.t0 = time.time()
        self.thread = threading.Thread(target=self._work, daemon=True)

    def start(self):
        self.thread.start()
        return self

    @property
    def alive(self):
        return self.thread.is_alive()

    @property
    def elapsed(self):
        return f"{time.time() - self.t0:.0f} s"

    def stop(self):
        self._stop = True

    def _progress(self, stage, done, total):
        self.label = f"{stage}: {done}/{total}"
        return not self._stop

    def _work(self):
        try:
            self.result = score_entries(self.pat, self.lib_dir, self.specs, self.sig_mult, self._progress,
                                        self.best, self.keep, self.rounds)
        except Exception as e:                          # noqa: BLE001 - shown in the status line
            self.error = ("Scoring stopped: the list is unchanged." if type(e).__name__ == "ScreenStopped"
                          else f"Score failed: {e}")

    def order(self):
        """The finished list: first, then the scored order."""
        return self.first + [s for s in self.result[0] if s not in self.first]
