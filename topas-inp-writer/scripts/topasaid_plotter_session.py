"""RietApp's session part (a mixin of topasaid_plotter.RietApp): everything the plotter has loaded,
saved to one zip and opened again as it was, on this machine or another one.

A session is an ordinary zip, <stem>_topasaid.zip by default, recognised by the session.json in
it (not by its name):

    session.json    what to restore: the settings, the Model list and the file shown, the
                    Multiple patterns ticks, scales and colours, the entries list with its
                    ticks, scales, colours and scores, the open panel
    models/         the Model list's files (.riet, or .xy / .xye / .raw patterns); a second file
                    of the same name goes in models/2/, and so on
    inp/            the .inp shown, for reference only (its output paths do not point into the zip)
    entries/        the entries list's stick files and peak lists
    library/        each library entry's sticks as a stick file (when 'include the library
                    entries as sticks' is ticked): drawn from these when the library lacks the entry
    trends/         the Trends results file, if one is set

Opening unpacks the zip into a folder beside it (<zip stem>\\, or <zip stem>_2\\ ... when that
folder holds a different session; a temporary folder when the zip's folder cannot be written),
restores the server's state, and the page reloads to show it (the layout is built from the
server's state on every load). Nothing is imported or run until a session is saved or opened.
"""

import json
import os
import re
import tempfile
import time
import zipfile

from dash import ClientsideFunction, html, Input, no_update, Output, State

from plot_library import is_tick_file, lib_specs, LibPhase
from topasaid_plotter_data import model_entries
from topasaid_plotter_figure import DEFAULTS, is_on
from topasaid_plotter_ui import (_bar, _btn, _check, _dialog, _fold, _sub, _tip, ask_open_paths, PANEL_KEYS)

SESSION_FORMAT = 1
SESSION_JSON = "session.json"
SESSION_SUFFIX = "_topasaid.zip"
SESSION_TYPES = [("TopasAId sessions", "*.zip"), ("All files", "*.*")]


def is_session(path):
    """Whether path is a session zip (a zip with session.json at its top)."""
    if not (path and str(path).lower().endswith(".zip") and os.path.isfile(path)):
        return False
    try:
        with zipfile.ZipFile(path) as z:
            return SESSION_JSON in z.namelist()
    except (OSError, zipfile.BadZipFile):
        return False


def _norm(p):
    """path as an absolute path to compare (normcase)."""
    return os.path.normcase(os.path.abspath(p))


def _safe(name):
    """A file name from a library id: letters, digits, - and _ only."""
    return re.sub(r"[^A-Za-z0-9_-]+", "_", name).strip("_") or "entry"


class _Packer:
    """The files going into a session: each original file once, under a folder of the zip, with
    the zip's path (always '/') kept for rewriting the settings."""

    def __init__(self):
        self.files = {}                 # normcase original path -> path in the zip
        self.src = {}                   # path in the zip -> original path

    def add(self, path, folder):
        """The zip path of file path (added under folder the first time); None if it is missing."""
        if not path or not os.path.isfile(path):
            return None
        k = _norm(path)
        if k in self.files:
            return self.files[k]
        name, n = os.path.basename(path), 1
        rel = f"{folder}/{name}"
        while rel in self.src:          # a second file of the same name: folder/2/name, ...
            n += 1
            rel = f"{folder}/{n}/{name}"
        self.files[k], self.src[rel] = rel, os.path.abspath(path)
        return rel

    def rel(self, path):
        """The zip path of a file already added, or None."""
        return self.files.get(_norm(path)) if path else None


def write_stick_file(lp, path):
    """A library entry (LibPhase) as a stick file LibPhase.from_tick_file reads back: '# key
    value' headers (entry_id, formula, wavelength, LP), then h k l m d 2Th I rows."""
    import numpy as np
    lam = lp.lam or 1.540596
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"# entry_id {lp.id}\n# formula {lp.formula}\n# wavelength {lam:.6f}\n")
        for k in ("form", "mono_deg", "slits"):
            if k in lp.lp:
                fh.write(f"# {'lp_form' if k == 'form' else k} {lp.lp[k]}\n")
        fh.write("# from the TopasAId plotter session: the library's simulated sticks\n")
        s = np.clip(lam / (2 * lp.d), -1, 1)
        tth = np.degrees(2 * np.arcsin(s))
        for h, k, l, m, d, t, i in zip(lp.h, lp.k, lp.l, lp.m, lp.d, tth, lp.i0):
            fh.write(f"{h:4d} {k:4d} {l:4d} {m:4d} {d:12.6f} {t:12.5f} {i:14.5f}\n")


class Session:
    """The sessions part of RietApp: write_session makes the zip, open_session restores one."""
    # ---- the panels' groups --------------------------------------------------------------------
    def session_section(self):
        """Save / Export's Session group."""
        return _fold("save_session", "Session", [
            _bar(_btn("Save session…", "session_save"),
                 html.Div(_check("session_sticks", "include the library entries as sticks", True),
                          id="session_sticks_box")),
            _tip("session_save", "Save everything loaded in one zip (<name>" + SESSION_SUFFIX + "): the Model "
                 "list's files, the settings, ticks, colours and scales, and the entries list with its stick "
                 "files, peak lists and scores.\nOpen session… (or Open…) brings it all back as it is now."),
            _tip("session_sticks_box", "Also store each library entry's sticks, so the entries can be drawn on a "
                 "computer without this library. Where the library is there, it is still used."),
        ])

    def session_open_section(self):
        """Open / import's Session group."""
        return html.Div([
            _sub("Session"),
            _bar(_btn("Open session…", "session_open")),
            _tip("session_open", "Open a session zip made with Save session… (Save / Export). It is unpacked "
                 "into a folder beside the zip, and everything comes back as it was saved."),
        ])

    # ---- writing --------------------------------------------------------------------------------
    def session_name(self):
        """The default session name: <stem of the file shown>_topasaid.zip (else of the folder)."""
        ds = self.ds
        stem = (os.path.splitext(os.path.basename(ds.source))[0] if ds.source
                else os.path.basename(self.open_home().rstrip("\\/")) or "plot")
        return stem + SESSION_SUFFIX

    def write_session(self, path, s, panel=None, sticks=True):
        """Write the session zip: settings s (as on screen, from shown_settings) and the server's
        state. Returns the status text."""
        ds, pk = self.ds, _Packer()
        models, _ = self.models_now()
        mpaths = [m["path"] for m in models] or ([ds.model_file] if ds.model_file else [])
        for p in mpaths:
            pk.add(p, "models")
        shown = pk.rel(ds.model_file) if ds.model_file else None
        inp = pk.add(ds.source, "inp") if ds.kind == "inp" else None
        # the keys of the Multiple patterns memory are '<file>|<n>': the file shown when there is
        # no list (for an .inp: the .inp itself)
        if ds.source and not pk.rel(ds.source):
            pk.add(ds.source, "models")

        def key_rel(key):
            f, _, n = key.rpartition("|")
            r = pk.files.get(f)
            return f"{r}|{n}" if r else None

        def keys_rel(keys):
            return [r for r in (key_rel(k) for k in keys) if r]

        # the entries list: files go in entries/, library ids stay (with their sticks in library/)
        lib_dir = self.lib_folder(s.get("lib_dir"))
        spec_map, stick_files, missing = {}, {}, []
        for spec in lib_specs(s):
            if is_tick_file(spec):
                r = pk.add(spec, "entries")
                if r:
                    spec_map[spec] = r
                else:
                    missing.append(os.path.basename(spec))
            elif sticks:
                stick_files[spec] = None
        tmp = tempfile.mkdtemp(prefix="tplot_session_")
        for spec in list(stick_files):
            try:
                lp = LibPhase.from_db(lib_dir, spec)
                f = os.path.join(tmp, _safe(spec) + "_sticks.txt")
                write_stick_file(lp, f)
                stick_files[spec] = pk.add(f, "library")
            except Exception:                                    # noqa: BLE001 - not in this library
                stick_files.pop(spec)
        tr = pk.add(s.get("tr_file"), "trends") if s.get("tr_file") else None
        nmf = self.nmf.session_out(pk, key_rel, tmp) if getattr(self, "nmf", None) else None

        out = {k: s.get(k) for k in DEFAULTS}
        out["zoom"] = s.get("zoom")
        sp = lambda x: spec_map.get(x, x)                        # noqa: E731
        out["lib_ids"] = "\n".join(sp(x) for x in lib_specs(s))
        out["lib_on"] = [sp(x) for x in s.get("lib_on") or []]
        out["lib_scale"] = {sp(k): v for k, v in (s.get("lib_scale") or {}).items()}
        out["lib_color"] = {sp(k): v for k, v in (s.get("lib_color") or {}).items()}
        out["tr_file"] = tr or ""
        m = self.multi
        session = {
            "format": SESSION_FORMAT, "plotter": self.plotter_version(),
            "saved": time.strftime("%Y-%m-%d %H:%M:%S"),
            "source": pk.src, "settings": out,
            "models": [pk.rel(p) for p in mpaths if pk.rel(p)], "shown": shown, "inp": inp,
            "multi": {"off": keys_rel(m["off"]), "hidden": keys_rel(m["hidden"]), "seen": keys_rel(m["seen"]),
                      "scale": {key_rel(k): v for k, v in m["scale"].items() if key_rel(k)},
                      "color": {key_rel(k): v for k, v in m["color"].items() if key_rel(k)},
                      "manip": {key_rel(k): v for k, v in self.manip.items() if key_rel(k)},
                      "offs": {key_rel(k): v for k, v in self.lib_offs.items() if key_rel(k)}},
            "labels": [dict(lb, key=key_rel(lb["key"])) for lb in self.labels if key_rel(lb["key"])],
            "scores": {sp(k): v for k, v in self.lib_scores.items()},
            "alts": [sp(k) for k in self.lib_alts],
            "lib_sticks": stick_files, "panel": panel,
        }
        if nmf:                                                 # the NMF run
            session["nmf"] = nmf
        try:
            with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
                z.writestr(SESSION_JSON, json.dumps(session, indent=1))
                for rel, src in pk.src.items():
                    z.write(src, rel)
        finally:
            for f in os.listdir(tmp):
                os.remove(os.path.join(tmp, f))
            os.rmdir(tmp)
        size = os.path.getsize(path) / 1e6
        msg = (f"Session saved: {os.path.basename(path)} ({len(session['models']) or (1 if shown else 0)} "
               f"model file{'s' if len(session['models']) != 1 else ''}, {len(lib_specs(s))} entries, "
               f"{size:.1f} MB) in {os.path.dirname(path)}")
        return msg + (f"; not found, left out: {', '.join(missing)}" if missing else "")

    @staticmethod
    def plotter_version():
        """The first line of the skill's version.txt, or ''."""
        try:
            with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "version.txt"),
                      encoding="utf-8") as fh:
                return fh.readline().strip()
        except OSError:
            return ""

    # ---- reading --------------------------------------------------------------------------------
    @staticmethod
    def unpack_folder(zpath, saved):
        """Where to unpack zpath: <zip stem>\\ beside it (reused when it holds the same session),
        else <zip stem>_2\\ ...; a temporary folder when the zip's folder cannot be written.
        Returns (folder, whether it is already unpacked)."""
        base = os.path.splitext(os.path.abspath(zpath))[0]
        for n in range(1, 100):
            d = base if n == 1 else f"{base}_{n}"
            js = os.path.join(d, SESSION_JSON)
            if os.path.isfile(js):
                try:
                    with open(js, encoding="utf-8") as fh:
                        if json.load(fh).get("saved") == saved:
                            return d, True
                except (OSError, ValueError):
                    pass
                continue
            if os.path.exists(d) and os.listdir(d):
                continue
            try:
                os.makedirs(d, exist_ok=True)
                return d, False
            except OSError:
                break
        return tempfile.mkdtemp(prefix="tplot_session_"), False

    def open_session(self, zpath):
        """Open a session zip: unpack it, restore the settings and the server's state. The page
        is then reloaded (it is built from this state). Returns the status text."""
        with zipfile.ZipFile(zpath) as z:
            session = json.loads(z.read(SESSION_JSON).decode("utf-8"))
            folder, done = self.unpack_folder(zpath, session.get("saved"))
            if not done:
                root = os.path.realpath(folder)
                for name in z.namelist():
                    dest = os.path.realpath(os.path.join(folder, *name.split("/")))
                    if dest != root and not dest.startswith(root + os.sep):
                        raise ValueError(f"unsafe path in the zip: {name}")
                z.extractall(folder)
        notes = []
        if int(session.get("format") or 0) > SESSION_FORMAT:
            notes.append("saved by a newer plotter: some of it may not come back")
        ab = lambda rel: os.path.join(folder, *rel.split("/")) if rel else None          # noqa: E731
        key_ab = lambda key: (f"{_norm(ab(key.rpartition('|')[0]))}|{key.rpartition('|')[2]}"  # noqa: E731
                              if key else None)

        s = dict(DEFAULTS)
        s.update({k: v for k, v in (session.get("settings") or {}).items() if k in DEFAULTS or k == "zoom"})
        # the entries list: files back to their unpacked paths; library ids the library lacks
        # drawn from their sticks
        folder_of = {rel for rel in (session.get("source") or {})}
        sp = {x: ab(x) for x in lib_specs(s) if x in folder_of}
        lib_dir, fell = self.lib_folder(s.get("lib_dir")), []
        for spec, rel in (session.get("lib_sticks") or {}).items():
            if not rel:
                continue
            try:
                LibPhase.from_db(lib_dir, spec)
            except Exception:                                   # noqa: BLE001 - not here: the sticks
                sp[spec] = ab(rel)
                fell.append(spec)
        mp = lambda x: sp.get(x, x)                             # noqa: E731
        s["lib_ids"] = "\n".join(mp(x) for x in lib_specs(s))
        s["lib_on"] = [mp(x) for x in s.get("lib_on") or []]
        s["lib_scale"] = {mp(k): v for k, v in (s.get("lib_scale") or {}).items()}
        s["lib_color"] = {mp(k): v for k, v in (s.get("lib_color") or {}).items()}
        s["tr_file"] = ab(s.get("tr_file")) or ""

        # the Model list and the file shown
        paths = [ab(r) for r in session.get("models") or []]
        shown = ab(session.get("shown")) or (paths[0] if paths else None)
        bad = [os.path.basename(p) for p in paths if not os.path.isfile(p)]
        self.picked.update(models=model_entries(paths) or None, folder=None, cleared=False, gone=set(),
                           waiting=False)
        self.drop_job()
        self.mp_reset()
        self.mp_cache.clear()
        self.ds.open(shown)
        m, mm = self.multi, session.get("multi") or {}
        for k in ("off", "hidden", "seen"):
            m[k].update(key_ab(x) for x in mm.get(k) or [])
        m["scale"].update({key_ab(x): v for x, v in (mm.get("scale") or {}).items()})
        m["color"].update({key_ab(x): v for x, v in (mm.get("color") or {}).items()})
        self.manip.update({key_ab(x): v for x, v in (mm.get("manip") or {}).items()})
        self.lib_offs.update({key_ab(x): v for x, v in (mm.get("offs") or {}).items()})
        self.use_off = False                                    # (mn_load ticks the box where one is applied)
        self.leg_off.clear()
        self.mn_geo = (s.get("mn_geom") or "bb", float(s.get("mn_radius") or 217.5))
        self.lb_restore([dict(lb, key=key_ab(lb.get("key"))) for lb in session.get("labels") or []])
        if getattr(self, "nmf", None):                          # the NMF run
            self.nmf.session_in(session.get("nmf"), ab, key_ab)
        self.lib_mem.update(on=set(s["lib_on"]), scale=dict(s["lib_scale"]),      # in place: the callbacks
                            color=dict(s["lib_color"]))                           # hold this dict
        self.lib_fits = {}
        self.lib_scores = {mp(k): tuple(v) if isinstance(v, list) else v
                           for k, v in (session.get("scores") or {}).items()}
        self.lib_alts = {mp(k) for k in session.get("alts") or []}
        self.last_run = None
        self.st.clear()
        self.st.update(s)
        old = (session.get("nmf") or {}).get("opts") or {}      # before Colour by: the panel's own settings
        if "colour" in old and getattr(self, "nmf", None):
            if old.get("cl_colour") and self.nmf.clusters.res is not None:
                self.st.update(mp_colour_by="clusters", mp_shade="on")
            elif old["colour"] != "none" and self.nmf.res is not None:
                self.st.update(mp_colour_by="nmf_main" if old["colour"] == "dominant" else "nmf_mixed", mp_shade="on")
        self.last_dir = os.path.dirname(os.path.abspath(zpath))
        panel = session.get("panel")
        panel = "display" if panel in ("style", "phases") else panel     # panels now part of Display and style
        self.start["panel"] = panel if panel in PANEL_KEYS else None
        if fell:
            notes.append(f"{len(fell)} library entr{'y' if len(fell) == 1 else 'ies'} not in this library, "
                         "drawn from the session's sticks")
        if bad:
            notes.append("missing from the zip: " + ", ".join(bad))
        msg = (f"Session {os.path.basename(zpath)} (saved {session.get('saved', '?')}) opened from {folder}"
               + ("; " + "; ".join(notes) if notes else ""))
        self.start["note"] = msg
        return msg

    # ---- callbacks ------------------------------------------------------------------------------
    def session_callbacks(self):
        """The Save session… and Open session… buttons, and the page's reload after one is opened."""
        app = self.app

        @app.callback(Output("export_status", "children", allow_duplicate=True),
                      Input("session_save", "n_clicks"), *self.settings_states(), State("panel_state", "data"),
                      State("session_sticks", "value"), prevent_initial_call=True, locked=False)
        def session_save(_n, *states):
            """Save session…: a save dialog, then the zip (written under the lock)."""
            start = self.ds.home if self.ds.source else self.open_home()
            try:
                got = _dialog("save", initialdir=start, title="Save the session as",
                              initialfile=self.session_name(), filetypes=SESSION_TYPES, defaultextension=".zip")
            except Exception as e:                              # noqa: BLE001 - no Tk on this machine
                return f"No file dialog here ({e})"
            if not got:
                return no_update
            if not got.lower().endswith(".zip"):
                got += ".zip"
            with self.lock:
                s, (pstate, sticks) = self.shown_settings(states)
                panel = (pstate or {}).get("active") if (pstate or {}).get("open", True) else None
                try:
                    return self.write_session(got, s, panel, is_on(sticks))
                except Exception as e:                          # noqa: BLE001 - shown in the status line
                    return f"Session not saved: {e}"

        @app.callback(Output("status", "children", allow_duplicate=True),
                      Output("session_reload", "data", allow_duplicate=True),
                      Input("session_open", "n_clicks"), prevent_initial_call=True, locked=False)
        def session_open(_n):
            """Open session…: an open dialog, then the session (the page reloads to show it)."""
            try:
                got = ask_open_paths(self.open_home(), title="Open a TopasAId session", filetypes=SESSION_TYPES)
            except Exception as e:                              # noqa: BLE001
                return f"No file dialog here ({e}); paste the zip's path in the box under Open…", no_update
            if not got:
                return no_update, no_update
            self.remember_dir(got[0], keep=True)
            return self.open_session_now(got[0])

        app.clientside_callback(ClientsideFunction("tplot", "reload_page"),
                                Output("session_reload_done", "data"), Input("session_reload", "data"),
                                prevent_initial_call=True)

    def open_session_now(self, path):
        """Open path as a session under the lock: (the status text, the page's reload signal)."""
        if not is_session(path):
            return f"Not a TopasAId session (no {SESSION_JSON} in it): {os.path.basename(path)}", no_update
        with self.lock:
            try:
                return self.open_session(path), time.time()
            except Exception as e:                              # noqa: BLE001
                return f"Session not opened: {e}", no_update
