"""The files topasaid_plotter.py shows, and its settings files.

- File kinds and the Model list: choose_input (a .riet beside an .inp, a pattern), riet_files,
  folder_files (Open folder: .riet files, else plain patterns), model_entries, find_models.
- Dataset: the file shown and its patterns (re-read when the file or its outputs change), and
  the PXRD library entries and peak lists of the entries list (cached).
- Settings: <stem>_rplot.json beside the file, ~/.topas_rplot_defaults.json for the user's own
  starting values, and --set NAME=VALUE.
"""

import copy
import filecmp
import json
import os
import re
import shutil

from read_riet import find_outputs, FIT_EXT, Pattern, riet_header, xdd_files
from read_pattern import header_wavelength
from topasaid_plotter_figure import DEFAULTS
from plot_library import (default_lib_dir, is_tick_file, LIB_DEFAULT_KEY, lib_specs, lib_wavelength, LibPhase,
                          load_lib_file, USER_DEFAULTS, write_json)


# --------------------------------------------------------------------------
# File kinds (the .riet reader, Phase and Pattern are in read_riet.py)
# --------------------------------------------------------------------------
KINDS = {".inp": "inp", FIT_EXT: "fit"}              # anything else is a plain pattern
MAX_MODELS = 2000            # the most files the Model list holds (model_entries, extend_models)


def file_kind(path):
    """'inp', 'fit' (.riet), 'xy' (any other file), or 'none' for no path."""
    return KINDS.get(os.path.splitext(path)[1].lower(), "xy") if path else "none"


def choose_input(path):
    """What to show for an .inp whose Rietveld_Plot_ files do not exist (no plot macros, or TOPAS
    not run yet): <stem>.riet, else <stem>.xy, else the first xdd's data file that exists.
    Returns (path, note); the path is unchanged (note None) when the .inp can be shown, or when
    nothing else is found (Dataset then gives its usual error)."""
    if file_kind(path) != "inp" or not os.path.isfile(path):
        return path, None
    if any(os.path.isfile(s["file"]) for s in find_outputs(path)):
        return path, None
    stem = os.path.splitext(os.path.abspath(path))[0]
    for ext in (FIT_EXT, ".xy"):
        if os.path.isfile(stem + ext):
            return stem + ext, f"no Rietveld_Plot_ output from {os.path.basename(path)}; showing {os.path.basename(stem + ext)}"
    data = [f for f in xdd_files(path) if os.path.isfile(f)]
    if data:
        more = f" ({len(data) - 1} more xdd not shown)" if len(data) > 1 else ""
        return data[0], (f"no Rietveld_Plot_ output from {os.path.basename(path)}; showing its first "
                         f"xdd's data, {os.path.basename(data[0])}{more}. Once the .inp writes .riet "
                         "files, open the .inp again to see the fit")
    return path, None


# --------------------------------------------------------------------------
# The Model list: the .riet files in one folder
# --------------------------------------------------------------------------
DATA_EXTS = (".xy", ".xye", ".raw")        # plain patterns that Open folder and the Model list take


def is_model_file(path):
    """A file the Model list can hold: a .riet file or a plain pattern (DATA_EXTS)."""
    return file_kind(path) == "fit" or os.path.splitext(path)[1].lower() in DATA_EXTS


def model_label(path, name=None):
    """'name  (n phases, Rwp x)' for a .riet file (name defaults to its file name), the name for
    a plain pattern, else None (unreadable)."""
    if file_kind(path) != "fit":
        return (name or os.path.basename(path)) if os.path.isfile(path) else None
    try:
        rwp, nph = riet_header(path)
    except OSError:
        return None
    return (f"{name or os.path.basename(path)}  ({nph} phase{'' if nph == 1 else 's'}"
            + (f", Rwp {rwp:.3f})" if rwp is not None else ")"))


class FileList(list):
    """A Model list that knows how many files did not fit in it (left; at most MAX_MODELS are held)."""
    def __init__(self, items=(), left=0):
        super().__init__(items)
        self.left = left


def left_count(models):
    """How many files did not fit in the Model list models (0 for a plain list)."""
    return getattr(models, "left", 0)


def left_text(models):
    """'700 more files not listed ...' when some did not fit in the Model list models, else ''."""
    n = left_count(models)
    return f"{n} more file{'s' if n > 1 else ''} not listed: the list holds at most {MAX_MODELS}" if n else ""


def model_entries(paths):
    """[{'path', 'label'}] (a FileList) for the readable .riet files and plain patterns among paths,
    at most MAX_MODELS; labels are paths relative to the files' common folder."""
    paths = [os.path.abspath(p) for p in paths if is_model_file(p)]
    left, paths = max(len(paths) - MAX_MODELS, 0), paths[:MAX_MODELS]
    if not paths:
        return FileList()
    try:
        base = os.path.commonpath([os.path.dirname(p) for p in paths])
    except ValueError:                                  # different drives
        base = None
    out = [{"path": p, "label": model_label(p, os.path.relpath(p, base) if base else p)} for p in paths]
    return FileList([m for m in out if m["label"]], left)


def extend_models(models, paths):
    """The Model list models ([{'path', 'label'}]) with the files paths added at the end (Rescan
    folder). Only the new files' headers are read, unless the labels' common folder changes (then
    the whole list is relabelled by model_entries). At most MAX_MODELS."""
    old = [m["path"] for m in models]
    try:
        base0 = os.path.commonpath([os.path.dirname(p) for p in old]) if old else None
        base = os.path.commonpath([os.path.dirname(p) for p in old + list(paths)])
    except ValueError:                                  # different drives
        base0 = base = None
    if base is None or base != base0:
        out = model_entries(old + list(paths))
        out.left += left_count(models)
        return out
    room = max(MAX_MODELS - len(models), 0)
    new = [os.path.abspath(p) for p in paths if is_model_file(p)]
    out = [{"path": p, "label": model_label(p, os.path.relpath(p, base))} for p in new[:room]]
    return FileList(list(models) + [m for m in out if m["label"]], left_count(models) + max(len(new) - room, 0))


def copy_to_list(path, have):
    """A copy of path to list beside it: <stem>_copy.<ext>, _copy2, ... in the same folder (what is kept for a
    pattern - ticks, shift, colour - goes by its file's path, so one file cannot be listed twice). have: the
    paths listed (normcase). A copy already there is used again when it holds the same and is not listed."""
    stem, ext = os.path.splitext(os.path.abspath(path))
    stem, n = re.sub(r"_copy\d*$", "", stem), 1
    while True:
        new = f"{stem}_copy{n if n > 1 else ''}{ext}"
        if os.path.normcase(new) not in have:
            if not os.path.exists(new):
                shutil.copyfile(path, new)
                return new
            if filecmp.cmp(path, new, shallow=False):
                return new
        n += 1


def riet_files(folder, recursive=False, keep=None):
    """The .riet files in folder (and, if recursive, its subfolders), sorted: all of them.
    keep: another test of the file name (folder_files: the plain patterns)."""
    keep = keep or (lambda f: file_kind(f) == "fit")
    if not recursive:
        try:
            return [os.path.join(folder, f) for f in sorted(os.listdir(folder), key=natural_key)
                    if keep(f)]
        except OSError:
            return []
    out = []
    for root, dirs, files in os.walk(folder):
        dirs.sort(key=natural_key)
        out += [os.path.join(root, f) for f in sorted(files, key=natural_key) if keep(f)]
    return out


def natural_key(name):
    """Sort key putting run2 before run10."""
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", name)]


MANIPULATED = "_manipulated"       # Write patterns as shown: <stem>_manipulated.xye
PLOTTER_FILES = (MANIPULATED, "nmf_components", "_nmf")      # name endings of .xy(e) files that are not data


def folder_files(folder, recursive=False):
    """What Open folder lists (model_entries keeps the first MAX_MODELS): the .riet files, else (none there) the plain patterns (DATA_EXTS),
    leaving out files the plotter wrote (PLOTTER_FILES) unless the folder holds nothing else."""
    out = riet_files(folder, recursive)
    if out:
        return out
    data = riet_files(folder, recursive, lambda f: os.path.splitext(f)[1].lower() in DATA_EXTS)
    own = [f for f in data if not os.path.splitext(os.path.basename(f))[0].endswith(PLOTTER_FILES)]
    return own or data


_FOUND = {}        # find_models: folder -> (each file's (path, mtime, size), result)


def find_models(path):
    """The .riet files in the folder of path, for the Model drop-down: [{'path', 'label'}]
    sorted by name; empty if fewer than two. Kept until a file there is added, removed or
    rewritten (a stat each, ~1 µs, not a header read each, ~1 ms): the app asks several times per
    callback."""
    folder = os.path.dirname(os.path.abspath(path))
    files = riet_files(folder)
    try:
        sig = tuple((f, os.path.getmtime(f), os.path.getsize(f)) for f in files)
    except OSError:
        sig = None
    hit = _FOUND.get(folder)
    if sig is not None and hit and hit[0] == sig:
        return hit[1]
    out = model_entries(files)
    out = out if len(out) > 1 else []
    if sig is not None:
        _FOUND[folder] = (sig, out)
    return out


class Dataset:
    """What is plotted: a .riet file, the .inp that writes .riet files (one pattern each), a plain
    observed pattern (.xy/.xye/.raw), or nothing (library sticks only). Library phases are
    loaded on demand by library()."""

    def __init__(self, path=None, wavelength=None, lib_dir=""):
        self.wavelength, self.lib_dir = wavelength, lib_dir
        self._lib_cache, self.lib_errors = {}, []
        self.open(path)

    @property
    def inp(self):
        """The .inp opened, or None when another kind of file is."""
        return self.source if self.kind == "inp" else None

    @property
    def home(self):
        """Folder for settings and exports."""
        return os.path.dirname(self.source) if self.source else os.getcwd()

    @property
    def label(self):
        """The file's name for the page."""
        return os.path.basename(self.source) if self.source else "No file loaded"

    def pattern(self, st):
        """The pattern settings st show (the last one if the number is past the end)."""
        return self.patterns[min(int(st.get("pattern") or 0), len(self.patterns) - 1)]

    def open(self, path):
        """Show path (None = library sticks only). On failure the current data are kept."""
        old = dict(self.__dict__)
        self.source, self.kind = (os.path.abspath(path) if path else None), file_kind(path)
        try:
            self.reload()
        except Exception:
            self.__dict__.update(old)
            raise

    def reload(self):
        """Read the files again. The patterns are replaced only when the read succeeds (a .riet
        TOPAS is still writing leaves the old ones shown), and in one step, so a callback running
        at the same time never sees a half-filled list."""
        errors = []
        if self.kind == "inp":
            specs = self._outputs()
            if not specs:
                raise ValueError("no Rietveld_Plot_Pattern(...) call found in the .inp "
                                 "(add Rietveld_Plot_Pattern in the xdd and Rietveld_Plot_Str / Rietveld_Plot_hkl / "
                                 "Rietveld_Plot_Phase in each phase; "
                                 "the macros are in topasaid_macros.inc)")
            patterns = []
            for s in specs:
                try:
                    patterns.append(Pattern.from_riet(s["file"], s["name"], s["warnings"]))
                except OSError:
                    errors.append(f"missing {s['file']} (run TOPAS?)")
                except ValueError as e:
                    errors.append(str(e))
            if not patterns:
                raise ValueError("; ".join(errors))
        elif self.kind == "fit":
            patterns = [Pattern.from_riet(self.source)]
        else:
            # wavelength: --wavelength, else the file's header (Bruker RAW), else the library's
            hdr = header_wavelength(self.source) if self.kind == "xy" and not self.wavelength else None
            lam = self.wavelength or hdr or lib_wavelength(self.lib_dir)
            if self.kind == "xy":
                patterns = Pattern.from_xy_ranges(self.source, lam)   # a multi-range .raw: one per range
                if lam and not self.wavelength and not hdr:     # once, not per range
                    patterns[0].warnings.append(f"wavelength {lam:g} Å from the library (give --wavelength)")
            else:
                patterns = [Pattern.empty(lam or 1.540596)]
        self.patterns, self.errors = patterns, errors
        self.signature = self._signature()

    def _outputs(self):
        """find_outputs of the .inp, parsed again only when the .inp changes (the 2 s auto-reload
        watch asks for it each time)."""
        try:
            key = (self.source, os.path.getmtime(self.source), os.path.getsize(self.source))
        except OSError:
            key = None
        if key is None or getattr(self, "_out_key", None) != key:
            self._out_specs, self._out_key = find_outputs(self.source), key
        return self._out_specs

    def _watched(self):
        """The files whose changes matter: the one opened and, for an .inp, the .riet files it writes."""
        if self.kind == "inp":
            return [self.source] + [s["file"] for s in self._outputs()]
        return [self.source] if self.source else []

    @property
    def riet(self):
        """The .riet file shown (for an .inp, that of its first readable pattern), else None."""
        return self.patterns[0].file if self.kind in ("inp", "fit") else None

    @property
    def model_file(self):
        """The file that stands for this one in the Model list: the .riet shown, else a plain
        pattern file itself; None for nothing loaded."""
        return self.riet if self.kind in ("inp", "fit") else (self.source if self.kind == "xy" else None)

    def _signature(self):
        """Each watched file with its time and size, to compare (None where it is missing)."""
        sig = []
        for f in self._watched():
            try:
                sig.append((f, os.path.getmtime(f), os.path.getsize(f)))
            except OSError:
                sig.append((f, None, None))
        return sig

    def changed(self):
        """Data files changed since loading (the library is not watched)."""
        try:
            return self._signature() != self.signature
        except OSError:
            return False

    def library(self, st):
        """LibPhase/PeakPhase objects for the ids, stick files and peak lists in st['lib_ids']
        (cached; a file is re-read when it changes; errors in lib_errors)."""
        ldir = (st.get("lib_dir") or "").strip() or self.lib_dir
        out, errs, names = [], [], set()
        for spec in lib_specs(st):
            try:
                mtime = os.path.getmtime(spec) if os.path.isfile(spec) else None
            except OSError:
                mtime = None
            key = (ldir, spec, mtime)
            if key not in self._lib_cache:
                try:
                    self._lib_cache[key] = (load_lib_file(spec) if is_tick_file(spec)
                                            else LibPhase.from_db(ldir, spec))
                except (OSError, ValueError) as e:
                    self._lib_cache[key] = str(e)
                except Exception as e:                      # noqa: BLE001 - bad db etc.
                    self._lib_cache[key] = f"{spec}: {e}"
            v = self._lib_cache[key]
            if isinstance(v, str):
                errs.append(v)
            elif v.name not in names:
                v.spec = spec                               # the line in lib_ids it came from
                out.append(v)
                names.add(v.name)
        self.lib_errors = errs
        return out


# --------------------------------------------------------------------------
# Settings
# --------------------------------------------------------------------------
def settings_path(inp):
    """<stem>_rplot.json next to the .inp or data file; library_sticks_rplot.json in the
    current folder when there is neither (sticks only)."""
    if not inp:
        return os.path.join(os.getcwd(), "library_sticks_rplot.json")
    return os.path.splitext(os.path.abspath(inp))[0] + "_rplot.json"


# settings that belong to one refinement and never go into the user-wide defaults
INP_ONLY_KEYS = {"pattern", "phases", "view", "colors", "zoom", "title", "xlabel", "ylabel",
                 "lib_ids", "lib_min_rel", "lib_dir", "lib_show", "lib_mode", "lib_dash", "lib_on", "lib_scale", "lib_color", "lib_pos"}


def load_settings(inp, extra=None):
    """Built-in DEFAULTS <- user defaults (~/.topas_rplot_defaults.json) <- the .inp's
    <stem>_rplot.json (or --settings FILE). --settings none = built-in defaults only. A file that
    cannot be read (damaged, or not JSON) is left out, with a note on the console."""
    st = copy.deepcopy(DEFAULTS)
    layers = [] if extra == "none" else [USER_DEFAULTS, extra or settings_path(inp)]
    for p in layers:
        if os.path.exists(p):
            try:
                with open(p, encoding="utf-8") as fh:
                    st.update({k: v for k, v in json.load(fh).items() if k in DEFAULTS})
            except (OSError, ValueError, AttributeError) as e:
                print(f"topasaid_plotter: settings file {p} could not be read, so it is not used: {e}")
    return st


def save_user_defaults(st):
    """Save as my defaults: the style and display settings. Keys of the file that are not
    settings stay as they were (the default library folder saved by Set as default, and any
    other switch kept there)."""
    try:
        with open(USER_DEFAULTS, encoding="utf-8") as fh:
            old = json.load(fh)
    except (OSError, ValueError):
        old = {}
    out = {k: v for k, v in (old.items() if isinstance(old, dict) else []) if k not in DEFAULTS}
    out.update({k: st.get(k) for k in DEFAULTS if k not in INP_ONLY_KEYS})
    lib = default_lib_dir()
    if lib:
        out[LIB_DEFAULT_KEY] = lib
    write_json(USER_DEFAULTS, out)


def save_settings(inp, st):
    """Save the settings st beside the file opened (settings_path)."""
    write_json(settings_path(inp), {k: st.get(k) for k in DEFAULTS})


def parse_set(items, st):
    """Put --set's KEY=VALUE items into st: values as JSON, else as text (lists split at commas)."""
    for it in items or []:
        k, _, v = it.partition("=")
        if k not in DEFAULTS:
            raise SystemExit(f"--set: unknown key {k!r}; keys: {', '.join(DEFAULTS)}")
        try:
            st[k] = json.loads(v)
        except json.JSONDecodeError:
            st[k] = v.split(",") if k in ("show", "phases", "lib_on") else v
