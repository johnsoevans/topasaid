"""Download a ready-made PXRD database (COD entries, compressed library) for search-match.

The list of databases (name, version, size, checksum, address) is databases.json in the topasaid
repository's database/ folder, read when the user asks for it: a new database needs no new
plotter. The files themselves are attached to a GitHub release (database/README.md there says how).

A database goes in its own folder, ROOT/<id>_<version>/, under a temporary name until its size and
checksum are right. Nothing that exists is overwritten. No Dash here: the plotter's Settings panel
(topasaid_plotter_database.py) shows it. From a terminal, or for Claude:

    python get_database.py                          # what is on offer, and the default library now
    python get_database.py inorganic [--to FOLDER]  # download it (default folder ~/topasaid_database)

The database becomes the default library of the plotter and of search-match's screen, unless
another one is saved already: --default then replaces it.

$TOPASAID_DATABASES: another databases.json (a path or address), for testing.
"""
import argparse
import hashlib
import json
import os
import re
import shutil
import sys
import threading
import urllib.error
import urllib.parse
import urllib.request

import pxrd_compressed as PC

LIST_URL = "https://raw.githubusercontent.com/johnsoevans/topasaid/master/database/databases.json"
LIST_ENV = "TOPASAID_DATABASES"
AGENT = {"User-Agent": "TopasAId-plotter"}
USUAL = (                       # shown when the list cannot be read: id, name, entries, bytes, can be picked
    ("inorganic", "Inorganic", 59_295, 6_291_456, True),
    ("all", "Inorganic and organic", 479_953, 48_300_032, True),
    ("cifs", "Inorganic and organic, with CIFs", 479_953, 1_826_600_000, False))
TIMEOUT = 30                    # s without an answer
CHUNK = 256 * 1024


class Failed(Exception):
    """A download that cannot go on: the message for the user."""


def default_root():
    """The folder offered for the databases: ~/topasaid_database."""
    return PC.database_root()


def size_text(n):
    """n bytes as 'x.x GB' or 'x MB'."""
    return f"{n / 1e9:.1f} GB" if n >= 1e9 else f"{n / 1e6:.0f} MB"


def _why(e):
    """A download error in a few words."""
    if isinstance(e, urllib.error.HTTPError):
        return "not found there" if e.code == 404 else f"the server answered {e.code}"
    return str(getattr(e, "reason", None) or e) or type(e).__name__


def read_list():
    """The databases on offer: [{id, name, version, available, entries, file, url, bytes, sha256, note}].
    An entry without all it needs is returned as not available."""
    src = os.environ.get(LIST_ENV, "").strip()
    try:
        if src and os.path.isfile(src):
            with open(src, encoding="utf-8") as fh:
                got = json.load(fh)
        else:
            with urllib.request.urlopen(urllib.request.Request(src or LIST_URL, headers=AGENT), timeout=TIMEOUT) as r:
                got = json.loads(r.read(1_000_000).decode("utf-8"))
        rows = [dict(d) for d in got["databases"]]
    except (OSError, ValueError) as e:
        raise Failed(f"Could not read the list of databases: {_why(e)}.") from e
    except (KeyError, TypeError) as e:
        raise Failed("The list of databases is not in a form this version understands: update TopasAId.") from e
    test = bool(src)
    for d in rows:
        ok = (re.fullmatch(r"[a-z0-9_-]+", str(d.get("id", ""))) and re.fullmatch(r"[A-Za-z0-9_-]+", str(d.get("version", "")))
              and re.fullmatch(r"[A-Za-z0-9_-]+\.sqlite", str(d.get("file", "")))
              and re.fullmatch(r"[0-9a-f]{64}", str(d.get("sha256", "")))
              and isinstance(d.get("bytes"), int) and d["bytes"] > 0
              and urllib.parse.urlparse(str(d.get("url", ""))).scheme in (("https", "http") if test else ("https",)))
        d["available"] = bool(d.get("available") and ok)
    return rows


def usual_list():
    """The usual databases, without addresses: something to show when read_list fails."""
    return [{"id": i, "name": n, "entries": e, "bytes": b, "available": ok} for i, n, e, b, ok in USUAL]


def check_root(root):
    """The folder to put databases in, made absolute; Failed when it cannot be used."""
    root = os.path.expanduser((root or "").strip().strip('"'))
    if not root:
        raise Failed("Give a folder.")
    if not os.path.isabs(root):
        raise Failed("Give the folder's whole path, e.g. " + default_root())
    if "'" in root:
        raise Failed("The folder's path must not contain an apostrophe (TOPAS cannot read it).")
    return os.path.normpath(root)


def sha256_of(path):
    """A file's SHA-256, as hex, read in pieces."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(CHUNK), b""):
            h.update(b)
    return h.hexdigest()


class Download(threading.Thread):
    """Download database d (an entry of read_list) into a folder of its own under root. start(); then
    done / total bytes while is_alive(); stop() ends it. Afterwards path (the database file) or
    error (a message; 'stopped' when stopped); existed: it was there already."""

    def __init__(self, d, root):
        super().__init__(daemon=True)
        self.d, self.root = d, root
        self.done, self.total = 0, d["bytes"]
        self.path = self.error = None
        self.existed, self._stop_asked = False, False

    def stop(self):
        """Ask the download to stop."""
        self._stop_asked = True

    def run(self):
        """The thread: download and check the file; sets path, or error (a message)."""
        try:
            self.path = self._get()
        except Failed as e:
            self.error = str(e)
        except (OSError, ValueError) as e:
            self.error = (f"Download failed: {_why(e)}. You can also download {self.d['url']} in a browser and pick "
                          "the file with Select database (Search match).")
        except Exception as e:                          # noqa: BLE001 - shown in the pop-up
            self.error = f"Download failed: {e}"

    def _folder(self):
        """The folder to use, or the file if this very database is there already. A different file of
        that name (e.g. with the user's own CIFs added) is left alone: the next free folder is used."""
        base = os.path.join(self.root, f"{self.d['id']}_{self.d['version']}")
        for n in range(1, 100):
            folder = base if n == 1 else f"{base}_{n}"
            path = os.path.join(folder, self.d["file"])
            if not os.path.exists(path):
                return folder, None
            if os.path.getsize(path) == self.total and sha256_of(path) == self.d["sha256"]:
                return folder, path
        raise Failed(f"Too many copies in {self.root}.")

    def _get(self):
        """Download to a .part file, check it and rename it; returns the library's path (one already there is
        used as it is). Failed: a message for the user."""
        folder, there = self._folder()
        if there:
            self.existed, self.done = True, self.total
            return there
        os.makedirs(folder, exist_ok=True)
        if shutil.disk_usage(folder).free < self.total * 1.1:
            raise Failed(f"Not enough room in {folder}: {size_text(self.total)} needed.")
        path = os.path.join(folder, self.d["file"])
        part = f"{path}.{os.getpid()}.part"
        try:
            h = hashlib.sha256()
            with urllib.request.urlopen(urllib.request.Request(self.d["url"], headers=AGENT), timeout=TIMEOUT) as r, \
                    open(part, "wb") as fh:
                for b in iter(lambda: r.read(CHUNK), b""):
                    if self._stop_asked:
                        raise Failed("stopped")
                    fh.write(b)
                    h.update(b)
                    self.done += len(b)
                    if self.done > self.total:
                        break
            if self.done != self.total or h.hexdigest() != self.d["sha256"]:
                raise Failed("The downloaded file is incomplete or not the one expected; it was not kept. Try again.")
            if PC.file_format(part) != PC.FORMAT:
                raise Failed("The downloaded file is not a database this version can read: update TopasAId.")
            if self._stop_asked:
                raise Failed("stopped")
            os.replace(part, path)
        finally:
            if os.path.exists(part):
                try:
                    os.remove(part)
                except OSError:
                    pass
            if not os.path.exists(path):
                try:
                    os.rmdir(folder)                    # only when empty
                except OSError:
                    pass
        return path


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------
def show_list(rows, default):
    """Print the databases on offer and the default library."""
    for d in rows:
        n = f"{d['entries']:,} entries, " if isinstance(d.get("entries"), int) else ""
        size = size_text(d["bytes"]) if isinstance(d.get("bytes"), int) else "size not known"
        print(f"{d.get('id')}: {d.get('name')} {d.get('version', '')} ({n}{size})"
              + ("" if d["available"] else ", not available yet"))
    print(f"Default library now: {default or 'none'}")


def main(argv=None):
    """The command line; returns the exit code."""
    from plot_library import default_lib_dir, set_default_lib_dir
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("id", nargs="?", help="the database to download (none: list them)")
    ap.add_argument("--to", metavar="FOLDER", default=default_root(),
                    help="keep it in a folder of its own in here (default %(default)s)")
    ap.add_argument("--default", action="store_true", help="make it the default library even if another is saved")
    a = ap.parse_args(argv)
    saved = default_lib_dir()
    if saved and not os.path.exists(saved):
        print(f"The saved default library has gone: {saved}")
        saved = ""
    try:
        rows = read_list()
        if not a.id:
            show_list(rows, saved)
            return 0
        d = next((d for d in rows if d.get("id") == a.id), None)
        if d is None or not d["available"]:
            raise Failed(f"{a.id}: " + ("not available yet." if d else "no such database.")
                         + " On offer: " + (", ".join(d["id"] for d in rows if d["available"]) or "none") + ".")
        root = check_root(a.to)
    except Failed as e:
        print(f"Nothing was downloaded. {e}", file=sys.stderr)
        return 1
    print(f"Downloading {d.get('name', a.id)} {d['version']} ({size_text(d['bytes'])}) to {root}", flush=True)
    job = Download(d, root)
    job.start()
    try:
        while job.is_alive():
            job.join(0.5)
    except KeyboardInterrupt:
        job.stop()
        job.join()
    if job.error:
        print("Stopped: nothing was installed." if job.error == "stopped" else job.error, file=sys.stderr)
        return 1
    print(f"{'Already there' if job.existed else 'Installed'}: {job.path}")
    if saved and not a.default and os.path.normcase(os.path.abspath(saved)) != os.path.normcase(job.path):
        print(f"The default library is still {saved}. To use this one: --lib \"{job.path}\", or run this again with --default.")
    else:
        try:
            set_default_lib_dir(job.path)
            print("It is now the default library of the plotter and of search-match's screen.")
        except OSError as e:
            print(f"It could not be made the default library ({e}): give it with --lib.")
    env = os.environ.get("TOPAS_SEARCH_LIB", "").strip()
    if env:
        print(f"Note: $TOPAS_SEARCH_LIB is set, and search-match uses that first: {env}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
