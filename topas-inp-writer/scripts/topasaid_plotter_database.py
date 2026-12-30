"""RietApp's Settings panel (a mixin of topasaid_plotter.RietApp): the buttons that save the
settings (their callbacks are in topasaid_plotter_save.py), and download a ready-made search-match
database in a pop-up and make it the default library. The download itself is get_database.py.

State: self.db_list (the databases on offer, read when the pop-up opens), self.db_job (the running
Download; its progress is sent by the db_tick timer), self.db_end (the last one's outcome, sent again to
a tick that comes after it: the page drops an answer when the next tick has already been sent).
"""
import os

import dash_bootstrap_components as dbc
from dash import dcc, html, Input, no_update, Output, State
from dash.exceptions import PreventUpdate

import get_database as GD
from plot_library import set_default_lib_dir
from topasaid_plotter_ui import _bar, _btn, _note, _section, _sub, _text, _tip, ask_open_paths

LATER = "not available yet"


class Database:
    """The library download part of RietApp: the Settings panel, its pop-up and the download job (get_database).
    State: db_list (the databases on offer), db_job (the download going on), db_end (its answer)."""
    db_list, db_job, db_end = (), None, None

    # ---- the panel and the pop-up -----------------------------------------------------------------
    def settings_section(self):
        """The Settings panel: save the settings, and Download database…."""
        return _section([
            self.save_settings_group(),
            _sub("Search-match database"),
            _note("A ready-made library of structures from the Crystallography Open Database, for Search match."),
            _bar(_btn("Download database…", "db_open", primary=True)),
            _tip("db_open", "Choose a database and where to keep it. It becomes the default library.\n"
                            "Libraries you already have are not changed."),
        ])

    def database_popup(self):
        """In the page itself, not in the panel, so it stays when another panel is shown."""
        busy = self.db_job is not None
        return html.Div([
            dcc.Interval(id="db_tick", interval=400, disabled=not busy),
            dbc.Modal(id="db_modal", is_open=busy, backdrop="static", keyboard=False, centered=True, children=[
                dbc.ModalHeader(dbc.ModalTitle("Download a database"), close_button=False),
                dbc.ModalBody([
                    html.Div("Install", className="rp-sub"),
                    dbc.RadioItems(id="db_pick", options=self.db_options(), value=None),
                    html.Div("Keep it in", className="rp-sub"),
                    _bar(_text("db_root", GD.default_root(), w="auto", className="flex-grow-1"),
                         _btn("Browse…", "db_browse")),
                    _note("Each database gets a folder of its own there."),
                    dbc.Progress(id="db_prog", value=0, className="rp-prog", style={"display": "none"}),
                    html.Div(id="db_msg", style={"marginTop": "8px", "overflowWrap": "anywhere"})]),
                dbc.ModalFooter([_btn("Download", "db_get", primary=True, disabled=True), _btn("Close", "db_close")])])])

    def db_options(self):
        """The pop-up's choices: each database with its size; those not out yet cannot be picked."""
        out = []
        for d in self.db_list:
            n = f"{d['entries']:,} entries, " if isinstance(d.get("entries"), int) else ""
            size = GD.size_text(d["bytes"]) if isinstance(d.get("bytes"), int) else "?"
            out.append({"label": f"{d.get('name', d.get('id'))} ({n}{size})" + ("" if d["available"] else f": {LATER}"),
                        "value": d.get("id"), "disabled": not d["available"]})
        return out

    # ---- callbacks --------------------------------------------------------------------------------
    def database_callbacks(self):
        """The pop-up: open it, browse for a folder, start the download, show its progress, and close or
        cancel."""
        app = self.app
        hide = {"display": "none"}

        @app.callback(Output("db_modal", "is_open"), Output("db_pick", "options"), Output("db_pick", "value"),
                      Output("db_msg", "children"), Output("db_get", "disabled"), Output("db_prog", "style"),
                      Output("db_root", "value", allow_duplicate=True),
                      Input("db_open", "n_clicks"), State("db_root", "value"), prevent_initial_call=True, locked=False)
        def db_open(_n, root):
            """The pop-up, with the databases on offer now (the usual ones when the list cannot be read:
            Download then tries the list again); the first one available is picked."""
            if self.db_job is not None:                 # still downloading (e.g. another tab)
                return (True,) + (no_update,) * 6
            msg = ""
            try:
                self.db_list = GD.read_list()
            except GD.Failed as e:
                self.db_list, msg = GD.usual_list(), f"{e} Download tries again."
            first = next((d["id"] for d in self.db_list if d["available"]), None)
            root = no_update if (root or "").strip() else GD.default_root()
            return (True, self.db_options(), first, msg if first else "No database is available yet.", first is None, hide,
                    root)

        @app.callback(Output("db_root", "value"), Input("db_browse", "n_clicks"), State("db_root", "value"),
                      prevent_initial_call=True, locked=False)
        def db_browse(_n, root):
            root, made = (root or "").strip() or GD.default_root(), False
            if not os.path.isdir(root):                 # the dialog can only start in a folder that exists
                try:
                    os.mkdir(root)
                    made = True
                except OSError:
                    pass
            try:
                got = ask_open_paths(root if os.path.isdir(root) else os.path.expanduser("~"), folder=True,
                                     title="Folder to keep databases in")
            except Exception:                           # noqa: BLE001 - no dialog here: type it
                return no_update
            finally:
                if made:                                # the download makes it again
                    try:
                        os.rmdir(root)                  # only when empty
                    except OSError:
                        pass
            return os.path.normpath(got[0]) if got else no_update

        @app.callback(Output("db_tick", "disabled"), Output("db_msg", "children", allow_duplicate=True),
                      Output("db_get", "disabled", allow_duplicate=True), Output("db_close", "children"),
                      Input("db_get", "n_clicks"), State("db_pick", "value"), State("db_root", "value"),
                      prevent_initial_call=True, locked=False)
        def db_get(_n, pick, root):
            if self.db_job is not None:
                raise PreventUpdate
            if not any(d.get("url") for d in self.db_list):     # the usual list: it has no addresses
                try:
                    self.db_list = GD.read_list()
                except GD.Failed as e:
                    return True, f"Nothing was downloaded. {e}", False, "Close"
                if self.db_job is not None:             # pressed twice
                    raise PreventUpdate
            d = next((d for d in self.db_list if d.get("id") == pick and d["available"]), None)
            if d is None:
                return True, "Choose a database that is available.", False, "Close"
            try:
                root = GD.check_root(root)
            except GD.Failed as e:
                return True, str(e), False, "Close"
            self.db_end = None
            self.db_job = GD.Download(d, root)
            self.db_job.start()
            return False, "Connecting…", True, "Stop"

        @app.callback(Output("db_tick", "disabled", allow_duplicate=True),
                      Output("db_msg", "children", allow_duplicate=True), Output("db_prog", "value"),
                      Output("db_prog", "style", allow_duplicate=True), Output("db_get", "disabled", allow_duplicate=True),
                      Output("db_close", "children", allow_duplicate=True), Output("db_status", "children"),
                      Output("lib_dir", "value", allow_duplicate=True), Output("lib_dir", "placeholder", allow_duplicate=True),
                      Input("db_tick", "n_intervals"), prevent_initial_call=True)
        def db_tick(_n):
            """The progress; at the end the new database becomes the default library: saved, used by a
            blank Library box, and the box blanked."""
            job, keep = self.db_job, (no_update,) * 3
            if job is None:
                return self.db_end or (True,) + (no_update,) * 8
            if job.is_alive():
                return (False, f"{job.done / 1e6:.1f} of {job.total / 1e6:.1f} MB", round(100 * job.done / job.total), {},
                        True, "Stop") + keep
            self.db_end = finished(job, keep)
            self.db_job = None
            return self.db_end

        def finished(job, keep):
            """db_tick's outputs at the end of a download."""
            if job.error:
                msg = "Stopped: nothing was installed." if job.error == "stopped" else job.error
                return (True, msg, 0, hide, False, "Close") + keep
            name = f"{job.d.get('name', job.d['id'])} {job.d['version']}"
            did = "is already there" if job.existed else "installed"
            try:
                set_default_lib_dir(job.path)
            except OSError as e:
                return (True, f"{name} {did}: {job.path}. It could not be made the default ({e}): pick it with Select "
                        "database (Search match).", 100, hide, False, "Close") + keep
            self.ds.lib_dir = job.path                  # a blank Library box now means this one
            msg = f"{name} {did}. It is now the default library: {job.path}"
            return True, msg, 100, hide, True, "Close", msg, "", job.path

        @app.callback(Output("db_modal", "is_open", allow_duplicate=True), Input("db_close", "n_clicks"),
                      prevent_initial_call=True)
        def db_close(_n):
            """Close; while a download runs the button is Stop, and the pop-up stays to say so."""
            if self.db_job is not None:
                self.db_job.stop()
                return no_update
            return False
