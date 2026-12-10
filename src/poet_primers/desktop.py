"""Standalone desktop window: the web interface in a native window via pywebview.

The Flask app is served on localhost from a background thread and shown in a
pywebview window using the platform's web engine (WebKitGTK or Qt WebEngine on
Linux, WebView2 on Windows, WKWebView on macOS). Closing the window stops the
server.
"""

from __future__ import annotations

import importlib.util
import logging
import os
import socket
import sys
import threading
from collections.abc import Sequence
from pathlib import Path
from typing import Any, Literal

from .refdb import Registry

INSTALL_HINT = (
    "install it with: pip install 'poet-primers[desktop]' "
    "(or run 'poet-primers serve --open' for the browser interface)"
)


def _data_dir() -> Path:
    """Per-user directory where the window keeps its localStorage (preferences)."""
    if sys.platform == "win32":
        base = Path(os.environ.get("LOCALAPPDATA") or Path.home() / "AppData" / "Local")
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Application Support"
    else:
        base = Path(os.environ.get("XDG_DATA_HOME") or Path.home() / ".local" / "share")
    return base / "poet-primers" / "webview"


def _gui() -> Literal["qt"] | None:
    """Backend to request from pywebview: Qt on Linux when GTK bindings are missing.

    pywebview tries GTK first on Linux and logs a traceback if PyGObject is absent.
    """
    if sys.platform.startswith("linux") and importlib.util.find_spec("gi") is None:
        if importlib.util.find_spec("qtpy") is not None:
            return "qt"
    return None


def _patch_qt_permissions() -> None:
    """Fix pywebview's Qt permission handler, which aborts the app under PyQt6.

    pywebview (up to at least 6.2) answers QtWebEngine permission requests with
    ``setFeaturePermission(url, feature, 1)``; PyQt6 rejects the bare int, and the
    TypeError raised inside the Qt slot aborts the process. ``navigator.clipboard``
    triggers such a request, so every Copy button crashed the AppImage. Replace the
    handler with one that passes real enum members: grant clipboard access (the
    page's Copy buttons) and deny everything else (camera, microphone, location…).
    """
    try:
        from webview.platforms import qt
    except Exception:  # Qt bindings missing or broken: pywebview reports that itself
        return
    page = getattr(getattr(qt, "BrowserView", None), "WebPage", None)
    if page is None or not hasattr(page, "onFeaturePermissionRequested"):
        return
    feature_enum = qt.QWebPage.Feature
    policy = qt.QWebPage.PermissionPolicy
    allowed = {getattr(feature_enum, "ClipboardReadWrite", None)} - {None}

    def on_feature_permission_requested(self: Any, url: Any, feature: Any) -> None:
        granted = feature in allowed
        self.setFeaturePermission(
            url,
            feature,
            policy.PermissionGrantedByUser if granted else policy.PermissionDeniedByUser,
        )

    page.onFeaturePermissionRequested = on_feature_permission_requested


class _Api:
    """Methods exposed to the page as ``window.pywebview.api``."""

    def __init__(self, webview: Any, registry: Registry | None = None) -> None:
        self._webview = webview
        self._window: Any = None
        self._registry = registry

    def open_database(self) -> dict[str, str] | None:
        """Pick a FASTA file and register it as a reference database for this session.

        The server reads it from disk; its contents never pass through the page.
        """
        if self._window is None or self._registry is None:
            return None
        dialogs = getattr(self._webview, "FileDialog", None)  # pywebview >= 5.4
        kind = dialogs.OPEN if dialogs is not None else self._webview.OPEN_DIALOG
        chosen = self._window.create_file_dialog(
            kind,
            file_types=("FASTA files (*.fasta;*.fa;*.fna;*.fas;*.ffn;*.txt)", "All files (*.*)"),
        )
        if not chosen:
            return None
        path = chosen if isinstance(chosen, str) else chosen[0]
        db = self._registry.add_session(path)
        return {"name": db.name, "path": db.path}

    def save_file(self, filename: str, text: str) -> bool:
        """Ask where to save ``text`` (suggesting ``filename``); False if cancelled."""
        if self._window is None:
            return False
        dialogs = getattr(self._webview, "FileDialog", None)  # pywebview >= 5.4
        kind = dialogs.SAVE if dialogs is not None else self._webview.SAVE_DIALOG
        chosen = self._window.create_file_dialog(kind, save_filename=os.path.basename(filename))
        if not chosen:
            return False
        path = chosen if isinstance(chosen, str) else chosen[0]
        Path(path).write_text(text, encoding="utf-8")
        return True


def _port_free(port: int) -> bool:
    """True if 127.0.0.1:``port`` can be bound (werkzeug exits instead of raising)."""
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe:
        try:
            probe.bind(("127.0.0.1", port))
        except OSError:
            return False
    return True


def run_window(port: int, reference_dbs: Sequence[str] = ()) -> int:
    """Serve the app on ``127.0.0.1:port`` and show it in a desktop window until closed."""
    try:
        import webview
    except ImportError as exc:
        if exc.name == "webview":
            print(f"Error: the desktop window needs pywebview; {INSTALL_HINT}", file=sys.stderr)
        else:  # pywebview is installed, but something it imports is broken
            print(f"Error: pywebview could not be loaded: {exc}", file=sys.stderr)
        return 1
    from werkzeug.serving import make_server

    from .web import create_app

    registry = Registry(reference_dbs)
    app = create_app({"REFERENCE_DBS": registry})
    logging.getLogger("werkzeug").setLevel(logging.WARNING)  # no per-request log lines
    if port == 0 or _port_free(port):
        server = make_server("127.0.0.1", port, app, threaded=True)
    else:  # e.g. a second window: any free port (separate preferences origin)
        server = make_server("127.0.0.1", 0, app, threaded=True)
        print(
            f"Port {port} is in use; using {server.port} instead "
            "(preferences saved under the usual port are not available this session)",
            file=sys.stderr,
        )
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        api = _Api(webview, registry)
        webview.settings["OPEN_EXTERNAL_LINKS_IN_BROWSER"] = True
        api._window = webview.create_window(
            "Primer & Oligo Evaluation Toolkit",
            f"http://127.0.0.1:{server.port}/",
            js_api=api,
            width=1280,
            height=900,
            min_size=(800, 600),
            # pywebview disables text selection by default; results must be selectable and copyable.
            text_select=True,
        )
        storage = _data_dir()
        storage.mkdir(parents=True, exist_ok=True)
        gui = _gui()
        if gui == "qt":
            _patch_qt_permissions()
        webview.start(gui=gui, private_mode=False, storage_path=str(storage))
    finally:
        server.shutdown()
        thread.join(timeout=5)
    return 0
