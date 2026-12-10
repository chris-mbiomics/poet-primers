"""Desktop window mode (``poet-primers serve --window``), tested without a GUI."""

from __future__ import annotations

import sys
import types
import urllib.request
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import pytest

from poet_primers import cli, desktop
from poet_primers.refdb import Registry


@pytest.fixture
def calls(monkeypatch: pytest.MonkeyPatch) -> list[int]:
    seen: list[int] = []

    def fake_run_window(port: int, reference_dbs: Sequence[str] = ()) -> int:
        seen.append(port)
        return 0

    monkeypatch.setattr(desktop, "run_window", fake_run_window)
    return seen


def test_window_default_port(calls: list[int]) -> None:
    assert cli.main(["serve", "--window"]) == 0
    assert calls == [cli.WINDOW_PORT]


def test_window_explicit_port(calls: list[int]) -> None:
    assert cli.main(["serve", "--window", "--port", "9000"]) == 0
    assert calls == [9000]


@pytest.mark.parametrize(
    "extra", [["--debug"], ["--open"], ["--host", "0.0.0.0"]], ids=["debug", "open", "host"]
)
def test_window_rejects_incompatible_options(calls: list[int], extra: list[str]) -> None:
    with pytest.raises(SystemExit) as exc:
        cli.main(["serve", "--window", *extra])
    assert exc.value.code == 2
    assert calls == []


def test_missing_pywebview(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setitem(sys.modules, "webview", None)
    assert desktop.run_window(0) == 1
    assert "poet-primers[desktop]" in capsys.readouterr().err


def test_broken_pywebview_dependency(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """A failing import inside pywebview is reported as such, not as "install pywebview"."""
    import builtins

    real_import = builtins.__import__

    def fake_import(name: str, *args: Any, **kwargs: Any) -> Any:
        if name == "webview":
            raise ImportError("libssl.so.3: version `OPENSSL_3.3.0' not found", name="_ssl")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", fake_import)
    assert desktop.run_window(0) == 1
    err = capsys.readouterr().err
    assert "OPENSSL_3.3.0" in err
    assert "poet-primers[desktop]" not in err


class FakeWindow:
    def __init__(self, result: Any) -> None:
        self.result = result
        self.calls: list[tuple[Any, str]] = []

    def create_file_dialog(self, kind: Any, save_filename: str) -> Any:
        self.calls.append((kind, save_filename))
        return self.result


def test_save_file(tmp_path: Path) -> None:
    target = tmp_path / "out.tsv"
    api = desktop._Api(types.SimpleNamespace(SAVE_DIALOG="save"))
    api._window = FakeWindow(str(target))
    assert api.save_file("../primers.tsv", "a\tb\n")
    assert target.read_text(encoding="utf-8") == "a\tb\n"
    assert api._window.calls == [("save", "primers.tsv")]


def test_save_file_cancelled() -> None:
    api = desktop._Api(types.SimpleNamespace(SAVE_DIALOG="save"))
    api._window = FakeWindow(None)
    assert not api.save_file("x.txt", "x")


class FakeOpenWindow:
    def __init__(self, result: Any) -> None:
        self.result = result
        self.kinds: list[Any] = []

    def create_file_dialog(self, kind: Any, **kwargs: Any) -> Any:
        self.kinds.append(kind)
        return self.result


def test_open_database_registers_path(tmp_path: Path) -> None:
    fasta = tmp_path / "ref.fasta"
    fasta.write_text(">a\nACGT\n")
    registry = Registry(config=tmp_path / "none.ini", environ="")
    api = desktop._Api(types.SimpleNamespace(OPEN_DIALOG="open"), registry)
    api._window = FakeOpenWindow((str(fasta),))
    assert api.open_database() == {"name": "ref.fasta", "path": str(fasta.resolve())}
    assert api._window.kinds == ["open"]
    assert [d.name for d in registry.databases()] == ["ref.fasta"]
    api._window = FakeOpenWindow(None)
    assert api.open_database() is None


def test_run_window_lifecycle(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    """The window loads the page from the background server, which stops on close."""
    seen: dict[str, Any] = {}

    def create_window(title: str, url: str, **kwargs: Any) -> object:
        seen["title"], seen["url"], seen["api"] = title, url, kwargs["js_api"]
        seen["text_select"] = kwargs.get("text_select")
        return object()

    def start(**kwargs: Any) -> None:
        seen["start"] = kwargs
        with urllib.request.urlopen(seen["url"], timeout=5) as response:
            seen["status"] = response.status

    fake = types.SimpleNamespace(
        settings={}, SAVE_DIALOG="save", create_window=create_window, start=start
    )
    monkeypatch.setitem(sys.modules, "webview", fake)
    monkeypatch.setattr(desktop, "_data_dir", lambda: tmp_path / "store")
    monkeypatch.setattr(desktop, "_gui", lambda: None)

    assert desktop.run_window(0) == 0
    assert seen["status"] == 200
    assert seen["title"] == "Primer & Oligo Evaluation Toolkit"
    assert seen["text_select"] is True
    assert seen["start"] == {
        "gui": None,
        "private_mode": False,
        "storage_path": str(tmp_path / "store"),
    }
    assert fake.settings["OPEN_EXTERNAL_LINKS_IN_BROWSER"] is True
    assert (tmp_path / "store").is_dir()
    with pytest.raises(OSError):
        urllib.request.urlopen(seen["url"], timeout=1)


@pytest.mark.parametrize("argv", [[], ["-psn_0_12345"]], ids=["no-args", "macos-psn"])
def test_no_arguments_opens_window(calls: list[int], argv: list[str]) -> None:
    assert cli.main(argv) == 0
    assert calls == [cli.WINDOW_PORT]


def test_arguments_still_reach_cli(capsys: pytest.CaptureFixture[str]) -> None:
    assert cli.main(["analyse", "GAGAATGTGGGCTCTCAAGC"]) == 0
    assert "Forward: GAGAATGTGGGCTCTCAAGC" in capsys.readouterr().out


@pytest.mark.skipif(sys.platform == "win32", reason="hides the console on Windows")
def test_console_hiding_is_noop_elsewhere() -> None:
    from poet_primers._winconsole import hide_if_owned

    assert hide_if_owned() is False


def test_busy_port_falls_back(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """A second window (port taken) starts on another port instead of exiting."""
    import socket

    seen: dict[str, Any] = {}
    fake = types.SimpleNamespace(
        settings={},
        SAVE_DIALOG="save",
        create_window=lambda title, url, **kw: seen.setdefault("url", url),
        start=lambda **kw: None,
    )
    monkeypatch.setitem(sys.modules, "webview", fake)
    monkeypatch.setattr(desktop, "_data_dir", lambda: tmp_path / "store")
    monkeypatch.setattr(desktop, "_gui", lambda: None)
    with socket.socket() as busy:
        busy.bind(("127.0.0.1", 0))
        busy.listen()
        port = busy.getsockname()[1]
        assert desktop.run_window(port) == 0
    assert f":{port}/" not in seen["url"]
    assert f"Port {port} is in use" in capsys.readouterr().err
