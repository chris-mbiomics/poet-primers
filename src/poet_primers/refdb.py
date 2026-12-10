"""Reference sequence databases read from local files (for the OligoN-Design tab).

Databases are FASTA files on this computer, listed by name so the web API
never accepts a file path: only names from this registry can be read, even
when the server listens on other interfaces. Sources, in order:

1. ``databases.ini`` in the per-user configuration directory
   (``~/.config/poet-primers`` on Linux, ``%APPDATA%\\poet-primers`` on
   Windows, ``~/Library/Application Support/poet-primers`` on macOS)::

       [databases]
       SILVA 16S subset = /data/silva_subset.fasta

2. ``POET_REFERENCE_DBS``: ``name=path`` entries separated by the platform's
   path separator (``:`` or ``;``).
3. ``poet-primers serve --reference-db NAME=PATH`` (repeatable).
4. Files picked in the desktop window's Open dialog during this session.

Parsed files are cached by path, size and modification time.
"""

from __future__ import annotations

import configparser
import os
import sys
import threading
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

from .oligon import FastaSet, parse_fasta

CONFIG_NAME = "databases.ini"
ENV_VAR = "POET_REFERENCE_DBS"


def config_dir() -> Path:
    """Per-user configuration directory of POET."""
    if sys.platform == "win32":
        base = Path(os.environ.get("APPDATA") or Path.home() / "AppData" / "Roaming")
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Application Support"
    else:
        base = Path(os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config")
    return base / "poet-primers"


def config_file() -> Path:
    return config_dir() / CONFIG_NAME


@dataclass(frozen=True)
class Database:
    name: str
    path: str
    source: str  # "config", "environment", "command line" or "session"


def parse_spec(spec: str) -> tuple[str, str]:
    """``NAME=PATH`` (or just ``PATH``, named after the file).

    Raises:
        ValueError: if the path is empty.
    """
    name, sep, path = spec.partition("=")
    if not sep:
        path, name = spec, Path(spec).stem
    name, path = name.strip(), path.strip()
    if not path:
        raise ValueError(f"Reference database {spec!r}: no file given")
    return name or Path(path).stem, path


class Registry:
    """Named reference databases and a cache of their parsed contents."""

    def __init__(
        self,
        extra: Iterable[str] = (),
        *,
        config: Path | None = None,
        environ: str | None = None,
    ) -> None:
        self._config = config if config is not None else config_file()
        self._environ = os.environ.get(ENV_VAR, "") if environ is None else environ
        self._extra = [parse_spec(s) for s in extra]
        self._session: dict[str, str] = {}
        self._cache: dict[str, tuple[tuple[int, int], FastaSet]] = {}
        self._lock = threading.Lock()

    def databases(self) -> list[Database]:
        """Every configured database (later sources override earlier names)."""
        found: dict[str, Database] = {}
        if self._config.is_file():
            parser = configparser.ConfigParser(interpolation=None)
            parser.optionxform = str  # type: ignore[assignment,method-assign]
            try:
                parser.read(self._config, encoding="utf-8")
            except configparser.Error:
                parser = configparser.ConfigParser()
            if parser.has_section("databases"):
                for name, path in parser.items("databases"):
                    found[name] = Database(name, os.path.expanduser(path), "config")
        for entry in filter(None, self._environ.split(os.pathsep)):
            name, path = parse_spec(entry)
            found[name] = Database(name, os.path.expanduser(path), "environment")
        for name, path in self._extra:
            found[name] = Database(name, os.path.expanduser(path), "command line")
        for name, path in self._session.items():
            found[name] = Database(name, path, "session")
        return list(found.values())

    def add_session(self, path: str) -> Database:
        """Register a file picked in the desktop window (until the app closes)."""
        resolved = str(Path(path).expanduser().resolve())
        name = Path(resolved).name
        taken = {d.name for d in self.databases() if d.path != resolved}
        base, n = name, 2
        while name in taken:
            name = f"{base} ({n})"
            n += 1
        self._session[name] = resolved
        return Database(name, resolved, "session")

    def get(self, name: str) -> Database:
        """Raises: KeyError for an unknown name."""
        for db in self.databases():
            if db.name == name:
                return db
        raise KeyError(name)

    def load(self, name: str) -> FastaSet:
        """Parsed records of a database (cached while the file is unchanged).

        Raises:
            KeyError: unknown name.
            ValueError: unreadable file or not FASTA.
        """
        db = self.get(name)
        try:
            stat = os.stat(db.path)
        except OSError as exc:
            raise ValueError(f"Reference database {name!r}: cannot read {db.path}") from exc
        key = (stat.st_size, stat.st_mtime_ns)
        with self._lock:
            cached = self._cache.get(db.path)
            if cached is not None and cached[0] == key:
                return cached[1]
        try:
            text = Path(db.path).read_text(encoding="utf-8", errors="replace")
        except OSError as exc:
            raise ValueError(f"Reference database {name!r}: cannot read {db.path}") from exc
        parsed = parse_fasta(text, label=f"database {name!r}")
        with self._lock:
            self._cache[db.path] = (key, parsed)
        return parsed
