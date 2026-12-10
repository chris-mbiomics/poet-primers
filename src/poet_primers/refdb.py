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

Databases added or removed in the interface are written to ``databases.ini``
(see :meth:`Registry.add`); the file is edited line by line, so comments and
other sections are kept. Parsed files are cached by path, size and
modification time.
"""

from __future__ import annotations

import configparser
import os
import sys
import tempfile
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
    source: str  # "config", "environment" or "command line"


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


SECTION = "databases"
#: Longest database name accepted by :func:`check_name`.
MAX_NAME = 100


def _config_parser() -> configparser.ConfigParser:
    parser = configparser.ConfigParser(interpolation=None)
    parser.optionxform = str  # type: ignore[assignment,method-assign]
    return parser


def check_name(name: str) -> str:
    """``name`` if it can be a key in ``databases.ini``.

    Raises:
        ValueError: empty, too long, or not representable as an INI key.
    """
    if not name:
        raise ValueError("Enter a name for the database")
    if len(name) > MAX_NAME:
        raise ValueError(f"Database names are at most {MAX_NAME} characters")
    if name != name.strip() or any(c in name for c in "=:\r\n") or name[0] in "[#;":
        raise ValueError(
            f"{name!r}: database names cannot contain '=', ':' or line breaks, "
            "or start with '[', '#' or ';'"
        )
    return name


def _check_fasta(file: Path) -> None:
    """Raises ValueError unless ``file`` is a readable file that starts like FASTA."""
    if not file.is_file():
        raise ValueError(f"{file}: no such file")
    try:
        with file.open("rb") as handle:
            head = handle.read(65536)
    except OSError as exc:
        raise ValueError(f"{file}: cannot read ({exc.strerror})") from exc
    first = next((line.strip() for line in head.splitlines() if line.strip()), b"")
    if not first.lstrip(b"\xef\xbb\xbf").startswith(b">"):
        raise ValueError(f"{file}: not a FASTA file (it should start with a '>' header)")


def _option_key(line: str) -> str | None:
    """The key a ``databases.ini`` line sets, or None (blank, comment, continuation)."""
    if not line.strip() or line[0].isspace() or line.lstrip()[0] in "#;[":
        return None
    cut = min((i for i in (line.find("="), line.find(":")) if i >= 0), default=-1)
    return line[:cut].strip() if cut >= 0 else line.strip()


def _section_bounds(lines: list[str]) -> tuple[int, int] | None:
    """Line range of the body of ``[databases]`` (header excluded), if present."""
    start = None
    for i, line in enumerate(lines):
        if line.startswith("[") and "]" in line:
            if start is not None:
                return start, i
            if line[1 : line.index("]")] == SECTION:
                start = i + 1
    return None if start is None else (start, len(lines))


def _add_option(text: str, name: str, path: str) -> str:
    """``text`` with ``name = path`` appended to its ``[databases]`` section."""
    lines = text.splitlines(keepends=True)
    if lines and not lines[-1].endswith(("\n", "\r")):
        lines[-1] += "\n"
    entry = f"{name} = {path}\n"
    bounds = _section_bounds(lines)
    if bounds is None:
        if lines and lines[-1].strip():
            lines.append("\n")
        return "".join([*lines, f"[{SECTION}]\n", entry])
    start, end = bounds
    while end > start and not lines[end - 1].strip():
        end -= 1
    lines.insert(end, entry)
    return "".join(lines)


def _remove_option(text: str, name: str) -> str:
    """``text`` without the ``[databases]`` entry ``name`` (and its continuation lines).

    Raises:
        KeyError: no such entry.
    """
    lines = text.splitlines(keepends=True)
    bounds = _section_bounds(lines)
    if bounds is not None:
        start, end = bounds
        for i in range(start, end):
            if _option_key(lines[i]) == name:
                stop = i + 1
                while stop < end and lines[stop][:1].isspace() and lines[stop].strip():
                    stop += 1
                return "".join(lines[:i] + lines[stop:])
    raise KeyError(name)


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
        self._cache: dict[str, tuple[tuple[int, int], FastaSet]] = {}
        self._lock = threading.Lock()
        self._write_lock = threading.Lock()

    def databases(self) -> list[Database]:
        """Every configured database (later sources override earlier names)."""
        found: dict[str, Database] = {}
        if self._config.is_file():
            parser = _config_parser()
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
        return list(found.values())

    @property
    def config(self) -> Path:
        """The ``databases.ini`` that :meth:`add` and :meth:`remove` edit."""
        return self._config

    def add(self, name: str, path: str) -> Database:
        """Add a FASTA file to ``databases.ini`` (created if missing).

        ``name`` defaults to the file name without extension.

        Raises:
            ValueError: invalid name, name or file already listed, not a
                readable FASTA file, or an unreadable ``databases.ini``.
        """
        path = path.strip()
        if not path:
            raise ValueError("Enter the path of a FASTA file")
        if any(c in path for c in "\r\n"):
            raise ValueError("The path must be on one line")
        file = Path(path).expanduser()
        if not file.is_absolute():
            raise ValueError(f"{path}: give the full path of the file")
        file = file.resolve()
        name = check_name(name.strip() or file.stem)
        with self._write_lock:
            listed = self.databases()
            if any(db.name == name for db in listed):
                raise ValueError(f"A database named {name!r} already exists")
            for db in listed:
                if os.path.normcase(db.path) == os.path.normcase(str(file)):
                    raise ValueError(f"{file} is already listed as {db.name!r}")
            _check_fasta(file)
            self._write(_add_option(self._read_config(), name, str(file)))
        return Database(name, str(file), "config")

    def remove(self, name: str) -> None:
        """Remove a database from ``databases.ini`` (the FASTA file is kept).

        Raises:
            KeyError: ``name`` is not listed in ``databases.ini``.
            ValueError: unreadable ``databases.ini``.
        """
        with self._write_lock:
            self._write(_remove_option(self._read_config(), name))

    def _read_config(self) -> str:
        try:
            return self._config.read_text(encoding="utf-8")
        except FileNotFoundError:
            return ""
        except OSError as exc:
            raise ValueError(f"Cannot read {self._config}: {exc.strerror}") from exc

    def _write(self, text: str) -> None:
        """Replace ``databases.ini`` atomically, once ``text`` is known to parse."""
        try:
            _config_parser().read_string(text, source=str(self._config))
        except configparser.Error as exc:
            raise ValueError(f"Cannot update {self._config}: {exc}") from exc
        try:
            self._config.parent.mkdir(parents=True, exist_ok=True)
            fd, tmp = tempfile.mkstemp(dir=self._config.parent, prefix=".databases-")
            try:
                with os.fdopen(fd, "w", encoding="utf-8", newline="") as out:
                    out.write(text)
                os.replace(tmp, self._config)
            except BaseException:
                os.unlink(tmp)
                raise
        except OSError as exc:
            raise ValueError(f"Cannot write {self._config}: {exc.strerror}") from exc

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
