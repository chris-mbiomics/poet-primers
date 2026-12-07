"""Stage MAFFT for the standalone POET binaries (OligoN-Design accessibility).

    python packaging/mafft.py        # writes build/mafft/, prints its path

The PyInstaller spec bundles ``build/mafft`` as ``tools/mafft``, where
``poet_primers.oligon_access.find_mafft`` looks first. Layout:

* Linux and macOS: ``bin/mafft`` (the driver script, run with ``bash``) and
  ``libexec/`` (its helper programs, found through ``MAFFT_BINARIES``).
* Windows: the official MAFFT package, run through ``mafft.bat`` (it brings
  its own POSIX shell and tools).

Sources:

* Linux: an installed MAFFT, normally the one in the Miniforge environment
  (``environment.yml``): ``POET_MAFFT_PREFIX``, then ``$CONDA_PREFIX`` or the
  conda environment running the build, then the repository's ``miniforge3``,
  then ``mafft`` on ``PATH``. Bioconda builds
  MAFFT for linux-64 but not for Windows or Apple silicon, hence:
* macOS and Windows: the official MAFFT 7.526 packages from
  https://mafft.cbrc.jp (universal x86_64/arm64 binaries on macOS),
  downloaded once and checked against pinned SHA-256 sums.

MAFFT is BSD-licensed (Katoh 2006); its licence goes into ``LICENSE-MAFFT``.
"""

from __future__ import annotations

import hashlib
import io
import os
import re
import shutil
import sys
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BUILD = ROOT / "build"
STAGE = BUILD / "mafft"

VERSION = "7.526"
BASE_URL = "https://mafft.cbrc.jp/alignment/software/"
PACKAGES = {
    "darwin": (
        f"mafft-{VERSION}-mac.zip",
        "704e0d2284f87b1b40e7f065359880967649136d4d328809b00288e2370be71f",
    ),
    "win32": (
        f"mafft-{VERSION}-win64-signed.zip",
        "7c3a508c8512af04007d68019c6fbd4ff00d891244b58f87ec9aa0e53fbae8a7",
    ),
}

LICENSE = """MAFFT: multiple sequence alignment program
Copyright (c) 2006 Kazutaka Katoh

Redistribution and use in source and binary forms,
with or without modification, are permitted provided
that the following conditions are met:

Redistributions of source code must retain the
above copyright notice, this list of conditions
and the following disclaimer.  Redistributions in
binary form must reproduce the above copyright
notice, this list of conditions and the following
disclaimer in the documentation and/or other
materials provided with the distribution.

The name of the author may not be used to endorse
or promote products derived from this software without
specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE AUTHOR "AS IS"
AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING,
BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF
MERCHANTABILITY AND FITNESS FOR A PARTICULAR
PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
AUTHOR BE LIABLE FOR ANY DIRECT, INDIRECT,
INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT
OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA,
OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED
AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT,
STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR
OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF
THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY
OF SUCH DAMAGE.

See https://mafft.cbrc.jp/alignment/software/ (MAFFT {version}).
Katoh K, Standley DM (2013) MAFFT multiple sequence alignment software
version 7. Mol Biol Evol 30:772-780.
"""


def _installed_driver() -> Path:
    """The ``mafft`` driver script of an installed MAFFT (Linux)."""
    prefixes = [
        os.environ.get("POET_MAFFT_PREFIX"),
        os.environ.get("CONDA_PREFIX"),
        # the conda environment running this script, activated or not
        sys.prefix if (Path(sys.prefix) / "conda-meta").is_dir() else None,
        str(ROOT / "miniforge3"),
    ]
    # A worktree under <checkout>/.claude/worktrees/...: the checkout's miniforge3.
    prefixes += [str(p / "miniforge3") for p in ROOT.parents]
    for prefix in filter(None, prefixes):
        script = Path(prefix) / "bin" / "mafft"
        if script.is_file():
            return script
    found = shutil.which("mafft")
    if found:
        return Path(found).resolve()
    raise SystemExit(
        "MAFFT not found: install it into the Miniforge environment (environment.yml) "
        "or set POET_MAFFT_PREFIX"
    )


def _libexec_of(script: Path) -> Path:
    """The helper directory a MAFFT driver script was installed with (its ``prefix=``)."""
    text = script.read_text(encoding="utf-8", errors="replace")
    for match in re.finditer(r'^\s*prefix=("?)([^"\n]+)\1\s*$', text, re.MULTILINE):
        candidate = Path(match.group(2))
        if "$" not in match.group(2) and candidate.is_dir():
            return candidate
    for guess in (script.parent.parent / "libexec" / "mafft", script.parent.parent / "libexec"):
        if (guess / "disttbfast").exists():
            return guess
    raise SystemExit(f"Cannot find MAFFT's helper programs for {script}")


def stage_installed() -> None:
    script = _installed_driver()
    libexec = _libexec_of(script)
    print(f"MAFFT from {script} (helpers in {libexec})", flush=True)
    (STAGE / "bin").mkdir(parents=True)
    shutil.copy2(script, STAGE / "bin" / "mafft")
    shutil.copytree(libexec, STAGE / "libexec")


def _download(name: str, sha256: str) -> bytes:
    cache = BUILD / name
    if cache.exists():
        data = cache.read_bytes()
    else:
        url = BASE_URL + name
        print(f"Downloading {url}", flush=True)
        with urllib.request.urlopen(url, timeout=300) as response:
            data = response.read()
    digest = hashlib.sha256(data).hexdigest()
    if digest != sha256:
        raise SystemExit(f"{name}: checksum mismatch ({digest})")
    BUILD.mkdir(parents=True, exist_ok=True)
    cache.write_bytes(data)
    return data


def _extract(data: bytes, top: str, dest: Path) -> None:
    """Unzip the ``top/`` folder of an archive into ``dest``, keeping Unix permissions."""
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        for info in archive.infolist():
            if not info.filename.startswith(top + "/") or info.filename.endswith(".DS_Store"):
                continue
            rel = info.filename[len(top) + 1 :]
            if not rel or ".." in Path(rel).parts:
                continue
            target = dest / rel
            if info.is_dir():
                target.mkdir(parents=True, exist_ok=True)
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(archive.read(info))
            mode = (info.external_attr >> 16) & 0o777
            if mode:
                target.chmod(mode)


def stage_package(platform: str) -> None:
    name, sha256 = PACKAGES[platform]
    data = _download(name, sha256)
    if platform == "darwin":
        tmp = BUILD / "mafft-mac"
        shutil.rmtree(tmp, ignore_errors=True)
        _extract(data, "mafft-mac", tmp)
        STAGE.mkdir(parents=True)
        shutil.copytree(tmp / "mafftdir" / "bin", STAGE / "bin")
        shutil.copytree(tmp / "mafftdir" / "libexec", STAGE / "libexec")
        shutil.rmtree(tmp)
    else:
        _extract(data, "mafft-win", STAGE)


def main() -> None:
    shutil.rmtree(STAGE, ignore_errors=True)
    if sys.platform in PACKAGES:
        stage_package(sys.platform)
    else:
        stage_installed()
    (STAGE / "LICENSE-MAFFT").write_text(LICENSE.format(version=VERSION), encoding="utf-8")
    print(STAGE)


if __name__ == "__main__":
    main()
