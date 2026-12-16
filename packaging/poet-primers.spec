# PyInstaller spec for the standalone POET binaries. Run via packaging/build.py.
#
#   Linux:   onedir build, turned into an AppImage by build.py (Qt WebEngine bundled)
#   Windows: single-file poet-primers.exe (system WebView2 via pythonnet)
#   macOS:   POET.app bundle (system WKWebView), wrapped in a .dmg by build.py
#
# All three are console programs, so the full command line keeps working; started
# without arguments they open the desktop window (see poet_primers.cli.main).
# ruff: noqa
import importlib.metadata
import shutil
import sys
from pathlib import Path

from PyInstaller.utils.hooks import collect_data_files, copy_metadata

from poet_primers import __version__

HERE = Path(SPECPATH)  # noqa: F821 (provided by PyInstaller)
ICONS = HERE / "icons"
IS_WIN = sys.platform == "win32"
IS_MAC = sys.platform == "darwin"

datas = collect_data_files("poet_primers")  # templates, static assets, REBASE data
# pywebview's injected JS is needed everywhere; its .NET DLLs only on Windows.
datas += collect_data_files("webview", excludes=[] if IS_WIN else ["lib"])

# ViennaRNA (RNAfold tab): the RNA extension module, its dist-info (which carries the
# licence) and the licence again as LICENSE-ViennaRNA next to the program.
datas += copy_metadata("ViennaRNA")
_VIENNA = HERE.parent / "build" / "viennarna"
_VIENNA.mkdir(parents=True, exist_ok=True)
_copying = next(
    (Path(f.locate()) for f in importlib.metadata.files("ViennaRNA") or () if f.name == "COPYING"),
    None,
)
if _copying is None:
    raise SystemExit("ViennaRNA's licence (COPYING) is missing from its installed metadata")
shutil.copyfile(_copying, _VIENNA / "LICENSE-ViennaRNA")
datas += [(str(_VIENNA / "LICENSE-ViennaRNA"), ".")]

hiddenimports = ["waitress", "RNA"]
excludes = ["tkinter", "gi", "webview.platforms.gtk", "webview.platforms.cef",
            "webview.platforms.android", "pytest", "mypy", "ruff", "PyInstaller"]
if IS_WIN:
    hiddenimports += ["webview.platforms.winforms", "webview.platforms.edgechromium", "clr"]
    excludes += ["webview.platforms.qt", "webview.platforms.cocoa", "qtpy", "PyQt6", "PySide6"]
elif IS_MAC:
    hiddenimports += ["webview.platforms.cocoa"]
    excludes += ["webview.platforms.qt", "webview.platforms.winforms", "qtpy", "PyQt6",
                 "PySide6", "clr"]
else:
    hiddenimports += [
        "webview.platforms.qt",
        "qtpy",
        "PyQt6.QtWebEngineWidgets",
        "PyQt6.QtWebEngineCore",
        "PyQt6.QtWebChannel",
        "PyQt6.QtNetwork",
    ]
    excludes += [
        "webview.platforms.winforms", "webview.platforms.cocoa", "clr", "PySide6", "PyQt5",
        "sqlite3",  # see _HOST_STACK below
        # Qt modules pywebview never touches; keeps the AppImage smaller.
        "PyQt6.Qt3DCore", "PyQt6.Qt3DRender", "PyQt6.Qt3DInput", "PyQt6.Qt3DLogic",
        "PyQt6.Qt3DAnimation", "PyQt6.Qt3DExtras", "PyQt6.QtBluetooth", "PyQt6.QtCharts",
        "PyQt6.QtDataVisualization", "PyQt6.QtDesigner", "PyQt6.QtHelp",
        "PyQt6.QtMultimedia", "PyQt6.QtMultimediaWidgets", "PyQt6.QtNfc",
        "PyQt6.QtPositioning", "PyQt6.QtQuick3D", "PyQt6.QtRemoteObjects",
        "PyQt6.QtSensors", "PyQt6.QtSerialPort", "PyQt6.QtSpatialAudio", "PyQt6.QtSql",
        "PyQt6.QtTest", "PyQt6.QtTextToSpeech", "PyQt6.QtWebSockets", "PyQt6.QtBluetooth",
        "PyQt6.QtPdf", "PyQt6.QtPdfWidgets", "PyQt6.QtSvgWidgets",
    ]

# MAFFT for the OligoN-Design tab, staged by packaging/mafft.py. Native helper programs go
# in as binaries (PyInstaller keeps them executable); scripts and docs as data.
MAFFT = HERE.parent / "build" / "mafft"
if not MAFFT.is_dir():
    raise SystemExit("build/mafft is missing: run packaging/mafft.py (build.py does)")
_NATIVE = (b"\x7fELF", b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe", b"\xca\xfe\xba\xbe")
mafft_binaries = []
for _f in sorted(MAFFT.rglob("*")):
    if not _f.is_file():
        continue
    _dest = str(Path("tools/mafft") / _f.parent.relative_to(MAFFT))
    with open(_f, "rb") as _h:
        _native = _h.read(4) in _NATIVE
    (mafft_binaries if _native and not IS_WIN else datas).append((str(_f), _dest))

a = Analysis(  # noqa: F821
    [str(HERE / "launcher.py")],
    datas=datas,
    binaries=mafft_binaries,
    hiddenimports=hiddenimports,
    excludes=excludes,
    noarchive=False,
)
if not (IS_WIN or IS_MAC):
    import re

    # Qt hooks collect far more than a QWebEngineView needs (QML modules, Quick3D,
    # Multimedia, ...). WebEngineCore itself links Quick/Qml/Positioning, so those stay.
    # The GTK3 platform theme is dropped too: bundling GTK clashes with host themes.
    # libstdc++ and libgbm must come from the host, because they have to match its
    # Mesa graphics driver. With a bundled libstdc++ older than Mesa 25 needs, GLX init
    # failed and the window crashed; with a bundled libgbm from the build machine,
    # GBM init failed and the page never drew (white window).
    _HOST_LIBS = ("libgtk-3.so", "libgdk-3.so", "libstdc++.so", "libgbm.so")
    _UNUSED_QT = re.compile(
        r"libQt6(Quick3D\w*|QuickControls2\w*|QuickDialogs2\w*|QuickEffects|QuickLayouts"
        r"|QuickParticles|QuickShapes|QuickTemplates2|QuickTest|QuickTimeline\w*"
        r"|QuickVectorImage\w*|Multimedia\w*|Sensors\w*|SpatialAudio|TextToSpeech"
        r"|RemoteObjects\w*|Test|ShaderTools|StateMachine\w*|WebEngineQuick\w*"
        r"|WebChannelQuick|WebSockets|PositioningQuick)\.so"
    )

    def _keep(entry):
        dest = entry[0].replace("\\", "/")
        name = dest.rsplit("/", 1)[-1]
        if "PyQt6/Qt6/qml/" in dest or dest.endswith("platformthemes/libqgtk3.so"):
            return False
        if name.startswith(_HOST_LIBS) or _UNUSED_QT.match(name):
            return False
        if "PyQt6/Qt6/translations/" in dest:  # UI is English; keep WebEngine's en-US pack
            return dest.endswith("qtwebengine_locales/en-US.pak")
        return True

    # Built from a conda environment (environment.yml), the graphics, font and X stack
    # must also come from the host, like libstdc++/libgbm above: Qt WebEngine (from the
    # PyQt6 wheel) and the host's Mesa/fontconfig expect the system versions.
    # (sys.prefix: the build runs on the environment's python, activated or not.)
    _IS_CONDA = (Path(sys.prefix) / "conda-meta").is_dir()
    _CONDA_LIB = sys.prefix + "/lib/" if _IS_CONDA else "\0"
    # (Not libexpat: conda's Python links its pyexpat module against it.)
    # libsqlite3 too: the host's NSS (libsoftokn3, collected for Qt WebEngine) loads it, and
    # conda's links conda's ICU, which needs a newer libstdc++ than e.g. Ubuntu 22.04 has.
    # Python's sqlite3 module (conda's, needs that libsqlite3) is excluded for the same
    # reason; POET does not use it and Biopython copes without it.
    _HOST_STACK = (
        "libfontconfig", "libfreetype", "libxcb", "libX", "libEGL", "libGL",
        "libdrm", "libglib", "libgio", "libgobject", "libgmodule", "libgthread", "libdbus",
        "libpng16", "libharfbuzz", "libxkbcommon", "libwayland", "libsqlite3", "libicu",
    )

    def _from_conda_host_stack(entry):
        # Only libraries directly in <env>/lib: PyQt6's own (e.g. its ICU 73) stay.
        name = entry[0].replace("\\", "/").rsplit("/", 1)[-1]
        source = str(entry[1]).replace("\\", "/")
        in_conda_lib = source.startswith(_CONDA_LIB) and "/" not in source[len(_CONDA_LIB) :]
        return in_conda_lib and name.startswith(_HOST_STACK)

    # OpenSSL goes the other way: conda's Python extensions (_ssl, _hashlib) need conda's
    # libssl/libcrypto (newer symbol versions than e.g. Ubuntu 22.04's OpenSSL 3.0). The
    # Qt hook collects libssl.so.3/libcrypto.so.3 for QtNetwork from the *system* library
    # path, and that copy wins, so `import ssl` failed in the frozen app (and with it
    # pywebview: "the desktop window needs pywebview"). QtNetwork works with either.
    def _conda_openssl(entry):
        name = entry[0].replace("\\", "/").rsplit("/", 1)[-1]
        if _IS_CONDA and entry[2] == "BINARY" and name.startswith(("libssl.so", "libcrypto.so")):
            conda_copy = Path(_CONDA_LIB) / name
            if conda_copy.is_file():
                return (entry[0], str(conda_copy), entry[2])
        return entry

    a.binaries = [
        _conda_openssl(e) for e in a.binaries if _keep(e) and not _from_conda_host_stack(e)
    ]
    a.datas = [e for e in a.datas if _keep(e)]

    # PyInstaller adds versioned-name symlinks (libfoo.so.1 -> libfoo.so.1.2.3); drop those
    # whose target was removed above, or the bundle would contain dangling links.
    def _dest(entry):
        return entry[0].replace("\\", "/")

    _kept = {_dest(e) for e in a.binaries + a.datas if e[2] != "SYMLINK"}

    def _live_link(entry):
        if entry[2] != "SYMLINK":
            return True
        base = _dest(entry).rsplit("/", 1)[0] if "/" in _dest(entry) else ""
        target = str(entry[1]).replace("\\", "/")
        return (f"{base}/{target}" if base else target) in _kept or target in _kept

    a.binaries = [e for e in a.binaries if _live_link(e)]
    a.datas = [e for e in a.datas if _live_link(e)]

pyz = PYZ(a.pure)  # noqa: F821
# UTF-8 mode: reports print Unicode (°, Δ) regardless of the console/locale code page.
options = [("X utf8_mode=1", None, "OPTION")]

icon = str(ICONS / ("poet-primers.ico" if IS_WIN else "poet-primers.icns" if IS_MAC else "poet-primers.png"))

if IS_WIN:
    exe = EXE(  # noqa: F821
        pyz,
        a.scripts,
        options,
        a.binaries,
        a.datas,
        name="poet-primers",
        icon=icon,
        console=True,
        upx=False,
    )
else:
    exe = EXE(  # noqa: F821
        pyz,
        a.scripts,
        options,
        exclude_binaries=True,
        name="poet-primers",
        icon=icon,
        console=True,
        upx=False,
    )
    coll = COLLECT(exe, a.binaries, a.datas, name="poet-primers", upx=False)  # noqa: F821
    if IS_MAC:
        app = BUNDLE(  # noqa: F821
            coll,
            name="POET.app",
            icon=icon,
            bundle_identifier="org.poet-primers.poet",
            version=__version__,
            info_plist={
                "CFBundleName": "POET",
                "CFBundleDisplayName": "POET",
                "CFBundleShortVersionString": __version__,
                "NSHighResolutionCapable": True,
            },
        )
