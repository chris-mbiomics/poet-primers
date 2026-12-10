"""Entry script frozen by PyInstaller: the regular ``poet-primers`` command line.

Started without arguments (double-click), it opens the desktop window.
"""

import multiprocessing
import os
import sys

from poet_primers.cli import main

# CA bundles of the common Linux distributions (Debian/Ubuntu, Fedora/RHEL, openSUSE, Arch).
_LINUX_CA_FILES = (
    "/etc/ssl/certs/ca-certificates.crt",
    "/etc/pki/tls/certs/ca-bundle.crt",
    "/etc/ssl/ca-bundle.pem",
    "/etc/ssl/cert.pem",
)


def _use_host_certificates() -> None:
    """Point the bundled OpenSSL at the host's CA certificates (Linux).

    The AppImage is built in a conda environment, whose OpenSSL looks for certificates
    under the build machine's prefix; without this, HTTPS (Ensembl) would fail to verify.
    """
    if not sys.platform.startswith("linux") or "SSL_CERT_FILE" in os.environ:
        return
    for path in _LINUX_CA_FILES:
        if os.path.isfile(path):
            os.environ["SSL_CERT_FILE"] = path
            break
    if "SSL_CERT_DIR" not in os.environ and os.path.isdir("/etc/ssl/certs"):
        os.environ["SSL_CERT_DIR"] = "/etc/ssl/certs"


if __name__ == "__main__":
    multiprocessing.freeze_support()
    _use_host_certificates()
    raise SystemExit(main())
