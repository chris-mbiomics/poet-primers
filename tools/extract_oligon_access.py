"""Extract OligoN-Design's rRNA accessibility maps into POET's package data.

OligoN-Design's ``rateAccess`` script (Sandin et al. 2026, GPL-3.0) embeds the
in situ accessibility maps of the *Saccharomyces cerevisiae* 18S and
*Escherichia coli* 16S rRNA (Behrens et al. 2003, Appl Environ Microbiol
69:1748-1758) as Python dict literals. This script reads them with ``ast``
(nothing is executed) and writes them in rateAccess's own ``-e`` export
format to ``src/poet_primers/data/access_18S.tsv`` and ``access_16S.tsv``.

Usage::

    python tools/extract_oligon_access.py path/to/oligoN-design/scripts/rateAccess
"""

from __future__ import annotations

import ast
import sys
from pathlib import Path

HEADER = "position\tregion\tbase\tclass\tmax_relative_brightness\tmin_relative_brightness"
OUT = Path(__file__).resolve().parent.parent / "src" / "poet_primers" / "data"


def maps(source: str) -> dict[str, dict[str, dict[str, str]]]:
    """Return the 18S and 16S maps assigned to ``access`` under each gene branch."""
    found: dict[str, dict[str, dict[str, str]]] = {}
    for node in ast.walk(ast.parse(source)):
        if not isinstance(node, ast.If):
            continue
        test = ast.unparse(node.test)
        for gene in ("18S", "16S"):
            if test.startswith(f"args.accessMap == '{gene}'") and gene not in found:
                for stmt in node.body:
                    if (
                        isinstance(stmt, ast.Assign)
                        and isinstance(stmt.targets[0], ast.Name)
                        and stmt.targets[0].id == "access"
                    ):
                        found[gene] = ast.literal_eval(stmt.value)
    if set(found) != {"18S", "16S"}:
        raise SystemExit(f"could not find both maps (found {sorted(found)})")
    return found


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    for gene, table in maps(Path(argv[1]).read_text(encoding="utf-8")).items():
        lines = [HEADER]
        for position, row in table.items():
            lines.append(
                "\t".join(
                    (
                        position,
                        row["region"],
                        row["base"],
                        row["brightClass"],
                        row["brightMax"],
                        row["brightMin"],
                    )
                )
            )
        path = OUT / f"access_{gene}.tsv"
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        print(f"{path}: {len(table)} positions", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
