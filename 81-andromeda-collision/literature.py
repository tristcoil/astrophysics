"""Check that every input number is quoted correctly from the paper it comes from.

    python literature.py

Every value in inputs.py carries one or more passages of its paper's own text. This script
finds each passage in the arXiv LaTeX source (or in the text layer of a PDF, via pdftotext),
after collapsing runs of whitespace, and fails loudly if one is missing.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import sys
from functools import lru_cache
from pathlib import Path

import config as cfg
import inputs

PDF_SOURCES = {"kahn_woltjer_1959": cfg.RAW_DIR / "papers" / "kahn_woltjer_1959.pdf"}


def _norm(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def _pdf_text(pdf: Path, out: Path) -> str:
    if not out.exists():
        if shutil.which("pdftotext") is None:
            raise SystemExit("pdftotext (poppler-utils) is needed to read PDF-only sources")
        out.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["pdftotext", "-layout", str(pdf), str(out)], check=True)
    return out.read_text(errors="replace")


@lru_cache(maxsize=None)
def source_text(key: str) -> str:
    """All text of one source, whitespace-normalised."""
    if key in PDF_SOURCES:
        return _norm(_pdf_text(PDF_SOURCES[key], cfg.EXTRACT_DIR / "papers" / key / "paper.txt"))
    d = cfg.EXTRACT_DIR / "papers" / key
    if not d.exists():
        raise SystemExit(f"no extracted source for {key}: run fetch_data.py first")
    parts = []
    for f in sorted(d.rglob("*")):
        if f.suffix in (".tex", ".ltx", ".txt", ".bbl"):
            parts.append(f.read_text(errors="replace"))
        elif f.name == "paper.pdf":
            parts.append(_pdf_text(f, d / "paper.txt"))
    return _norm("\n".join(parts))


def check_all(verbose: bool = False) -> list[str]:
    """Return a list of problems (empty if every quote was found)."""
    problems = []
    entries = list(inputs.M.items()) + [(f"fact:{k}", v) for k, v in inputs.FACTS.items()]
    n_quotes = 0
    for name, v in entries:
        text = source_text(v.source)
        for q in v.quotes:
            n_quotes += 1
            if _norm(q) not in text:
                problems.append(f"{name}: quote not found in {v.source}: {q[:90]!r}")
            elif verbose:
                print(f"  ok  {name:32s} {v.source}")
    if verbose:
        print(f"{n_quotes} quotes checked in {len({v.source for _, v in entries})} sources, "
              f"{len(problems)} missing")
    return problems


def main() -> int:
    problems = check_all(verbose="-v" in sys.argv)
    for p in problems:
        print("MISSING", p)
    if not problems:
        print(f"all quotes found ({len(inputs.M)} measurements, {len(inputs.FACTS)} facts)")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
