#!/usr/bin/env python3
"""
build_stage11_manifest.py — sha256 manifest of every Stage 11 deliverable.

Paths are repo-relative and the format is `sha256sum`-compatible, so the
manifest can be checked with the standard tool as well as by
`tests/test_stage11.py`.

The submitted manuscript is manifested too, under a clearly separate heading.
It is not a Stage 11 deliverable; its hash is recorded so that any future
change to it is detectable from this file alone.

Usage:  python3 scripts/manuscript/build_stage11_manifest.py
"""
from __future__ import annotations

import hashlib
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
S11 = ROOT / "results/revised/stage11"
OUT = S11 / "stage11_manifest.sha256"

#: Stage 11 scripts and tests belong in the manifest too: a deliverable that
#: was produced by a script nobody can identify is not reproducible.
EXTRA = [
    "scripts/manuscript/build_stage11_register.py",
    "scripts/manuscript/build_stage11_audits.py",
    "scripts/manuscript/build_stage11_package.py",
    "scripts/manuscript/build_stage11_changelog.py",
    "scripts/manuscript/build_stage11_manifest.py",
    "scripts/manuscript/check_manuscript_consistency.py",
    "scripts/manuscript/validate_manuscript_numbers.py",
    "scripts/manuscript/build_stage10_documents.py",
    "tests/test_stage11.py",
    "docs/manuscript_revised.md",
    "docs/stage10_response_to_reviewer.md",
]


def sha(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    lines = [
        "# Stage 11 manifest (sha256, sha256sum-compatible)",
        "# Paths are relative to the repository root.",
        "# Verify with:  sha256sum -c results/revised/stage11/"
        "stage11_manifest.sha256",
        "",
        "# --- Stage 11 deliverables -----------------------------------",
    ]
    n = 0
    for p in sorted(S11.rglob("*")):
        if not p.is_file() or p.name == OUT.name:
            continue
        lines.append(f"{sha(p)}  {p.relative_to(ROOT).as_posix()}")
        n += 1

    lines += ["", "# --- Scripts and sources that produced them ------------"]
    for rel in EXTRA:
        p = ROOT / rel
        if p.is_file():
            lines.append(f"{sha(p)}  {rel}")
            n += 1

    base = ROOT / "Manuscript-FINAL (2).docx"
    lines += ["",
              "# --- The submitted manuscript (NOT a Stage 11 deliverable) ---",
              "# Recorded so that any future change to it is detectable here.",
              f"{sha(base)}  {base.name}"]
    n += 1

    # newline="" preserves the LF endings written here. Without it Python
    # translates them to CRLF on Windows, and `sha256sum -c` on a POSIX host
    # then appends a carriage return to every path and reports every listed
    # file as unreadable - which is exactly what happened the first time this
    # manifest was verified with the standard tool. `.gitattributes` marks
    # *.sha256 as -text so that git does not undo this on checkout.
    # Blank lines are "improperly formatted" to `sha256sum -c`, which warns
    # about them; comment lines it skips silently. Drop the blanks so a
    # verification run is clean rather than clean-with-warnings.
    lines = [ln for ln in lines if ln.strip() != ""]
    with OUT.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"manifested {n} files -> {OUT.relative_to(ROOT)}")
    print(f"  Stage 11 deliverables : "
          f"{sum(1 for p in S11.rglob('*') if p.is_file() and p.name != OUT.name)}")
    print(f"  scripts and sources   : "
          f"{sum(1 for r in EXTRA if (ROOT / r).is_file())}")
    print(f"  submitted manuscript  : sha256 {sha(base)[:16]}...")


if __name__ == "__main__":
    main()
