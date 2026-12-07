#!/usr/bin/env python3
"""
build_stage13_manifest.py — sha256 manifest of the Stage 13 deliverables.

Same conventions as Stages 11 and 12: LF endings, no blank lines, so
`sha256sum -c` verifies cleanly on a POSIX host; `.gitattributes` marks
`*.sha256` as `-text` so git does not convert it back.

Run this LAST. It hashes the other deliverables.

Usage:  python3 scripts/manuscript/build_stage13_manifest.py
"""
from __future__ import annotations

import hashlib
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
S13 = ROOT / "results/revised/stage13"
OUT = S13 / "stage13_manifest.sha256"

EXTRA = [
    "scripts/manuscript/build_stage13_register.py",
    "scripts/manuscript/build_stage13_package.py",
    "scripts/manuscript/build_stage13_manifest.py",
    "scripts/manuscript/build_stage10_documents.py",
    "scripts/manuscript/validate_manuscript_numbers.py",
    "scripts/manuscript/check_manuscript_consistency.py",
    "tests/test_stage13.py",
    "docs/manuscript_revised.md",
    "docs/stage10_response_to_reviewer.md",
    # The author's response as received: the primary authority for every
    # decision recorded in this stage, so its hash belongs in the freeze.
    "results/revised/stage12/author_consultation_package/RESPONSE_TEMPLATE.md",
]


def sha(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    lines = [
        "# Stage 13 manifest (sha256, sha256sum-compatible)",
        "# Paths are relative to the repository root.",
        "# Verify with:  sha256sum -c results/revised/stage13/"
        "stage13_manifest.sha256",
        "# --- Stage 13 deliverables -----------------------------------",
    ]
    n = 0
    for p in sorted(S13.rglob("*")):
        if not p.is_file() or p.name == OUT.name:
            continue
        lines.append(f"{sha(p)}  {p.relative_to(ROOT).as_posix()}")
        n += 1

    lines.append("# --- Sources, scripts, and the author's response ---------")
    for rel in EXTRA:
        p = ROOT / rel
        if p.is_file():
            lines.append(f"{sha(p)}  {rel}")
            n += 1

    base = ROOT / "Manuscript-FINAL (2).docx"
    lines += ["# --- The submitted manuscript (NOT a deliverable) -----------",
              "# Recorded so any future change to it is detectable here.",
              f"{sha(base)}  {base.name}"]
    n += 1

    lines = [ln for ln in lines if ln.strip() != ""]
    with OUT.open("w", encoding="utf-8", newline="") as fh:
        fh.write("\n".join(lines) + "\n")

    print(f"manifested {n} files -> {OUT.relative_to(ROOT)}")
    print(f"  Stage 13 deliverables  : "
          f"{sum(1 for p in S13.rglob('*') if p.is_file() and p.name != OUT.name)}")
    print(f"  sources and scripts    : "
          f"{sum(1 for r in EXTRA if (ROOT / r).is_file())}")
    print(f"  author response sha256 : "
          f"{sha(ROOT / EXTRA[-1])[:16]}...")
    print(f"  submitted manuscript   : {sha(base)[:16]}...")


if __name__ == "__main__":
    main()
