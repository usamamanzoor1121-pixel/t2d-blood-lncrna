#!/usr/bin/env python3
"""
build_stage12_manifest.py — sha256 manifest of the Stage 12 deliverables.

Same conventions as the Stage 11 manifest and for the same reasons: LF
endings and no blank lines, so `sha256sum -c` verifies it cleanly on a POSIX
host, and `.gitattributes` keeps git from converting it back.

Run this LAST. It hashes the other deliverables, so any change to one of them
after this runs leaves the manifest stale - which `tests/test_stage12.py` will
report.

Usage:  python3 scripts/manuscript/build_stage12_manifest.py
"""
from __future__ import annotations

import hashlib
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
S12 = ROOT / "results/revised/stage12"
OUT = S12 / "stage12_manifest.sha256"

EXTRA = [
    "scripts/manuscript/build_stage12_consultation.py",
    "scripts/manuscript/build_stage12_capture_register.py",
    "scripts/manuscript/build_stage12_manifest.py",
    "scripts/manuscript/validate_manuscript_numbers.py",
    "scripts/manuscript/check_manuscript_consistency.py",
    "tests/test_stage12.py",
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
        "# Stage 12 manifest (sha256, sha256sum-compatible)",
        "# Paths are relative to the repository root.",
        "# Verify with:  sha256sum -c results/revised/stage12/"
        "stage12_manifest.sha256",
        "# --- Stage 12 deliverables -----------------------------------",
    ]
    n = 0
    for p in sorted(S12.rglob("*")):
        if not p.is_file() or p.name == OUT.name:
            continue
        lines.append(f"{sha(p)}  {p.relative_to(ROOT).as_posix()}")
        n += 1

    lines.append("# --- Scripts and sources that produced them -------------")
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
    print(f"  Stage 12 deliverables : "
          f"{sum(1 for p in S12.rglob('*') if p.is_file() and p.name != OUT.name)}")
    print(f"  scripts and sources   : "
          f"{sum(1 for r in EXTRA if (ROOT / r).is_file())}")
    print(f"  submitted manuscript  : sha256 {sha(base)[:16]}...")


if __name__ == "__main__":
    main()
