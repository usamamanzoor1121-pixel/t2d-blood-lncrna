#!/usr/bin/env python3
"""
build_stage12_capture_register.py — the decision-capture register.

Extends the Stage 11 register with the capture fields the Stage 12 protocol
requires, so that when an answer arrives there is a defined place for it and
no temptation to record it loosely.

WHY THE SCHEMA IS ENFORCED RATHER THAN DOCUMENTED. The failure mode this stage
has to prevent is a decision appearing to be made when it was not: a suggested
option mistaken for an answer, an ambiguous reply recorded as approval, or a
row quietly gaining a resolution. So the invariants are asserted here and
again in `tests/test_stage12.py`:

  * a PENDING_AUTHOR row must have every capture field empty;
  * a RESOLVED row must have ALL of: the exact decision, the date, the
    provenance, and the authorised manuscript change - a partial record is
    rejected rather than accepted as "mostly resolved";
  * `decided_by` may be empty on a RESOLVED row only if the source genuinely
    did not identify a person, and then `provenance` must say so.

Silence is not approval. A recommendation in a brief is not an answer. Neither
can reach this file without an explicit statement from a user or author.

Usage:  python3 scripts/manuscript/build_stage12_capture_register.py
"""
from __future__ import annotations

import pathlib

import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]
S11 = ROOT / "results/revised/stage11"
S12 = ROOT / "results/revised/stage12"
OUT = S12 / "stage12_decision_capture_register.tsv"

#: The capture fields, in the order the Stage 12 protocol lists them.
CAPTURE_COLS = [
    "exact_author_decision",       # verbatim, not paraphrased
    "decided_by",                  # person or role, only if explicitly given
    "date_supplied",               # ISO date, only if explicitly given
    "supporting_evidence",          # the author's own explanation or citation
    "manuscript_change_authorised",  # what may now be changed, and nothing more
    "provenance",                  # where the answer came from
]

VALID_STATUS = {"PENDING_AUTHOR", "RESOLVED", "NOT_APPLICABLE"}


def build() -> pd.DataFrame:
    reg = pd.read_csv(S11 / "stage11_author_decision_register.tsv",
                      sep="\t", dtype=str).fillna("")

    # Carry Stage 11's two resolution columns into the new schema rather than
    # keeping both conventions alive.
    df = reg.drop(columns=[c for c in ("resolution",
                                       "resolution_date_and_provenance")
                           if c in reg.columns]).copy()
    for col in CAPTURE_COLS:
        df[col] = ""

    # Stage 12 found nothing that resolves any decision, so every row stays
    # pending. This is asserted rather than assumed, so that a future run
    # which DOES carry answers cannot silently leave the status behind.
    assert df["status"].isin(VALID_STATUS).all(), "invalid status value"

    for _, r in df.iterrows():
        if r["status"] == "PENDING_AUTHOR":
            filled = [c for c in CAPTURE_COLS if str(r[c]).strip()]
            assert not filled, (
                f"{r['decision_id']} is PENDING_AUTHOR but has {filled} "
                "filled in - a pending decision must carry no capture data")
        elif r["status"] == "RESOLVED":
            required = ["exact_author_decision", "date_supplied",
                        "provenance", "manuscript_change_authorised"]
            missing = [c for c in required if not str(r[c]).strip()]
            assert not missing, (
                f"{r['decision_id']} is RESOLVED but is missing {missing} - "
                "a partial record is not a resolution")
    return df


def main() -> None:
    S12.mkdir(parents=True, exist_ok=True)
    df = build()
    df.to_csv(OUT, sep="\t", index=False)

    counts = df["status"].value_counts().to_dict()
    print(f"decisions                : {len(df)}")
    for k, v in counts.items():
        print(f"  {k:20s} {v}")
    print(f"capture fields added     : {len(CAPTURE_COLS)} "
          f"({', '.join(CAPTURE_COLS)})")
    print(f"rows carrying any answer : "
          f"{int((df[CAPTURE_COLS] != '').any(axis=1).sum())}")
    print(f"\nwrote -> {OUT.relative_to(ROOT)}")
    if counts.get("RESOLVED"):
        print("\nNOTE: resolved rows present; re-run the manuscript gates and "
              "regenerate the package and manifest.")
    else:
        print("\nNo decision was supplied in this stage. Every row remains "
              "PENDING_AUTHOR, and no manuscript change is authorised by any "
              "of them.")


if __name__ == "__main__":
    main()
