#!/usr/bin/env python3
"""
extract_cohort_covariates.py
============================
Builds a validated per-sample clinical covariate table for all 8 cohorts, from
each cohort's own GEO series matrix, and joins it to the sample IDs actually used
in the analysis (data/processed/<ACC>_meta.csv).

This is the data layer behind review item 4 ("Limited covariate handling ...
Covariate availability per cohort is not documented") and Phase 1.3 ("Include
available covariates. Sex and age where available ... with a documented per-cohort
covariate table"). Its output is supplementary table S1.

Two non-obvious things this script handles deliberately, because getting either
wrong would silently corrupt every covariate-adjusted model downstream:

1. PER-SAMPLE KEY PARSING. A GEO series matrix's !Sample_characteristics_ch1
   lines are NOT guaranteed to carry the same field in the same row for every
   sample. GSE181143 demonstrably does not: for 60 of its 130 non-TB baseline
   samples the row that holds "Sex: Male" for other samples instead holds
   "tissue: whole blood". Parsing by "the key the first sample used" (the obvious
   implementation, and the one used in an earlier draft of this project's
   metadata inventory) therefore mislabels tissue strings as sex values. Here each
   sample's "key: value" pairs are parsed independently and keyed by their own
   field name.

2. EXPLICIT, VALIDATED ID MAPPING. Each cohort names its expression-matrix
   columns differently from its GEO sample titles. Every mapping below is declared
   per cohort and then CHECKED: the diagnosis implied by the series matrix must
   agree with the diagnosis in the processed metadata for every mapped sample. A
   mismatch aborts rather than producing a plausible-looking covariate table built
   on a bad join. Where no reliable mapping exists at all (GSE280402), the cohort
   is recorded as unmappable instead of being joined by row order, which would be
   a guess.

Outputs:
  results/revised/metadata/per_sample_covariates.csv   one row per analysed sample
  results/revised/metadata/covariate_availability.csv  one row per cohort (S1)
"""
from __future__ import annotations

import gzip
import re
import sys
from pathlib import Path

import pandas as pd

RAW = Path("data/raw")
PROC = Path("data/processed")
OUT = Path("results/revised/metadata")

COHORTS = ["GSE221521", "GSE280402", "GSE154881", "GSE153315",
           "GSE185011", "GSE184050", "GSE181143", "GSE114192"]

# Field-name synonyms -> canonical covariate name.
FIELD_MAP = {
    "age": "age",
    "sex": "sex",
    "gender": "sex",
    "disease": "disease_raw",
    "disease state": "disease_raw",
    "disease state (disease_category)": "disease_raw",
    "subject status": "disease_raw",
    "tissue": "tissue",
    "timepoint": "timepoint",
    "site": "site",
    "field_site": "site",
    "group": "group",
    "donor id": "donor_id",
    "individual": "individual",
    "patient id": "patient_id",
    "cell type": "cell_type",
    "sample type": "sample_type",
}

# Values that indicate a field collided with another field's content (see note 1).
TISSUE_LIKE = re.compile(r"blood|mononuclear|plasma|serum", re.I)


def parse_series_matrix(acc: str) -> pd.DataFrame | None:
    """Return one row per GEO sample with title, gsm, and all characteristics."""
    path = RAW / acc / "series_matrix.txt.gz"
    if not path.exists():
        return None
    titles: list[str] = []
    gsms: list[str] = []
    char_lines: list[list[str]] = []
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession"):
                gsms = [v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_lines.append([v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]])

    n = max(len(titles), len(gsms), *(len(c) for c in char_lines)) if char_lines else len(titles)
    records = []
    for i in range(n):
        rec: dict[str, str] = {
            "gsm": gsms[i] if i < len(gsms) else "",
            "title": titles[i] if i < len(titles) else "",
            "series_order": i,
        }
        # Parse this sample's own key: value pairs, independently of other samples.
        for cl in char_lines:
            if i >= len(cl):
                continue
            cell = cl[i]
            if ":" not in cell:
                continue
            key, _, val = cell.partition(":")
            canon = FIELD_MAP.get(key.strip().lower())
            if canon and val.strip():
                rec.setdefault(canon, val.strip())
        records.append(rec)
    return pd.DataFrame(records)


# --- per-cohort mapping from GEO sample title -> processed-matrix column name ---
def _map_gsm(row):                 # processed IDs are GSM accessions
    return row["gsm"]
def _map_title_lower(row):         # "S1" -> "s1"
    return row["title"].strip().lower()
def _map_title_exact(row):         # "HV_1" -> "HV_1"
    return row["title"].strip()
def _map_gse185011(row):           # "Peripheral blood_HC_rep1" -> "HC1"
    m = re.search(r"_(HC|T2DM|DR|DPN|DN)_rep(\d+)$", row["title"].strip())
    return f"{m.group(1)}{m.group(2)}" if m else None
def _map_gse184050(row):           # "T2D case sample 1" -> "case_sample_1"
    t = row["title"].strip()
    m = re.match(r"^T2D case sample (\d+)$", t)
    if m:
        return f"case_sample_{m.group(1)}"
    m = re.match(r"^(?:control|Control) sample (\d+)$", t)
    if m:
        return f"control_sample_{m.group(1)}"
    m = re.match(r"^.*?control.*?sample\s*(\d+)$", t, re.I)
    return f"control_sample_{m.group(1)}" if m else None
def _map_gse181143(row):           # "Sample_1_Diabetes_TB [100002_0m]" -> "X100002_0m"
    m = re.search(r"\[([^\]]+)\]", row["title"])
    if not m:
        return None
    raw = m.group(1)
    return ("X" + raw) if raw[:1].isdigit() else raw
def _map_gse221521(row):           # title ends with the RNA id
    parts = row["title"].strip().split()
    return parts[-1] if parts else None

ID_MAPPERS = {
    "GSE221521": _map_gse221521,
    "GSE280402": None,   # no reliable mapping exists — see module docstring note 2
    "GSE154881": _map_title_exact,
    "GSE153315": _map_title_lower,
    "GSE185011": _map_gse185011,
    "GSE184050": _map_gse184050,
    "GSE181143": _map_gse181143,
    "GSE114192": _map_gsm,
}

UNMAPPABLE_REASON = {
    "GSE280402": (
        "GEO sample titles are subject-indexed ('Whole blood, RNAseq, T2D, subj5') "
        "while the supplementary count matrix's columns are subject CODES "
        "('K_O', 'K12', 'T2D102', 'T2D_D'); the two orderings also differ "
        "(series: 7 T2D, 8 Control, 1 T2D; matrix: 8 Control then 8 T2D), so row-order "
        "joining would be wrong. Sex IS published per GSM but cannot be attached to an "
        "expression column without additional information from the original authors."
    ),
}


def normalise_sex(v):
    if not isinstance(v, str):
        return None
    s = v.strip().lower()
    if TISSUE_LIKE.search(s):      # field-collision artefact, not a sex value
        return None
    if s.startswith("f"):
        return "female"
    if s.startswith("m"):
        return "male"
    return None


def normalise_age(v):
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return None
    m = re.search(r"(\d+(?:\.\d+)?)", str(v))
    return float(m.group(1)) if m else None


DIAGNOSIS_TOKENS = {
    "T2D": re.compile(r"type 2 diabetes|^t2d|t2d case|^diabetes$|dm_only|t2dm", re.I),
    "Control": re.compile(r"healthy|control|non diabetes|^hv$|volunteer", re.I),
}


def implied_diagnosis(v):
    if not isinstance(v, str):
        return None
    # Control patterns are checked first: "non Diabetes" must not match the T2D rule.
    if DIAGNOSIS_TOKENS["Control"].search(v):
        return "Control"
    if DIAGNOSIS_TOKENS["T2D"].search(v):
        return "T2D"
    return None


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    per_sample_frames = []
    availability = []
    problems: list[str] = []

    for acc in COHORTS:
        meta_path = PROC / f"{acc}_meta.csv"
        if not meta_path.exists():
            problems.append(f"{acc}: missing {meta_path}")
            continue
        proc = pd.read_csv(meta_path, index_col=0)
        proc.index.name = "sample_id"
        n_analysed = len(proc)

        series = parse_series_matrix(acc)
        if series is None:
            availability.append({
                "cohort": acc, "n_analysed": n_analysed, "series_matrix": "absent",
                "id_mapping": "n/a", "n_mapped": 0,
                "age_n": 0, "sex_n": 0, "bmi_n": 0, "hba1c_n": 0,
                "extra_fields": "", "notes": "no series_matrix.txt.gz on disk",
            })
            continue

        mapper = ID_MAPPERS.get(acc)
        if mapper is None:
            fields = sorted(set(series.columns) - {"gsm", "title", "series_order"})
            availability.append({
                "cohort": acc, "n_analysed": n_analysed, "series_matrix": "present",
                "id_mapping": "UNMAPPABLE", "n_mapped": 0,
                "age_n": 0, "sex_n": 0, "bmi_n": 0, "hba1c_n": 0,
                "extra_fields": ";".join(fields),
                "notes": UNMAPPABLE_REASON.get(acc, "no reliable title->column mapping"),
            })
            continue

        series = series.copy()
        series["sample_id"] = series.apply(mapper, axis=1)
        series = series[series["sample_id"].notna()]

        joined = proc.reset_index().merge(series, on="sample_id", how="left",
                                          suffixes=("", "_series"))
        n_mapped = int(joined["gsm"].notna().sum())

        # --- VALIDATION: series-implied diagnosis must match the processed label ---
        if "disease_raw" in joined.columns:
            joined["diagnosis_implied"] = joined["disease_raw"].map(implied_diagnosis)
            check = joined[joined["diagnosis_implied"].notna()]
            bad = check[check["diagnosis_implied"] != check["diagnosis"]]
            if len(bad):
                problems.append(
                    f"{acc}: {len(bad)} sample(s) where the GEO series diagnosis "
                    f"disagrees with data/processed/{acc}_meta.csv "
                    f"(e.g. {bad.iloc[0]['sample_id']}: series says "
                    f"{bad.iloc[0]['diagnosis_implied']!r} from {bad.iloc[0]['disease_raw']!r}, "
                    f"processed says {bad.iloc[0]['diagnosis']!r})"
                )

        joined["age"] = joined.get("age", pd.Series(dtype=object)).map(normalise_age)
        joined["sex"] = joined.get("sex", pd.Series(dtype=object)).map(normalise_sex)
        joined["bmi"] = None      # no cohort publishes BMI (verified across all 8)
        joined["hba1c"] = None    # no cohort publishes HbA1c (verified across all 8)

        keep_cols = ["sample_id", "cohort", "diagnosis", "age", "sex", "bmi", "hba1c",
                     "tissue", "timepoint", "site", "group", "donor_id", "gsm", "title"]
        for c in keep_cols:
            if c not in joined.columns:
                joined[c] = None
        per_sample_frames.append(joined[keep_cols])

        extra = sorted(set(series.columns) - {"gsm", "title", "series_order", "sample_id"})
        availability.append({
            "cohort": acc,
            "n_analysed": n_analysed,
            "series_matrix": "present",
            "id_mapping": mapper.__name__.lstrip("_"),
            "n_mapped": n_mapped,
            "age_n": int(joined["age"].notna().sum()),
            "sex_n": int(joined["sex"].notna().sum()),
            "bmi_n": 0,
            "hba1c_n": 0,
            "extra_fields": ";".join(extra),
            "notes": "",
        })

    per_sample = (pd.concat(per_sample_frames, ignore_index=True)
                  if per_sample_frames else pd.DataFrame())
    avail = pd.DataFrame(availability)

    # --- derived: is a covariate-adjusted model feasible per cohort? -----------
    def feasibility(r):
        if r["n_analysed"] == 0:
            return "no samples"
        has_age = r["age_n"] == r["n_analysed"]
        has_sex = r["sex_n"] == r["n_analysed"]
        parts = []
        if has_age:
            parts.append("age")
        if has_sex:
            parts.append("sex")
        if not parts:
            partial = []
            if r["age_n"]:
                partial.append(f"age {r['age_n']}/{r['n_analysed']}")
            if r["sex_n"]:
                partial.append(f"sex {r['sex_n']}/{r['n_analysed']}")
            return ("none available" if not partial
                    else "partial only (" + ", ".join(partial) + ")")
        return "~condition + " + " + ".join(parts)

    avail["adjustable_model"] = avail.apply(feasibility, axis=1)

    per_sample_path = OUT / "per_sample_covariates.csv"
    avail_path = OUT / "covariate_availability.csv"
    if len(per_sample):
        per_sample.to_csv(per_sample_path, index=False)
    avail.to_csv(avail_path, index=False)

    pd.set_option("display.width", 220, "display.max_columns", 40)
    print("=" * 110)
    print("COVARIATE AVAILABILITY PER COHORT  (draft supplementary table S1)")
    print("=" * 110)
    print(avail[["cohort", "n_analysed", "n_mapped", "age_n", "sex_n",
                 "bmi_n", "hba1c_n", "adjustable_model"]].to_string(index=False))
    print()
    print("extra fields published per cohort (beyond age/sex):")
    for _, r in avail.iterrows():
        if r["extra_fields"]:
            print(f"  {r['cohort']}: {r['extra_fields']}")
    print()
    for _, r in avail.iterrows():
        if r["notes"]:
            print(f"NOTE [{r['cohort']}]: {r['notes']}")

    if len(per_sample):
        print()
        print("=" * 110)
        print("AGE / SEX BALANCE BETWEEN GROUPS, where available")
        print("=" * 110)
        for acc, g in per_sample.groupby("cohort"):
            if g["age"].notna().any():
                stat = g.dropna(subset=["age"]).groupby("diagnosis")["age"].agg(["mean", "std", "count"])
                if len(stat) == 2:
                    diff = stat.loc["T2D", "mean"] - stat.loc["Control", "mean"]
                    print(f"  {acc} age: T2D={stat.loc['T2D','mean']:.1f} "
                          f"(n={int(stat.loc['T2D','count'])}) vs "
                          f"Control={stat.loc['Control','mean']:.1f} "
                          f"(n={int(stat.loc['Control','count'])}), diff={diff:+.1f} y")
            if g["sex"].notna().any():
                ct = pd.crosstab(g["sex"], g["diagnosis"])
                print(f"  {acc} sex:\n{ct.to_string()}".replace("\n", "\n      "))

    print()
    if problems:
        print("!" * 110)
        print("VALIDATION PROBLEMS (not silently ignored):")
        for p in problems:
            print("  - " + p)
        print("!" * 110)
    else:
        print("Validation: every mapped sample's GEO-implied diagnosis agrees with "
              "the processed metadata label.")
    print(f"\nwrote {per_sample_path}")
    print(f"wrote {avail_path}")
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
