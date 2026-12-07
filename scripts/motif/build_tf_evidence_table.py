#!/usr/bin/env python3
"""
build_tf_evidence_table.py — the curated transcription-factor evidence table.

THE SIX QUESTIONS, KEPT SEPARATE. Phase E of the Stage 9 brief requires that a
motif match never be allowed to stand in for transcription-factor activity.
Every row below is tagged with which of these it speaks to:

  1 motif_enrichment      sequence-level only (Phase D, not evidence of binding)
  2 blood_expression      is the factor present in whole blood at all?
  3 blood_binding         does it bind DNA in blood cells?
  4 target_regulation     does it regulate the implicated genes?
  5 t2d_link              is it linked to T2D anywhere?
  6 t2d_blood_specific    is there whole-blood T2D-specific evidence?

HOW IT STAYS HONEST. Every literature row carries a PMID and a verbatim
`supporting_quote`; the build **fails** if a cited PMID is absent from
`tf_literature_records.csv`, and `tests/test_stage9.py` checks each quote
against its retrieved abstract. Expression rows carry the GTEx value itself.
Where no evidence was retrieved, the table says so rather than leaving a
suggestive blank.

THE RESULT THIS TABLE EXISTS TO RECORD. Two of the four factors the manuscript
names are effectively absent from the tissue the study is about: NR1H4 (FXR) has
a GTEx whole-blood median of **0.0 TPM**, tied last of 54 tissues, and PPARA has
**0.71 TPM**, the lowest of all 54. A motif for a factor that is not expressed
cannot support a regulatory claim in that tissue, whatever the sequence says.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

OUT = Path("results/revised/stage9")

#: Curated literature rows. `claim` states only what the retrieved text states.
EVIDENCE: list[dict] = [
    # ------------------------------------------------------------- NR1H4 ----
    dict(tf="NR1H4", question="2 blood_expression", source="GTEx v8", pmid="",
         record="GTEx v8 medianGeneExpression, ENSG00000012504.13",
         claim="NR1H4 (FXR) median expression in whole blood is 0.0 TPM, tied "
               "last of 54 GTEx tissues. Liver 39.1, adrenal gland 22.9, "
               "terminal ileum 21.5 TPM.",
         evidence_type="reference database (bulk RNA-seq)",
         species="human", tissue="whole blood vs 53 others",
         supporting_quote="whole blood median 0.0 TPM; highest tissues Liver 39.1, "
                          "Adrenal_Gland 22.9, Small_Intestine_Terminal_Ileum 21.5",
         caveat="Bulk whole blood can mask a rare cell type, but a 0.0 median "
                "across a large cohort is not consistent with the factor being "
                "an active regulator in blood."),
    dict(tf="NR1H4", question="5 t2d_link", source="Europe PMC", pmid="35283218",
         claim="FXR/NR1H4 is a bile-acid receptor expressed mainly in liver, "
               "kidney and adrenal gland; its dysregulation in the gut-to-liver "
               "axis contributes to obesity, diabetes and NAFLD.",
         evidence_type="review of experimental literature",
         species="human and rodent", tissue="liver / intestine",
         supporting_quote="the nuclear hormone orphan receptor farnesoid X "
                          "receptor (FXR, NR1H4) was identified as a farnesol "
                          "receptor expressed mainly in liver, kidney, and "
                          "adrenal gland of rats",
         caveat="The T2D link is hepatic and enterohepatic. Nothing here is "
                "whole-blood evidence, and the quoted expression pattern is the "
                "opposite of what a blood regulatory claim needs."),
    # ------------------------------------------------------------- PPARA ----
    dict(tf="PPARA", question="2 blood_expression", source="GTEx v8", pmid="",
         record="GTEx v8 medianGeneExpression, ENSG00000186951.16",
         claim="PPARA median expression in whole blood is 0.71 TPM - the lowest "
               "of all 54 GTEx tissues. Liver 21.6, skeletal muscle 12.3 TPM.",
         evidence_type="reference database (bulk RNA-seq)",
         species="human", tissue="whole blood vs 53 others",
         supporting_quote="whole blood median 0.710477 TPM, rank 54 of 54; "
                          "highest tissues Liver 21.6, Muscle_Skeletal 12.3",
         caveat="Same caveat as NR1H4: low bulk expression does not exclude a "
                "specific progenitor population, but it does not support a "
                "mature-whole-blood regulatory claim."),
    dict(tf="PPARA", question="3 blood_binding", source="Europe PMC", pmid="25970251",
         claim="PPAR-alpha agonists synergise with the glucocorticoid receptor to "
               "promote self-renewal of burst-forming unit erythroid (BFU-E) "
               "progenitors, increasing mature red blood cell production.",
         evidence_type="experimental (in vitro, agonist + genetic)",
         species="mouse fetal liver and human progenitors",
         tissue="erythroid progenitors (not mature whole blood)",
         supporting_quote="activation of the peroxisome proliferator-activated "
                          "receptor α (PPAR-α) by the PPAR-α agonists "
                          "GW7647 and fenofibrate synergizes with the "
                          "glucocorticoid receptor (GR) to promote BFU-E self-renewal",
         caveat="Erythroid progenitors are a bone-marrow compartment. This is "
                "the closest blood-lineage evidence retrieved for PPARA and it "
                "is still not whole blood, and not T2D."),
    # --------------------------------------------------------------- VDR ----
    dict(tf="VDR", question="2 blood_expression", source="GTEx v8", pmid="",
         record="GTEx v8 medianGeneExpression, ENSG00000111424.10",
         claim="VDR median expression in whole blood is 7.34 TPM, rank 14 of 54 "
               "GTEx tissues - genuinely expressed in blood.",
         evidence_type="reference database (bulk RNA-seq)",
         species="human", tissue="whole blood vs 53 others",
         supporting_quote="whole blood median 7.33678 TPM, rank 14 of 54",
         caveat="Expression is a necessary, not sufficient, condition for "
                "regulatory activity at a given locus."),
    dict(tf="VDR", question="3 blood_binding", source="Europe PMC", pmid="20736230",
         claim="Genome-wide ChIP-seq identified 2,776 VDR-occupied genomic "
               "positions after calcitriol stimulation, with binding enriched "
               "near autoimmune- and cancer-associated GWAS genes.",
         evidence_type="experimental (ChIP-seq)",
         species="human", tissue="lymphoblastoid cell lines (blood lineage)",
         supporting_quote="After calcitriol stimulation, we identified 2776 "
                          "genomic positions occupied by the VDR and 229 genes "
                          "with significant changes in expression in response to "
                          "vitamin D",
         caveat="Real binding evidence in a blood-lineage cell line, but under "
                "ligand stimulation and not in whole blood; and none of this "
                "concerns the genes in this project."),
    # ------------------------------------------------------------- HIF1A ----
    dict(tf="HIF1A", question="2 blood_expression", source="GTEx v8", pmid="",
         record="GTEx v8 medianGeneExpression, ENSG00000100644.16",
         claim="HIF1A median expression in whole blood is 63.3 TPM, rank 19 of 54 "
               "GTEx tissues - well expressed in blood.",
         evidence_type="reference database (bulk RNA-seq)",
         species="human", tissue="whole blood vs 53 others",
         supporting_quote="whole blood median 63.3152 TPM, rank 19 of 54",
         caveat="As above: presence is not activity."),
    dict(tf="HIF1A", question="3 blood_binding", source="Europe PMC", pmid="29343683",
         claim="HIF-1alpha is required for IL-10-producing regulatory B cells in "
               "autoimmune disease, acting as a transcription factor in that "
               "lineage.",
         evidence_type="experimental (genetic, in vivo)",
         species="mouse", tissue="B cells",
         supporting_quote="Hypoxia-inducible factor-1α is a critical "
                          "transcription factor for IL-10-producing B cells in "
                          "autoimmune disease",
         caveat="Mouse, B cells, autoimmunity - not human whole blood and not T2D."),
    dict(tf="HIF1A", question="6 t2d_blood_specific", source="Europe PMC",
         pmid="22403299",
         claim="Peripheral blood monocyte expression profiling in recent-onset "
               "TYPE 1 diabetes found induction of HIF1A among a stress-response "
               "signature that stratified glycaemic control.",
         evidence_type="observational transcriptomics",
         species="human", tissue="peripheral blood monocytes",
         supporting_quote="The diabetes-associated expression signature identified "
                          "multiple perturbations in pathways controlling cellular "
                          "metabolism and survival, including endoplasmic reticulum "
                          "and oxidative stress (e.g., induction of HIF1A, DDIT3, "
                          "DDIT4, and GRP78)",
         caveat="THIS IS TYPE 1 DIABETES, not type 2, and monocytes rather than "
                "whole blood. It is the closest retrieved record to question 6 "
                "for any of the four factors, and it still does not answer it."),
]


def main() -> None:
    lit_path = OUT / "tf_literature_records.csv"
    if not lit_path.exists():
        sys.exit("tf_literature_records.csv is missing. Run "
                 "fetch_tf_evidence.py first (Windows interpreter: WSL has no "
                 "DNS on this machine).")
    lit = pd.read_csv(lit_path, dtype=str)
    lit["pmid"] = lit.pmid.fillna("").str.replace(r"\.0$", "", regex=True)
    retrieved = set(lit.pmid) - {""}

    df = pd.DataFrame(EVIDENCE)
    df["record"] = df.get("record", pd.Series([""] * len(df))).fillna("")
    df["identifier"] = [f"PMID:{p}" if p else r for p, r in zip(df.pmid, df.record)]

    cited = {p for p in df.pmid if p}
    missing = sorted(cited - retrieved)
    if missing:
        sys.exit(f"ABORT: these pmids are cited but were never retrieved: "
                 f"{missing}. Either fetch them or remove the claim.")

    meta = lit.drop_duplicates("pmid").set_index("pmid")
    df["title"] = [meta.title.get(p, "") if p else "" for p in df.pmid]
    df["journal"] = [meta.journal.get(p, "") if p else "" for p in df.pmid]
    df["year"] = [meta.year.get(p, "") if p else "" for p in df.pmid]
    df["access_date"] = "2026-11-13"

    cols = ["tf", "question", "identifier", "source", "pmid", "title", "journal",
            "year", "access_date", "claim", "evidence_type", "species", "tissue",
            "supporting_quote", "caveat"]
    df[cols].to_csv(OUT / "external_evidence.tsv", sep="\t", index=False)

    # A compact per-TF verdict across the six questions.
    gtex = pd.read_csv(OUT / "tf_gtex_expression.csv")
    rows = []
    for tf in sorted(df.tf.unique()):
        d = df[df.tf.eq(tf)]
        g = gtex[gtex.tf.eq(tf)]
        tpm = float(g.gtex_whole_blood_median_tpm.iloc[0]) if len(g) else float("nan")
        rank = g.gtex_whole_blood_rank_of_tissues.iloc[0] if len(g) else ""
        answered = {q.split()[1] for q in d.question}
        rows.append({
            "tf": tf,
            "gtex_whole_blood_tpm": tpm,
            "gtex_whole_blood_rank_of_54": rank,
            "expressed_in_whole_blood": "yes" if tpm >= 1 else "no (effectively absent)",
            "blood_binding_evidence": "yes" if "blood_binding" in answered else "none retrieved",
            "target_regulation_evidence": "none retrieved",
            "t2d_link_evidence": "yes" if "t2d_link" in answered or
                                 "t2d_blood_specific" in answered else "none retrieved",
            "whole_blood_T2D_specific_evidence": "none retrieved",
            "n_curated_records": len(d),
        })
    verdict = pd.DataFrame(rows)
    verdict.to_csv(OUT / "tf_evidence_verdict.tsv", sep="\t", index=False)

    print(f"external_evidence.tsv: {len(df)} curated records across "
          f"{df.tf.nunique()} transcription factors")
    print(f"all {len(cited)} cited pmids verified present in the retrieved set\n")
    print(verdict.to_string(index=False))


if __name__ == "__main__":
    main()
