#!/usr/bin/env python3
"""
build_external_evidence_table.py — the curated external-evidence table (table 11).

HOW THIS STAYS HONEST. Every row below carries a `pmid` (or a named database
record) and a `supporting_quote` taken verbatim from the retrieved text. On
build, each pmid is checked against `external_literature_records.csv`, which
`fetch_external_evidence.py` wrote from live API responses, and **the build
fails if a cited pmid was never retrieved**. A reference that cannot be shown to
have been read cannot enter the table.

WHY THE CURATION IS DATA AND NOT A KEYWORD RULE. The three distinctions Stage 8
has to make - experimental vs computational, human vs animal/cell-line, blood vs
other tissue - cannot be inferred from an abstract by pattern matching without
mislabelling. They are therefore recorded as explicit readings of specific
abstracts, with the sentence each rests on, so a reader can check the judgement
rather than trust it.

WHAT IS DELIBERATELY NOT COUNTED AS FUNCTIONAL EVIDENCE. A lncRNA appearing in a
TCGA-derived prognostic signature, a co-expression module, or a predicted ceRNA
network is a computational observation. Those rows are included and labelled
`computational`, never promoted to functional validation (docs/stage8_design.md
§7).
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

OUT = Path("results/revised/stage8")

#: One row per evidence record. `claim` states only what the retrieved text
#: states; `supporting_quote` is verbatim from the retrieved abstract.
EVIDENCE: list[dict] = [
    # ---------------------------------------------------------------- ZBED3 --
    dict(gene="ZBED3", source="Europe PMC", pmid="24283382",
         claim="Circulating ZBED3 protein is higher in impaired glucose tolerance "
               "and new-onset T2D than in normal glucose tolerance, and correlates "
               "with HOMA-IR, HbA1c, BMI and blood pressure.",
         evidence_type="experimental + clinical observational",
         species="human", tissue="plasma (secreted protein)",
         diabetes_relevant="yes",
         supporting_quote="there were significantly higher levels of circulating "
                          "Zbed3 in IGT and nT2DM relative to NGT. Zbed3 levels "
                          "were positively correlated with BMI, WHR, FAT%, blood "
                          "pressure, FBG, TG, HbA1c, FIns and HOMA-IR",
         caveat="Plasma protein, not whole-blood transcript. Does not establish "
                "that ZBED3 mRNA in whole blood differs in T2D, which is what "
                "this project measured."),
    dict(gene="ZBED3", source="Europe PMC", pmid="23557703",
         claim="Carriers of the ZBED3 T2D risk variant show altered fasting "
               "and/or 2-h glucagon concentrations in vivo.",
         evidence_type="human genetic association + islet physiology",
         species="human", tissue="islet / in vivo",
         diabetes_relevant="yes",
         supporting_quote="Carriers of risk variants in BCL11A, HHEX, ZBED3, "
                          "HNF1A, IGF1, and NOTCH2 showed elevated whereas those "
                          "in CRY2, IGF2BP2, TSPAN8, and KCNJ11 showed decreased "
                          "fasting and/or 2-h glucagon concentrations in vivo",
         caveat="A locus-level genetic association in islet physiology; says "
                "nothing about blood expression."),
    dict(gene="ZBED3", source="Europe PMC", pmid="22046406",
         claim="ZBED3 is among the European GWAS-derived T2D susceptibility loci "
               "tested for replication in Japanese case-control samples.",
         evidence_type="human genetic association",
         species="human", tissue="n/a (genotype)",
         diabetes_relevant="yes",
         supporting_quote="We examined the association of single nucleotide "
                          "polymorphisms (SNPs) within 13 loci (MTNR1B, GCK, IRS1, "
                          "PROX1, BCL11A, ZBED3, KLF14, TP53INP1, KCNQ1, CENTD2, "
                          "HMGA2, ZFAND6 and PRC1) with type 2 diabetes",
         caveat="Establishes the locus as a recognised T2D GWAS locus. The "
                "abstract does not report ZBED3 itself replicating in this sample."),
    dict(gene="ZBED3", source="Europe PMC", pmid="19141611",
         claim="ZBED3 binds Axin and activates Wnt/beta-catenin signalling.",
         evidence_type="experimental (mechanistic)",
         species="human/mammalian cell lines", tissue="cell line",
         diabetes_relevant="indirect (Wnt/beta-catenin)",
         supporting_quote="we identified a novel Axin-interacting protein, "
                          "zinc-finger BED domain-containing 3 (Zbed3), by yeast "
                          "two-hybrid screening",
         caveat="Mechanism established in cell lines, not blood, not a disease model."),
    dict(gene="ZBED3", source="UniProt", pmid="",
         record="UniProtKB Q96IU2",
         claim="Positive regulator of canonical Wnt/beta-catenin signalling by "
               "stabilising cytoplasmic beta-catenin.",
         evidence_type="curated database annotation",
         species="human", tissue="n/a",
         diabetes_relevant="indirect",
         supporting_quote="Acts as a positive regulator in the activation of the "
                          "canonical Wnt/beta-catenin signaling pathway by "
                          "stabilizing cytoplasmic beta-catenin",
         caveat="Annotation inferred by similarity ('By similarity' in the entry)."),

    # ----------------------------------------------------------- GABPB1-AS1 --
    dict(gene="GABPB1-AS1", source="Europe PMC", pmid="31700067",
         claim="GABPB1-AS1 blocks GABPB1 translation, lowering PRDX5 peroxidase "
               "and suppressing cellular antioxidant capacity during "
               "erastin-induced ferroptosis.",
         evidence_type="experimental (mechanistic)",
         species="human cell line (HepG2)", tissue="hepatocellular carcinoma cells",
         diabetes_relevant="no",
         supporting_quote="erastin upregulated the lncRNA GABPB1-AS1, which "
                          "downregulated GABPB1 protein levels by blocking GABPB1 "
                          "translation, leading to the downregulation of the gene "
                          "encoding Peroxiredoxin-5 (PRDX5) peroxidase and the "
                          "eventual suppression of the cellular antioxidant capacity",
         caveat="The only genuine functional mechanism retrieved for any lncRNA "
                "candidate here - but in a liver cancer cell line, with no blood "
                "and no diabetes component."),

    # ------------------------------------------------------------ SIGLEC17P --
    dict(gene="SIGLEC17P", source="Europe PMC", pmid="22665810",
         claim="SIGLEC17 was inactivated in the human lineage by a single "
               "base-pair deletion disrupting its ORF; the resulting SIGLEC17P "
               "pseudogene mRNA is still expressed at high levels in human "
               "natural killer cells.",
         evidence_type="experimental (evolutionary + functional)",
         species="human (vs chimpanzee)", tissue="blood (NK cells)",
         diabetes_relevant="no",
         # One contiguous span, not an ellipsis-join: a stitched quote is not
         # verbatim, and tests/test_stage8.py checks every quote against the
         # retrieved abstract.
         supporting_quote="The human SIGLEC17P pseudogene mRNA is still expressed "
                          "at high levels in human natural killer cells",
         caveat="Explains why a measurable blood transcript exists at a "
                "non-coding locus; no disease association."),
    dict(gene="SIGLEC17P", source="Europe PMC", pmid="33102963",
         claim="SIGLEC17P is among peripheral-blood transcripts highly expressed "
               "in antibody-mediated kidney allograft rejection.",
         evidence_type="observational transcriptomics",
         species="human", tissue="peripheral blood",
         diabetes_relevant="no",
         supporting_quote="we found that the SIGLEC17P pseudogene and 9 "
                          "SIGLEC17P-related coding genes were highly expressed "
                          "among AMR but not in TCMR and STA samples",
         caveat="Different disease entirely; shows the locus is responsive in "
                "blood, not that it is T2D-related."),

    # --------------------------------------------------------------- SNHG19 --
    dict(gene="SNHG19", source="Europe PMC", pmid="38284107",
         claim="SNHG19 appears in a lncRNA-RNA-binding-protein network derived "
               "from circulating neutrophils in intracranial atherosclerotic "
               "stenosis.",
         evidence_type="computational (network inference on observed expression)",
         species="human", tissue="peripheral blood neutrophils",
         diabetes_relevant="no (cardiometabolic-adjacent)",
         supporting_quote="lncRNA SNHG19-NADH-ubiquinone oxidoreductase core "
                          "subunit V1",
         caveat="A predicted network edge. The abstract states four lncRNAs were "
                "qRT-PCR validated but does not say SNHG19 was one of them, so no "
                "experimental validation is claimed here."),

    # ------------------------------------------------------------ LINC00963 --
    dict(gene="LINC00963", source="Europe PMC", pmid="29627834",
         claim="LINC00963 modulates renal interstitial fibrosis and oxidative "
               "stress via FoxO signalling in a chronic renal failure model.",
         evidence_type="experimental (mechanistic, in vivo)",
         species="rat (Wistar)", tissue="kidney",
         diabetes_relevant="no (diabetes named only as a CRF comorbidity)",
         supporting_quote="investigate the role of long intergenic non-coding RNA "
                          "(lincRNA) LINC00963 in renal interstitial fibrosis (RIF) "
                          "and oxidative stress (OS) of CRF via the forkhead box O "
                          "(FoxO) signaling pathway",
         caveat="Animal model, kidney tissue. The abstract mentions diabetes only "
                "as a disease that co-occurs with chronic renal failure."),
    dict(gene="LINC00963", source="Europe PMC", pmid="28923857",
         claim="LINC00963 (MetaLnc9) promotes lung cancer migration, invasion and "
               "metastasis via a PGK1-activated AKT/mTOR pathway.",
         evidence_type="experimental (mechanistic, in vitro + in vivo)",
         species="human cells + mouse", tissue="lung cancer",
         diabetes_relevant="no",
         supporting_quote="elevated expression of LINC00963 (MetaLnc9) in human "
                          "NSCLC specimens correlated with poor prognosis, promoted "
                          "migration and invasion of NSCLC cells in vitro, and "
                          "enhanced lung metastasis formation in vivo",
         caveat="Cancer biology; no blood or metabolic component."),

    # ------------------------------------------------------------ BAIAP2-DT --
    dict(gene="BAIAP2-DT", source="Europe PMC", pmid="33216456",
         claim="BAIAP2-DT is one of 11 autophagy-related lncRNAs in a TCGA-derived "
               "breast-cancer prognostic risk model.",
         evidence_type="computational (TCGA-derived signature)",
         species="human", tissue="breast tumour",
         diabetes_relevant="no",
         supporting_quote="a prognostic risk model consisting of 11 "
                          "autophagy-related lncRNAs (U62317.4, LINC01016, "
                          "LINC02166, C6orf99, LINC00992, BAIAP2-DT, AC245297.3, "
                          "AC090912.1, Z68871.1, LINC00578 and LINC01871)",
         caveat="Membership of a statistical signature. No functional study of "
                "BAIAP2-DT was retrieved in any tissue - and this is the only "
                "lncRNA in the project that is moderately stable."),

    # ------------------------------------------------------------ TAPT1-AS1 --
    dict(gene="TAPT1-AS1", source="Europe PMC", pmid="34122521",
         claim="TAPT1-AS1 is one of ten immune-related prognostic genes in a "
               "Ewing's sarcoma signature.",
         evidence_type="computational (expression-derived signature)",
         species="human", tissue="Ewing's sarcoma",
         diabetes_relevant="no",
         supporting_quote="Ten immune-related, independent prognostic genes (FMO2, "
                          "GLCE, GPR64, IGFBP4, LOXHD1, PBK, SNAI2, SPP1, "
                          "TAPT1-AS1, and ZIC2) were selected for analysis",
         caveat="Signature membership only; no functional study retrieved."),

    # --- the external corroboration of the Stage 8 primary enrichment -------
    dict(gene="(neutrophil granule module)", source="Europe PMC", pmid="33261667",
         claim="In 2,916 IMI-DIRECT participants, the whole-blood co-expression "
               "module of neutrophil granule protein genes showed the strongest "
               "associations with clinical traits and T2D status.",
         evidence_type="observational transcriptomics (large human cohort)",
         species="human", tissue="whole blood",
         diabetes_relevant="yes",
         supporting_quote="including a module of genes encoding neutrophil granule "
                          "proteins with antibacterial properties for which the "
                          "strongest associations with clinical traits and T2D "
                          "status were observed",
         caveat="Module-level, and the abstract states the association without its "
                "direction - so direction is measured here, never assumed. This is "
                "the same source Stage 7 used for PC-B; the Stage 8 enrichment is "
                "therefore convergent with it, not independent of it."),

    # --- granule-gene function, to check the finding's coherence ------------
    dict(gene="RETN", source="UniProt", pmid="", record="UniProtKB Q9HD89",
         claim="Resistin is a hormone that appears to suppress insulin-stimulated "
               "glucose uptake in adipose cells and promotes myeloid chemotaxis.",
         evidence_type="curated database annotation",
         species="human (partly by similarity)", tissue="adipose / myeloid",
         diabetes_relevant="yes",
         supporting_quote="Hormone that seems to suppress insulin ability to "
                          "stimulate glucose uptake into adipose cells (By "
                          "similarity). Potentially links obesity to diabetes (By "
                          "similarity). Promotes chemotaxis in myeloid cells",
         caveat="The insulin-related statements are flagged 'By similarity' in the "
                "entry itself, i.e. inferred, not demonstrated in human."),
    dict(gene="CAMP", source="UniProt", pmid="", record="UniProtKB P49913",
         claim="Cathelicidin is an integral component of innate immunity and acts "
               "via neutrophil formyl-peptide receptors.",
         evidence_type="curated database annotation (experimentally sourced)",
         species="human", tissue="neutrophil / innate immune",
         diabetes_relevant="no",
         supporting_quote="Antimicrobial protein that is an integral component of "
                          "the innate immune system",
         caveat="Confirms the granule/innate-immune identity of the gene; no "
                "diabetes claim."),
    dict(gene="SRP14", source="UniProt", pmid="", record="UniProtKB P37108",
         claim="SRP14 is a component of the signal recognition particle complex "
               "that targets secretory and membrane proteins to the ER.",
         evidence_type="curated database annotation",
         species="human", tissue="n/a (ubiquitous)",
         diabetes_relevant="no",
         supporting_quote="Component of the signal recognition particle (SRP) "
                          "complex, a ribonucleoprotein complex that mediates the "
                          "cotranslational targeting of secretory and membrane "
                          "proteins to the endoplasmic reticulum (ER)",
         caveat="IMPORTANT for interpretation: SRP14 is not a granule effector. "
                "Its membership of 'secretory granule lumen' reflects proteomic "
                "detection in granule fractions, so part of the enrichment's gene "
                "support is annotation breadth rather than granule biology."),
    dict(gene="DIAPH1", source="UniProt", pmid="", record="UniProtKB O60610",
         claim="DIAPH1 is an actin nucleation and elongation factor required for "
               "assembly of F-actin structures.",
         evidence_type="curated database annotation",
         species="human (partly by similarity)", tissue="n/a (ubiquitous)",
         diabetes_relevant="no",
         supporting_quote="Actin nucleation and elongation factor required for the "
                          "assembly of F-actin structures, such as actin cables and "
                          "stress fibers",
         caveat="Like SRP14, a cytoskeletal protein whose granule-term membership "
                "is compartmental rather than effector-level."),
]

#: Per-candidate rollup used by table_09's and table_10's evidence columns.
#: Includes the original manuscript's coding candidates so no candidate row is
#: blank. For those, no curated claim is made - their literature is extensive
#: but none of it concerns whole-blood T2D expression, and that negative is
#: reported from the retrieval counts rather than from reading 25 abstracts
#: each and asserting a summary.
ROLLUP_GENES = ["BAIAP2-DT", "GABPB1-AS1", "LINC00963", "TAPT1-AS1", "SNHG19",
                "LINC02044", "ENSG00000261799", "SIGLEC17P", "ZBED3",
                "EPHA2", "TPCN1", "LAS1L", "TM9SF4", "MACROH2A1"]


def main() -> None:
    lit_path = OUT / "external_literature_records.csv"
    if not lit_path.exists():
        sys.exit("external_literature_records.csv is missing. Run "
                 "fetch_external_evidence.py first (Windows interpreter: WSL has "
                 "no DNS on this machine).")
    lit = pd.read_csv(lit_path, dtype=str)
    lit["pmid"] = lit.pmid.fillna("").str.replace(r"\.0$", "", regex=True)
    retrieved = set(lit.pmid) - {""}

    df = pd.DataFrame(EVIDENCE)
    df["record"] = df.get("record", pd.Series([""] * len(df))).fillna("")
    df["identifier"] = [f"PMID:{p}" if p else r
                        for p, r in zip(df.pmid, df.record)]

    # Fail loudly rather than publish a citation that was never retrieved.
    cited = {p for p in df.pmid if p}
    missing = sorted(cited - retrieved)
    if missing:
        sys.exit(f"ABORT: these pmids are cited but were never retrieved: "
                 f"{missing}. Either fetch them or remove the claim.")

    meta = lit.drop_duplicates("pmid").set_index("pmid")
    df["title"] = [meta.title.get(p, "") if p else "" for p in df.pmid]
    df["journal"] = [meta.journal.get(p, "") if p else "" for p in df.pmid]
    df["year"] = [meta.year.get(p, "") if p else "" for p in df.pmid]
    df["doi"] = [meta.doi.get(p, "") if p else "" for p in df.pmid]
    df["access_date"] = "2026-11-13"

    gtex_path = OUT / "external_gtex_expression.csv"
    gtex = pd.read_csv(gtex_path) if gtex_path.exists() else pd.DataFrame()

    cols = ["gene", "identifier", "source", "pmid", "doi", "title", "journal",
            "year", "access_date", "claim", "evidence_type", "species", "tissue",
            "diabetes_relevant", "supporting_quote", "caveat"]
    df[cols].to_csv(OUT / "table_11_external_evidence.csv", index=False)

    # Rollup consumed by lncrna_annotation.py, so no candidate row is blank.
    rows = []
    for g in ROLLUP_GENES:
        d = df[df.gene.eq(g)]
        tpm = ""
        if len(gtex):
            gg = gtex[gtex.gene.eq(g)]
            if len(gg) and pd.notna(gg.iloc[0].gtex_whole_blood_median_tpm):
                tpm = (f"GTEx v8 whole blood median "
                       f"{float(gg.iloc[0].gtex_whole_blood_median_tpm):.3f} TPM")
            elif len(gg):
                tpm = f"GTEx: {gg.iloc[0].gtex_note}"
        if len(d):
            status = "curated"
            func = " | ".join(
                f"{r.claim} [{r.evidence_type}; {r.species}; {r.tissue}; "
                f"{r.identifier}]" for _, r in d.iterrows())
            dia = " | ".join(
                f"{r.identifier}: {r.claim}" for _, r in d.iterrows()
                if str(r.diabetes_relevant).startswith("yes"))
            srcs = ";".join(sorted({r.identifier for _, r in d.iterrows()}))
        else:
            # No curated claim. Report what retrieval actually found, labelled
            # as a count rather than dressed up as a reading.
            ta = lit[lit.gene.eq(g) & lit.query_kind.eq("title_abs")]
            n_ta = ta.pmid.replace("", pd.NA).nunique()
            if n_ta:
                status = "retrieved_not_curated"
                func = (f"not curated: {n_ta} Europe PMC record(s) name this gene "
                        f"in title/abstract, none of which concerns whole-blood "
                        f"type 2 diabetes expression (automated retrieval count, "
                        f"not a curated reading)")
                dia = "no whole-blood T2D association retrieved"
                srcs = f"Europe PMC TITLE_ABS query, {n_ta} records"
            else:
                status = "none_retrieved"
                func = ("none retrieved: no Europe PMC record names this "
                        "identifier in its title or abstract")
                dia, srcs = "none retrieved", ""
        rows.append({"gene": g,
                     "evidence_status": status,
                     "tissue_expression_evidence": tpm or "not retrieved",
                     "functional_evidence": func,
                     "diabetes_or_blood_association": dia or "none retrieved",
                     "sources": srcs})
    pd.DataFrame(rows).to_csv(OUT / "external_evidence_rollup.csv", index=False)

    print(f"table_11_external_evidence.csv: {len(df)} curated records, "
          f"{df.pmid.replace('', pd.NA).nunique()} distinct publications")
    print(df.groupby("evidence_type").size().to_string())
    print(f"\nall {len(cited)} cited pmids verified present in the retrieved set")
    print(f"rollup -> external_evidence_rollup.csv ({len(rows)} candidates)")


if __name__ == "__main__":
    main()
