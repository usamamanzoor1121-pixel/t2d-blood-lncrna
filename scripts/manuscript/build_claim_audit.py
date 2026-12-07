#!/usr/bin/env python3
"""
build_claim_audit.py — the Stage 10 claim inventory.

Every scientific claim in the baseline manuscript, with the committed output
that supports or contradicts it, and the action taken. The audit is held as
data here so it regenerates and so each row can be checked against the
paragraph it cites (`results/revised/stage10/baseline_manuscript_text.md`).

EVIDENCE STATUS vocabulary, fixed before the audit was written:
  supported            the committed evidence confirms the claim as stated
  partially_supported  true in a narrower scope, or true but under-qualified
  contradicted         the committed evidence says otherwise
  unresolved           cannot be settled from the repository; needs the author

ACTION vocabulary: retain · revise · qualify · remove

A claim is marked `supported` only when a specific committed file backs it.
"Looks reasonable" is not a status.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

OUT = Path("results/revised/stage10")

C = [
 # ---------------------------------------------------------------- ABSTRACT --
 dict(id="C01", loc="Abstract ¶6", type="numerical",
      original="eight independent GEO series ... containing a total of 466 samples",
      evidence="results/revised/metadata/per_sample_covariates.csv (450 mapped) + GSE280402 (16) = 466; docs/stage6_meta_analysis_report.md L115",
      status="supported", action="qualify",
      revised="Eight GEO series, 466 samples, were assembled; the revised whole-blood primary analysis uses 7 cohorts and 456 samples (239 T2D / 217 control) after GSE185011 is set aside as PBMC.",
      reason="Correct for the original scope. Must not be carried into statements about the revised whole-blood analysis (design §2, error E4)."),
 dict(id="C02", loc="Abstract ¶7", type="numerical",
      original="0 out of 39,541 genes tested across at least three studies, padj < 0.05; lowest padj was 0.13",
      evidence="criterion_variant_summary.csv: V1 published criterion, 16,666 genes, 0 at padj<0.05",
      status="partially_supported", action="revise",
      revised="No gene reached FDR significance under the published criterion (0 of 16,666 evaluable genes); the result is unchanged after identifier harmonisation and restriction to whole blood (0 of 15,096).",
      reason="The null is confirmed, but 39,541 counts raw identifiers before harmonisation. The harmonised, whole-blood-restricted universe is 15,096."),
 dict(id="C03", loc="Abstract ¶7", type="interpretive",
      original="suggests that the lack of signals across studies is due to no real signals existing across studies and not because of a statistical artifact",
      evidence="results/revised/power/power_report.txt: power 0.048 at d=0.3, 0.678 at d=0.5",
      status="contradicted", action="revise",
      revised="Calibration (λ = 1.08) indicates the null is not a statistical artefact. It does not establish biological absence: power is 0.048 at d = 0.3 (1.20-fold) and 0.678 at d = 0.5 (1.36-fold), so small effects remain undetectable.",
      reason="'No real signals exist' is not supported by a test with 4.8% power at the relevant effect size. Reviewer critique 1 and 15."),
 dict(id="C04", loc="Abstract ¶7", type="numerical",
      original="All three Wang et al. panel transcripts could be matched to known genes (CHCHD2, GRINA)",
      evidence="Manuscript ¶200: MSTRG.90147.1 has no public equivalent; superseded draft reads 'Two of the three'",
      status="contradicted", action="revise",
      revised="Two of the three panel transcripts were traced to annotated loci (CHCHD2, GRINA); the third, MSTRG.90147.1, has no equivalent in any GENCODE-annotated public dataset.",
      reason="Factual error introduced in Manuscript-FINAL (2): names two genes while claiming three, and contradicts the next sentence (error E1)."),
 dict(id="C05", loc="Abstract ¶7", type="typographical",
      original="a biologically logical, hypothesis-generating patternAll three Wang et al.",
      evidence="baseline paragraph text", status="contradicted", action="revise",
      revised="(sentence break restored)",
      reason="Two sentences are run together with no separator (error E1)."),
 dict(id="C06", loc="Abstract ¶7", type="biological",
      original="Promoter motif analysis identified NR1H4 (FXR) motifs ... as well as PPARA and VDR motifs ... a biologically logical, hypothesis-generating pattern",
      evidence="docs/stage9_motif_report.md §6.2, §9; motif_enrichment_results.tsv; tf_gtex_expression.csv",
      status="contradicted", action="remove",
      revised="Promoter motif scanning reproduced exactly, but no motif is enriched relative to real promoters after correction; the NR1H4 model occurs in 72.5% of background promoters, and PPARA/NR1H4/VDR form a single PWM-similarity cluster.",
      reason="Stage 9: 44 motifs significant vs shuffled DNA, 0 vs real promoters. NR1H4 is 0.00 TPM in whole blood."),
 dict(id="C07", loc="Abstract ¶8", type="interpretive",
      original="a short, exploratory, transparently selected candidate list which is supported by cross-cohort directional evidence and contains cohesive regulatory hypothesis",
      evidence="docs/stage7_validation_report.md §4; stability_classification.csv.gz (0 highly stable)",
      status="contradicted", action="revise",
      revised="A short exploratory candidate list is reported. None of its members is stable to leave-one-cohort-out removal, and the regulatory hypothesis attached to it is not supported.",
      reason="'Cohesive regulatory hypothesis' rests on the motif result that Stage 9 refuted."),
 # ------------------------------------------------------------- INTRODUCTION --
 dict(id="C08", loc="1. Introduction ¶12", type="numerical",
      original="Tkachenko et al. ... identified 2,065 genes that showed differential expression; 713 of these were 'integration-driven discoveries'",
      evidence="external citation [1], IJMS 2025;26(24):12046",
      status="supported", action="retain", revised="(unchanged)",
      reason="Attributed to the cited source, not to this analysis."),
 dict(id="C09", loc="1. Introduction ¶13", type="numerical",
      original="Wang et al. (2026) developed a three lncRNA based blood biomarker panel ... combined AUC = 0.73",
      evidence="external citation [2], PLoS One 2026;21(3):e0345359",
      status="supported", action="retain", revised="(unchanged)",
      reason="Attributed to the cited source."),
 # ------------------------------------------------------------------ METHODS --
 dict(id="C10", loc="2.3 Methods", type="methodological",
      original="per-cohort Welch's t-tests (single method)",
      evidence="docs/stage2_de_methods_report.md; 41 DE tables in results/revised/differential_expression/",
      status="partially_supported", action="revise",
      revised="The original analysis used Welch's t-test alone. The revision adds DESeq2, edgeR and limma-voom where raw counts exist; GSE185011 (FPKM) and GSE184050 (pre-normalised) support only limma-trend and Welch's.",
      reason="Reviewer critique 2. Method eligibility differs by cohort and must be stated (binding decision §3.3)."),
 dict(id="C11", loc="2.4 Methods", type="methodological",
      original="Stouffer's inverse-normal method weighted by sqrt(n) with a concordance discount",
      evidence="criterion_variant_summary.csv; docs/stage7_validation_report.md §3 (simulation)",
      status="partially_supported", action="qualify",
      revised="Retained as the published criterion, now benchmarked by simulation: under cohort-specific confounding the fixed-effect synthesis returns 58% false discoveries and Stouffer 41%, while a directional-concordance gate holds at 14% but is blind below 6 cohorts.",
      reason="Reviewer critique 13. The criterion was never benchmarked in the original."),
 dict(id="C12", loc="2.6 Methods", type="methodological",
      original="a −2000/+200 bp window around the GENCODE-annotated transcription start site",
      evidence="docs/stage9_motif_audit.md §4.3.3; tss_source_sensitivity.tsv",
      status="contradicted", action="revise",
      revised="Coordinates came from an Ensembl REST gene-level lookup, not from GENCODE and not from a transcript TSS. Four of nine genes have identical TSSs in both sources; of the five that differ, only GABPB1-AS1 changes materially (76 → 62 motifs, −18.4%).",
      reason="Documentation error, with its consequence measured rather than asserted."),
 dict(id="C13", loc="2.6 Methods", type="methodological",
      original="(implicit) motif scanning constitutes an enrichment analysis",
      evidence="docs/stage9_motif_report.md §1, §5",
      status="contradicted", action="revise",
      revised="The original scan applied no background set, statistical test or multiple-testing correction; 58–80 of 769 motifs clear the same threshold in every promoter tested (7.5–10.4%).",
      reason="Reviewer critique 7. 'Enrichment' cannot be applied to the original procedure."),
 # ------------------------------------------------------------------ RESULTS --
 dict(id="C14", loc="3.1 ¶80", type="numerical",
      original="none of the 39,541 genes tested reached statistical significance ... 0 out of 7,393 lncRNA ... 0 out of 19,178 protein coding",
      evidence="criterion_variant_summary.csv (V1 0/16,666; V3 0/15,096); gene_cohort_coverage.csv.gz",
      status="partially_supported", action="revise",
      revised="No gene reached FDR significance under the published criterion, in any of its four variants. In the harmonised whole-blood universe this is 0 of 15,096 genes (13,220 protein-coding, 984 lncRNA, 892 other).",
      reason="The null holds; the denominators change after harmonisation and whole-blood restriction."),
 dict(id="C15", loc="3.1 ¶80", type="statistical",
      original="genomic inflation factor λ = 1.08",
      evidence="original analysis; reconciled in docs/technical_audit.md",
      status="supported", action="retain", revised="(unchanged)",
      reason="Reconciled against the original outputs in Stage 0."),
 dict(id="C16", loc="3.2 ¶84", type="numerical",
      original="The top four genes identified as significantly associated with survival in all eight studies",
      evidence="no survival analysis exists anywhere in this project",
      status="contradicted", action="revise",
      revised="(remove 'survival'; these are case–control differential-expression results)",
      reason="Error E2: there is no survival analysis in this study."),
 dict(id="C17", loc="3.2 ¶84 vs Abstract ¶7", type="numerical",
      original="Results name EPHA2, LAS1L, TM9SF4, ZBED3; Abstract names EPHA2, TPCN1, ZBED3 + three lncRNAs",
      evidence="baseline paragraphs 84 and 7",
      status="contradicted", action="revise",
      revised="(one candidate list, used consistently, with the selection rule stated)",
      reason="Error E3: the Abstract and Results disagree on which genes are the candidates."),
 dict(id="C18", loc="3.2", type="interpretive",
      original="(implicit) the candidate list is stable",
      evidence="docs/stage7_validation_report.md §4.1–4.2; stability_classification.csv.gz",
      status="contradicted", action="revise",
      revised="No gene in any track is highly stable to leave-one-cohort-out. Removing the largest cohort (GSE221521) multiplies discoveries tenfold and replaces ~90% of the list (Jaccard 0.068).",
      reason="Reviewer critique 14."),
 dict(id="C19", loc="3.3 ¶165", type="numerical",
      original="Of Tkachenko et al.'s five 'consistent' genes, only TPCN1 reached near-significance (p=4.7e-4, padj=0.40)",
      evidence="results/revised/meta_analysis/original_vs_revised.csv.gz",
      status="supported", action="retain", revised="(unchanged)",
      reason="Reproduced in the revised meta-analysis."),
 dict(id="C20", loc="3.3 ¶165", type="unresolved",
      original="the blood-insulin-resistance gene signature from BIRTHS",
      evidence="term appears in both drafts; no definition or citation anywhere in the manuscript or repository",
      status="unresolved", action="qualify",
      revised="(author to define the acronym and supply the citation, or the gene list is cited directly)",
      reason="An undefined acronym carrying a literature claim. Not guessed."),
 dict(id="C21", loc="3.4 ¶167", type="biological",
      original="The promoter of TPCN1 contained motifs for three well-known metabolic nuclear receptors, PPARA, NR1H4 (FXR), and VDR",
      evidence="motif_redundancy_clusters.tsv: one cluster, 7 models, 4 TFs (NR1H4, PPARA, RORG, VDR), PWM correlation ≥0.80",
      status="contradicted", action="revise",
      revised="These are not three independent observations: the PPARA, NR1H4 and VDR models fall in a single PWM-similarity cluster sharing the nuclear-receptor half-site.",
      reason="Stage 9 §9. Reviewer critique 7."),
 dict(id="C22", loc="3.4 ¶168 (Table 3)", type="methodological",
      original="Results for each of the 9 genes studied (90 potential binding site locations)",
      evidence="trackA_per_gene.tsv; trackA_all_qualifying_motifs.tsv (640 qualifying pairs)",
      status="partially_supported", action="qualify",
      revised="90 rows are reported from 640 motif–gene pairs that met the same threshold; the table is the ten highest-scoring per gene, and 19 equally perfect matches were discarded by that cut-off.",
      reason="The count is right; what it is a count *of* was not stated."),
 dict(id="C23", loc="3.5 ¶200", type="methodological",
      original="MSTRG.90147.1 ... cannot be validated with other external data",
      evidence="manuscript ¶200; consistent with Stage 0 reconciliation",
      status="supported", action="retain", revised="(unchanged)",
      reason="A valid methodological point the reviewer also endorsed (critique 8)."),
 # --------------------------------------------------------------- DISCUSSION --
 dict(id="C24", loc="4. Discussion ¶202", type="interpretive",
      original="the calibration check (λ=1.08) confirms that the lack of significance was not due to an incorrect or too liberal statistical test",
      evidence="power_report.txt", status="partially_supported", action="qualify",
      revised="Calibration indicates the test is not miscalibrated. It does not address power, which is the binding constraint here.",
      reason="True but incomplete; the 'therefore' in the original does not follow."),
 dict(id="C25", loc="4. Discussion ¶202", type="novelty",
      original="lncRNA, a class of molecules that has never been tested in such numbers or in the same way in this tissue",
      evidence="no systematic search for prior lncRNA meta-analyses was performed in this project",
      status="unresolved", action="qualify",
      revised="(soften to 'to our knowledge', or support with a documented search)",
      reason="A novelty claim with no evidence base in the repository."),
 dict(id="C26", loc="4. Discussion ¶203", type="interpretive",
      original="Tkachenko et al. ... potentially identifying genes that were influenced by only one or two very large, non-representative cohorts",
      evidence="pooled_vs_meta_matched.csv: 723 pooled → 59 after ComBat-seq → 0 with cohort as fixed effect; stage7 LOCO",
      status="supported", action="revise",
      revised="(strengthen with the measured numbers, which now support the claim directly)",
      reason="Reviewer critique 5. The revision supplies the side-by-side the reviewer asked for."),
 dict(id="C27", loc="4. Discussion ¶204", type="interpretive",
      original="The exploratory candidates listed in Table 2 should be considered as putative biomarkers.",
      evidence="superseded draft reads 'are NOT put forward as validated biomarkers'; stability_classification.csv.gz (0 highly stable)",
      status="contradicted", action="revise",
      revised="The exploratory candidates in Table 2 are not put forward as biomarkers, validated or putative. None is stable to leave-one-cohort-out removal.",
      reason="Manuscript-FINAL (2) inverted a hedge that the earlier draft had stated correctly. Reviewer critique 15 (error E5)."),
 dict(id="C28", loc="4. Discussion ¶204(c)", type="methodological",
      original="a logical, non-random motif pattern ... that was not selected post-hoc from a larger group of candidate genes",
      evidence="docs/stage9_motif_report.md §1, §6.1",
      status="contradicted", action="remove",
      revised="(removed)",
      reason="True of the genes, false of the motifs: 10 were retained from 58–80 that qualified per gene. 'Non-random' was never tested."),
 dict(id="C29", loc="4.1 Limitations ¶207", type="methodological",
      original="(no mention of cell composition among the five limitations)",
      evidence="docs/stage4_deconvolution_report.md: adjustment removes 75–98% of within-cohort signal; 8 stable genes remain",
      status="contradicted", action="revise",
      revised="Cell composition is added as a primary limitation, with the measured magnitude.",
      reason="Reviewer critique 3. This is a central limitation, not a footnote (binding decision §3.4)."),
 dict(id="C30", loc="4.1 Limitations ¶207(4)", type="methodological",
      original="The identification of promoter motifs is based upon computational prediction and does not represent experimentally verified regulatory interactions",
      evidence="docs/stage9_motif_report.md",
      status="supported", action="qualify",
      revised="(retained, and extended: the motifs are also not enriched relative to real promoters)",
      reason="The original caveat was correct as far as it went."),
 # -------------------------------------------------------------- CONCLUSIONS --
 dict(id="C31", loc="5. Conclusions ¶209", type="numerical",
      original="eight independent public T2DM whole-blood transcriptomic cohorts (466 samples)",
      evidence="GSE185011 is PBMC (docs/decision_reports/gse185011_pbmc_tissue_mismatch.md)",
      status="partially_supported", action="revise",
      revised="Seven whole-blood cohorts (456 samples); GSE185011 is PBMC and is reported separately.",
      reason="Describing eight cohorts as 'whole-blood' is incorrect (binding decision §3.2)."),
 dict(id="C32", loc="5. Conclusions ¶209", type="biological",
      original="for two loci, a coherent metabolic nuclear receptor motif signature",
      evidence="docs/stage9_motif_report.md §6.2, §9, §13",
      status="contradicted", action="remove",
      revised="(removed)",
      reason="Not enriched against real promoters; one PWM cluster, not a signature; NR1H4 and PPARA are not expressed in whole blood."),
 dict(id="C33", loc="5. Conclusions ¶209", type="interpretive",
      original="failed to identify any gene ... This negative finding represents a significant contribution",
      evidence="criterion_variant_summary.csv; power_report.txt",
      status="partially_supported", action="qualify",
      revised="(retained, with the power qualification attached so the null is not read as biological absence)",
      reason="Reviewer critique 15: 'not detectable' must not slip toward 'not present'."),
 # ---------------------------------------------------------- DATA / FUNDING --
 dict(id="C34", loc="Data availability ¶215", type="methodological",
      original="To ensure the ability to exactly reproduce the results presented in this paper, all dependency versions have been specified within the file requirements.txt",
      evidence="docs/stage9_motif_audit.md §3: six of nine promoter sequences were never saved; Ensembl release unrecoverable",
      status="partially_supported", action="qualify",
      revised="Dependencies are pinned. The original motif step additionally depended on live Ensembl REST queries whose sequences were not archived; the revision commits them so that step is now reproducible offline.",
      reason="Pinned dependencies do not make a network-dependent step reproducible."),
 dict(id="C35", loc="Data availability ¶215", type="methodological",
      original="Nextflow (main.nf) ... verified to complete its entire process (5 of 5 steps completed; 17 minutes 40 seconds)",
      evidence="docs/technical_audit.md; data/pipeline_report.html",
      status="supported", action="retain", revised="(unchanged)",
      reason="Reconciled against the committed pipeline report in Stage 0."),
 dict(id="C36", loc="Ethics ¶213", type="editorial",
      original="ethics statement appears under the Funding heading",
      evidence="baseline_manuscript_paragraphs.tsv section labels",
      status="unresolved", action="qualify",
      revised="(author/journal to confirm required section headings)",
      reason="May be an artefact of heading styles rather than content; flagged, not silently restructured."),
 # ----------------------------------------------- claims ADDED by the revision --
 dict(id="C37", loc="NEW — Results", type="numerical",
      original="(absent)",
      evidence="meta_A_protein_coding.csv.gz, meta_B_lncRNA.csv.gz",
      status="supported", action="revise",
      revised="Under a fixed-effect inverse-variance synthesis with BH applied within coverage stratum, 99 protein-coding and 7 lncRNA genes reach significance — a different, more sensitive estimator than the published criterion, under which none does.",
      reason="The revision must report what its own method finds, alongside the confirmation of the original null."),
 dict(id="C38", loc="NEW — Results", type="numerical",
      original="(absent)",
      evidence="docs/stage8_enrichment_report.md §6.3, §7.4",
      status="supported", action="revise",
      revised="The 60 stability-filtered protein-coding genes are enriched for neutrophil/secretory-granule components (specific granule lumen, 5 genes, 18.1×, BH 4.9e-4). Removing CAMP and MMP8 — the two genes shared with the PC-B positive control — leaves 1 of 18 terms significant.",
      reason="Reviewer critique 9. Reported with its dependence, never as independent replication."),
 dict(id="C39", loc="NEW — Results", type="numerical",
      original="(absent)",
      evidence="docs/stage7_validation_report.md §2.4; pc_T2D_control_results.csv",
      status="supported", action="revise",
      revised="The TXNIP positive control was not recovered (1 of 7 leave-one-out analyses; padj 0.41).",
      reason="Reviewer critique 12. A failed positive control is reported, not concealed."),
 dict(id="C40", loc="NEW — Results", type="numerical",
      original="(absent)",
      evidence="docs/stage5_hobotnica_report.md",
      status="supported", action="revise",
      revised="A chance-level Hobotnica H-score on the installed implementation is ~0.501, not 0; 624 cross-cohort transfers give a mean separation fraction of −0.0015, and in-sample separation is predicted by cohort size (ρ = −0.929).",
      reason="Reviewer Phase 3. In-sample performance is not independent validation (binding decision §3.7)."),
 dict(id="C41", loc="NEW — Results", type="numerical",
      original="(absent)",
      evidence="docs/stage3_annotation_report.md; symbol_harmonisation_map.csv",
      status="supported", action="revise",
      revised="Identifier harmonisation changed the candidate list: H2AFY (original rank 1) is a symbol-vintage split that merges into MACROH2A1, and ENSG00000261799 (rank 2) depended on the PBMC cohort for its third contributing study.",
      reason="Reviewer critique 6. Two of the original top-ranked genes were identifier artefacts."),
 dict(id="C42", loc="NEW — Results", type="numerical",
      original="(absent)",
      evidence="gene_cohort_coverage.csv.gz: 984 lncRNA at k≥3, 94 at k=7",
      status="supported", action="revise",
      revised="Only 984 lncRNAs are evaluable in ≥3 whole-blood cohorts and 94 across all seven, against 13,220 protein-coding genes — so lncRNA conclusions rest on a far smaller comparable universe.",
      reason="Reviewer critiques 6 and 11 (binding decision §3.6)."),
]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(C)
    df = df.rename(columns={"id": "claim_id", "loc": "manuscript_location",
                            "type": "claim_type", "original": "original_wording",
                            "evidence": "evidence_source",
                            "status": "evidence_status",
                            "action": "required_action",
                            "revised": "proposed_wording", "reason": "reason"})
    cols = ["claim_id", "manuscript_location", "claim_type", "original_wording",
            "evidence_source", "evidence_status", "required_action",
            "proposed_wording", "reason"]
    df[cols].to_csv(OUT / "stage10_claim_audit.tsv", sep="\t", index=False)

    vocab_status = {"supported", "partially_supported", "contradicted", "unresolved"}
    vocab_action = {"retain", "revise", "qualify", "remove"}
    bad = set(df.evidence_status) - vocab_status
    bad |= set(df.required_action) - vocab_action
    if bad:
        raise SystemExit(f"value outside the fixed vocabulary: {bad}")
    if df.claim_id.duplicated().any():
        raise SystemExit("duplicate claim ids")

    print(f"claims audited: {len(df)}")
    print("\nby evidence status:")
    print(df.evidence_status.value_counts().to_string())
    print("\nby required action:")
    print(df.required_action.value_counts().to_string())
    print("\ncontradicted claims (must change):")
    for _, r in df[df.evidence_status.eq("contradicted")].iterrows():
        print(f"  {r.claim_id}  {r.manuscript_location:<24} {r.original_wording[:64]}")
    print(f"\nwrote -> {OUT}/stage10_claim_audit.tsv")


if __name__ == "__main__":
    main()
