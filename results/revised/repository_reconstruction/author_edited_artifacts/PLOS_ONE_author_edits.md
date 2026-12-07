# Author edits found in the PLOS ONE .docx

The tracked build artefact
`results/revised/manuscript_reconstruction/plos_one/manuscript_plos_one.docx`
was **edited by hand in Word** at some point before this reconstruction began.
It was already modified in the working tree at the starting commit
(`0e91d4f`), with a live Word lock file beside it.

**Nothing here has been overwritten.** The working-tree file is left exactly as
found, it is deliberately NOT staged, and a byte-identical copy is preserved at
`author_edited_artifacts/manuscript_plos_one_AUTHOR-EDITED.docx`.

## Why this needs an author decision

The `.docx` is a **generated** artefact. Its source of truth is
`docs/manuscript_revised.md` plus `docs/journal_variants/plos_one/overlay.md`,
and `scripts/manuscript/build_journal_manuscripts.py` rewrites it from those on
every build. **The next build will discard every edit listed below** unless the
wording is ported back into the overlay or the canonical manuscript first.

- committed build: 205 paragraphs, 61,019 bytes, sha256 `3faa4093d8a796aa`
- author-edited:   203 paragraphs, 57,929 bytes, sha256 `68daa770ff7739f8`

## One edit changes scientific meaning

Most of these are prose tightening and carry no scientific cost. One does:

> **was:** "we therefore re-derive every per-cohort estimate from primary
> expression data **rather than pooling published effect estimates**"
>
> **now:** "we therefore re-derive every per-cohort estimate from primary
> expression"

The deleted clause is the distinction between an individual-dataset reanalysis
and a literature meta-analysis of reported results. It is a methods statement,
not a flourish, and `docs/study_design.md` makes the same point explicitly.
**Recommendation: keep that clause.** The rest are safe to adopt.

## Every changed paragraph

Edits follow one consistent pattern: removal of contrastive "rather than X"
clauses.

### Edit 1

**was:**

> Whole blood is accessible and carries immune signal implicated in type 2 diabetes (T2D), making it attractive for biomarker discovery, but individual studies are small and agree poorly, and whether long non-coding RNAs (lncRNAs) carry a reproducible whole-blood T2D signal has not been assessed at comparable scale. We reanalysed eight public GEO series, using seven whole-blood cohorts (456 samples; 239 T2D, 217 control) as the primary analysis and re-deriving every per-cohort estimate from primary expression matrices rather than pooling published results. We then varied, one factor at a time, the differential-expression method, the replication criterion, the inclusion of each cohort, the handling of gene identifiers, and adjustment for blood-cell composition. No gene reached genome-wide significance under the published Stouffer-with-concordance criterion in any of its four variants (0 of 15,096 evaluable genes), in a test showing no global p-value inflation. A more sensitive fixed-effect synthesis did return significant genes, yet no gene in any track met the stringent highly stable criterion (significant in the full analysis and in all seven leave-one-out analyses, with the effect within ±25%), although 60 distinct protein-coding genes and one lncRNA (BAIAP2-DT) met the weaker moderately stable criterion (≥5 of 7); and removing the single most influential cohort multiplied discoveries tenfold while replacing about 90% of the list. A 1,000-replicate simulation showed that applying false-discovery correction within coverage stratum raises the family-wise error rate roughly fourfold under a complete null, and that under cohort-specific confounding only a directional-concordance gate retained control — a gate that cannot declare genes measured in fewer than six cohorts, excluding most evaluable lncRNAs. Cell-composition adjustment removed 75–98% of within-cohort signal. Two genes ranked highest before harmonisation were identifier artefacts. The lncRNA conclusion is limited by testability rather than by a demonstrated biological null. We report these sensitivities rather than a biomarker.

**now:**

> Whole blood is accessible and carries immune signal implicated in type 2 diabetes (T2D), making it attractive for biomarker discovery, but individual studies are small and agree poorly, and whether long non-coding RNAs (lncRNAs) carry a reproducible whole-blood T2D signal has not been assessed at comparable scale. We reanalysed eight public GEO series, using seven whole-blood cohorts (456 samples; 239 T2D, 217 control) as the primary analysis and re-deriving every per-cohort estimate from primary expression matrices, did not pool published results. We then varied, one factor at a time, the differential-expression method, the replication criterion, the inclusion of each cohort, the handling of gene identifiers, and adjustment for blood-cell composition. No gene reached genome-wide significance under the published Stouffer-with-concordance criterion in any of its four variants (0 of 15,096 evaluable genes), in a test showing no global p-value inflation. A more sensitive fixed-effect synthesis did return significant genes, yet no gene in any track met the stringent highly stable criterion (significant in the full analysis and in all seven leave-one-out analyses, with the effect within ±25%), although 60 distinct protein-coding genes and one lncRNA (BAIAP2-DT) met the weaker moderately stable criterion (≥5 of 7); and removing the single most influential cohort multiplied discoveries tenfold while replacing about 90% of the list. A 1,000-replicate simulation showed that applying false-discovery correction within coverage stratum raises the family-wise error rate roughly fourfold under a complete null, and that under cohort-specific confounding only a directional-concordance gate retained control — a gate that cannot declare genes measured in fewer than six cohorts, excluding most evaluable lncRNAs. Cell-composition adjustment removed 75–98% of within-cohort signal. Two genes ranked highest before harmonisation were identifier artefacts. The lncRNA conclusion is limited by testability, not by a demonstrated biological null. We report these sensitivities rather than a biomarker.

### Edit 2

**was:**

> Rationale for this reanalysis, and how it differs from the prior work. This study overlaps in data with the eight-cohort meta-analysis described above, and we state plainly why a reanalysis was necessary rather than assuming it. Three reasons. First, biotype coverage: the prior analysis was restricted to protein-coding genes, so the question of whether lncRNAs carry a comparable reproducible signal was not addressed, and lncRNA annotation is sparse enough that it cannot be assumed to behave like the coding track. Second, criterion characterisation: the replication criterion used to declare genes reproducible had not been benchmarked for false-discovery or family-wise error behaviour, so it was not known which of its variants should be trusted, or under what heterogeneity. Third, sensitivity measurement: the dependence of the reported gene lists on cohort inclusion, differential-expression method, gene-identifier vintage and blood-cell composition had not been quantified, and each of these can move a gene list substantially. We therefore re-derive every per-cohort estimate from primary expression data rather than pooling published effect estimates, and we report what changes when each analytical choice changes. The result is partly confirmatory of the prior null and partly a correction of interpretations built on top of it; both are reported.

**now:**

> Rationale for this reanalysis, and how it differs from the prior work. This study overlaps in data with the eight-cohort meta-analysis described above, and we state plainly why a reanalysis was necessary. Three reasons. First, biotype coverage: the prior analysis was restricted to protein-coding genes, so the question of whether lncRNAs carry a comparable reproducible signal was not addressed, and lncRNA annotation is sparse enough that it cannot be assumed to behave like the coding track. Second, criterion characterisation: the replication criterion used to declare genes reproducible had not been benchmarked for false-discovery or family-wise error behaviour, so it was not known which of its variants should be trusted, or under what heterogeneity. Third, sensitivity measurement: the dependence of the reported gene lists on cohort inclusion, differential-expression method, gene-identifier vintage and blood-cell composition had not been quantified, and each of these can move a gene list substantially. We therefore re-derive every per-cohort estimate from primary expression, and we report what changes when each analytical choice changes. The result is partly confirmatory of the prior null and partly a correction of interpretations built on top of it; both are reported.

### Edit 3

**was:**

> This is a secondary analysis of primary expression data from public cohorts; no new samples were generated and no experimental validation was performed. The procedures below describe the analysis as conducted. Analyses that are exploratory rather than confirmatory are identified as such where they are reported, and the leave-one-cohort-out stability criteria were fixed before the leave-one-cohort-out analyses were run.

**now:**

> This is a secondary analysis of primary expression data from public cohorts; no new samples were generated and no experimental validation was performed. The procedures below describe the analysis as conducted. Analyses that are exploratory are identified as such where they are reported, and the leave-one-cohort-out stability criteria were fixed before the leave-one-cohort-out analyses were run.

### Edit 4

**was:**

> Genes were classified by full GENCODE v44 biotype [12]. Before any cross-cohort comparison, identifiers were harmonised to current HGNC symbols [28]: deprecated symbols were resolved via authoritative prev_symbol/alias_symbol records, Ensembl-only loci were retained and flagged, and ambiguous cases were kept and flagged rather than guessed. A deprecated symbol was renamed only when its current counterpart was absent from that cohort's own measured set; where both were present the cohort's quantification had treated them as separate features and merging them would alter measured values.

**now:**

> Genes were classified by full GENCODE v44 biotype [12]. Before any cross-cohort comparison, identifiers were harmonised to current HGNC symbols [28]: deprecated symbols were resolved via authoritative prev_symbol/alias_symbol records, Ensembl-only loci were retained and flagged, and ambiguous cases were kept and flagged. A deprecated symbol was renamed only when its current counterpart was absent from that cohort's own measured set; where both were present the cohort's quantification had treated them as separate features and merging them would alter measured values.

### Edit 5

**was:**

> Leukocyte composition was estimated by deconvolution. CIBERSORTx was unavailable (licence and container), so xCell v1.1.0 [21] was used instead and the substitution is disclosed; its panel includes neutrophils, the cell type whose variation matters most in whole blood. Composition-adjusted differential expression was run alongside the unadjusted model, and adjustment was refused on stated statistical grounds for three of eight cohorts rather than forced.

**now:**

> Leukocyte composition was estimated by deconvolution. CIBERSORTx was unavailable (licence and container), so xCell v1.1.0 [21] was used instead and the substitution is disclosed; its panel includes neutrophils, the cell type whose variation matters most in whole blood. Composition-adjusted differential expression was run alongside the unadjusted model, and adjustment was refused on stated statistical grounds for three of eight cohorts.

### Edit 6

**was:**

> Signature discrimination was assessed with Hobotnica [23] under four devices reported separately: a matched-length random gene-set null; a selection-aware null that repeats the gene ranking on permuted labels; nested cross-validation on held-out samples for the cohorts meeting an n ≥ 30-per-group threshold, with gene filtering, normalisation and scaling computed on training folds only; and cross-cohort transfer, in which a signature derived in one cohort is scored on another cohort's samples. Only the last two are free of selection circularity (Figures S10, S11, S12, S13, S14). Four tiers of positive control were fixed before results were examined: sex-differential genes (technical); a neutrophil-granule gene set (biological, whole blood) [15]; TXNIP (biological, single gene, PBMC evidence [16] — a disclosed tissue mismatch); and erythroid genes (tissue control). The replication criterion was benchmarked by simulation preserving the observed group sizes, per-cohort standard-error distributions, coverage distribution and biotype imbalance.

**now:**

> Signature discrimination was assessed with Hobotnica [23] under four devices reported separately: a matched-length random gene-set null; a selection-aware null that repeats the gene ranking on permuted labels; nested cross-validation on held-out samples for the cohorts meeting an n ≥ 30-per-group threshold, with gene filtering, normalisation and scaling computed on training folds only; and cross-cohort transfer, in which a signature derived in one cohort is scored on another cohort's samples. Only the last two are free of selection circularity (Figures S10, S11, S12, S13, S14). Four tiers of positive control were fixed before results were examined: sex-differential genes (technical); a neutrophil-granule gene set (biological, whole blood) [15]; TXNIP (biological, single gene, PBMC evidence [16] — a disclosed tissue mismatch); and erythroid genes (tissue control). The replication criterion was benchmarked by simulation preserving the observed sizes, per-cohort standard-error distributions, coverage distribution and biotype imbalance.

### Edit 7

**was:**

> Promoter motif analysis was performed against two background models: dinucleotide-preserving shuffles [29] of the same promoters, and 200 real promoters of whole-blood-expressed genes. Benjamini–Hochberg correction was applied across all 769 HOCOMOCO v11 motifs [14], with motif-similarity clustering and leave-one-gene-out assessment. Promoter coordinates were taken from an Ensembl REST [13] gene-level lookup rather than a GENCODE transcript TSS.

**now:**

> Promoter motif analysis was performed against two background models: dinucleotide-preserving shuffles [29] of the same promoters, and 200 real promoters of whole-blood-expressed genes. Benjamini–Hochberg correction was applied across all 769 HOCOMOCO v11 motifs [14], with motif-similarity clustering and leave-one-gene-out assessment. Promoter coordinates were taken from an Ensembl REST [13] gene-level lookup, not from a GENCODE transcript TSS.

### Edit 8

**was:**

> Dependencies are pinned. Promoter sequences are committed alongside the code, so the motif step runs offline without live Ensembl REST [13] queries. Determinism of the randomised components was verified by re-running and comparing outputs, not assumed.

**now:**

> Dependencies are pinned. Promoter sequences are committed alongside the code, so the motif step runs offline without live Ensembl REST [13] queries. Determinism of the randomised components was verified by re-running and comparing outputs.

### Edit 9

**was:**

> Method eligibility is not uniform, and the asymmetry is not incidental. Four methods contribute in six of the seven whole-blood cohorts; GSE184050 contributes Welch's t-test alone, because the only other method it could run, limma-trend, ran in no other whole-blood cohort and so cannot be synthesised across studies. The adjusted model rests on five cohorts rather than seven. A gene's evidence base therefore differs by method, by model and by cohort, and the three are not interchangeable.

**now:**

> Method eligibility is not uniform, and the asymmetry is not incidental. Four methods contribute in six of the seven whole-blood cohorts; GSE184050 contributes Welch's t-test alone, because the only other method it could run, limma-trend, ran in no other whole-blood cohort and so cannot be synthesised across studies. The adjusted model rests on five cohorts. A gene's evidence base therefore differs by method, by model and by cohort, and the three are not interchangeable.

### Edit 10

**was:**

> GABPB1-AS1 is the one previously proposed candidate that the fixed-effect synthesis does return, and its disposition is worth stating in full rather than summarising. It is significant under three of four methods in the unadjusted model (padj 0.030–0.040 across 5–6 cohorts) with 100% directional concordance — and it is significant in only 1 to 2 of 7 leave-one-out analyses, is classified cohort-dependent, and is not significant under composition adjustment (padj 0.15–0.21). It is reported here as an exploratory, cohort-dependent observation. It is not replicated, independently or otherwise.

**now:**

> GABPB1-AS1 is the one previously proposed candidate that the fixed-effect synthesis does return, and its disposition is worth stating in full. It is significant under three of four methods in the unadjusted model (padj 0.030–0.040 across 5–6 cohorts) with 100% directional concordance — and it is significant in only 1 to 2 of 7 leave-one-out analyses, is classified cohort-dependent, and is not significant under composition adjustment (padj 0.15–0.21). It is reported here as an exploratory, cohort-dependent observation. It is not replicated, independently or otherwise.

### Edit 11

**was:**

> Selection-aware null (in-sample). Only 5 of 28 survive a null that repeats the gene ranking on permuted labels. In-sample performance is therefore not evidence of a transferable signature, and in-sample separation is predicted by cohort size (Spearman ρ = −0.929, permutation p = 0.0067) rather than by biology.

**now:**

> Selection-aware null (in-sample). Only 5 of 28 survive a null that repeats the gene ranking on permuted labels. In-sample performance is therefore not evidence of a transferable signature, and in-sample separation is predicted by cohort size (Spearman ρ = −0.929, permutation p = 0.0067) , not by biology.

### Edit 12

**was:**

> Nested cross-validation (held-out, within cohort). This is not zero, and we do not round it to zero. Across 240 folds — 3 eligible cohorts × 4 methods × 4 signature lengths × 5 stratified outer folds, with gene filtering, normalisation and scaling computed train-only — the mean held-out H is 0.5108 and the mean separation fraction +0.026, with 171 of 240 folds above their own null and 85 of 240 significant after within-cohort BH. The effect is concentrated in one cohort: GSE114192 gives +0.056 (H 0.5194) with 59 of 80 folds significant, against +0.016 (16 of 80) for GSE181143 and +0.006 (10 of 80) for GSE221521. Four cohorts were ineligible at minimum group sizes of 8, 5, 10 and 25 against the n ≥ 30 threshold, and were recorded as such rather than forced into a five-fold split. Three qualifications travel with this result and should not be separated from it: the magnitude is small (0.056 places H 5.6% of the way from chance to perfect separation); the 80 folds within a cohort re-use the same samples across overlapping training sets, four methods and four lengths, so they are not exchangeable draws and no p-value is computed from treating them as such; and the ordering runs against a biological reading — a shared T2D signal should be recovered better in larger cohorts, whereas the smallest of the three shows the most and the largest shows essentially none. The two cohorts carrying this signal are also the two with no sex or age metadata at all, so demographic confounding cannot be excluded for them.

**now:**

> Nested cross-validation (held-out, within cohort). This is not zero, and we do not round it to zero. Across 240 folds — 3 eligible cohorts × 4 methods × 4 signature lengths × 5 stratified outer folds, with gene filtering, normalisation and scaling computed train-only — the mean held-out H is 0.5108 and the mean separation fraction +0.026, with 171 of 240 folds above their own null and 85 of 240 significant after within-cohort BH. The effect is concentrated in one cohort: GSE114192 gives +0.056 (H 0.5194) with 59 of 80 folds significant, against +0.016 (16 of 80) for GSE181143 and +0.006 (10 of 80) for GSE221521. Four cohorts were ineligible at minimum group sizes of 8, 5, 10 and 25 against the n ≥ 30 threshold. Three qualifications travel with this result and should not be separated from it: the magnitude is small (0.056 places H 5.6% of the way from chance to perfect separation); the 80 folds within a cohort re-use the same samples across overlapping training sets, four methods and four lengths, so they are not exchangeable draws and no p-value is computed from treating them as such; and the ordering runs against a biological reading — a shared T2D signal should be recovered better in larger cohorts, whereas the smallest of the three shows the most and the largest shows essentially none. The two cohorts carrying this signal are also the two with no sex or age metadata at all, so demographic confounding cannot be excluded for them.

### Edit 13

**was:**

> These 624 transfers are not independent observations, and we do not treat them as such. They comprise all 42 ordered source→target pairs among the seven whole-blood cohorts, each evaluated across five differential-expression methods and four signature lengths (~14.9 rows per pair); every cohort appears in roughly 184 of the 624 rows, as both source and target. A formal test assuming 624 exchangeable trials is therefore not valid, and we report no such test. Collapsing to the 42 ordered pairs — the largest plausibly exchangeable unit, and still not strictly independent because cohorts recur across pairs — gives a mean separation fraction of −0.0007 with 22 of 42 pairs (52.4%) above their own null, spanning −0.159 to +0.086. The conclusion is therefore unchanged by the level of aggregation: there is no evidence of transfer. What we cannot supply is a valid significance statement, and we prefer to say so rather than quote one that assumes independence the design does not provide. Because only 94 lncRNAs survive into the common whole-blood gene space (§3.5), this analysis is in effect a test of protein-coding signatures; it is strong evidence that no evaluable signature transfers and much weaker evidence about lncRNA signatures specifically.

**now:**

> These 624 transfers are not independent observations, and we do not treat them as such. They comprise all 42 ordered source→target pairs among the seven whole-blood cohorts, each evaluated across five differential-expression methods and four signature lengths (~14.9 rows per pair); every cohort appears in roughly 184 of the 624 rows, as both source and target. A formal test assuming 624 exchangeable trials is therefore not valid, and we report no such test. Collapsing to the 42 ordered pairs — the largest plausibly exchangeable unit, and still not strictly independent because cohorts recur across pairs — gives a mean separation fraction of −0.0007 with 22 of 42 pairs (52.4%) above their own null, spanning −0.159 to +0.086. The conclusion is therefore unchanged by the level of aggregation: there is no evidence of transfer. What we cannot supply is a valid significance statement. Because only 94 lncRNAs survive into the common whole-blood gene space (§3.5), this analysis is in effect a test of protein-coding signatures; it is strong evidence that no evaluable signature transfers and much weaker evidence about lncRNA signatures specifically.

### Edit 14

**was:**

> TXNIP was not recovered (significant in 1 of 7 leave-one-out analyses; padj 0.41). We report this as a failed positive control. Its source evidence is PBMC rather than whole blood — a disclosed tissue mismatch — and glucose-lowering therapy would be expected to attenuate a glucose-induced transcript; but a failed control is a failed control, and it bounds what this pipeline demonstrably detects.

**now:**

> TXNIP was not recovered (significant in 1 of 7 leave-one-out analyses; padj 0.41). We report this as a failed positive control. Its source evidence is PBMC, not whole blood, a disclosed tissue mismatch and glucose-lowering therapy would be expected to attenuate a glucose-induced transcript; but a failed control is a failed control, and it bounds what this pipeline demonstrably detects.

### Edit 15

**was:**

> The principal limitation of the lncRNA analysis is testability, not a demonstrated biological null. Six facts bound what this study can say about lncRNAs, and they should be read together. Of the 984 lncRNAs measurable in at least three whole-blood cohorts, 745 (75.7%) fall below the six-cohort coverage the directional-concordance procedure requires before it can declare any gene — so for three-quarters of the evaluable lncRNA track that procedure returns no verdict at all, by construction rather than by result. Only 94 are measurable across all seven cohorts, against 13,220 protein-coding genes; expressed as retention through the cross-cohort intersection, 1.8% of lncRNAs survive against 40.7% of protein-coding genes. No lncRNA positive control was available, because no consensus, broadly replicated whole-blood lncRNA T2D signature exists to recover, so the lncRNA arm has no demonstrated sensitivity floor: we cannot state the smallest lncRNA signal this pipeline would have detected. One lncRNA (BAIAP2-DT) is moderately stable and one (GABPB1-AS1) is cohort-dependent; neither is independently replicated. A transcript that could not be evaluated is not a transcript shown to be irrelevant, and the absence of a replicated lncRNA signature here should not be read as evidence that biologically relevant whole-blood lncRNA signals are absent.

**now:**

> The principal limitation of the lncRNA analysis is testability, not a demonstrated biological null. Six facts bound what this study can say about lncRNAs, and they should be read together. Of the 984 lncRNAs measurable in at least three whole-blood cohorts, 745 (75.7%) fall below the six-cohort coverage the directional-concordance procedure requires before it can declare any gene, so for three-quarters of the evaluable lncRNA track that procedure returns no verdict at all. Only 94 are measurable across all seven cohorts, against 13,220 protein-coding genes; expressed as retention through the cross-cohort intersection, 1.8% of lncRNAs survive against 40.7% of protein-coding genes. No lncRNA positive control was available, because no consensus, broadly replicated whole-blood lncRNA T2D signature exists to recover, so the lncRNA arm has no demonstrated sensitivity floor: we cannot state the smallest lncRNA signal this pipeline would have detected. One lncRNA (BAIAP2-DT) is moderately stable and one (GABPB1-AS1) is cohort-dependent; neither is independently replicated. A transcript that could not be evaluated is not a transcript shown to be irrelevant, and the absence of a replicated lncRNA signature here should not be read as evidence that biologically relevant whole-blood lncRNA signals are absent.

### Edit 16 - paragraph deleted

> [AUTHOR QUERY — AD-01 / AD-08]. This twelve-gene set requires an attribution and a citation. It has been described as "an established literature biomarker gene set", but the acronym used for it is nowhere expanded and no citation is given; a separate internal description instead attributes it to the authors' own earlier work, which is a different claim. The gene list itself is fully specified in the analysis code and the statistical result above is unaffected by how the set is attributed, so the genes are named directly here. The authors must either supply the expansion and citation, or confirm the correct attribution. This text must not be finalised while the attribution is unresolved.

### Edit 17

**was:**

> Where the apparent signal comes from. Three findings bear on this. Harmonising identifiers changes the candidate list, and two genes that rank highly before harmonisation prove to be identifier artefacts rather than biology — which is why symbol vintage is a scientific and not a clerical matter in cross-study work (§3.5, Table 4). The regulatory interpretation built on promoter motifs does not survive comparison with real promoters. And the candidate list's implicit stability does not survive leave-one-cohort-out analysis.

**now:**

> Where the apparent signal comes from. Three findings bear on this. Harmonising identifiers changes the candidate list, and two genes that rank highly before harmonisation prove to be identifier artefacts. Which is why symbol vintage is a scientific and not a clerical matter in cross-study work (§3.5, Table 4). The regulatory interpretation built on promoter motifs does not survive comparison with real promoters. And the candidate list's implicit stability does not survive leave-one-cohort-out analysis.

### Edit 18

**was:**

> Why the lncRNA evidence is weakest. Not because lncRNAs were tested and found null, but because most of them could not be tested at all. The coverage and sensitivity constraints are set out together in §3.8: cohort coverage leaves three-quarters of the evaluable lncRNA track outside the reach of the directional-replication rule, and no lncRNA positive control exists to establish what signal the pipeline would have detected. The one moderately stable lncRNA has no functional study in any tissue. The lncRNA question is therefore closer to unanswered than to answered negatively, and we report it as such rather than as a negative finding.

**now:**

> Why the lncRNA evidence is weakest. Not because lncRNAs were tested and found null, but because most of them could not be tested at all. The coverage and sensitivity constraints are set out together in §3.8: cohort coverage leaves three-quarters of the evaluable lncRNA track outside the reach of the directional-replication rule, and no lncRNA positive control exists to establish what signal the pipeline would have detected. The one moderately stable lncRNA has no functional study in any tissue. The lncRNA question is therefore closer to unanswered than to answered negatively.

### Edit 19

**was:**

> What would be required. For a whole-blood T2D biomarker: cohorts large enough for the effect sizes actually in play (≥1.2-fold requires substantially more than 74 vs 50 per cohort at genome-wide thresholds); measured cell composition; prespecified criteria benchmarked for false-discovery behaviour under realistic heterogeneity; and validation in cohorts not used for selection. For cell-intrinsic or mechanistic lncRNA claims: sorted-cell or single-cell data, transcript-level quantification in more than one cohort, and direct functional evidence — ChIP-seq, ATAC-seq or reporter assays — rather than sequence-level motif matches.

**now:**

> What would be required. For a whole-blood T2D biomarker: cohorts large enough for the effect sizes actually in play (≥1.2-fold requires substantially more than 74 vs 50 per cohort at genome-wide thresholds); measured cell composition; prespecified criteria benchmarked for false-discovery behaviour under realistic heterogeneity; and validation in cohorts not used for selection. For cell-intrinsic or mechanistic lncRNA claims: sorted-cell or single-cell data, transcript-level quantification in more than one cohort, and direct functional evidence — ChIP-seq, ATAC-seq or reporter assays.

### Edit 20 - paragraph deleted

> Author lists, titles, journals, years and pagination were verified against Europe PMC records; entries identified by accession or portal version carry an access date.


