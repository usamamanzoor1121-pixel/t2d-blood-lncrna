#!/usr/bin/env bash
# Runs the per-cohort DE analysis twice: unadjusted, and composition-adjusted
# (~condition + PC1 + PC2) for the cohorts where composition_pca.py judged
# adjustment statistically defensible. The two passes share an identical gene
# universe by construction (the filter always uses the unadjusted design), so the
# review's before/after comparison (Phase 2.4) is a like-for-like file diff.
set -u
OUT=${1:-results/revised/differential_expression}
COV=results/revised/deconvolution/composition_pcs.csv
VALID=results/revised/deconvolution/composition_adjustment_validity.csv

ALL=(GSE221521 GSE280402 GSE154881 GSE153315 GSE185011 GSE184050 GSE181143 GSE114192)
# cohorts with adjustment_recommended == True, read from the validity table
ADJ=$(python3 - "$VALID" <<'PY'
import csv, sys
with open(sys.argv[1], newline="") as fh:
    print(" ".join(r["cohort"] for r in csv.DictReader(fh)
                    if r["adjustment_recommended"].strip().lower() in ("true","1")))
PY
)

mkdir -p "$OUT"
failed=()

echo "######## PASS 1: unadjusted ########"
for acc in "${ALL[@]}"; do
  echo ">>> $acc (unadjusted)"
  Rscript scripts/differential_expression/run_de_methods.R "$acc" "$OUT" || failed+=("$acc:unadj")
done

echo
echo "######## PASS 2: composition-adjusted (~condition + PC1 + PC2) ########"
echo "cohorts judged defensible: $ADJ"
for acc in $ADJ; do
  echo ">>> $acc (adjusted)"
  Rscript scripts/differential_expression/run_de_methods.R "$acc" "$OUT" "$COV" "PC1,PC2" || failed+=("$acc:adj")
done

echo
if [ ${#failed[@]} -eq 0 ]; then echo "All runs completed."; exit 0
else echo "FAILED: ${failed[*]}"; exit 1; fi
