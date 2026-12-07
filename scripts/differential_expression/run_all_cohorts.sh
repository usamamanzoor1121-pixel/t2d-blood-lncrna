#!/usr/bin/env bash
# Run the four-method per-cohort DE analysis across all 8 cohorts.
#
# Usage (from the project root, inside WSL):
#   bash scripts/differential_expression/run_all_cohorts.sh [outdir]
#
# Each cohort is independent, so a failure in one does NOT abort the rest — but
# every failure is recorded and the script exits non-zero so a partial run can
# never be mistaken for a complete one.
set -u

OUTDIR="${1:-results/revised/differential_expression}"
COHORTS=(GSE221521 GSE280402 GSE154881 GSE153315 GSE185011 GSE184050 GSE181143 GSE114192)

mkdir -p "$OUTDIR"
failed=()

for acc in "${COHORTS[@]}"; do
  echo "=============================================================="
  echo ">>> $acc  ($(date -u +%H:%M:%SZ))"
  echo "=============================================================="
  if Rscript scripts/differential_expression/run_de_methods.R "$acc" "$OUTDIR"; then
    echo ">>> $acc OK"
  else
    echo ">>> $acc FAILED (exit $?)"
    failed+=("$acc")
  fi
done

echo
echo "=============================================================="
if [ ${#failed[@]} -eq 0 ]; then
  echo "All ${#COHORTS[@]} cohorts completed."
  exit 0
else
  echo "FAILED cohorts (${#failed[@]}): ${failed[*]}"
  exit 1
fi
