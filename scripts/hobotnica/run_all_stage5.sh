#!/usr/bin/env bash
# =============================================================================
# run_all_stage5.sh — run the whole Stage 5 analysis set in order
# =============================================================================
# Usage (from the project root, inside WSL):
#   bash scripts/hobotnica/run_all_stage5.sh [CORES]
#   bash scripts/hobotnica/run_all_stage5.sh 3 --skip-main   # main run already done/running
#
# Order matters: run_hobotnica.R produces the in-sample H-scores and the
# per-cohort nulls that every later table is interpreted against. Each step is
# independent after that, and a failure in one does not abort the rest - but
# every failure is recorded and the script exits non-zero, so a partial run can
# never be mistaken for a complete one.
#
# Each step writes its own log under logs_stage5_*.txt (gitignored).
set -u
CORES="${1:-3}"
SKIP_MAIN="${2:-}"
failed=()

run_step () {
  local name="$1"; shift
  echo "=============================================================="
  echo ">>> $name  ($(date -u +%H:%M:%SZ))"
  echo "=============================================================="
  if "$@" > "logs_stage5_${name}.txt" 2>&1; then
    echo ">>> $name OK"
    tail -25 "logs_stage5_${name}.txt"
  else
    echo ">>> $name FAILED (exit $?) - see logs_stage5_${name}.txt"
    tail -30 "logs_stage5_${name}.txt"
    failed+=("$name")
  fi
  echo
}

# If the main run is still in flight, wait for its final output rather than
# starting a second copy of it.
if [ "$SKIP_MAIN" = "--skip-main" ]; then
  echo "waiting for the in-flight main run to produce hscores.csv ..."
  while pgrep -f "run_hobotnica.R" > /dev/null 2>&1; do sleep 20; done
  if [ ! -f results/revised/hobotnica/hscores.csv ]; then
    echo "main run finished WITHOUT producing hscores.csv - aborting the chain"
    exit 1
  fi
  echo "main run complete."
else
  run_step main Rscript scripts/hobotnica/run_hobotnica.R \
    --draws 100000 --draws-fullset 10000 --perms 10000 --cores "$CORES" --resume
fi

# Must precede the table/figure steps: they read the no-structure baseline to
# turn each cohort's raw null mean into an interpretable excess.
run_step null_baseline Rscript scripts/hobotnica/null_baseline.R \
  --draws 20000 --cores "$CORES"

run_step transfer Rscript scripts/hobotnica/cross_cohort_transfer.R \
  --draws 100000 --cores "$CORES"

run_step nested_cv Rscript scripts/hobotnica/nested_cv.R \
  --folds 5 --draws 10000 --cores "$CORES" --validate-full-fit

run_step selection_aware Rscript scripts/hobotnica/selection_aware_null.R \
  --iters 1000 --cores "$CORES"

run_step covariate_controls Rscript scripts/hobotnica/covariate_controls.R \
  --draws 10000 --cores "$CORES"

# Sensitivity: does the central transfer result depend on the distance metric?
run_step transfer_spearman Rscript scripts/hobotnica/cross_cohort_transfer.R \
  --draws 10000 --cores "$CORES" --metric spearman

run_step tables python3 scripts/hobotnica/summarise_stage5.py
run_step figures python3 scripts/hobotnica/make_figures.py

echo "=============================================================="
if [ ${#failed[@]} -eq 0 ]; then
  echo "ALL STAGE 5 STEPS COMPLETED"
  exit 0
else
  echo "STAGE 5 STEPS FAILED: ${failed[*]}"
  exit 1
fi
