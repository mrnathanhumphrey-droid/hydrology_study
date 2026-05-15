#!/usr/bin/env bash
# Fire per-station hydrology probe pipeline.
# Per PRE_REGISTRATION_HYDROLOGY_PER_STATION.md (LOCKED 2026-05-11).
#
# Sequence:
#   Phase A — LOO: 1 baseline + 3 structural specs (4 fits, ~8 hr)
#   Phase B — LORO: 3 specs x 10 folds (30 fits, ~60 hr)
#
# Total: ~68 hr Stan wall. Each fit is idempotent via DONE marker.
# Resume by re-running the script — completed fits are skipped.
set -e

cd "$(dirname "$0")"
mkdir -p results/per_station
LOG="results/per_station/orchestrate.log"

echo "=== per-station orchestrate START $(date) ===" | tee -a "$LOG"

# Phase A: LOO (4 fits)
echo ">>> Phase A: LOO fits" | tee -a "$LOG"
for spec in baseline low_prec_freq aridity shuffled; do
    echo ">>> LOO $spec $(date)" | tee -a "$LOG"
    python src/06_per_station_fit.py --spec "$spec" --mode loo 2>&1 | tee -a "$LOG"
done

# Phase B: LORO (30 fits; baseline LORO uses fixed prior, no refit)
echo ">>> Phase B: LORO fits" | tee -a "$LOG"
for spec in low_prec_freq aridity shuffled; do
    for fold in 1 2 3 4 5 6 7 8 9 10; do
        echo ">>> LORO $spec fold=$fold $(date)" | tee -a "$LOG"
        python src/06_per_station_fit.py --spec "$spec" --mode loro --fold "$fold" 2>&1 | tee -a "$LOG"
    done
done

echo "=== per-station orchestrate END $(date) ===" | tee -a "$LOG"

# Final eval
echo ">>> firing eval" | tee -a "$LOG"
python src/07_per_station_eval.py 2>&1 | tee -a "$LOG"

echo "=== ALL DONE $(date) ===" | tee -a "$LOG"
