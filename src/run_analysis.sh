#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p data/processed results/tables results/figures
PYTHON_BIN="${PYTHON_BIN:-python3}"
export MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-4}"
export VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-4}"
"$PYTHON_BIN" src/download.py
Rscript src/extract_counts.R
"$PYTHON_BIN" src/expression.py
"$PYTHON_BIN" src/network.py
"$PYTHON_BIN" src/genetrank.py
"$PYTHON_BIN" src/seed_control.py
"$PYTHON_BIN" src/figures.py
"$PYTHON_BIN" src/verify_results.py
