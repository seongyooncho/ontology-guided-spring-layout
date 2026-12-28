#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./workers.sh

python3 split.py

compile_solver foldsolver
for j in 0 1 2 3 4; do
    fold="f$j"
    echo "Training $fold"
    node mobile.cjs "$fold"
    solve_batch foldsolver "$fold" score_baselines "$fold"
done
