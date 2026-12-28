#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./workers.sh

compile_solver solcross
for year in 0621 2106; do
    node mobile.cjs "$year"
    solve_batch solcross "$year"
done
