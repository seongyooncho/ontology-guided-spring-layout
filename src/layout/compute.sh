#!/bin/sh
set -eu
cd "$(dirname "$0")"
. ./workers.sh

year=$1
compile_solver "solver$year"
node mobile.cjs "$year"
solve_batch "solver$year" "$year" score_baselines "$year"
