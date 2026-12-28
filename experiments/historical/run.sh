#!/bin/sh
set -eu
here=$(CDPATH='' cd "$(dirname "$0")" && pwd)
root=$(CDPATH='' cd "$here/../.." && pwd)
build="$root/build/historical"
mkdir -p "$build"
cp "$here"/make.cjs "$here"/diagnostic.cjs "$here"/assess.py "$here"/diag.py "$build/"
cp "$root"/src/layout/model.cjs "$root"/src/layout/solver.cpp "$build/"
cp "$root/data/snapshots/2006.json" "$build/historical.json"
cp "$root/data/evidence/go2006.csv" "$build/"
cp "$root/data/evidence/ppi2006.csv" "$build/training.csv"
cp "$root/data/evidence/ppi2026.csv" "$build/followup.csv"
cd "$build"
"${CXX:-c++}" -O3 -ffp-contract=off -std=c++17 solver.cpp -o solver

if [ "${1:-all}" = all ]; then
    node make.cjs
    workers=
    for i in 0 1 2 3; do
        ./solver <"jobs$i" >"positions$i" &
        workers="$workers $!"
    done
    failed=0
    for pid in $workers; do
        wait "$pid" || failed=1
    done
    [ "$failed" = 0 ] || exit 1
    python3 assess.py
elif [ "$1" != pilot ]; then
    echo 'Usage: sh run.sh [all|pilot]' >&2
    exit 2
fi
node diagnostic.cjs >diagjobs
./solver <diagjobs >diagpos
python3 diag.py
echo "Output directory: $build"
