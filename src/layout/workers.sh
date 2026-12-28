# Shared by compute.sh, folds.sh, cross.sh and ablate.sh. Run from the staged directory.
compile_solver() {
    output=$1
    shift
    "${CXX:-c++}" -O3 -ffp-contract=off -std=c++17 "$@" solver.cpp -o "$output"
}

# Wait for each child explicitly. POSIX 'wait' without a PID loses failure statuses.
solve_batch() (
    binary=$1
    prefix=temp$2
    shift 2
    workers=
    for i in 0 1 2 3; do
        "./$binary" <"${prefix}jobs$i" >"${prefix}positions$i" &
        workers="$workers $!"
    done
    failed=0
    if [ "$#" -gt 0 ]; then
        "$@" || failed=1
    fi
    for pid in $workers; do
        if ! wait "$pid"; then
            echo "Layout worker $pid failed for $prefix" >&2
            failed=1
        fi
    done
    exit "$failed"
)

score_baselines() {
    python3 l3n.py "$1.json" >"l3n$1.csv" &&
    python3 gae.py "$1.json" "gae$1.csv" &&
    python3 ncn.py "$1.json" "ncn$1.csv"
}
