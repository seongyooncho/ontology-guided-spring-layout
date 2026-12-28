"""Hold test pairs fixed and vary the amount of observed PPI and GO attraction."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = ROOT / "data"
WORK = ROOT / "build/go_weight"
SOLVER = ROOT / "src/layout/solver.cpp"
# Same eight seeds, 600 steps and five edge folds as the main benchmark.
SEEDS = 8
GO = [0, 1, 2.5, 5, 10, 25, 50, 100]
PPI = [100, 10, 25, 50]
BINARY = WORK / "layout"


def load_graph():
    base = json.loads((DATA / "snapshots/2026.json").read_text())
    with (DATA / "splits/fold_assignment.csv").open(newline="") as src:
        fold = {(r["a"], r["b"]): int(r["test_fold"]) for r in csv.DictReader(src)}
    assert set(fold) == {tuple(e[:2]) for e in base["e"]} and len(fold) == 1051
    return base, fold


def subset(graph, folds, fold, pct):
    # Keep a prefix of the same permutation at every training fraction.
    train = [e for e in graph["e"] if folds[tuple(e[:2])] != fold]
    order = list(range(len(train)))
    random.Random(830610 + fold).shuffle(order)
    ids = set(order[: round(len(train) * pct / 100)])
    return graph | {"e": [e for i, e in enumerate(train) if i in ids]}


def prepare(graph, folder, seeds=SEEDS):
    folder.mkdir(parents=True, exist_ok=True)
    src = folder / "graph.json"
    src.write_text(json.dumps(graph))
    subprocess.run(["node", HERE / "jobs.cjs", src, folder, str(seeds)], check=True)


def compile_solver():
    WORK.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            os.getenv("CXX", "c++"),
            "-O3",
            "-ffp-contract=off",
            "-std=c++17",
            SOLVER,
            "-o",
            BINARY,
        ],
        check=True,
    )


def path_for(folder, weight, seed):
    return folder / f"w{weight:g}_{seed}.txt"


def simulate(job):
    directory, weight, seed, resume = job
    source = directory / (("go" if weight else "ppi") + str(seed) + ".job")
    dest = path_for(directory, weight, seed)
    # Resume only when inputs, coefficient and solver source still agree.
    inputs = source.read_bytes()
    key = hashlib.sha256(
        SOLVER.read_bytes() + str(weight / 100).encode() + inputs
    ).hexdigest()
    stamp = dest.with_suffix(".digest")
    if resume and dest.exists() and stamp.exists() and stamp.read_text() == key:
        return
    result = subprocess.run(
        [BINARY, str(weight / 100)], input=inputs, stdout=subprocess.PIPE, check=True
    )
    assert len(result.stdout.split()) == 420
    dest.write_bytes(result.stdout)
    stamp.write_text(key)


def execute(workers, resume):
    compile_solver()
    graph, folds = load_graph()
    start = time.monotonic()
    folders = {}
    for pct in PPI:
        for j in range(5):
            directory = WORK / f"p{pct}_f{j}"
            folders[pct, j] = directory
            prepare(subset(graph, folds, j, pct), directory)
    sequence = [(100, x) for x in [0, 100, 10, 5, 1, 2.5, 25, 50]]
    sequence += [
        (p, x) for x in [0, 100, 10, 5, 1, 2.5, 25, 50] for p in PPI if p != 100
    ]
    assert set(sequence) == {(p, x) for p in PPI for x in GO}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for p, w in sequence:
            jobs = [
                (folders[p, j], w, i, resume) for j in range(5) for i in range(SEEDS)
            ]
            list(pool.map(simulate, jobs))
            print(f"{time.monotonic()-start:.1f}s  PPI {p}%  GO {w}%", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    execute(args.workers, args.resume)
