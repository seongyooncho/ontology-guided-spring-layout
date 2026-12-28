"""Select GO strength inside each historical snapshot, then refit on all its links.

From the project root run
    python3 -B experiments/go_weight/temporal.py --workers 4 --resume

The program writes CV metrics, the selected percentages, and full candidate
scores to build/go_weight. It never reads later reports or test rankings.
"""
import argparse
import itertools
import json
import random
import statistics
from concurrent.futures import ThreadPoolExecutor

from run import (
    BINARY,
    DATA,
    GO,
    SEEDS,
    SOLVER,
    WORK,
    compile_solver,
    path_for,
    prepare,
    simulate,
)
from score import COLUMNS, predict, rank, write_csv

YEARS = (2006, 2021)
FOLDS = range(5)
REFIT_SEEDS = 32
SPLIT_SEED = 1402026


def edge_set(graph):
    return {tuple(sorted(e[:2])) for e in graph["e"]}


def candidates(graph):
    names = sorted(p[0] for p in graph["p"])
    return set(itertools.combinations(names, 2)) - edge_set(graph)


def make_folds(graph, cutoff):
    """Only the snapshot's observed links can supply validation positives."""
    observed = edge_set(graph)
    order = list(range(len(graph["e"])))
    assert len(order) == len(observed)
    random.Random(SPLIT_SEED).shuffle(order)
    held_out = set()
    folds = []
    for j in FOLDS:
        mask = set(order[j::5])
        fit = graph | {"e": [e for i, e in enumerate(graph["e"]) if i not in mask]}
        labels = observed - edge_set(fit)
        assert len(labels) == len(mask) and not held_out.intersection(labels)
        held_out.update(labels)
        pool = candidates(fit)
        assert pool == candidates(graph) | labels
        folder = WORK / f"cv{cutoff}_f{j}"
        prepare(fit, folder, seeds=SEEDS)
        folds.append((folder, pool, labels))
    assert held_out == observed
    return folds


def layouts(folder, weight, count):
    # Match the original four-worker accumulation order, independent of how
    # many CPU workers are used for this run. PPI-only was the second job.
    order = sorted(range(count), key=lambda i: (i + int(weight == 0)) % 4)
    return [path_for(folder, weight, i).read_text().strip() for i in order]


def select(graph, cutoff, workers, resume):
    genes = [p[0] for p in graph["p"]]
    folds = make_folds(graph, cutoff)
    records = []
    objective = {}
    with ThreadPoolExecutor(max_workers=workers) as executor:
        for weight in GO:
            jobs = [
                (folder, weight, i, resume)
                for folder, _, _ in folds
                for i in range(SEEDS)
            ]
            list(executor.map(simulate, jobs))
            group = []
            for j, (folder, pool, labels) in enumerate(folds):
                stats = rank(genes, pool, labels, layouts(folder, weight, SEEDS))
                group.append(
                    dict(
                        cutoff=cutoff,
                        go_pct=weight,
                        fold=j,
                        links=len(graph["e"]) - len(labels),
                        candidates=len(pool),
                        hidden=len(labels),
                        **{k: stats[k] for k in COLUMNS},
                    )
                )
            records.extend(group)
            hits = statistics.mean(r["k100"] for r in group)
            ap = statistics.mean(r["ap"] for r in group)
            objective[weight] = (hits, ap, -weight)
            print(
                f"{cutoff}  GO {weight:g}%  mean hits@100 {hits:.2f}  AP {ap:.6f}",
                flush=True,
            )
    best = max(GO, key=objective.get)
    print(f"{cutoff} selected GO {best:g}%", flush=True)
    return best, records


def refit(graph, cutoff, weight, workers, resume):
    """Score every unobserved pair before any later evidence is consulted."""
    pool = candidates(graph)
    folder = WORK / str(cutoff)
    prepare(graph, folder, seeds=REFIT_SEEDS)
    with ThreadPoolExecutor(max_workers=workers) as executor:
        jobs = [(folder, weight, i, resume) for i in range(REFIT_SEEDS)]
        list(executor.map(simulate, jobs))
    genes = [p[0] for p in graph["p"]]
    values = predict(genes, pool, layouts(folder, weight, REFIT_SEEDS))
    write_csv(
        WORK / f"scores{cutoff}.csv",
        [dict(a=a, b=b, Mobile=val) for (a, b), val in sorted(values.items())],
    )
    print(f"{cutoff}  {len(values):,} scores at GO {weight:g}%", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument(
        "--resume",
        action="store_true",
        help="reuse layouts with matching solver, job inputs and coefficient",
    )
    args = parser.parse_args()
    WORK.mkdir(parents=True, exist_ok=True)
    if (
        not args.resume
        or not BINARY.exists()
        or BINARY.stat().st_mtime_ns < SOLVER.stat().st_mtime_ns
    ):
        compile_solver()
    selections = []
    metrics = []
    for cutoff in YEARS:
        graph = json.loads((DATA / f"snapshots/{cutoff}.json").read_text())
        best, rows = select(graph, cutoff, args.workers, args.resume)
        selections.append(dict(cutoff=cutoff, go_pct=best))
        metrics.extend(rows)
        refit(graph, cutoff, best, args.workers, args.resume)
    write_csv(WORK / "temporal_cv.csv", metrics)
    write_csv(WORK / "temporal_selection.csv", selections)


if __name__ == "__main__":
    main()
