"""Generate only the training layouts for the inner four-fold comparisons."""
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import argparse
import time

from run import GO, SEEDS, WORK, compile_solver, load_graph, prepare, simulate


def inputs():
    graph, folds = load_graph()
    for a, b in combinations(range(5), 2):
        train = [e for e in graph["e"] if folds[tuple(e[:2])] not in (a, b)]
        assert len(train) in (630, 631)
        yield (a, b), graph | {"e": train}, WORK / f"inner_{a}_{b}"


def fit(workers, resume):
    compile_solver()
    start = time.monotonic()
    cases = list(inputs())
    for _, panel, folder in cases:
        prepare(panel, folder)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for w in GO:
            jobs = [
                (folder, w, seed, resume)
                for _, _, folder in cases
                for seed in range(SEEDS)
            ]
            list(pool.map(simulate, jobs))
            print(
                f"{time.monotonic()-start:.1f}s  GO {w}% across {len(cases)} training graphs",
                flush=True,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    fit(args.workers, args.resume)
