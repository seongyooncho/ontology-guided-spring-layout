"""Fit shared inner layouts for tuning plus outer fixed controls."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import sys
import time
from split import ROOT, WORK, FOLDS, cases, initialize

sys.path.insert(0, str(ROOT / "experiments/go_weight"))
import run as solver

solver.WORK = WORK
solver.BINARY = WORK / "layout"
from run import GO, SEEDS, prepare, simulate, compile_solver


def launch(workers, resume):
    start = time.monotonic()
    initialize()
    compile_solver()
    for folder, graph in cases():
        prepare(graph, folder)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        inner = sorted(WORK.glob("inner_*_*"))
        assert len(inner) == 10
        groups = [(f"inner {w}%", [(d, w) for d in inner]) for w in GO]
        groups += [
            ("controls " + mode, [(WORK / f"{mode}{j}", w) for j in FOLDS])
            for mode, w in [("f", 0), ("f", 100), ("noipi", 100), ("ontology", 100)]
        ]
        for label, group in groups:
            list(
                pool.map(
                    simulate,
                    [(d, w, i, resume) for d, w in group for i in range(SEEDS)],
                )
            )
            print(f"{time.monotonic()-start:.1f}s {label}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    launch(args.workers, args.resume)
