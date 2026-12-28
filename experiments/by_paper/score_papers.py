"""Select the GO weight within each outer training collection and export all scores."""
import argparse
import csv
import gzip
import io
import itertools
import json
import math
from concurrent.futures import ThreadPoolExecutor
from statistics import mean

from split import FOLDS, WORK, genes, observed, construct, pool_for, read, write
from fit import GO, SEEDS, simulate
from temporal import layouts
from score import metrics, predict

METHODS = (
    "GAE",
    "GAE_GO",
    "NCN",
    "L3N",
    "Mobile",
    "PPI",
    "Ontology",
    "NoIPI",
    "CN",
    "JaccardGO",
    "LR",
    "FullGO",
)


def tune():
    rows = []
    for a, b in itertools.combinations(FOLDS, 2):
        folder = WORK / f"inner_{a}_{b}"
        train = construct([a, b])
        assert train == json.loads((folder / "graph.json").read_text())
        pool = pool_for(train)
        for w in GO:
            values = predict(genes, pool, layouts(folder, w, SEEDS))
            for j, k in ((a, b), (b, a)):
                # Only validation papers define the labels. Unseen outer edges
                # have no special status in the inner candidate set.
                valid = observed[k] & pool
                assert valid and len(valid) < len(pool)
                m = metrics(values, pool, valid)[0]
                rows.append(
                    dict(outer=j, validation=k, go_pct=w, k100=m["k100"], ap=m["ap"])
                )
    write(WORK / "inner.csv", rows)
    selections = []
    for j in FOLDS:

        def objective(w):
            group = [r for r in rows if r["outer"] == j and r["go_pct"] == w]
            assert len(group) == 4
            return mean(r["k100"] for r in group), mean(r["ap"] for r in group), -w

        w = max(GO, key=objective)
        hits, ap, _ = objective(w)
        selections.append(
            dict(fold=j, go_pct=w, validation_hits100=hits, validation_ap=ap)
        )
        print("Selected", selections[-1], flush=True)
    write(WORK / "selection.csv", selections)
    return [r["go_pct"] for r in selections]


def export(choices):
    # Freeze the predictions before reading any evaluation outcome labels.
    with gzip.GzipFile(
        filename=WORK / "scores.csv.gz", mode="wb", mtime=0
    ) as out, io.TextIOWrapper(out, newline="") as dest:
        writer = csv.writer(dest, lineterminator="\n")
        writer.writerow(("fold", "a", "b", *METHODS))
        for j, w in enumerate(choices):
            folder = WORK / f"f{j}"
            graph = construct([j])
            assert json.loads((folder / "graph.json").read_text()) == graph
            pool = pool_for(graph)

            def layout_scores(prefix, weight):
                return predict(
                    genes, pool, layouts(WORK / f"{prefix}{j}", weight, SEEDS)
                )

            scores = {
                "Mobile": layout_scores("f", w),
                "PPI": layout_scores("f", 0),
                "FullGO": layout_scores("f", 100),
                "NoIPI": layout_scores("noipi", 100),
                "Ontology": layout_scores("ontology", 100),
            }
            baseline = read(folder / "baseline.csv")
            assert len(baseline) == len(pool)
            for key in baseline[0]:
                if key not in ("a", "b"):
                    scores[key] = {(r["a"], r["b"]): float(r[key]) for r in baseline}
            assert set(scores) == set(METHODS)
            assert all(
                set(v) == pool and all(map(math.isfinite, v.values()))
                for v in scores.values()
            )
            for pair in sorted(pool):
                writer.writerow((j, *pair, *(scores[k][pair] for k in METHODS)))
            print(f"Fold {j}: {len(pool)} scores per method", flush=True)


def main(workers):
    choices = tune()
    # 0 and 100 already have identical fits in the PPI and FullGO controls.
    jobs = [
        (WORK / f"f{j}", weight, i, True)
        for j, weight in enumerate(choices)
        for i in range(SEEDS)
    ]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(simulate, jobs))
    export(choices)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    main(parser.parse_args().workers)
