"""Train a nested paper-level ranker for each seed, reusing identical layouts."""
import argparse, csv, gzip, itertools, json, math
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from statistics import mean
from graphs import split, assign, SEEDS, WORK, fit
from queries import degrees, links, aggregate, tasks
from score_papers import METHODS, layouts, predict
from baselines import predict as baseline


def select(seed, folder):
    rows = []
    grouped = defaultdict(dict)
    for a, b in itertools.combinations(split.FOLDS, 2):
        graph = split.construct([a, b])
        source = folder / f"inner_{a}_{b}"
        assert graph == json.loads((source / "graph.json").read_text())
        pool = split.pool_for(graph)
        inner = {}
        for outer, val in [(a, b), (b, a)]:
            targets, background = links(split.papers[outer])
            inner[outer] = tasks(graph, val, targets, background)
            assert background <= pool and all(
                tuple(sorted(k)) in pool for k in inner[outer]
            )
        for w in fit.GO:
            values = predict(split.genes, pool, layouts(source, w, fit.SEEDS))
            for outer, val in [(a, b), (b, a)]:
                scores = aggregate(values, inner[outer])
                assert not scores.keys() & grouped[outer, w].keys()
                grouped[outer, w].update(scores)
                rows.extend(
                    dict(
                        seed=seed,
                        outer=outer,
                        validation=val,
                        go_pct=w,
                        pmid=p,
                        matched=scores[p],
                    )
                    for p in sorted(scores, key=int)
                )
    selections = []
    for j in split.FOLDS:
        assert all(grouped[j, w].keys() == grouped[j, 0].keys() for w in fit.GO)
        w = max(fit.GO, key=lambda w: (mean(grouped[j, w].values()), -w))
        selections.append(
            dict(
                seed=seed,
                fold=j,
                go_pct=w,
                validation_papers=len(grouped[j, w]),
                matched=mean(grouped[j, w].values()),
            )
        )
    return rows, selections


def outer(seed, folder, choices, workers):
    # Tuning is complete before building the evaluation target list.
    with ThreadPoolExecutor(max_workers=workers) as executor:
        list(
            executor.map(
                fit.simulate,
                [
                    (folder / f"f{j}", r["go_pct"], i, True)
                    for j, r in enumerate(choices)
                    for i in range(fit.SEEDS)
                ],
            )
        )
    for j, r in enumerate(choices):
        g = split.construct([j])
        d = degrees(g)
        source = folder / f"f{j}"
        assert g == json.loads((source / "graph.json").read_text())
        pool = split.pool_for(g)

        def spring(prefix, w):
            return predict(
                split.genes, pool, layouts(folder / f"{prefix}{j}", w, fit.SEEDS)
            )

        scores = {
            "Mobile": spring("f", r["go_pct"]),
            "PPI": spring("f", 0),
            "FullGO": spring("f", 100),
            "Ontology": spring("ontology", 100),
            "NoIPI": spring("noipi", 100),
            "Degree": {(a, b): d[a] * d[b] for a, b in pool},
        }
        raw = split.read(source / "baseline.csv")
        for m in raw[0]:
            if m not in ("a", "b"):
                scores[m] = {(p["a"], p["b"]): float(p[m]) for p in raw}
        assert set(scores) == set(METHODS) | {"Degree"}
        assert all(
            s.keys() == pool and all(map(math.isfinite, s.values()))
            for s in scores.values()
        )
        targets, background = links()
        selected = background | {
            k for k, pmid in targets.items() if pmid in split.papers[j]
        }
        assert selected <= pool
        for k in sorted(selected):
            yield (seed, j, *k, *(scores[m][k] for m in METHODS), scores["Degree"][k])


def train(seed, workers, already_fitted=False):
    folder = assign(seed)
    WORK.mkdir(exist_ok=True, parents=True)
    if not already_fitted:
        fit.launch(workers, True)
        with ThreadPoolExecutor(max_workers=2) as executor:
            list(executor.map(baseline, [folder / f"f{i}" for i in split.FOLDS]))
    rows, choices = select(seed, folder)
    print("Training only", seed, choices, flush=True)
    split.write(WORK / f"inner{seed}.csv", rows)
    split.write(WORK / f"selection{seed}.csv", choices)
    with (WORK / f"part{seed}.csv").open("w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(
            outer(seed, folder, choices, workers)
        )


def combine():
    for stem in ["inner", "selection"]:
        rows = [r for seed in SEEDS for r in split.read(WORK / f"{stem}{seed}.csv")]
        split.write(WORK / f"{stem}.csv", rows)
    with gzip.GzipFile(filename=WORK / "scores.csv.gz", mode="wb", mtime=0) as out:
        out.write(
            (",".join(["seed", "fold", "a", "b", *METHODS, "Degree"]) + "\n").encode()
        )
        for seed in SEEDS:
            out.write((WORK / f"part{seed}.csv").read_bytes())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, choices=SEEDS)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument(
        "--already-fitted",
        action="store_true",
        help="Reuse completed graphs and model runs for the exact same training inputs.",
    )
    parser.add_argument("--combine-only", action="store_true")
    args = parser.parse_args()
    if not args.combine_only:
        for seed in [args.seed] if args.seed else SEEDS:
            train(seed, args.workers, args.already_fitted)
    if not args.seed:
        combine()
