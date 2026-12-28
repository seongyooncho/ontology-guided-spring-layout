"""Fit the seven non-layout scores from each publication-masked graph alone."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from itertools import combinations
import json
import math
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "build/by_paper"
MODELS = ROOT / "src/models"
sys.path.insert(0, str(ROOT / "src/evaluation"))
from scorer import logistic_scores, neighbors

COLUMNS = ("GAE", "GAE_GO", "NCN", "L3N", "CN", "JaccardGO", "LR")


def predict(folder):
    source = folder / "graph.json"
    original = source.read_bytes()
    graph = json.loads(original)
    adjacency = neighbors(graph)
    terms = {gene: set(ids) for gene, _, *ids in graph["p"]}
    pairs = list(combinations(sorted(adjacency), 2))
    train = {tuple(sorted(row[:2])) for row in graph["e"]}
    assert len(train) == len(graph["e"]) and train.issubset(pairs)

    # Use the exact neural and path model entry points from the edge benchmark.
    env = dict(os.environ, VECLIB_MAXIMUM_THREADS="1", OMP_NUM_THREADS="1")
    predictions = {}
    for model in ("gae", "ncn", "l3n"):
        output = folder / f"{model}.csv"
        command = [sys.executable, "-B", MODELS / f"{model}.py", source]
        if model == "l3n":
            with output.open("w") as dest:
                subprocess.run(command, stdout=dest, check=True, env=env)
        else:
            subprocess.run([*command, output], check=True, env=env)
        with output.open(newline="") as stream:
            columns, *rows = csv.reader(stream)
        assert columns[:2] == ["a", "b"] and len(rows) == len(pairs)
        for i, name in enumerate(columns[2:], 2):
            predictions[name] = {(r[0], r[1]): float(r[i]) for r in rows}

    # Same features, normalization and balanced LR sampling as scorer.scores.
    predictions["CN"] = {(a, b): len(adjacency[a] & adjacency[b]) for a, b in pairs}
    predictions["JaccardGO"] = {
        (a, b): len(terms[a] & terms[b]) / max(1, len(terms[a] | terms[b]))
        for a, b in pairs
    }
    predictions["LR"], eligible = logistic_scores(adjacency, pairs)
    assert eligible == sorted(set(pairs) - train)
    assert tuple(predictions) == COLUMNS
    for values in predictions.values():
        assert set(values) == set(pairs) and all(map(math.isfinite, values.values()))
    if source.read_bytes() != original:
        raise RuntimeError(f"Training graph changed during fit: {source}")
    temporary = folder / "baseline.tmp"
    with temporary.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("a", "b", *COLUMNS))
        for pair in eligible:
            writer.writerow((*pair, *(predictions[name][pair] for name in COLUMNS)))
    temporary.replace(folder / "baseline.csv")
    print(f"{folder.name}: {len(train)} links, {len(eligible)} candidates", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, choices=(1, 2), default=2)
    args = parser.parse_args()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(predict, [WORK / f"f{j}" for j in range(5)]))


if __name__ == "__main__":
    main()
