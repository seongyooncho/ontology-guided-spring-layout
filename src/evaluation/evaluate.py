"""Evaluate any external pair scorer on the identical panel and target definitions."""
import csv
import json
import math
import sys

from scorer import metrics


def read(f):
    with open(f, encoding="utf-8-sig", newline="") as fp:
        yield from csv.DictReader(fp)


def pair(r):
    """Canonicalize the order of two protein labels as an undirected pair."""
    return tuple(sorted((r["a"].strip(), r["b"].strip())))


def main():
    """Require one finite score per eligible pair. Ignore other pairs."""
    if len(sys.argv) not in [3, 4] or sys.argv[1] not in [
        "2006",
        "2021",
        "f0",
        "f1",
        "f2",
        "f3",
        "f4",
    ]:
        raise SystemExit(
            "Usage: python3 evaluate.py 2021 predictions.csv [score_column]  (also 2006 or f0 through f4)"
        )
    split = sys.argv[1]
    column = sys.argv[3] if len(sys.argv) > 3 else "score"
    if split.startswith("f"):
        pool = {pair(r) for r in read("scores" + split + ".csv")}
        positives = {
            pair(r) for r in read("fold_assignment.csv") if r["test_fold"] == split[1]
        }
    else:
        rows = list(read("ranks" + split + ".csv"))
        pool = set(map(pair, rows))
        positives = {pair(r) for r in rows if r["first_year"]}
    predictions = {}
    for r in read(sys.argv[2]):
        k = pair(r)
        if k not in pool:
            continue
        if k in predictions:
            raise ValueError("Duplicate predictions for " + str(k))
        predictions[k] = float(r[column])
        if not math.isfinite(predictions[k]):
            raise ValueError("Non-finite score for " + str(k))
    if pool - set(predictions):
        raise ValueError(
            f"{len(pool-set(predictions))} missing predictions, including {min(pool-set(predictions))}"
        )
    d, _ = metrics(predictions, pool, positives)
    del d["curve"]
    print(json.dumps(d, indent=2))


if __name__ == "__main__":
    main()
