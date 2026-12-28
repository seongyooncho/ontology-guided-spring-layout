"""Hold the 2021 test pairs fixed while changing network and annotation years."""

from collections import defaultdict
import csv
import math
from statistics import mean
import sys

from scorer import coordinates, load, write


def rows(name):
    with open(name + ".csv", newline="") as source:
        return list(csv.DictReader(source))


def cross(tag, candidates):
    """Average normalized distances from the four worker output files."""
    values = defaultdict(list)
    prefix = "temp" + tag
    for worker in range(4):
        meta = load(prefix + "meta" + str(worker))
        with open(prefix + "positions" + str(worker)) as positions:
            for (_, _, genes), line in zip(meta, positions, strict=True):
                xyz = coordinates(genes, line)
                diameter = max(
                    math.dist(xyz[a], xyz[b]) for a in genes for b in genes if a < b
                )
                for a, b in candidates:
                    values[a, b].append(-math.dist(xyz[a], xyz[b]) / diameter)
    assert all(len(v) == 32 for v in values.values())
    return {k: mean(v) for k, v in values.items()}


def main():
    """Compare all four year combinations and one exploratory spring rescaling."""
    panel = rows("ranks2021")
    pool = {(r["a"], r["b"]) for r in panel}
    positives = {(r["a"], r["b"]) for r in panel if r["first_year"]}
    data = []
    cache = {}
    if "--cached" in sys.argv:
        cache = {(r["a"], r["b"]): r for r in rows("sensitivity")}
        assert set(cache) == pool
    output = {}
    for tag, ppi, go in [
        ("2006", "2006", "2006"),
        ("0621", "2006", "2021"),
        ("2106", "2021", "2006"),
        ("2021", "2021", "2021"),
        ("scaled", "2021", "Scaled"),
    ]:
        if tag in ("2006", "2021"):
            scores = {
                (r["a"], r["b"]): float(r["Mobile"]) for r in rows("scores" + tag)
            }
        else:
            scores = (
                {pair: float(row[tag]) for pair, row in cache.items()}
                if cache
                else cross(tag, pool)
            )
            output[tag] = scores

        # This specialized rank sum assumes no ties in the layout ensemble.
        assert len({scores[k] for k in pool}) == len(pool)
        ranking = sorted(pool, key=scores.get, reverse=True)
        count = rank_sum = precision_sum = 0
        for i, pair in enumerate(ranking, 1):
            if pair in positives:
                count += 1
                precision_sum += count / i
                rank_sum += i
        auc = 1 - (rank_sum - count * (count + 1) / 2) / count / (len(pool) - count)
        data.append(
            [ppi, go, auc, precision_sum / count, len(set(ranking[:100]) & positives)]
        )
    write("cross", [["PPI", "GO", "AUC", "AP", "hits100"], *data])
    if not cache:
        write(
            "sensitivity",
            [
                ["a", "b", *output],
                *(
                    [*pair, *(s[pair] for s in output.values())]
                    for pair in sorted(pool)
                ),
            ],
        )


if __name__ == "__main__":
    main()
