"""Separate count-based checks of threshold AP, rank AUC and expected top-K hit counts."""
from collections import Counter, defaultdict
from csv import DictReader
from math import isclose
import json
import itertools
from pathlib import Path


def read(n):
    with open(n + ".csv") as f:
        return list(DictReader(f))


def pair(r):
    return r["a"], r["b"]


def check(data, hit, table):
    """Count wins, ties and recovered positives independently of scorer.py."""
    for m, row in table.items():
        positive = Counter(float(r[m]) for r in data if pair(r) in hit)
        background = Counter(float(r[m]) for r in data if pair(r) not in hit)
        h = sum(positive.values())
        b = sum(background.values())
        assert (h + b, h) == (int(row["N"]), int(row["hits"]))
        total = count = auc = ap = 0
        tops = {x: 0 for x in (20, 50, 100, 500)}
        for s in sorted(set(positive) | set(background), reverse=True):
            p = positive[s]
            n = background[s]
            # Each positive beats every lower background score and half of ties.
            auc += p * (b - total + count - n / 2)
            for k in tops:
                tops[k] += min(p, p * max(0, k - total) / (p + n))
            total += p + n
            count += p
            ap += p / h * count / total
        for stat, x in dict(
            AUC=auc / b / h, AP=ap, **{"top" + str(k): v for k, v in tops.items()}
        ).items():
            assert isclose(float(row[stat]), x, abs_tol=1e-10), (m, stat, x, row)
    assert len(table) == 11


def main():
    """Check all five edge masking folds and both historical cutoffs."""
    d = json.loads(Path("2026.json").read_text())
    all_pairs = set(itertools.combinations(sorted(p[0] for p in d["p"]), 2))
    edges = set(tuple(r[:2]) for r in d["e"])
    assert edges == {pair(r) for r in read("ppi2026")}
    test = defaultdict(set)
    for r in read("fold_assignment"):
        test[r["test_fold"]].add(pair(r))
    assert set.union(*test.values()) == edges and sum(map(len, test.values())) == len(
        edges
    )
    for j, hit in test.items():
        data = read("scoresf" + j)
        assert {pair(r) for r in data} == all_pairs - (edges - hit)
        check(
            data, hit, {r["model"]: r for r in read("fold_metrics") if r["fold"] == j}
        )
    past = set()
    for y in ["2006", "2021", "2026"]:
        train = {pair(r) for r in read("ppi" + y)}
        pre = {
            pair(r)
            for r in read("ppi2026")
            if int(r["year"]) <= int(y) or r["pmid"] in ["17085444", "17178718"]
        }
        pool = (
            all_pairs - train - pre - past if y != "2026" else all_pairs - train - past
        )
        assert pool == set(map(pair, read("ranks" + y)))
        hit = pool & edges
        assert hit == {pair(r) for r in read("ranks" + y) if r["first_year"]}
        past.update(train)
        if y != "2026":
            data = [r for r in read("scores" + y) if pair(r) in pool]
            check(
                data,
                hit,
                {
                    r["model"]: r
                    for r in read("summary")
                    if r["cutoff"] == y and r["filter"] == "All"
                },
            )
    print(
        "All 77 main model evaluations, test labels and pair sets pass independent checks."
    )


if __name__ == "__main__":
    main()
