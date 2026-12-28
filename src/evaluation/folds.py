"""Evaluate repeated edge masking in one 2026 snapshot. No temporal rules apply here."""
import collections as co
import itertools as it
import json
from pathlib import Path
import statistics as st
import sys

from scorer import cached_scores, csvread, load, metrics, scores, write


def main():
    """Verify the partition, collect per-fold ranks and compute macro averages."""
    held_out = co.defaultdict(set)
    for a, b, j in csvread("fold_assignment")[1:]:
        held_out[int(j)].add((a, b))
    snapshot = load("2026")
    all_edges = {tuple(e[:2]) for e in snapshot["e"]}
    all_pairs = set(it.combinations(sorted(p[0] for p in snapshot["p"]), 2))
    assert (
        all_edges == set.union(*held_out.values())
        and sum(map(len, held_out.values())) == 1051
    )
    tables = []
    ranks = []
    by_fold = co.defaultdict(list)
    for j in range(5):
        y = "f" + str(j)
        if "--cached" in sys.argv:
            predictions, pool = cached_scores(y)
        else:
            training = load(y)
            assert {tuple(e[:2]) for e in training["e"]} == all_edges - held_out[j]
            _, predictions, pool = scores(y, training, 8)
        assert pool == all_pairs - (all_edges - held_out[j])
        ranked = {}
        for m, s in predictions.items():
            r, rank = metrics(s, pool, held_out[j])
            del r["curve"]
            ranked[m] = rank
            by_fold[m].append(r)
            tables.append([j, m, *r.values()])
        for a, b in sorted(held_out[j]):
            ranks.append([j, a, b, *[x[a, b] for x in ranked.values()]])
        print("Completed fold", j, flush=True)
    write(
        "fold_metrics",
        [
            [
                "fold",
                "model",
                "N",
                "hits",
                "AUC",
                "AP",
                "top20",
                "top50",
                "top100",
                "top500",
            ]
        ]
        + tables,
    )
    write("fold_ranks", [["fold", "a", "b", *ranked.keys()]] + ranks)
    # Aggregate the fold summaries with equal weights and sample standard deviations.
    summary = {}
    for m, items in by_fold.items():
        summary[m] = {k: st.mean(x[k] for x in items) for k in items[0]}
        summary[m]["std"] = {k: st.stdev(x[k] for x in items) for k in items[0]}
        print(
            m,
            *[round(summary[m][k], 4) for k in ["auc", "ap", "k100"]],
            round(summary[m]["std"]["k100"], 2),
        )
    Path("folds.json").write_text(json.dumps({"stats": summary, "byfold": by_fold}))


if __name__ == "__main__":
    main()
