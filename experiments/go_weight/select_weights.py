"""Choose the spring coefficient on four inner folds of each 2026 training graph."""
import itertools
import json
from statistics import mean

from inner import inputs
from run import GO, SEEDS, WORK, load_graph
from score import metrics, predict, write_csv
from temporal import layouts


def select():
    base, assignments = load_graph()
    genes = [p[0] for p in base["p"]]
    all_pairs = set(itertools.combinations(sorted(genes), 2))
    rows = []
    for (a, b), graph, folder in inputs():
        assert json.loads((folder / "graph.json").read_text()) == graph
        pool = all_pairs - {tuple(e[:2]) for e in graph["e"]}
        assert len(pool) in (9099, 9100)
        for w in GO:
            scores = predict(genes, pool, layouts(folder, w, SEEDS))
            # Sharing the fit is safe. The two validation tasks differ only in labels.
            for outer, j in [(a, b), (b, a)]:
                validation = {pair for pair, i in assignments.items() if i == j}
                assert validation <= pool and outer != j
                result = metrics(scores, pool, validation)[0]
                rows.append(
                    dict(
                        outer=outer,
                        validation=j,
                        go_pct=w,
                        **{k: result[k] for k in ["k100", "ap", "auc"]}
                    )
                )
    assert len(rows) == 160
    write_csv(WORK / "inner_folds.csv", rows)
    choices = []
    for j in range(5):

        def objective(w):
            group = [r for r in rows if r["outer"] == j and r["go_pct"] == w]
            assert {r["validation"] for r in group} == set(range(5)) - {j}
            return mean(r["k100"] for r in group), mean(r["ap"] for r in group), -w

        w = max(GO, key=objective)
        hits, ap, _ = objective(w)
        choices.append(
            dict(fold=j, go_pct=w, validation_hits100=hits, validation_ap=ap)
        )
        print(choices[-1], flush=True)
    write_csv(WORK / "selection.csv", choices)


if __name__ == "__main__":
    select()
