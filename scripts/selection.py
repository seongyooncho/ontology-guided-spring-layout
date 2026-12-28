"""Apply one training-selected model to the same pair sets as the baseline run."""
import csv
import gzip
import json
import math
import statistics
from collections import defaultdict

TAGS = ["f" + str(i) for i in range(5)] + ["2006", "2021", "2026"]
TABLES = [
    "fold_metrics",
    "summary",
    "fold_ranks",
    "ranks2006",
    "ranks2021",
    "ranks2026",
]


def rows(path):
    with path.open(newline="") as fp:
        return list(csv.DictReader(fp))


def winner(group, n):
    by_weight = defaultdict(list)
    for r in group:
        by_weight[float(r["go_pct"])].append(r)
    assert sorted(by_weight) == [0, 1, 2.5, 5, 10, 25, 50, 100]

    def key(w):
        data = by_weight[w]
        assert len(data) == n
        return (
            statistics.mean(float(r["k100"]) for r in data),
            statistics.mean(float(r["ap"]) for r in data),
            -w,
        )

    return max(by_weight, key=key)


def verify(directory):
    inner = rows(directory / "inner_folds.csv")
    choices = rows(directory / "selection.csv")
    snapshots = {
        r["year"]: float(r["go_pct"]) for r in rows(directory / "snapshots.csv")
    }
    assert len(choices) == 5 and len(inner) == 160
    chosen = []
    for j, row in enumerate(choices):
        scores = [r for r in inner if int(r["outer"]) == j]
        assert int(row["fold"]) == j and len(scores) == 32
        assert len({(r["validation"], r["go_pct"]) for r in scores}) == 32
        assert {int(r["validation"]) for r in scores} == set(range(5)) - {j}
        weight = winner(scores, 4)
        assert weight == float(row["go_pct"])
        chosen.append(weight)
    historical = rows(directory / "temporal_cv.csv")
    assert len(historical) == 80
    for y in ("2006", "2021"):
        assert snapshots[y] == winner([r for r in historical if r["cutoff"] == y], 5)
    assert snapshots["2026"] == winner(
        [r for r in rows(directory / "folds.csv") if int(r["ppi_pct"]) == 100], 5
    )
    return dict(selected=chosen, snapshots=snapshots)


def apply_selection(folder, directory):
    config = verify(directory)
    (folder / "strengths.json").write_text(json.dumps(config))
    fixed = folder / "fixed"
    fixed.mkdir(exist_ok=True)
    for f in [*(folder / (t + ".csv") for t in TABLES), folder / "scenes.json"]:
        f.replace(fixed / f.name)
    (folder / "scenes.json").write_bytes(
        (directory / "chosen_scenes.json").read_bytes()
    )
    with gzip.open(directory / "chosen_scores.csv.gz", "rt", newline="") as source:
        it = csv.DictReader(source)
        for tag in TAGS:
            name = "scores" + tag + ".csv"
            (folder / name).replace(fixed / name)
            with (fixed / name).open(newline="") as src, (folder / name).open(
                "w", newline=""
            ) as dest:
                original = csv.DictReader(src)
                out = csv.DictWriter(dest, fieldnames=original.fieldnames)
                out.writeheader()
                for r in original:
                    t = next(it)
                    assert t["tag"] == tag and (t["a"], t["b"]) == (r["a"], r["b"])
                    assert math.isfinite(float(t["Mobile"]))
                    out.writerow(r | {"Mobile": t["Mobile"]})
        assert next(it, None) is None


def check_selection(folder, directory):
    selected = json.loads((folder / "strengths.json").read_text())["selected"]
    expected = {
        (int(r["fold"]), float(r["go_pct"])): r
        for r in rows(directory / "folds.csv")
        if int(r["ppi_pct"]) == 100
    }
    fixed = rows(folder / "fixed/fold_metrics.csv")
    for r, original in zip(rows(folder / "fold_metrics.csv"), fixed, strict=True):
        if r["model"] != "Mobile":
            assert r == original
            continue
        j = int(r["fold"])
        ref = expected[j, selected[j]]
        for k in ["AP", "AUC", "top20", "top50", "top100", "top500"]:
            assert math.isclose(
                float(r[k]), float(ref[k.lower().replace("top", "k")]), abs_tol=1e-12
            )
    print("Verified spring weights, outer scores and unchanged comparator rows.")
