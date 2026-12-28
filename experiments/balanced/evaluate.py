"""Replay fixed-target partner ranking with paired study-level resampling."""
import argparse, csv, gzip, itertools, json, math, random
from collections import defaultdict
from statistics import mean
from graphs import split, SEEDS, WORK, REF, fit, assign
from queries import common_tasks, pair, aggregate
from score_papers import METHODS

NAMES = (*METHODS, "Degree")
METRICS = ["matched", "all_partners", "top5"]
FILES = [
    "per_paper.csv",
    "summary.csv",
    "comparisons.csv",
    "balanced.json",
    "directions.csv",
    "assignments.csv",
]


def selection(src):
    inner = defaultdict(dict)
    for r in split.read(src / "inner.csv"):
        seed, fold, val, w, p = (
            int(r["seed"]),
            int(r["outer"]),
            int(r["validation"]),
            float(r["go_pct"]),
            r["pmid"],
        )
        assert fold != val and w in fit.GO and seed in SEEDS
        key = seed, fold, w
        assert p not in inner[key]
        inner[key][p] = val, float(r["matched"])
    assert len(inner) == len(SEEDS) * 5 * len(fit.GO)
    saved = split.read(src / "selection.csv")
    assert len(saved) == 15
    choices = {}
    for seed in SEEDS:
        assign(seed)
        for j in split.FOLDS:
            scores = {}
            for w in fit.GO:
                record = inner[seed, j, w]
                assert record.keys() == inner[seed, j, 0].keys()
                assert all(
                    split.assignment[p] == v and 0 <= x <= 1
                    for p, (v, x) in record.items()
                )
                scores[w] = mean(x for v, x in record.values())
            chosen = max(fit.GO, key=lambda w: (scores[w], -w))
            (row,) = [
                r for r in saved if int(r["seed"]) == seed and int(r["fold"]) == j
            ]
            assert float(row["go_pct"]) == chosen and int(
                row["validation_papers"]
            ) == len(record)
            assert math.isclose(scores[chosen], float(row["matched"]))
            choices[seed, j] = chosen
    return choices


def tabulate(src, dest, weights):
    pool, valid, targets, background = common_tasks()
    pubs = sorted(set(targets.values()), key=int)
    allrows = []
    directions = []
    assignments = []
    for seed in SEEDS:
        assign(seed)
        assignments.extend(
            dict(seed=seed, pmid=p, fold=j)
            for p, j in sorted(split.assignment.items(), key=lambda t: int(t[0]))
        )
    with gzip.open(src / "scores.csv.gz", "rt", newline="") as f:
        scores = csv.DictReader(f)
        assert scores.fieldnames == ["seed", "fold", "a", "b", *NAMES]
        for (seed, j), rows in itertools.groupby(
            scores, lambda r: (int(r["seed"]), int(r["fold"]))
        ):
            q = pool[seed, j]
            for (anchor, target), (paper, matched, alts) in sorted(q.items()):
                directions.append(
                    dict(
                        seed=seed,
                        fold=j,
                        pmid=paper,
                        anchor=anchor,
                        partner=target,
                        matched_controls=len(matched),
                        all_controls=len(alts),
                        included=int((anchor, target) in valid),
                    )
                )
            expected = background | {pair(x, y) for x, y in q}
            data = list(rows)
            assert (
                len(data) == len(expected)
                and {(r["a"], r["b"]) for r in data} == expected
            )
            if weights[seed, j] in [0, 100]:
                key = "PPI" if weights[seed, j] == 0 else "FullGO"
                assert all(float(r["Mobile"]) == float(r[key]) for r in data)
            for m in NAMES:
                vals = {(r["a"], r["b"]): float(r[m]) for r in data}
                stats = {k: aggregate(vals, q, valid, k) for k in METRICS}
                assert stats["matched"].keys() == stats["all_partners"].keys()
                for p in sorted(stats["matched"], key=int):
                    allrows.append(
                        dict(
                            seed=seed,
                            pmid=p,
                            model=m,
                            **{k: stats[k][p] for k in METRICS},
                        )
                    )
    assert (
        len(directions) == 704 * 3 and sum(r["included"] for r in directions) == 669 * 3
    )
    assert len(allrows) == len(NAMES) * len(SEEDS) * len(pubs)
    split.write(dest / "directions.csv", directions)
    split.write(dest / "assignments.csv", assignments)
    split.write(dest / "per_paper.csv", allrows)
    return pubs, allrows


def summarize(dest, pubs, allrows, weights):
    table = {(r["model"], r["seed"], r["pmid"]): r for r in allrows}
    rng = random.Random(20061227)
    n = len(pubs)
    draws = [rng.choices(range(n), k=n) for _ in range(10000)]

    def interval(v):
        sample = sorted(sum(v[i] for i in draw) / n for draw in draws)
        return dict(low=sample[249], high=sample[9749])

    summary = {}
    by_paper = {}
    for m in NAMES:
        by_paper[m] = [mean(table[m, s, p]["matched"] for s in SEEDS) for p in pubs]
        seeds = [mean(table[m, s, p]["matched"] for p in pubs) for s in SEEDS]
        extras = {
            k: mean(table[m, s, p][k] for p in pubs for s in SEEDS) for k in METRICS[1:]
        }
        summary[m] = dict(
            matched=mean(by_paper[m]), **interval(by_paper[m]), **extras, seeds=seeds
        )
    diffs = {}
    for m in NAMES:
        if m == "Mobile":
            continue
        diff = [a - b for a, b in zip(by_paper["Mobile"], by_paper[m], strict=True)]
        diffs[m] = dict(diff=mean(diff), **interval(diff))
    order = sorted(NAMES, key=lambda k: -summary[k]["matched"])
    split.write(
        dest / "summary.csv",
        [
            dict(
                model=m,
                **{k: v for k, v in summary[m].items() if k != "seeds"},
                **{f"seed_{s}": score for s, score in zip(SEEDS, summary[m]["seeds"])},
            )
            for m in order
        ],
    )
    split.write(
        dest / "comparisons.csv",
        [dict(reference=m, **diffs[m]) for m in order if m != "Mobile"],
    )
    output = dict(
        models={m: summary[m] for m in order if m != "FullGO"},
        weights=[[weights[s, j] for j in split.FOLDS] for s in SEEDS],
        deltas={m: diffs[m] for m in ["PPI", "NCN", "CN", "L3N"]},
    )
    (dest / "balanced.json").write_text(
        json.dumps(output, separators=(",", ":"), allow_nan=False) + "\n"
    )
    for m in order:
        print(
            m,
            *(
                round(summary[m][k], 5)
                for k in ["matched", "low", "high", "all_partners", "top5"]
            ),
        )
    print("Ours minus PPI", diffs["PPI"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached", action="store_true")
    args = parser.parse_args()
    src = REF if args.cached else WORK
    dest = WORK / "replay" if args.cached else WORK
    dest.mkdir(exist_ok=True, parents=True)
    weights = selection(src)
    pubs, rows = tabulate(src, dest, weights)
    summarize(dest, pubs, rows, weights)
    if args.cached:
        for name in FILES:
            assert (dest / name).read_bytes() == (src / name).read_bytes(), name


if __name__ == "__main__":
    main()
