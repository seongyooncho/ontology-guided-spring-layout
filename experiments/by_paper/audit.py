"""Independently audit the publication split, spring selection and ranked scores.

Run with a results directory or with build/by_paper for a fresh run. When
training graphs and layout files are available the audit also checks those
inputs directly. No model or scoring implementation is imported here.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from itertools import combinations, product
import json
import math
from pathlib import Path
import random
from statistics import mean


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
FOLDS = range(5)
GRID = (0, 1, 2.5, 5, 10, 25, 50, 100)
MODELS = "GAE GAE_GO NCN L3N Mobile PPI Ontology NoIPI CN JaccardGO LR FullGO".split()


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def close(actual, expected, key):
    if not math.isclose(float(actual), expected, rel_tol=1e-10, abs_tol=1e-12):
        raise ValueError(f"{key}: found {actual}, expected {expected}")


def partitions(directory):
    """Reconstruct the split using the evidence tables and numeric PMID order."""
    base = json.loads((DATA / "snapshots/2026.json").read_text())
    ppi = rows(DATA / "evidence/ppi2026.csv")
    go = rows(DATA / "evidence/go2026.csv")
    ids = sorted({int(r["pmid"]) for r in ppi})
    random.Random(1402026).shuffle(ids)
    groups = [{str(i) for i in ids[j::5]} for j in FOLDS]
    manifest = rows(directory / "papers.csv")
    assert len(manifest) == len(ids) == 497
    assert {(r["pmid"], int(r["fold"])) for r in manifest} == {
        (pmid, j) for j in FOLDS for pmid in groups[j]
    }, "Incorrect or duplicated paper assignments"

    genes = [p[0] for p in base["p"]]
    pairs = set(combinations(sorted(genes), 2))
    evidence = defaultdict(Counter)
    for r in ppi:
        evidence[r["a"], r["b"]][r["pmid"]] += 1
    assert len(set(genes)) == len(genes) == 140 and len(evidence) == 1051
    assert set(evidence) <= pairs
    assert base["e"] == [
        [a, b, sum(v.values())] for (a, b), v in sorted(evidence.items())
    ]
    links = {(g, t) for g, _, *terms in base["p"] for t in terms}
    assert links == {(r["gene"], r["go"].removeprefix("GO:")) for r in go}
    parents = {k: set(p) for k, _, _, *p in base["terms"]}
    check_graphs = any(directory.glob("*/graph.json"))

    def inspect(name, blocked, strip_ipi=False, terms_only=False):
        # A repeated edge stays in training whenever any supporting study survives.
        omitted = set().union(*(groups[j] for j in blocked))
        counts = {
            k: sum(n for m, n in v.items() if m not in omitted)
            for k, v in evidence.items()
        }
        train = {k for k, n in counts.items() if n}
        assert set(evidence) - train == {
            k for k, v in evidence.items() if v.keys() <= omitted
        }
        allowed = {g: set() for g in genes}
        blocked_refs = {"PMID:" + m for m in omitted}
        for r in go:
            if strip_ipi and r["evidence"] == "IPI":
                continue
            if blocked_refs.isdisjoint(r["references"].split("|")):
                allowed[r["gene"]].add(r["go"].removeprefix("GO:"))
        if check_graphs:
            g = json.loads((directory / name / "graph.json").read_text())
            expected = [[a, b, counts[a, b]] for a, b in sorted(train)]
            assert g["e"] == ([] if terms_only else expected), (name, "PPI evidence")
            assert g["p"] == [
                [s, acc, *sorted(allowed[s])] for s, acc, *_ in base["p"]
            ], (name, "GO evidence")
            reachable = set().union(*allowed.values())
            pending = list(reachable)
            while pending:
                new = parents[pending.pop()] - reachable
                pending.extend(new)
                reachable.update(new)
            assert g["terms"] == [r for r in base["terms"] if r[0] in reachable], (
                name,
                "GO ancestor closure",
            )
        return train, allowed

    outer = {}
    for j in FOLDS:
        outer[j] = inspect(f"f{j}", [j])
        inspect(f"noipi{j}", [j], strip_ipi=True)
        inspect(f"ontology{j}", [j], terms_only=True)
    inner = {
        (i, j): inspect(f"inner_{i}_{j}", [i, j])[0] for i, j in combinations(FOLDS, 2)
    }
    hits = [set(evidence) - train for train, _ in outer.values()]
    assert sum(map(len, hits)) == len(set.union(*hits))
    print("Verified 497 paper assignments. Outer targets:", *map(len, hits))
    if check_graphs:
        print(
            "Verified PPI counts, GO evidence and ancestors in all 25 training graphs."
        )
    return genes, pairs, set(evidence), outer, inner


def metrics(values, targets):
    """Accumulate threshold AP, positive-negative wins and fractional top-k hits."""
    assert targets < values.keys() and targets
    assert all(math.isfinite(v) for v in values.values())
    positive = Counter(values[p] for p in targets)
    total = Counter(values.values())
    n, h = len(values), len(targets)
    seen = recovered = wins = ap = 0
    top = {k: 0.0 for k in (20, 50, 100, 500)}
    for v in sorted(total, reverse=True):
        count, hits = total[v], positive[v]
        tied_negatives = count - hits
        lower_negatives = (n - h) - (seen - recovered) - tied_negatives
        wins += hits * (lower_negatives + tied_negatives / 2)
        if hits:
            for k in top:
                top[k] += hits * min(count, max(0, k - seen)) / count
        seen += count
        recovered += hits
        ap += hits * recovered / seen
    return dict(
        N=n,
        hits=h,
        AP=ap / h,
        AUC=wins / (h * (n - h)),
        **{f"top{k}": v for k, v in top.items()},
    )


def distances(folder, genes, pairs, pool, weight):
    """Use only cached positions, never invoke a layout solver."""
    values = dict.fromkeys(pool, 0.0)
    for i in range(8):
        raw = (folder / f"w{weight:g}_{i}.txt").read_text().split()
        xyz = iter(map(float, raw))
        pos = dict(zip(genes, zip(xyz, xyz, xyz, strict=True), strict=True))
        d = {(a, b): math.dist(pos[a], pos[b]) for a, b in pairs}
        diameter = max(d.values())
        assert 0 < diameter < math.inf
        for k in pool:
            values[k] -= d[k] / diameter / 8
    return values


def selections(directory, genes, pairs, outer, inner):
    records = rows(directory / "inner.csv")
    lookup = {
        (int(r["outer"]), int(r["validation"]), float(r["go_pct"])): r for r in records
    }
    assert len(records) == len(lookup) == 160
    assert set(lookup) == {
        (i, j, w) for i, j, w in product(FOLDS, FOLDS, GRID) if i != j
    }
    assert all(
        0 <= float(r["ap"]) <= 1 and 0 <= float(r["k100"]) <= 100 for r in records
    )
    if any(directory.glob("inner_*_*/w*_*.txt")):
        for (i, j), train in inner.items():
            for w in GRID:
                values = distances(
                    directory / f"inner_{i}_{j}", genes, pairs, pairs - train, w
                )
                for test, validation in ((i, j), (j, i)):
                    result = metrics(values, outer[test][0] - train)
                    key = test, validation, w
                    close(lookup[key]["k100"], result["top100"], key)
                    close(lookup[key]["ap"], result["AP"], key)
        print("Recomputed all 160 inner evaluations from 640 layouts.")

    chosen = rows(directory / "selection.csv")
    assert len(chosen) == 5 and {int(r["fold"]) for r in chosen} == set(FOLDS)
    out = {}
    for r in chosen:
        i = int(r["fold"])

        def quality(w):
            group = [lookup[i, j, w] for j in FOLDS if j != i]
            return (
                mean(float(s["k100"]) for s in group),
                mean(float(s["ap"]) for s in group),
                -w,
            )

        w = max(GRID, key=quality)
        assert w == float(r["go_pct"]), (i, "wrong weight")
        hits, ap, _ = quality(w)
        close(r["validation_hits100"], hits, i)
        close(r["validation_ap"], ap, i)
        out[i] = w
    print("Verified training-only selections:", *[out[i] for i in FOLDS])
    return out


def audit_scores(directory, genes, pairs, edges, outer, selected):
    records = rows(directory / "fold_metrics.csv")
    table = {(int(r["fold"]), r["model"]): r for r in records}
    assert len(table) == len(records) and set(table) == set(product(FOLDS, MODELS))
    scores = {i: {} for i in FOLDS}
    with gzip.open(directory / "scores.csv.gz", "rt", newline="") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == ["fold", "a", "b", *MODELS]
        for r in reader:
            i, pair = int(r["fold"]), (r["a"], r["b"])
            assert pair not in scores[i] and None not in r
            scores[i][pair] = {m: float(r[m]) for m in MODELS}
    for i, (train, terms) in outer.items():
        assert scores[i].keys() == pairs - train, (i, "candidate set")
        folder = directory / f"f{i}"
        if any(folder.glob("w*_*.txt")):
            fitted = distances(folder, genes, pairs, pairs - train, selected[i])
            for k, score in fitted.items():
                close(scores[i][k]["Mobile"], score, (i, k, "selected fit"))
        adj = defaultdict(set)
        for a, b in train:
            adj[a].add(b)
            adj[b].add(a)
        for (a, b), r in scores[i].items():
            assert r["CN"] == len(adj[a] & adj[b])
            close(
                r["JaccardGO"],
                len(terms[a] & terms[b]) / max(1, len(terms[a] | terms[b])),
                (i, a, b),
            )
            if selected[i] in (0, 100):
                close(
                    r["Mobile"], r["PPI" if selected[i] == 0 else "FullGO"], (i, a, b)
                )
        for model in MODELS:
            values = {k: v[model] for k, v in scores[i].items()}
            for metric, value in metrics(values, edges - train).items():
                close(table[i, model][metric], value, (i, model, metric))
    print(
        "Verified all candidate sets, GO overlap, common neighbors and",
        len(records),
        "metric rows.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    default = ROOT / "build/by_paper"
    if not (default / "papers.csv").exists():
        default = ROOT / "results/by_paper"
    parser.add_argument("directory", type=Path, nargs="?", default=default)
    parser.add_argument("--splits-only", action="store_true")
    args = parser.parse_args()
    genes, pairs, edges, outer, inner = partitions(args.directory)
    if not args.splits_only:
        selected = selections(args.directory, genes, pairs, outer, inner)
        audit_scores(args.directory, genes, pairs, edges, outer, selected)
