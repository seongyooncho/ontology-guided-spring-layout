"""Audit partner comparisons using raw evidence, without importing the evaluator.

Run from the repository root with python3 experiments/balanced/audit.py
or supply a directory containing scores.csv.gz and per_paper.csv.
"""

import argparse
from collections import Counter, defaultdict
import csv
import gzip
from itertools import combinations, permutations, product
import json
from math import isclose, isfinite
from pathlib import Path
import random
from statistics import fmean


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
SEEDS = (1402026, 1402027, 1402028)
FOLDS = range(5)
MODELS = (
    "GAE GAE_GO NCN L3N Mobile PPI Ontology NoIPI CN JaccardGO LR FullGO Degree".split()
)
METRICS = ("matched", "all_partners", "top5")


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def key(a, b):
    return (a, b) if a < b else (b, a)


def reconstruct():
    """A positive has exactly one supporting paper, possibly with multiple assays."""
    graph = json.loads((DATA / "snapshots/2026.json").read_text())
    genes = {p[0] for p in graph["p"]}
    studies = defaultdict(set)
    records = Counter()
    for row in rows(DATA / "evidence/ppi2026.csv"):
        pair = key(row["a"], row["b"])
        studies[pair].add(int(row["pmid"]))
        records[pair] += 1
    assert len(genes) == 140 and len(studies) == 1051
    assert graph["e"] == [[a, b, records[a, b]] for a, b in sorted(studies)]
    unique = {p: next(iter(ids)) for p, ids in studies.items() if len(ids) == 1}
    unreported = set(combinations(sorted(genes), 2)) - studies.keys()
    assert len(unique) == 352 and len(set(unique.values())) == 83
    assert len(unreported) == 8679
    partners = {g: set() for g in genes}
    for a, b in unreported:
        partners[a].add(b)
        partners[b].add(a)
    assert all(partners.values())

    go = rows(DATA / "evidence/go2026.csv")
    pmids = set.union(*studies.values())
    assert len(pmids) == 497
    plans = {}
    for seed in SEEDS:
        order = sorted(pmids)
        random.Random(seed).shuffle(order)
        for fold in FOLDS:
            omitted = set(order[fold::5])
            # Repeated pairs stay in the training network if any evidence survives.
            neighbors = {g: set() for g in genes}
            for (a, b), sources in studies.items():
                if sources - omitted:
                    neighbors[a].add(b)
                    neighbors[b].add(a)
            terms = {g: set() for g in genes}
            blocked_refs = {f"PMID:{m}" for m in omitted}
            for r in go:
                if blocked_refs.isdisjoint(r["references"].split("|")):
                    terms[r["gene"]].add(r["go"])
            labels = {p for p, m in unique.items() if m in omitted}
            assert all(b not in neighbors[a] for a, b in labels)
            plans[seed, fold] = labels, neighbors, terms
        assert Counter(p for f in FOLDS for p in plans[seed, f][0]) == Counter(
            unique.keys()
        )
    return unique, unreported, partners, plans


def matched_controls(plans, partners, unique):
    """Freeze the common directions before inspecting any predictions."""
    controls = {}
    for (seed, _), (labels, neighbors, _) in plans.items():
        bucket = {g: len(v).bit_length() for g, v in neighbors.items()}
        for pair in labels:
            for a, b in permutations(pair):
                controls[seed, a, b] = {
                    c for c in partners[a] if bucket[b] == bucket[c]
                }
    assert len(controls) == 3 * 704
    common = {
        (a, b)
        for pair in unique
        for a, b in permutations(pair)
        if all(controls[s, a, b] for s in SEEDS)
    }
    pairs = {key(*d) for d in common}
    assert len(common) == 669 and len(pairs) == 350
    assert {unique[p] for p in pairs} == set(unique.values())
    return {(s, a, b): c for (s, a, b), c in controls.items() if (a, b) in common}


def read_predictions(directory, plans, unreported):
    scores = {k: {} for k in plans}
    with gzip.open(directory / "scores.csv.gz", "rt", newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == ["seed", "fold", "a", "b", *MODELS]
        cn, degree, go = map(MODELS.index, ("CN", "Degree", "JaccardGO"))
        for seed, fold, a, b, *values in reader:
            group = int(seed), int(fold)
            _, adj, terms = plans[group]
            pair = a, b
            assert pair not in scores[group], ("duplicate", group, pair)
            nums = tuple(map(float, values))
            assert len(nums) == len(MODELS) and all(map(isfinite, nums))
            assert nums[cn] == len(adj[a] & adj[b]), (group, pair, "CN")
            assert nums[degree] == len(adj[a]) * len(adj[b]), (group, pair, "Degree")
            overlap = len(terms[a] & terms[b]) / max(1, len(terms[a] | terms[b]))
            assert isclose(nums[go], overlap, abs_tol=1e-12), (
                group,
                pair,
                "GO overlap",
            )
            scores[group][pair] = nums
    for group, (labels, _, _) in plans.items():
        assert scores[group].keys() == unreported | labels, (
            group,
            "incorrect split or pool",
        )
    return scores


def compare(target, alternatives):
    """Probability of outranking a random rival, then fractional top-five credit."""
    n = len(alternatives)
    above = sum(score > target for score in alternatives)
    equal = alternatives.count(target)
    wins = (n - above - equal / 2) / n
    # Include the positive itself in the tie at its rank.
    top5 = min(1.0, max(0, 5 - above) / (equal + 1))
    return wins, top5


def paper_means(scores, plans, unique, partners, matched):
    """Average directions within each pair before averaging pairs within papers."""
    result = defaultdict(list)
    for group, values in scores.items():
        seed, _ = group
        for pair in plans[group][0]:
            comparisons = defaultdict(list)
            for a, b in permutations(pair):
                rivals = [values[key(a, c)] for c in partners[a]]
                controls = [values[key(a, c)] for c in matched.get((seed, a, b), ())]
                for i, model in enumerate(MODELS):
                    target = values[pair][i]
                    wins, top = compare(target, [r[i] for r in rivals])
                    comparisons[model, "all_partners"].append(wins)
                    comparisons[model, "top5"].append(top)
                    if controls:
                        balanced, _ = compare(target, [r[i] for r in controls])
                        comparisons[model, "matched"].append(balanced)
            for (model, metric), directions in comparisons.items():
                result[seed, unique[pair], model, metric].append(fmean(directions))
    return {k: fmean(v) for k, v in result.items()}


def audit(directory):
    unique, unreported, partners, plans = reconstruct()
    matched = matched_controls(plans, partners, unique)
    scores = read_predictions(directory, plans, unreported)
    print(
        "Verified 15 paper splits, candidate sets, CN, degree products and GO overlap."
    )
    expected = paper_means(scores, plans, unique, partners, matched)
    publications = sorted(set(unique.values()))
    planned = set(product(SEEDS, publications, MODELS))
    table = rows(directory / "per_paper.csv")
    assert len(table) == len(planned) == 3237
    for r in table:
        k = (int(r["seed"]), int(r["pmid"]), r["model"])
        assert k in planned, ("unexpected or repeated row", k)
        planned.remove(k)
        for metric in METRICS:
            score = expected[k + (metric,)]
            assert isclose(float(r[metric]), score, rel_tol=1e-10, abs_tol=1e-12), (
                k,
                metric,
                r[metric],
                score,
            )
    assert not planned
    print(
        "Verified 669 matched directions, 350 pairs, 83 papers and 704 full directions."
    )
    print("Verified all 3,237 rows. Equal-weight means across papers and seeds:")
    print("model", *METRICS)
    for model in MODELS:
        values = []
        for metric in METRICS:
            by_seed = [
                fmean(expected[s, p, model, metric] for p in publications)
                for s in SEEDS
            ]
            values.append(f"{fmean(by_seed):.8f}")
        print(model, *values)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", nargs="?", type=Path, default=ROOT / "results/balanced"
    )
    audit(parser.parse_args().directory)
