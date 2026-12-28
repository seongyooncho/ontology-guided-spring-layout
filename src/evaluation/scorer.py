"""Higher scores rank first. Temporal labels are defined only after the scorers finish."""
import collections as co
import csv
import itertools as it
import json
import math
import random
import statistics as st
from pathlib import Path


def load(name):
    return json.loads(Path(name + ".json").read_text())


def write(name, rows):
    with open(name + ".csv", "w", newline="") as f:
        csv.writer(f).writerows(rows)


def csvread(name):
    with open(name + ".csv") as f:
        return list(csv.reader(f))


def cached_scores(tag):
    """Load scores for all methods and check that they share one candidate set."""
    columns, *rows = csvread("scores" + tag)
    predictions = {
        method: {tuple(row[:2]): float(row[i]) for row in rows}
        for i, method in enumerate(columns[2:], 2)
    }
    candidates = set(next(iter(predictions.values())))
    assert len(candidates) == len(rows)
    assert all(set(values) == candidates for values in predictions.values())
    return predictions, candidates


def coordinates(genes, line):
    """Read a solver row as one ordered triple for each protein."""
    values = iter(map(float, line.split()))
    triples = zip(values, values, values, strict=True)
    return dict(zip(genes, triples, strict=True))


def neighbors(graph):
    """Build undirected neighborhoods, including isolates."""
    adjacency = {p[0]: set() for p in graph["p"]}
    for a, b, *_ in graph["e"]:
        adjacency[a].add(b)
        adjacency[b].add(a)
    return adjacency


def structural_features(k, adjacency):
    """Six features from BioGraphBench-PPI, with the target edge withheld.

    Removing an existing query edge lowers both endpoint degrees. The common
    neighbors and their degrees are unchanged in a graph without self-loops.
    """
    a, b = k
    da, db = sorted(
        [
            len(adjacency[a]) - (b in adjacency[a]),
            len(adjacency[b]) - (a in adjacency[b]),
        ]
    )
    shared = adjacency[a] & adjacency[b]
    return [
        len(shared),
        len(shared) / max(1, da + db - len(shared)),
        math.fsum(1 / math.log(len(adjacency[n])) for n in sorted(shared)),
        da * db,
        da,
        db,
    ]


def logistic_scores(adjacency, pairs):
    """Average ten L2 logistic fits using equal-size samples of unlabeled pairs."""
    features = {k: structural_features(k, adjacency) for k in pairs}
    observed = sorted((a, b) for a, b in pairs if b in adjacency[a])
    unobserved = sorted(set(pairs) - set(observed))
    predictions = dict.fromkeys(pairs, 0.0)
    for seed in range(10):
        samples = observed + random.Random(seed + 811).sample(unobserved, len(observed))
        X = [features[k] for k in samples]
        mean = list(map(st.mean, zip(*X)))
        sd = list(map(st.pstdev, zip(*X)))

        def norm(x):
            return [1] + [(t - m) / (s or 1) for t, m, s in zip(x, mean, sd)]

        X = list(map(norm, X))
        w = [0] * 7

        def prob(x):
            return 1 / (
                1 + math.exp(-max(-80, min(80, sum(a * b for a, b in zip(x, w)))))
            )

        # Newton updates. The eighth column holds the gradient alongside the
        # 7 x 7 information matrix for the intercept and six standardized terms.
        for _ in range(14):
            p = [prob(x) for x in X]
            H = [[0.0] * 8 for i in range(7)]
            for r, (x, v) in enumerate(zip(X, p)):
                for i, t in enumerate(x):
                    if not t:
                        continue
                    H[i][7] += t * ((r < len(observed)) - v)
                    q = t * v * (1 - v)
                    for j in range(i + 1):
                        H[i][j] += q * x[j]
            for i in range(7):
                H[i][i] += 1 if i else 1e-8
                if i:
                    H[i][7] -= w[i]
                for j in range(i):
                    H[j][i] = H[i][j]
            # Solve the augmented system by Gauss-Jordan elimination.
            for i in range(7):
                H[i] = [u / H[i][i] for u in H[i]]
                for j in range(7):
                    if j != i:
                        H[j] = [a - b * H[j][i] for a, b in zip(H[j], H[i])]
            w = [a + r[7] for a, r in zip(w, H)]
            if max(abs(r[7]) for r in H) < 1e-9:
                break
        for k in unobserved:
            predictions[k] += prob(norm(features[k])) / 10
    return predictions, unobserved


def scores(tag, graph, seeds=32):
    """Combine stored model outputs with layout, graph and annotation baselines.

    Each score is computed from the training graph alone. Output rows exclude
    observed edges. Eligibility filters and held-out evidence are applied later.
    """
    adjacency = neighbors(graph)
    terms = {gene: set(ids) for gene, _, *ids in graph["p"]}
    pairs = sorted(it.combinations(sorted(adjacency), 2))
    predictions = {}
    for name in ("gae", "ncn", "l3n"):
        head, *rows = csvread(name + tag)
        for i, label in enumerate(head[2:], 2):
            predictions[label] = {(r[0], r[1]): float(r[i]) for r in rows}
    # The legacy identifier Mobile denotes the reconstructed spring layout.
    # Rank shorter distances first by averaging negative distances. Normalize
    # each seed with the largest protein separation in that same run.
    for m in ("Mobile", "PPI", "Ontology", "NoIPI"):
        predictions[m] = dict.fromkeys(pairs, 0.0)
    total = co.Counter()
    for i in range(4):
        base = "temp" + tag
        meta = load(base + "meta" + str(i))
        with open(base + "positions" + str(i)) as f:
            for (m, idx, genes), line in zip(meta, f, strict=True):
                total[m] += 1
                pos = coordinates(genes, line)
                dist = {k: math.dist(pos[k[0]], pos[k[1]]) for k in pairs}
                diam = max(dist.values())
                for k, x in dist.items():
                    predictions[m][k] -= x / diam / seeds
    assert list(total.values()) == [seeds] * 4
    predictions["CN"] = {(a, b): len(adjacency[a] & adjacency[b]) for a, b in pairs}
    predictions["JaccardGO"] = {
        (a, b): len(terms[a] & terms[b]) / max(1, len(terms[a] | terms[b]))
        for a, b in pairs
    }

    predictions["LR"], unobserved = logistic_scores(adjacency, pairs)
    for m in predictions:
        assert set(predictions[m]) == set(pairs) and all(
            map(math.isfinite, predictions[m].values())
        )
    write(
        "scores" + tag,
        [["a", "b", *predictions]]
        + [[*k, *[s[k] for s in predictions.values()]] for k in unobserved],
    )
    return adjacency, predictions, set(unobserved)


def metrics(scores_by_pair, keys, positives):
    """Return threshold-based AP, rank AUC, expected shortlist hits and ranks.

    Keys restrict the eligible pool. Positives outside that pool are ignored.
    Each tie receives its mean one-based rank. For the unlabeled deployment
    year, only ranks are returned. The summary is undefined without positives.
    """
    ordered = sorted(keys, key=lambda k: (-scores_by_pair[k], k))
    n = len(ordered)
    h = len(set(ordered) & positives)
    i = recovered = 0
    AP = 0.0
    ranks = {}
    hits = {20: 0.0, 50: 0.0, 100: 0.0, 500: 0.0}
    curve = [[0, 0]]
    while i < n:
        j = i + 1
        while j < n and scores_by_pair[ordered[i]] == scores_by_pair[ordered[j]]:
            j += 1
        group_hits = sum(k in positives for k in ordered[i:j])
        for k in ordered[i:j]:
            ranks[k] = (i + j + 1) / 2
        # Partial credit is the expected hit count after random tie breaking.
        for top in hits:
            hits[top] += group_hits * max(0, min(1, (top - i) / (j - i)))
        recovered += group_hits
        # Integrate precision at the end of each score group, including ties.
        AP += group_hits * recovered / j
        if group_hits or j == n:
            curve.append([j, recovered])
        i = j
    if not h:
        return None, ranks
    if h == n:
        raise ValueError("Rank AUC requires at least one background pair.")
    # Rank-sum identity with rank 1 assigned to the highest score.
    AUC = 1 - (sum(ranks[k] for k in positives if k in ranks) - h * (h + 1) / 2) / (
        h * (n - h)
    )
    return (
        dict(
            n=n,
            h=h,
            auc=AUC,
            ap=AP / h,
            k20=hits[20],
            k50=hits[50],
            k100=hits[100],
            k500=hits[500],
            curve=curve,
        ),
        ranks,
    )
