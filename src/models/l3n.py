#!/usr/bin/env python3
"""Score all unordered pairs by L3N′(f₁) using a frozen, unweighted graph.

Usage: python3 recent.py network.json > scores.csv
Yuen & Jansson, BMC Bioinformatics 24, 59 (2023), doi:10.1186/s12859-023-05178-3.
Independent implementation of equations (1), (2), (4), and (7).
No training, labels, interaction counts, or annotations are used. Higher is better.
Observed edges are scored with that edge deleted, for completeness only.
"""
import csv
import itertools
import json
import math
import sys


def members(mask):
    while mask:
        low = mask & -mask
        yield low.bit_length() - 1
        mask ^= low


def score(neighborhood, x, y):
    """Equation (7), including the query endpoints in intermediate neighborhoods."""
    nx = neighborhood[x] & ~(1 << y)
    ny = neighborhood[y] & ~(1 << x)
    if not nx or not ny:
        return 0.0
    # The two endpoint masks suffice for leaving a training edge out:
    # u and v are never endpoints, so their neighborhoods do not change.
    # For any u in U, N(u) ∩ V = N(u) ∩ N(y). Likewise for v and N(x).
    # This factorization uses f1(A,B) = |A ∩ B| / |A| in the published order.
    rows = []
    V = 0
    for u in members(nx):
        vs = neighborhood[u] & ny
        if vs:
            rows.append((vs, vs.bit_count() ** 2 / neighborhood[u].bit_count()))
            V |= vs
    if not V:
        return 0.0
    weights = {
        v: (neighborhood[v] & nx).bit_count() ** 2 / neighborhood[v].bit_count()
        for v in members(V)
    }
    total = math.fsum(left * weights[v] for vs, left in rows for v in members(vs))
    # Every u-v edge corresponds to one x-u-v-y path. U and V may overlap.
    return total * (len(rows) * len(weights)) / (nx.bit_count() * ny.bit_count()) ** 2


def predict(data):
    nodes = sorted(row[0] for row in data["p"])
    index = {name: i for i, name in enumerate(nodes)}
    if len(nodes) != len(index):
        raise ValueError("Duplicate node")
    neighborhood = [0] * len(nodes)
    for a, b, *_ in data["e"]:
        i, j = index[a], index[b]
        if i != j:
            neighborhood[i] |= 1 << j
            neighborhood[j] |= 1 << i
    for x, y in itertools.combinations(range(len(nodes)), 2):
        yield nodes[x], nodes[y], score(neighborhood, x, y)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 recent.py network.json > scores.csv")
    with open(sys.argv[1], encoding="utf-8") as f:
        graph = json.load(f)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("a", "b", "L3N"))
    writer.writerows(predict(graph))
