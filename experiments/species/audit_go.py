"""Reconstruct every species GO graph from raw annotations and held-out PMIDs.

Pass the same species, OBO and GAF arguments as prepare.py. Run audit.py
separately for independent verification of the paper assignment files.
This script is read-only and does not import the graph preparation code.
"""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import os
from collections import defaultdict
from pathlib import Path

for env in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS",
            "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[env] = "1"

import numpy as np


ROOT = Path(__file__).resolve().parents[2] / "build/species"
GO_WIDTH = 10_000_000  # Seven digits per GO accession.


def parse_obo(path):
    """Read the OBO one stanza at a time, retaining the serialized parent order."""
    parents, canonical = {}, {}
    in_term = False
    with path.open() as stream:
        for line in stream:
            if line.startswith("["):
                in_term = line.strip() == "[Term]"
            if not in_term:
                continue
            if line.startswith("id: GO:"):
                term = int(line.split()[1][3:])
                parents[term] = []
                canonical[term] = term
            elif line.startswith("alt_id: GO:"):
                canonical[int(line.split()[1][3:])] = term
            elif line.startswith(("is_a: GO:", "relationship: part_of GO:")):
                parents[term].append(int(line.partition("GO:")[2].split()[0]))
    return parents, canonical


def match_names(folder):
    """Highest-priority matching identifier wins, excluding ambiguous matches."""
    index = [defaultdict(set) for _ in range(3)]
    with (folder / "nodes.tsv").open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            for table, column in zip(index, ("symbol", "systematic", "aliases")):
                names = row[column].split("|") if column == "aliases" else [row[column]]
                for name in names:
                    if name and name != "-":
                        table[name.upper()].add(int(row["id"]))
    priority = {}
    for table in reversed(index):
        priority.update(table)

    def resolve(row):
        symbol = row[2].upper()
        hits = priority.get(symbol, ())
        if folder.name == "yeast":
            locus = set()
            for name in [symbol] + row[10].upper().split("|"):
                locus.update(index[1].get(name, ()))
            if locus:
                hits = locus
        if len(hits) == 1:
            return next(iter(hits))
        return None

    return resolve


class Evidence:
    """Keep GAF evidence rows separate until the publication filter is applied."""

    def __init__(self, folder, gaf, canonical, panel):
        resolve = match_names(folder)
        links, ipi, refs, rows = [], [], [], []
        products = defaultdict(set)
        with gzip.open(gaf, "rt") as annotations:
            for line in annotations:
                if line.startswith("!"):
                    continue
                row = line.rstrip("\n").split("\t")
                if (row[11] != "protein" or row[6] == "ND" or "NOT" in row[3].split("|")
                        or row[13][:4] > "2026"):
                    continue
                node = resolve(row)
                term = canonical.get(int(row[4][3:]))
                if node is None or term is None:
                    continue
                assert 0 <= node < panel["n"] and 0 <= term < GO_WIDTH
                products[row[1]].add(node)
                for ref in row[5].split("|"):
                    if ref.startswith("PMID:"):
                        refs.append(int(ref[5:]))
                        rows.append(len(links))
                links.append(node * GO_WIDTH + term)
                ipi.append(row[6] == "IPI")
        assert len(links) == panel["gaf_rows"]
        assert sum(len(ns) > 1 for ns in products.values()) == panel["ambiguous_products"]
        labels, self.link = np.unique(np.asarray(links, dtype=np.int64), return_inverse=True)
        self.nodes, self.terms = divmod(labels, GO_WIDTH)
        assert len(labels) == panel["go"] and len(np.unique(self.nodes)) == panel["mapped"]
        self.refs = np.asarray(refs, dtype=np.int64)
        self.rows = np.asarray(rows, dtype=np.int32)
        self.ipi = np.asarray(ipi, dtype=bool)

    def mask(self, withheld):
        """A GAF row is prohibited if *any* of its references was withheld."""
        valid = np.ones(len(self.link), dtype=bool)
        valid[self.rows[np.isin(self.refs, withheld, kind="sort")]] = False
        return valid

    def direct(self, valid):
        supported = np.bincount(self.link[valid], minlength=len(self.nodes)) > 0
        return self.nodes[supported], self.terms[supported]


def compare(path, parents, nodes, terms):
    """Check the transitive ancestor set, every DAG row and all direct links."""
    closure = set(np.unique(terms).tolist())
    queue = list(closure)
    while queue:
        for parent in parents[queue.pop()]:
            if parent not in closure:
                queue.append(parent)
                closure.add(parent)
    ordered = sorted(closure)
    ids = {t: i for i, t in enumerate(ordered)}
    with path.open() as f:
        size, count = map(int, f.readline().split())
        assert (size, count) == (len(closure), len(nodes)), f"{path}: graph dimensions"
        for term in ordered:
            parent_ids = [ids[t] for t in parents[term]]
            row = list(map(int, f.readline().split()))
            assert row == [len(parent_ids), *parent_ids], f"{path}: GO:{term:07d} parents"
        direct = np.loadtxt(f, dtype=np.int32).reshape(-1, 2)
    assert np.array_equal(direct[:, 0], nodes), f"{path}: protein IDs"
    assert np.array_equal(direct[:, 1], np.searchsorted(ordered, terms)), f"{path}: GO IDs"
    return size


def audit(folder, obo, gaf):
    panel = json.loads((folder / "panel.json").read_text())
    for raw, key in [(obo, "obo_sha256"), (gaf, "gaf_sha256")]:
        assert hashlib.sha256(raw.read_bytes()).hexdigest() == panel[key], f"{raw}: wrong input"
    parents, canonical = parse_obo(obo)
    data = Evidence(folder, gaf, canonical, panel)
    total = compare(folder / "fullgo.txt", parents, data.nodes, data.terms)
    assert total == panel["terms"]
    omitted = {"outer": [], "inner": [], "additional_no_IPI": []}
    for r in range(3):
        pmids, folds = np.loadtxt(folder / f"folds{r}.tsv", dtype=np.int64).T
        allowed = [data.mask(pmids[folds == k]) for k in range(5)]
        for i, j in itertools.combinations_with_replacement(range(5), 2):
            d = folder / f"r{r}_{i}{j}"
            valid = allowed[i] & allowed[j]
            nodes, terms = data.direct(valid)
            compare(d / "go.txt", parents, nodes, terms)
            omitted["outer" if i == j else "inner"].append(panel["go"] - len(nodes))
            if i == j:
                remainder, non_ipi = data.direct(valid & ~data.ipi)
                compare(d / "light.txt", parents, remainder, non_ipi)
                omitted["additional_no_IPI"].append(len(nodes) - len(remainder))
    summary = ", ".join(f"{k} {min(v):,}–{max(v):,}" for k, v in omitted.items())
    print(f"{folder.name} passed | {panel['go']:,} original links | 45 GO + 15 no-IPI graphs "
          f"| removed links per graph: {summary}", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("species", choices=("ecoli", "yeast", "human"))
    parser.add_argument("obo", type=Path)
    parser.add_argument("gaf", type=Path)
    parser.add_argument("--root", type=Path, default=ROOT)
    args = parser.parse_args()
    audit(args.root / args.species, args.obo, args.gaf)
