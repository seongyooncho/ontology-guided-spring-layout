"""Five reproducible groups of publications. Only surviving evidence creates links."""
import csv
import itertools
import json
import random
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "build/by_paper"
REF = ROOT / "results/by_paper"
DATA = ROOT / "data"
FOLDS = range(5)
SEED = 1402026


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


base = json.loads((DATA / "snapshots/2026.json").read_text())
genes = [p[0] for p in base["p"]]
pairs = set(itertools.combinations(sorted(genes), 2))
ppi = read(DATA / "evidence/ppi2026.csv")
go = read(DATA / "evidence/go2026.csv")
publications = sorted({r["pmid"] for r in ppi}, key=int)
random.Random(SEED).shuffle(publications)
assignment = {p: i % 5 for i, p in enumerate(publications)}
papers = [{p for p in publications if assignment[p] == i} for i in FOLDS]
observed = [{(r["a"], r["b"]) for r in ppi if r["pmid"] in papers[i]} for i in FOLDS]
assert len(assignment) == 497 and set.union(*observed) == {
    tuple(e[:2]) for e in base["e"]
}


def construct(blocked, no_ipi=False):
    omit = set.union(*(papers[i] for i in blocked))
    edges = Counter((r["a"], r["b"]) for r in ppi if r["pmid"] not in omit)
    evidence = defaultdict(set)
    for r in go:
        if any(x in omit for x in re.findall(r"PMID:(\d+)", r["references"])):
            continue
        if no_ipi and r["evidence"] == "IPI":
            continue
        evidence[r["gene"]].add(r["go"][3:])
    p = [
        [g, accession, *(t for t in ts if t in evidence[g])]
        for g, accession, *ts in base["p"]
    ]
    # Recreate a graph using only the available edges and annotations.
    terms = {row[0]: row for row in base["terms"]}
    reachable = set()

    def add(t):
        if t in reachable:
            return
        reachable.add(t)
        for parent in terms[t][3:]:
            add(parent)

    for row in p:
        for t in row[2:]:
            add(t)
    return dict(
        p=p,
        e=[[a, b, count] for (a, b), count in sorted(edges.items())],
        terms=[t for t in base["terms"] if t[0] in reachable],
    )


def pool_for(graph):
    return pairs - {tuple(e[:2]) for e in graph["e"]}


def cases():
    for j in FOLDS:
        for case, graph in [
            ("f", construct([j])),
            ("noipi", construct([j], True)),
            ("ontology", construct([j]) | {"e": []}),
        ]:
            yield WORK / f"{case}{j}", graph
    for i, j in itertools.combinations(FOLDS, 2):
        yield WORK / f"inner_{i}_{j}", construct([i, j])


def initialize():
    WORK.mkdir(parents=True, exist_ok=True)
    write(
        WORK / "papers.csv",
        [dict(pmid=p, fold=assignment[p]) for p in sorted(publications, key=int)],
    )
    for folder, graph in cases():
        folder.mkdir(exist_ok=True)
        (folder / "graph.json").write_text(json.dumps(graph))
    for i in FOLDS:
        g = construct([i])
        print(
            i,
            len(papers[i]),
            len(g["e"]),
            len(observed[i] & pool_for(g)),
            sum(len(p) - 2 for p in g["p"]),
            flush=True,
        )


if __name__ == "__main__":
    initialize()
