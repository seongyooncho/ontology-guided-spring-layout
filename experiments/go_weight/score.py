"""Compare GO strength and PPI coverage with fixed evaluation pairs."""
import csv
import gzip
import itertools
import json
import math
import statistics as st
import sys

from run import GO, PPI, ROOT, SEEDS, WORK, load_graph, path_for, subset

sys.path.insert(0, str(ROOT / "src/evaluation"))
from scorer import coordinates, metrics

REF = ROOT / "results/go_weight"
COLUMNS = ("ap", "auc", "k20", "k50", "k100", "k500")


def predict(genes, pool, positions):
    pairs = list(itertools.combinations(sorted(genes), 2))
    values = dict.fromkeys(pool, 0.0)
    for line in positions:
        pos = coordinates(genes, line)
        distances = {pair: math.dist(pos[pair[0]], pos[pair[1]]) for pair in pairs}
        diameter = max(distances.values())
        assert 0 < diameter < math.inf
        for pair in pool:
            values[pair] -= distances[pair] / diameter / len(positions)
    return values


def rank(genes, pool, labels, positions):
    return metrics(predict(genes, pool, positions), pool, labels)[0]


def get_fold(pct, weight, j, graph, folds, source=None, out=None):
    folder = WORK / f"p{pct}_f{j}"
    training = subset(graph, folds, j, pct)
    if source is None:
        assert training == json.loads((folder / "graph.json").read_text())
    labels = {k for k, f in folds.items() if f == j}
    genes = [p[0] for p in graph["p"]]
    # Discarded training edges stay outside both classes.
    pool = set(itertools.combinations(sorted(genes), 2)).difference(folds) | labels
    assert len(pool) - len(labels) == 8679 and len(labels) in (210, 211)
    assert not pool.intersection(tuple(e[:2]) for e in training["e"])
    positions = {}
    for i in range(SEEDS):
        key = f"{pct},{weight:g},{j},{i}"
        if source:
            k, line = source.readline().rstrip().split("\t")
            assert k == key
        else:
            line = path_for(folder, weight, i).read_text().strip()
        if out:
            out.write((key + "\t" + line + "\n").encode())
        positions[i] = line
    # Preserve summation order for the original four solver workers.
    order = sorted(positions, key=lambda i: (i + int(weight == 0)) % 4)
    stats = rank(genes, pool, labels, [positions[i] for i in order])
    return dict(
        ppi_pct=pct,
        go_pct=weight,
        fold=j,
        links=len(training["e"]),
        candidates=len(pool),
        hidden=len(labels),
        **{k: stats[k] for k in COLUMNS},
    )


def summarize(rows):
    combined = {k: rows[0][k] for k in ("ppi_pct", "go_pct")}
    assert {r["fold"] for r in rows} == set(range(5)) and len(rows) == 5
    for k in ("links", *COLUMNS):
        values = [r[k] for r in rows]
        combined[k] = st.mean(values)
        if k != "links":
            combined[k + "_sd"] = st.stdev(values)
    return combined


def report(r):
    print(
        f"PPI {r['ppi_pct']:3}%   GO {r['go_pct']:5g}%   AP {r['ap']:.4f}   AUC {r['auc']:.4f}   hits {r['k100']:.1f} ± {r['k100_sd']:.1f}",
        flush=True,
    )


def write_csv(dest, rows):
    with dest.open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)


def evaluate(cached=False):
    graph, folds = load_graph()
    dest = WORK / "replay" if cached else WORK
    dest.mkdir(exist_ok=True, parents=True)
    points = "positions.tsv.gz"
    stream = (
        gzip.open(REF / points, "rt")
        if cached
        else gzip.GzipFile(filename=dest / points, mode="wb", mtime=0)
    )
    all_rows = []
    summary = []
    with stream:
        for p in sorted(PPI, reverse=True):
            for w in GO:
                rows = [
                    get_fold(
                        p,
                        w,
                        j,
                        graph,
                        folds,
                        source=stream if cached else None,
                        out=None if cached else stream,
                    )
                    for j in range(5)
                ]
                all_rows.extend(rows)
                summary.append(summarize(rows))
                report(summary[-1])
        if cached:
            assert not stream.read()
    for name, rows in [("folds.csv", all_rows), ("summary.csv", summary)]:
        write_csv(dest / name, rows)
        if cached:
            assert (dest / name).read_bytes() == (REF / name).read_bytes(), name
    print("Results in", dest)
    return dest


if __name__ == "__main__":
    evaluate("--cached" in sys.argv)
