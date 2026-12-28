"""Recalculate publication-level rankings, aggregate metrics and sensitivity checks."""
import argparse
from collections import defaultdict
import csv
import gzip
import itertools
import json
from pathlib import Path
import statistics as st
from split import (
    FOLDS,
    WORK,
    REF,
    ROOT,
    base,
    observed,
    papers,
    ppi,
    construct,
    pool_for,
    read,
    write,
)
from score_papers import METHODS, metrics


def summarize(byfold):
    stats = {}
    for method, rows in byfold.items():
        avg = {k: st.mean(r[k] for r in rows) for k in rows[0]}
        avg["std"] = {k: st.stdev(r[k] for r in rows) for k in rows[0]}
        stats[method] = avg
    return stats


def comparison(grouped):
    out = []
    for key, rows in grouped.items():
        n = sum(r["h"] for r in rows)
        a = summarize({key: rows})[key]
        out.append(
            dict(
                model=key,
                targets=n,
                AP=a["ap"],
                AUC=a["auc"],
                hits100=a["k100"],
                sd100=a["std"]["k100"],
                total_hits100=sum(r["k100"] for r in rows),
                macro_recall100=st.mean(r["k100"] / r["h"] for r in rows),
                pooled_recall100=sum(r["k100"] for r in rows) / n,
            )
        )
    return sorted(out, key=lambda r: -r["AP"])


def evaluate(src, dest):
    dest.mkdir(parents=True, exist_ok=True)
    choices = [float(r["go_pct"]) for r in read(src / "selection.csv")]
    study = defaultdict(set)
    for r in ppi:
        study[r["a"], r["b"]].add(r["pmid"])
    excluded = {pair for pair, support in study.items() if support == {"37968396"}}
    assert len(excluded) == 153
    metadata = []
    rows = []
    rankrows = []
    all_hits = set()
    grouped = defaultdict(list)
    subset = defaultdict(list)
    study_hits = defaultdict(float)
    with gzip.open(src / "scores.csv.gz", "rt", newline="") as fp:
        reader = csv.DictReader(fp)
        assert reader.fieldnames == ["fold", "a", "b", *METHODS]
        for j, group in itertools.groupby(reader, lambda r: int(r["fold"])):
            data = list(group)
            graph = construct([j])
            pool = pool_for(graph)
            hits = observed[j] & pool
            assert len(data) == len(pool) and {(r["a"], r["b"]) for r in data} == pool
            assert not hits & all_hits and len(pool - hits) == 8679
            all_hits |= hits
            count = sum(len(p) - 2 for p in graph["p"])
            metadata.append(
                dict(
                    papers=len(papers[j]),
                    train=len(graph["e"]),
                    hidden=len(hits),
                    overlap=len(observed[j] - pool),
                    annotations=count,
                    removed=2031 - count,
                )
            )
            ranked = {}
            for m in METHODS:
                vals = {(r["a"], r["b"]): float(r[m]) for r in data}
                result, ranks = metrics(vals, pool, hits)
                ranked[m] = ranks
                del result["curve"]
                rows.append(
                    dict(
                        fold=j,
                        model=m,
                        N=result["n"],
                        hits=result["h"],
                        AUC=result["auc"],
                        AP=result["ap"],
                        **{f"top{k}": result[f"k{k}"] for k in (20, 50, 100, 500)},
                    )
                )
                grouped[m].append(result)
                # Attribute the original shortlist hits without promoting any new pair.
                if hits & excluded:
                    assert excluded <= hits
                    study_hits[m] += metrics(vals, pool, excluded)[0]["k100"]
                # Keep training and fitted weights fixed. Only change the eligible pool.
                restricted = (
                    metrics(vals, pool - excluded, hits - excluded)[0]
                    if hits & excluded
                    else result.copy()
                )
                restricted.pop("curve", None)
                subset[m].append(restricted)
            for pair in sorted(hits):
                rankrows.append(
                    dict(
                        fold=j,
                        a=pair[0],
                        b=pair[1],
                        pmids="|".join(sorted(study[pair])),
                        **{k: r[pair] for k, r in ranked.items()},
                    )
                )
    assert len(all_hits) == 391 and len(metadata) == 5
    write(dest / "fold_metrics.csv", rows)
    write(dest / "fold_ranks.csv", rankrows)
    write(dest / "groups.csv", [dict(fold=i, **r) for i, r in enumerate(metadata)])
    main = comparison(grouped)
    write(dest / "summary.csv", main)
    write(dest / "without_37968396.csv", comparison(subset))
    write(
        dest / "study_hits.csv",
        [
            dict(
                model=r["model"],
                total_hits100=r["total_hits100"],
                only_37968396=study_hits[r["model"]],
                other_targets=r["total_hits100"] - study_hits[r["model"]],
            )
            for r in main
        ],
    )
    grouped.pop("FullGO")
    report = dict(
        stats=summarize(grouped), byfold=grouped, selected=choices, meta=metadata
    )
    (dest / "paper.json").write_text(
        json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n"
    )
    for r in main:
        print(
            r["model"],
            *(
                round(r[k], 5)
                for k in ("AP", "AUC", "hits100", "macro_recall100", "pooled_recall100")
            ),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached", action="store_true")
    args = parser.parse_args()
    if args.cached:
        output = WORK / "replay"
        evaluate(REF, output)
        for name in [
            "fold_metrics.csv",
            "fold_ranks.csv",
            "groups.csv",
            "summary.csv",
            "without_37968396.csv",
            "study_hits.csv",
            "paper.json",
        ]:
            assert (output / name).read_bytes() == (REF / name).read_bytes(), name
    else:
        evaluate(WORK, WORK)
