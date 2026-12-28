"""Compare the same test positives against the same unlabeled pairs in both splits."""
import argparse
import csv
from collections import defaultdict
import gzip
from statistics import mean, median

from split import ROOT, REF, WORK, FOLDS, pairs, observed, read, write
from score_papers import METHODS, metrics


def compare(source, dest):
    truth = set.union(*observed)
    background = pairs - truth
    selected = {(r["a"], r["b"]) for r in read(source / "fold_ranks.csv")}
    assert len(selected) == 391 and len(background) == 8679 and selected <= truth
    reference = ROOT / "results/reference"
    # The original fixed combined score is in scoresf*. Its tuned value
    # was stored as a separate overlay in the previous release.
    weights = defaultdict(dict)
    with gzip.open(ROOT / "results/go_weight/chosen_scores.csv.gz", "rt") as f:
        for row in csv.DictReader(f):
            if row["tag"].startswith("f"):
                weights[int(row["tag"][1:])][row["a"], row["b"]] = float(row["Mobile"])
    ranked = defaultdict(list)
    with gzip.open(source / "scores.csv.gz", "rt") as f:
        for row in csv.DictReader(f):
            ranked[int(row["fold"])].append(row)
    output = []
    counts = {}
    for kind in ["links", "papers"]:
        values = defaultdict(list)
        cn = {}
        for j in FOLDS:
            if kind == "links":
                with gzip.open(reference / f"scoresf{j}.csv.gz", "rt") as fp:
                    records = list(csv.DictReader(fp))
            else:
                records = ranked[j]
            scores = {(r["a"], r["b"]): r for r in records}
            hits = selected & scores.keys()
            pool = background | hits
            assert pool <= scores.keys()
            for k in hits:
                assert k not in cn
                cn[k] = int(float(scores[k]["CN"]))
            for model in METHODS:
                if kind == "links" and model == "Mobile":
                    raw = weights[j]
                else:
                    key = "Mobile" if kind == "links" and model == "FullGO" else model
                    raw = {k: float(scores[k][key]) for k in pool}
                result = metrics(raw, pool, hits)[0]
                values[model].append((len(hits), result["auc"]))
        assert set(cn) == selected
        counts[kind] = cn
        for method, folds in values.items():
            output.append(
                dict(
                    split=kind,
                    model=method,
                    targets=len(selected),
                    unlabeled=len(background),
                    auc=sum(n * x for n, x in folds) / len(selected),
                )
            )
        print(
            kind,
            "common partners, median",
            median(cn.values()),
            "mean",
            mean(cn.values()),
            "at least 20",
            sum(n >= 20 for n in cn.values()),
        )
    write(dest / "matched_auc.csv", output)
    write(
        dest / "matched_cn.csv",
        [
            dict(a=k[0], b=k[1], **{kind: cn[k] for kind, cn in counts.items()})
            for k in sorted(selected)
        ],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--cached", action="store_true")
    args = p.parse_args()
    dest = WORK / "replay" if args.cached else WORK
    dest.mkdir(exist_ok=True, parents=True)
    compare(REF if args.cached else WORK, dest)
    if args.cached:
        for name in ("matched_auc.csv", "matched_cn.csv"):
            assert (dest / name).read_bytes() == (REF / name).read_bytes()
