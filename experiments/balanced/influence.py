"""Diagnostic influence of one study on fixed out-of-fold matched predictions."""
import argparse
import random
from statistics import mean
from graphs import split, WORK, REF, SEEDS
from score_papers import METHODS


def study_influence(src, dest):
    values = {
        (r["model"], int(r["seed"]), r["pmid"]): float(r["matched"])
        for r in split.read(src / "per_paper.csv")
    }
    papers = sorted({p for m, s, p in values}, key=int)
    assert len(papers) == 83 and "37968396" in papers
    rows = []
    for m in (*METHODS, "Degree"):
        u = {p: mean(values[m, s, p] for s in SEEDS) for p in papers}
        overall = mean(u.values())
        leave = {p: mean(v for pmid, v in u.items() if p != pmid) for p in papers}
        max_change = max(abs(overall - v) for v in leave.values())
        assert max_change <= 1 / len(papers) + 1e-10
        rows.append(
            dict(
                model=m,
                overall=overall,
                without_37968396=leave["37968396"],
                minimum=min(leave.values()),
                maximum=max(leave.values()),
                max_absolute_change=max_change,
            )
        )
    split.write(dest / "influence.csv", rows)
    # Secondary paired comparison with the same paper draws as the primary analysis.
    top = {
        (r["model"], int(r["seed"]), r["pmid"]): float(r["top5"])
        for r in split.read(src / "per_paper.csv")
    }
    rng = random.Random(20061227)
    draws = [rng.choices(range(len(papers)), k=len(papers)) for _ in range(10000)]
    out = []
    for m in (*METHODS, "Degree"):
        if m == "Mobile":
            continue
        delta = [
            mean(top["Mobile", seed, p] - top[m, seed, p] for seed in SEEDS)
            for p in papers
        ]
        sample = sorted(sum(delta[i] for i in draw) / len(papers) for draw in draws)
        out.append(
            dict(reference=m, diff=mean(delta), low=sample[249], high=sample[9749])
        )
    split.write(dest / "top5_comparisons.csv", out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cached", action="store_true")
    cached = parser.parse_args().cached
    src, dest = (REF, WORK / "replay") if cached else (WORK, WORK)
    dest.mkdir(exist_ok=True, parents=True)
    study_influence(src, dest)
    if cached:
        for name in ["influence.csv", "top5_comparisons.csv"]:
            assert (src / name).read_bytes() == (dest / name).read_bytes()
