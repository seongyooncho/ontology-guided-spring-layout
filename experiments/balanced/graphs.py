"""Generate the same five paper groups under three deterministic assignments."""
import sys, random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments/by_paper"))
import split
import fit

SEEDS = [1402026, 1402027, 1402028]
WORK = ROOT / "build/balanced"
REF = ROOT / "results/balanced"


def assign(seed):
    shuffled = sorted(split.publications, key=int)
    random.Random(seed).shuffle(shuffled)
    split.assignment.clear()
    split.assignment.update({p: i % 5 for i, p in enumerate(shuffled)})
    split.papers[:] = [set(shuffled[i::5]) for i in split.FOLDS]
    split.observed[:] = [
        {(r["a"], r["b"]) for r in split.ppi if r["pmid"] in pmids}
        for pmids in split.papers
    ]
    split.WORK = ROOT / "build/by_paper" if seed == SEEDS[0] else WORK / f"s{seed}"
    fit.WORK = fit.solver.WORK = split.WORK
    fit.solver.BINARY = split.WORK / "layout"
    return split.WORK


if __name__ == "__main__":
    for seed in SEEDS[1:]:
        assign(seed)
        split.initialize()
