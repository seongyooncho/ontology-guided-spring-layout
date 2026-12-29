"""Fit all inner settings and fixed outer controls. Resume only within an unchanged experiment."""
import itertools, subprocess, sys, time, os, hashlib, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from prepare import WD, SPECIES

STEPS = 100
STARTS = [20061227, 39261107, 11649783]
GRID = [0, 1, 2.5, 5, 10, 25, 50, 100]
BIN = WD / "fit-orbit"


def makejob(folder, mode, init):
    flag, percent = {
        "ppi": ("go", 0),
        "light": ("light", 100),
        "ontology": ("go", 100),
    }.get(mode, ("go", mode))
    net = folder.parent / "empty.txt" if mode == "ontology" else folder / "train.txt"
    terms = folder / (flag + ".txt")
    return [str(BIN), str(net), str(terms), str(percent), str(init), str(STEPS)]


def positions(folder, mode):
    return [folder / f"pos_{mode}_{s}.txt" for s in STARTS]


def one(args):
    folder, mode, init, dest, resume = args
    cmd = makejob(folder, mode, init)
    if resume and dest.is_file() and dest.stat().st_size:
        return
    tmp = dest.with_suffix(".part")
    with tmp.open("wb") as f:
        subprocess.run(cmd, stdout=f, check=True)
    tmp.replace(dest)


def launch(jobs, workers=6, reuse=False):
    offers = [
        (d, m, s, p, reuse) for d, m in jobs for s, p in zip(STARTS, positions(d, m))
    ]
    t = time.monotonic()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i, _ in enumerate(pool.map(one, offers), 1):
            if i % 60 == 0 or i == len(offers):
                print(
                    f"{i}/{len(offers)} layout runs {time.monotonic()-t:.1f}s",
                    flush=True,
                )


def prefit():
    for kind in os.environ.get("PANELS", ",".join(SPECIES)).split(","):
        for r in range(3):
            for i, j in itertools.combinations(range(5), 2):
                d = WD / kind / f"r{r}_{i}{j}"
                for w in GRID:
                    yield d, w
            for i in range(5):
                d = WD / kind / f"r{r}_{i}{i}"
                for w in (0, "light", "ontology"):
                    yield d, w


if __name__ == "__main__":
    launch(prefit(), int(os.getenv("N_JOBS", 6)), "--resume" in sys.argv)
