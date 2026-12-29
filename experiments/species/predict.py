"""Run compiled scorers against exactly the same query files."""
import argparse, os, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from prepare import WD, SPECIES


def run_model(job):
    mode, d = job
    binary = {"neural": "neural64", "struct": "structural"}[mode]
    inp = d / "eval.bin"
    path = d / f"{mode}.bin"
    t = time.monotonic()
    with (d / f"{mode}.log").open("w") as out:
        subprocess.run(
            [WD / binary, d / "train.txt", d / "go.txt", inp, path],
            stderr=out,
            stdout=out,
            check=True,
        )
    assert path.stat().st_size == (inp.stat().st_size // 8) * (
        12 if mode == "neural" else 20
    )
    print(mode, d.parent.name, d.name, round(time.monotonic() - t, 2), flush=True)


def batch(model, panels, jobs):
    tasks = [
        (model, WD / s / f"r{r}_{j}{j}")
        for s in panels
        for r in range(3)
        for j in range(5)
    ]
    with ThreadPoolExecutor(max_workers=jobs) as p:
        list(p.map(run_model, tasks))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("model", choices=["neural", "struct"])
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--panels", nargs="+", choices=SPECIES, default=SPECIES)
    args = p.parse_args()
    batch(args.model, args.panels, args.jobs)
