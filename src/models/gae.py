"""Run two GAE variants on a single historical training snapshot with no label access."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def run(source, output):
    data = json.loads(Path(source).read_text())
    proteins = {n: sorted(set(go)) for n, accession, *go in data["p"]}
    if len(proteins) != len(data["p"]):
        raise ValueError("Duplicate gene names")
    names = sorted(proteins)
    idx = {n: i for i, n in enumerate(names)}
    terms = sorted(set().union(*proteins.values()))
    col = {t: i for i, t in enumerate(terms)}
    edges = sorted(
        {tuple(sorted((idx[u], idx[v]))) for u, v, *_ in data["e"] if u != v}
    )
    n = len(names)
    if not terms or not edges or len(edges) == n * (n - 1) // 2:
        raise ValueError(
            "The training graph must include GO terms, edges and non-edges"
        )
    features = [[len(proteins[g]), *(col[t] for t in proteins[g])] for g in names]
    records = [[n, len(edges), len(terms)], *edges, *features]
    inp = "".join(" ".join(map(str, row)) + "\n" for row in records)
    with TemporaryDirectory(prefix="gae_") as tmp:
        exe = str(Path(tmp) / "gae_solver")
        cxx = [
            "c++",
            "-O3",
            "-ffp-contract=off",
            "-std=c++17",
            str(Path(__file__).with_suffix(".cpp")),
            "-o",
            exe,
        ]
        if sys.platform == "darwin":
            cxx += ["-framework", "Accelerate"]
        subprocess.run(cxx, check=True)
        rows = subprocess.run(
            [exe], input=inp, text=True, stdout=subprocess.PIPE, check=True
        ).stdout.splitlines()
    if len(rows) != n * (n - 1) // 2:
        raise RuntimeError("Unexpected output length")
    with Path(output).open("w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["a", "b", "GAE", "GAE_GO"])
        for row in rows:
            a, b, p, q = row.split()
            if not all(math.isfinite(float(z)) and 0 <= float(z) <= 1 for z in [p, q]):
                raise RuntimeError("Invalid score")
            out.writerow([names[int(a)], names[int(b)], p, q])
    print(
        f"GAE: {n} proteins, {len(terms)} direct GO features, {len(edges)} training links, {len(rows)} pair scores",
        file=sys.stderr,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("snapshot")
    p.add_argument("csv")
    args = p.parse_args()
    run(args.snapshot, args.csv)
