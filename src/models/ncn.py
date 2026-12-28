"""Score every unordered pair in a training graph with Neural Common Neighbor (ICLR 2024)."""
import argparse
import csv
from itertools import combinations
import json
from pathlib import Path
import subprocess
import tempfile


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("graph", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    data = json.loads(args.graph.read_text(encoding="utf-8"))
    names = sorted(v[0] for v in data["p"])
    ids = {v: i for i, v in enumerate(names)}
    if len(ids) != len(names):
        raise ValueError("Duplicate node")
    edges = sorted(
        {tuple(sorted((ids[v[0]], ids[v[1]]))) for v in data["e"] if v[0] != v[1]}
    )
    if len(edges) < 2 or len(edges) >= len(names) * (len(names) - 1) // 2:
        raise ValueError("NCN requires at least two links and at least one nonedge")
    text = f"{len(names)} {len(edges)}\n" + "".join(f"{a} {b}\n" for a, b in edges)
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "ncn"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        scores = subprocess.run([str(exe)], input=text, capture_output=True, text=True)
        if scores.returncode:
            raise RuntimeError(scores.stderr)
    with args.output.open("w", encoding="utf-8", newline="") as f:
        out = csv.writer(f)
        out.writerow(["a", "b", "NCN"])
        for (a, b), v in zip(
            combinations(names, 2), scores.stdout.splitlines(), strict=True
        ):
            if not 0 <= float(v) <= 1:
                raise ArithmeticError(v)
            out.writerow([a, b, v])


if __name__ == "__main__":
    main()
