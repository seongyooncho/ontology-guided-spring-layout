"""Recreate the five deterministic edge masks in a clean staging directory."""
import csv
import json
import random
from pathlib import Path

data = json.loads(Path("2026.json").read_text())
edges = data.pop("e")
assert len(edges) == len({tuple(e[:2]) for e in edges}) == 1051

order = list(range(len(edges)))
random.Random(1402026).shuffle(order)
with open("fold_assignment.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["a", "b", "test_fold"])
    for j in range(5):
        test = set(order[j::5])
        for i in sorted(test):
            writer.writerow([*edges[i][:2], j])
        train = [e for i, e in enumerate(edges) if i not in test]
        Path(f"f{j}.json").write_text(json.dumps(data | {"e": train}))
