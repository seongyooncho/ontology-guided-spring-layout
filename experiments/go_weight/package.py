"""Export scores and scenes at the training-selected strengths, before evaluation."""
import csv
import gzip
import json
from run import DATA, WORK, SEEDS, load_graph, subset
from score import predict, write_csv
from network import choose_2026, layout
from temporal import candidates, layouts


def read(name):
    with (WORK / name).open(newline="") as f:
        return list(csv.DictReader(f))


def export():
    base, folds = load_graph()
    selected = {int(r["fold"]): float(r["go_pct"]) for r in read("selection.csv")}
    weights = {r["cutoff"]: float(r["go_pct"]) for r in read("temporal_selection.csv")}
    weights["2026"] = choose_2026()
    assert set(selected) == set(range(5)) and set(weights) == {"2006", "2021", "2026"}
    write_csv(
        WORK / "snapshots.csv", [dict(year=y, go_pct=w) for y, w in weights.items()]
    )
    scenes = {}
    with gzip.GzipFile(
        filename=WORK / "chosen_scores.csv.gz", mode="wb", mtime=0
    ) as output:
        output.write(b"tag,a,b,Mobile\n")

        def save(tag, graph, folder, weight, count):
            genes = [p[0] for p in graph["p"]]
            assert graph == json.loads((folder / "graph.json").read_text())
            vals = predict(genes, candidates(graph), layouts(folder, weight, count))
            for (a, b), v in sorted(vals.items()):
                output.write(f"{tag},{a},{b},{v}\n".encode())
            return vals

        for j, w in selected.items():
            save(f"f{j}", subset(base, folds, j, 100), WORK / f"p100_f{j}", w, SEEDS)
        for year, weight in weights.items():
            layout(year, weight)
            graph = json.loads((DATA / f"snapshots/{year}.json").read_text())
            vals = save(year, graph, WORK / year, weight, 32)
            if year != "2026":
                assert vals == {
                    (r["a"], r["b"]): float(r["Mobile"])
                    for r in read("scores" + year + ".csv")
                }
            scenes[year] = json.loads((WORK / f"scene{year}.json").read_text())
    (WORK / "chosen_scenes.json").write_text(
        json.dumps(scenes, separators=(",", ":")) + "\n"
    )


if __name__ == "__main__":
    export()
