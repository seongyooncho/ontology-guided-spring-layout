"""Render the website and the optional archive from one experiment directory."""
import csv
import json
import math
from pathlib import Path

WEB = Path(__file__).resolve().parents[1] / "web"
RELEASES = {
    "2006": ("2006-12-01", "2.0.23"),
    "2021": ("2021-12-15", "4.4.204"),
    "2026": ("2026-01-23", "5.0.264"),
}
MAIN = "Ontology-Guided-Spring-Layout.html"
ARCHIVE = "Ontology-Guided-Spring-Layout-Archive.html"


def script_value(value):
    """Serialize data for a classic script, including HTML passed to an iframe."""
    return json.dumps(value, separators=(",", ":"), allow_nan=False).replace(
        "<", r"\u003c"
    )


def template(name, **parts):
    page = (WEB / name).read_text(encoding="utf-8")
    for key, content in parts.items():
        token = f"__{key}__"
        if page.count(token) != 1:
            raise ValueError(f"Expected one {token} in {name}")
        page = page.replace(token, content)
    return page


def preview(graph, coordinates):
    """Index GO parents in the same depth-first order as the layout solver."""
    proteins = graph["p"]
    indices = {p[0]: i for i, p in enumerate(proteins)}
    terms = {t[0]: t for t in graph["terms"]}
    order = {}

    def visit(term):
        if term not in order:
            for parent in terms[term][3:]:
                visit(parent)
            order[term] = len(proteins) + len(order)

    for _, _, *annotations in proteins:
        for term in annotations:
            visit(term)
    nodes = [
        [*(round(x, 5) for x in coordinates[i : i + 3]), ""]
        for i in range(0, len(coordinates), 3)
    ]
    assert len(nodes) == len(order) + len(proteins)
    tree, orbits = [], {}
    for term, i in order.items():
        x, y, z, _ = nodes[i]
        nodes[i][-1] = terms[term][2]
        # Thin only the overview. The explorer keeps the complete hierarchy.
        if i % 4 == 0:
            tree.extend([i, order[parent]] for parent in terms[term][3:])
        orbits[y] = max(orbits.get(y, 0), math.hypot(x, z))
    selected = [indices["RPN10"], indices["RPT3"]]
    return dict(
        nodes=nodes,
        selected=selected,
        focus=[[i, order[t]] for i in selected for t in proteins[i][2:]],
        tree=tree,
        edges=[[indices[a], indices[b]] for a, b, *_ in graph["e"]],
        orbits=[[y, round(r, 5)] for y, r in sorted(orbits.items())[::2]],
    )


def weight_sweep(directory):
    """Use the separately reproducible GO experiment for the exploratory panel."""
    keys = ("ppi_pct", "go_pct", "links", "ap", "auc", "k100")
    with (directory / "summary.csv").open(newline="") as f:
        rows = [{key: float(row[key]) for key in keys} for row in csv.DictReader(f)]
    assert len(rows) == 32
    assert {(r["ppi_pct"], r["go_pct"]) for r in rows} == {
        (p, w) for p in (10, 25, 50, 100) for w in (0, 1, 2.5, 5, 10, 25, 50, 100)
    }
    return rows


def render(folder, weights=WEB.parent / "results/go_weight"):
    def read(name):
        return json.loads((folder / f"{name}.json").read_text())

    tuning = read("strengths")
    cv = read("folds")
    cv["selected"] = tuning["selected"]
    snapshots = {}
    for year, (go, grid) in RELEASES.items():
        graph = read(year)
        graph.update(
            title="Yeast • " + year,
            weight=tuning["snapshots"][year] / 100,
            note=f"Fixed panel selected from GO:0006511 in 2006. GO release {go}, BioGRID {grid}. "
            "Names follow the original panel. Initial scene shows the first of 32 layouts. "
            f"""GO strength {tuning["snapshots"][year]:g}%. Reset starts a new simulation.""",
        )
        snapshots[year] = graph
    scenes = read("scenes")
    explorer = template(
        "explorer/index.html",
        SAMPLE=script_value(
            json.loads((WEB.parent / "examples/proteasome/network.json").read_text())
        ),
        PHYSICS=template("explorer/layout.js"),
        CONTROLS=template("explorer/controls.js"),
        SNAPSHOTS=script_value(snapshots),
        COORDINATES=script_value(scenes),
    )
    by_year = read("benchmark")
    latest = by_year.pop("2026")
    graph = snapshots["2026"]
    candidates = dict(
        ids={r[0]: r[1] for r in graph["p"]},
        models=latest["models"],
        pairs=[p[:2] + p[5:] for p in latest["pairs"]],
    )
    common = {
        "METHODS": template("methods.js"),
        "REFERENCES": template("references.html"),
        "YEAR_NOTE": "Years refer to the cited methods. Our date comes from the 2006 thesis. "
        "An asterisk marks a control defined for this 2026 comparison.",
    }
    main = template(
        "dashboard.html",
        APP=template("app.js"),
        FOLDS=script_value(cv),
        SWEEP=script_value(weight_sweep(weights)),
        DATA=script_value(candidates),
        FRAME=script_value(explorer),
        THEME=template("main.css"),
        MAP=script_value(preview(graph, scenes["2026"])),
        PREVIEW=template("preview.js"),
        **common,
    )
    for year, entry in by_year.items():
        entry["weight"] = tuning["snapshots"][year]
        for table in entry["report"].values():
            for metrics in table.values():
                metrics.pop("curve", None)
    with (folder / "cross.csv").open(newline="") as source:
        swap = list(csv.reader(source))[1:]
    archive = template(
        "archive/archive-base.html",
        APP=template("archive/archive.js"),
        DATA=script_value(by_year),
        FRAME=script_value(explorer),
        THEME=template("archive/theme.css"),
        SWAP=script_value(swap),
        **common,
    )
    (folder / MAIN).write_text(main, encoding="utf-8")
    (folder / ARCHIVE).write_text(archive, encoding="utf-8")
