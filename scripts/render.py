"""Render the website and the optional archive from one experiment directory."""
import csv
import json
import math
from pathlib import Path

from scripts.neighbor_profile import panel as neighbor_panel
from scripts.story import historical_figure, modern_figure

PAPERS = {
    "CN": "https://www.cs.cornell.edu/home/kleinber/cikm03-link.pdf#page=5",
    "NCN": "https://proceedings.iclr.cc/paper_files/paper/2024/file/3efb4bdc6bfe13e1ff95b4407c37961d-Paper-Conference.pdf",
    "L3N": "https://pmc.ncbi.nlm.nih.gov/articles/PMC9945744/",
    "GAE": "https://arxiv.org/pdf/1611.07308",
    "LR": "https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2026.1966469/full",
    "PPI": "https://www.cs.ubc.ca/~will/536E/papers/Eades1984.pdf",
    "Mobile": "https://doi.org/10.1117/12.704782",
}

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


def publication_diagnostics(folder):
    """Report matched targets and the influence of the largest paper at fixed K."""

    def rows(name):
        with (folder / name).open(newline="") as src:
            return list(csv.DictReader(src))

    reduced = {r["model"]: float(r["hits100"]) for r in rows("without_37968396.csv")}
    study = {r["model"]: r for r in rows("study_hits.csv")}

    def contribution(model, key):
        return f"{float(study[model][key]):g}"

    common = rows("matched_cn.csv")
    counts = [sum(int(r[k]) >= 20 for r in common) for k in ("links", "papers")]
    auc = {
        r["split"]: float(r["auc"])
        for r in rows("matched_auc.csv")
        if r["model"] == "CN"
    }
    return (
        f'<p><strong>Original top 100 in each fold.</strong> Among the 153 pairs supported only by one paper, NCN recovered {contribution("NCN","only_37968396")} and our layout recovered {contribution("Mobile","only_37968396")}. '
        f'Among the other 238 targets, NCN recovered {contribution("NCN","other_targets")} and our layout recovered {contribution("Mobile","other_targets")}. These counts partition the same five shortlists.</p>'
        "<p><strong>After reranking.</strong> We removed the 153 pairs reported only by "
        '<a href="https://pubmed.ncbi.nlm.nih.gov/37968396/">PMID 37968396</a> from evaluation and ranked the remaining candidates using the same fitted scores. '
        f'Across the 238 remaining targets, mean hits per 100 were {reduced["CN"]:.1f} for common neighbors, '
        f'{reduced["NCN"]:.1f} for NCN, {reduced["Mobile"]:.1f} for our layout and {reduced["PPI"]:.1f} for PPI springs. '
        "This exploratory check leaves every training graph unchanged.</p>"
        "<p><strong>Same 391 targets across both splits.</strong> "
        f"With random links, {counts[0]} targets had at least 20 shared partners. With whole papers, {counts[1]} did. "
        "For each target we compared its score to the same 8,679 unreported pairs in its test fold. "
        f'Giving every target equal weight, the rank AUC for common neighbors changed from {auc["links"]:.3f} to {auc["papers"]:.3f}. '
        "The training graphs still differ between the splits.</p>"
    )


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


def influence_note(balanced):
    with (balanced / "influence.csv").open(newline="") as f:
        r = next(row for row in csv.DictReader(f) if row["model"] == "Mobile")
    return (
        f'When we omitted each of the 83 papers in turn, our matched win rate ranged from {float(r["minimum"]):.1%} to {float(r["maximum"]):.1%}. '
        f'Leaving out the paper with 153 targets gave {float(r["without_37968396"]):.1%}. '
        "We kept the fitted scores fixed. This check measures the influence of each paper on the reported average. A study can still affect training in other folds."
    )


def render(
    folder,
    weights=WEB.parent / "results/go_weight",
    papers=WEB.parent / "results/by_paper",
    balanced=WEB.parent / "results/balanced",
):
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
        "METHODS": template(
            "methods.js", PAPERS=script_value(PAPERS | {"GAE_GO": PAPERS["GAE"]})
        ),
        "REF_STYLE": template("reference.css"),
        "REFERENCES": template("references.html", **PAPERS),
        "YEAR_NOTE": "Select a method to open its paper ↗ or a study control to view its definition ⓘ. "
        "Years identify references. Our 2006 thesis links to the related 2007 SPIE paper. "
        "An asterisk marks a control defined for this comparison.",
    }
    report = json.loads((WEB.parent / "results/species/report.json").read_text())
    main = template(
        "dashboard.html",
        STORY_STYLE=template("story/article.css"),
        HISTORICAL=historical_figure(),
        MODERN=modern_figure(report),
        COMPARISON=template("species.html", REPORT=script_value(report)),
        ORBIT=template("story/orbit.html"),
        PANEL=template("story/panel.html"),
        APP=template(
            "app.js",
            BALANCED=script_value(json.loads((balanced / "balanced.json").read_text())),
            PAPER_CV=script_value(json.loads((papers / "paper.json").read_text())),
        ),
        FOLDS=script_value(cv),
        INFLUENCE=influence_note(balanced),
        SWEEP=script_value(weight_sweep(weights)),
        NEIGHBOR_PROFILE=neighbor_panel(folder),
        PAPER_DETAIL=publication_diagnostics(papers),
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
