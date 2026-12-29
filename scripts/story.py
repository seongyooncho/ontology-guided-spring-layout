"""Small, accessible figures for the continuous research note."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LABELS = {"yeast": "Yeast", "human": "Human", "ecoli": "<i>E. coli</i>"}


def historical_figure():
    path = ROOT / "experiments/historical/reference/distances.json"
    source = json.loads(path.read_text())
    t, x = source["thesis"], source["reconstruction"]
    series = [
        ("2006 thesis", "Published distances", t["reported"], t["unlisted"]),
        ("Reconstruction", "Raw distances", x["1"]["mean"], x["0"]["mean"]),
        ("Scale check", "Per-layout diameter", x["1"]["rel"], x["0"]["rel"]),
    ]
    html = []
    for label, description, linked, unlisted in series:
        relative = linked / unlisted
        assert 0 < relative < 1
        html.append(
            f'<div class="distance-row"><div><b>{label}</b><small>{description}</small></div>'
            f'<div class="distance-lines"><div><span class="has-link" style="width:{relative:.4%}"></span>'
            f'<strong>{linked:.3f}</strong></div><div><span></span>{unlisted:.3f}</div></div>'
            f'<div class="effect">{1-relative:.1%}<small>shorter</small></div></div>'
        )
    return "\n".join(html)


def modern_figure(report):
    rows = []
    for key, name in LABELS.items():
        panel = report[key]
        models = panel["models"]
        ours, base = models["Mobile"], models["PPI"]
        score, baseline = ours["matched"], base["matched"]
        assert abs((score - baseline) - base["gap"]) < 1e-10
        assert 0.45 < baseline < score < 0.80
        lo, hi = (baseline - 0.45) / 0.35, (score - 0.45) / 0.35
        rows.append(
            f'<div class="species-row"><div class="sp-name"><b>{name}</b>'
            f'<small>{panel["n"]:,} nodes · {panel["ppi"]:,} links</small></div>'
            f'<div class="sp-track" aria-hidden="true"><i style="left:{lo:.4%};width:{hi-lo:.4%}"></i></div>'
            f'<div class="sp-scores"><span>{baseline:.1%}</span> → <strong>{score:.1%}</strong></div>'
            f'<div class="sp-gain"><b>{100*base["gap"]:+.2f} pp</b>'
            f'<small>{100*base["glow"]:+.2f} to {100*base["ghigh"]:+.2f}</small></div></div>'
        )
    return "\n".join(rows)
