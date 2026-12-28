"""Audit the common-neighbor signal on exactly the benchmark's test pools."""
from collections import defaultdict
import csv
from statistics import median


def profile(folder):
    with (folder / "fold_assignment.csv").open(newline="") as f:
        splits = {(r["a"], r["b"]): int(r["test_fold"]) for r in csv.DictReader(f)}
    reports = defaultdict(set)
    with (folder / "ppi2026.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            if r["pmid"]:
                reports[r["a"], r["b"]].add(r["pmid"])

    def sources(a, b):
        return reports[tuple(sorted((a, b)))]

    thresholds = (0, 1, 5, 10, 15, 20)
    grouped = {n: [0, 0] for n in thresholds}
    counts = {True: [], False: []}
    shared_papers = 0
    example = None
    for fold in range(5):
        adj = defaultdict(set)
        for (a, b), j in splits.items():
            if j != fold:
                adj[a].add(b)
                adj[b].add(a)
        with (folder / f"scoresf{fold}.csv").open(newline="") as f:
            for row in csv.DictReader(f):
                a, b = row["a"], row["b"]
                assert b not in adj[a]
                common = adj[a] & adj[b]
                n = len(common)
                assert n == float(row["CN"])
                hit = splits.get((a, b)) == fold
                counts[hit].append(n)
                bucket = grouped[max(k for k in thresholds if n >= k)]
                bucket[0] += hit
                bucket[1] += 1
                # Only a retrospective diagnostic. No paper IDs enter the score.
                if hit and n >= 20:
                    shared = sum(
                        bool(sources(a, b) & sources(a, c) & sources(b, c))
                        for c in common
                    )
                    shared_papers += shared > 0
                    if example is None or n > example[0]:
                        example = n, a, b, fold + 1, shared
    assert len(counts[True]) == 1051 and len(counts[False]) == 5 * 8679
    return grouped, median(counts[True]), median(counts[False]), shared_papers, example


def panel(folder):
    grouped, hit_med, other_med, same, example = profile(folder)
    n, a, b, fold, shared = example
    labels = ("0", "1–4", "5–9", "10–14", "15–19", "20+")
    rows = "".join(
        f"<tr><td>{label}</td><td>{total:,}</td><td>{hits:,}</td>"
        f'<td><span class="cn-bar" style="--amount:{100*hits/total:.3f}%"></span>'
        f"{hits/total:.2%}</td></tr>"
        for label, (hits, total) in zip(labels, grouped.values(), strict=True)
    )
    return f"""<details class="surface cn-note">
<summary>Why does counting common neighbors work so well here?</summary>
<p>Each partner shared by two proteins adds one point. In fold {fold}, the link between <b>{a} and {b}</b> was hidden. They still had {n} shared partners in training. Across the five folds, the median was <b>{hit_med:g}</b> for hidden links and <b>{other_med:g}</b> for unreported pairs.</p>
<div class="scroll"><table aria-label="Common partners across five test folds">
<thead><tr><th>Partners</th><th>Candidates</th><th>Hidden links</th><th>Hit rate</th></tr></thead>
<tbody>{rows}</tbody></table></div>
<p>Among the {grouped[20][0]} hidden links with 20 or more shared partners, {same} had a paper that also reported both links to at least one such partner. For {a} and {b}, that happened for {shared} of their {n} partners. Papers often report groups of related associations, so a random link split can leave strong clues in training.</p>
<p class="small">These are pooled candidate appearances across all five folds, independent of the shortlist. Each hidden link appears once and each unreported pair appears five times. Only training links enter the score. Publication IDs were checked afterward. The test measures recovery of recorded associations, including co-complex evidence. <a href="https://www.nature.com/articles/s41467-019-09177-y" target="_blank" rel="noopener noreferrer">When shared partners can mislead ↗</a></p>
</details>"""
