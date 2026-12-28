"""Rank eligible pairs at each cutoff and evaluate subsequent reports."""
import collections as co
import json
from pathlib import Path
import sys

from scorer import cached_scores, csvread, load, metrics, neighbors, scores, write


def main():
    """Score first, then apply the chronological filters and write the reports."""
    summary = [
        [
            "cutoff",
            "filter",
            "model",
            "N",
            "hits",
            "AUC",
            "AP",
            "top20",
            "top50",
            "top100",
            "top500",
        ]
    ]
    out = {}
    for y in ("2006", "2021", "2026"):
        d = load(y)
        if "--cached" in sys.argv:
            predictions, unobserved = cached_scores(y)
            adjacency = neighbors(d)
        else:
            adjacency, predictions, unobserved = scores(y, d)
        # No chronology-dependent filters are available to models.
        past = set()
        for old in ("2006", "2021"):
            if old < y:
                past.update(tuple(r[:2]) for r in load(old)["e"])
        evidence = co.defaultdict(list)
        for a, b, yr, method, pmid, t, author in csvread("ppi2026")[1:]:
            # Two articles dated 2007 in print were online in 2006.
            yr = 2006 if pmid in ("17085444", "17178718") else int(yr)
            evidence[a, b].append((yr, pmid, method, t))
        excluded = unobserved & (
            past | {k for k in evidence if min(evidence[k])[0] <= int(y)}
        )
        pool = unobserved - excluded
        hits = pool & evidence.keys()
        paper = {k: set(v[1] for v in evidence[k]) for k in hits}
        assert len(hits) == {"2006": 410, "2021": 202, "2026": 0}[y]
        cold = {k for k in pool if not adjacency[k[0]] or not adjacency[k[1]]}
        # Each subset is ranked afresh. Frozen retains backfills as uncredited pairs.
        subsets = {
            "All": (pool, hits),
            "Without2023": (pool - {k for k in hits if paper[k] == {"37968396"}}, hits),
            "Cold": (cold, hits),
            "Connected": (pool - cold, hits),
            "Frozen": (unobserved, hits),
            "TwoPapers": (pool - {k for k in hits if len(paper[k]) < 2}, hits),
        }
        report = {}
        ranks = {}
        print(
            y,
            len(unobserved),
            len(excluded),
            len(pool),
            len(hits),
            "single 2023",
            len(pool) - len(subsets["Without2023"][0]),
            "cold",
            len(cold & hits),
        )
        for filt, (keys, yes) in subsets.items():
            report[filt] = {}
            for m, s in predictions.items():
                r, rank = metrics(s, keys, yes)
                if filt == "All":
                    ranks[m] = rank
                if not r:
                    continue
                summary.append([y, filt, m, *list(r.values())[:-1]])
                if filt == "All":
                    print(m, *[round(v, 4) for v in list(r.values())[2:-1]])
                if filt != "All":
                    del r["curve"]
                report[filt][m] = r
        rows = [
            [
                *k,
                min(evidence[k])[0] if k in hits else "",
                min(evidence[k])[1] if k in hits else "",
                len(paper.get(k, [])),
                *[ranks[m][k] for m in ranks],
            ]
            for k in sorted(pool, key=lambda k: (ranks["Mobile"][k], k))
        ]
        write("ranks" + y, [["a", "b", "first_year", "pmid", "papers", *ranks]] + rows)
        write(
            "exclude" + y,
            [["a", "b", "reason"]]
            + [
                [*k, "earlier snapshot" if k in past else "publication year"]
                for k in sorted(excluded)
            ],
        )
        out[y] = dict(
            models=list(ranks),
            report=report,
            n=len(pool),
            hits=len(hits),
            excluded=len(excluded),
            pairs=[r for r in rows if r[2] or y == "2026"],
            edges=len(d["e"]),
            terms=len(d["terms"]),
        )
    Path("benchmark.json").write_text(json.dumps(out, separators=(",", ":")))
    write("summary", summary)


if __name__ == "__main__":
    main()
