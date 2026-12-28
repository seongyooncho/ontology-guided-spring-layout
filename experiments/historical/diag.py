import math, csv, collections as c, json, statistics as st, itertools as it

target = {
    "-".join(sorted(k.split("-")))
    for k in "RPN3-RPN8 RPN6-RPN7 RPN6-RPN11 RPN7-RPN11 RPT1-RPT6 RPN8-RPN10 RPN10-RPN11".split()
}
evidence = c.defaultdict(set)
for row in list(csv.reader(open("training.csv")))[1:]:
    k = "-".join(row[:2])
    if k in target:
        evidence[k].add(row[3])
assert set(evidence) == target
scores = c.defaultdict(lambda: c.defaultdict(list))
for (mode, ps, ks), line in zip(
    json.load(open("diagmeta.json")), open("diagpos"), strict=True
):
    pts = dict(zip(ps, zip(*[iter(map(float, line.split()))] * 3)))
    d = {
        "-".join(sorted((a, b))): math.dist(pts[a], pts[b])
        for a, b in it.combinations(ps, 2)
    }
    for k in ks:
        scores[mode, "raw"][k].append(d[k])
        scores[mode, "diameter"][k].append(d[k] / max(d.values()))
with open("diagnosis.csv", "w") as f:
    w = csv.writer(f)
    w.writerow(
        ["input", "scale", "auc", "n", "hits", "pair", "rank", "pmid_2006_snapshot"]
    )
    for (mode, scale), vals in scores.items():
        rank = sorted(vals, key=lambda k: st.mean(vals[k]))
        yes = target & set(rank)
        auc = 1 - (
            sum(rank.index(k) + 1 for k in yes) - len(yes) * (len(yes) + 1) / 2
        ) / (len(yes) * (len(rank) - len(yes)))
        print(mode, scale, auc)
        for k in sorted(target):
            w.writerow(
                [
                    mode,
                    scale,
                    auc,
                    len(rank),
                    len(yes),
                    k,
                    rank.index(k) + 1 if k in yes else "outside",
                    "|".join(sorted(evidence[k])),
                ]
            )
