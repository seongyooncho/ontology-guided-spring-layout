"""Score frozen coordinates against later reports, never using future evidence in the layout."""
import statistics as st, math, itertools as it, collections as co, csv, json
from pathlib import Path


def load(k):
    return json.loads(Path(k + ".json").read_text())


def dump(k, data):
    Path(k + ".json").write_text(json.dumps(data, separators=(",", ":")))


def write(file, rows):
    with open(file + ".csv", "w", newline="") as f:
        csv.writer(f).writerows(rows)


def key(a, b):
    return tuple(sorted((a, b)))


D = load("historical")
G = {n: set(ts) for n, id, *ts in D["p"]}
P = {i: pa for i, n, c, *pa in D["terms"]}


def close(ts):
    s = set(ts)
    while True:
        t = s.union(*(P[k] for k in s))
        if t == s:
            return s
        s = t


A = {n: close(ts) for n, ts in G.items()}
B = {a: set() for a in G}
old = set()
for a, b, c in D["e"]:
    B[a].add(b)
    B[b].add(a)
    old.add(key(a, b))
allpairs = set(it.combinations(sorted(G), 2))
db = co.defaultdict(list)
for a, b, y, m, pmid, h, author in list(csv.reader(open("followup.csv")))[1:]:
    db[a, b].append((2006 if pmid in {"17085444", "17178718"} else int(y), m, pmid, h))
back = {k for k, v in db.items() if min(x[0] for x in v) <= 2006} - old
pool = allpairs - old - back
target = pool & set(db)
year = {k: min(v[0] for v in db[k]) for k in target}
pm = {k: sorted(set(v[2] for v in db[k])) for k in target}
assert (len(pool), len(target), len(back)) == (9083, 410, 55)
methods = {
    "Two-hybrid",
    "Reconstituted Complex",
    "Co-crystal Structure",
    "PCA",
    "FRET",
    "Far Western",
    "Protein-peptide",
    "Cross-Linking-MS (XL-MS)",
}
labels = {
    "All": target,
    "Multiple": {k for k in target if len(pm[k]) > 1},
    "Low": {k for k in target if any(t[3] == "Low Throughput" for t in db[k])},
    "Pair": {k for k in target if any(t[1] in methods for t in db[k])},
}
labels["Independent"] = {k for k in target if set(pm[k]) - {"37968396"}}
for a, b in [(2007, 2012), (2013, 2019), (2020, 2026)]:
    labels[str(a) + "–" + str(b)] = {k for k in target if a <= year[k] <= b}


def metrics(cost, pool, hit, detail=False):
    ks = sorted(set(pool) & cost.keys())
    ks.sort(key=cost.get)
    n = len(ks)
    h = len(hit.intersection(ks))
    assert 0 < h < n
    curve = [[0, 0]]
    rank = {}
    i = y = 0
    while i < n:
        j = i + 1
        while j < n and cost[ks[i]] == cost[ks[j]]:
            j += 1
        y += sum(k in hit for k in ks[i:j])
        for k in ks[i:j]:
            rank[k] = (i + 1 + j) / 2
        curve.append([j, y])
        i = j
    auc = 1 - (sum(rank[k] for k in hit if k in rank) - h * (h + 1) / 2) / (h * (n - h))

    def yk(K):
        for (a, b), (x, y) in zip(curve, curve[1:]):
            if x >= K:
                return b + (y - b) * (K - a) / (x - a)
        return h

    r = dict(
        n=n,
        h=h,
        auc=auc,
        top20=yk(20),
        top50=yk(50),
        top100=yk(100),
        top500=yk(500),
        decile=yk(n // 10),
    )
    if detail:
        r["curve"] = [
            [x, yk(x)]
            for x in sorted({0, 10, 20, 50, 100, 200, 500, n, *range(0, n, 50)})
            if x <= n
        ]
        return r, rank
    return r


def jacc(x, y):
    return 1 - len(x & y) / len(x | y) if x | y else 1


cost = {}
runs = co.defaultdict(list)
local = co.defaultdict(list)
loclog = [
    [
        "draw",
        "model",
        "p1",
        "p2",
        "p3",
        "p4",
        "a",
        "b",
        "raw",
        "relative",
        "old",
        "backfill",
        "later",
        "go_count",
    ]
]
for i in range(4):
    meta = load("meta" + str(i))
    with open("positions" + str(i)) as f:
        for j, ((mode, names, edges, ng), line) in enumerate(zip(meta, f, strict=True)):
            v = list(map(float, line.split()))
            assert len(v) == len(names) * 3 and all(map(math.isfinite, v))
            coords = dict(zip(names, zip(*[iter(v)] * 3)))
            raw = {
                (a, b): math.dist(coords[a], coords[b])
                for a, b in it.combinations(names, 2)
            }
            d = max(raw.values())
            if len(names) == 4:
                for a in edges[0]:
                    for b in edges[1]:
                        k = key(a, b)
                        local[mode].append((k, raw[k], raw[k] / d))
                        loclog.append(
                            [
                                (4 * j + i - 128) // 3,
                                mode,
                                *edges[0],
                                *edges[1],
                                *k,
                                raw[k],
                                raw[k] / d,
                                int(k in old),
                                int(k in back),
                                int(k in target),
                                ng,
                            ]
                        )
            else:
                runs[mode].append({k: x / d for k, x in raw.items()})
write("local", loclog)
for mode, rs in runs.items():
    assert len(rs) == 32
    cost[mode] = {k: st.mean(r[k] for r in rs) for k in allpairs}
cost["Common"] = {k: -len(B[k[0]] & B[k[1]]) for k in allpairs}
cost["Degree"] = {k: -len(B[k[0]]) * len(B[k[1]]) for k in allpairs}
cost["GO"] = {(a, b): jacc(G[a], G[b]) for a, b in allpairs}
cost["Ancestors"] = {(a, b): jacc(A[a], A[b]) for a, b in allpairs}
localStats = {}
for m, obs in local.items():
    assert len(obs) == 16000
    for ix, s in [(1, "Raw"), (2, "")]:
        v = co.defaultdict(list)
        for t in obs:
            v[t[0]].append(t[ix])
        cost[m + s] = {k: st.mean(d) for k, d in v.items()}
        yes = [t[ix] for t in obs if t[0] in old]
        no = [t[ix] for t in obs if t[0] not in old]
        localStats[m + s] = dict(
            known=len(yes),
            unlisted=len(no),
            d1=st.mean(yes),
            d2=st.mean(no),
            n=len(v),
            diam=st.mean(x[2] > 0.999999 for x in obs),
        )
        print(m + s, localStats[m + s])
globalModes = list(cost)[:8]
localModes = list(cost)[8:]
print(globalModes, localModes)
rows = [
    [
        "sample",
        "model",
        "set",
        "candidates",
        "targets",
        "rank_auc",
        "hits20",
        "hits50",
        "hits100",
        "hits500",
        "hits_top10pct",
    ]
]
report = {}
ranks = {}
for scope, u, models in [
    ("Full", pool, globalModes),
    ("Local", pool & cost["Local"].keys(), list(cost)),
    ("Connected", pool & {k for k in pool if B[k[0]] and B[k[1]]}, globalModes),
    ("Unfiltered", allpairs - old, globalModes),
    ("Cold", pool - {k for k in pool if B[k[0]] and B[k[1]]}, globalModes),
    ("NoShared", pool & {k for k in pool if not B[k[0]] & B[k[1]]}, globalModes),
]:
    report[scope] = {}
    for lab, yes in labels.items():
        if not u.intersection(yes):
            continue
        # Other later hits are omitted for subset comparisons. They are never designated negatives.
        sub = u - (target - yes)
        report[scope][lab] = {}
        for m in models:
            r, rank = metrics(cost[m], sub, yes, True)
            rows.append([scope, m, lab, *list(r.values())[:-1]])
            if lab == "All":
                ranks[scope, m] = rank
            if lab == "All" and scope in ["Full", "Local"]:
                print(
                    scope,
                    m,
                    r["n"],
                    r["h"],
                    round(r["auc"], 4),
                    round(r["top100"], 2),
                    round(r["decile"], 1),
                )
            if scope == "Full" and m in runs and lab == "All":
                seed = [metrics(run, sub, yes)["auc"] for run in runs[m]]
                r["seed"] = [min(seed), st.median(seed), max(seed)]
            report[scope][lab][m] = r
write("summary", rows)
write(
    "seed_tests",
    [["model", "index", "auc", "top100"]]
    + [
        [m, i, r["auc"], r["top100"]]
        for m, rs in runs.items()
        for i, run in enumerate(rs)
        for r in [metrics(run, pool, target)]
    ],
)
write(
    "backfill",
    [["a", "b", "earliest_year"]]
    + [[*k, min(z[0] for z in db[k])] for k in sorted(back)],
)
write(
    "candidates",
    [
        [
            "a",
            "b",
            "first_year",
            "pmids",
            "methods",
            *globalModes,
            *[m + "_rank" for m in globalModes],
            *[m + "_local_rank" for m in globalModes + localModes],
        ]
    ]
    + [
        [
            *k,
            year.get(k, ""),
            "|".join(pm.get(k, [])),
            "|".join(sorted(set(x[1] for x in db.get(k, [])))),
            *[cost[m][k] for m in globalModes],
            *[ranks["Full", m][k] for m in globalModes],
            *[ranks["Local", m].get(k, "") for m in globalModes + localModes],
        ]
        for k in sorted(pool, key=cost["Mobile"].get)
    ],
)
examples = [
    [
        *k,
        year[k],
        min(db[k])[2],
        len(pm[k]),
        min(db[k])[1],
        *[ranks["Full", m][k] for m in globalModes],
        *[int(k in h) for h in labels.values()],
    ]
    for k in sorted(target, key=cost["Mobile"].get)
]
import random

rng = random.Random(2006)
raws = loclog[1:]
sample = [
    ["draw", "p1", "p2", "p3", "p4", "a", "b", "known", "raw", "relative", "cube"]
]
dist = {}
for known in [1, 0]:
    options = [r for r in raws if r[1] == "Local" and r[10] == known]
    selected = rng.sample(options, 3200)
    sample.extend(
        [[r[0], *r[2:8], known, *r[8:10], r[8] / math.sqrt(3)] for r in selected]
    )
    vals = [r[8] for r in selected]
    hist = co.Counter(min(30, int(d / 0.04)) for d in vals)
    dist[known] = {
        "mean": st.mean(vals),
        "sd": st.stdev(vals),
        "rel": st.mean(r[9] for r in selected),
        "cube": st.mean(vals) / math.sqrt(3),
        "hist": [hist[i] for i in range(31)],
        "distinct": len({tuple(r[6:8]) for r in selected}),
    }
write("balanced", sample)
print(dist)
write(
    "frozen_ranks",
    [["a", "b", "pre2007_or_backfill", "later", *[m + "_rank" for m in globalModes]]]
    + [
        [
            *k,
            int(k in back),
            int(k in target),
            *[ranks["Unfiltered", m][k] for m in globalModes],
        ]
        for k in sorted(allpairs - old, key=cost["Mobile"].get)
    ],
)
print("paper 2023 only", sum(pm[k] == ["37968396"] for k in target))
print(
    "early",
    [
        (k, ranks["Full", "Mobile"][k])
        for k in target
        if ranks["Full", "Mobile"][k] <= 8
    ],
)
dump(
    "results",
    dict(
        dist=dist,
        report=report,
        local=localStats,
        examples=examples,
        modes=globalModes,
        labels=list(labels),
    ),
)
print("examples", examples[:3])
