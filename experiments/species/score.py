"""Nested selection, held-out scores and paired paper resampling."""
from functools import lru_cache
import argparse, csv, ctypes as C, gzip, itertools, json, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np

from prepare import WD, SPECIES, ROOT
from layouts import positions, launch, GRID

RESULTS = ROOT / "results/species"
MODELS = [
    "GAE",
    "GAE_GO",
    "NCN",
    "CN",
    "LR",
    "L3N",
    "JaccardGO",
    "Degree",
    "Mobile",
    "PPI",
    "NoIPI",
    "Ontology",
]
TRIALS = range(3)
FOLDS = range(5)
NBOOT = 10000


@lru_cache(maxsize=1)
def library():
    score_rows = C.CDLL(str(WD / "rank.so")).score_rows
    score_rows.restype = None
    score_rows.argtypes = [C.c_int] * 3 + [C.c_void_p] * 4 + [C.c_int, C.c_void_p]

    return score_rows


def normalized(p):
    from scipy.spatial import ConvexHull, distance

    x = np.fromstring(p.read_text(), sep=" ").reshape(-1, 3)
    v = x[ConvexHull(x).vertices]
    diameter = max(
        distance.cdist(v[i : i + 256], v).max() for i in range(0, len(v), 256)
    )
    assert np.isfinite(diameter) and diameter > 0
    return x / diameter


def coords(folder, w):
    return np.stack([normalized(p) for p in positions(folder, w)])


def inputs(d, stem, width):
    meta = np.fromfile(d / (stem + ".meta"), np.uint32).reshape(-1, 4)
    q = np.fromfile(d / (stem + ".bin"), np.uint32).reshape(len(meta), width, 2)
    assert np.all(meta[:, 3] <= 32)
    return meta, q


def rank(meta, q, xyz=None, logits=None, cols=1):
    assert len(q) == len(meta) and (xyz is None) != (logits is None)
    if xyz is not None:
        assert (
            xyz.shape[0] == 3
            and xyz.shape[2] == 3
            and xyz.flags.c_contiguous
            and xyz.dtype == np.float64
        )
        assert not q.size or q.max() < xyz.shape[1]
    if logits is not None:
        assert (
            logits.dtype == np.float32
            and logits.size == cols * q.size // 2
            and logits.flags.c_contiguous
            and np.isfinite(logits).all()
        )
    out = np.zeros((len(q), cols, 3))
    library()(
        len(q),
        q.shape[1],
        cols,
        q.ctypes.data,
        meta.ctypes.data,
        None if logits is None else logits.ctypes.data,
        None if xyz is None else xyz.ctypes.data,
        0 if xyz is None else xyz.shape[1],
        out.ctypes.data,
    )
    return out


def macro(meta, scores, mask):
    # Both endpoint queries for a single edge sit together. Drop missing directions before averaging.
    assert np.array_equal(meta[::2, :3], meta[1::2, :3][:, [0, 2, 1]])
    count = mask.reshape(-1, 2).sum(1)
    use = count > 0
    v = (
        np.where(mask[:, None], scores, 0)
        .reshape(len(meta) // 2, 2, scores.shape[1])
        .sum(1)[use]
        / count[use, None]
    )
    p, idx, n = np.unique(meta[::2, 0][use], return_inverse=True, return_counts=True)
    values = np.zeros((len(p), scores.shape[1]))
    np.add.at(values, idx, v)
    return p, values / n[:, None]


def folder(s, r, i, j):
    return WD / s / f"r{r}_{min(i,j)}{max(i,j)}"


def inner(task):
    s, r, i, j = task
    d = folder(s, r, i, j)
    cases = [inputs(d, f"val{outer}", 33) for outer in (i, j)]
    scores = [np.empty((len(m), len(GRID))) for m, q in cases]
    for k, w in enumerate(GRID):
        x = coords(d, w)
        for t, (m, q) in enumerate(cases):
            scores[t][:, k] = rank(m, q, x)[:, 0, 0]
    return {
        (r, outer, val): macro(m, score, m[:, 3] > 0)
        for (outer, val), (m, q), score in zip([(i, j), (j, i)], cases, scores)
    }


def tune(workers):
    jobs = []
    for s in SPECIES:
        now = time.monotonic()
        path = RESULTS / s
        path.mkdir(exist_ok=True, parents=True)
        parts = {}
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for data in pool.map(
                inner,
                [
                    (s, r, i, j)
                    for r in TRIALS
                    for i, j in itertools.combinations(FOLDS, 2)
                ],
            ):
                parts.update(data)
        chosen = []
        with (path / "selection.csv").open("w", newline="") as f, (
            path / "inner.csv"
        ).open("w", newline="") as g:
            a, b = csv.writer(f, lineterminator="\n"), csv.writer(
                g, lineterminator="\n"
            )
            header = [f"w{w}" for w in GRID]
            a.writerow(["trial", "outer", "papers", "percent"] + header)
            b.writerow(["trial", "outer", "validation", "papers"] + header)
            for r in TRIALS:
                for i in FOLDS:
                    pmids = []
                    rows = []
                    for j in FOLDS:
                        if j == i:
                            continue
                        p, x = parts[r, i, j]
                        pmids.extend(p)
                        rows.extend(x)
                        b.writerow(
                            [r, i, j, len(p)]
                            + (list(x.mean(0)) if len(p) else [""] * len(GRID))
                        )
                    assert len(rows) == len(set(pmids)) > 0
                    means = np.mean(rows, axis=0)
                    winner = GRID[np.argmax(means)]
                    a.writerow([r, i, len(rows), winner] + list(means))
                    chosen.append(winner)
                    if winner:
                        jobs.append((folder(s, r, i, i), winner))
        print(s, chosen, round(time.monotonic() - now, 2), flush=True)
    if jobs:
        launch(jobs, workers=workers)


def fitted(job):
    d, w = job
    meta, q = inputs(d, "eval", 132)
    scores = []
    for stem, ncols in [("neural", 3), ("struct", 5)]:
        a = np.fromfile(d / (stem + ".bin"), np.float32)
        scores.append(rank(meta, q, logits=a, cols=ncols))
    for setting in [w, 0, "light", "ontology"]:
        scores.append(rank(meta, q, coords(d, setting)))
    result = np.concatenate(scores, axis=1)
    assert result.shape == (len(meta), len(MODELS), 3)
    assert np.isfinite(result[meta[:, 3] > 0]).all()
    assert np.isfinite(result[:, :, 1:]).all()
    # Positive degree product is equivalent to having observed training links at both ends.
    warm = np.memmap(d / "struct.bin", np.float32, "r").reshape(-1, 132, 5)[:, 0, 4] > 0
    assert np.array_equal(warm[::2], warm[1::2])
    return np.column_stack([meta, warm]), result


def bootstrap(papers):
    rng = np.random.default_rng(20061227)
    n = len(papers)
    means = []
    for t in range(0, NBOOT, 64):
        k = min(64, NBOOT - t)
        choices = rng.integers(n, size=(k, n)) + np.arange(k)[:, None] * n
        counts = np.bincount(choices.ravel(), minlength=k * n).reshape(k, n)
        means.append(np.einsum("ij,jk->ik", counts, papers) / n)
    dist = np.vstack(means)
    ours = MODELS.index("Mobile")
    return np.percentile(dist, [2.5, 97.5], axis=0), np.percentile(
        dist[:, [ours]] - dist, [2.5, 97.5], axis=0
    )


def direction_ids(m):
    return m[:, 1].astype(np.uint64) * 65536 + m[:, 2]


def evaluate_panel(s, workers):
    path = RESULTS / s
    data = json.loads((WD / s / "panel.json").read_text())
    with (path / "selection.csv").open() as f:
        choices = {
            (int(row["trial"]), int(row["outer"])): json.loads(row["percent"])
            for row in csv.DictReader(f)
        }
    data["weights"] = [[choices[r, i] for i in FOLDS] for r in TRIALS]
    trials = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for r in TRIALS:
            jobs = [(folder(s, r, i, i), choices[r, i]) for i in FOLDS]
            m, a = [np.concatenate(rows) for rows in zip(*pool.map(fitted, jobs))]
            order = np.argsort(direction_ids(m[::2]))
            idx = np.column_stack([2 * order, 2 * order + 1]).ravel()
            trials.append((m[idx], a[idx]))
            if r:
                assert np.array_equal(trials[0][0][:, :3], trials[r][0][:, :3])
            print(s, "scored", r, flush=True)
    valid = np.logical_and.reduce([m[:, 3] > 0 for m, a in trials])
    warm = valid & np.logical_and.reduce([m[:, 4] > 0 for m, a in trials])
    data["warm_pairs"] = int(warm.reshape(-1, 2).any(1).sum())
    data.update(
        sample=len(valid) // 2,
        matched_dirs=int(valid.sum()),
        matched_pairs=int(valid.reshape(-1, 2).any(1).sum()),
    )
    with gzip.open(path / "per_paper.csv.gz", "wt", newline="") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(
            [
                "trial",
                "pmid",
                "model",
                "matched",
                "all_partners",
                "top5",
                "matched_both_seen",
            ]
        )
        for r, (meta, scores) in enumerate(trials):
            pmids, matched = macro(meta, scores[:, :, 0], valid)
            seen_pub, seen_scores = macro(meta, scores[:, :, 0], warm)
            pubs, other = macro(
                meta, scores[:, :, 1:].reshape(len(meta), -1), np.ones(len(meta), bool)
            )
            assert len(pubs) == data["test_papers"]
            values = other.reshape(len(pubs), len(MODELS), 2)
            ok = np.isin(pubs, pmids)
            mat = np.zeros((len(pubs), len(MODELS)))
            mat[ok] = matched
            seen = np.isin(pubs, seen_pub)
            both = np.zeros_like(mat)
            both[seen] = seen_scores
            for j, pub in enumerate(pubs):
                for k, name in enumerate(MODELS):
                    wr.writerow(
                        [
                            r,
                            pub,
                            name,
                            mat[j, k] if ok[j] else "",
                            *values[j, k],
                            both[j, k] if seen[j] else "",
                        ]
                    )
    return data


def summarize(s, data):
    # Recompute all reported metrics from the compressed paper-level table.
    path = RESULTS / s
    with gzip.open(path / "per_paper.csv.gz", "rt") as f:
        rd = csv.reader(f)
        next(rd)
        triples = []
        pubs = []
        for i, (r, pub, name, m, u, t, w) in enumerate(rd):
            assert MODELS[i % len(MODELS)] == name
            if not i % len(MODELS):
                pubs.append((int(r), int(pub)))
            assert pubs[-1] == (int(r), int(pub))
            triples.append([float(m or "nan"), float(u), float(t), float(w or "nan")])
    p = np.array(pubs).reshape(3, -1, 2)
    assert np.all(p[:, :, 0] == np.arange(3)[:, None]) and np.all(
        p[:, :, 1] == p[0, :, 1]
    )
    table = np.array(triples).reshape(3, len(p[0]), len(MODELS), 4)
    support = np.isfinite(table[0, :, 0, 0])
    assert (np.isfinite(table[:, :, :, 0]) == support[None, :, None]).all()
    assert np.all((table[np.isfinite(table)] >= 0) & (table[np.isfinite(table)] <= 1))
    mat = table[:, :, :, 0][:, support, :]
    assert mat.shape == (3, int(support.sum()), len(MODELS))
    data["matched_papers"] = int(support.sum())
    avg = mat.mean(0)
    (low, high), (gl, gh) = bootstrap(avg)
    y = avg.mean(0)
    u, t = table[:, :, :, 1:3].mean((0, 1)).T
    seen = np.isfinite(table[0, :, 0, 3])
    assert (np.isfinite(table[:, :, :, 3]) == seen[None, :, None]).all()
    data["warm_papers"] = int(seen.sum())
    w = table[:, :, :, 3][:, seen, :].mean((0, 1))
    data["models"] = {}
    for k, name in enumerate(MODELS):
        data["models"][name] = dict(
            matched=y[k],
            low=low[k],
            high=high[k],
            all_partners=u[k],
            top5=t[k],
            seeds=mat[:, :, k].mean(1).tolist(),
            gap=y[MODELS.index("Mobile")] - y[k],
            glow=gl[k],
            ghigh=gh[k],
            warm=w[k],
        )
    print(
        s,
        "targets",
        data["sample"],
        "matched",
        data["matched_dirs"],
        data["matched_papers"],
        flush=True,
    )
    for k in np.argsort(-y):
        print(MODELS[k], *(round(v[k], 5) for v in (y, low, high, u, t, gl, gh)))
    return data


def render(report):
    js = json.dumps(report, allow_nan=False, separators=(",", ":"))
    source = (ROOT / "web/species.html").read_text()
    assert source.count("__REPORT__") == 1
    (ROOT / "docs/species.html").write_text(source.replace("__REPORT__", js))
    (RESULTS / "report.json").write_text(
        json.dumps(report, allow_nan=False, indent=2) + "\n"
    )
    with (RESULTS / "summary.csv").open("w", newline="") as f:
        wr = csv.writer(f, lineterminator="\n")
        cols = [
            "matched",
            "low",
            "high",
            "all_partners",
            "top5",
            "gap",
            "glow",
            "ghigh",
            "warm",
        ]
        wr.writerow(
            ["species", "model"] + cols + ["seed1402026", "seed1402027", "seed1402028"]
        )
        for s, d in report.items():
            for name, v in d["models"].items():
                wr.writerow([s, name] + [v[key] for key in cols] + v["seeds"])


def evaluate(workers):
    report = {}
    for s in SPECIES:
        data = evaluate_panel(s, workers)
        (RESULTS / s / "coverage.json").write_text(json.dumps(data, indent=2) + "\n")
        report[s] = summarize(s, data)
    render(report)


def replay(workers):
    report = {}
    for s in SPECIES:
        path = RESULTS / s
        data = json.loads((path / "coverage.json").read_text())
        with (path / "selection.csv").open() as f:
            for row in csv.DictReader(f):
                scores = [float(row[f"w{w}"]) for w in GRID]
                assert (
                    data["weights"][int(row["trial"])][int(row["outer"])]
                    == float(row["percent"])
                    == GRID[np.argmax(scores)]
                )
        report[s] = summarize(s, data)
    render(report)


def cli():
    p = argparse.ArgumentParser()
    p.add_argument("action", choices=["tune", "evaluate", "replay"])
    p.add_argument("--jobs", type=int, default=4)
    args = p.parse_args()
    {"tune": tune, "evaluate": evaluate, "replay": replay}[args.action](args.jobs)


if __name__ == "__main__":
    cli()
