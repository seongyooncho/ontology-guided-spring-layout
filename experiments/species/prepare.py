"""Map the 2026 annotation release and build publication-disjoint training graphs."""
import sys, argparse, csv, gzip, hashlib, json, random, re, time
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WD = ROOT / "build/species"
SPECIES = ["ecoli", "yeast", "human"]
SEEDS = (1402026, 1402027, 1402028)
GAF = {"ecoli": "ecocyc.gaf.gz", "human": "goa_human.gaf.gz", "yeast": "sgd.gaf.gz"}


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def ontology(path):
    parents = {}
    alt = {}
    for b in path.read_text().split("[Term]")[1:]:
        b = b.split("[Typedef]")[0]
        k = int(b.strip().split()[1][3:])
        parents[k] = list(
            map(int, re.findall(r"^(?:is_a: |relationship: part_of )GO:(\d+)", b, re.M))
        )
        for a in re.findall(r"^alt_id: GO:(\d+)", b, re.M):
            alt[int(a)] = k
    return parents, alt


def annotations(kind, folder, gaf, parents, alt):
    with (folder / "nodes.tsv").open() as f:
        nodes = list(csv.DictReader(f, delimiter="\t"))
    syms = defaultdict(set)
    sysids = defaultdict(set)
    aliases = defaultdict(set)
    for i, r in enumerate(nodes):
        assert i == int(r["id"])
        if r["symbol"] != "-":
            syms[r["symbol"].upper()].add(i)
        if r["systematic"] != "-":
            sysids[r["systematic"].upper()].add(i)
        for x in r["aliases"].split("|"):
            if x != "-":
                aliases[x.upper()].add(i)

    def match(row):
        k = row[2].upper()
        if kind == "yeast":
            direct = set().union(
                *(sysids.get(x, set()) for x in [k] + row[10].upper().split("|"))
            )
            if direct:
                return direct
        return syms.get(k) or sysids.get(k) or aliases.get(k, set())

    byterm = defaultdict(set)
    nrecords = 0
    source = defaultdict(set)
    pm = re.compile(r"PMID:(\d+)")
    with gzip.open(gaf, "rt") as inp:
        for line in inp:
            if line.startswith("!"):
                continue
            r = line.rstrip().split("\t")
            if (
                r[11] != "protein"
                or "NOT" in r[3]
                or r[6] == "ND"
                or int(r[13][:4]) > 2026
            ):
                continue
            ids = match(r)
            if len(ids) != 1:
                continue
            i = next(iter(ids))
            k = int(r[4][3:])
            t = alt.get(k, k)
            if t not in parents:
                continue
            pubs = tuple(sorted(set(map(int, pm.findall(r[5])))))
            source[r[1]].add(i)
            byterm[i, t].add((r[6] == "IPI", pubs))
            nrecords += 1
    return len(nodes), byterm, nrecords, sum(len(x) > 1 for x in source.values())


def write_go(file, parents, links):
    reached = set()

    def visit(t):
        if t not in reached:
            reached.add(t)
            for p in parents[t]:
                visit(p)

    for i, k in links:
        visit(k)
    ids = {t: i for i, t in enumerate(sorted(reached))}
    with file.open("w") as f:
        f.write(f"{len(ids)} {len(links)}\n")
        f.writelines(
            " ".join(map(str, [len(parents[t])] + [ids[p] for p in parents[t]])) + "\n"
            for t in ids
        )
        f.writelines(f"{i} {ids[t]}\n" for i, t in links)
    return len(ids)


def assignment(pmids, seed):
    ids = sorted(map(int, pmids))
    random.Random(seed).shuffle(ids)
    return {p: i % 5 for i, p in enumerate(ids)}


def graphdata(folder):
    ppi = np.loadtxt(folder / "ppi.tsv", skiprows=1, dtype=np.int64)
    a, b, p = ppi.T
    assert np.all(a < b)
    keys = a * 1000000 + b
    start = np.r_[0, np.nonzero(np.diff(keys))[0] + 1]
    freq = np.diff(np.r_[start, len(a)])
    return ppi, start, freq


def run(kind, obo, gaf):
    folder = WD / kind
    parents, alt = ontology(obo)
    n, go, nrec, collisions = annotations(kind, folder, gaf, parents, alt)
    terms = sorted(go)
    ng = write_go(folder / "fullgo.txt", parents, terms)
    ppi, start, freq = graphdata(folder)
    pmids = np.unique(ppi[:, 2])
    single = ppi[start[freq == 1]]
    info = dict(
        species=kind,
        n=n,
        ppi=len(freq),
        papers=len(pmids),
        single=len(single),
        test_papers=len(np.unique(single[:, 2])),
        max_single=max(Counter(single[:, 2]).values()),
        go=len(go),
        terms=ng,
        mapped=len({i for i, t in go}),
        gaf_rows=nrec,
        ambiguous_products=collisions,
        obo_sha256=digest(obo),
        gaf_sha256=digest(gaf),
    )
    info["max_single"] = int(info["max_single"])
    print(info, flush=True)
    (folder / "panel.json").write_text(json.dumps(info, indent=2) + "\n")
    (folder / "empty.txt").write_text(f"{n} 0\n")
    edgebytes = np.array([f"{a} {b}\n".encode() for a, b in ppi[start, :2]])
    for r, seed in enumerate(SEEDS):
        folds = assignment(pmids, seed)
        with (folder / f"folds{r}.tsv").open("w") as f:
            f.writelines(f"{p}\t{folds[p]}\n" for p in pmids)
        mask = np.fromiter((1 << folds[p] for p in ppi[:, 2]), np.int32)
        mask = np.bitwise_or.reduceat(mask, start)
        profiles = []
        for k in terms:
            profiles.append(
                [
                    (ipi, sum(1 << j for j in {folds[p] for p in pubs if p in folds}))
                    for ipi, pubs in go[k]
                ]
            )
        fixed = np.array([any(not s for _, s in x) for x in profiles])
        fixed_noipi = np.array(
            [any(not s and not ipi for ipi, s in x) for x in profiles]
        )
        for i in range(5):
            for j in range(i, 5):
                ch = (1 << i) | (1 << j)
                d = folder / f"r{r}_{i}{j}"
                d.mkdir(parents=True, exist_ok=True)
                take = mask & ~ch != 0
                with (d / "train.txt").open("wb") as f:
                    f.write(f"{n} {int(take.sum())}\n".encode())
                    f.write(b"".join(edgebytes[take]))
                for name, flag, skip in [("go", fixed, False)] + (
                    [("light", fixed_noipi, True)] if j == i else []
                ):
                    use = flag.copy()
                    for idx in np.flatnonzero(~use):
                        use[idx] = any(
                            (not skip or not ipi) and (not (s & ch))
                            for ipi, s in profiles[idx]
                        )
                    write_go(
                        d / (name + ".txt"),
                        parents,
                        [terms[x] for x in np.flatnonzero(use)],
                    )
                (d / "prepared").touch()
        print(kind, seed, "ready", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("species", choices=SPECIES)
    ap.add_argument("obo", type=Path)
    ap.add_argument("gaf", type=Path)
    a = ap.parse_args()
    run(a.species, a.obo, a.gaf)
