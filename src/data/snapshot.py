"""Match a later GO and BioGRID release to the original panel by ORF."""
import json, gzip, sys, csv, zipfile, io, re, collections as co, itertools as it
from pathlib import Path

if len(sys.argv) != 5 or sys.argv[1] not in {"2021", "2026"}:
    raise SystemExit(
        "Usage: snapshot.py {2021,2026} ontology.obo annotations.gaf.gz biogrid-directory"
    )
folder = Path(sys.argv[4])
old = json.load(open("2006.json"))
orf = {r[1]: r[0] for r in old["p"]}


def build(year, obo, gaf):
    par = {}
    names = {}
    ns = {}
    alt = {}
    if obo.name.endswith(".json.gz"):
        doc = json.load(gzip.open(obo, "rt"))["graphs"][0]

        def goid(k):
            return k.split("/")[-1].replace("GO_", "GO:")

        for node in doc["nodes"]:
            k = goid(node["id"])
            names[k] = node.get("lbl", "")
            par[k] = []
        for e in doc["edges"]:
            k, p = goid(e["sub"]), goid(e["obj"])
            if (
                k in names
                and p in names
                and e["pred"].split("/")[-1] in ["is_a", "BFO_0000050"]
            ):
                par[k].append(p)
        ns = {"GO:0005575": "C", "GO:0003674": "F", "GO:0008150": "P"}
    else:
        for block in obo.read_text().split("[Term]")[1:]:
            block = block.split("[Typedef]")[0]
            k = block.strip().split()[1]
            names[k] = block.split("name: ")[1].split("\n")[0]
            ns[k] = dict(
                biological_process="P", cellular_component="C", molecular_function="F"
            ).get(block.split("namespace: ")[1].split("\n")[0])
            par[k] = re.findall(
                r"^(?:is_a: |relationship: part_of )(GO:\d+)", block, re.M
            )
            for aa in re.findall(r"^alt_id: (GO:\d+)", block, re.M):
                alt[aa] = k

    def namespace(k):
        if k not in ns:
            ns[k] = next((namespace(t) for t in par[k] if namespace(t)), None)
        return ns[k]

    ann = co.defaultdict(set)
    terms = set()
    rows = []

    def collect(k):
        if k in terms:
            return
        terms.add(k)
        for t in par[k]:
            collect(t)

    for l in gzip.open(gaf, "rt"):
        if l.startswith("!"):
            continue
        r = l.rstrip().split("\t")
        if "NOT" in r[3] or r[6] == "ND" or int(r[13][:4]) > year:
            continue
        match = set(r[10].split("|") + [r[2]]) & orf.keys()
        if len(match) != 1:
            continue
        k = alt.get(r[4], r[4])
        if k not in par:
            continue
        gene = orf[next(iter(match))]
        ann[gene].add(k)
        collect(k)
        rows.append([gene, k, r[6], r[13], r[5]])
    print("GO", year, len(terms), len(rows), len(ann), set(orf.values()) - set(ann))
    with open("go%d.csv" % year, "w") as f:
        csv.writer(f).writerows(
            [["gene", "go", "evidence", "date", "references"], *rows]
        )
    pp = co.defaultdict(list)
    z = folder / (
        "BIOGRID-ORGANISM-" + ("4.4.204" if year == 2021 else "5.0.264") + ".tab2.zip"
    )
    with zipfile.ZipFile(z) as f:
        (fn,) = [t for t in f.namelist() if "Saccharomyces_cerevisiae" in t]
        for line in io.TextIOWrapper(f.open(fn), encoding="latin1"):
            r = line.rstrip().split("\t")
            if (
                r[5] not in orf
                or r[6] not in orf
                or r[5] == r[6]
                or r[15:17] != ["559292"] * 2
            ):
                continue
            if r[12] != "physical" or r[11] in [
                "Affinity Capture-RNA",
                "Protein-RNA",
                "Co-localization",
            ]:
                continue
            k = tuple(sorted((orf[r[5]], orf[r[6]])))
            match = re.search(r"\((\d{4})\)", r[13])
            y = int(match[1]) if match else None
            if not y or y > year:
                continue
            pp[k].append([y, r[11], r[14], r[17], r[13]])
    print("edges", len(pp), len(set(it.chain(*pp))))
    with open("ppi%d.csv" % year, "w") as f:
        csv.writer(f).writerows(
            [["a", "b", "year", "method", "pmid", "throughput", "author"]]
            + [[*k, *r] for k in sorted(pp) for r in sorted(pp[k])]
        )
    d = dict(
        p=[[g, i, *[k[3:] for k in sorted(ann[g])]] for g, i, *_ in old["p"]],
        e=[[*k, len(x)] for k, x in sorted(pp.items())],
        terms=[
            [k[3:], names[k], namespace(k), *[v[3:] for v in par[k]]]
            for k in sorted(terms)
        ],
    )
    assert all(x[2] for x in d["terms"])
    Path(str(year) + ".json").write_text(json.dumps(d))


if __name__ == "__main__":
    build(int(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]))
