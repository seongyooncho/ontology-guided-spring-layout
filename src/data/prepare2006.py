"""Reconstruct the 2006 cohort using GO and BioGRID by systematic ORF name."""
import gzip, re, collections, itertools, io, zipfile, sys, json, csv
from functools import cache
from pathlib import Path

if len(sys.argv) != 2:
    raise SystemExit("Usage: prepare2006.py input-directory")
folder = Path(sys.argv[1])
obo = folder / "gene_ontology.obo"
gaf = folder / "sgd.gaf.gz"
a = folder / "BIOGRID-ORGANISM-2.0.23.tab.zip"


def bio(z):
    with zipfile.ZipFile(z) as f:
        (fn,) = [t for t in f.namelist() if "Saccharomyces_cerevisiae" in t]
        with io.TextIOWrapper(f.open(fn), encoding="latin1") as rows:
            for l in rows:
                yield l.rstrip("\n\r").split("\t")


def write(file, rows):
    with open(file + ".csv", "w", newline="") as f:
        csv.writer(f).writerows(rows)


par = {}
name = {}
ns = {}
alt = {}
for block in obo.read_text().split("[Term]")[1:]:
    block = block.split("[Typedef]")[0]
    k = block.strip().split()[1]
    name[k] = block.split("name: ")[1].split("\n")[0]
    ns[k] = dict(
        biological_process="P", cellular_component="C", molecular_function="F"
    ).get(block.split("namespace: ")[1].split("\n")[0])
    par[k] = re.findall(r"^(?:is_a: |relationship: part_of )(GO:\d+)", block, re.M)
    for aa in re.findall(r"^alt_id: (GO:\d+)", block, re.M):
        alt[aa] = k


@cache
def anc(k):
    return {k}.union(*(anc(p) for p in par[k]))


annot = collections.defaultdict(set)
source = {}
records = []
for l in gzip.open(gaf, "rt"):
    if l.startswith("!"):
        continue
    r = l.strip().split("\t")
    if "NOT" in r[3] or r[6] == "ND" or r[13] > "20061231":
        continue
    k = alt.get(r[4], r[4])
    if k not in par:
        continue
    gene = r[2]
    orf = r[10].split("|")[0]
    source[gene] = orf
    annot[gene].add(k)
    records.append([gene, orf, k, r[6], r[13], r[5]])
genes = sorted(g for g in annot if any("GO:0006511" in anc(k) for k in annot[g]))
ids = {source[g]: g for g in genes}
print(
    "panel", len(genes), len(ids), [g for g in genes if not source[g].startswith("Y")]
)
assert len(ids) == len(genes)
terms = sorted(set().union(*(anc(k) for g in genes for k in annot[g])))
assert all(ns[t] for t in terms)
write(
    "go2006",
    [["gene", "go", "evidence", "date", "references"]]
    + [[r[0], *r[2:]] for r in records if r[0] in genes],
)
old = collections.defaultdict(list)
methods = {
    "Affinity Capture-MS",
    "Affinity Capture-Western",
    "Biochemical Activity",
    "Co-crystal Structure",
    "Co-fractionation",
    "Co-purification",
    "FRET",
    "Far Western",
    "Protein-peptide",
    "Reconstituted Complex",
    "Two-hybrid",
}
for r in bio(a):
    if (
        len(r) < 11
        or r[0] not in ids
        or r[1] not in ids
        or r[0] == r[1]
        or r[6] not in methods
        or r[9:11] != ["4932", "4932"]
    ):
        continue
    k = tuple(sorted((ids[r[0]], ids[r[1]])))
    old[k].append([r[6], r[8], r[7]])
print(
    "nodes with edges",
    len(set(itertools.chain(*old))),
    "n edges",
    len(old),
    "GO",
    len(terms),
)
write(
    "ppi2006",
    [["a", "b", "method", "pmid", "author"]]
    + [[*k, *r] for k in sorted(old) for r in old[k]],
)


def strip(t):
    return t[3:]


data = dict(
    title="Yeast • December 2006",
    note="SGD GAF and ontology from the 2006-12-01 GO archive. BioGRID 2.0.23, yeast protein interactions. The cohort includes descendants of GO:0006511.",
    p=[[g, source[g], *map(strip, sorted(annot[g]))] for g in genes],
    e=[[*k, len(old[k])] for k in sorted(old)],
    terms=[[strip(t), name[t], ns[t], *map(strip, par[t])] for t in terms],
)
Path("2006.json").write_text(json.dumps(data))
