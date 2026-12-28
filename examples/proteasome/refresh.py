"""Update the small proteasome example from UniProtKB and the GO ontology."""
from pathlib import Path
from urllib.request import Request, urlopen
import re, json, datetime, argparse

root = Path(__file__).resolve().parent
arg = argparse.ArgumentParser()
arg.add_argument("--records", type=Path, help="local UniProt text export")
arg.add_argument("--obo", type=Path, help="local GO OBO file")
arg.add_argument(
    "--no-ipi",
    action="store_true",
    help="omit annotations with physical interaction evidence",
)
arg.add_argument("--network", type=Path, default=root / "network.json")
arg.add_argument("--out", type=Path, default=root / "updated.json")


def download(url):
    with urlopen(
        Request(url, headers={"User-Agent": "OntologyGuidedSpringLayout/1.0"}),
        timeout=100,
    ) as res:
        print(res.geturl(), res.headers.get("X-UniProt-Release", ""))
        return res.read().decode()


def records(txt, ids, no_ipi):
    ann = {i: set() for i in ids}
    edges = {}
    seen = set()
    for rec in re.split(r"^//\s*$", txt, flags=re.M):
        m = re.search(r"^AC\s+([A-Z0-9]+);", rec, re.M)
        if not m or m[1] not in ids:
            continue
        acc = m[1]
        seen.add(acc)
        for line in rec.splitlines():
            if line.startswith("DR   GO;") and not (no_ipi and "; IPI:" in line):
                ann[acc].add(line.split(";")[1].strip()[3:])
            if line.startswith("CC") and "NbExp=" in line and "Xeno" not in line:
                hit = re.search(
                    r"CC\s+([A-Z0-9]+);\s+([A-Z0-9]+)\b[^;]*;.*?NbExp=(\d+)", line
                )
                if hit and hit[1] == acc and hit[2] in ids and acc != hit[2]:
                    pair = tuple(sorted([ids[acc], ids[hit[2]]]))
                    edges[pair] = max(edges.get(pair, 0), int(hit[3]))
    if seen != set(ids):
        raise ValueError("Missing IDs: " + str(set(ids) - seen))
    if not edges:
        raise ValueError("No binary interactions parsed. Check UniProt text format.")
    return ann, edges


def ontology(txt):
    graph = {}
    alias = {}
    for rec in re.split(r"(?m)^\[", txt):
        if not rec.startswith("Term]") or "is_obsolete: true" in rec:
            continue
        g = re.search(r"(?m)^id: GO:(\d+)", rec)
        if not g:
            continue
        term = g[1]
        ns = re.search(r"(?m)^namespace: (\w+)", rec)[1]
        name = re.search(r"(?m)^name: (.+)", rec)[1]
        graph[term] = [
            term,
            name,
            {
                "biological_process": "P",
                "cellular_component": "C",
                "molecular_function": "F",
            }[ns],
            *re.findall(r"(?m)^(?:is_a:|relationship: part_of) GO:(\d+)", rec),
        ]
        for a in re.findall(r"(?m)^alt_id: GO:(\d+)", rec):
            alias[a] = term
    return graph, alias


def main():
    opt = arg.parse_args()
    d = json.loads(opt.network.read_text(encoding="utf8"))
    ids = {p[1]: p[0] for p in d["p"]}
    if not all(re.fullmatch("[A-Z0-9]+", i) for i in ids):
        raise ValueError("Invalid accession")
    raw = (
        opt.records.read_text()
        if opt.records
        else download(
            "https://rest.uniprot.org/uniprotkb/stream?format=txt&query=%28"
            + "%20OR%20".join("accession%3A" + i for i in ids)
            + "%29"
        )
    )
    ann, edges = records(raw, ids, opt.no_ipi)
    obo = (
        opt.obo.read_text()
        if opt.obo
        else download("https://current.geneontology.org/ontology/go-basic.obo")
    )
    graph, alias = ontology(obo)
    included = set()

    def add(t):
        if t in included:
            return
        included.add(t)
        for a in graph[t][3:]:
            add(a)

    proteins = []
    for i, n in ids.items():
        terms = {alias.get(a, a) for a in ann[i]}
        if terms - graph.keys():
            print("Unmatched GO:", n, terms - graph.keys())
        m = sorted(terms & graph.keys())
        for t in m:
            add(t)
        proteins.append([n, i, *m])
    if not included or len(included) > 2000:
        raise ValueError(
            f"{len(included)} GO terms: choose a smaller input or check GO data"
        )
    result = dict(
        title="UniProtKB + GO · " + str(datetime.date.today()),
        note="UniProtKB CC binary interactions, DR GO annotations, GO is_a / part_of. IPI excluded = "
        + str(opt.no_ipi)
        + ". "
        + next((s for s in obo.splitlines()[:20] if s.startswith("data-version:")), ""),
        p=proteins,
        e=[[*e, v] for e, v in sorted(edges.items())],
        terms=[graph[t] for t in sorted(included)],
    )
    opt.out.write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf8"
    )
    print(opt.out, len(ids), "proteins", len(edges), "edges", len(included), "terms")


if __name__ == "__main__":
    main()
