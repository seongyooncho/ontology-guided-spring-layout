"""Build within-taxon physical association panels from BioGRID 5.0.264 TAB2.

Only IDs incident to at least one retained pair enter the panel. The unit is
a BioGRID gene record. A gene product can appear in multiple experiments.
Keep one row per unordered pair and publication, preserving distinct PMIDs.
"""

import argparse
from collections import Counter
import csv
import hashlib
from pathlib import Path
import re
import zipfile


ROOT = Path(__file__).resolve().parents[2]
RELEASE = "5.0.264"
ARCHIVE = f"BIOGRID-ORGANISM-{RELEASE}.tab2.zip"
PANELS = {
    "yeast": ("Saccharomyces_cerevisiae_S288c", "559292"),
    "human": ("Homo_sapiens", "9606"),
    "ecoli": ("Escherichia_coli_K12_MG1655", "511145"),
    "w3110": ("Escherichia_coli_K12_W3110", "316407"),
}
EXCLUDED = {"Affinity Capture-RNA", "Protein-RNA", "Co-localization"}
YEAR = re.compile(r"\((\d{4})\)")


def verify(path):
    with (ROOT / "data/versions.csv").open(newline="") as source:
        (expected,) = (
            r["sha256"] for r in csv.DictReader(source) if r["file"] == ARCHIVE
        )
    with path.open("rb") as source:
        digest = hashlib.sha256()
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(chunk)
        if digest.hexdigest() != expected:
            raise ValueError(
                f"Expected the BioGRID archive recorded in data/versions.csv: {path}"
            )


def extract(archive, panel):
    organism, taxon = PANELS[panel]
    member = f"BIOGRID-ORGANISM-{organism}-{RELEASE}.tab2.txt"
    nodes = {}
    evidence = set()
    counts = Counter()
    with archive.open(member) as stream:
        header = next(stream).decode("latin1").rstrip().split("\t")
        if header[3] != "BioGRID ID Interactor A" or header[14] != "Pubmed ID":
            raise ValueError("Unexpected BioGRID TAB2 columns")
        for line in stream:
            row = line.decode("latin1").rstrip("\r\n").split("\t", 17)
            if row[15] != taxon or row[16] != taxon:
                counts["other_taxa"] += 1
                continue
            if row[12] != "physical" or row[11] in EXCLUDED:
                counts["nonqualifying_method"] += 1
                continue
            if row[3] == row[4]:
                counts["self"] += 1
                continue
            if not row[14].isdigit() or not (1 <= int(row[14]) <= 99_999_999):
                counts["missing_pmid"] += 1
                continue
            year = YEAR.search(row[13])
            if not year or int(year[1]) > 2026:
                counts["missing_or_later_year"] += 1
                continue

            a, b = int(row[3]), int(row[4])
            for i, biogrid in enumerate((a, b)):
                # Symbols and aliases are not guaranteed unique within a taxon.
                fields = row[1 + i], row[7 + i], row[5 + i], row[9 + i]
                if nodes.setdefault(biogrid, fields) != fields:
                    raise ValueError(f"Inconsistent metadata for BioGRID ID {biogrid}")
            evidence.add((min(a, b), max(a, b), int(row[14])))
            counts["retained_assays"] += 1
    if not evidence:
        raise ValueError(f"Empty panel for {organism}")
    return nodes, evidence, counts


def write(folder, nodes, evidence, counts):
    folder.mkdir(exist_ok=True, parents=True)
    ids = {b: i for i, b in enumerate(sorted(nodes))}
    with (folder / "nodes.tsv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("id", "biogrid", "entrez", "symbol", "systematic", "aliases"))
        for b, i in ids.items():
            writer.writerow((i, b, *nodes[b]))
    publications = set()
    n_pairs = 0
    previous = None
    with (folder / "ppi.tsv").open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(("a", "b", "pmid"))
        for a, b, pmid in sorted(evidence):
            writer.writerow((ids[a], ids[b], pmid))
            publications.add(pmid)
            if (a, b) != previous:
                n_pairs += 1
                previous = a, b
    print(
        folder.name,
        len(ids),
        "nodes,",
        n_pairs,
        "pairs,",
        len(publications),
        "papers,",
        len(evidence),
        "pair-paper rows",
        dict(counts),
        flush=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help=f"Local copy of {ARCHIVE}")
    parser.add_argument("--out", type=Path, default=ROOT / "build/species")
    parser.add_argument(
        "--species",
        nargs="+",
        choices=PANELS.keys(),
        default=["ecoli", "yeast", "human"],
        help="Use w3110 as a separate panel. ecoli denotes K-12 MG1655.",
    )
    args = parser.parse_args()
    verify(args.archive)
    with zipfile.ZipFile(args.archive) as archive:
        for panel in args.species:
            write(args.out / panel, *extract(archive, panel))


if __name__ == "__main__":
    main()
