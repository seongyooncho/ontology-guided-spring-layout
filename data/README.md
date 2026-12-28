# Data and provenance

The panel comprises 140 *Saccharomyces cerevisiae* proteins with annotations to GO:0006511 or its descendants in the December 2006 release. We kept the 2006 display names and matched later releases by systematic ORF identifier. This choice fixes the cohort across time and limits the scope of the results.

| Panel | GO and SGD release | BioGRID | Physical links | GO terms including ancestors |
| --- | --- | --- | ---: | ---: |
| [2006](snapshots/2006.json) | 2006-12-01 | 2.0.23 | 592 | 593 |
| [2021](snapshots/2021.json) | 2021-12-15 | 4.4.204 | 807 | 1,451 |
| [2026](snapshots/2026.json) | 2026-01-23 | 5.0.264 | 1,051 | 1,351 |

The 2026 panel combines January annotations with November associations. Each row denotes a pair of releases, so the two data sources can have different cutoff dates.

## Files

- [snapshots](snapshots) contains the model inputs. In each JSON file, `p` holds rows of symbol, ORF and direct GO identifiers. Each `e` row contains two symbols and a record count. Each `terms` row contains a GO identifier, name, namespace and parent identifiers. JSON identifiers omit the `GO:` prefix.
- [evidence](evidence) preserves the selected annotation and interaction records. The GO CSV files include evidence codes, dates and references. The interaction files include methods and PubMed IDs. The newer files also include publication year and throughput.
- [splits/fold_assignment.csv](splits/fold_assignment.csv) maps each 2026 edge to the fold where it is hidden. CSV fold IDs start at 0. The public report displays 1 through 5.
- [versions.csv](versions.csv) gives the exact file names, byte counts and SHA-256 digests of all nine inputs. The full upstream distributions are external to this repository.

## Extraction rules

The extractors remove GO records marked NOT or ND, resolve alternate IDs and follow `is_a` and `part_of` when collecting ancestors. They deduplicate direct assignments. Multiple records for an undirected protein pair produce one edge with an evidence count. We exclude self-links and genetic interactions. The [legacy extractor](../src/data/prepare2006.py) uses a list of physical assay types. The [later extractor](../src/data/snapshot.py) selects physical interactions and excludes RNA capture, protein–RNA and co-localization.

## Rebuild from upstream archives

The bundled snapshots are sufficient for a full model run. For a separate extraction check, retrieve the [GO release archives](https://release.geneontology.org/) and [BioGRID organism archives](https://downloads.thebiogrid.org/BioGRID/Release-Archive/). For GO, use the SGD annotation file from `annotations/` and the ontology file from `ontology/`. Keep the BioGRID ZIP files compressed.

Place the files under a directory of your choice, grouped by the release column in [versions.csv](versions.csv). The following paths are relative to that directory.

```text
2006-12-01/gene_ontology.obo
2006-12-01/sgd.gaf.gz
2021-12-15/go-basic.obo
2021-12-15/sgd.gaf.gz
2026-01-23/go-basic.obo
2026-01-23/sgd.gaf.gz
2.0.23/BIOGRID-ORGANISM-2.0.23.tab.zip
4.4.204/BIOGRID-ORGANISM-4.4.204.tab2.zip
5.0.264/BIOGRID-ORGANISM-5.0.264.tab2.zip
```

Run this command from the repository root.

```sh
python3 run.py sources /path/to/upstream
```

It verifies every input digest, rebuilds the three panels in `build/sources/` and compares each JSON and evidence CSV with the committed file.

## Attribution

- [Gene Ontology Consortium](https://geneontology.org/) and [Saccharomyces Genome Database](https://www.yeastgenome.org/). Panel subsets, derived GO graphs and deduplicated annotations are adapted under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- [BioGRID](https://thebiogrid.org/), [Stark et al. (2006)](https://pubmed.ncbi.nlm.nih.gov/16381927/) and the contributing studies identified in the interaction CSV files. See the [BioGRID data license](https://biogrid-downloads.nyc3.digitaloceanspaces.com/LICENSE.txt).
- [UniProtKB](https://www.uniprot.org/). The separate 32-protein example in the explorer uses adapted records under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and simplified mappings. The benchmark excludes this example.
