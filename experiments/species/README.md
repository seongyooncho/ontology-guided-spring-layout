# Partner ranking across three BioGRID networks

[Interactive results](../../docs/index.html) · [Summary CSV](../../results/species/summary.csv) · [Machine-readable report](../../results/species/report.json)

We asked whether a layout can rank a hidden partner above a different protein with a similar number of known interactions. We fitted each method separately for each species. The experiment uses all eligible gene records in each network, including those with zero links after a split. We sample evaluation tasks. A win rate of 50% corresponds to random ordering. This experiment tests recovery of existing reports under publication holdout. It cannot establish a probability of binding or forecast future discoveries.

| BioGRID selection | Taxon | Nodes | PPI links | Source papers | Mapped nodes | Test papers | Sampled links |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| S. cerevisiae S288c | 559292 | 5,690 | 164,240 | 10,170 | 5,531 | 4,060 | 10,865 |
| H. sapiens | 9606 | 19,507 | 957,872 | 36,573 | 17,406 | 21,220 | 47,564 |
| E. coli K-12 MG1655 | 511145 | 1,271 | 1,942 | 19 | 1,179 | 17 | 39 |

These counts describe the filtered BioGRID release. They exclude proteins without a qualifying association. A node is a BioGRID gene record, so several isoforms can share a node. We did not merge strains. W3110 has a separate identifier system and only three contributing papers in this extraction. In MG1655, one paper supplied 1,752 of 1,934 links with a single source before sampling. The equal-paper mean limits its direct contribution to 1/17. Its presence or absence in training can still change the graph substantially.

## Replay from archived results

Run from the repository root. Replaying species scores uses Python 3.9+ and NumPy. Rebuilding the integrated page also requires Python 3.11+ and Node.js 20+. It verifies each training-only weight selection against the recorded validation means and recomputes the scores and paired intervals from per-paper tables. The final command checks the offline page, sorting, trials, links and CSV export using Node.js.

```sh
python3 experiments/species/score.py replay
python3 run.py site
node tests/species.cjs docs/index.html
```

Under [results/species](../../results/species), each species has four files.

- `coverage.json` records the network and sampled populations, hashes, and selected percentage in each test fold.
- `inner.csv` gives validation paper counts and mean matched scores for each candidate weight by inner split. `selection.csv` pools validation papers within each outer fold.
- `per_paper.csv.gz` stores the statistics for each trial, publication and method. The CSV inside uses UTF-8. A blank cell means that a subgroup has no eligible pair for that publication.

The summary uses fractions throughout. `Mobile` is the internal ID for the ontology-guided spring layout. `gap` is its matched win rate minus the comparator’s rate. `low` and `high` describe the matched win rate. `glow` and `ghigh` describe the paired gap. `warm` is a secondary matched analysis described below. The site gives method names, reference years and paper links.

## Refit from the original release files

Use a little-endian macOS or Linux machine with a C++17 compiler, Python, NumPy and SciPy. The recorded run used Python 3.9.13, NumPy 1.24 and SciPy 1.9.1. Allow approximately 6 GB of working space in addition to the inputs. The full run writes to build/species and results/species. Run python3 run.py site with Python 3.11+ to update docs/index.html. Run in a separate checkout if you want to preserve the supplied results byte for byte. Operating system, compiler, floating-point arithmetic and RNG implementations can affect the refit.

Obtain the organism TAB2 ZIP for **BioGRID 5.0.264** from the [release archive](https://downloads.thebiogrid.org/BioGRID/Release-Archive/). Obtain [go-basic.obo](https://release.geneontology.org/2026-01-23/ontology/go-basic.obo) and the [SGD](https://release.geneontology.org/2026-01-23/annotations/sgd.gaf.gz), [GOA Human](https://release.geneontology.org/2026-01-23/annotations/goa_human.gaf.gz) and [EcoCyc](https://release.geneontology.org/2026-01-23/annotations/ecocyc.gaf.gz) annotation files from the 23 January 2026 GO release. Keep the archives compressed. The runner checks SHA-256 hashes against [run.py](run.py) and [data/versions.csv](../../data/versions.csv). Add `--check-inputs` to verify files without fitting, or `--dry-run` to print commands.

```sh
python3 experiments/species/run.py \
  --biogrid BIOGRID-ORGANISM-5.0.264.tab2.zip --obo go-basic.obo \
  --yeast-gaf sgd.gaf.gz --human-gaf goa_human.gaf.gz \
  --ecoli-gaf ecocyc.gaf.gz --jobs 4
python3 experiments/species/audit.py
python3 experiments/species/test_scores.py
python3 experiments/species/audit_go.py yeast go-basic.obo sgd.gaf.gz
python3 experiments/species/audit_go.py human go-basic.obo goa_human.gaf.gz
python3 experiments/species/audit_go.py ecoli go-basic.obo ecocyc.gaf.gz
```

The large raw inputs and per-query scratch arrays are omitted. The code produces the ordered queries, folds, raw model outputs and graph files under build/species during a refit.

## Selection and scoring

1. Select same-taxon physical records with a parseable year no later than 2026 and a numeric publication ID in 1–99,999,999. This syntactic filter excludes long nonstandard codes. Exclude self-links, co-localization, Affinity Capture-RNA and Protein-RNA. Collapse repeats to an unordered pair and PMID. See [ppi.py](ppi.py).
2. Use protein GO records without a NOT qualifier or ND evidence. Map a unique systematic ID for yeast when available, then use a unique symbol, systematic ID or alias in that priority order. Skip ambiguous matches. Preserve direct annotations and build their ancestor closure along is_a and part_of for the layout. Mapping by name can introduce errors. See [prepare.py](prepare.py).
3. Shuffle sorted PMIDs with seeds 1402026, 1402027 and 1402028. Assign them to five folds round-robin. Withhold one whole fold in turn and remove GO evidence rows that cite any withheld PMID. Keep a link or annotation whenever independent evidence survives. The node universe and ontology are fixed. GO annotations without a matched PMID and evidence from other studies can convey indirect information.
4. For testing, take up to six distinct pairs reported exclusively by each paper, sampled uniformly without replacement. Keep targets fixed across trials. For each endpoint, compare the reported partner with up to 32 different unreported alternatives of similar training degree, sampled again per trial. Degree bands are 0, 1, 2–3, 4–7 and successive powers of two. Exclude self-pairs and all recorded pairs in the evaluation universe. All methods share the same tasks. A missing report does not rule out a real interaction. See [sample.cpp](sample.cpp).
5. Inside each training set, withhold each of its four groups for validation in turn. Use only evidence from the four available groups to define validation targets and alternatives. Fit to the other three groups, again withholding corresponding GO evidence. Pool the matched validation scores with equal weight per eligible paper. Choose the highest-scoring weight from 0%, 1%, 2.5%, 5%, 10%, 25%, 50%, 100%, preferring smaller values in exact ties. Refit on the full outer training graph. Only the strength of protein–GO springs changes. The 2006 thesis discussed weight optimization. The nested selection and large-graph implementation belong to this reconstruction.
6. Award one point for a target above an alternative and half for a tie. Average across matched alternatives, then eligible directions in a pair, pairs within a paper, papers and trials. Use directions with at least one match in all three trials. This retains every sampled pair. The supplementary unmatched evaluation uses all directions with 99 uniform unreported alternatives held fixed across trials. Top 5 measures inclusion among those 100 candidates, with proportional credit for ties at the boundary. Its random expectation is 5%. No candidate list measures genome-wide precision. See [rank.cpp](rank.cpp) and [score.py](score.py).
7. Average each paper across trials. Resample those papers with replacement 10,000 times using NumPy seed 20061227 and the same draws for all methods. Report the 2.5th and 97.5th percentiles of scores and paired differences. These are descriptive intervals conditional on the targets, graphs and fits. They omit refitting uncertainty, shared evidence across papers and multiplicity adjustments.
8. As a post-hoc sensitivity check, keep only pairs where both proteins have another PPI in training in all three trials. Recalculate the matched mean with the same fitted models and the same aggregation order. These `warm` scores describe a different subset. Only six E. coli pairs qualify, so the subgroup cannot support a stable ranking.

## Model scope

- [Layout and approximation](orbit.md). The three 100-step starts use all training springs and sample repulsion partners. Scores use the negative mean Euclidean distance after scaling each layout by its exact protein diameter. PPI springs use zero GO strength. GO springs omit PPI springs. The no-IPI control uses 100% GO strength and excludes IPI rows, so differences from a tuned weight can reflect both changes.
- [Structural scores](structural.md). Common neighbors, L3N′, a structural logistic regression, direct GO Jaccard and an additional degree-product diagnostic.
- [Neural models](neural.md). Compact GAE, GAE with GO features and NCN implementations use 64 updates and a single initialization per fold. Baselines have different inputs and training budgets. These results do not establish performance ceilings for the published models.

The [140-protein experiment](../balanced) uses different sampling and solver settings. Compare methods within each of the new panels. The three networks differ greatly in reporting density, GO coverage and available training evidence.

## Attribution

BioGRID and its contributing publications are credited in [data/README.md](../../data/README.md) and the per-paper results. The derived ontology and annotations use [Gene Ontology Consortium](https://geneontology.org/), [SGD](https://www.yeastgenome.org/), [UniProt GOA](https://www.ebi.ac.uk/GOA/) and [EcoCyc](https://ecocyc.org/) resources under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Filtering, identifier matching, deduplication, evidence masking, sampling and scoring are described above. The layout follows Seongyoon Cho’s 2006 thesis and related [SPIE paper](https://doi.org/10.1117/12.704782).
