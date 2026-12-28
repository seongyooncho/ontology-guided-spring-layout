# Study protocol

The reconstruction asks whether a distance derived from a graph drawing can rank hidden associations. It uses a fixed [140-protein yeast panel](../data/README.md). Each training graph supplies the same set of nodes and the same observed links to methods that use them. The inputs, training objectives, number of runs and computational budgets differ across models.

## Ranking a partner within a paper

The [primary benchmark](../experiments/balanced/README.md) fixes each query protein and matches alternatives on the training degree of the hidden partner. It uses three publication partitions and gives each of 83 eligible studies equal weight. We compare the spring layout and PPI-only control on paired scores. See the [scoring plan](../experiments/balanced/DESIGN.md) and [matched results](../results/balanced/summary.csv).

## Whole-paper recovery

The earlier whole-paper benchmark groups all evidence by publication. [Paper holdout methods and limitations](../experiments/by_paper/README.md) describe the 497 PMIDs, the removal of GO evidence, nested weight selection and the 391 links eligible for testing. The [per-fold tables](../results/by_paper) include both pooled and mean recall. The original edge split remains available in the same benchmark.

## Random-link recovery

The [split generator](../src/data/split.py) shuffles the indices of all 1,051 undirected 2026 edges using seed 1402026 and deals them round-robin into five groups. For each fold, the training graph contains 840 or 841 links. A model scores the 210 or 211 withheld edges and all 8,679 pairs missing from the 2026 graph. Evaluation uses the entire candidate set. Each recorded edge is a target once.

The 2026 GO annotations remain fixed. Functional annotations can draw on the same evidence as the hidden edges. Removing annotations supported solely by interaction evidence (IPI) is one sensitivity check. Indirect overlap may remain. Testing new proteins or strictly future discoveries would require different splits.

## Choosing the GO spring strength on random links

Section 4.4 of the 2006 thesis discusses varying weights with the number of interactions. We treat GO strength as one parameter of the spring layout. Percentages multiply the reconstruction’s protein–term coefficient of 0.067. Protein–protein springs retain a coefficient of 0.09. For every nonzero value, all annotations and the orbital constraints remain in place. The 0% endpoint uses PPI springs alone.

The [nested selection code](../experiments/go_weight/select_weights.py) compares 0%, 1%, 2.5%, 5%, 10%, 25%, 50% and 100% inside each of the five outer training sets. The four remaining folds take turns as validation labels. Each inner fit sees 630 or 631 links and ranks every other pair. Outer targets are indistinguishable from unreported pairs here. Only the inner validation labels receive credit. We maximize mean Hits@100, then mean AP, then prefer the smaller weight. We use the selected weight with all 840 or 841 outer training links to recover the withheld links. Changing the displayed metric or shortlist length never changes the choice.

The benchmark uses the original settings and scores for the other ten methods, including the 100% GO-only and IPI-exclusion controls. Only the main combined layout receives this search. Earlier fixed-weight comparisons on these same folds informed the analysis, so the results are retrospective. [Experiment details](../experiments/go_weight/README.md) include the separate fixed-weight measurements.

## Methods

The benchmark gives the year of the cited method. For the combined layout, 2006 refers to Cho’s thesis. For both GAE configurations, 2016 refers to the shared encoder architecture. The benchmark marks three local controls with an asterisk. Their year records when we defined these comparisons here. The underlying operations, including Jaccard similarity, are older.

### Spring layout

[Graph construction](../src/layout/model.cjs) visits the ancestors of annotated terms, assigns each term a layer from its longest path to a root and uses adjacent swaps to reduce crossings with the previous layer. Term order sets the orbit radius. The [solver](../src/layout/solver.cpp) applies inverse-square repulsion within each node type and logarithmic springs along protein associations and direct annotation links. Proteins can move freely. After each update, each term projects back to its original circle.

For each pair, take its Euclidean distance after 600 steps and divide by the largest protein distance in the same run. The score is the negative mean of these normalized distances. Folds use eight starting layouts and snapshots use 32. The explorer opens on the first snapshot layout. Its coordinates cannot encode an ensemble average. Solver constants, normalization, seed schedules and the use of the entire panel are choices for this reconstruction.

| CSV key | Display name | Inputs |
| --- | --- | --- |
| `Mobile` | Spring layout (ours) | PPI springs and annotation springs with orbital GO constraints |
| `PPI` | PPI springs | Protein associations alone, using the spring model of [Eades (1984)](https://www.cs.ubc.ca/~will/536E/papers/Eades1984.pdf) |
| `Ontology` | GO springs | Annotation springs and orbital constraints alone |
| `NoIPI` | Spring layout without IPI | Combined layout after removing protein–term links supported only by IPI records |

The internal key `Mobile` preserves compatibility with earlier score files. The project uses **Ontology-Guided Spring Layout** as a descriptive name for the reconstructed method.

### Comparators

| CSV key | Implementation |
| --- | --- |
| `CN` | Number of shared neighbors in the training graph, as in [Liben-Nowell and Kleinberg (2003)](https://www.cs.cornell.edu/home/kleinber/cikm03-link.pdf) |
| `JaccardGO` | Jaccard overlap between the two sets of direct GO identifiers |
| `LR` | [Structural logistic regression](../src/evaluation/scorer.py) with L2 regularization, adapted from [BioGraphBench-PPI](https://doi.org/10.3389/fbinf.2026.1966469) |
| `L3N` | [Normalized length-three paths](../src/models/l3n.py), variant L3N′ with f₁ from [Yuen and Jansson (2023)](https://doi.org/10.1186/s12859-023-05178-3) |
| `GAE`, `GAE_GO` | [Deterministic graph autoencoder](gae.md) using identity features or direct GO annotations, adapted from [Kipf and Welling (2016)](https://arxiv.org/abs/1611.07308) |
| `NCN` | [Compact base Neural Common Neighbor](ncn.md) implementation with target masking, based on [Wang et al. (2024)](https://proceedings.iclr.cc/paper_files/paper/2024/hash/3efb4bdc6bfe13e1ff95b4407c37961d-Abstract-Conference.html) |

The structural classifier uses common neighbors, neighbor Jaccard similarity, Adamic–Adar, the endpoint degree product and the two sorted endpoint degrees. Each positive training example excludes its own edge from its features. We average ten fits with balanced sampling during training. The autoencoders average ten fits and NCN averages eight. These are local implementations. No pretrained sequence or structure models are included.

### Study controls

The three starred rows are local comparisons, with no separate publication for the exact configuration.

- **GO overlap** uses the Jaccard similarity of directly assigned GO terms. Every term counts equally. In this panel, 7,849 of 8,679 unreported pairs share at least one direct term. [Background on GO similarity](https://pmc.ncbi.nlm.nih.gov/articles/PMC2712090/)
- **Spring layout without IPI** keeps all training PPI edges and drops 151 of 2,031 direct annotations that rely solely on physical interaction evidence. At matched 100% GO strength, the original combined layout recovers 50.8 links and this control recovers 34.8 per 100. Comparing directly with the tuned 67.4 also changes the coefficient. [GO evidence codes](https://www.geneontology.org/docs/guide-go-evidence-codes/)
- **GO springs** omits all PPI springs and uses the 100% annotation strength. It measures how well distances based on the annotation layout alone recover observed links. [Related combined layout](https://doi.org/10.1117/12.704782)

### Common neighbors

We count the number of distinct proteins adjacent to both endpoints using only the links retained in each training fold. The cited [2003 social-network paper](https://www.cs.cornell.edu/home/kleinber/cikm03-link.pdf#page=5) describes the scoring rule. The [audit](../scripts/neighbor_profile.py) independently reconstructs the training neighborhoods, verifies each score, and groups candidate appearances across the five folds.

| Shared partners | Candidate appearances | Hidden links | Hidden fraction |
| --- | ---: | ---: | ---: |
| 0 | 30,438 | 68 | 0.22% |
| 1–4 | 12,323 | 220 | 1.79% |
| 5–9 | 697 | 135 | 19.37% |
| 10–14 | 297 | 80 | 26.94% |
| 15–19 | 370 | 244 | 65.95% |
| 20+ | 321 | 304 | 94.70% |

Every observed edge is hidden once. Each unreported pair appears in five candidate pools. For 295 of the 304 hidden links in the last row, the evidence for the target and both links to at least one shared partner includes a common PubMed ID. We check this only after scoring. The diagnostic highlights publication overlap and cannot quantify its causal effect. The panel includes co-complex associations. Different results are possible for direct binding or unseen proteins. [Kovács et al. (2019)](https://www.nature.com/articles/s41467-019-09177-y) discuss why similar interaction profiles may fail to predict direct interactions.

## Metrics and files

- **Average precision** sums the precision at each distinct score threshold multiplied by the gain in recall.
- **Rank AUC** gives the probability that a recorded target outranks an unlabeled pair, with half credit for equal scores.
- **Hits at K** counts targets in the first 20, 50, 100 or 500 positions. A tie that crosses the boundary contributes in proportion to the available slots. The random expectation is K times the fraction of targets in the pool.
- The [fold table](../results/selected/fold_metrics.csv) reports one row per method per fold. We give every fold equal weight. Fold variability is a sample standard deviation across overlapping training sets.
- The [selected spring scores](../results/go_weight/chosen_scores.csv.gz) replace the Mobile column of the [fixed-weight scores](../results/reference). Larger scores rank first. [Rank tables](../results/selected) use smaller numbers for better positions and average ranks for ties. The fold ranking table lists withheld links. The full candidate scores for fold 0, for example, are in `build/cached/scoresf0.csv` after running `python3 run.py check`. The earlier 100% results remain in `results/metrics` and `results/rankings`.

## Historical tests

[Historical evaluation](../src/evaluation/bench.py) fits each model using the chosen snapshot. Eligibility filters are applied after prediction. We discard observed links, earlier snapshot records and backfilled records with publication years at or before the cutoff. Publication years come from the BioGRID author field. We use 2006 for PMIDs [17085444](https://pubmed.ncbi.nlm.nih.gov/17085444/) and [17178718](https://pubmed.ncbi.nlm.nih.gov/17178718/) because they appeared online that year. These labels describe later indexed reports. We cannot establish first discovery dates from these snapshots alone.

We selected the strength separately within each historical training snapshot by five-fold cross-validation on its own links, using the same objective and tie rules. Each final ranking averages 32 layouts. The later reports enter only when scoring the frozen ranking. The full 2026 network uses 10% for its unlabeled candidate list.

| Training snapshot | Eligible pairs | Later reports | Selected GO weight | Hits at 100 | PPI only | Fixed 100% GO |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 2006 | 9,083 | 410 | 10% | 58 | 55 | 39 |
| 2021 | 8,875 | 202 | 5% | 37 | 37 | 9 |

These windows share evidence and cover different follow-up durations. In the 2021 test, 153 pairs were supported only by [one 2023 study](https://pubmed.ncbi.nlm.nih.gov/37968396/). Excluding those pairs changed the top-100 counts from 37 to 10 for the combined spring layout, 68 to 12 for NCN and 83 to 7 for L3N′. The [summary](../results/selected/summary.csv) includes these and other filters. The 2026 candidate list excludes six pairs present in earlier snapshots, leaving 8,673 hypotheses without subsequent outcome labels.

The [GO sensitivity analysis](../results/metrics/cross.csv) fixes the 2021 candidate pool and varies the years of the PPI and GO inputs. One exploratory run rescales the annotation coefficient by 781/1,900, the ratio of direct annotation counts. The same labels informed this diagnostic. The year swaps also change the composition and geometry of the GO graph.

## Evaluate another model

Run `python3 run.py check` to produce the training graphs in `build/cached/`. Fit each fold from its own `f0.json` through `f4.json`. Use `data/snapshots/2006.json` or `data/snapshots/2021.json` for the historical experiments. Keep future labels and full-graph features out of training. For pretrained models, check the cutoff of the pretraining data.

Create a CSV with columns `a,b,score` using the panel symbols. Include one finite score per eligible unordered pair. Higher scores rank first. The evaluator rejects missing or duplicate eligible pairs and ignores extra pairs outside the pool. You may name an existing score column as the third argument.

```sh
python3 run.py evaluate f0 build/cached/scoresf0.csv Mobile
python3 run.py evaluate 2021 build/cached/scores2021.csv NCN
python3 run.py evaluate f0 predictions.csv
```

The first two commands exercise the evaluator with archived scores. Replace `predictions.csv` with your own file for the third. Repeat for all five folds and average each metric across folds.
