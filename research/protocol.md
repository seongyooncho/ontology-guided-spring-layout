# Study protocol

The reconstruction asks whether a distance derived from a graph drawing can rank hidden associations. It uses a fixed [140-protein yeast panel](../data/README.md). Each training graph supplies the same set of nodes and the same observed links to methods that use them. The inputs, training objectives, number of runs and computational budgets differ across models.

## Five-fold recovery

The [split generator](../src/data/split.py) shuffles the indices of all 1,051 undirected 2026 edges using seed 1402026 and deals them round-robin into five groups. For each fold, the training graph contains 840 or 841 links. A model scores the 210 or 211 withheld edges and all 8,679 pairs missing from the 2026 graph. Evaluation uses the entire candidate set. Each recorded edge is a target once.

The 2026 GO annotations remain fixed. Functional annotations can draw on the same evidence as the hidden edges. Removing annotations supported solely by interaction evidence (IPI) is one sensitivity check. Indirect overlap may remain. Testing new proteins or strictly future discoveries would require different splits.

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

## Metrics and files

- **Average precision** sums the precision at each distinct score threshold multiplied by the gain in recall.
- **Rank AUC** gives the probability that a recorded target outranks an unlabeled pair, with half credit for equal scores.
- **Hits at K** counts targets in the first 20, 50, 100 or 500 positions. A tie that crosses the boundary contributes in proportion to the available slots. The random expectation is K times the fraction of targets in the pool.
- The [fold table](../results/metrics/fold_metrics.csv) reports one row per method per fold. We give every fold equal weight. Fold variability is a sample standard deviation across overlapping training sets.
- [Raw scores](../results/reference) rank larger values first. [Rank tables](../results/rankings) use smaller numbers for better positions and average ranks for ties. The fold ranking table lists withheld links. The full candidate scores for fold 0, for example, are in `scoresf0.csv.gz`.

## Historical tests

[Historical evaluation](../src/evaluation/bench.py) fits each model using the chosen snapshot. Eligibility filters are applied after prediction. We discard observed links, earlier snapshot records and backfilled records with publication years at or before the cutoff. Publication years come from the BioGRID author field. We use 2006 for PMIDs [17085444](https://pubmed.ncbi.nlm.nih.gov/17085444/) and [17178718](https://pubmed.ncbi.nlm.nih.gov/17178718/) because they appeared online that year. These labels describe later indexed reports. We cannot establish first discovery dates from these snapshots alone.

| Training snapshot | Eligible pairs | Later reports | Spring layout hits at 100 |
| --- | ---: | ---: | ---: |
| 2006 | 9,083 | 410 | 39 |
| 2021 | 8,875 | 202 | 9 |

These windows share evidence and cover different follow-up durations. In the 2021 test, 153 pairs were supported only by [one 2023 study](https://pubmed.ncbi.nlm.nih.gov/37968396/). Excluding those pairs changed the top-100 counts from 9 to 1 for the combined spring layout, 68 to 12 for NCN and 83 to 7 for L3N′. The [summary](../results/metrics/summary.csv) includes these and other filters. The 2026 candidate list excludes six pairs present in earlier snapshots, leaving 8,673 hypotheses without subsequent outcome labels.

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
