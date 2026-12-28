# Recovering interactions from held-out papers

Can the models recover an association when none of the papers that report it contribute to the training graph? This retrospective experiment uses the same 140 yeast proteins and [model implementations](../../research/protocol.md#methods) as the random-link experiment. The spring model follows the 2006 thesis. All scores here come from the reconstruction and the 2026 snapshot.

## Run or verify

From the repository root, run `python3 run.py papers` to rebuild the experiments under `build/by_paper/`. The command resumes compatible layout runs. Start from a clean checkout when changing the data or solver. The [main README](../../README.md#reproduce-the-comparison) describes the offline requirements. Run `python3 run.py check` to verify the archived scores and regenerate the page without fitting the models.

## Evidence and groups

1. [split.py](split.py) takes 5,184 [physical interaction records](../../data/evidence/ppi2026.csv), sorts the 497 distinct PubMed IDs numerically, shuffles them with Python's `random.Random(1402026)` and assigns them in rotation to five groups. [papers.csv](../../results/by_paper/papers.csv) uses fold numbers 0–4. The website displays 1–5.
2. For each fold, remove every record from that group and rebuild the undirected graph. An interaction stays in training if any remaining paper supports it. Of 1,051 distinct links, 660 have evidence in multiple groups. The other 391 are each eligible for testing once.
3. Drop every [GO evidence row](../../data/evidence/go2026.csv) whose references include a withheld PMID. Retain each protein–term link with any surviving support. Include the surviving terms and their ancestors in the 2026 ontology. The no-IPI control also removes rows with evidence code IPI.
4. Each model ranks the pairs absent from its fold's training graph. Positives are the previously unseen interactions in the withheld papers. The same 8,679 unlabeled pairs appear as background in each test. Some can be real interactions. BioGRID physical associations can include membership in a complex.

| Test fold | Papers | Training links | Hidden links | Direct GO links | Chosen GO strength | Ours at 100 | NCN at 100 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 100 | 1,025 | 26 | 2,001 | 10% | 5 | 1 |
| 2 | 100 | 1,025 | 26 | 1,979 | 0% | 1 | 1 |
| 3 | 99 | 1,000 | 51 | 1,965 | 10% | 2 | 2 |
| 4 | 99 | 981 | 70 | 1,989 | 0% | 3 | 3 |
| 5 | 99 | 833 | 218 | 1,989 | 5% | 35 | 69 |

## Model selection and scoring

[fit.py](fit.py) and [score_papers.py](score_papers.py) compare spring multipliers of 0%, 1%, 2.5%, 5%, 10%, 25%, 50% and 100%. Each outer training set has four publication groups. For each inner validation group, remove both the outer and inner groups from the evidence, refit the layout and score every absent pair. Only pairs reported by the inner validation papers and missing from the inner graph earn credit. Outer labels play no role in selection. Each layout uses eight starts and 600 updates per start. The ten distinct inner training graphs can each serve two validation directions.

Maximize mean inner Hits@100 with ties decided by mean AP, then the smaller weight. Refit the chosen setting on all four outer training groups. A zero weight uses PPI springs alone. Other methods use their existing settings. [baselines.py](baselines.py) fits seven scores and the layout scripts supply the four remaining methods plus a fixed 100% GO diagnostic. The stored field `Mobile` denotes the tuned spring layout. `FullGO` is the extra diagnostic excluded from the leaderboard.

[report.py](report.py) computes AP at each distinct score threshold, rank AUC with half credit for ties and proportional credit at the shortlist boundary. Hits@100 counts recoveries among the first 100 pairs. Mean recall averages the five within-fold proportions. Pooled recall divides the sum of hits on five shortlists by 391. Fold 5 accounts for 55.8% of these targets. Reported deviations are sample standard deviations across folds, whose training sets overlap.

## What drives the difference?

- **Original lists.** Of the 391 targets, 153 have only [one study](https://pubmed.ncbi.nlm.nih.gov/37968396/) as evidence. The [breakdown](../../results/by_paper/study_hits.csv) counts how many hits in each method's original lists come from these 153 and how many come from the other 238.
- **Reranked lists.** The [sensitivity check](../../results/by_paper/without_37968396.csv) removes those 153 candidates from fold 5 and promotes lower-ranked pairs. The training graphs, coefficients and scores stay fixed. The study still contributes to the other four training sets. This post-hoc calculation measures sensitivity to test composition.
- **Matched targets.** [matched.py](matched.py) uses the stored random-link predictions and the paper holdout predictions. For each of the same 391 targets, it compares its test score against the same 8,679 unlabeled pairs in its own test fold. Averaging these 391 comparisons gives a [target-weighted rank AUC](../../results/by_paper/matched_auc.csv). Median [shared partner counts](../../results/by_paper/matched_cn.csv) decreased from eight to four. The number of targets with at least 20 shared partners decreased from 66 to five.

This is one seeded partition of one panel. Grouping papers changes which links can be tested, graph density, evidence coverage and class balance. The matched comparison controls the target and background sets only. Explicit PMID filtering cannot exclude indirect evidence, related papers from the same lab or links introduced through curation. None of the splits in this experiment tests new proteins or predicts forward in time.

## Reproduction files

[Results directory](../../results/by_paper) contains the assignments, counts in `groups.csv`, 160 inner validation rows in `inner.csv`, the choices in `selection.csv`, every candidate score in `scores.csv.gz`, and the target PMIDs and mean tie ranks in `fold_ranks.csv`. The metric tables are `fold_metrics.csv` and `summary.csv`. The website loads the eleven methods from `paper.json`.

[audit.py](audit.py) independently rebuilds the publication assignment, checks labels, common-neighbor and GO overlap scores, verifies the coefficient decisions and recomputes metrics from all candidate scores. When run on the full working directory it also checks the 25 training graphs and recalculates inner scores from saved coordinates.
