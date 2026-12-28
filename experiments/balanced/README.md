# Does the model distinguish a hidden partner from a comparable alternative?

This is the default benchmark. The [design](DESIGN.md) defines the main comparison, candidates, grouping, tie rules, hyperparameter selection and resampling. We wrote it after the exploratory [whole-paper tests](../by_paper) and before computing the new matched scores. Both experiments use the same yeast panel. None of these outcomes constitutes a prospective validation.

## Interpreting the comparison

Imagine a test paper reports a link between A and B. Training contains five partners for B. Holding A fixed, we compare the score of A–B to scores for A paired with each unreported alternative that has four to seven training partners. If A–B ranks above seven of ten, below two and ties one, this direction scores 75%. We repeat the process with B fixed. Every eligible direction, pair and publication receives equal weight within its own group. These scores measure pairwise ranking. They cannot be interpreted as the probability of binding or as precision among the highest-ranked candidates.

The [results](../../results/balanced) report matched ranking, unstratified ranking and single-target top-five recovery. The last two include all 704 directions. Top-five recovery asks whether one hidden partner would appear among five suggestions when ranked against the query protein’s unreported partners. The candidate set changes with the query.

The degree-product control shows how well the number of recorded partners alone can rank the pairs. The degree bands reduce this advantage without matching exact degree. The 2026 data include both direct interactions and indirect associations. Different experiments can assay different sets of proteins, and unreported alternatives can contain undiscovered associations. Publications are identifiable from their PMIDs, but may share labs, methods, complexes or follow-up data.

## Reproduce

From the repository root, run `python3 run.py partners` for a fit with all three seeds or `python3 run.py check` for the cached replay and the independent audit. Runs write under `build/`. The first assignment shares the graphs and layout coordinates of the original whole-paper experiment. Its GO multiplier is selected again under the new objective. The remaining two assignments use their own graphs and model fits.

| Source | Role |
| --- | --- |
| [graphs.py](graphs.py) | Repeat publication assignment and rebuild graphs using the evidence filters in [split.py](../by_paper/split.py). |
| [queries.py](queries.py) | Generate directed partner comparisons, apply the support rule and give proportional credit for ties. |
| [train.py](train.py) | Select the weight within the training publications. Fit the outer models using the same original solver, baselines and neural model settings. |
| [evaluate.py](evaluate.py) | Check inner decisions, score the fixed targets and resample PMIDs in pairs across methods. |
| [audit.py](audit.py) | Derive the tasks independently from evidence, check candidate membership, verify degree, common-neighbor and GO overlap scores and reproduce 3,237 study results. |
| [influence.py](influence.py) | Leave one paper at a time out of the final average while keeping all fitted scores fixed. This post-hoc diagnostic isolates the paper’s weight in the average. |

## Inspect the files

- [assignments.csv](../../results/balanced/assignments.csv) records each publication’s test fold, numbered 0–4. [directions.csv](../../results/balanced/directions.csv) records the target paper, query protein, candidate counts and eligibility for each repetition.
- [inner.csv](../../results/balanced/inner.csv) contains inner validation scores by paper and coefficient. [selection.csv](../../results/balanced/selection.csv) records the 15 training-only choices. A target qualifies for inner validation if the four training groups contain only one paper reporting it. Evaluation group labels are unavailable in that decision.
- [scores.csv.gz](../../results/balanced/scores.csv.gz) contains one row per assignment, test fold and scored candidate. Each test fold includes all 8,679 unreported pairs and its eligible single-paper targets. `Mobile` is the selected layout. `FullGO` is an additional fixed 100% weight diagnostic. `Degree` is the popularity control.
- [per_paper.csv](../../results/balanced/per_paper.csv) contains the three measures for each paper, method and repetition. [summary.csv](../../results/balanced/summary.csv) includes descriptive 95% intervals and matched scores by assignment. [comparisons.csv](../../results/balanced/comparisons.csv) reports paired differences in the direction of our model minus each comparator. The [secondary comparisons](../../results/balanced/top5_comparisons.csv) apply the same resampling to top-five recovery. Positive differences favor our model.
- [influence.csv](../../results/balanced/influence.csv) gives the range of estimates after omitting any one paper from the summary and the estimate without PMID 37968396. An individual study can contribute at most 1/83 of the final matched score. Its influence on training can be larger.
