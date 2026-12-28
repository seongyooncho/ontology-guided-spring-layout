# Selecting the GO spring coefficient

The benchmark treats GO strength as a parameter of **Spring layout (ours, 2006)**. Section 4.4 on page 30 of Cho’s thesis discusses optimizing weights as input size changes. The thesis reports a four-protein experiment. The numerical coefficients, validation design and results below belong to the reconstruction.

## What changes

The solver uses a logarithmic spring on each direct annotation. At a percentage `p`, that coefficient is `0.067 × p / 100`. The PPI spring coefficient stays at 0.09. For every positive percentage we keep all terms, annotations, repulsion, orbital constraints and the same initial coordinates for a given seed. At 0% we run the protein-only baseline. The grid is 0%, 1%, 2.5%, 5%, 10%, 25%, 50% and 100%.

## Five outer tests

For each outer fold, we choose the percentage that maximizes mean Hits@100 over the four remaining folds, then higher mean AP, then smaller percentage. Each inner layout uses the three folds left after excluding the test and validation links. Every pair outside these three folds enters the ranking. Only the validation labels count as hits. The outer labels stay hidden during selection. Two validation tasks can reuse the same coordinates when the excluded folds swap roles.

Each outer evaluation uses all of its training links. The score is the negative mean of the distances across eight 600-step layouts, normalized by the maximum protein distance in each layout.

| Displayed fold | GO weight | Inner mean hits | Test hits | PPI alone | Fixed 100% |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 10% | 37.25 | 75 | 68 | 52 |
| 2 | 2.5% | 45.00 | 64 | 66 | 47 |
| 3 | 1% | 42.25 | 65 | 62 | 52 |
| 4 | 10% | 43.75 | 72 | 62 | 51 |
| 5 | 25% | 43.75 | 61 | 62 | 52 |
| **Mean** | | | **67.4** | **64.0** | **50.8** |

Source CSV fold indices start at zero. The main comparison has eleven rows. The ten other methods retain their original scores and settings. In particular the GO-only and IPI-exclusion controls retain the reference coefficient.

## Separate analyses

**Fixed weights.** We first examined 32 combinations of GO strength and PPI coverage on the same panel. Within a fold we shuffle training links once with seed 830610 plus the zero-based fold index. Prefixes retain 10%, 25%, 50% or 100% of training links. We keep all evaluation pairs unchanged. Removed training links are ineligible. The best fixed setting with all training links was 10% at 67.8 hits. This sweep informed the retrospective analysis. It gives no independent evaluation of the winning setting.

**Snapshot rankings.** Each of 2006, 2021 and 2026 uses five-fold training validation on the links available in that snapshot. We then fit all links at the selected strength and average 32 layouts. Only after ranking pairs do we check later records for the historical panels. The 2026 list contains unlabeled hypotheses.

| Snapshot | Training links | Selected | Hits at 100 | Fixed 10% | Fixed 100% |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2006 | 592 | 10% | 58 | 58 | 39 |
| 2021 | 807 | 5% | 37 | 36 | 9 |
| 2026 | 1,051 | 10% | — | — | — |

## Reproduction

Run from the repository root with Python 3.11+, Node.js 20+ and a C++17 compiler for fresh layouts.

```sh
python3 run.py check
python3 run.py weights
```

The first command verifies the choices from saved inner metrics, applies the selected scores to every candidate, audits metrics and checks the web reports. The second recomputes the weight experiment under `build/go_weight/`. Matching input jobs, solver source and coefficients can reuse cached coordinates. The complete `python3 run.py full` run refits all methods and recomputes the selection. All commands leave checked-in results intact.

Recompute the two fixed-weight diagnostics directly from the saved coordinates without compiling the solver.

```sh
python3 experiments/go_weight/score.py --cached
python3 experiments/go_weight/history.py --cached
```

| File in [results/go_weight](../../results/go_weight) | Content |
| --- | --- |
| `inner_folds.csv`, `selection.csv` | 160 inner evaluations and five selections |
| `folds.csv`, `summary.csv`, `positions.tsv.gz` | 160 fixed runs across five folds, 32 means and coordinates for 1,280 layouts |
| `temporal_cv.csv`, `temporal_selection.csv` | 80 training-only evaluations and two historical choices |
| `history.csv`, `history_positions.tsv.gz` | Fixed 10% historical diagnostic and all 64 layouts |
| `snapshots.csv`, `chosen_scenes.json` | Three selected weights and the first layout for each full snapshot |
| `chosen_scores.csv.gz` | Selected spring score keyed by fold or year and protein pair |

[Selected metrics and ranks](../../results/selected) drive the reports. The older [reference scores](../../results/reference), [metrics](../../results/metrics) and [ranks](../../results/rankings) retain the 100% configuration. The active score files in `build/cached/` contain every method including the selected layout. Its internal key remains `Mobile` for compatibility.
