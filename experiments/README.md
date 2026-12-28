# Experiments

These studies explain how the analysis developed. Each has its own inputs and interpretation. The [main benchmark](../research/protocol.md) uses the full 140-protein panel and shared evaluation sets for eleven methods.

| Study | Question | Command from the repository root |
| --- | --- | --- |
| [Partner ranking](balanced) | Can each hidden partner outrank an alternative with comparable training degree? | `python3 run.py partners` |
| [Whole papers](by_paper) | Can the models recover links supported only by unseen publications? | `python3 run.py papers` |
| [GO spring strength](go_weight) | Which strength does each training graph select? | `python3 run.py weights` |
| [17-protein pilot](pilot) | How do simplified subcomplex categories affect distances? | `node experiments/pilot/run.cjs` |
| [32-protein example](../examples/proteasome) | What happens to the four cross-pair distances when annotation springs are added? | `node examples/proteasome/compare.cjs` |
| [Historical experiments](historical) | How do raw and normalized distances compare across 4,000 four-protein draws? | `sh experiments/historical/run.sh` |

The pilot uses a hand-selected list of early interactions. The [2006 evidence check](historical/reference/diagnosis.csv) found earlier BioGRID records for all seven pilot targets. Treat the pilot as a study of layout geometry. For later-report comparisons, use the [historical evaluation](../research/protocol.md#historical-tests), which excludes earlier evidence.

The command `make experiments` runs the pilot and the historical experiments. It writes to `build/pilot/` and `build/historical/`. The 32-protein example is already checked by `python3 run.py check`.
