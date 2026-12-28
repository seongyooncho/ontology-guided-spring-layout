# Pilot study of 17 yeast proteasome subunits

This exploratory experiment asks whether a layout can recover short-range contacts in the 19S particle. It was designed after the 2012 paper was available. **All seven contacts labeled `novel` already had association records in the 2006 BioGRID archive.** This is a geometry check only. Cross-link proximity does not establish direct binding or first discovery.

## Reproduce

Run from the repository root with Node.js and no external packages.

```sh
node experiments/pilot/run.cjs
```

The run writes intermediate scores to `build/pilot/scores.json` before loading the labels from `evaluate.cjs`. The regenerated `summary.csv` and `ranks.csv` land in that same build directory. The CSVs here are reference copies.

## Data

The primary input comprises the first 16 rows of `inputs.csv` in file order. The first 12 come from [Fu et al. (2001)](https://doi.org/10.1093/emboj/20.24.7096), including weak signals. [Physiological Genomics (2001)](https://doi.org/10.1152/physiolgenomics.2001.7.1.27) adds Rpn9–Rpt3 and [Sharon et al. (2006)](https://doi.org/10.1371/journal.pbio.0040267) contributes three pairs. Two sensitivity runs use 12 or 17 rows. Row 17 interprets the example mint_6658 in Cho's 2006 thesis (p. 24) as Rpt3–Rpn10. The six hand-coded category nodes in `run.cjs` approximate the structural and functional categories described by Fu et al. The pilot uses neither the original UIS nor a full Gene Ontology release.

The [2012 cross-linking study, Table I](https://pmc.ncbi.nlm.nih.gov/articles/PMC3518129/) supplies the seven in-panel contacts described as new (`novel`) and a broader set (`table`). Both exclude input edges. Other pairs are unlabeled.

## Read the results

The model prefix counts input edges. The combined layout (`mobile`) averages diameter-normalized distances over 100 seeds of 600 steps. Lower scores rank first, with fractional credit for ties. Controls use edges alone (`ppi`), categories alone (`terms`), reordered proteins and changed seeds (`shuffle`), shared subcomplex (`group`) or common neighbors (`common`).

With 16 input edges the combined layout places three of seven targets in the top 20 of 120 pairs. The `_local` variant averages cross-pair scores over 85 four-protein contexts built from disjoint edge pairs. It places zero of six eligible targets in the top 20 of 62 pairs.
