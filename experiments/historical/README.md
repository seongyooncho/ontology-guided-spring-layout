# Historical experiments

These diagnostics reconstruct sections 4.2–4.3 of Seongyoon Cho’s 2006 thesis on a proxy panel. Exact UIS inputs and the original program were unavailable. The 2026 five-fold experiment uses a different evaluation design.

From the repository root, with Python 3.11+, Node.js 20+, C++17 and a POSIX shell, run either command.

    sh experiments/historical/run.sh
    sh experiments/historical/run.sh pilot

The first command runs both experiments. The second runs just the 17-protein control. Both stage supplied inputs from `data/` and shared code from `src/layout/` under `build/historical/`. Allow about 200 MB for intermediate files. The small tables in `reference/` come from the original reconstruction run with Apple Clang, Python 3.14 and Node 24. Different math libraries may affect close rankings.

## Page comparison

The data for section 3 of the site are in [reference/distances.json](reference/distances.json). The two thesis means come from pages 28–29. The `mean`, `rel` and `distinct` fields are the corresponding values from the reconstruction’s `results.json` under `dist`. To express the gap as a fraction, subtract the reported mean divided by the unreported mean from one. Keep the raw and per-layout calculations separate. The original scaling convention is uncertain.

## Four proteins per draw

The generator draws two disjoint recorded interactions 4,000 times from the 2006 panel. Four cross-pairs per draw produce 16,000 observations per variant. The solver runs 600 updates per layout. Local uses the four proteins’ induced GO hierarchy, Component restricts protein repulsion to the two input edges, and LocalPPI omits the ontology. The Raw suffix means unscaled distance. The other scores divide by the largest protein distance in that layout.

- `local.csv` records all draws. The same protein pair can occur repeatedly. The 3,921 known and 12,079 unlisted observations include dependent samples.
- `balanced.csv` samples 3,200 observations of each class without replacement using seed 2006. Mean raw distances were 0.25384 and 0.50846 respectively. The cube column divides by √3 for illustration. The original normalization is uncertain.
- `summary.csv` aggregates repeated observations by unique pair for the later-report comparison. The Local sample contains 3,499 eligible pairs and 297 later reports. Rank AUC was 0.8103 for LocalRaw and 0.6398 for Local. Full refers to the separate 140-protein panel. The legacy model key Mobile denotes the reconstructed spring layout.
- `seed_tests.csv` reports the 32 individual full-panel runs. `backfill.csv`, `candidates.csv`, `frozen_ranks.csv` and `results.json` provide the eligibility decisions, rankings and distributions. See `data/versions.csv` for archive provenance. Unlisted pairs have unknown status.

## 17-protein scale control

The 16 hand-selected edges and simplified categories in `diagnostic.cjs` draw on [Fu et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC125776/), [Cagney et al.](https://doi.org/10.1152/physiolgenomics.2001.7.1.27) and [Sharon et al.](https://doi.org/10.1371/journal.pbio.0040267). The program enumerates disjoint input-edge pairs and compares manual categories with archived GO annotations over 100 seeds.

All seven target pairs from the [2012 cross-link study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3518129/) already had association evidence in BioGRID 2.0.23. Only six appeared among the 62 scored candidates. Their ranks and earlier publication IDs are in `diagnosis.csv`. Manual rank AUC changed from 0.774 to 0.074 after diameter normalization. This comparison tests sensitivity to scaling. It cannot establish future discovery.
