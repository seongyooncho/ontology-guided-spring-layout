# [Open the interactive research page ↗](https://seongyooncho.github.io/ontology-guided-spring-layout/)

[Orbit & spring demo](https://seongyooncho.github.io/ontology-guided-spring-layout/#model) · [2006 reproduction](https://seongyooncho.github.io/ontology-guided-spring-layout/#reproduction) · [2026 results](https://seongyooncho.github.io/ontology-guided-spring-layout/#results) · [Compare 11 methods](https://seongyooncho.github.io/ontology-guided-spring-layout/#comparison)

## Ontology-Guided Spring Layout

In 2006 I asked whether a 3D drawing could reveal missing protein interactions. Twenty years later I used Astra to reconstruct my model from my master’s thesis after losing the original code. This repository contains the interactive explanation, historical reconstruction, full-network comparisons and reproducible experiments.

To read the whole project offline, open [docs/index.html](docs/index.html) in a browser. The page includes the interactive model, data and charts. Only external references need an internet connection.

## Yeast, human and E. coli

The comparison covers eleven methods and a degree control. It includes the three trial estimates, uncertainty by paper, alternate scores and a CSV export. The [protocol and reproduction guide](experiments/species/README.md) explains the full-network fits and sampled candidate lists. [Downloadable results](results/species/summary.csv) use fractions.

| Network | Nodes | Sampled pairs | Papers evaluated | Our matched win rate (95% interval) | PPI springs | NCN |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Yeast S288c | 5,690 | 10,865 | 4,060 | 65.3% (64.8–65.8%) | 63.3% | 74.1% |
| Human | 19,507 | 47,564 | 21,220 | 61.3% (61.1–61.5%) | 55.0% | 69.5% |
| E. coli K-12 MG1655 | 1,271 | 39 | 17 | 69.5% (59.3–79.5%) | 52.8% | 53.2% |

A win means a reported partner outranked an unreported alternative of similar training degree, with half credit for a tie. Random ordering scores 50%. All models saw the same test tasks within each species. The E. coli estimate rests on 17 papers. Only six sampled pairs retained another training interaction at both ends across all three trials. The paired interval for our advantage over NCN in E. coli includes zero.

## Original 140-protein project

[Study protocol](research/protocol.md) · [Data and attribution](data/README.md) · [Partner ranking](experiments/balanced) · [Primary results](results/balanced/summary.csv)

Expand **Explore the 140-protein network in 3D** under the orbit and spring demo. The explorer lets you select a pair, rotate the network and adjust the pull of Gene Ontology (GO) annotations. These controls affect the live scene only.

## How the layout works

GO terms move along horizontal circles. Their height represents depth in the ontology, and their radius depends on their position within a layer. Proteins move freely in three dimensions. Springs pull together proteins with a recorded association and connect each protein to its GO terms. We rank unconnected pairs by their mean normalized distance across several initial layouts. Closer pairs rank higher.

The original UIS data export and Java implementation were unavailable. This repository contains a reconstruction based on the published description, with its own numerical choices and a new evaluation. The project name describes this reconstruction.

### Choosing the spring strength

The GO spring coefficient is a parameter of the 2006 layout. Section 4.4 of the thesis discusses optimizing weights as the input size varies. In this reconstruction we choose it using only each training graph. The thesis used four-protein samples. The scores below come from the current panel and evaluation.

At 10% strength, every protein–GO spring uses a coefficient of 0.0067 instead of 0.067. Changing the weight preserves the eligible annotations. The random-link split keeps all 2,031, while the paper split first filters the evidence. The PPI spring coefficient stays at 0.09. [Selection procedure, diagnostics and saved inputs](experiments/go_weight/README.md)

## Reproduce the 140-protein comparison

Use Python 3.11 or later and Node.js 20 or later. The full run also needs a POSIX shell and a C++17 compiler available as `c++`. The project uses standard libraries and runs without a network connection. No package installation or GPU is required.

```sh
python3 run.py check
```

This command regenerates the splits, metrics, rankings and the single-page site and internal research archive from the archived scores. It checks the tables and public page against the committed versions, runs the unit tests and exercises the controls in a simulated DOM.

```sh
python3 run.py full
```

This command starts from the panel snapshots and annotation evidence, fits the models, selects weights on the training folds, runs the layouts with four workers, evaluates the predictions and reports which output files match the reference exactly. Numerical differences can occur across compilers and platforms. The two runs write to separate directories under `build/` and leave the reference files intact.

| Task | Command |
| --- | --- |
| Refit all three partner-ranking repetitions | `python3 run.py partners` |
| Refit only the paper holdout, including all eleven methods | `python3 run.py papers` |
| Recompute spring weight selection and diagnostics with resumable layouts | `python3 run.py weights` |
| Run the Python unit tests only | `python3 run.py test` |
| Generate reports from the stored scores | `python3 run.py build` |
| Regenerate the checked-in site after editing the templates | `python3 run.py site` |
| Verify and extract the nine upstream files | [Source instructions](data/README.md#rebuild-from-upstream-archives) |
| Score predictions from another model | [Evaluation instructions](research/protocol.md#evaluate-another-model) |

## Results on the 2026 network

### Equal weight per paper

**Given a protein, can a model pick out its hidden partner from alternatives with a similar number of known partners?** We held out entire papers and their GO evidence. Across three five-fold partitions, we tested the same 350 pairs from 83 papers with comparable alternatives in every partition. A paper with one eligible pair has the same weight as a paper with 153. Our layout chose its GO multiplier using only the outer training papers. [Read the design and the limitations](experiments/balanced/DESIGN.md).

Matched wins give half credit for ties. Random ranking scores 50%. The 95% intervals resample studies after averaging repetitions. The last two columns use all 352 single-study pairs, comparing one hidden partner at a time with all unreported alternatives for its query protein. Top 5 gives the share recovered in the first five positions.

| Method | Year | Matched wins | 95% interval | All alternatives | Top 5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| [GAE + GO](https://arxiv.org/pdf/1611.07308) | 2016 | 70.9% | 65.6% to 76.0% | 70.8% | 27.6% |
| [GAE](https://arxiv.org/pdf/1611.07308) | 2016 | 70.3% | 65.1% to 75.3% | 71.7% | 28.0% |
| [NCN](https://proceedings.iclr.cc/paper_files/paper/2024/file/3efb4bdc6bfe13e1ff95b4407c37961d-Paper-Conference.pdf) | 2024 | 70.1% | 64.9% to 75.0% | 74.2% | 29.4% |
| [**Spring layout (ours)**](https://doi.org/10.1117/12.704782) | **2006** | 69.0% | 64.8% to 73.3% | 73.2% | 24.3% |
| [PPI springs](https://www.cs.ubc.ca/~will/536E/papers/Eades1984.pdf) | 1984 | 68.7% | 63.6% to 73.7% | 73.5% | 28.2% |
| [Spring layout without IPI](research/protocol.md#study-controls) | 2026\* | 68.1% | 63.7% to 72.4% | 72.1% | 19.8% |
| [Structural LR](https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2026.1966469/full) | 2026 | 67.7% | 62.5% to 72.9% | 71.4% | 27.9% |
| [GO overlap](research/protocol.md#study-controls) | 2026\* | 67.5% | 62.1% to 72.8% | 71.1% | 19.1% |
| [Common neighbors](https://www.cs.cornell.edu/home/kleinber/cikm03-link.pdf#page=5) | 2003 | 67.4% | 62.5% to 72.2% | 70.4% | 27.5% |
| [L3N′](https://pmc.ncbi.nlm.nih.gov/articles/PMC9945744/) | 2023 | 67.4% | 62.1% to 72.5% | 70.9% | 27.7% |
| [GO springs](research/protocol.md#study-controls) | 2026\* | 62.3% | 57.1% to 67.4% | 64.4% | 18.3% |

The degree-product control scored 51.9% on matched comparisons. The [paired difference](results/balanced/comparisons.csv) between our layout and PPI alone was **+0.3 percentage points (95% interval -2.7 to +3.5)**. Against NCN it was -1.0 percentage points (95% interval -4.4 to +2.4). The intervals summarize the sensitivity of these results to the choice of papers on this panel. All three assignments reuse the same underlying studies.

Our layout scored 70.0%, 69.1%, 68.1% in the three partitions. [Omitting one study at a time](results/balanced/influence.csv) from the average while leaving fitted scores fixed gave a range of 68.7% to 69.8%. This retrospective ranking test does not estimate the probability of a direct physical interaction.

### Whole papers

Expand **Benchmark on the original 140-protein panel** in section 5, then choose **Whole papers by fold** to inspect the earlier analysis. We assigned 497 papers to five groups. For each test we rebuilt the network and removed GO evidence citing any test paper. Of 1,051 links, **391** disappeared in exactly one fold. The other 660 had support in multiple groups and always remained in training. All methods ranked the same missing links against 8,679 unreported pairs in each fold.

The table is sorted by mean average precision (AP). The first recall column gives every fold equal weight. The second gives every hidden pair equal weight across five separate top-100 lists. The [protocol and source files](experiments/by_paper) include the full paper assignment and per-pair scores.

| Method | Year | AP | Rank AUC | Mean hits at 100 | Mean recall at 100 | Pooled recall at 100 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [L3N′](https://pmc.ncbi.nlm.nih.gov/articles/PMC9945744/) | 2023 | 0.149 | 0.780 | 18.4 | 10.30% | 23.53% |
| [Common neighbors](https://www.cs.cornell.edu/home/kleinber/cikm03-link.pdf#page=5) | 2003 | 0.131 | 0.781 | 16.9 | 10.65% | 21.63% |
| [NCN](https://proceedings.iclr.cc/paper_files/paper/2024/file/3efb4bdc6bfe13e1ff95b4407c37961d-Paper-Conference.pdf) | 2024 | 0.119 | 0.803 | 15.2 | 9.51% | 19.44% |
| [Structural LR](https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2026.1966469/full) | 2026 | 0.110 | 0.809 | 12.6 | 7.75% | 16.11% |
| [PPI springs](https://www.cs.ubc.ca/~will/536E/papers/Eades1984.pdf) | 1984 | 0.071 | 0.775 | 9.4 | 8.51% | 12.02% |
| [**Spring layout (ours)**](https://doi.org/10.1117/12.704782) | **2006** | 0.070 | 0.768 | 9.2 | 9.47% | 11.76% |
| [GAE + GO](https://arxiv.org/pdf/1611.07308) | 2016 | 0.069 | 0.699 | 11.2 | 10.39% | 14.32% |
| [GAE](https://arxiv.org/pdf/1611.07308) | 2016 | 0.062 | 0.709 | 9.4 | 7.53% | 12.02% |
| [GO overlap](research/protocol.md#study-controls) | 2026\* | 0.057 | 0.691 | 7.8 | 7.17% | 9.97% |
| [GO springs](research/protocol.md#study-controls) | 2026\* | 0.030 | 0.654 | 5.4 | 9.00% | 6.91% |
| [Spring layout without IPI](research/protocol.md#study-controls) | 2026\* | 0.029 | 0.739 | 4.2 | 5.26% | 5.37% |

The spring layout chose GO strengths of 10%, 0%, 10%, 0% and 5%. It recovered **46 of 391** targets across the five lists. PPI springs recovered 47 and NCN recovered 76. The test folds contained 26, 26, 51, 70 and 218 hidden pairs. These sizes limit even perfect ranking to 54.6 hits per 100 on average. Random selection would average 0.89.

One [study](https://pubmed.ncbi.nlm.nih.gov/37968396/) supplied the only reports for 153 targets. NCN found 50 of these and the layout found 18. On the other 238 targets the original lists contained 26 NCN hits and 28 layout hits. This [breakdown](results/by_paper/study_hits.csv) illustrates why the comparison is sensitive to the papers in the sample.

### Random links

We hid each of 1,051 physical associations once in five folds. For each test fold we selected the GO strength by mean Hits@100 across four inner folds of the remaining links. Other methods kept their existing settings. Each method ranked the same pairs within a fold. Values are fold means, sorted by average precision (AP). The last column gives the mean and sample standard deviation of hits in the first 100 positions.

| Method | Year | AP | Rank AUC | Hits at 100 |
| --- | ---: | ---: | ---: | ---: |
| [NCN](https://proceedings.iclr.cc/paper_files/paper/2024/file/3efb4bdc6bfe13e1ff95b4407c37961d-Paper-Conference.pdf) | 2024 | 0.736 | 0.952 | 90.0 ± 2.5 |
| [Structural LR](https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2026.1966469/full) | 2026 | 0.700 | 0.944 | 88.6 ± 0.9 |
| [Common neighbors](https://www.cs.cornell.edu/home/kleinber/cikm03-link.pdf#page=5) | 2003 | 0.650 | 0.934 | 87.5 ± 2.5 |
| [GAE](https://arxiv.org/pdf/1611.07308) | 2016 | 0.643 | 0.931 | 80.0 ± 3.2 |
| [L3N′](https://pmc.ncbi.nlm.nih.gov/articles/PMC9945744/) | 2023 | 0.631 | 0.934 | 84.2 ± 4.3 |
| [GAE + GO](https://arxiv.org/pdf/1611.07308) | 2016 | 0.619 | 0.928 | 77.8 ± 6.0 |
| [**Spring layout (ours)**](https://doi.org/10.1117/12.704782) | **2006** | **0.510** | **0.940** | **67.4 ± 5.9** |
| [PPI springs](https://www.cs.ubc.ca/~will/536E/papers/Eades1984.pdf) | 1984 | 0.484 | 0.935 | 64.0 ± 2.8 |
| [GO overlap](research/protocol.md#study-controls) | 2026\* | 0.328 | 0.864 | 53.7 ± 3.1 |
| [Spring layout without IPI](research/protocol.md#study-controls) | 2026\* | 0.238 | 0.902 | 34.8 ± 6.9 |
| [GO springs](research/protocol.md#study-controls) | 2026\* | 0.134 | 0.733 | 26.2 ± 4.1 |

Years refer to the [cited methods](research/protocol.md#methods). Our date comes from the 2006 thesis. Its table entry links to the related SPIE paper. [Read the conference abstract on PDF page 109](https://www.imaging.org/common/uploaded%20files/pdfs/Conferences/ElectronicImaging/Abstracts/ei07%20final-abstract%20L.pdf#page=109). An asterisk marks controls defined for this 2026 comparison.

The [selected weights](results/go_weight/selection.csv) were 10%, 2.5%, 1%, 10% and 25%. They recovered 75, 64, 65, 72 and 61 hidden links in the first 100, respectively. The layout beat PPI springs in three of five folds and averaged 3.4 additional hits. The original reconstruction at 100% GO averaged 50.8. We also explored fixed weights on this panel before the nested analysis. The best fixed weight, 10%, averaged 67.8. Only the nested estimate enters the leaderboard.

The random-link benchmark measures recovery of masked associations. GO annotations stay fixed and can reflect the same studies as the hidden links. The 8,679 pairs without a 2026 record are unlabeled. Physical associations can include indirect membership in a protein complex. The results apply to these implementations and this selected panel.

The [historical tests](research/protocol.md#historical-tests) ask a separate question about later reports. Run `python3 run.py build` and open `build/cached/Ontology-Guided-Spring-Layout-Archive.html` for both time windows and the GO sensitivity analysis.

### Why does common-neighbor counting work here?

In the third random-link test fold, RPN1 and RPN10 still shared 31 recorded partners after their connection was hidden. The median number of shared partners was 15 for hidden links and zero for unreported pairs across the five folds. Of 321 candidate appearances with at least 20 shared partners, 304 were hidden links. In 295 of those 304 cases a single paper reported all three links in at least one triangle. The split separates edges and allows papers to contribute to multiple folds. See the [candidate counts and interpretation](research/protocol.md#common-neighbors) and the [reproducible calculation](scripts/neighbor_profile.py).

## Repository map

| Directory | Contents |
| --- | --- |
| [src/data](src/data) and [data](data) | Extraction scripts, version checksums, panel snapshots, evidence and the exact edge split |
| [src/layout](src/layout) | Seeded graph construction, orbital constraints, C++ solver and batch scripts |
| [src/models](src/models) | NCN, graph autoencoders and L3N′ |
| [src/evaluation](src/evaluation) | Structural baselines, scoring, temporal filters, fold evaluation and independent audit |
| [results/balanced](results/balanced) | Repeated matched ranking, per-paper scores, differences and descriptive intervals |
| [results/by_paper](results/by_paper) | Paper assignments, nested selection, all scores, rankings and sensitivity checks |
| [results/selected](results/selected) | Random-link scores and rankings after selecting GO strength |
| [results/go_weight](results/go_weight) | Inner validation scores, selections, selected pair scores and diagnostics |
| [results/reference](results/reference) | Original fixed-weight scores and coordinates for all eleven methods |
| [examples/proteasome](examples/proteasome) | Standalone 32-protein demonstration and four-protein distance comparisons |
| [experiments](experiments) | Paper holdout, GO strength selection, early 17-protein pilot and historical experiments |
| [research](research) | Evaluation design, limitations and neural model settings |
| [web](web) and [scripts](scripts) | Editable HTML, CSS, JavaScript and the report generator |
| [tests](tests) | Metric tests and simulated browser checks |
| [docs](docs) | Generated offline page served by GitHub Pages |

## Publishing

In **Settings → Pages**, choose **Deploy from a branch**, `main`, `/docs`. The site consists of a single HTML file with embedded data. Make changes in `web/`, run `python3 run.py site`, then run `python3 run.py check` and commit the sources and the generated page together. The optional research report stays outside the Pages directory. All tracked files in a public repository are publicly readable.

## Research credit

- Seongyoon Cho (2006). *A Visualization Method for Ontology Based Verification of Relation Network*. Master’s thesis, sections 3.3–4.4.
- Seongyoon Cho and Jinah Park (2007). [A visualization method for ontology based distance measure on relation network](https://doi.org/10.1117/12.704782). Proceedings of SPIE.

See the [data credits](data/README.md#attribution) and [model references](research/protocol.md#methods). The datasets retain their source terms. No license has been selected for the project code.
