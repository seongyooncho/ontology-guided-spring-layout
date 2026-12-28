# Ontology-Guided Spring Layout

**Can a 3D drawing of a protein network help recover missing links?** This project revisits Seongyoon Cho’s 2006 master’s thesis using a fixed panel of 140 budding yeast proteins. It includes an interactive explorer, the layout solver, eleven scoring methods in total, and the data needed to repeat the comparison offline.

[Open the interactive project](https://seongyooncho.github.io/ontology-guided-spring-layout/) · [Study protocol](research/protocol.md) · [Data and attribution](data/README.md) · [Per-fold results](results/selected/fold_metrics.csv)

Open [docs/index.html](docs/index.html) in a browser from a local checkout to use the site offline. The 3D explorer lets you select a pair, rotate the network and adjust the pull of Gene Ontology (GO) annotations. These controls affect the live scene only.

## How the layout works

GO terms move along horizontal circles. Their height represents depth in the ontology, and their radius depends on their position within a layer. Proteins move freely in three dimensions. Springs pull together proteins with a recorded association and connect each protein to its GO terms. We rank unconnected pairs by their mean normalized distance across several initial layouts. Closer pairs rank higher.

The original UIS data export and Java implementation were unavailable. This repository contains a reconstruction based on the published description, with its own numerical choices and a new evaluation. The project name describes this reconstruction.

### Choosing the spring strength

The GO spring coefficient is a parameter of the 2006 layout. Section 4.4 of the thesis discusses optimizing weights as the input size varies. In this reconstruction we choose it using only each training graph. The thesis used four-protein samples. The scores below come from the current panel and evaluation.

At 10% strength, every protein–GO spring uses a coefficient of 0.0067 instead of 0.067. All 2,031 annotations stay in the 2026 graph. The PPI spring coefficient stays at 0.09. [Selection procedure, diagnostics and saved inputs](experiments/go_weight/README.md)

## Reproduce the comparison

Use Python 3.11 or later and Node.js 20 or later. The full run also needs a POSIX shell and a C++17 compiler available as `c++`. The project uses standard libraries and runs without a network connection. No package installation or GPU is required.

```sh
python3 run.py check
```

This command regenerates the split, metrics, rankings and both HTML reports from the archived scores. It checks the tables and public page against the committed versions, runs the unit tests and exercises the controls in a simulated DOM.

```sh
python3 run.py full
```

This command starts from the panel snapshots and annotation evidence, fits the models, selects weights on the training folds, runs the layouts with four workers, evaluates the predictions and reports which output files match the reference exactly. Numerical differences can occur across compilers and platforms. The two runs write to separate directories under `build/` and leave the reference files intact.

| Task | Command |
| --- | --- |
| Recompute spring weight selection and diagnostics with resumable layouts | `python3 run.py weights` |
| Run the Python unit tests only | `python3 run.py test` |
| Generate reports from the stored scores | `python3 run.py build` |
| Regenerate the checked-in site after editing the templates | `python3 run.py site` |
| Verify and extract the nine upstream files | [Source instructions](data/README.md#rebuild-from-upstream-archives) |
| Score predictions from another model | [Evaluation instructions](research/protocol.md#evaluate-another-model) |

## Results on the 2026 network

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

The benchmark measures recovery of masked associations. GO annotations stay fixed and can reflect the same studies as the hidden links. The 8,679 pairs without a 2026 record are unlabeled. Physical associations can include indirect membership in a protein complex. The results apply to these implementations and this selected panel.

The [historical tests](research/protocol.md#historical-tests) ask a separate question about later reports. Run `python3 run.py build` and open `build/cached/Ontology-Guided-Spring-Layout-Archive.html` for both time windows and the GO sensitivity analysis.

### Why does common-neighbor counting work here?

In the third test fold, RPN1 and RPN10 still shared 31 recorded partners after their connection was hidden. The median number of shared partners was 15 for hidden links and zero for unreported pairs across the five folds. Of 321 candidate appearances with at least 20 shared partners, 304 were hidden links. In 295 of those 304 cases a single paper reported all three links in at least one triangle. The split separates edges and allows papers to contribute to multiple folds. See the [candidate counts and interpretation](research/protocol.md#common-neighbors) and the [reproducible calculation](scripts/neighbor_profile.py).

## Repository map

| Directory | Contents |
| --- | --- |
| [src/data](src/data) and [data](data) | Extraction scripts, version checksums, panel snapshots, evidence and the exact edge split |
| [src/layout](src/layout) | Seeded graph construction, orbital constraints, C++ solver and batch scripts |
| [src/models](src/models) | NCN, graph autoencoders and L3N′ |
| [src/evaluation](src/evaluation) | Structural baselines, scoring, temporal filters, fold evaluation and independent audit |
| [results/selected](results/selected) | Main scores and rankings after selecting GO strength |
| [results/go_weight](results/go_weight) | Inner validation scores, selections, selected pair scores and diagnostics |
| [results/reference](results/reference) | Original fixed-weight scores and coordinates for all eleven methods |
| [examples/proteasome](examples/proteasome) | Standalone 32-protein demonstration and four-protein distance comparisons |
| [experiments](experiments) | GO strength selection, early 17-protein pilot and historical experiments |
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
