# Four-protein distance demonstration

This small example illustrates the experiment in sections 4.1–4.3 of the thesis. The [network](network.json) contains 32 yeast proteins, 49 undirected associations and 15 manually assigned GO concepts with simplified parent relationships. The 3D explorer loads the same data under **Separate example**. The main benchmark uses a different cohort.

Run from the project root to regenerate [comparison.csv](comparison.csv).

```sh
node examples/proteasome/compare.cjs > /tmp/proteasome-comparison.csv
```

The script shuffles disjoint pairs of edges and selects 120 four-protein groups. Each layout contains only those two protein edges. We take 180 steps, then measure the four cross-pairs and divide by the largest protein distance in that layout. GO adds annotation springs. PPI uses the protein edges alone. The two settings share the initial seed for each group. The 960 rows include repeat observations of individual pairs. A zero in `recorded` means the pair was absent from this excerpt. The live explorer uses reservoir sampling for larger networks and can select different groups.

## Optional update

The [refresh utility](refresh.py) reads UniProtKB text records and a GO OBO file. Supplying both files keeps it offline.

```sh
python3 examples/proteasome/refresh.py --records proteins.txt --obo go-basic.obo
```

Without local files, the utility requests current UniProtKB and GO records. Check for missing or obsolete accessions and changes to source formats. Use `--no-ipi` to omit IPI annotations. Import the new `updated.json` into the explorer. Refreshing this example does not change any benchmark inputs.

The binary interaction excerpt and GO terms are adapted from [UniProtKB](https://www.uniprot.org/help/binary_interactions) and the [Gene Ontology Consortium](https://geneontology.org/) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Illustrative entries include [RPT5](https://www.uniprot.org/uniprotkb/P33297/entry), [NAS2](https://www.uniprot.org/uniprotkb/P40555/entry) and [RPN10](https://www.uniprot.org/uniprotkb/P38886/entry). See [additional data credits](../../data/README.md).
