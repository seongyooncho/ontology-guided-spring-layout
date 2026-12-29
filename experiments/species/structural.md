# Structural scores

Compile and run from the repository root.

```sh
c++ -O3 -std=c++17 -march=native experiments/species/structural.cpp -o build/species/structural
build/species/structural train.txt go.txt query.bin scores.bin
```

The files follow the species benchmark format. Training links are undirected, with one row per distinct non-self pair. Each query is an unobserved pair of zero-based indices with the smaller index first. The query file stores two native-endian unsigned 32-bit integers per pair. Each result stores five native-endian 32-bit floats in the same order as the input queries. Neither binary file has a header. This implementation accepts up to 65,535 nodes.

| Column | Score |
| --- | --- |
| CN | Number of common neighbors |
| LR | Mean probability from ten structural logistic fits |
| L3N | L3N′ with f₁, using the path weights in [l3n.py](../../src/models/l3n.py) |
| JaccardGO | Number of shared direct GO terms divided by the size of the union, with zero for an empty union |
| Degree | Product of the two training degrees |

## Logistic regression

The six features follow [scorer.py](../../src/evaluation/scorer.py). They are common neighbors, neighborhood Jaccard, Adamic–Adar, degree product, smaller degree and larger degree. For each positive example, the feature calculation excludes its own edge. Each of ten fits samples equally many observed and unobserved pairs without replacement within each class, capped at 20,000 per class. This cap limits runtime on large graphs. If fewer observed links are available, every one is used when the unobserved class is large enough.

Sampling uses MT19937 and integer seeds 811 through 820. For small graphs we sample from the complete sorted list of missing edges. For large sparse graphs we use rejection sampling over uniform random pairs to avoid materializing that list. Each fit uses population-standardized features, L2 penalty 1 on the six coefficients and up to fourteen Newton steps. Training uses only the observed network. The model receives no test labels or query frequencies. Its probability outputs are scores for ranking under balanced sampling.

## Length-three paths

For each endpoint x we reuse the local indexing of its neighbors across queries. For a neighbor v of the opposite endpoint y, we retrieve the list of neighbors of v that are adjacent to x. This list determines the right-hand path weight. While visiting each listed u, we accumulate the count of contributing v and the sum of their weights. These give the left-hand weight and its contribution to the total. The calculation retains every length-three path and the original normalization. Grouping queries by endpoint avoids a dense all-pairs score matrix.

On the original 140-node panel, all five outputs matched the Python scores after float32 conversion for all 8,679 missing pairs of the full network and 8,890 candidates of the first masked-edge fold. Different processor and compiler settings can introduce small numerical differences.
