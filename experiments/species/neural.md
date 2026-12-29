# Neural baselines for publication splits

[neural.cpp](neural.cpp) fits [GAE](https://arxiv.org/pdf/1611.07308), GAE with direct Gene Ontology features, and [NCN](https://proceedings.iclr.cc/paper_files/paper/2024/file/3efb4bdc6bfe13e1ff95b4407c37961d-Paper-Conference.pdf) from scratch for each outer training graph. These are compact local implementations. The results describe the training budgets and inputs below. They do not establish the best attainable performance of the published methods.

## Run one fold

From the repository root, compile with a C++17 compiler on a little-endian machine.

```sh
mkdir -p build/species
c++ -O3 -ffp-contract=off -std=c++17 experiments/species/neural.cpp -o build/species/neural64
build/species/neural64 train.txt go.txt queries.bin scores.bin
```

The text files use the same zero-based indices as [the spring solver](orbit.md). The training file starts with the number of proteins and the number of edges. Each subsequent row lists one undirected pair `a b`, with `a < b`. The graph must contain at least one edge and one missing pair. The GO file starts with the number of terms and the number of direct annotations. One row per term lists its parent count followed by the parent indices. The remaining rows each contain a protein index and a term index.

Both binary files are headerless and little-endian. Each input row contains two unsigned 32-bit protein indices with `a < b`. Each output row contains three 32-bit floating-point scores in order **GAE, GAE+GO, NCN**. Row order and duplicates are preserved. For example, NumPy reads the output with `np.fromfile("scores.bin", dtype="<f4").reshape(-1, 3)`.

Higher logits rank first. The sigmoid is monotonic, so ranking directly by logit avoids ties from rounding large sigmoid values to one. These scores have no calibration to the prevalence of experimentally reported interactions.

## Training

The caller removes held-out publication evidence before writing the PPI and GO files. The models receive no publication IDs or evaluation labels. The executable opens the query file only after fitting all three models. Each update uses the whole current graph for propagation and a balanced sample of pairs for binary cross-entropy. Negatives are independent uniform draws with replacement from distinct proteins unconnected in the **outer training graph**. These pairs are unlabeled and can include undisclosed positives. Filtering negatives using future labels would expose test information.

Let `A` be the undirected training adjacency after any update-specific masking. The propagation matrix `S` is the symmetrically normalized adjacency including self-loops, with `D` the degree matrix of `A + I`.

```text
S = D^(-1/2) (A + I) D^(-1/2)
Z = S ReLU(S X W0 + b0) W1 + b1
```

Both hidden and output embeddings have 16 channels. The models use Glorot uniform initialization, initially zero biases, and Adam with β₁ = 0.9, β₂ = 0.999 and ε = 10⁻⁸. Each model gets 64 updates and one fixed initialization per outer fit. No validation or test score controls training duration. The publication assignment seeds change the data split, while the model seeds stay fixed.

| Model | Features X | Decoder | Learning rate | MT19937 seed |
| --- | --- | --- | ---: | ---: |
| GAE | Protein identity | Inner product | 0.010 | 200600 |
| GAE+GO | Sparse binary matrix of direct annotations | Inner product | 0.010 | 200600 |
| NCN | Protein identity | Endpoint product and common-neighbor sum, then MLP | 0.008 | 47011 |

### Graph autoencoders

Both variants fix the encoder biases to zero. At every step, draw `min(32,768, 2m + n)` positives with replacement, where `m` is the number of undirected edges and `n` the number of proteins. Draw the same number of negatives. Each undirected edge has twice the sampling mass of a self-loop, matching the positive entries of the full adjacency reconstruction target. The encoder sees all training edges. GAE+GO uses only directly annotated terms. Parent lines are parsed and checked but do not expand the features. A protein without direct annotations starts with an all-zero input row.

### Neural Common Neighbor

Shuffle the training edges into balanced groups. For `m` training edges, use `min(m, max(8, ceil(m / 16384)))` groups. Each step takes one group as supervised positives and draws an equal number of negatives **before** masking. Remove all supervised positives in both directions, recompute degrees and the propagation graph, and exclude those edges from common-neighbor intersections. Restore the graph after the update. Reshuffle after every pass. Every training edge receives direct supervision at least once for graphs up to 1,048,576 edges.

For a pair `(a,b)`, concatenate the elementwise product of their embeddings with the sum of embeddings of their common neighbors. The decoder applies a learned 16-unit ReLU layer and a scalar output layer. The intersection excludes self-loops. Both encoder and decoder receive gradients. Inference uses the restored outer training graph. To reduce scoring time, the decoder precomputes each common neighbor's contribution to the hidden layer before summation. This linear reordering can introduce small rounding differences.

## Scope and checks

The [small-panel GAE](../../src/models/gae.cpp) uses 32 hidden channels, a full reconstruction loss, 200 updates and ten initializations. The [small-panel NCN](../../src/models/ncn.cpp) uses 32 passes of eight masks and eight initializations on the original panel. The species runs use sparse propagation, one initialization, float32 arithmetic and fixed update budgets. A packed edge membership table costs about `n²/8` bytes, and inference streams 65,536 query rows at a time. Numeric results can vary by compiler and platform.

To check the kernels, compile [neural_check.cpp](neural_check.cpp) on its own with assertions enabled.

```sh
c++ -O3 -ffp-contract=off -std=c++17 experiments/species/neural_check.cpp -o build/species/neural_check
build/species/neural_check
```

The check compares backpropagation with central differences of the inference loss for all three models on a six-node fixture. It also tests common-neighbor lookup, NCN mask restoration, decoder projection and symmetry under swapping endpoints.
