# Neural Common Neighbor, compact reconstruction

This independent implementation follows Xiyuan Wang, Haotong Yang and Muhan Zhang, *Neural Common Neighbor with Completion for Link Prediction*, ICLR 2024, [paper](https://proceedings.iclr.cc/paper_files/paper/2024/file/3efb4bdc6bfe13e1ff95b4407c37961d-Paper-Conference.pdf), page 13, equations 16–18. The [authors’ implementation](https://github.com/GraphPKU/NeuralCommonNeighbor) distinguishes NCN from NCNC. We use the base NCN architecture, without the separate common-neighbor completion extension.

## Running

Run the command from the repository root with Python 3.11+ and a C++17 compiler. The wrapper compiles a temporary executable and needs no network or third-party packages.

    python3 src/models/ncn.py data/snapshots/2006.json ncn_scores.csv

The input JSON has arrays p and e. The first item in each p entry identifies a protein. The first two fields of each e entry identify the endpoints of a training edge. The wrapper sorts nodes and undirected pairs and ignores loops, duplicate edges, annotations, evidence counts and all additional fields. Output columns a, b, NCN cover every unordered pair. Larger scores have higher priority. For temporal testing exclude all training edges before ranking.

## Specification

- The graph encoder uses identity node features and two graph convolution layers with width 16. Let S be symmetric degree-normalized adjacency including self-loops. The encoder outputs h = S ReLU(S W0 + b0) W1 + b1.
- The pair representation concatenates the elementwise product of the endpoint embeddings with the sum of the embeddings of their common neighbors. Common neighbors come from the undirected training graph after batch edge removal, without self-loops.
- A two-layer MLP with 16 hidden ReLU units and a sigmoid output maps this representation to a scalar.
- Each epoch reshuffles training edges and distributes them over eight batches. Before each update the entire positive batch is removed from both the encoder adjacency and the common-neighbor graph. One nonedge per positive edge is drawn uniformly with replacement from the original input graph's complement. This can include pairs reported later. Future labels play no role in sampling.
- Binary cross-entropy is optimized with Adam, learning rate 0.008, beta values 0.9 and 0.999, epsilon 1e-8, for 32 epochs. Weights use Glorot uniform initialization and biases start at zero. No dropout, validation-based early stopping or future-data model selection is used.
- At inference the encoder uses all input edges. The score averages sigmoid outputs of eight independent runs seeded 47011 through 47018. The scores are rankings, not calibrated probabilities of biological interaction. Class balancing and missing true edges prevent that interpretation.
- This is a small-graph configuration of the published architecture with custom hyperparameters. It does not reproduce the authors’ software, benchmark settings or published accuracy. A temporal yeast comparison concerns only this local configuration.
- At startup an independent numerical gradient check runs on a five-node graph with endpoint and common-neighbor paths. Each update asserts both directions of every positive target edge were removed. Input names and topology suffice to reproduce the scores.
