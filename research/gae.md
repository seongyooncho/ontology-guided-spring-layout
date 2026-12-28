# Graph autoencoder baseline

Run the command from the repository root with Python 3.11+ and a C++17 compiler. The wrapper links Apple's Accelerate numerical library on macOS and uses a plain C++ implementation elsewhere.

    python3 src/models/gae.py data/snapshots/2006.json gae_scores.csv

The JSON input contains a protein list p, with each entry [symbol, accession, ...direct GO identifiers], and an edge list e with [symbol 1, symbol 2, ...optional metadata]. The wrapper ignores the extra edge metadata, self-links, parent ontology terms and any other keys. It does not read follow-up labels. It scores all unordered pairs of distinct nodes, including training links. The external evaluation must filter the candidate pool.

## Model

Kipf and Welling, [Variational Graph Auto-Encoders](https://arxiv.org/abs/1611.07308), 2016, equation (4) and Section 2. We reimplemented the deterministic GAE variant. This established neural baseline is adapted to the yeast temporal benchmark.

For symmetric binary training adjacency A, let B = A + I, let D contain row sums of B on its diagonal, and let S = D^(-1/2) B D^(-1/2).

    H = ReLU(S X W0)
    Z = S H W1
    P = sigmoid(Z Zᵀ)

GAE uses the identity matrix as X. GAE_GO uses a binary feature for each unique directly assigned GO term in this snapshot. Multiple annotations to the same term are collapsed. There is no propagation to ancestors, no added identity features and no post-cutoff embedding pretraining. An unannotated node has a zero feature row for GAE_GO.

The encoder uses 32 hidden units and 16 latent coordinates. Both layers omit biases. Each fit uses Glorot uniform initialization, 200 full-batch Adam updates, learning rate 0.01, β1 = 0.9, β2 = 0.999 and ε = 1e−8. We optimize reconstruction of B over all ordered entries including the diagonal, allocating half of the total binary cross-entropy weight to positive entries and the other half to zeros. Training zeros include unknown pairs. This is a modeling assumption, and absence from a future database is not experimental evidence of nonbinding.

## Evaluation choices

The training graph is the complete snapshot supplied to the wrapper. Unlike the original random citation experiment, the study uses a temporal split and a common candidate pool. There is no validation tuning, dropout, weight decay, or early stopping. Each CSV score is the mean of ten independently initialized sigmoid scores, using MT19937 seeds 200600 through 200609. The original paper summarized metrics across runs. Here the average is taken before ranking, so every pair has one score comparable to a layout ensemble. Higher scores indicate stronger affinity under the model and are not calibrated probabilities.

Every invocation checks all 35 weight gradients of a small fixture against centered differences before training. The maximum absolute gradient error must be below 1e−7. Final scores may differ slightly across numerical libraries.
