// NCN, Wang et al., ICLR 2024, equations 16-18. Independent small-graph
// implementation. Compile with a C++17 compiler. Only input is the undirected
// training graph.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>
using namespace std;
constexpr int H = 16, M = 16, FOLDS = 8, EPOCHS = 32, SEEDS = 8;
constexpr double LR = .008;
using Pair = pair<int, int>;
using Row = array<double, H>;
using Nodes = vector<Row>;

struct RNG {
  mt19937 gen;
  RNG(uint32_t seed) : gen(seed) {}
  double sample(double range) {
    return (double(gen()) * (2. / 4294967296.) - 1) * range;
  }
  // Reject out-of-range draws for an exactly uniform integer on [0,n).
  unsigned pick(unsigned n) {
    auto lim = (uint64_t(1) << 32) / n * n;
    uint32_t x;
    do {
      x = gen();
    } while (x >= lim);
    return x % n;
  }
  void permute(vector<Pair> &p) {
    for (unsigned i = p.size(); i > 1; --i)
      swap(p[i - 1], p[pick(i)]);
  }
};
struct Param {
  vector<double> x, g, u, v;
  Param(int n) : x(n), g(n), u(n), v(n) {}
  void init(RNG &r, double scale) {
    for (double &a : x)
      a = r.sample(scale);
  }
  void update(int t, double inv) {
    const double ufix = 1 / (1 - pow(.9, t)), vfix = 1 / (1 - pow(.999, t));
    for (size_t i = 0; i < x.size(); i++) {
      const double z = g[i] * inv;
      u[i] = .9 * u[i] + .1 * z;
      v[i] = .999 * v[i] + .001 * z * z;
      x[i] -= LR * (u[i] * ufix) / (sqrt(v[i] * vfix) + 1.e-8);
      g[i] = 0;
    }
  }
};
struct Graph {
  int n;
  vector<vector<uint8_t>> links;
  vector<vector<int>> nbr;
  vector<vector<pair<int, double>>> norm;
  Graph(int n, const vector<Pair> &e, int omit = -1)
      : n(n), links(n, vector<uint8_t>(n)), nbr(n), norm(n) {
    for (size_t q = 0; q < e.size(); ++q) {
      if (int(q % FOLDS) == omit)
        continue;
      auto [a, b] = e[q];
      links[a][b] = links[b][a] = 1;
      nbr[a].push_back(b);
      nbr[b].push_back(a);
    }
    for (int i = 0; i < n; i++) {
      norm[i].emplace_back(i, 1. / (1 + nbr[i].size()));
      for (int j : nbr[i])
        norm[i].emplace_back(
            j, 1 / sqrt(double((nbr[i].size() + 1) * (nbr[j].size() + 1))));
    }
  }
};
struct Model {
  int n, step = 0;
  // Node identity features allow W_0 to be directly indexed.
  Param w0, b0, w1, b1, hidden, bh, out, bout;
  Nodes h0, sh0, h, dh;
  Model(int n, RNG &rng)
      : n(n), w0(n * H), b0(H), w1(H * H), b1(H), hidden(2 * H * M), bh(M),
        out(M), bout(1), h0(n), sh0(n), h(n), dh(n) {
    w0.init(rng, sqrt(6. / (n + H)));
    w1.init(rng, sqrt(6. / (H + H)));
    hidden.init(rng, sqrt(6. / (2 * H + M)));
    out.init(rng, sqrt(6. / (M + 1)));
  }
  void encode(const Graph &g) {
    for (int i = 0; i < n; i++) {
      h0[i].fill(0);
      sh0[i].fill(0);
      dh[i].fill(0);
      for (auto [j, s] : g.norm[i])
        for (int f = 0; f < H; f++)
          h0[i][f] += s * w0.x[j * H + f];
      for (int f = 0; f < H; f++)
        h0[i][f] = max(0., h0[i][f] + b0.x[f]);
    }
    for (int i = 0; i < n; i++) {
      for (auto [j, s] : g.norm[i])
        for (int f = 0; f < H; f++)
          sh0[i][f] += s * h0[j][f];
      for (int f = 0; f < H; f++) {
        double z = b1.x[f];
        for (int k = 0; k < H; k++)
          z += w1.x[f * H + k] * sh0[i][k];
        h[i][f] = z;
      }
    }
  }
  // y=-1 requests inference only. The structural summation does not use
  // diagonal links.
  double predict(const Graph &g, int a, int b, int y = -1) {
    if (g.nbr[a].size() > g.nbr[b].size())
      swap(a, b);
    array<double, H * 2> z{}, dz{};
    array<double, M> u{};
    for (int k = 0; k < H; k++)
      z[k] = h[a][k] * h[b][k];
    for (int j : g.nbr[a])
      if (g.links[b][j])
        for (int k = 0; k < H; k++)
          z[H + k] += h[j][k];
    double logit = bout.x[0];
    for (int t = 0; t < M; t++) {
      double v = bh.x[t];
      for (int k = 0; k < 2 * H; k++)
        v += hidden.x[t * 2 * H + k] * z[k];
      u[t] = max(0., v);
      logit += out.x[t] * u[t];
    }
    double pred = 1 / (1 + exp(-logit));
    if (y < 0)
      return pred;
    double dl = pred - y;
    bout.g[0] += dl;
    for (int t = 0; t < M; t++)
      if (u[t] > 0) {
        out.g[t] += dl * u[t];
        const double du = dl * out.x[t];
        bh.g[t] += du;
        for (int k = 0; k < 2 * H; k++) {
          hidden.g[t * 2 * H + k] += du * z[k];
          dz[k] += du * hidden.x[t * 2 * H + k];
        }
      }
    for (int k = 0; k < H; k++) {
      dh[a][k] += h[b][k] * dz[k];
      dh[b][k] += h[a][k] * dz[k];
    }
    for (int j : g.nbr[a])
      if (g.links[b][j])
        for (int k = 0; k < H; k++)
          dh[j][k] += dz[k + H];
    return pred;
  }
  void backprop(const Graph &g) {
    Nodes d0(n);
    for (int i = 0; i < n; i++) {
      Row ds{};
      for (int f = 0; f < H; f++) {
        double grad = dh[i][f];
        b1.g[f] += grad;
        for (int k = 0; k < H; k++) {
          w1.g[f * H + k] += grad * sh0[i][k];
          ds[k] += grad * w1.x[f * H + k];
        }
      }
      for (auto [j, s] : g.norm[i])
        for (int k = 0; k < H; k++)
          d0[j][k] += s * ds[k];
    }
    for (int i = 0; i < n; i++) {
      for (int k = 0; k < H; k++)
        if (h0[i][k] > 0)
          b0.g[k] += d0[i][k];
        else
          d0[i][k] = 0;
      for (auto [j, s] : g.norm[i])
        for (int k = 0; k < H; k++)
          w0.g[j * H + k] += s * d0[i][k];
    }
  }
  void update(int samples) {
    ++step;
    for (Param *p : {&w0, &b0, &w1, &b1, &hidden, &bh, &out, &bout})
      p->update(step, 1. / samples);
  }
};
// Check a full gradient path through both endpoint products and a common
// neighbor.
void check() {
  RNG rng(233);
  vector<Pair> edges = {{0, 1}, {1, 2}, {2, 3}, {1, 4}};
  Graph g(5, edges);
  Model m(5, rng);
  auto loss = [&]() {
    m.encode(g);
    return -log(m.predict(g, 0, 2)) - log(1 - m.predict(g, 0, 3));
  };
  m.encode(g);
  m.predict(g, 0, 2, 1);
  m.predict(g, 0, 3, 0);
  m.backprop(g);
  for (Param *p :
       {&m.w0, &m.b0, &m.w1, &m.b1, &m.hidden, &m.bh, &m.out, &m.bout})
    for (size_t q = 0; q < p->x.size(); q++) {
      double x = p->x[q], eps = 1e-6;
      p->x[q] = x + eps;
      double a = loss();
      p->x[q] = x - eps;
      double b = loss();
      p->x[q] = x;
      if (abs((a - b) / (2 * eps) - p->g[q]) > 1.e-6)
        throw runtime_error("NCN gradient check failed");
    }
}
int main() {
  check();
  int n, m;
  if (scanf("%d%d", &n, &m) != 2)
    return 2;
  vector<Pair> edges(m);
  for (auto &[a, b] : edges)
    if (scanf("%d%d", &a, &b) != 2)
      return 2;
  Graph full(n, edges);
  vector<Pair> absent;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++)
      if (!full.links[i][j])
        absent.emplace_back(i, j);
  vector<double> score(n * n);
  for (int seed = 0; seed < SEEDS; seed++) {
    RNG rng(47011 + seed);
    Model net(n, rng);
    vector<Pair> shuffled = edges;
    for (int epoch = 0; epoch < EPOCHS; epoch++) {
      rng.permute(shuffled);
      for (int fold = 0; fold < min(m, FOLDS); fold++) {
        Graph train(n, shuffled, fold);
        net.encode(train);
        int count = 0;
        for (int i = fold; i < m; i += FOLDS) {
          auto [a, b] = shuffled[i];
          if (train.links[a][b] || train.links[b][a])
            throw runtime_error("Target leakage");
          net.predict(train, a, b, 1);
          auto [c, d] = absent[rng.pick(absent.size())];
          net.predict(train, c, d, 0);
          count += 2;
        }
        net.backprop(train);
        net.update(count);
      }
    }
    net.encode(full);
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++)
        score[n * i + j] += net.predict(full, i, j) / SEEDS;
  }
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++)
      printf("%.17g\n", score[n * i + j]);
}
