// Subject to the same publication masks as the other species benchmarks.
// Build: c++ -O3 -ffp-contract=off -std=c++17 neural.cpp -o neural
// Run:   ./neural train.txt go.txt queries.bin scores.bin
// All pairs are zero-based. Source files contain only the training graph and
// the available annotations. Neither training nor stopping uses query labels.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

namespace {
using namespace std;
using Clock = chrono::steady_clock;
constexpr int H = 16, GAE_STEPS = 64, NCN_STEPS = 64;
constexpr int GAE_BATCH = 32768, NCN_BATCH = 16384;
using Vec = array<float, H>;
using Rows = vector<Vec>;
struct Pair {
    uint32_t a, b;
};
struct Score {
    float gae, gae_go, ncn;
};
static_assert(sizeof(Pair) == 8 && sizeof(Score) == 12 && numeric_limits<float>::is_iec559);

struct RNG {
    mt19937 gen;
    explicit RNG(unsigned seed) : gen(seed) {}
    unsigned pick(unsigned n) {
        const uint64_t lim = (uint64_t(1) << 32) / n * n;
        uint32_t x;
        do {
            x = gen();
        } while (x >= lim);
        return x % n;
    }
    void shuffle(vector<Pair> &a) {
        for (unsigned i = a.size(); i > 1; --i)
            swap(a[i - 1], a[pick(i)]);
    }
};

inline void add(Vec &dest, const Vec &src, float scale = 1.f) {
    for (int k = 0; k < H; ++k)
        dest[k] += scale * src[k];
}
inline float dot(const Vec &x, const Vec &y) {
    float v = 0;
    for (int k = 0; k < H; ++k)
        v += x[k] * y[k];
    return v;
}
inline float logistic(float x) {
    float e = expf(-fabsf(x));
    return (x < 0 ? e : 1.f) / (1.f + e);
}

struct Param {
    Rows w, g, first, second;
    explicit Param(int n) : w(n), g(n), first(n), second(n) {}
    void init(RNG &rng, int fanin, int fanout) {
        double limit = sqrt(6. / (fanin + fanout));
        for (auto &row : w)
            for (float &v : row)
                v = limit * ((rng.gen() + .5) / 2147483648. - 1.);
    }
    void step(int t, float lr, float scale) {
        const float a = 1. / (1. - pow(.9, t)), b = 1. / (1. - pow(.999, t));
        for (size_t i = 0; i < w.size(); ++i) {
            for (int j = 0; j < H; ++j) {
                float x = g[i][j] * scale;
                float &m = first[i][j];
                float &v = second[i][j];
                m = .9f * m + .1f * x;
                v = .999f * v + .001f * x * x;
                w[i][j] -= lr * (a * m) / (sqrtf(b * v) + 1.e-8f);
                g[i][j] = 0;
            }
        }
    }
};

struct Link {
    unsigned j;
    float s;
};

// Sparse symmetric message passing plus one membership bit per ordered pair.
// Masking changes both the propagation matrix and the neighbor intersections.
struct Graph {
    unsigned n, stride;
    vector<Pair> edges;
    vector<vector<unsigned>> all;
    vector<uint64_t> bits;
    vector<vector<Link>> adj;
    vector<unsigned> degree;
    vector<float> norm;
    explicit Graph(unsigned size)
        : n(size), stride((n + 63) / 64), all(n), bits(size_t(n) * stride), adj(n), degree(n), norm(n) {}
    bool has(unsigned a, unsigned b) const { return (bits[size_t(a) * stride + (b >> 6)] >> (b & 63)) & 1; }
    void toggle(unsigned a, unsigned b) {
        bits[size_t(a) * stride + (b >> 6)] ^= uint64_t(1) << (b & 63);
        bits[size_t(b) * stride + (a >> 6)] ^= uint64_t(1) << (a & 63);
    }
    void insert(unsigned a, unsigned b) {
        if (a >= b || b >= n || has(a, b))
            throw runtime_error("Invalid or repeated edge");
        edges.push_back({a, b});
        all[a].push_back(b);
        all[b].push_back(a);
        toggle(a, b);
        ++degree[a];
        ++degree[b];
    }
    void build() {
        for (unsigned i = 0; i < n; ++i)
            norm[i] = 1.f / sqrtf(1 + degree[i]);
        for (unsigned i = 0; i < n; ++i) {
            auto &r = adj[i];
            r.clear();
            r.reserve(all[i].size());
            for (unsigned j : all[i])
                if (has(i, j))
                    r.push_back({j, norm[i] * norm[j]});
        }
    }
    void propagate(const Rows &x, Rows &y) const {
        for (unsigned i = 0; i < n; ++i) {
            Vec row{};
            add(row, x[i], norm[i] * norm[i]);
            for (auto p : adj[i])
                add(row, x[p.j], p.s);
            y[i] = row;
        }
    }
    Pair negative(RNG &rng) const {
        while (true) {
            unsigned a = rng.pick(n), b = rng.pick(n);
            if (a != b && !has(a, b))
                return {a, b};
        }
    }
    template <class F> inline void common(unsigned a, unsigned b, F visit) const {
        if (degree[a] > degree[b])
            swap(a, b);
        const uint64_t *lookup = bits.data() + size_t(b) * stride;
        for (const Link &edge : adj[a]) {
            unsigned j = edge.j;
            if ((lookup[j >> 6] >> (j & 63)) & 1)
                visit(j);
        }
    }
};

struct Features {
    unsigned count = 0;
    vector<Pair> entries;
    // Compact only the columns participating in direct annotations.
    Features(istream &src, unsigned n) {
        unsigned t, l;
        if (!(src >> t >> l))
            throw runtime_error("Invalid GO header");
        for (unsigned i = 0; i < t; ++i) {
            unsigned k, j;
            if (!(src >> k) || k > t)
                throw runtime_error("Invalid GO degree");
            for (unsigned a = 0; a < k; ++a)
                if (!(src >> j) || j >= t)
                    throw runtime_error("Invalid GO parent");
        }
        vector<int> col(t, -1);
        entries.reserve(l);
        for (unsigned i = 0; i < l; ++i) {
            unsigned a, b;
            if (!(src >> a >> b) || a >= n || b >= t)
                throw runtime_error("Invalid GO link");
            if (col[b] < 0)
                col[b] = count++;
            entries.push_back({a, unsigned(col[b])});
        }
        sort(entries.begin(), entries.end(),
             [](auto x, auto y) { return x.a == y.a ? x.b < y.b : x.a < y.a; });
        entries.erase(
            unique(entries.begin(), entries.end(), [](auto x, auto y) { return x.a == y.a && x.b == y.b; }),
            entries.end());
    }
};

// Z = S ReLU(S X W0 + b0) W1 + b1. X is identity or sparse binary GO.
// GAE does not use either bias. The transpose of S is S in the backward pass.
struct Encoder {
    unsigned n;
    const Features *go;
    bool bias;
    Param w0, w1, b0{1}, b1{1};
    Rows temp, h, sh, z, dz, ds;
    Encoder(unsigned size, const Features *x, bool use_bias, RNG &rng)
        : n(size), go(x), bias(use_bias), w0(go ? go->count : n), w1(H), temp(n), h(n), sh(n), z(n), dz(n),
          ds(n) {
        w0.init(rng, w0.w.size(), H);
        w1.init(rng, H, H);
    }
    void forward(const Graph &g) {
        if (go) {
            fill(temp.begin(), temp.end(), Vec{});
            for (auto p : go->entries)
                add(temp[p.a], w0.w[p.b]);
        }
        g.propagate(go ? temp : w0.w, h);
        for (auto &x : h)
            for (int j = 0; j < H; ++j)
                x[j] = max(0.f, x[j] + b0.w[0][j]);
        g.propagate(h, sh);
        for (unsigned i = 0; i < n; ++i) {
            Vec val = b1.w[0];
            for (int j = 0; j < H; ++j)
                add(val, w1.w[j], sh[i][j]);
            z[i] = val;
            dz[i].fill(0);
        }
    }
    void backward(const Graph &g) {
        for (unsigned i = 0; i < n; ++i) {
            if (bias)
                add(b1.g[0], dz[i]);
            for (int j = 0; j < H; ++j) {
                ds[i][j] = dot(dz[i], w1.w[j]);
                add(w1.g[j], dz[i], sh[i][j]);
            }
        }
        g.propagate(ds, temp);
        for (unsigned i = 0; i < n; ++i) {
            auto &x = temp[i];
            const Vec &pre = h[i];
            for (int j = 0; j < H; ++j)
                if (pre[j] <= 0.f)
                    x[j] = 0.f;
            if (bias)
                add(b0.g[0], x);
        }
        g.propagate(temp, ds);
        if (go) {
            for (auto p : go->entries)
                add(w0.g[p.b], ds[p.a]);
        } else
            w0.g.swap(ds);
    }
    void step(int t, float lr, float scale) {
        w0.step(t, lr, scale);
        w1.step(t, lr, scale);
        if (bias) {
            b0.step(t, lr, scale);
            b1.step(t, lr, scale);
        }
    }
};

void decode_gae(Encoder &enc, Pair p, float y) {
    const auto &a = enc.z[p.a];
    const auto &b = enc.z[p.b];
    float delta = logistic(dot(a, b)) - y;
    add(enc.dz[p.a], b, delta);
    add(enc.dz[p.b], a, delta);
}
Rows gae(const Graph &g, const Features *features) {
    RNG rng(200600);
    Encoder enc(g.n, features, false, rng);
    const unsigned count = 2 * g.edges.size() + g.n;
    const unsigned batch = min(unsigned(GAE_BATCH), count);
    // Equal positive and negative mass. Diagonal entries count once, each
    // undirected positive twice, matching the full adjacency reconstruction.
    for (int t = 1; t <= GAE_STEPS; ++t) {
        enc.forward(g);
        for (unsigned i = 0; i < batch; ++i) {
            unsigned a = rng.pick(count);
            decode_gae(enc, a < g.n ? Pair{a, a} : g.edges[(a - g.n) / 2], 1);
            decode_gae(enc, g.negative(rng), 0);
        }
        enc.backward(g);
        enc.step(t, .01f, .5f / batch);
    }
    enc.forward(g);
    return std::move(enc.z);
}

struct Decoder {
    Param product{H}, context{H}, hidden{1}, out{1}, offset{1};
    explicit Decoder(RNG &rng) {
        product.init(rng, 2 * H, H);
        context.init(rng, 2 * H, H);
        out.init(rng, H, 1);
    }
    float train(const Graph &g, Encoder &enc, Pair p, float label) {
        unsigned a = p.a, b = p.b;
        Vec h = hidden.w[0], sum{};
        g.common(a, b, [&](unsigned j) { add(sum, enc.z[j]); });
        for (int k = 0; k < H; ++k) {
            add(h, product.w[k], enc.z[a][k] * enc.z[b][k]);
            add(h, context.w[k], sum[k]);
        }
        for (float &x : h)
            x = max(0.f, x);
        float score = offset.w[0][0] + dot(h, out.w[0]);
        float delta = logistic(score) - label;
        offset.g[0][0] += delta;
        add(out.g[0], h, delta);
        for (int k = 0; k < H; ++k)
            h[k] = h[k] > 0 ? delta * out.w[0][k] : 0.f;
        add(hidden.g[0], h);
        Vec dsum{};
        for (int k = 0; k < H; ++k) {
            add(product.g[k], h, enc.z[a][k] * enc.z[b][k]);
            add(context.g[k], h, sum[k]);
            float prod = dot(product.w[k], h);
            enc.dz[a][k] += prod * enc.z[b][k];
            enc.dz[b][k] += prod * enc.z[a][k];
            dsum[k] = dot(context.w[k], h);
        }
        g.common(a, b, [&](unsigned j) { add(enc.dz[j], dsum); });
        return score;
    }
    void step(int t, float scale) {
        for (Param *p : {&product, &context, &hidden, &out, &offset})
            p->step(t, .008f, scale);
    }
    // Preproject the common-neighbor contribution once per node for inference.
    Rows project(const Rows &z) const {
        Rows projected(z.size());
        for (unsigned i = 0; i < z.size(); ++i)
            for (int k = 0; k < H; ++k)
                add(projected[i], context.w[k], z[i][k]);
        return projected;
    }
    float score(const Graph &g, const Rows &z, const Rows &projected, Pair p) const {
        Vec h = hidden.w[0];
        for (int k = 0; k < H; ++k)
            add(h, product.w[k], z[p.a][k] * z[p.b][k]);
        g.common(p.a, p.b, [&](unsigned j) { add(h, projected[j]); });
        for (float &x : h)
            x = max(0.f, x);
        return offset.w[0][0] + dot(h, out.w[0]);
    }
};

Rows ncn(Graph &g, Decoder &decoder, RNG &rng) {
    Encoder enc(g.n, nullptr, true, rng);
    vector<Pair> pos = g.edges, neg;
    // Balance the masks within each pass so small tails do not dominate a step.
    const size_t batches = min(pos.size(), max(size_t(8), (pos.size() + NCN_BATCH - 1) / NCN_BATCH));
    for (int t = 1; t <= NCN_STEPS; ++t) {
        const size_t index = (t - 1) % batches;
        if (!index)
            rng.shuffle(pos);
        const size_t cursor = index * pos.size() / batches;
        const size_t end = (index + 1) * pos.size() / batches;
        // Sample before masking so no masked positives enter the negative class.
        neg.clear();
        for (size_t i = cursor; i < end; ++i)
            neg.push_back(g.negative(rng));
        for (size_t i = cursor; i < end; ++i) {
            auto p = pos[i];
            g.toggle(p.a, p.b);
            --g.degree[p.a];
            --g.degree[p.b];
        }
        g.build();
        enc.forward(g);
        for (size_t i = cursor; i < end; ++i) {
            auto p = pos[i];
            if (g.has(p.a, p.b))
                throw runtime_error("NCN mask failure");
            decoder.train(g, enc, p, 1);
            decoder.train(g, enc, neg[i - cursor], 0);
        }
        enc.backward(g);
        float scale = .5f / neg.size();
        enc.step(t, .008f, scale);
        decoder.step(t, scale);
        for (size_t i = cursor; i < end; ++i) {
            auto p = pos[i];
            g.toggle(p.a, p.b);
            ++g.degree[p.a];
            ++g.degree[p.b];
        }
    }
    g.build();
    enc.forward(g);
    return std::move(enc.z);
}

void infer(const char *pairs, const char *output, const Graph &g, const Rows &gae, const Rows &go,
           const Rows &z, const Decoder &d) {
    ifstream src(pairs, ios::binary);
    ofstream dst(output, ios::binary);
    if (!src || !dst)
        throw runtime_error("Cannot open query or output");
    Rows projected = d.project(z);
    constexpr unsigned chunk = 65536;
    vector<Pair> q(chunk);
    vector<Score> result(chunk);
    size_t total = 0;
    while (src.read(reinterpret_cast<char *>(q.data()), sizeof(Pair) * chunk) || src.gcount()) {
        if (src.gcount() % sizeof(Pair))
            throw runtime_error("Truncated query");
        unsigned count = src.gcount() / sizeof(Pair);
        for (unsigned i = 0; i < count; ++i) {
            auto p = q[i];
            if (p.a >= p.b || p.b >= g.n)
                throw runtime_error("Invalid query endpoints");
            result[i] = {dot(gae[p.a], gae[p.b]), dot(go[p.a], go[p.b]), d.score(g, z, projected, p)};
            if (!isfinite(result[i].gae) || !isfinite(result[i].gae_go) || !isfinite(result[i].ncn))
                throw runtime_error("Non-finite neural prediction");
        }
        dst.write(reinterpret_cast<const char *>(result.data()), count * sizeof(Score));
        total += count;
    }
    dst.close();
    if (!dst || src.bad())
        throw runtime_error("Binary query I/O failed");
    cerr << total << " queries";
}
} // namespace

int main(int argc, char **argv) {
    try {
        if (argc != 5)
            throw runtime_error("Usage: neural train.txt go.txt queries.bin output.bin");
        const uint32_t one = 1;
        if (*reinterpret_cast<const unsigned char *>(&one) != 1)
            throw runtime_error("Little endian required");
        ios::sync_with_stdio(false);
        auto start = Clock::now();
        auto timer = [&]() {
            auto now = Clock::now();
            double s = chrono::duration<double>(now - start).count();
            start = now;
            return s;
        };
        ifstream input(argv[1]), terms(argv[2]);
        unsigned n, m;
        if (!(input >> n >> m) || n < 2 || !m || m >= uint64_t(n) * (n - 1) / 2)
            throw runtime_error("Invalid training graph size");
        Graph g(n);
        g.edges.reserve(m);
        for (unsigned i = 0; i < m; ++i) {
            unsigned a, b;
            if (!(input >> a >> b))
                throw runtime_error("Missing edge");
            g.insert(a, b);
        }
        Features go(terms, n);
        g.build();
        cerr << "n=" << n << " m=" << m << " GO=" << go.entries.size() << " read " << timer() << "s\n";
        Rows plain = gae(g, nullptr);
        cerr << "GAE " << timer() << "s\n";
        Rows attribute = gae(g, &go);
        cerr << "GAE_GO " << timer() << "s\n";
        RNG random(47011);
        Decoder dec(random);
        Rows z = ncn(g, dec, random);
        cerr << "NCN " << timer() << "s\n";
        infer(argv[3], argv[4], g, plain, attribute, z, dec);
        cerr << " in " << timer() << "s\n";
    } catch (const exception &e) {
        cerr << e.what() << "\n";
        return 1;
    }
    return 0;
}
