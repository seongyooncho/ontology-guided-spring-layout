// c++ -O3 -std=c++17 -march=native structural.cpp -o structural
// structural train.txt go.txt query.bin scores.bin
// Six structural LR features follow src/evaluation/scorer.py. The local
// projection below is algebraically equivalent to src/models/l3n.py.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace {
using namespace std;
using Clock = chrono::steady_clock;
using Node = uint16_t;
using Vector = array<double, 7>;
struct Edge { uint32_t a, b; };
struct Scores { float cn, lr, l3n, jaccard, degree; };
static_assert(sizeof(Edge) == 8 && sizeof(Scores) == 20, "Unexpected binary layout");
constexpr int max_examples = 20000;
constexpr int lr_fits = 10;

void check(bool yes, const char* message) {
    if (!yes) throw runtime_error(message);
}

struct Graph {
    int n, m, nterms;
    vector<Edge> edges;
    vector<vector<Node>> adj;
    vector<vector<int>> terms;
    vector<double> invlog;
    Graph(const char* train, const char* go) {
        ifstream in(train);
        check(bool(in >> n >> m) && n > 0 && n <= 65535 && m >= 0, "Invalid graph header");
        adj.resize(n);
        invlog.resize(n);
        edges.resize(m);
        for (Edge& e : edges) {
            check(bool(in >> e.a >> e.b) && e.a < e.b && e.b < unsigned(n), "Invalid edge");
            adj[e.a].push_back(e.b);
            adj[e.b].push_back(e.a);
        }
        for (int i = 0; i < n; ++i) {
            auto& row = adj[i];
            sort(row.begin(), row.end());
            check(adjacent_find(row.begin(), row.end()) == row.end(), "Duplicate edge");
            invlog[i] = row.size() > 1 ? 1. / log(double(row.size())) : 0.;
        }
        sort(edges.begin(), edges.end(), [](Edge x, Edge y) {
            return x.a == y.a ? x.b < y.b : x.a < y.a;
        });
        ifstream input(go);
        int links;
        check(bool(input >> nterms >> links) && nterms >= 0 && links >= 0, "Invalid GO header");
        string line;
        getline(input, line);
        for (int i = 0; i < nterms; ++i) check(bool(getline(input, line)), "Missing GO term");
        terms.resize(n);
        for (int i = 0; i < links; ++i) {
            int v, t;
            check(bool(input >> v >> t) && v >= 0 && v < n && t >= 0 && t < nterms, "Invalid annotation");
            terms[v].push_back(t);
        }
        for (auto& row : terms) {
            sort(row.begin(), row.end());
            row.erase(unique(row.begin(), row.end()), row.end());
        }
    }
    int degree(Node a) const { return int(adj[a].size()); }
    bool linked(Node a, Node b) const {
        if (degree(a) > degree(b)) swap(a, b);
        return binary_search(adj[a].begin(), adj[a].end(), b);
    }
};

Vector features(int da, int db, int cn, double aa) {
    return {1., double(cn), double(cn) / max(1, da + db - cn), aa,
            double(da) * db, double(min(da,db)), double(max(da,db))};
}

Vector training_example(const Graph& g, Edge e, bool positive) {
    const auto& x = g.adj[e.a];
    const auto& y = g.adj[e.b];
    size_t i = 0, j = 0;
    double aa = 0;
    int common = 0;
    while (i < x.size() && j < y.size()) {
        if (x[i] < y[j]) ++i;
        else if (y[j] < x[i]) ++j;
        else {
            ++common;
            aa += g.invlog[x[i]];
            ++i;
            ++j;
        }
    }
    // Leaving out a positive training edge lowers both endpoint degrees by one.
    return features(g.degree(e.a) - positive, g.degree(e.b) - positive, common, aa);
}

// Match CPython's single-word integer seed and getrandbits for reproducible
// small-panel sampling. The engine itself is the standard MT19937.
struct Generator {
    mt19937 rng;
    explicit Generator(uint32_t seed) {
        array<uint32_t, 624> state;
        state[0] = 19650218;
        auto mix = [](uint32_t v) { return v ^ (v >> 30); };
        for (unsigned i = 1; i < state.size(); ++i)
            state[i] = 1812433253u * mix(state[i-1]) + i;
        unsigned i = 1;
        for (unsigned k = 0; k < 1247; ++k) {
            bool first = k < 624;
            state[i] = (state[i] ^ (mix(state[i-1]) * (first ? 1664525u : 1566083941u)))
                     + (first ? seed : 0u-i);
            if (++i == 624) { state[0] = state[623]; i = 1; }
        }
        state[0] = 0x80000000u;
        stringstream stream;
        for (auto s : state) stream << s << ' ';
        stream << 624;
        stream >> rng;
        check(bool(stream), "Could not initialize MT19937");
    }
    uint32_t below(uint32_t n) {
        uint32_t bits = 0, x;
        for (auto v = n; v; v >>= 1) ++bits;
        do { x = rng() >> (32 - bits); } while (x >= n);
        return x;
    }
    vector<int> sample(int population, int count) {
        vector<int> indices;
        indices.reserve(count);
        int limit = 21;
        if (count > 5) {
            int size = 1;
            while (size < 3 * count) size *= 4;
            limit += size;
        }
        if (population <= limit) {
            vector<int> bag(population);
            iota(bag.begin(), bag.end(), 0);
            for (int i = 0; i < count; ++i) {
                int j = below(population - i);
                indices.push_back(bag[j]);
                bag[j] = bag[population - i - 1];
            }
        } else {
            unordered_set<int> seen;
            while (int(indices.size()) < count) {
                int j = below(population);
                if (seen.insert(j).second) indices.push_back(j);
            }
        }
        return indices;
    }
};

double sigmoid(double z) {
    return 1. / (1. + exp(-clamp(z, -80., 80.)));
}

double dot(const Vector& x, const Vector& w) {
    double z = w[0];
    for (int i = 1; i < 7; ++i) z += x[i] * w[i];
    return z;
}

Vector fit(vector<Vector>& data) {
    Vector mu{}, sd{}, w{};
    for (auto& row : data)
        for (int i = 1; i < 7; ++i) mu[i] += row[i];
    for (auto& x : mu) x /= data.size();
    for (auto& row : data) for (int i = 1; i < 7; ++i) {
        row[i] -= mu[i];
        sd[i] += row[i] * row[i];
    }
    for (auto& x : sd) x = x ? sqrt(x / data.size()) : 1.;
    for (auto& row : data)
        for (int i = 1; i < 7; ++i) row[i] /= sd[i];
    for (int iter = 0; iter < 14; ++iter) {
        double h[7][8] = {};
        for (size_t r = 0; r < data.size(); ++r) {
            const auto& x = data[r];
            const double p = sigmoid(dot(x, w));
            const double residual = double(r < data.size()/2) - p;
            const double info = p * (1. - p);
            for (int i = 0; i < 7; ++i) {
                h[i][7] += x[i] * residual;
                const double z = x[i] * info;
                for (int j = 0; j <= i; ++j) h[i][j] += z * x[j];
            }
        }
        for (int i = 0; i < 7; ++i) {
            h[i][i] += i ? 1. : 1e-8;
            if (i) h[i][7] -= w[i];
            for (int j = 0; j < i; ++j) h[j][i] = h[i][j];
        }
        for (int i = 0; i < 7; ++i) {
            double pivot = h[i][i];
            for (int k = i; k < 8; ++k) h[i][k] /= pivot;
            for (int j = 0; j < 7; ++j) if (j != i) {
                double scale = h[j][i];
                for (int k = i; k < 8; ++k) h[j][k] -= scale * h[i][k];
            }
        }
        double change = 0;
        for (int i = 0; i < 7; ++i) {
            w[i] += h[i][7];
            change = max(change, abs(h[i][7]));
        }
        if (change < 1e-9) break;
    }
    for (int i = 1; i < 7; ++i) {
        w[i] /= sd[i];
        w[0] -= mu[i] * w[i];
    }
    return w;
}

struct Logistic {
    array<Vector, lr_fits> coeff{};
    explicit Logistic(const Graph& g) {
        int unknown = int(int64_t(g.n) * (g.n - 1) / 2 - g.m);
        int k = min({max_examples, g.m, unknown});
        if (!k) return;
        // Explicit nonedge lists on small panels preserve scorer.py's sampling.
        vector<Edge> other;
        if (g.n <= 512 || unknown <= 3 * k) {
            for (uint32_t a = 0; a < unsigned(g.n); ++a)
                for (uint32_t b = a+1; b < unsigned(g.n); ++b)
                    if (!g.linked(a,b)) other.push_back({a,b});
        }
        for (int s = 0; s < lr_fits; ++s) {
            Generator rng(811 + s);
            vector<Vector> data;
            data.reserve(2*k);
            if (k == g.m) {
                for (auto e : g.edges) data.push_back(training_example(g, e, true));
            } else {
                for (int index : rng.sample(g.m, k))
                    data.push_back(training_example(g, g.edges[index], true));
            }
            if (!other.empty()) {
                for (int index : rng.sample(unknown, k))
                    data.push_back(training_example(g, other[index], false));
            } else {
                unordered_set<uint32_t> selected;
                while (int(selected.size()) < k) {
                    uint32_t a = rng.below(g.n), b = rng.below(g.n);
                    if (a > b) swap(a, b);
                    if (a == b || g.linked(a, b) || !selected.insert(a*g.n+b).second) continue;
                    data.push_back(training_example(g, {a, b}, false));
                }
            }
            coeff[s] = fit(data);
        }
    }
    float operator()(const Vector& x) const {
        double p = 0.;
        for (auto& w : coeff) p += sigmoid(dot(x, w));
        return float(p / lr_fits);
    }
};

// For fixed x, project each v onto the indices of N(v) intersect N(x).
// For a query y, visit each x-u-v-y path exactly once. Accumulate at u
// both the number of such v and the sum of their right-hand weights.
struct Projection {
    struct Row { uint32_t start = 0, count = 0; double weight = 0; };
    struct Acc { double count = 0, total = 0; };
    const Graph& g;
    vector<Node> indices;
    vector<Row> rows;
    vector<Acc> accum;
    vector<double> inverse;
    vector<Node> stamps;

    explicit Projection(const Graph& graph)
        : g(graph), indices(2*g.m), rows(g.n), stamps(g.nterms) {
        unsigned offset = 0;
        for (int i = 0; i < g.n; ++i) {
            rows[i].start = offset;
            offset += g.degree(i);
        }
    }
    void prepare(Node x) {
        for (auto& row : rows) { row.count = 0; row.weight = 0; }
        const auto& nx = g.adj[x];
        accum.resize(nx.size());
        inverse.resize(nx.size());
        for (size_t i = 0; i < nx.size(); ++i) {
            Node u = nx[i];
            inverse[i] = 1. / g.degree(u);
            for (Node v : g.adj[u]) {
                Row& r = rows[v];
                indices[r.start + r.count++] = Node(i);
            }
        }
        for (int t : g.terms[x]) stamps[t] = Node(x+1);
    }
    Scores score(Node x, Node y, const Logistic& lr) {
        const auto& nx = g.adj[x];
        const auto& ny = g.adj[y];
        size_t same = 0;
        for (int t : g.terms[y]) same += stamps[t] == Node(x+1);
        const size_t either = g.terms[x].size() + g.terms[y].size() - same;
        const Row& common = rows[y];
        double aa = 0;
        for (unsigned i = 0; i < common.count; ++i)
            aa += g.invlog[nx[indices[common.start+i]]];
        int dx = g.degree(x), dy = g.degree(y);
        const double product = double(dx) * dy;
        const Vector feat = features(dx, dy, common.count, aa);
        float jaccard = either ? float(double(same)/either) : 0;
        Scores answer{float(common.count), lr(feat), 0, jaccard, float(product)};
        if (!dx || !dy) return answer;

        unsigned right = 0;
        for (Node v : ny) {
            Row& r = rows[v];
            if (!r.count) continue;
            ++right;
            if (r.weight == 0) r.weight = double(r.count) * r.count / g.degree(v);
            double w = r.weight;
            for (unsigned i = r.start; i < r.start + r.count; ++i) {
                Acc& a = accum[indices[i]];
                a.count += 1.;
                a.total += w;
            }
        }
        if (!right) return answer;
        // Four independent partial sums permit vectorization without fast-math.
        // Clear accumulators in the same pass for the next y.
        array<double,4> sums{}, counts{};
        size_t i = 0;
        for (; i + 4 <= accum.size(); i += 4) {
            for (size_t j = 0; j < 4; ++j) {
                const Acc& a = accum[i+j];
                counts[j] += a.count > 0;
                sums[j] += a.count * a.count * inverse[i+j] * a.total;
                accum[i+j] = Acc{};
            }
        }
        double sum = sums[0]+sums[1]+sums[2]+sums[3];
        int left = int(counts[0]+counts[1]+counts[2]+counts[3]);
        for (; i < accum.size(); ++i) {
            const Acc& a = accum[i];
            left += a.count > 0;
            sum += a.count * a.count * inverse[i] * a.total;
            accum[i] = Acc{};
        }
        answer.l3n = float(sum * left * right / (product * product));
        return answer;
    }
};

void run(const Graph& g, const char* query_path, const char* out_path) {
    auto t = Clock::now();
    Logistic lr(g);
    ifstream in(query_path, ios::binary | ios::ate);
    auto bytes = in.tellg();
    check(in && bytes >= 0 && bytes % sizeof(Edge) == 0, "Invalid pair file");
    size_t count = size_t(bytes) / sizeof(Edge);
    check(count < (1ull << 32), "Too many queries");
    vector<Edge> queries(count);
    in.seekg(0);
    check(bool(in.read(reinterpret_cast<char*>(queries.data()), bytes)), "Cannot read queries");
    vector<vector<uint32_t>> by_first(g.n);
    for (uint32_t i = 0; i < count; ++i) {
        Edge& e = queries[i];
        check(e.a < e.b && e.b < unsigned(g.n) && !g.linked(e.a, e.b),
              "Queries must be unseen, ordered, non-self pairs");
        // Orient each pair once. The smaller neighborhood is scanned per query.
        if (g.degree(e.a) < g.degree(e.b)) swap(e.a, e.b);
        by_first[e.a].push_back(i);
    }
    vector<Scores> output(count);
    Projection work(g);
    auto now = Clock::now();
    cerr << "LR and query preparation " << chrono::duration<double>(now-t).count() << " s\n";
    for (int x = 0; x < g.n; ++x) if (!by_first[x].empty()) {
        work.prepare(x);
        for (auto i : by_first[x]) output[i] = work.score(x, queries[i].b, lr);
    }
    ofstream file(out_path, ios::binary);
    file.write(reinterpret_cast<const char*>(output.data()), output.size()*sizeof(Scores));
    file.close();
    check(bool(file), "Cannot write scores");
    cerr << count << " structural queries in " << chrono::duration<double>(Clock::now()-now).count() << " s\n";
}
} // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 5, "Usage: structural train.txt go.txt query.bin scores.bin");
        Graph graph(argv[1],argv[2]);
        run(graph,argv[3],argv[4]);
        return 0;
    } catch (const exception& e) {
        cerr << "structural: " << e.what() << '\n';
        return 1;
    }
}
