// Batch layout of one indexed species network. See orbit.md for input and modes.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using std::vector;
struct Edge { int a, b; };
struct Point { double x = 0, y = 0, z = 0, radius = 0; };

// The 32-bit state and the conversion to [0,1) match src/layout/model.cjs.
struct Initializer {
    uint32_t seed;
    double next() {
        seed = seed * 1664525u + 1013904223u;
        return seed / 4294967296.;
    }
};

struct Input {
    vector<char> bytes;
    const char* cursor;
    explicit Input(const char *path) {
        std::ifstream file(path, std::ios::binary | std::ios::ate);
        auto length = file.tellg();
        if (length < 0) throw std::runtime_error(std::string("Cannot read ") + path);
        bytes.resize(size_t(length) + 1);
        file.seekg(0);
        if (!file.read(bytes.data(),length))
            throw std::runtime_error(std::string("Incomplete read of ") + path);
        cursor = bytes.data();  // The extra byte is a zero sentinel.
    }
    int get(int limit = std::numeric_limits<int>::max()) {
        while (*cursor && *cursor <= ' ') ++cursor;
        if (*cursor < '0' || *cursor > '9') throw std::runtime_error("Missing integer");
        int64_t n = 0;
        do {
            n = 10*n + (*cursor++ - '0');
            if (n >= limit) throw std::runtime_error("Count or index out of bounds");
        } while (*cursor >= '0' && *cursor <= '9');
        if (*cursor > ' ') throw std::runtime_error("Expected a separator");
        return int(n);
    }
    void finish() {
        while (*cursor && *cursor <= ' ') ++cursor;
        if (*cursor) throw std::runtime_error("Unexpected extra data");
    }
};

struct Term {
    vector<int> parents;
    int vertex = -1, level = 0, order = -1;
};

struct Graph {
    int proteins;
    vector<Edge> ppi, links;
    vector<Point> points;
    Initializer rng;

    Graph(const char* network, const char* ontology, bool useGO, uint32_t seed): rng{seed} {
        Input in(network);
        proteins = in.get();
        if (!proteins) throw std::runtime_error("Expected at least one protein");
        ppi.resize(in.get());
        for (auto& e : ppi) e = {in.get(proteins), in.get(proteins)};
        in.finish();
        points.reserve(proteins);
        for (int i = 0; i < proteins; ++i)
            points.push_back({rng.next() - .5, rng.next() - .5, rng.next() - .5});
        if (useGO) add_terms(ontology);
    }

    void add_terms(const char* path) {
        Input in(path);
        int count = in.get(), annotations = in.get();
        vector<Term> terms(count);
        for (auto& t : terms) {
            t.parents.resize(in.get());
            for (int& parent : t.parents) parent = in.get(count);
        }
        vector<vector<int>> levels;
        points.reserve(proteins + count);
        // Postorder preserves first encounter, including the input order of parents.
        auto add = [&](auto&& visit, int id) -> int {
            Term& t = terms[id];
            if (t.vertex >= 0) return t.vertex;
            if (t.vertex == -2) throw std::runtime_error("Cycle in ontology");
            t.vertex = -2;
            for (int p : t.parents) {
                visit(visit, p);
                t.level = std::max(t.level, terms[p].level + 1);
            }
            if (levels.size() <= size_t(t.level)) levels.resize(t.level + 1);
            levels[t.level].push_back(id);
            t.vertex = int(points.size());
            points.emplace_back();
            return t.vertex;
        };
        links.reserve(annotations);
        for (int j = 0; j < annotations; ++j) {
            int p = in.get(proteins), t = in.get(count);
            links.push_back({p, add(add,t)});
        }
        in.finish();
        for (int level = 0; level < int(levels.size()); ++level) {
            auto& row = levels[level];
            // Only the preceding layer participates in the crossing comparison.
            for (int id : row) {
                auto& pa = terms[id].parents;
                pa.erase(std::remove_if(pa.begin(), pa.end(), [&](int p) {
                    return terms[p].level != level-1;
                }),pa.end());
                for (int& p : pa) p = terms[p].order;
            }
            auto swap_reduces = [&](int a, int b) {
                const auto& u = terms[a].parents;
                const auto& v = terms[b].parents;
                if (u.size() == 1 && v.size() == 1) return u[0] > v[0];
                int diff = 0;
                for (int i : u) for (int j : v) diff += (i > j) - (i < j);
                return diff > 0;
            };
            for (int pass = 0; pass < int(row.size()); ++pass) {
                bool changed = false;
                for (int i = 1; i < int(row.size()); ++i) {
                    if (swap_reduces(row[i-1], row[i])) {
                        std::swap(row[i-1], row[i]);
                        changed = true;
                    }
                }
                if (!changed) break;
            }
            for (int i = 0; i < int(row.size()); ++i) {
                Term& t = terms[row[i]];
                t.order = i;
                double r = .65 * (i + 2.5) / (row.size() + 1.5);
                double a = rng.next() * 3.14159265358979323846 * 2.;
                double y = double(level) / std::max(1, int(levels.size()) - 1) - .5;
                points[t.vertex] = {r*std::cos(a), y, r*std::sin(a), r};
            }
        }
    }
};

// Float log with range reduction around 1.  The reduced argument u satisfies
// |u| < .172, so the series 2*(u+u^3/3+u^5/5+u^7/7) omits less than 4e-8.
inline float log_distance_squared(float x) {
    uint32_t bits;
    std::memcpy(&bits, &x, 4);
    int exponent = (int(bits) - 0x3f3504f3) >> 23;
    bits -= uint32_t(exponent) << 23;
    std::memcpy(&x, &bits, 4);
    float u = (x - 1.f) / (x + 1.f), v = u*u;
    return exponent * .6931471805599453f + 2.f*u*(1.f+v*(1.f/3.f+v*(.2f+v/7.f)));
}

template<class T> struct Position {
    T x, y, z, radius;
};

template<class T> struct Force {
    T x, y, z, padding;
};

template<class T> struct Layout {
    const Graph& graph;
    vector<Position<T>> pos;
    vector<Force<T>> forces;
    vector<int> shuffled;
    uint32_t protein_state, term_state;

    explicit Layout(const Graph& g, uint32_t seed): graph(g),
        protein_state(seed ^ 0x9e3779b9u), term_state(seed ^ 0x243f6a88u) {
        // Keep the protein samples identical when GO terms change or disappear.
        if (!protein_state) protein_state = 1;
        if (!term_state) term_state = 1;
        pos.reserve(g.points.size());
        for (auto p : g.points) pos.push_back({T(p.x),T(p.y),T(p.z),T(p.radius)});
        forces.resize(pos.size());
        shuffled.resize(pos.size());
    }

    static inline uint32_t random_index(uint32_t& state, uint32_t limit) {
        state ^= state << 13;
        state ^= state >> 17;
        state ^= state << 5;
        return uint32_t((uint64_t(state)*limit) >> 32);
    }

    template<bool spring>
    inline void pair(int i, int j, T strength, T rest = 0) {
        const auto& a = pos[i]; const auto& b = pos[j];
        T x = b.x - a.x, y = b.y - a.y, z = b.z - a.z;
        T r2 = x*x + y*y + z*z;
        T w;
        if constexpr (sizeof(T) == sizeof(double)) {
            T r = std::max(T(.0001),std::sqrt(r2));
            w = (spring ? strength * std::log(r / rest) : -strength/(r*r)) / r;
        } else {
            r2 = std::max(T(1e-8),r2);
            T inv = T(1)/std::sqrt(r2);
            // Fast spring path receives -log(rest) and uses log of squared length.
            if constexpr (spring) w = strength * (.5f*log_distance_squared(r2)+rest) * inv;
            else w = -strength*inv*inv*inv;
        }
        auto& u = forces[i]; auto& v = forces[j];
        u.x += x*w; u.y += y*w; u.z += z*w;
        v.x -= x*w; v.y -= y*w; v.z -= z*w;
    }

    void repel(int first, int end) {
        int n = end - first;
        if (n <= 1) return;
        T k = .00054/std::sqrt(double(n));
        constexpr int span = 12;
        if (sizeof(T) == sizeof(double) || n <= 2*span+1) {
            for (int i = first; i < end; ++i)
                for (int j = first; j < i; ++j) pair<false>(i, j, k);
            return;
        }
        // Fresh shuffled ring per group and step. Each vertex participates
        // in exactly 2*span pairs. Scale by reciprocal inclusion probability.
        auto& state = first == 0 ? protein_state : term_state;
        for (int i = 0; i < n; ++i) shuffled[i] = first + i;
        for (int i = n-1; i > 0; --i) std::swap(shuffled[i],shuffled[random_index(state,i+1)]);
        k *= T(n-1)/(2*span);
        for (int i = 0; i < n; ++i)
            for (int j = i+1; j <= i+span; ++j)
                pair<false>(shuffled[i],shuffled[j < n ? j : j-n],k);
    }

    void springs(const vector<Edge>& edges, T strength, T rest) {
        if constexpr (sizeof(T) == sizeof(float)) rest = -std::log(rest);
        for (auto e : edges) pair<true>(e.a,e.b,strength,rest);
    }

    void run(int steps, double weight) {
        for (int step = 0; step < steps; ++step) {
            std::fill(forces.begin(),forces.end(),Force<T>{});
            repel(0,graph.proteins);
            repel(graph.proteins,int(pos.size()));
            springs(graph.ppi,.09,.19);
            springs(graph.links,.067*weight,.23);
            for (int i = 0; i < int(pos.size()); ++i) {
                auto& p = pos[i]; const auto& f = forces[i];
                T mag = std::sqrt(f.x*f.x + f.y*f.y + f.z*f.z);
                T s = std::min(T(.32), T(.035)/std::max(T(1e-10),mag))/(1+step*T(.004));
                p.x += s*f.x;
                p.z += s*f.z;
                if (p.radius) {
                    T scale = p.radius / std::max(T(1e-12),std::sqrt(p.x*p.x + p.z*p.z));
                    p.x *= scale;
                    p.z *= scale;
                } else p.y += s*f.y;
            }
        }
        for (int i = 0; i < graph.proteins; ++i)
            std::printf("%.15g %.15g %.15g\n",double(pos[i].x),double(pos[i].y),double(pos[i].z));
    }
};

int main(int argc, char** argv) {
    try {
        if (argc < 6 || argc > 7 || (argc == 7 && std::string(argv[6]) != "exact"))
            throw std::runtime_error("Usage: orbit train.txt go.txt GO_percent seed steps [exact]");
        size_t parsed;
        double weight = std::stod(argv[3],&parsed)/100;
        if (argv[3][parsed] || !std::isfinite(weight) || weight < 0)
            throw std::runtime_error("Expected a nonnegative GO percentage");
        auto seed = std::stoull(argv[4],&parsed);
        if (argv[4][parsed] || seed > UINT32_MAX)
            throw std::runtime_error("Expected a 32-bit unsigned seed");
        int steps = std::stoi(argv[5],&parsed);
        if (argv[5][parsed] || steps < 0)
            throw std::runtime_error("Expected a nonnegative step count");
        Graph graph(argv[1], argv[2], weight != 0, seed);
        if (argc == 7) Layout<double>(graph,seed).run(steps,weight);
        else Layout<float>(graph,seed).run(steps,weight);
        return std::ferror(stdout) ? 2 : 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr,"orbit: %s\n",e.what());
        return 2;
    }
}
