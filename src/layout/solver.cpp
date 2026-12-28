// Batch solver for the ontology-guided spring layout.
// Each job starts with N vertices, P proteins, E protein edges, L annotation
// edges, the iteration count and a repulsion-mode flag. Then come N rows of
// x y z radius, followed by E + L rows of zero-based vertex indices.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

// The scene exporter needs every node. Ranking uses protein coordinates only.
#ifndef OUTPUT_ALL_NODES
#define OUTPUT_ALL_NODES 0
#endif
#ifndef ANNOTATION_STRENGTH
#define ANNOTATION_STRENGTH 0.067
#endif

struct Vertex {
    double x, y, z, radius;
    double dx, dy, dz;
};

struct Edge {
    int a, b;
};

// Equal and opposite forces. A zero rest length requests repulsion.
inline void force(Vertex& a, Vertex& b, double strength, double rest = 0) {
    const double x = b.x - a.x;
    const double y = b.y - a.y;
    const double z = b.z - a.z;
    const double r = std::max(.0001, std::sqrt(x*x + y*y + z*z));
    const double w = (rest ? strength * std::log(r / rest) : -strength / (r*r)) / r;
    a.dx += x * w;
    a.dy += y * w;
    a.dz += z * w;
    b.dx -= x * w;
    b.dy -= y * w;
    b.dz -= z * w;
}

void repel(std::vector<Vertex>& v, int first, int end, double strength) {
    for (int i = first; i < end; ++i)
        for (int j = first; j < i; ++j)
            force(v[i], v[j], strength);
}

void move_vertex(Vertex& a, int step) {
    const double magnitude = std::sqrt(a.dx*a.dx + a.dy*a.dy + a.dz*a.dz);
    const double scale = std::min(.32, .035 / std::max(1e-10, magnitude)) / (1 + step * .004);
    a.x += scale * a.dx;
    a.z += scale * a.dz;
    if (a.radius) {
        // Terms stay at their original height and project back onto the orbit.
        const double f = a.radius / std::max(1e-12, std::sqrt(a.x*a.x + a.z*a.z));
        a.x *= f;
        a.z *= f;
    } else {
        a.y += scale * a.dy;
    }
}

int main(int argc, char** argv) {
    // Optional multiplier for the annotation springs in the sensitivity study.
    // The original solver and its compile-time ablation retain their defaults.
    if (argc > 2) return 2;
    double annotation = ANNOTATION_STRENGTH;
    if (argc == 2) {
        char* end = nullptr;
        const double scale = std::strtod(argv[1], &end);
        if (end == argv[1] || *end || !std::isfinite(scale) || scale < 0 || scale > 2) return 2;
        annotation *= scale;
    }
    int n, p, e, l, steps, component;
    while (true) {
        const int fields = std::scanf("%d%d%d%d%d%d", &n, &p, &e, &l, &steps, &component);
        if (fields == EOF) return std::ferror(stdin) ? 2 : 0;
        if (fields != 6 || p <= 0 || n < p || e < 0 || l < 0 || steps < 0) return 2;

        std::vector<Vertex> v(n);
        std::vector<Edge> edges(static_cast<std::size_t>(e) + l);
        for (auto& a : v)
            if (std::scanf("%lf%lf%lf%lf", &a.x, &a.y, &a.z, &a.radius) != 4) return 2;
        for (auto& edge : edges) {
            if (std::scanf("%d%d", &edge.a, &edge.b) != 2) return 2;
            if (edge.a < 0 || edge.a >= n || edge.b < 0 || edge.b >= n) return 2;
        }

        const double protein_k = .00054 / std::sqrt(p);
        const double term_k = .00054 / std::sqrt(std::max(1, n - p));
        for (int step = 0; step < steps; ++step) {
            for (auto& a : v) a.dx = a.dy = a.dz = 0;
            if (component) {
                for (int i = 0; i < e; ++i)
                    force(v[edges[i].a], v[edges[i].b], protein_k);
            } else {
                repel(v, 0, p, protein_k);
            }
            repel(v, p, n, term_k);
            for (std::size_t i = 0; i < edges.size(); ++i) {
                const auto& edge = edges[i];
                const bool protein_pair = i < static_cast<std::size_t>(e);
                force(v[edge.a], v[edge.b], protein_pair ? .09 : annotation,
                      protein_pair ? .19 : .23);
            }
            for (auto& a : v) move_vertex(a, step);
        }

        const int output_count = OUTPUT_ALL_NODES ? n : p;
        for (int i = 0; i < output_count; ++i)
            std::printf("%.14g %.14g %.14g ", v[i].x, v[i].y, v[i].z);
        if (std::puts("") == EOF || std::ferror(stdout)) return 2;
    }
}
