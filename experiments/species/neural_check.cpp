// Single translation unit to exercise the private model kernels and their gradients.
// Compile and run this file independently without -DNDEBUG. See neural.md.
#ifdef NDEBUG
#error "Keep assertions enabled in the numerical check."
#endif
#define main neural_cli_main
#include "neural.cpp"
#undef main
#include <cassert>
#include <sstream>

int main() {
    Graph g(6);
    g.insert(0, 1);
    g.insert(1, 2);
    g.insert(1, 3);
    g.insert(0, 4);
    g.insert(2, 4);
    g.insert(3, 4);
    g.build();
    istringstream data("5 8\n0\n1 0\n1 0\n2 1 2\n1 3\n0 1\n0 2\n1 3\n2 2\n3 1\n4 3\n4 4\n5 1\n");
    Features attrs(data, g.n);
    assert(attrs.count == 4 && attrs.entries.size() == 8);
    unsigned neighbors = 0;
    g.common(0, 2, [&](unsigned j) { neighbors |= 1u << j; });
    assert(neighbors == ((1 << 1) | (1 << 4)));
    // Compare gradients from the training path with central differences of
    // the inference path. Include self-loops only for GAE reconstruction.
    for (int type = 0; type < 3; ++type) {
        RNG r(75034 + type);
        Encoder enc(g.n, type == 1 ? &attrs : nullptr, type == 2, r);
        Decoder dec(r);
        vector<Param *> params = {&enc.w0, &enc.w1};
        if (type == 2)
            params.insert(params.end(),
                          {&enc.b0, &enc.b1, &dec.hidden, &dec.product, &dec.context, &dec.out, &dec.offset});
        auto run = [&](bool grad) {
            enc.forward(g);
            auto projected = dec.project(enc.z);
            double loss = 0;
            vector<Pair> pairs = {{0, 2}, {3, 5}, {0, 3}, {1, 4}};
            if (type != 2)
                pairs.push_back({4, 4});
            for (auto p : pairs) {
                double y = (p.b == 2 || p.b == 4);
                double logit;
                if (type == 2) {
                    logit = dec.score(g, enc.z, projected, p);
                    if (grad) {
                        double direct = dec.train(g, enc, p, y);
                        assert(abs(logit - direct) < 1e-6);
                    }
                } else {
                    logit = dot(enc.z[p.a], enc.z[p.b]);
                    if (grad)
                        decode_gae(enc, p, y);
                }
                loss += log1p(exp(logit)) - y * logit;
            }
            if (grad)
                enc.backward(g);
            return loss;
        };
        run(true);
        double worst = 0, maxderiv = 0;
        int count = 0;
        for (auto *p : params)
            for (size_t i = 0; i < p->w.size(); ++i)
                for (int k = 0; k < H; ++k) {
                    float &x = p->w[i][k];
                    float z = x;
                    double grad = p->g[i][k];
                    x = z + .0002f;
                    double a = run(false);
                    float plus = x;
                    x = z - .0002f;
                    double b = run(false);
                    float minus = x;
                    x = z;
                    double fd = (a - b) / (plus - minus);
                    maxderiv = max(maxderiv, abs(grad));
                    worst = max(worst, abs(fd - grad));
                    ++count;
                    if (abs(fd - grad) > .005)
                        cerr << "diff " << type << " " << i << " " << k << " " << grad << " " << fd << "\n";
                }
        cout << array<const char *, 3>{"GAE", "GAE+GO", "NCN"}[type] << " nparam=" << count
             << " maxgrad=" << maxderiv << " max_abs_err=" << worst << endl;
        assert(worst < .005);
    }
    RNG r(47011);
    Decoder dec(r);
    const vector<uint64_t> bits = g.bits;
    const vector<unsigned> deg = g.degree;
    auto z = ncn(g, dec, r);
    assert(g.degree == deg && g.bits == bits);
    auto projection = dec.project(z);
    for (unsigned i = 0; i < g.n; ++i)
        for (unsigned j = i + 1; j < g.n; ++j)
            assert(dec.score(g, z, projection, {i, j}) == dec.score(g, z, projection, {j, i}));
    cerr << "NCN masks restored and predictions symmetric\n";
}
