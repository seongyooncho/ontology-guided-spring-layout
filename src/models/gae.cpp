// Two-layer graph autoencoder. Input is a *training snapshot only*.
// The architecture and optimization schedule follow arXiv:1611.07308, eq. (4).
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
#ifdef __APPLE__
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#endif

namespace {
using std::size_t;
struct Mat {
  int r, c;
  std::vector<double> x;
  Mat(int rows, int cols) : r(rows), c(cols), x(size_t(rows) * cols, 0.) {}
  double &operator()(int i, int j) { return x[size_t(i) * c + j]; }
  double operator()(int i, int j) const { return x[size_t(i) * c + j]; }
};
Mat mul(const Mat &a, const Mat &b, bool ta = false, bool tb = false) {
  int m = ta ? a.c : a.r, k = ta ? a.r : a.c, n = tb ? b.r : b.c;
  if (k != (tb ? b.c : b.r))
    throw std::runtime_error("Incompatible dimensions");
  Mat z(m, n);
#ifdef __APPLE__
  cblas_dgemm(CblasRowMajor, ta ? CblasTrans : CblasNoTrans,
              tb ? CblasTrans : CblasNoTrans, m, n, k, 1., a.x.data(), a.c,
              b.x.data(), b.c, 0., z.x.data(), z.c);
#else
  for (int i = 0; i < m; i++)
    for (int t = 0; t < k; t++) {
      double x = ta ? a(t, i) : a(i, t);
      if (x != 0.)
        for (int j = 0; j < n; j++)
          z(i, j) += x * (tb ? b(j, t) : b(t, j));
    }
#endif
  return z;
}
double sigmoid(double x) {
  const double e = std::exp(-std::abs(x));
  return x >= 0 ? 1. / (1. + e) : e / (1. + e);
}
struct Param {
  Mat w, m, v;
  Param(int n, int d, std::mt19937 &rng) : w(n, d), m(n, d), v(n, d) {
    const double limit = std::sqrt(6. / (n + d));
    for (double &a : w.x)
      a = ((rng() + 0.5) / 4294967296. * 2. - 1.) * limit;
  }
  void update(const Mat &g, int t) {
    const double c1 = 1. - std::pow(.9, t), c2 = 1. - std::pow(.999, t);
    for (size_t j = 0; j < w.x.size(); j++) {
      m.x[j] = .9 * m.x[j] + .1 * g.x[j];
      v.x[j] = .999 * v.x[j] + .001 * g.x[j] * g.x[j];
      w.x[j] -= .01 * (m.x[j] / c1) / (std::sqrt(v.x[j] / c2) + 1e-8);
    }
  }
};
struct Net {
  const Mat &s, &target;
  const Mat sx;
  Mat weights;
  Net(const Mat &norm, const Mat &y, const Mat &x)
      : s(norm), target(y), sx(mul(s, x)), weights(y.r, y.c) {
    size_t positives = std::count(y.x.begin(), y.x.end(), 1.);
    size_t negatives = y.x.size() - positives;
    if (!negatives)
      throw std::runtime_error("No non-edges");
    for (size_t j = 0; j < y.x.size(); j++)
      weights.x[j] = .5 / (y.x[j] ? positives : negatives);
  }
  Mat forward(const Mat &w, const Mat &v, Mat &h, Mat &sh, Mat &z) const {
    h = mul(sx, w);
    for (double &x : h.x)
      x = std::max(0., x);
    sh = mul(s, h);
    z = mul(sh, v);
    return mul(z, z, false, true);
  }
  double loss(const Mat &w, const Mat &v) const {
    Mat h(0, 0), sh(0, 0), z(0, 0);
    Mat logit = forward(w, v, h, sh, z);
    double res = 0.;
    for (size_t i = 0; i < logit.x.size(); i++) {
      const double x = logit.x[i];
      res += weights.x[i] * (std::max(x, 0.) - target.x[i] * x +
                             std::log1p(std::exp(-std::abs(x))));
    }
    return res;
  }
  std::pair<Mat, Mat> grad(const Mat &w, const Mat &v) const {
    Mat h(0, 0), sh(0, 0), z(0, 0);
    Mat g = forward(w, v, h, sh, z);
    // dL/dZ = (dL/dlogits + transpose(dL/dlogits)) Z.  The inputs are
    // symmetric.
    for (size_t i = 0; i < g.x.size(); i++)
      g.x[i] = 2. * weights.x[i] * (sigmoid(g.x[i]) - target.x[i]);
    Mat dz = mul(g, z);
    Mat dv = mul(sh, dz, true);
    Mat dh = mul(s, mul(dz, v, false, true), true);
    for (size_t i = 0; i < dh.x.size(); i++)
      if (h.x[i] <= 0.)
        dh.x[i] = 0.;
    Mat dw = mul(sx, dh, true);
    return {dw, dv};
  }
  Mat train(unsigned seed, int steps) const {
    std::mt19937 rng(seed);
    Param a(sx.c, 32, rng), b(32, 16, rng);
    for (int t = 1; t <= steps; t++) {
      auto g = grad(a.w, b.w);
      a.update(g.first, t);
      b.update(g.second, t);
    }
    Mat h(0, 0), sh(0, 0), z(0, 0);
    Mat p = forward(a.w, b.w, h, sh, z);
    for (double &x : p.x) {
      if (!std::isfinite(x))
        throw std::runtime_error("Non-finite logit");
      x = sigmoid(x);
    }
    return p;
  }
};
Mat normalize(const Mat &a) {
  Mat s = a;
  std::vector<double> norm(a.r, 0.);
  for (int i = 0; i < a.r; i++) {
    for (int j = 0; j < a.c; j++)
      norm[i] += a(i, j);
    norm[i] = 1. / std::sqrt(norm[i]);
  }
  for (int i = 0; i < a.r; i++)
    for (int j = 0; j < a.c; j++)
      s(i, j) *= norm[i] * norm[j];
  return s;
}
void check() {
  Mat a(6, 6), x(6, 4);
  for (int i = 0; i < 6; i++) {
    a(i, i) = 1.;
    x(i, i % 4) = 1.;
    if (i < 4)
      a(i, i + 1) = a(i + 1, i) = 1.;
  }
  x(3, 0) = 1.;
  Mat s = normalize(a);
  Net net(s, a, x);
  std::mt19937 rng(814u);
  Param w(4, 5, rng), v(5, 3, rng);
  auto grad = net.grad(w.w, v.w);
  double err = 0.;
  for (int t = 0; t < 2; t++) {
    auto &z = t ? v.w.x : w.w.x;
    auto &g = t ? grad.second.x : grad.first.x;
    for (size_t i = 0; i < z.size(); i++) {
      const double save = z[i], eps = 1e-6;
      z[i] = save + eps;
      double lp = net.loss(w.w, v.w);
      z[i] = save - eps;
      double lm = net.loss(w.w, v.w);
      z[i] = save;
      err = std::max(err, std::abs((lp - lm) / (2 * eps) - g[i]));
    }
  }
  if (err > 1e-7)
    throw std::runtime_error("Gradient test failed");
  std::cerr << "GAE maximum absolute gradient error " << err << "\n";
}
} // namespace
int main() {
  check();
  int n, m, f;
  if (!(std::cin >> n >> m >> f))
    return 0;
  if (n < 2 || m < 1 || f < 1)
    return 2;
  Mat a(n, n), id(n, n), x(n, f);
  for (int i = 0; i < n; i++)
    a(i, i) = id(i, i) = 1.;
  for (int k = 0; k < m; k++) {
    int i, j;
    if (!(std::cin >> i >> j) || i < 0 || i >= n || j < 0 || j >= n || i == j)
      return 2;
    a(i, j) = a(j, i) = 1.;
  }
  for (int i = 0; i < n; i++) {
    int len;
    if (!(std::cin >> len) || len < 0 || len > f)
      return 2;
    for (int k = 0; k < len; k++) {
      int j;
      if (!(std::cin >> j) || j < 0 || j >= f)
        return 2;
      x(i, j) = 1.;
    }
  }
  Mat s = normalize(a);
  Net base(s, a, id), attr(s, a, x);
  Mat sum(n, n), sumgo(n, n);
  constexpr int runs = 10;
  for (int t = 0; t < runs; t++) {
    Mat p = base.train(200600u + t, 200);
    Mat pg = attr.train(200600u + t, 200);
    for (size_t i = 0; i < p.x.size(); i++) {
      sum.x[i] += p.x[i] / runs;
      sumgo.x[i] += pg.x[i] / runs;
    }
  }
  std::cout << std::setprecision(17);
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++)
      std::cout << i << ' ' << j << ' ' << sum(i, j) << ' ' << sumgo(i, j)
                << '\n';
}
