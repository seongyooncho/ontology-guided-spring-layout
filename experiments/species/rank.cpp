// Row 0 is the supported pair. Only the first m matched alternatives are real.
// A random order within an exact tie gives fractional credit at the shortlist
// boundary.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
using std::uint32_t;
extern "C" void score_rows(int rows, int width, int cols,
                           const uint32_t *queries, const uint32_t *meta,
                           const float *pred, const double *coords,
                           int vertices, double *out) {
  for (int i = 0; i < rows; ++i) {
    int m = meta[4 * i + 3];
    int base = i * width;
    for (int c = 0; c < cols; ++c) {
      auto score = [&](int off) -> double {
        int q = base + off;
        if (pred)
          return pred[q * cols + c];
        double d = 0;
        for (int s = 0; s < 3; ++s) {
          auto p = coords + 3 * s * vertices;
          auto a = p + 3 * queries[2 * q], b = p + 3 * queries[2 * q + 1];
          double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2];
          d += std::sqrt(x * x + y * y + z * z);
        }
        return -d;
      };
      auto y = score(0);
      auto row = out + 3 * (i * cols + c);
      int wins = 0, ties = 0;
      for (int k = 0; k < m; k++) {
        double alt = score(width - 32 + k);
        wins += y > alt;
        ties += y == alt;
      }
      row[0] = m ? (wins + 0.5 * ties) / m
                 : std::numeric_limits<double>::quiet_NaN();
      if (width == 33)
        continue;
      wins = ties = 0;
      for (int k = 1; k < 100; k++) {
        double alt = score(k);
        wins += y > alt;
        ties += y == alt;
      }
      row[1] = (wins + 0.5 * ties) / 99;
      int ahead = 99 - wins - ties;
      row[2] = std::clamp((5.0 - ahead) / (1 + ties), 0.0, 1.0);
    }
  }
}
