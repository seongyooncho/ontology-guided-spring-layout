// Sample evaluation sets for repeated grouped tests. No model scores are read.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using U = uint32_t;
struct Pair {
  U a, b;
};
struct Record {
  U a, b, p;
};
struct Meta {
  U p, x, y, m;
};
struct RNG {
  mt19937_64 engine;
  RNG(uint64_t s) : engine(s) {}
  U below(U n) {
    uint64_t x, threshold = uint64_t(-uint64_t(n)) % n;
    do
      x = engine();
    while (x < threshold);
    return x % n;
  }
};
static int band(U v) { return v ? 32 - __builtin_clz(v) : 0; }
struct Universe {
  U n;
  vector<vector<bool>> observed;
  map<U, vector<Pair>> groups;
  Universe(U size, const vector<Record> &data, const map<U, int> &folds,
           int outer)
      : n(size), observed(n, vector<bool>(n, false)) {
    for (U x = 0; x < n; x++)
      observed[x][x] = true;
    for (size_t i = 0; i < data.size();) {
      U a = data[i].a, b = data[i].b, p = 0;
      int count = 0;
      do {
        U pub = data[i].p;
        if (outer < 0 || folds.at(pub) != outer) {
          p = pub;
          count++;
        }
        ++i;
      } while (i < data.size() && a == data[i].a && b == data[i].b);
      if (count)
        observed[a][b] = observed[b][a] = true;
      if (count == 1)
        groups[p].push_back({a, b});
    }
    for (auto &item : groups) {
      auto &v = item.second;
      if (v.size() <= 6)
        continue;
      RNG g(0xedad69ULL * item.first + 130017);
      for (U j = 0; j < 6; j++)
        swap(v[j], v[j + g.below(U(v.size()) - j)]);
      v.resize(6);
    }
  }
  void make(string dir, const map<U, int> &folds, int validation, int outer,
            int repeat) {
    ifstream input(dir + "/train.txt");
    U size, m, a, b;
    if (!(input >> size >> m) || n != size)
      throw runtime_error(dir);
    vector<U> deg(n);
    for (U l = 0; l < m; l++) {
      if (!(input >> a >> b) || !observed[a][b])
        throw runtime_error("unexpected training link");
      deg[a]++;
      deg[b]++;
    }
    const bool test = outer < 0;
    const string name = dir + (test ? "/eval" : "/val" + to_string(outer));
    ofstream meta(name + ".meta", ios::binary), out(name + ".bin", ios::binary);
    array<vector<U>, 32> buckets;
    for (U i = 0; i < n; i++)
      buckets[band(deg[i])].push_back(i);
    vector<U> stamp(n);
    U epoch = 0;
    for (auto &item : groups) {
      U p = item.first;
      if (folds.at(p) != validation)
        continue;
      for (auto pair : item.second)
        for (U dir = 0; dir < 2; dir++) {
          U x = dir ? pair.b : pair.a, y = dir ? pair.a : pair.b;
          auto &pool = buckets[band(deg[y])];
          uint64_t key = (uint64_t(x) * n + y) * 20170183ULL + p;
          const auto add = [&](U other) {
            Pair t{min(x, other), max(x, other)};
            out.write((char *)&t, sizeof(t));
          };
          const auto sample = [&](U k, bool matched) {
            ++epoch;
            U len = matched ? pool.size() : n;
            RNG gen(key + (matched ? 960509ULL + repeat * 21349ULL : 0ULL));
            U got = 0;
            for (U tries = 0; got < k && tries < k * 4; ++tries) {
              U z = matched ? pool[gen.below(len)] : gen.below(len);
              if (observed[x][z] || stamp[z] == epoch)
                continue;
              add(z);
              stamp[z] = epoch;
              got++;
            }
            if (got < k) {
              vector<U> left;
              for (U i = 0; i < len; i++) {
                U z = matched ? pool[i] : i;
                if (!observed[x][z] && stamp[z] != epoch)
                  left.push_back(z);
              }
              while (got < k && !left.empty()) {
                U j = gen.below(left.size());
                add(left[j]);
                left[j] = left.back();
                left.pop_back();
                got++;
              }
            }
            for (U i = got; i < k; i++)
              add(y);
            return got;
          };
          add(y);
          if (test && sample(99, false) != 99)
            throw runtime_error("Not enough alternatives");
          U matched = sample(32, true);
          Meta row{p, x, y, matched};
          meta.write((char *)&row, sizeof(row));
        }
    }
    if (!meta || !out)
      throw runtime_error("output error");
  }
};
int main(int argc, char **argv) {
  if (argc != 3)
    return 1;
  string path = argv[1];
  U n = stoi(argv[2]);
  ifstream ppi(path + "/ppi.tsv");
  string header;
  getline(ppi, header);
  vector<Record> data;
  Record link;
  while (ppi >> link.a >> link.b >> link.p)
    data.push_back(link);
  if (data.empty())
    return 2;
  for (int r = 0; r < 3; r++) {
    map<U, int> folds;
    ifstream file(path + "/folds" + to_string(r) + ".tsv");
    U p;
    int j;
    while (file >> p >> j)
      folds[p] = j;
    auto dir = [&](int a, int b) {
      return path + "/r" + to_string(r) + "_" + to_string(min(a, b)) +
             to_string(max(a, b));
    };
    {
      Universe u(n, data, folds, -1);
      for (int i = 0; i < 5; i++)
        u.make(dir(i, i), folds, i, -1, r);
      size_t count = 0;
      for (auto &v : u.groups)
        count += v.second.size();
      cerr << path << " repeat " << r << " papers " << u.groups.size()
           << " sampled pairs " << count << "\n";
    }
    for (int i = 0; i < 5; i++) {
      Universe u(n, data, folds, i);
      for (int j = 0; j < 5; j++)
        if (i != j)
          u.make(dir(i, j), folds, j, i, r);
    }
  }
}
