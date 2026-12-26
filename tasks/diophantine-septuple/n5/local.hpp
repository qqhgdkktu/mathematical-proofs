#pragma once
#include "field.hpp"
#include <cmath>
#include <map>
#include <tuple>
using Pair = pair<int, int>;
using Graph = vector<Pair>;
using Matrix = array<array<int, 7>, 7>;
using Layout = vector<vector<int>>;
int bitcount(int i) { return popcount(unsigned(i)); }
Layout classes(int r, const Graph &g) {
  set<int> cuts;
  for (int s = 0; s < (1 << r); s += 2) {
    int w = 0, j = 0;
    for (auto [a, b] : g)
      w |= (((s >> a) ^ (s >> b)) & 1) << (j++);
    cuts.insert(w);
  }
  Layout L;
  set<int> used;
  for (int x = 0; x < (1 << g.size()); x++)
    if (!used.count(x)) {
      vector<int> t;
      for (int c : cuts) {
        used.insert(x ^ c);
        t.push_back(x ^ c);
      }
      L.push_back(t);
    }
  return L;
}
struct Local {
  Matrix d{};
  int r, p;
  vector<Small> levels;
  // t is an index of maximal root valuation s. Larger values than floor(D/2)+1
  // produce the same lower valuations on all edges.
  void prepare(int prime, const Vec &B) {
    p = prime;
    r = B.size();
    int D = 0;
    for (int i = 0; i < r; i++)
      for (int j = 0; j < i; j++)
        D = max(D, d[i][j]);
    set<Small> seen;
    for (int t = 0; t < r; t++)
      for (int s = 0; 2 * s <= D + 2; s++) {
        Small v{};
        v[t] = s;
        bool ok = true;
        for (int i = 0; i < r; i++)
          if (i != t) {
            int a = d[i][t];
            if (a < 2 * s && (a & 1))
              ok = false;
            v[i] = min(s, a / 2);
          }
        // When the valuation lies strictly above all differences
        // s=floor(D/2)+1 suffices. Zero roots use this case too.
        if (!ok || seen.count(v))
          continue;
        int common = 0;
        for (int i = 0; i < r && ok; i++)
          for (int j = 0; j < i; j++) {
            int a = d[i][j], lo = min(v[i], v[j]);
            if (v[i] != v[j] && a != 2 * lo)
              ok = false;
            if (v[i] == v[j] && (a < 2 * lo + (p == 2 ? 3 : 0)))
              ok = false;
          }
        if (!ok)
          continue;
        // For a lower root valuation the unit in b_i-b_t, times u,
        // must be a square unit at p.
        for (int i = 0; i < r && ok; i++)
          if (v[i] < s) {
            Z z = B[i] - B[t], pw;
            mpz_ui_pow_ui(pw.get_mpz_t(), p, 2 * v[i]);
            z /= pw;
            if (p == 2) {
              // Odd-square congruences use mod 4 for a one-step gap.
              int m = s - v[i] >= 2 ? 8 : 4;
              int a = mod(z, m);
              if (common && (common - a) % min(m, common >= 8 ? 8 : 4))
                ok = false;
              if (!common || m == 8)
                common = a + (m == 8 ? 8 : 0);
            } else {
              Z P = p;
              int a = mpz_legendre(z.get_mpz_t(), P.get_mpz_t());
              assert(a);
              if (common && common != a)
                ok = false;
              common = a;
            }
          }
        if (ok)
          seen.insert(v);
      }
    levels.assign(seen.begin(), seen.end());
  }
};
using Locals = map<int, Local>;
Locals localdata(const Vec &B) {
  Locals L;
  for (int i = 0; i < int(B.size()); i++)
    for (int j = 0; j < i; j++) {
      Z a = abs(B[i] - B[j]);
      assert(a > 0);
      for (int p = 2; a > 1; p += (p == 2 ? 1 : 2)) {
        assert(p <= 31000);
        if (mod(a, p))
          continue;
        int e = 0;
        while (mod(a, p) == 0) {
          a /= p;
          e++;
        }
        L[p].d[i][j] = L[p].d[j][i] = e;
      }
    }
  for (auto &[p, l] : L)
    l.prepare(p, B);
  return L;
}
struct Block {
  int p, e;
  vector<int> choices;
};
using Blocks = vector<Block>;
Blocks constraints(const Locals &loc, const Graph &g, const vector<int> &group,
                   uint64_t &raw) {
  int n = g.size();
  Blocks blocks;
  raw = 1;
  for (auto &[p, l] : loc) {
    int E = 0;
    int d[6], idx = 0;
    for (auto [a, b] : g) {
      E += l.d[a][b];
      d[idx++] = l.d[a][b];
    }
    if (!E)
      continue;
    raw *= E + 1;
    vector<bool> seen(E + 1);
    // Here a set bit denotes a high-valuation edge, a difference.
    for (int mask : group)
      if (bitcount(mask) == n / 2) {
        int s = 0;
        for (int j = 0; j < n; j++)
          if (mask >> j & 1)
            s += d[j];
        seen[s] = true;
      }
    for (const Small &v : l.levels) {
      int j = 0, lo[6], s0 = 0;
      for (auto [a, b] : g) {
        int t = min(v[a], v[b]);
        lo[j] = t + (p == 2 && d[j] > 2 * t);
        s0 += lo[j];
        j++;
      }
      for (int mask : group) {
        int s = s0;
        for (int j = 0; j < n; j++)
          if (mask >> j & 1)
            s += d[j] - 2 * lo[j];
        assert(s >= 0 && s <= E);
        seen[s] = true;
      }
    }
    Block b{p, E, {}};
    for (int i = 0; i <= E; i++)
      if (seen[i])
        b.choices.push_back(i);
    blocks.push_back(b);
  }
  return blocks;
}
