#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;
using Z = mpz_class;
using Vec = vector<Z>;
using Small = array<int, 7>;
int mod(const Z &x, int p) { return mpz_fdiv_ui(x.get_mpz_t(), p); }
struct Field {
  int p;
  Small B{};
  vector<Small> charts;
  vector<int> inverse;
  Field(int prime, const Vec &b) : p(prime), inverse(p) {
    int n = b.size();
    vector<int> root(p, -1);
    for (int i = 0; i < n; ++i)
      B[i] = mod(b[i], p);
    for (int i = 0; i < p; ++i)
      root[i * i % p] = i;
    inverse[1] = 1;
    for (int i = 2; i < p; ++i)
      inverse[i] = p - p / i * inverse[p % i] % p;
    // A chart stores square roots of e*(w+b_i). The first four factors carry
    // the common multiplier e^2, which scales[m] cancels.
    int ns = find(root.begin(), root.end(), -1) - root.begin();
    for (int w = 0; w < p; ++w)
      for (int e : {1, ns}) {
        Small x{};
        bool ok = true;
        for (int i = 0; i < n; ++i) {
          x[i] = root[(w + B[i]) * e % p];
          if (x[i] < 0) {
            ok = false;
            break;
          }
        }
        if (ok) {
          charts.push_back(x);
          scales.push_back(inverse[e] * inverse[e] % p);
        }
      }
  }
  vector<int> scales;
};
