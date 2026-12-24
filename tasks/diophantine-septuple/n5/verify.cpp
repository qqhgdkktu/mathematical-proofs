#ifdef NDEBUG
#error Assertions must be enabled.
#endif
// Second arithmetic pass. The only imported number-theory routines are GMP
// integers.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <gmpxx.h>
#include <iostream>
#include <map>
#include <set>
#include <vector>
using namespace std;
using Z = mpz_class;
using W = uint64_t;
using Edge = pair<int, int>;
using G = vector<Edge>;
using V = vector<Z>;
using Small = array<int, 7>;
using Mat = array<Small, 7>;
int red(const Z &a, int p) { return mpz_fdiv_ui(a.get_mpz_t(), p); }
int powmod(int x, int a, int p) {
  int ret = 1;
  while (a) {
    if (a & 1)
      ret = ret * x % p;
    x = x * x % p;
    a /= 2;
  }
  return ret;
}
int bits(int i) { return popcount(unsigned(i)); }
struct AtPrime {
  int p, r, top = 0;
  Mat d{};
  vector<Small> profiles;
  // Find all allowable capped root valuations directly using each pair.
  void extend(const V &B, Small &v, int j, int unit, int prec) {
    if (j == r) {
      profiles.push_back(v);
      return;
    }
    for (int t = 0; t <= top; t++) {
      int want = unit, mod = prec;
      bool ok = true;
      for (int i = 0; i < j && ok; i++) {
        int a = d[i][j];
        if (t == v[i]) {
          if (a < 2 * t + (p == 2 ? 3 : 0))
            ok = false;
        } else {
          int lo = min(t, v[i]);
          if (a != 2 * lo) {
            ok = false;
            break;
          }
          Z c = t < v[i] ? Z(B[j] - B[i]) : Z(B[i] - B[j]);
          for (int k = 0; k < a; k++)
            c /= p;
          int m = (p == 2 ? (abs(t - v[i]) >= 2 ? 8 : 4) : p);
          int h = p == 2 ? red(c, m) : powmod(red(c, p), (p - 1) / 2, p);
          if (mod && (want - h) % min(m, mod)) {
            ok = false;
            break;
          }
          if (m > mod) {
            mod = m;
            want = h;
          }
        }
      }
      if (ok) {
        v[j] = t;
        extend(B, v, j + 1, want, mod);
      }
    }
  }
  vector<int> admissible(const G &g, const vector<int> &C) const {
    int E = 0;
    for (auto [i, j] : g)
      E += d[i][j];
    if (!E)
      return {};
    set<int> powers;
    for (int z : C) {
      if (bits(z) * 2 == int(g.size())) {
        int val = 0;
        for (int j = 0; j < int(g.size()); j++)
          if (z >> j & 1)
            val += d[g[j].first][g[j].second];
        powers.insert(val);
      }
      for (auto &v : profiles) {
        int a = 0;
        for (int k = 0; k < int(g.size()); k++) {
          auto [i, j] = g[k];
          int low = min(v[i], v[j]);
          if (p == 2 && v[i] == v[j])
            ++low;
          a += (z >> k & 1) ? d[i][j] - low : low;
        }
        assert(a >= 0 && a <= E);
        powers.insert(a);
      }
    }
    return {powers.begin(), powers.end()};
  }
};
vector<AtPrime> places(const V &B) {
  map<int, Mat> div;
  for (int i = 0; i < int(B.size()); i++)
    for (int j = 0; j < i; j++) {
      Z n = abs(B[i] - B[j]);
      assert(n > 0);
      for (int q = 2; n != 1; q++) {
        assert(q <= 31000);
        if (n % q != 0)
          continue;
        do {
          n /= q;
          div[q][i][j]++;
          div[q][j][i]++;
        } while (n % q == 0);
      }
    }
  vector<AtPrime> answer;
  for (auto &[p, d] : div) {
    AtPrime A;
    A.p = p;
    A.r = B.size();
    A.d = d;
    for (auto &row : d)
      A.top = max(A.top, 1 + *max_element(row.begin(), row.end()) / 2);
    Small s{};
    A.extend(B, s, 0, 0, 0);
    answer.push_back(A);
  }
  return answer;
}
vector<vector<int>> parity_classes(const G &g) {
  vector<int> cycles;
  int N = 1 << g.size();
  for (int m = 1; m < N; m++) {
    unsigned odd = 0;
    for (int j = 0; j < int(g.size()); j++)
      if (m >> j & 1) {
        auto [a, b] = g[j];
        odd ^= (1u << a) | (1u << b);
      }
    if (!odd)
      cycles.push_back(m);
  }
  map<vector<int>, vector<int>> M;
  for (int m = 0; m < N; m++) {
    vector<int> a;
    for (int s : cycles)
      a.push_back(bits(s & m) % 2);
    M[a].push_back(m);
  }
  vector<vector<int>> out;
  for (auto &[k, v] : M)
    if (any_of(v.begin(), v.end(),
               [&](int m) { return bits(m) * 2 == int(g.size()); }))
      out.push_back(v);
  return out;
}
struct Point {
  Z u;
  V X;
};
struct Chart {
  Small x{};
  int scale;
  int ref = -1;
};
struct Prime {
  int p;
  vector<Chart> points;
  Prime(int q, const V &B, const vector<Point> &known) : p(q) {
    vector<int> sq(p, -1);
    for (int i = p - 1; i >= 0; i--)
      sq[i * i % p] = i;
    Small b;
    for (int i = 0; i < int(B.size()); i++)
      b[i] = red(B[i], p);
    // z != 0 and the chart Q = 0. Dummy index z=0 denotes z=infinity.
    for (int z = 0; z < p; z++) {
      int factor = z ? z : powmod(b[1], p - 2, p);
      Chart c;
      c.scale = powmod(factor, p - 2, p);
      bool ok = true, unit = true;
      for (int i = 0; i < int(B.size()); i++) {
        int y = sq[((z ? 1 : 0) + b[i] * factor) % p];
        if (y < 0) {
          ok = false;
          break;
        }
        c.x[i] = y;
        unit = unit && y;
      }
      if (!ok)
        continue;
      if (unit && z) {
        for (int i = 0; i < int(known.size()); i++) {
          int Q = red(known[i].X[0], p);
          if (Q && Q * Q % p * z % p == red(known[i].u, p)) {
            c.ref = i;
            break;
          }
        }
      }
      points.push_back(c);
    }
  }
};
struct Constant {
  Z num, lin, quad;
};
vector<Constant> constants(const G &g, const vector<int> &C, const V &B) {
  vector<Constant> out;
  for (int m : C)
    if (bits(m) * 2 == int(g.size())) {
      Z d = 1;
      array<Z, 2> lin{}, quad{};
      for (int k = 0; k < int(g.size()); k++) {
        auto [i, j] = g[k];
        int z = m >> k & 1;
        if (z)
          d *= B[i] - B[j];
        Z a = B[i] + B[j];
        quad[z] += a * lin[z] - B[i] * B[i] - B[j] * B[j];
        lin[z] += a;
      }
      out.push_back({abs(d), lin[0] - lin[1], quad[0] - quad[1]});
    }
  return out;
}
struct Table {
  int p;
  vector<unsigned char> bits;
  vector<int> refs;
  int size;
  Table(const G &g, const vector<int> &C, const vector<Constant> &D,
        const Prime &F)
      : p(F.p), bits(p) {
    for (auto &c : D) {
      int a = red(c.num, p);
      assert(a);
      bits[a] |= 2;
      bits[p - a] |= 2;
    }
    for (const Chart &t : F.points) {
      int s = powmod(t.scale, g.size() / 2, p);
      if (t.ref >= 0)
        refs.push_back(t.ref);
      for (int m : C) {
        int a = s;
        for (int k = 0; k < int(g.size()); k++) {
          auto [i, j] = g[k];
          int y = t.x[i] + ((m >> k & 1) ? -t.x[j] : t.x[j]);
          a = a * y % p;
        }
        a = abs(a);
        assert(a);
        int flag = t.ref < 0 ? 1 : 4;
        bits[a] |= flag;
        bits[p - a] |= flag;
      }
    }
    size = count_if(bits.begin(), bits.end(), [](int a) { return a; });
  }
  bool admits(const Z &k, const G &g, const vector<int> &C,
              const vector<Constant> &D, const vector<Point> &known) const {
    int a = red(k, p);
    int f = bits[a];
    if (!f)
      return false;
    if (f & 1)
      return true;
    if (f & 2)
      for (auto &c : D) {
        int u = red(c.num, p);
        if (u != a && p - u != a)
          continue;
        if (c.num != k)
          return true;
        if (c.lin != 0) {
          if (!red(c.lin, p))
            return true;
        } else if (!red(c.quad, p))
          return true;
      }
    if (f & 4)
      for (int r : refs) {
        // A one-step lift in w: (X + p*u/(2X))^2 = X^2+p*u mod p^2.
        const Point &T = known[r];
        int p2 = p * p;
        Z U = 1;
        for (int j = 0; j < int(g.size()) / 2; j++)
          U *= T.u;
        U *= k;
        int b = red(U, p);
        for (int m : C) {
          int y = 1;
          for (int j = 0; j < int(g.size()); j++) {
            auto [i, l] = g[j];
            int sign = m >> j & 1 ? 1 : -1;
            y = y * (red(T.X[i], p) - sign * red(T.X[l], p)) % p;
          }
          y = abs(y);
          if (y != b && p - y != b)
            continue;
          Z exact = 1;
          long long val = 1;
          auto move = [&](int i) {
            int t = red(T.X[i], p2);
            assert(t % p);
            return (t +
                    p * (red(T.u, p) * powmod(2 * (t % p) % p, p - 2, p) % p)) %
                   p2;
          };
          for (int j = 0; j < int(g.size()); j++) {
            auto [i, l] = g[j];
            int sign = m >> j & 1 ? 1 : -1;
            exact *= T.X[i] - sign * T.X[l];
            val = val * (move(i) - sign * move(l)) % p2;
          }
          if (abs(exact) != abs(U) || (val + p2) % p2 == red(exact, p2))
            return true;
        }
      }
    return false;
  }
};
struct Pack {
  int p;
  size_t words;
  vector<W> data;
  W *row(int r) { return data.data() + r * words; }
  // The low positions enumerate at most 64 choices. Further factors
  // concatenate whole words, with padding left zero.
  Pack(const Table &T, const V &low, const vector<V> &blocks)
      : p(T.p), words(1), data(p) {
    for (int j = 0; j < int(low.size()); j++) {
      int s = red(low[j], p);
      assert(s);
      for (int i = 1; i < p; i++)
        if (T.bits[s * i % p])
          data[i] |= W(1) << j;
    }
    for (auto &block : blocks) {
      size_t n = words * block.size();
      vector<W> v(n * p);
      for (size_t j = 0; j < block.size(); j++) {
        int s = red(block[j], p);
        assert(s);
        for (int i = 1; i < p; i++)
          memcpy(v.data() + i * n + j * words, row(i * s % p),
                 sizeof(W) * words);
      }
      words = n;
      data.swap(v);
    }
  }
};
struct Work {
  V low{1}, left{1};
  vector<V> high;
  W space = 1;
  static V times(const V &X, const V &Y) {
    V t;
    t.reserve(X.size() * Y.size());
    for (const Z &y : Y)
      for (const Z &x : X)
        t.emplace_back(x * y);
    return t;
  }
  Work(const vector<AtPrime> &A, const G &g, const vector<int> &C, W expected) {
    W original = 1;
    vector<V> factors;
    for (auto &a : A) {
      int d = 0;
      for (auto [i, j] : g)
        d += a.d[i][j];
      if (!d)
        continue;
      original *= d + 1;
      auto e = a.admissible(g, C);
      assert(!e.empty());
      V pp;
      for (int k : e) {
        Z pow = 1;
        while (k-- > 0)
          pow *= a.p;
        pp.push_back(pow);
      }
      space *= pp.size();
      factors.push_back(pp);
    }
    assert(expected == original);
    // Keep an inexpensive inner dimension and reverse the factor order.
    reverse(factors.begin(), factors.end());
    size_t bound = max<size_t>(64, min<size_t>(60000, sqrt(15. * space)));
    size_t width = 1;
    for (auto &block : factors) {
      if (block.size() > 1 && low.size() * block.size() <= 64)
        low = times(low, block);
      else if (block.size() > 1 && width * block.size() * 64 <= bound) {
        high.push_back(block);
        width *= block.size();
      } else
        left = times(left, block);
    }
    assert(low.size() <= 64 && left.size() * width * low.size() == space);
  }
  Z right(size_t i, int t) const {
    assert(t < int(low.size()));
    Z u = low[t];
    for (auto &block : high) {
      u *= block[i % block.size()];
      i /= block.size();
    }
    assert(!i);
    return u;
  }
};
void scan(const V &B, const G &g, const vector<int> &C,
          const vector<Point> &known, const vector<Prime> &fs,
          const vector<AtPrime> &a, W expected, const Z &H, W &volume, W &check,
          set<Z> &leftover) {
  Work job(a, g, C, expected);
  volume += job.space;
  auto D = constants(g, C, B);
  vector<Table> F;
  F.reserve(fs.size());
  size_t n = g.size() == 4 ? 18 : (C.size() <= 16 || B.size() == 7 ? 41 : 112);
  for (size_t i = 0; i < n; i++)
    F.emplace_back(g, C, D, fs[i]);
  stable_sort(F.begin(), F.end(),
              [](auto &x, auto &y) { return x.size * y.p < y.size * x.p; });
  vector<Pack> sieve;
  double score = job.space;
  for (auto &f : F) {
    sieve.emplace_back(f, job.low, job.high);
    score *= double(f.size) / (f.p - 1);
    if (score < 140 && sieve.size() >= 3)
      break;
  }
  vector<W *> rows;
  for (auto &x : job.left) {
    rows.clear();
    for (auto &t : sieve)
      rows.push_back(t.row(red(x, t.p)));
    for (size_t i = 0; i < sieve[0].words; i++) {
      W live = rows[0][i] & rows[1][i] & rows[2][i];
      for (size_t j = 3; live && j < rows.size(); j++)
        live &= rows[j][i];
      while (live) {
        Z k = x * job.right(i, countr_zero(live));
        live &= live - 1;
        assert(H % k == 0);
        if (k * k > H)
          continue;
        ++check;
        bool yes = true;
        for (size_t u = 0; u < fs.size(); u++) {
          if (u == F.size())
            F.emplace_back(g, C, D, fs.at(u));
          if (!F[u].admits(k, g, C, D, known)) {
            yes = false;
            break;
          }
        }
        if (yes)
          leftover.insert(k);
      }
    }
  }
}
int main() {
  string key;
  int r;
  while (cin >> key >> r) {
    assert(r == 6 || r == 7);
    V B(r);
    for (auto &b : B)
      cin >> b;
    assert(B[0] == 0);
    vector<AtPrime> a = places(B);
    int m, h;
    cin >> m >> h;
    assert(h <= 3 && h >= 0 && m > 0);
    vector<Point> known(h);
    for (auto &t : known) {
      cin >> t.u;
      t.X.resize(r);
      for (auto &x : t.X)
        cin >> x;
      for (int j = 0; j < r; j++)
        assert(t.X[j] * t.X[j] == t.X[0] * t.X[0] + t.u * B[j]);
    }
    vector<Prime> fs;
    for (int q = 19; q < 1650; q++) {
      bool ok = true;
      for (int d = 2; d * d <= q; d++)
        if (q % d == 0)
          ok = false;
      if (!ok)
        continue;
      for (int i = 0; i < r; i++)
        for (int j = 0; j < i; j++)
          if (red(B[i] - B[j], q) == 0)
            ok = false;
      if (ok)
        fs.emplace_back(q, B, known);
    }
    assert(fs.size() >= 112);
    stable_sort(fs.begin(), fs.end(), [](auto &x, auto &y) {
      return (x.points.size() + 2) * y.p < (y.points.size() + 2) * x.p;
    });
    for (int j = 0; j < m; j++) {
      int n;
      cin >> n;
      assert(n == 4 || n == 6);
      G g(n);
      Z H = 1;
      for (auto &[i, l] : g) {
        cin >> i >> l;
        assert(i >= 0 && i < l && l < r);
        H *= abs(B[i] - B[l]);
      }
      W expected;
      cin >> expected;
      assert(cin);
      W volume = 0, check = 0;
      set<Z> R;
      for (auto &C : parity_classes(g))
        scan(B, g, C, known, fs, a, expected, H, volume, check, R);
      cout << key << " " << j << " " << expected << " " << volume << " "
           << check << " " << R.size();
      for (auto &v : R)
        cout << " " << v;
      cout << endl;
    }
  }
  assert(cin.eof());
}
