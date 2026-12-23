#ifdef NDEBUG
#error Assertions must be enabled.
#endif
#include "local.hpp"
#include <chrono>
using U = uint64_t;
struct Infinity {
  Z c, a, b;
};
vector<Infinity> limits(const Vec &B, const Graph &g,
                        const vector<int> &group) {
  vector<Infinity> out;
  for (int m : group)
    if (bitcount(m) == g.size() / 2) {
      Z c = 1, a = 0, b = 0;
      for (int j = 0; j < int(g.size()); j++) {
        auto [u, v] = g[j];
        const Z &x = B[u], &y = B[v];
        int high = (m >> j) & 1;
        if (high)
          c *= x - y;
        a += (1 - 2 * high) * (x + y);
        b += (1 - 2 * high) * (3 * (x * x + y * y) + 2 * x * y);
      }
      out.push_back({abs(c), a, b});
    }
  return out;
}
struct Base {
  Z u;
  Vec X;
};
struct Lift {
  Z denominator, q2, u;
  int r;
  vector<pair<Z, Z>> pairs;
};
vector<Lift> lifts(const vector<Base> &known, const Graph &g,
                   const vector<int> &cls) {
  vector<Lift> out;
  for (auto &row : known) {
    Lift z;
    z.u = row.u;
    z.r = row.X.size();
    z.q2 = row.X[0] * row.X[0];
    Z d = 1;
    for (int i = 0; i < g.size() / 2; i++)
      d *= abs(row.u);
    z.denominator = d;
    Z P = 1;
    for (auto &x : row.X)
      P *= x;
    if (P == 0)
      continue;
    for (int mask : cls) {
      Z val = 1, der = 0;
      for (int j = 0; j < int(g.size()); j++) {
        auto [i, l] = g[j];
        int sign = (mask >> j & 1) ? 1 : -1;
        val *= row.X[i] - sign * row.X[l];
        der += sign * (P / (row.X[i] * row.X[l]));
      }
      z.pairs.emplace_back(abs(val), der);
    }
    out.push_back(z);
  }
  return out;
}
struct Screen {
  int p;
  vector<unsigned char> finite;
  vector<unsigned char> any, other;
  vector<tuple<int, const Lift *, int>> near;

  int cnt = 0;
  Screen(const Field &f, const Graph &g, const vector<int> &group,
         const vector<Infinity> &infinity, const vector<Lift> &known)
      : p(f.p), finite(p), any(p), other(p) {
    for (const auto &z : known) {
      int u = mod(z.denominator, p);
      if (u)
        near.emplace_back(0, &z, f.inverse[u]);
    }
    const int n = g.size();
    for (size_t h = 0; h < f.charts.size(); h++) {
      auto &x = f.charts[h];
      int scale0 = (x[1] * x[1] % p - x[0] * x[0] % p + p) % p *
                   f.inverse[(f.B[1] - f.B[0] + p) % p] % p;
      int w = x[0] * x[0] % p * f.inverse[scale0] % p;
      bool regular = true;
      if (!known.empty())
        for (int i = 0; i < known[0].r; i++)
          if (!x[i])
            regular = false;
      bool at_known = false;
      if (regular)
        for (auto &entry : near) {
          const Lift *z = get<1>(entry);
          if (mod(z->u, p) * w % p == mod(z->q2, p)) {
            get<0>(entry) = 1;
            at_known = true;
          }
        }
      int scale = f.scales[h];
      if (n == 6) {
        int e = scale0;
        assert(e && e * e % p * scale % p == 1);
        scale = scale * f.inverse[e] % p;
      }
      // A set bit selects the difference. Signs at the vertices can
      // change from one reduction to another but the coset cannot.
      int v[64] = {scale}, N = 1;
      for (auto [i, j] : g) {
        for (int a = 0; a < N; a++) {
          v[a + N] = v[a] * (x[i] - x[j]) % p;
          v[a] = v[a] * (x[i] + x[j]) % p;
        }
        N *= 2;
      }
      for (int idx : group) {
        int t = abs(v[idx]);
        assert(t);
        finite[t] = finite[p - t] = 1;
        if (!at_known)
          other[t] = other[p - t] = 1;
      }
    }
    any = finite;
    for (auto &c : infinity) {
      int a = mod(c.c, p);
      assert(a);
      any[a] = any[p - a] = 1;
    }
    cnt = accumulate(any.begin(), any.end(), 0);
  }
  bool accepts(const Z &k, const vector<Infinity> &infinity) const {
    int a = mod(k, p);
    if (!any[a])
      return false;
    if (other[a])
      return true;
    if (finite[a]) {
      for (auto &[yes, z, inv] : near)
        if (yes) {
          for (const auto &[num, der] : z->pairs) {
            int r = mod(num, p) * inv % p;
            if (r != a && p - r != a)
              continue;
            if (num != k * z->denominator || mod(der, p) == 0)
              return true;
          }
        }
    }
    for (auto &c : infinity) {
      int r = mod(c.c, p);
      if (r != a && p - r != a)
        continue;
      if (c.c != k)
        return true;
      if (mod(c.a, p))
        continue;
      if (c.a == 0 && mod(c.b, p))
        continue;
      return true;
    }
    return false;
  }
};
struct PowerBlock {
  Vec powers;
  explicit PowerBlock(const Block &b) {
    for (int a : b.choices) {
      Z h;
      mpz_ui_pow_ui(h.get_mpz_t(), b.p, a);
      powers.push_back(h);
    }
  }
};
struct Packed {
  int p;
  size_t words;
  vector<U> tab;
  const U *row(int i) const { return tab.data() + i * words; }
  // Row a marks all right-hand products y for which a*y is allowed.
  Packed(const Screen &s, const vector<PowerBlock> &R) : p(s.p) {
    words = 1;
    tab.assign(s.any.begin(), s.any.end());
    size_t width = 1;
    for (const auto &block : R) {
      size_t next = width * block.powers.size();
      size_t stride = (next + 63) / 64;
      vector<U> buf(p * stride);
      size_t bit = 0;
      for (const Z &factor : block.powers) {
        int r = mod(factor, p);
        assert(r);
        int shift = bit % 64;
        size_t start = bit / 64;
        for (int i = 1; i < p; i++) {
          const U *src = row(i * r % p);
          U *dst = buf.data() + stride * i + start;
          if (shift == 0) {
            for (size_t j = 0; j < words; j++)
              dst[j] |= src[j];
          } else {
            for (size_t j = 0; j < words; j++) {
              dst[j] |= src[j] << shift;
              if (start + j + 1 < stride)
                dst[j + 1] |= src[j] >> (64 - shift);
            }
          }
        }
        bit += width;
      }
      width = next;
      words = stride;
      tab.swap(buf);
    }
  }
};
struct Split {
  vector<PowerBlock> L, R;
  U l = 1, r = 1;
  Split(Blocks b, U count) {
    sort(b.begin(), b.end(),
         [](auto &x, auto &y) { return x.choices.size() > y.choices.size(); });
    U target = min<U>(75000, max<U>(64, sqrt(20. * count)));
    for (auto &a : b) {
      if (a.choices.size() > 1 && r * a.choices.size() <= target) {
        R.emplace_back(a);
        r *= a.choices.size();
      } else {
        L.emplace_back(a);
        l *= a.choices.size();
      }
    }
    assert(l * r == count);
  }
  static Z eval(const vector<PowerBlock> &f, U i) {
    Z t = 1;
    for (auto &block : f) {
      auto &v = block.powers;
      t *= v[i % v.size()];
      i /= v.size();
    }
    assert(i == 0);
    return t;
  }
};
struct Stats {
  U divisors = 0, local = 0, shortlist = 0, remaining = 0;
  int graphs = 0;
};
void test(const Vec &B, const Graph &g, const vector<int> &cls, const Blocks &b,
          const vector<Field> &fields, const Z &H, set<Z> &out, Stats &stats,
          const vector<Base> &known) {
  auto base = lifts(known, g, cls);
  U count = 1;
  for (auto &f : b)
    count *= f.choices.size();
  stats.local += count;
  if (!count)
    return;
  auto inf = limits(B, g, cls);
  assert(!inf.empty());
  vector<Screen> screens;
  screens.reserve(fields.size());
  int m = (g.size() == 4 ? 22 : (cls.size() > 16 && B.size() == 6 ? 115 : 52));
  for (int j = 0; j < m; j++)
    screens.emplace_back(fields[j], g, cls, inf, base);
  sort(screens.begin(), screens.end(),
       [](const auto &a, const auto &b) { return a.cnt * b.p < b.cnt * a.p; });
  vector<Packed> masks;
  Split sp(b, count);
  double est = count;
  for (int i = 0; i < min(m, 96); i++) {
    auto &s = screens[i];
    masks.emplace_back(s, sp.R);
    est *= double(s.cnt) / (s.p - 1);
    if (i >= 2 && est < 100)
      break;
  }
  const U *ptr[96];
  const size_t words = masks[0].words;
  for (U i = 0; i < sp.l; i++) {
    Z x = Split::eval(sp.L, i);
    int n = 0;
    for (auto &f : masks)
      ptr[n++] = f.row(mod(x, f.p));
    for (size_t j = 0; j < words; j++) {
      U live = ptr[0][j] & ptr[1][j] & ptr[2][j];
      for (int k = 3; live && k < n; k++)
        live &= ptr[k][j];
      while (live) {
        U idx = j * 64 + countr_zero(live);
        live &= live - 1;
        assert(idx < sp.r);
        Z z = x * Split::eval(sp.R, idx);
        if (z * z > H)
          continue;
        stats.shortlist++;
        bool accepted = true;
        for (auto &s : screens)
          if (!s.accepts(z, inf)) {
            accepted = false;
            break;
          }
        while (accepted && screens.size() < fields.size()) {
          screens.emplace_back(fields[screens.size()], g, cls, inf, base);
          if (!screens.back().accepts(z, inf))
            accepted = false;
        }
        if (accepted) {
          assert(z > 0 && H % z == 0);
          out.insert(z);
        }
      }
    }
  }
}
vector<Field> primes(const Vec &B, int maxp) {
  vector<Field> fs;
  for (int p = 19; p < maxp; p += 2) {
    bool good = true;
    for (int j = 3; j * j <= p; j += 2)
      if (p % j == 0) {
        good = false;
        break;
      }
    if (!good)
      continue;
    set<int> labels;
    for (auto &b : B)
      labels.insert(mod(b, p));
    if (labels.size() == B.size())
      fs.emplace_back(p, B);
  }
  assert(fs.size() >= 115);
  stable_sort(fs.begin(), fs.end(), [](auto &a, auto &b) {
    return (a.charts.size() + 1) * b.p < (b.charts.size() + 1) * a.p;
  });
  return fs;
}
int main() {
  string key;
  int r;
  while (cin >> key >> r) {
    auto start = chrono::steady_clock::now();
    assert(r == 6 || r == 7);
    Vec B(r);
    for (auto &x : B)
      cin >> x;
    auto loc = localdata(B);
    auto fs = primes(B, 1650);
    int m;
    cin >> m;
    int nbase;
    cin >> nbase;
    assert(0 <= nbase && nbase <= 4);
    vector<Base> known(nbase);
    for (auto &t : known) {
      cin >> t.u;
      t.X.resize(r);
      for (auto &x : t.X)
        cin >> x;
      for (int i = 0; i < r; i++)
        assert(t.X[i] * t.X[i] == t.X[0] * t.X[0] + B[i] * t.u);
    }
    Stats s{};
    for (int i = 0; i < m; i++) {
      int n;
      cin >> n;
      assert(n == 4 || n == 6);
      Graph g(n);
      Z H = 1;
      for (auto &[a, b] : g) {
        cin >> a >> b;
        assert(a >= 0 && a < b && b < r);
        H *= abs(B[a] - B[b]);
      }
      U expected;
      cin >> expected;
      assert(cin);
      set<Z> out;
      U pre = s.local, short0 = s.shortlist;
      for (auto &cls : classes(r, g)) {
        auto inf = limits(B, g, cls);
        if (inf.empty())
          continue;
        U orig;
        auto b = constraints(loc, g, cls, orig);
        assert(orig == expected);
        test(B, g, cls, b, fs, H, out, s, known);
      }
      s.graphs++;
      s.divisors += expected;
      s.remaining += out.size();
      cout << key << " " << i << " " << expected << " " << s.local - pre << " "
           << s.shortlist - short0 << " " << out.size();
      for (auto &z : out)
        cout << " " << z;
      cout << endl;
    }
    cout.flush();
    cerr
        << key << " " << s.graphs << " " << s.divisors << " " << s.local << " "
        << s.shortlist << " " << s.remaining << " "
        << chrono::duration<double>(chrono::steady_clock::now() - start).count()
        << endl;
  }
  assert(cin.eof());
}
