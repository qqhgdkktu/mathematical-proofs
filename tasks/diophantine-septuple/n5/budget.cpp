// Independent count before the gap tests, in increasing prime order.
// Products below are protected by comparisons with the remaining budget.
#ifdef NDEBUG
#error Assertions required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using I = __uint128_t;
using namespace std;
constexpr uint64_t q = 16365175353521923500ULL;
constexpr I H = I(10000000000ULL) * 10000000000ULL;
constexpr array<int, 9> sieve = {7, 17, 23, 29, 73, 79, 83, 103, 263};
constexpr array<int, 8> extra = {2, 3, 5, 11, 13, 41, 47, 1289};
constexpr int64_t top[] = {0, -80993, -63545625, 17917, 14432, 3276, 1089759500};
constexpr int64_t bot[] = {1, 266500, 272489444, 25740, 14625, 2255, 480464127};
bool eligible[1290][1290];
uint64_t charge[1290];
vector<int> primes;
uint64_t total, signed_total, accepted, multiplicity;
uint64_t part(uint64_t a, int p) {
  uint64_t b = 1;
  while (a % p == 0) { b *= p; a /= p; }
  return b;
}
void setup(int p, bool unrestricted) {
  int k = p == 2 ? 32 : p;
  vector<bool> square(k);
  for (int j = 0; j < k; ++j) square[j*j % k] = true;
  int b[7];
  for (int i = 0; i < 7; i++) {
    assert(q % bot[i] == 0);
    b[i] = (int(q / bot[i] % k) * (int(top[i] % k) + k)) % k;
  }
  for (int u = 0; u < k; ++u) {
    if (u % p == 0) { eligible[k][u] = true; continue; }
    for (int z = 0; z < k; z += unrestricted ? 1 : p) {
      bool good = true;
      for (int v : b) good &= square[(z*z + u*v) % k];
      if (good) { eligible[k][u] = true; break; }
    }
  }
  charge[k] = part(q, p);
}
void consider(I n, I cost, int tau) {
  ++total;
  bool plus = true, minus = true;
  for (int p : sieve) {
    int t = n % p;
    plus &= eligible[p][t];
    minus &= eligible[p][(p-t)%p];
    if (!plus && !minus) return;
  }
  signed_total += plus + minus;
  for (int s : {1,-1}) {
    if (s > 0 ? !plus : !minus) continue;
    I c = cost;
    for (int p : extra) {
      int k = p == 2 ? 32 : p;
      if (!eligible[k][(k + s * int(n % k)) % k]) c *= charge[k];
      if (c > H) break;
    }
    if (c <= H) { ++accepted; multiplicity += tau; }
  }
}
void visit(size_t start, int count, I n, I price, int tau) {
  if (count >= 12) consider(n, price, tau);
  for (size_t j = start; j < primes.size(); j++) {
    int p = primes[j];
    // This lower bound intentionally ignores all first-power surcharges.
    I low = price;
    for (int i = 0; i < max(1, 12-count); ++i) {
      if (j+i == primes.size()) return;
      low *= primes[j+i];
      if (low > H) return;
    }
    I fee = part(q, p) * (p == 2 ? 4 : 1);
    I x = n, y = price * fee;
    for (int e = 1; low * fee <= H; ++e) {
      x *= p; y *= p;
      visit(j+1, count+1, x, y, tau * (e+1));
      fee *= p;
    }
  }
}
int main() {
  for (int p : sieve) setup(p, true);
  for (int p : extra) setup(p, false);
  // All omitted primes cost at least 50001. The eleven cheapest distinct
  // weights below already suffice to exclude any such prime.
  vector<uint64_t> weights;
  for (int p = 2; p <= 50000; ++p) {
    bool prime = true;
    for (int d = 2; d*d <= p; ++d)
      if (p % d == 0) { prime = false; break; }
    if (prime) {
      primes.push_back(p);
      weights.push_back(p * part(q,p) * (p == 2 ? 4 : 1));
    }
  }
  sort(weights.begin(), weights.end());
  assert(weights[10] < 50001);
  I least = 1;
  for (int i = 0; i < 11; i++) least *= weights[i];
  assert(least * 50001 > H);
  visit(0,0,1,1,1);
  cout << total << ' ' << signed_total << ' ' << accepted << ' ' << multiplicity << endl;
  assert(total == 213961734 && signed_total == 17040186 &&
         accepted == 178737 && multiplicity == 902032384);
}
