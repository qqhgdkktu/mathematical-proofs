// Integer certificates and finite search for RESTRICTIONS.md.
// c++ -std=c++20 -O3 check_58.cpp -o check_58 && ./check_58
#include <algorithm>
#include <array>
#include <bit>
#include <cstdio>
#include <cstdlib>
#include <utility>
#include <vector>

using namespace std;

void require(bool ok, const char* message) {
    if (!ok) {
        fprintf(stderr, "FAILED: %s\n", message);
        exit(1);
    }
}

struct Row {
    int A, B, C, D, E, g[6];
    int term(int t, int j, int a, int b) const {
        return (1-j)*(t-b)*g[a] + A*a + B*(b-j*t) + C*j + D + E*t;
    }
};

struct Certificate {
    int scale;
    Row row[5];

    void check() const {
        for (int r = 1; r <= 5; ++r) {
            const Row& x = row[r-1];
            require(scale > 0 && x.A >= 0 && x.C >= 0, "sign");
            for (int a = 0; a <= r; ++a) {
                for (int c = 0; c <= r; ++c)
                    require(x.g[a] + x.g[c] <= scale*max(0, r-a-c), "outside edge");
                for (int t = 1; t <= 5; ++t)
                    for (int b = 0; b <= t; ++b)
                        for (int j : {0, 1}) {
                            if (!j && max(a,b) + max(r-a,t-b) > 5) continue;
                            require(x.term(t,j,a,b) + row[t-1].term(r,j,b,a) >= 0,
                                    "unordered pair");
                        }
            }
        }
    }

    bool excludes(int n, int m) const {
        int s = n-30, limit = 4*scale*(s*(2*s+1)/2);
        int L[6] = {};
        for (int r = 1; r <= 5; ++r) {
            const Row& x = row[r-1];
            L[r] = -4*r*x.A + r*x.B - 5*x.C - (m-1)*x.D - (2*n-r)*x.E;
        }
        // Mixtures with a single degree are included at the endpoints.
        for (int r = 1; r <= 4; ++r)
            for (int t = r+1; t <= 5; ++t)
                if (m*r <= 2*n && 2*n <= m*t &&
                    (m*t-2*n)*L[r] + (2*n-m*r)*L[t] <= (t-r)*limit)
                    return false;
        return true;
    }
};

constexpr Certificate certificates[] = {
    {8, {
        {29,12,  0, 18,-6, { 4, -4}},
        { 4,12, 18, 18,-6, { 6,  0, -6}},
        { 0,14, 56,  3,-5, {10,  2, -2,-10}},
        { 2,15, 91,-19,-3, {16,  8,  0, -8,-16}},
        { 0,15,114,-24,-3, {19, 11,  3, -3,-11,-19}}
    }},
    {4, {
        {9, 9, 0, 14,-4, { 2,-2}},
        {1, 7, 3, 23,-6, { 4, 0,-4}},
        {2, 8,30,  9,-5, { 6, 2,-2,-6}},
        {0,10,58, -6,-3, { 8, 4, 0,-4,-8}},
        {0,10,76,-11,-3, {10, 6, 2,-2,-6,-10}}
    }},
    {4, {
        {13,5, 7, -1,-1, { 2,-2}},
        { 4,7,18,  0,-2, { 4, 0,-4}},
        { 2,8,33,  0,-3, { 6, 2,-2,-6}},
        { 1,9,54, -6,-3, { 8, 4, 0,-4,-8}},
        { 1,9,71,-11,-3, {10, 6, 2,-2,-6,-10}}
    }}
};

using Mask = unsigned;
Mask bit(int i) { return 1u << i; }

struct Search {
    int n, m, q, d;  // lower bound on red size, order, marked arms, root degree
    Mask A = bit(d+1)-2, B = bit(m)-bit(d+1), marked = bit(q+1)-2;
    Mask N[17] = {}, compatible[17] = {};
    long long leaves = 0;

    int degree(int x) const { return popcount(N[x]); }
    void toggle(int x, Mask set) {
        N[x] ^= set;
        for (; set; set &= set-1) N[countr_zero(set)] ^= bit(x);
    }

    void color() {
        ++leaves;
        // Singletons still available for pairing, represented by their endpoints.
        Mask single[42];
        int count = 0, colors = 0;
        for (int x = 0; x < m; ++x) {
            require(degree(x) <= 5, "degree");
            for (Mask f = N[x] & (bit(x)-1); f; f &= f-1) {
                int y = countr_zero(f);
                Mask blocked = N[x] | N[y];  // includes x and y
                int i = 0;
                while (i < count && (blocked & single[i])) ++i;
                if (i < count) {
                    single[i] = single[--count];
                } else {
                    single[count++] = bit(x) | bit(y);
                    ++colors;
                }
            }
        }
        require(colors <= 29, "greedy pairing");
    }

    // Only edges within freeSet remain to be decided. Every previously
    // finished vertex of degree below five belongs to deficient.
    void inside(Mask freeSet, int need, Mask deficient) {
        Mask live = 0;
        for (Mask f = freeSet; f; f &= f-1)
            if (degree(countr_zero(f)) < 5) live |= f & -f;
        int cap = 0, x = -1, best = 100;
        for (Mask f = live; f; f &= f-1) {
            int v = countr_zero(f), room = 5-degree(v);
            int good = popcount(live & compatible[v]);
            cap += min(room, good);
            if (good-room < best) {
                best = good-room;
                x = v;
            }
        }
        if (cap < 2*need) return;
        if (!live) {
            color();
            return;
        }
        // Even when need <= 0, keep adding possible nonred connectors.
        Mask rest = live ^ bit(x);
        for (Mask z = rest; ; z = (z-1) & rest) {
            int finalDegree = degree(x) + popcount(z);
            if (finalDegree <= 5 &&
                (finalDegree == 5 || (N[x] & deficient) == deficient)) {
                toggle(x, z);
                inside(rest, need - popcount(z & compatible[x]),
                       deficient | (finalDegree < 5 ? bit(x) : 0));
                toggle(x, z);
            }
            if (!z) break;
        }
    }

    void cross(int i, int edges, Mask deficient) {
        if (i > d) {
            for (int v = d+1; v < m; ++v) {
                compatible[v] = 0;
                for (int w = d+1; w < m; ++w)
                    if (v != w && ((N[v] | N[w]) & marked) == marked)
                        compatible[v] |= bit(w);
            }
            inside(B, n-edges, deficient);
            return;
        }
        int low = 0;
        if (i <= q) low = (n+3)/5 + 2 - d + popcount(N[i] & A);
        if ((N[i] & deficient) != deficient) low = max(low, 5);
        // Among vertices with the same earlier neighbors choose a prefix.
        auto take = [&](auto&& self, Mask left, Mask chosen) -> void {
            int size = degree(i) + popcount(chosen);
            if (size > 5 || size + popcount(left) < low) return;
            if (!left) {
                toggle(i, chosen);
                cross(i+1, edges + popcount(chosen),
                      deficient | (size < 5 ? bit(i) : 0));
                toggle(i, chosen);
                return;
            }
            Mask group = 0;
            for (Mask f = left; f; f &= f-1)
                if (N[countr_zero(f)] == N[countr_zero(left)]) group |= f & -f;
            Mask rest = left ^ group;
            for (;;) {
                self(self, rest, chosen);
                if (!group || size == 5) break;
                ++size;
                chosen |= group & -group;
                group &= group-1;
            }
        };
        take(take, B, 0);
    }

    void run() {
        require(1 <= q && q <= d && d <= 5 && d < m && m <= 17, "parameters");
        toggle(0, A);
        vector<pair<int,int>> pairs;
        for (int i = 1; i <= d; ++i)
            for (int j = 1; j < i; ++j) pairs.emplace_back(i,j);
        for (Mask e = 0; e < bit(int(pairs.size())); ++e) {
            for (int i = 1; i <= d; ++i) N[i] = bit(0);
            for (int k = 0; k < int(pairs.size()); ++k)
                if (e & bit(k)) toggle(pairs[k].first, bit(pairs[k].second));
            bool keep = true;
            for (int i = 1; i <= q; ++i)
                if (5*(d+3-popcount(N[i] & A)) < n-1) keep = false;
            if (!keep) continue;
            // Keep the least bit pattern within the two arm classes.
            int p[] = {0,1,2,3,4,5};
            do {
                if (*max_element(p+1,p+q+1) > q) continue;
                Mask image = 0;
                for (int k = 0; k < int(pairs.size()); ++k) {
                    auto [i,j] = pairs[k];
                    if (N[p[i]] & bit(p[j])) image |= bit(k);
                }
                if (image < e) {
                    keep = false;
                    break;
                }
            } while (next_permutation(p+1,p+d+1));
            if (keep) cross(1, d + popcount(e), d < 5 ? bit(0) : 0);
        }
    }
};

int main() {
    for (const auto& c : certificates) c.check();
    // A row with smaller n and q covers the same m and d at larger n and q.
    Search jobs[] = {
        {30,12,5,5}, {30,13,5,5}, {30,14,5,5},
        {32,14,4,4}, {32,14,4,5}, {34,15,4,4}, {34,15,4,5},
        {36,15,3,4}, {36,15,3,5}, {36,16,3,4}, {36,16,3,5},
        {38,17,3,5}
    };
    int excluded = 0, small = 0;
    for (int n = 30; n <= 38; ++n) {
        if (n == 31) continue;
        int s = n-30, universal = 30-s-s/2;
        for (int m = (2*n+4)/5; m <= 2*n; ++m) {
            bool ruledOut = false;
            for (const auto& c : certificates) ruledOut |= c.excludes(n,m);
            if (ruledOut) {
                ++excluded;
                continue;
            }
            ++small;
            printf("remaining n=%d m=%d\n", n, m);
            int q = (2*universal+m-1)/m;
            for (int d = max(q, (n+3)/5-3); d <= 5; ++d) {
                bool covered = false;
                for (const auto& job : jobs)
                    covered |= job.n <= n && job.m == m && job.q <= q && job.d == d;
                require(covered, "uncovered star");
            }
        }
    }
    long long total = 0;
    for (auto& job : jobs) {
        job.run();
        printf("n>=%d m=%d q=%d d=%d leaves=%lld\n",
               job.n, job.m, job.q, job.d, job.leaves);
        total += job.leaves;
    }
    require(excluded == 429 && small == 16 && total == 3358049, "replay counts");
    printf("PASS: %d excluded, %d small, %lld leaves\n", excluded, small, total);
}
