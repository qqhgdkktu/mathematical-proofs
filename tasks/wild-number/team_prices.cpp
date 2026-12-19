// C++20. Closed cuts for a circle of teams, including unrestricted exceptions.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace std;
using Count = int64_t;
using Edge = pair<int, int>;

void require(bool ok) {
    if (!ok) throw runtime_error("team check failed");
}

struct Test {
    int t, exceptions, circles, profiles;
    Count base, slope;
    bool all = false;
};

// A count vector has one base-four digit per team. An ordinary edge adds
// one at each endpoint, even if they are in the same team.
int unit(int i) { return 1 << (2*i); }

struct Run {
    Test test;
    int t, full, circles = 0, profiles = 0;
    Count power[12] = {};
    vector<Count> price;
    array<Count, 12> worst = {};
    vector<Edge> edges;
    int degree[11] = {};

    explicit Run(Test spec) : test(spec), t(test.t), full((1<<t)-1),
                              price(1 << (2*t)) {
        power[0] = 1;
        for (int j = 1; j <= t; ++j) power[j] = 3*power[j-1];
    }

    // In coordinates of the circle, join by the reflected pairs and by
    // the same pairs shifted forward one position. Walk from the endpoint
    // (the fixed point of the first matching), alternating the two sets.
    bool connected(const vector<int>& order, const vector<int>& pos, int h) const {
        int start = pos[h], x = start;
        int seen = 1 << x;
        for (int j = 1; j < t; ++j) {
            int shift = j % 2;
            int y = order[(x+t-shift)%t];
            x = (pos[(2*h+t-y)%t]+shift)%t;
            if (seen & (1<<x)) return false;
            seen |= 1<<x;
        }
        return seen == full;
    }

    void circles_and_prices() {
        vector<int> p(t), pos(t);
        iota(p.begin(), p.end(), 0);
        do {
            for (int i = 0; i < t; ++i) pos[p[i]] = i;
            bool ok = true;
            if (!test.all) {
                for (int h = 0; h < t && ok; ++h) ok = connected(p, pos, h);
            }
            if (!ok) continue;
            ++circles;
            vector<int> next(t);
            for (int i = 0; i < t; ++i) next[p[i]] = p[(i+1)%t];
            successors.push_back(next);
            for (int s = 1; s <= full; ++s) {
                if (popcount(unsigned(s)) % 2) continue;
                int v = 0, free = 0;
                for (int i = 0; i < t; ++i) {
                    int d = 2*((s>>i)&1) + ((s>>((i+1)%t))&1);
                    v += d*unit(p[i]);
                    free += (d == 0 || d == 3);
                }
                price[v] += power[free];
            }
        } while (next_permutation(p.begin()+1, p.end()));
        require(circles == test.circles);
    }

    // Split a multiset of edges for speed. For each half enumerate all
    // subsets by size mod 3. Equal edges represent distinct actual pairs.
    struct Term { int code, ways; };
    Term sums[2][3][512];
    int sizes[2][3] = {};
    void half(int side, int i, int stop, int v, int r, int mult) {
        if (i == stop) {
            require(sizes[side][r] < 512);
            sums[side][r][sizes[side][r]++] = {v,mult};
            return;
        }
        int j = i+1;
        while (j < stop && edges[i] == edges[j]) ++j;
        int q = j-i;
        require(q <= 3);
        auto [x,y] = edges[i];
        for (int a = 0; a <= q; ++a) {
            int choose = (a == 0 || a == q) ? 1 : q;
            half(side, j, stop, v + a*(unit(x)+unit(y)), (r+a)%3, mult*choose);
        }
    }

    Count score() {
        int length = int(edges.size()), cut = length/2;
        require(length == (3*t-1)/2 && length <= 16);
        for (auto& row : sizes) fill(begin(row), end(row), 0);
        half(0, 0, cut, 0, 0, 1);
        half(1, cut, length, 0, 0, 1);
        Count answer = 0;
        for (int r = 0; r < 3; ++r) {
            int u = (3-r)%3;
            for (int i = 0; i < sizes[0][r]; ++i) {
                auto [v,a] = sums[0][r][i];
                Count b = 0;
                for (int j = 0; j < sizes[1][u]; ++j) {
                    auto [w,c] = sums[1][u][j];
                    b += price[v+w]*c;
                }
                answer += a*b;
            }
        }
        return answer;
    }

    // Enumerate all permitted projected matchings by their sorted edge lists.
    void visit(int mask, int i, int low, int loops) {
        while (i < t && !degree[i]) { ++i; low = i; }
        if (i == t) {
            ++profiles;
            Count q = score();
            worst[loops] = max(worst[loops],q);
            require(q <= test.base + (loops-1)*test.slope);
            return;
        }
        for (int j = low; j < t; ++j) {
            if (degree[j] < 1+(i==j)) continue;
            int home = ((i+j)*((t+1)/2))%t;
            if (!(mask & (1<<home))) continue;
            --degree[i]; --degree[j];
            edges.emplace_back(i,j);
            visit(mask, i, j, loops+(i==j));
            edges.pop_back();
            ++degree[i]; ++degree[j];
        }
    }

    // The missing team is zero. Keep one mask per multiplication orbit.
    bool least(int mask) const {
        for (int a = 1; a < t; ++a) if (gcd(a,t) == 1) {
            int v = 0;
            for (int i = 0; i < t; ++i) if ((mask>>i)&1) v |= 1<<((a*i)%t);
            if (v < mask) return false;
        }
        return true;
    }


    // The missed team is 0. Index the other pairs by their position in pairs.
    // A cut is possible only for two even unions of pairs one step apart.
    vector<Edge> pairs;
    vector<vector<int>> successors;
    Count active_failures() const {
        int k = t/2, limit = 1<<k;
        array<int,32> teams = {};
        for (int m = 1; m < limit; ++m) {
            int j = countr_zero(unsigned(m));
            auto [x,y] = pairs[j];
            teams[m] = teams[m & (m-1)] | (1<<x) | (1<<y);
        }
        array<int,2048> index;
        index.fill(-1);
        for (int m = 0; m < limit; ++m) index[teams[m]] = m;
        Count q = 0;
        for (const auto& p : successors) {
            array<bool,32> spoiled = {};
            for (int m = 1; m < limit; ++m) {
                int image = 0;
                for (int x = teams[m]; x; x &= x-1)
                    image |= 1<<p[countr_zero(unsigned(x))];
                int b = index[image];
                if (b < 0) continue;
                int diff = b^m;
                for (int a = diff; a < limit; a = (a+1)|diff) spoiled[a] = true;
            }
            for (int a = 0; a < limit; ++a) if (spoiled[a])
                q += power[t-k] * (1<<(k-popcount(unsigned(a))));
        }
        return q;
    }

    Count respecting(int rest) {
        if (!rest) return active_failures();
        int i = countr_zero(unsigned(rest));
        rest ^= 1<<i;
        Count q = 0;
        for (int j = i+1; j < t; ++j) if ((rest>>j)&1) {
            pairs.emplace_back(i,j);
            q = max(q, respecting(rest^(1<<j)));
            pairs.pop_back();
        }
        return q;
    }

    void run() {
        circles_and_prices();
        for (int mask = 1; mask <= full; mask += 2) {
            if (popcount(unsigned(mask)) != (test.all ? t : test.exceptions)) continue;
            if (!least(mask)) continue;
            fill(degree, degree+t, 3);
            degree[0] = 2;
            visit(mask, 0, 0, 0);
        }
        require(profiles == test.profiles);
        Count other = respecting(full^1);
        Count layouts = circles*power[t];
        Count loss = test.exceptions*test.base;
        if (test.all) loss += (3*t-test.exceptions)*other;
        require(loss < layouts);
        if (t >= 9) require(8*other < layouts);
        cout << "teams " << t << ", circles " << circles << ", profiles " << profiles
             << ", layouts " << layouts << ", guaranteed " << layouts-loss
             << ", arbitrary team involution " << other << "\nmaxima";
        for (int j = 0; j <= t; ++j) cout << ' ' << worst[j];
        cout << endl;
    }
};

int main() {
    Run({5, 3, 24, 269, 1032, 276, true}).run();
    Run({5, 4, 4, 68, 194, 55}).run();
    Run({7, 5, 48, 5969, 19905, 3705}).run();
    Run({9, 4, 198, 12956, 925830, 150174}).run();
    Run({11, 5, 1440, 2482033, 39000000, 4500000}).run();
}
