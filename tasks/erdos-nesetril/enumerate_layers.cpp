// Local models for degree-five critical restrictions. See LAYERS.md.
// Adapted from OpenAI Codex and Cinna Davis, enumerate_31.cpp
// 1337isnot1337/solved-conjectures, d7bcafb87de452f2bf7f5cebb5b6fc1af82d0a3f.
// This version uses a cardinality threshold and a hard loss cap.
/*
MIT License

Copyright (c) 2026 Repository contributors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/
#include <tuple>
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {
using Mask = std::uint64_t;
constexpr Mask bit(int i) { return Mask{1} << i; }
constexpr int center = 5;
constexpr int outside = 6;
constexpr int max_vertices = outside + 5 * 4 + 16;
constexpr Mask bitmask = bit(outside) - 1;
constexpr int max_edges = 5 * 4;
int cut, minimum_size;

struct Edge {
    int a, b;
    Mask ends() const { return bit(a) | bit(b); }
};

struct Graph {
    Mask adj[max_vertices]{};
    void join(int a, int b) {
        adj[a] |= bit(b);
        adj[b] |= bit(a);
    }
    int degree(int x) const { return std::popcount(adj[x]); }
    bool conflict(Edge e, Edge f) const {
        // Also true for a shared endpoint since all listed edges are present.
        return (adj[e.a] | adj[e.b]) & f.ends();
    }
    int loss(Edge e) const {
        int sum = 5 * std::popcount(adj[e.a] & adj[e.b]);
        Mask rest = (adj[e.a] | adj[e.b]) & ~e.ends();
        while (rest) {
            int x = std::countr_zero(rest);
            rest &= rest - 1;
            sum += std::popcount(adj[x] & rest);
        }
        return sum;
    }
};

int graphs, patterns, representatives;

struct Extension {
    int arm, bound;
    std::vector<Edge> red, local, pairs;
    int r[max_vertices]{};

    void add(Edge e) {
        ++r[e.a];
        ++r[e.b];
        red.push_back(e);
    }
    void pop() {
        Edge e = red.back();
        --r[e.a];
        --r[e.b];
        red.pop_back();
    }

    // The local view and all incidences of the arm are already fixed.
    int score(const Graph& g) const {
        int total = 1;
        for (Edge e : local) {
            bool overlap = !(e.ends() & bit(arm)) && (g.adj[arm] & e.ends());
            total += 2 - overlap;
        }
        return total;
    }
    bool viable(const Graph& g) const {
        for (Edge e : red)
            if (r[e.a] + r[e.b] > bound || g.loss(e) > cut) return false;
        return score(g) >= minimum_size;
    }
    void output(const Graph& g, int n) const {
        std::printf("%d %d %zu", cut, n, red.size());
        for (int i = 0; i < n; ++i)
            std::printf(" %llu", static_cast<unsigned long long>(g.adj[i]));
        for (Edge e : red) std::printf(" %d %d", e.a, e.b);
        std::puts("");
    }

    // All earlier edges are mutually conflicting. Supply one connector
    // for the first missing conflict with the new edge and continue.
    void connect(const Graph& g, int pos, int n, int start) {
        if (!viable(g)) return;
        Edge e = red.back();
        for (int k = start; k + 1 < static_cast<int>(red.size()); ++k) {
            Edge f = red[k];
            if (g.conflict(e, f)) continue;
            for (int a : {e.a, e.b}) for (int b : {f.a, f.b}) {
                if (b < outside || g.degree(a) == 5 || g.degree(b) == 5) continue;
                Graph h = g;
                h.join(a, b);
                connect(h, pos, n, k + 1);
            }
            return;
        }
        extend(g, pos, n);
    }

    void extend(const Graph& g, int pos, int n) {
        int total = static_cast<int>(red.size());
        if (total >= minimum_size) output(g, n);

        int capacity = 0;
        for (Mask s = g.adj[arm] & ~bitmask; s; s &= s - 1)
            capacity += 5 - r[std::countr_zero(s)];
        if (total + capacity < minimum_size) return;

        for (int j = pos; j < static_cast<int>(pairs.size()); ++j) {
            Edge e = pairs[j];
            if (e.b > n || r[e.a] == 5 || r[e.b] == 5 ||
                r[e.a] + r[e.b] + 2 > bound) continue;
            Graph h = g;
            if (!(g.adj[e.a] & bit(e.b))) {
                if (g.degree(e.a) == 5 || g.degree(e.b) == 5) continue;
                h.join(e.a, e.b);
            }
            add(e);
            connect(h, j + 1, n + (e.b == n), 0);
            pop();
        }
    }

    void run(const Graph& g, int n, int i, Mask t, int m,
             const Edge* edges, Mask chosen) {
        arm = i;
        bound = m;
        for (int j = 0; j < 5; ++j)
            if (t & bit(j)) add({center, j});
        for (Mask s = chosen; s; s &= s - 1) {
            Edge e = edges[std::countr_zero(s)];
            local.push_back(e);
            add(e);
        }
        if (!viable(g)) return;

        // Each future red edge must meet an outside neighbor of every
        // marked spoke endpoint. Bound the total at each such neighbor
        // using the degree cap and the endpoint degree sum of each red edge.
        int spare[max_vertices]{}, reward[max_vertices]{};
        for (int x = outside; x < n; ++x) spare[x] = 5 - r[x];
        for (Edge e : red) {
            if (e.b >= outside)
                spare[e.b] = std::min(spare[e.b], bound - r[e.a] - r[e.b]);
        }
        for (int x = outside; x < n; ++x) {
            if (!spare[x]) continue;
            if ((g.adj[x] & t) == t) {
                reward[x] = spare[x];
                continue;
            }
            // Here no vertex with empty signature can serve as partner.
            for (int y = outside; y < n; ++y) {
                if (y == x || !spare[y] || ((g.adj[x] | g.adj[y]) & t) != t ||
                    r[x] + r[y] + 2 > bound) continue;
                Graph h = g;
                if (!(g.adj[x] & bit(y))) {
                    if (g.degree(x) == 5 || g.degree(y) == 5) continue;
                    h.join(x, y);
                }
                if (h.loss({x, y}) <= cut) ++reward[x];
            }
            reward[x] = std::min(reward[x], spare[x]);
        }
        for (int j = 0; j < 5; ++j) if (t & bit(j)) {
            int cap = 0;
            for (int x = outside; x < n; ++x)
                if (g.adj[j] & bit(x)) cap += reward[x];
            if (static_cast<int>(red.size()) + cap < minimum_size) return;
        }
        for (int x = outside; x < n; ++x)
            for (int y = x + 1; y < n + 16; ++y)
                if (((g.adj[x] | g.adj[y]) & t) == t) pairs.push_back({x,y});
        extend(g, 0, n);
    }
};

struct Selection {
    int n = 0;
    Edge edges[max_edges];
    int count = 0;

    // Below next, set bits are selected. Starting at next they are undecided.
    // The graph contains the connectors forced by the selected pairs.
    void search(const Graph& g, int next, Mask live) const {
        int correction[5]{};
        Mask arms = 0;
        for (int i = 0; i < 5; ++i) {
            correction[i] = g.loss({center, i}) <= cut;
            if (correction[i]) arms |= bit(i);
        }
        if (!arms) return;

        int total = 0;
        for (int j = 0; j < count; ++j) {
            if (!(live & bit(j))) continue;
            Edge e = edges[j];
            if (j >= next) {
                // Even taking this edge alone, the distinct missing
                // connectors to selected edges must fit at its outer end.
                Mask needs = 0;
                bool impossible = false;
                for (int k = 0; k < next; ++k) if (live & bit(k)) {
                    Edge f = edges[k];
                    if (g.conflict(e, f)) continue;
                    if (e.b < outside || f.b < outside || g.degree(f.b) == 5) {
                        impossible = true;
                        break;
                    }
                    needs |= bit(f.b);
                }
                if (impossible || g.degree(e.b) + std::popcount(needs) > 5) {
                    live &= ~bit(j);
                    continue;
                }
            }
            if (g.loss(e) > cut) {
                if (j < next) return;
                live &= ~bit(j);
                continue;
            }
            ++total;
            for (int i = 0; i < 5; ++i) {
                if (!(e.ends() & bit(i)) && (g.adj[i] & e.ends()))
                    --correction[i];
            }
        }

        // Each live edge has coefficient one or two in each arm's score.
        for (int i = 0; i < 5; ++i)
            if (2 * total + correction[i] < minimum_size) arms &= ~bit(i);
        if (!arms) return;
        while (next < count && !(live & bit(next))) ++next;
        if (next == count) {
            int b[max_vertices]{};
            for (int j = 0; j < count; ++j) {
                if (!(live & bit(j))) continue;
                ++b[edges[j].a];
                ++b[edges[j].b];
            }
            int largest = 0;
            for (int j = 0; j < count; ++j) {
                if (!(live & bit(j))) continue;
                largest = std::max(largest, b[edges[j].a] + b[edges[j].b]);
            }
            for (int i = 0; i < 5; ++i) {
                if (!(arms & bit(i))) continue;
                Mask allowed = 0;
                for (int z = 0; z < 5; ++z)
                    if (b[z] <= b[i] && g.loss({center, z}) <= cut) allowed |= bit(z);
                if (std::popcount(allowed) + b[i] + 1 < largest) continue;
                for (Mask t = allowed; t; t = (t - 1) & allowed) {
                    if (!(t & bit(i))) continue;
                    int m = std::popcount(t) + b[i] + 1;
                    if (m >= largest) Extension{}.run(g, n, i, t, m, edges, live);
                }
            }
            return;
        }

        search(g, next + 1, live & ~bit(next));
        Graph extended = g;
        Edge e = edges[next];
        // Among identical signatures, order columns by decreasing binary
        // vector of selected incidences, row zero most significant.
        if (e.b > outside && (g.adj[e.b] & 31) == (g.adj[e.b - 1] & 31)) {
            Mask previous = 0, current = 0;
            for (int j = 0; j < next; ++j) if (live & bit(j)) {
                Edge f = edges[j];
                if (f.b == e.b - 1 && f.a <= e.a) previous |= bit(f.a);
                if (f.b == e.b) current |= bit(f.a);
            }
            if (previous == current) return;
        }
        for (int j = 0; j < next; ++j) {
            if (!(live & bit(j))) continue;
            Edge f = edges[j];
            if (extended.conflict(e, f)) continue;
            if (e.b < outside || f.b < outside ||
                extended.degree(e.b) == 5 || extended.degree(f.b) == 5) return;
            extended.join(e.b, f.b);
        }
        search(extended, next + 1, live);
    }
};

struct Neighborhood {
    Graph base;
    std::vector<std::array<int, 32>> symmetries;
    int copies[32]{}, remaining[5]{};

    void inspect() const {
        ++patterns;
        for (const auto& permutation : symmetries) {
            for (int s = 31; s > 0; --s) {
                if (copies[s] < copies[permutation[s]]) return;
                if (copies[s] > copies[permutation[s]]) break;
            }
        }
        ++representatives;
        Graph g = base;
        int n = outside;
        for (int s = 31; s > 0; --s) {
            for (int k = 0; k < copies[s]; ++k) {
                for (int i = 0; i < 5; ++i)
                    if (s & bit(i)) g.join(i, n);
                ++n;
            }
        }
        Selection choices;
        choices.n = n;
        for (int i = 0; i < 5; ++i)
            for (int j = i + 1; j < n; ++j)
                if (j != center && (g.adj[i] & bit(j)) && g.loss({i,j}) <= cut)
                    choices.edges[choices.count++] = {i,j};
        // Try edges with the least constrained outer endpoints first.
        std::sort(choices.edges, choices.edges + choices.count, [&](Edge e, Edge f) {
            return std::tuple(g.degree(e.b), e.b, e.a) <
                   std::tuple(g.degree(f.b), f.b, f.a);
        });
        choices.search(g, 0, bit(choices.count) - 1);
    }

    void signatures(int s) {
        while (s && std::popcount(static_cast<Mask>(s)) == 1) --s;
        if (!s) {
            for (int i = 0; i < 5; ++i) copies[bit(i)] = remaining[i];
            inspect();
            return;
        }
        int limit = 4;
        for (int i = 0; i < 5; ++i)
            if (s & bit(i)) limit = std::min(limit, remaining[i]);
        for (int k = 0; k <= limit; ++k) {
            copies[s] = k;
            for (int i = 0; i < 5; ++i)
                if (s & bit(i)) remaining[i] -= k;
            signatures(s - 1);
            for (int i = 0; i < 5; ++i)
                if (s & bit(i)) remaining[i] += k;
        }
    }

    void enumerate(Mask code) {
        int pos = 0;
        for (int i = 0; i < 5; ++i) {
            base.join(i, center);
            for (int j = 0; j < i; ++j)
                if (code & bit(pos++)) base.join(i, j);
        }
        std::array<int, 5> p{0,1,2,3,4};
        do {
            Mask image = 0;
            pos = 0;
            for (int i = 0; i < 5; ++i)
                for (int j = 0; j < i; ++j, ++pos)
                    if (base.adj[p[i]] & bit(p[j])) image |= bit(pos);
            if (image < code) return;
            if (image == code) {
                std::array<int, 32> action{};
                for (int s = 1; s < 32; ++s)
                    for (int i = 0; i < 5; ++i)
                        if (s & bit(i)) action[s] |= bit(p[i]);
                symmetries.push_back(action);
            }
        } while (std::next_permutation(p.begin(), p.end()));
        ++graphs;
        for (int i = 0; i < 5; ++i) remaining[i] = 5 - base.degree(i);
        signatures(31);
    }
};
} // namespace

int main() {
    // At losses 0..9 the minimum comes from the join bound for k=27.
    // The two remaining scans are for the order and separator arguments.
    constexpr int thresholds[] = {11,12,14,15,17,18,20,21,23,24,26,27};
    for (cut = 0; cut <= 11; ++cut) {
        minimum_size = thresholds[cut];
        graphs = patterns = representatives = 0;
        for (Mask code = 0; code < bit(10); ++code) Neighborhood{}.enumerate(code);
        if (graphs != 34 || patterns != 828395 || representatives != 66074)
            return 1;
    }
    return std::fflush(stdout) || std::ferror(stdout);
}
