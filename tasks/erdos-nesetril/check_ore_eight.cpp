// C++20. Clique tests at Ore-degree eight, including the 4-regular case. See ORE-EIGHT.md.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace {
using Mask = std::uint32_t;
constexpr Mask bit(int i) { return Mask{1} << i; }
constexpr int v = 6, w = 7, outside = 8; // 0..5 reserved for the neighbors.
unsigned long long bases = 0, patterns = 0, nodes = 0;

struct Edge {
    int a, b;
    Mask ends() const { return bit(a) | bit(b); }
};

struct Graph {
    Mask adj[26]{};
    int cap[26]{}; // Exact host degrees below outside, upper bounds elsewhere.

    void join(int x, int y) {
        adj[x] |= bit(y);
        adj[y] |= bit(x);
    }
    int degree(int x) const { return std::popcount(adj[x]); }
    bool full(int x) const { return degree(x) == cap[x]; }
    bool conflict(Edge e, Edge f) const {
        return (adj[e.a] | adj[e.b]) & f.ends();
    }
    int weight(Edge e) const {
        int d = cap[e.a];
        if (d < 3) return 0;
        Mask rest = (adj[e.a] | adj[e.b]) & ~e.ends();
        int upper = 0;
        while (rest) {
            int x = std::countr_zero(rest);
            rest &= rest - 1;
            upper += cap[x] - std::popcount(adj[x] & rest);
        }
        if (e.b >= outside) {
            int c = cap[e.b];
            upper += (c - degree(e.b)) * (8 - c);
        }
        upper = std::min(upper, d == 4 ? 24 : 22);
        return upper >= 20 ? upper - 14 : 0;
    }
};

struct Clique {
    Edge edges[25]{}; // The anchor, then all edges that conflict with it.

    int minimum = 6;

    bool exceeds(const Graph& g, Mask fixed, Mask open, int limit) const {
        ++nodes;
        int total = 0;
        for (Mask t = fixed | open; t; t &= t - 1) {
            int k = std::countr_zero(t);
            int value = g.weight(edges[k]);
            if (value < minimum) {
                if (fixed & bit(k)) return false;
                open &= ~bit(k);
                continue;
            }
            total += value;
        }
        if (total <= limit) return false;
        if (!open) return true;

        int k = std::countr_zero(open);
        open &= open - 1;
        if (exceeds(g, fixed, open, limit)) return true;

        // Include e. Each missing conflict forces a particular outside edge.
        Edge e = edges[k];
        Graph next = g;
        for (Mask t = fixed; t; t &= t - 1) {
            Edge f = edges[std::countr_zero(t)];
            if (next.conflict(e, f)) continue;
            if (e.b < outside || f.b < outside || next.full(e.b) || next.full(f.b))
                return false;
            next.join(e.b, f.b);
        }
        // Remove undecided edges that cannot possibly conflict with e.
        for (Mask t = open; t; t &= t - 1) {
            int j = std::countr_zero(t);
            Edge f = edges[j];
            if (!next.conflict(e, f) &&
                (e.b < outside || f.b < outside || next.full(e.b) || next.full(f.b)))
                open &= ~bit(j);
        }
        return exceeds(next, fixed | bit(k), open, limit);
    }

    bool test(const Graph& g, int limit) {
        edges[0] = {v, w};
        int m = 1;
        // Put the edges with an outside end first to force connectors early.
        for (Mask zone : {~(bit(outside) - 1), bit(outside) - 1}) {
            for (int i = 0; i < 6; ++i) {
                Mask t = g.adj[i] & zone & ~(bit(i + 1) - 1);
                for (; t; t &= t - 1) {
                    if (m >= 25) std::abort();
                    edges[m++] = {i, std::countr_zero(t)};
                }
            }
        }
        if (m != 15 + g.weight(edges[0])) std::abort();
        // In the regular check choose the anchor of least conflict degree.
        if (g.cap[v] == 4) minimum = g.weight(edges[0]);
        return exceeds(g, 1, bit(m) - 2, limit);
    }
    void check(const Graph& g) {
        ++patterns;
        if (test(g, 108)) {
            std::fprintf(stderr, "Possible violation in pattern %llu\n", patterns);
            std::exit(1);
        }
    }
};

// For each smallest member, take the masks of outside vertices in decreasing
// (non-strict) order. Put no restriction on the first mask of a new group.
void profiles(const Graph& g, int n, Mask ceiling) {
    Mask available = 0;
    for (int i = 0; i < 6; ++i)
        if (!g.full(i)) available |= bit(i);
    if (!available) {
        Clique{}.check(g);
        return;
    }
    int first = std::countr_zero(available);
    for (Mask s = available; s; s = (s - 1) & available) {
        if (!(s & bit(first)) || s > ceiling) continue;
        int cap = 7;
        for (Mask t = s; t; t &= t - 1)
            cap = std::min(cap, 8 - g.cap[std::countr_zero(t)]);
        if (std::popcount(s) > cap) continue;
        if (n >= 26) std::abort();
        Graph next = g;
        next.cap[n] = cap;
        for (Mask t = s; t; t &= t - 1)
            next.join(std::countr_zero(t), n);
        profiles(next, n + 1, next.full(first) ? 63 : s);
    }
}

// Only used for a 4--4 anchor with no common neighbor.
// Rows 0..2 and 3..5 may be permuted independently.
bool canonical(const Graph& g) {
    int p[6] = {0, 1, 2, 3, 4, 5};
    auto code = [&](int* q) {
        Mask result = 0;
        for (int i = 0; i < 6; ++i) for (int j = 0; j < i; ++j)
            result = 2 * result + bool(g.adj[q[i]] & bit(q[j]));
        return result;
    };
    Mask original = code(p);
    do {
        do {
            if (code(p) < original) return false;
        } while (std::next_permutation(p + 3, p + 6));
    } while (std::next_permutation(p, p + 3));
    return true;
}

void internal_edges(const Graph& g, int pos, int left) {
    if (g.cap[v] != 4 || canonical(g)) {
        ++bases;
        profiles(g, outside, 63);
    }
    if (!left) return;
    for (int i = 0; i < 6; ++i) for (int j = i + 1; j < 6; ++j) {
        if (6 * i + j < pos || g.cap[i] + g.cap[j] > 8 || g.full(i) || g.full(j))
            continue;
        Graph next = g;
        next.join(i, j);
        internal_edges(next, 6 * i + j + 1, left - 1);
    }
}

void deficits(Graph g, int i, int left) {
    if (i == 6) {
        internal_edges(g, 0, left);
        return;
    }
    for (int k = 0; k <= left; ++k) {
        g.cap[i] = (i < 4 ? 3 : 5) - k;
        deficits(g, i + 1, left - k);
    }
}

void controls(Graph g) {
    // All sixteen remaining incidences go to separate outside vertices.
    int n = outside;
    for (int i = 0; i < 6; ++i) {
        g.cap[i] = i < 4 ? 3 : 5;
        while (!g.full(i)) {
            g.cap[n] = 8 - g.cap[i];
            g.join(i, n++);
        }
    }
    // A forced connector 8--16 permits three weights of eight.
    Clique c;
    c.edges[0] = {v, w};
    c.edges[1] = {0, 8};
    c.edges[2] = {4, 16};
    if (!c.exceeds(g, 1, 6, 23) || c.exceeds(g, 1, 6, 24)) std::abort();
    // 0--8 and 4--w have no possible connector.
    c.edges[2] = {4, w};
    if (c.exceeds(g, 1, 6, 23)) std::abort();
    nodes = 0;
}
// Liu, Wang and Shao, Theorem 2 equality example. Use a central K_{3,3}
// edge as anchor. The two missing triangle edges are forced during search.
void regular_control(Graph g) {
    for (int i : {0, 1}) for (int j : {3, 4}) g.join(i, j);
    for (int i = 8; i < 14; ++i) g.cap[i] = 4;
    for (int i : {0, 1}) {
        g.join(i, 8 + i);
        g.join(5, 8 + i);
        g.join(3 + i, 10 + i);
        g.join(2, 10 + i);
    }
    g.join(2, 12);
    g.join(5, 13);
    if (!Clique{}.test(g, 107) || Clique{}.test(g, 108)) std::abort();
    nodes = 0;
}
} // namespace

int main(int argc, char** argv) {
    Graph g;
    g.join(v, w);
    if (argc == 1) {
        g.cap[v] = 5;
        g.cap[w] = 3;
        for (int i = 0; i < 6; ++i) g.join(i, i < 4 ? v : w);
        controls(g);
        deficits(g, 0, 2);
    } else if (argc == 2 && !std::strcmp(argv[1], "--regular")) {
        // Exactly one common neighbor. Index 5 is unused.
        g.cap[v] = g.cap[w] = 4;
        Graph one = g;
        for (int i = 0; i < 5; ++i) {
            one.cap[i] = 4;
            one.join(i, i < 3 ? v : w);
        }
        one.join(2, w);

        // No common neighbor.
        for (int i = 0; i < 6; ++i) {
            g.cap[i] = 4;
            g.join(i, i < 3 ? v : w);
        }
        regular_control(g);
        ++bases;
        profiles(one, outside, 63);
        internal_edges(g, 0, 4);
    } else {
        std::fprintf(stderr, "Usage: %s [--regular]\n", argv[0]);
        return 2;
    }
    std::printf("Bases %llu, patterns %llu, search nodes %llu. No violation.\n",
                bases, patterns, nodes);
    return 0;
}
