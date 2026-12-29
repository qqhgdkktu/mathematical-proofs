// Exhaust the positive-score rows in the fifteen-class lemma. C++17.
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Row = std::array<int, 15>;
using Graph = std::array<int, 8>;
const Row full = {0, 1,1, 2,2, 3,3, 4,4, 5,5, 6,6, 7,7};

bool perfect(const Graph& adj, int left) {
    if (!left) return true;
    int u = 0;
    while (!(left & (1 << u))) ++u;
    left ^= 1 << u;
    for (int v = u + 1; v < 8; ++v)
        if ((left & adj[u] & (1 << v)) && perfect(adj, left ^ (1 << v)))
            return true;
    return false;
}

bool rainbow(const Row& a, const Row& b) {
    Graph adj{};
    for (int j = 0; j < 15; ++j) {
        int u = a[j], v = b[j];
        if (u == v) continue;
        adj[u] |= 1 << v;
        adj[v] |= 1 << u;
    }
    return perfect(adj, 255);
}

int splits(const Row& a) {
    int count = 0;
    for (int j = 1; j < 15; j += 2) count += a[j] != a[j+1];
    return count;
}

// The anchor is at position 1. Its diagonal and its entry at 2 stay ordered.
bool canonical(const Row& a) {
    std::array<int, 8> p = {0,1,2,3,4,5,6,7};
    do {
        Row b = a;
        for (int j = 1; j <= 7; ++j) {
            b[2*p[j]-1] = p[a[2*j-1]];
            b[2*p[j]] = p[a[2*j]];
            if (j != 1 && b[2*p[j]-1] > b[2*p[j]])
                std::swap(b[2*p[j]-1], b[2*p[j]]);
        }
        if (b < a) return false;
    } while (std::next_permutation(p.begin()+2, p.end()));
    return true;
}

std::vector<Row> anchors, rows[8];

// Generate in nondecreasing order within pairs, then restore both orders.
void orient(Row& a, int j) {
    if (j == 15) {
        rows[a[0]].push_back(a);
        return;
    }
    orient(a, j+2);
    if (a[j] != a[j+1]) {
        std::swap(a[j], a[j+1]);
        orient(a, j+2);
        std::swap(a[j], a[j+1]);
    }
}

void generate(Row& a, int j, std::array<int, 8>& left) {
    if (j == 15) {
        if (rainbow(full, a)) return;
        orient(a, 1);
        if (a[0] == 1) {
            if (canonical(a)) anchors.push_back(a);
            if (a[1] != a[2]) {
                std::swap(a[1], a[2]);
                if (canonical(a)) anchors.push_back(a);
                std::swap(a[1], a[2]);
            }
        }
        return;
    }
    for (int c = j % 2 ? 0 : a[j-1]; c < 8; ++c) {
        if (!left[c] || c == full[j]) continue;
        --left[c];
        a[j] = c;
        generate(a, j+1, left);
        ++left[c];
    }
}

struct Choice {
    int pos, score;
    const Row* row;
};
using Choices = std::vector<Choice>;
using Counts = std::array<std::array<int, 8>, 15>;

Choices candidates(const Row& a) {
    Choices out;
    int limit = splits(a);
    for (int i = 3; i <= 14; ++i) {
        for (const Row& b : rows[full[i]]) {
            if (b[1] != a[i] || splits(b) > limit) continue;
            int score = 1 + (b[1] != b[2]);
            for (int j = 1; j <= 14; ++j) score -= b[j] == a[j];
            if (score > 0 && !rainbow(a, b)) out.push_back({i, score, &b});
        }
    }
    return out;
}

// Enumerate subsets in increasing list order. All rows still on the list
// agree by symmetry with every chosen row and pass every chosen pole test.
int maximum(const Choices& list, Counts& used) {
    int best = 0;
    for (size_t i = 0; i < list.size(); ++i) {
        const Choice& x = list[i];
        const Row& a = *x.row;
        bool fits = true;
        for (int j = 1; j <= 14; ++j)
            if (used[j][a[j]] == 2) fits = false;
        if (!fits) continue;
        for (int j = 1; j <= 14; ++j) ++used[j][a[j]];
        Choices tail;
        for (size_t k = i+1; k < list.size(); ++k) {
            const Choice& y = list[k];
            const Row& b = *y.row;
            if (x.pos != y.pos && a[y.pos] == b[x.pos] && !rainbow(a, b))
                tail.push_back(y);
        }
        best = std::max(best, x.score + maximum(tail, used));
        for (int j = 1; j <= 14; ++j) --used[j][a[j]];
    }
    return best;
}

int main(int argc, char** argv) {
    bool detail = argc == 2 && std::string(argv[1]) == "--detail";
    if (argc != 1 && !detail) throw std::runtime_error("expected --detail or no arguments");
    for (int g = 1; g <= 7; ++g) {
        Row a{g};
        std::array<int, 8> left{2,2,2,2,2,2,2,2};
        left[g] = 0;
        generate(a, 1, left);
        if (rows[g].size() != 175936) throw std::runtime_error("row count");
    }
    if (anchors.size() != 52) throw std::runtime_error("anchor count");
    if (!detail) std::cout << "rows per group " << rows[1].size() << "\n";
    std::array<int, 8> cases{}, total{}, peak{};
    for (const Row& a : anchors) {
        Counts used{};
        for (int j = 1; j <= 14; ++j) ++used[j][a[j]];
        Choices options = candidates(a);
        int score = maximum(options, used);
        if (detail) {
            for (int c : a) std::cout << c;
            std::cout << " " << options.size() << " " << score << "\n";
        }
        int s = splits(a);
        ++cases[s];
        total[s] += int(options.size());
        peak[s] = std::max(peak[s], score);
        if (score >= 10) throw std::runtime_error("unexcluded anchor");
    }
    if (detail) return 0;
    std::cout << "splits anchors candidates max_score\n";
    for (int s = 0; s <= 7; ++s)
        std::cout << s << " " << cases[s] << " " << total[s] << " " << peak[s] << "\n";
}
