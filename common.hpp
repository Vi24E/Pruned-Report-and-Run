#pragma once

#include "random_graph.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace prr_bench {

struct Counts {
    std::uint64_t comparisons = 0;
    std::uint64_t additions = 0;
};

// Each process measures one solver at a time. Integer tie-breaks are free.
inline Counts counts;

// Instrumented real distance: counts each elementary comparison between finite
// distances (<, <=, ==) and each real addition (+). Comparisons involving
// infinity are excluded.
struct Real {
    double value;
    constexpr Real(double x = 0) : value(x) {}

    static void count_comparison(Real a, Real b) {
        counts.comparisons += std::isfinite(a.value) && std::isfinite(b.value);
    }
    friend bool operator<(Real a, Real b) {
        count_comparison(a, b);
        return a.value < b.value;
    }
    friend bool operator<=(Real a, Real b) {
        count_comparison(a, b);
        return a.value <= b.value;
    }
    friend bool operator==(Real a, Real b) {
        count_comparison(a, b);
        return a.value == b.value;
    }
    friend Real operator+(Real a, Real b) {
        ++counts.additions;
        return a.value + b.value;
    }
};

inline constexpr Real infinity = std::numeric_limits<double>::infinity();
using Distances = std::vector<Real>;

// Canonical shortest-path output used to cross-check the PR&R family.
struct PathResult {
    Distances distance;
    std::vector<int> hops;
    std::vector<int> pred;
};

// Compressed sparse row graph with both outgoing edges and incoming source IDs.
struct Graph {
    int n;
    std::vector<int> offset;
    std::vector<Edge> edges;
    std::vector<int> source_of;
    std::vector<int> rev_offset;
    std::vector<int> rev_source;

    explicit Graph(const std::vector<std::vector<Edge>>& outgoing)
        : n(static_cast<int>(outgoing.size())), offset(n + 1), rev_offset(n + 1) {
        for (int u = 0; u < n; ++u) {
            edges.insert(edges.end(), outgoing[u].begin(), outgoing[u].end());
            source_of.insert(source_of.end(), outgoing[u].size(), u);
            offset[u + 1] = static_cast<int>(edges.size());
            for (const Edge& edge : outgoing[u]) {
                ++rev_offset[edge.to + 1];
            }
        }
        for (int v = 0; v < n; ++v) {
            rev_offset[v + 1] += rev_offset[v];
        }
        rev_source.resize(edges.size());
        std::vector<int> write_pos = rev_offset;
        for (int e = 0; e < static_cast<int>(edges.size()); ++e) {
            rev_source[write_pos[edges[e].to]++] = source_of[e];
        }
    }

    int m() const { return static_cast<int>(edges.size()); }
    std::size_t row(int source) const { return std::size_t(source) * n; }
    std::size_t pairs() const { return std::size_t(n) * n; }
};

// Candidate key (D[s, v], v) = ((distance, hops), vertex) for R&R, PR&R, Blocking.
struct Key {
    Real distance = infinity;
    int hops = 0;
    int vertex = -1;

    bool exists() const { return vertex >= 0; }
};

// Candidate key (D[s, v], v, P[s, v]) for Limited and Block+Lim.
struct LimitedKey {
    Real distance = infinity;
    int hops = 0;
    int vertex = -1;
    int pred = -1;

    bool exists() const { return vertex >= 0; }
};

// Keep the benchmark_v2 short-circuit order: < and == are separate finite
// real comparisons whenever both operands are finite.
inline bool better_distance(Real dist_a, int hops_a, Real dist_b, int hops_b) {
    if (dist_a < dist_b) {
        return true;
    }
    if (!(dist_a == dist_b) || !std::isfinite(dist_a.value)) {
        return false;
    }
    return hops_a < hops_b;
}

inline bool better_label(Real dist_a, int hops_a, int pred_a,
                         Real dist_b, int hops_b, int pred_b) {
    if (dist_a < dist_b) {
        return true;
    }
    if (!(dist_a == dist_b) || !std::isfinite(dist_a.value)) {
        return false;
    }
    return hops_a != hops_b ? hops_a < hops_b : pred_a < pred_b;
}

inline bool precedes(Key a, Key b) {
    if (a.distance < b.distance) {
        return true;
    }
    if (!(a.distance == b.distance) || !std::isfinite(a.distance.value)) {
        return false;
    }
    return a.hops != b.hops ? a.hops < b.hops : a.vertex < b.vertex;
}

inline bool precedes(LimitedKey a, LimitedKey b) {
    if (a.distance < b.distance) {
        return true;
    }
    if (!(a.distance == b.distance) || !std::isfinite(a.distance.value)) {
        return false;
    }
    if (a.hops != b.hops) {
        return a.hops < b.hops;
    }
    if (a.vertex != b.vertex) {
        return a.vertex < b.vertex;
    }
    return a.pred < b.pred;
}

// Compact bitset representing settled[s, v] for all pairs (s, v).
class SettledPairs {
    const std::size_t words_per_row_;
    std::vector<std::uint64_t> bits_;

public:
    explicit SettledPairs(int n)
        : words_per_row_((std::size_t(n) + 63) / 64), bits_(std::size_t(n) * words_per_row_) {}

    bool contains(int source, int vertex) const {
        return (bits_[source * words_per_row_ + vertex / 64] >> (vertex % 64)) & 1;
    }
    void insert(int source, int vertex) {
        bits_[source * words_per_row_ + vertex / 64] |= std::uint64_t(1) << (vertex % 64);
    }
};

// Per-source deletable stacks stored in flat O(n^2) arrays.
// Each vertex appears at most once in H[s], supporting O(1) push, pop,
// membership check, and deletion by vertex ID.
template<class KeyT>
class DeletableStacks {
    static constexpr int kAbsent = -2;

    int n_;
    std::vector<int> below_;
    std::vector<int> above_;
    std::vector<KeyT> stored_;
    std::vector<KeyT> top_;

    std::size_t row(int source) const { return std::size_t(source) * n_; }

public:
    explicit DeletableStacks(int n)
        : n_(n),
          below_(std::size_t(n) * n, -1),
          above_(std::size_t(n) * n, kAbsent),
          stored_(std::size_t(n) * n),
          top_(n) {}

    bool empty(int source) const { return !top_[source].exists(); }
    KeyT top(int source) const { return top_[source]; }
    bool contains(int source, int vertex) const {
        return above_[row(source) + vertex] != kAbsent;
    }

    void remove(int source, int vertex) {
        const std::size_t base = row(source);
        const std::size_t idx = base + vertex;
        if (above_[idx] == kAbsent) {
            return;
        }
        const int d = below_[idx];
        const int u = above_[idx];
        if (d != -1) {
            above_[base + d] = u;
        }
        if (u != -1) {
            below_[base + u] = d;
        }
        if (top_[source].vertex == vertex) {
            top_[source] = (d == -1) ? KeyT{} : stored_[base + d];
        }
        above_[idx] = kAbsent;
    }

    void push(int source, KeyT entry) {
        const int vertex = entry.vertex;
        if (contains(source, vertex)) {
            remove(source, vertex);
        }
        const std::size_t base = row(source);
        const std::size_t idx = base + vertex;
        const int prev_top = top_[source].vertex;
        below_[idx] = prev_top;
        above_[idx] = -1;
        if (prev_top != -1) {
            above_[base + prev_top] = vertex;
        }
        stored_[idx] = entry;
        top_[source] = entry;
    }

    void pop(int source) {
        remove(source, top_[source].vertex);
    }
};

// Pruned notification lists C[x, u]: sources s != x for which x is settled
// from s and the first hop of pi(s, x) is u. Since each (s, x) belongs to at
// most one list C[x, u], the next-source link is indexed directly by (x, s).
class PrunedBuckets {
    int n_;
    std::vector<int> head_;
    std::vector<int> next_;

    std::size_t row(int x) const { return std::size_t(x) * n_; }

public:
    explicit PrunedBuckets(int n)
        : n_(n), head_(std::size_t(n) * n, -1), next_(std::size_t(n) * n, -1) {}

    void add(int x, int u, int source) {
        const std::size_t bucket = row(x) + u;
        next_[row(x) + source] = head_[bucket];
        head_[bucket] = source;
    }

    int first(int x, int u) const { return head_[row(x) + u]; }
    int next(int x, int source) const { return next_[row(x) + source]; }
};

}  // namespace prr_bench
