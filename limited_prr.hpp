#pragma once

#include "common.hpp"

#include <algorithm>
#include <cassert>
#include <numeric>
#include <utility>
#include <vector>

namespace prr_bench {

// Shared state and subroutines for Limited PR&R (Section 6.3) and Block+Lim.
// Instead of relaxing all outgoing edges in Settle, only the witness last edge
// notified by Report (or found locally in Run Phase) is relaxed via Try.
// Each outgoing edge caches its last evaluated witness edge to skip redundant
// re-evaluation across rounds while still calling Offer.
class LimitedPrrSolver {
    const Graph& graph_;
    Distances distance_;
    std::vector<int> hops_;
    std::vector<int> last_edge_;  // Edge ID of the last edge on tentative path.
    std::vector<int> first_hop_;
    std::vector<int> settled_order_;
    std::vector<int> length_;
    SettledPairs settled_;

    std::vector<int> ptr_;
    std::vector<int> witness_cache_;  // Last witness edge evaluated per arc (s, u).
    DeletableStacks<LimitedKey> stacks_;
    PrunedBuckets buckets_;

    std::vector<int> queue_;
    std::vector<unsigned char> in_queue_;
    std::vector<unsigned char> finished_;

    int pred_of(std::size_t idx) const {
        const int edge_id = last_edge_[idx];
        return edge_id >= 0 ? graph_.source_of[edge_id] : -1;
    }

    LimitedKey current_key(int source, int target) const {
        const std::size_t idx = graph_.row(source) + target;
        const int edge_id = last_edge_[idx];
        if (edge_id < 0) {
            return {};
        }
        return {distance_[idx], hops_[idx], target, graph_.source_of[edge_id]};
    }

    // Stack key is (D[s, t], t, P[s, t]) so predecessor-only improvements also
    // push onto H[s] and propagate through Q.
    void offer(int source, int target) {
        if (settled_.contains(source, target)) {
            return;
        }
        const LimitedKey candidate = current_key(source, target);
        if (!candidate.exists() || !precedes(candidate, stacks_.top(source))) {
            return;
        }
        stacks_.push(source, candidate);
        if (!in_queue_[source]) {
            in_queue_[source] = 1;
            queue_.push_back(source);
        }
    }

    // Try(s, (x, t)): relax only when x is settled and t is unsettled, then
    // Offer the current tentative key regardless of whether D[s, t] improved.
    // When invoked from an outgoing arc cache_edge >= 0, skip the addition and
    // relaxation comparison if the same witness edge was already evaluated.
    void try_edge(int source, int edge_id, int cache_edge, bool propagate) {
        assert(edge_id >= 0);
        const int x = graph_.source_of[edge_id];
        const Edge& edge = graph_.edges[edge_id];
        const int target = edge.to;
        if (settled_.contains(source, target) || !settled_.contains(source, x)) {
            return;
        }
        if (cache_edge >= 0 && witness_cache_[cache_edge] == edge_id) {
            if (propagate) {
                offer(source, target);
            }
            return;
        }

        const std::size_t base = graph_.row(source);
        const std::size_t ix = base + x;
        const std::size_t it = base + target;
        const Real cand_dist = distance_[ix] + edge.weight;
        const int cand_hops = hops_[ix] + 1;
        if (better_label(cand_dist, cand_hops, x, distance_[it], hops_[it], pred_of(it))) {
            distance_[it] = cand_dist;
            hops_[it] = cand_hops;
            last_edge_[it] = edge_id;
            first_hop_[it] = (source == x) ? target : first_hop_[ix];
        }
        if (cache_edge >= 0) {
            witness_cache_[cache_edge] = edge_id;
        }
        if (propagate) {
            offer(source, target);
        }
    }

    // Settle does not relax outgoing edges; it only marks settled, appends to L
    // and C, and discards settled vertices from the top of H[s].
    void settle(int source, int x) {
        const std::size_t base = graph_.row(source);
        settled_.insert(source, x);
        settled_order_[base + length_[source]++] = x;
        if (source != x) {
            buckets_.add(x, first_hop_[base + x], source);
        }
        while (!stacks_.empty(source) &&
               settled_.contains(source, stacks_.top(source).vertex)) {
            stacks_.pop(source);
        }
    }

    int first_unsettled(int source, int edge_id) {
        const int neighbor = graph_.edges[edge_id].to;
        const std::size_t neighbor_base = graph_.row(neighbor);
        int& pos = ptr_[edge_id];
        while (pos < length_[neighbor] &&
               settled_.contains(source, settled_order_[neighbor_base + pos])) {
            ++pos;
        }
        return pos < length_[neighbor] ? settled_order_[neighbor_base + pos] : -1;
    }

    int witness_edge(int edge_id, int target) const {
        const int u = graph_.edges[edge_id].to;
        return (target == u) ? edge_id : last_edge_[graph_.row(u) + target];
    }

    void initial_report_source(int source) {
        for (int e = graph_.offset[source]; e < graph_.offset[source + 1]; ++e) {
            const int neighbor = graph_.edges[e].to;
            int target = first_unsettled(source, e);
            if (target < 0) {
                target = stacks_.top(neighbor).vertex;
            }
            if (target < 0) {
                continue;
            }
            try_edge(source, witness_edge(e, target), e, true);
        }
    }

    // Run Phase step for Block+Lim: relax each Found edge's witness via Try
    // without enqueueing to Q, and settle directly if no edge is NotFound.
    bool try_local_step(int source) {
        LimitedKey best;
        for (int e = graph_.offset[source]; e < graph_.offset[source + 1]; ++e) {
            const int neighbor = graph_.edges[e].to;
            const int target = first_unsettled(source, e);
            if (target < 0) {
                if (!finished_[neighbor]) {
                    return false;  // NotFound: wait for Report Phase.
                }
                continue;
            }
            try_edge(source, witness_edge(e, target), e, false);
            const LimitedKey candidate = current_key(source, target);
            if (candidate.exists() && precedes(candidate, best)) {
                best = candidate;
            }
        }
        if (!best.exists()) {
            finished_[source] = 1;
        } else {
            settle(source, best.vertex);
            if (length_[source] == graph_.n) {
                finished_[source] = 1;
            }
        }
        return true;
    }

    void init_sources() {
        for (int source = 0; source < graph_.n; ++source) {
            distance_[graph_.row(source) + source] = 0;
            settle(source, source);
            if (length_[source] == graph_.n) {
                finished_[source] = 1;
            }
        }
    }

    PathResult release() {
        std::vector<int> pred(graph_.pairs(), -1);
        for (std::size_t i = 0; i < pred.size(); ++i) {
            if (last_edge_[i] >= 0) {
                pred[i] = graph_.source_of[last_edge_[i]];
            }
        }
        return {std::move(distance_), std::move(hops_), std::move(pred)};
    }

public:
    explicit LimitedPrrSolver(const Graph& graph)
        : graph_(graph),
          distance_(graph.pairs(), infinity),
          hops_(graph.pairs(), 0),
          last_edge_(graph.pairs(), -1),
          first_hop_(graph.pairs(), -1),
          settled_order_(graph.pairs()),
          length_(graph.n, 0),
          settled_(graph.n),
          ptr_(graph.m(), 0),
          witness_cache_(graph.m(), -1),
          stacks_(graph.n),
          buckets_(graph.n),
          in_queue_(graph.n, 0),
          finished_(graph.n, 0) {
        queue_.reserve(graph.n);
    }

    // Limited PR&R (Section 6.3).
    PathResult run_standard() {
        init_sources();
        std::vector<int> active(graph_.n), next_active;
        std::iota(active.begin(), active.end(), 0);
        next_active.reserve(graph_.n);

        for (int rank = 1; rank < graph_.n && !active.empty(); ++rank) {
            for (int source : active) {
                initial_report_source(source);
            }
            while (!queue_.empty()) {
                const int u = queue_.back();
                queue_.pop_back();
                in_queue_[u] = 0;
                const int target = stacks_.top(u).vertex;
                assert(target >= 0);
                const int f = last_edge_[graph_.row(u) + target];
                assert(f >= 0);
                const int x = graph_.source_of[f];
                for (int s = buckets_.first(x, u); s != -1; s = buckets_.next(x, s)) {
                    try_edge(s, f, -1, true);
                }
            }

            next_active.clear();
            for (int source : active) {
                if (!stacks_.empty(source)) {
                    settle(source, stacks_.top(source).vertex);
                    next_active.push_back(source);
                }
            }
            active.swap(next_active);
        }
        return release();
    }

    // Block+Lim / Bull+DP: Section 6.2 local phase combined with Section 6.3
    // deferred relaxation and per-edge witness caching.
    PathResult run_blocking() {
        init_sources();
        std::vector<int> participants;
        participants.reserve(graph_.n);

        for (;;) {
            int min_rank = graph_.n + 1;
            for (int source = 0; source < graph_.n; ++source) {
                while (!finished_[source]) {
                    if (!try_local_step(source)) {
                        break;
                    }
                }
                if (!finished_[source]) {
                    min_rank = std::min(min_rank, length_[source]);
                }
            }
            if (min_rank > graph_.n) {
                break;
            }

            participants.clear();
            for (int source = 0; source < graph_.n; ++source) {
                if (!finished_[source] && length_[source] == min_rank) {
                    participants.push_back(source);
                }
            }

            for (int source : participants) {
                initial_report_source(source);
            }
            while (!queue_.empty()) {
                const int u = queue_.back();
                queue_.pop_back();
                in_queue_[u] = 0;
                const int target = stacks_.top(u).vertex;
                assert(target >= 0);
                const int f = last_edge_[graph_.row(u) + target];
                assert(f >= 0);
                const int x = graph_.source_of[f];
                for (int s = buckets_.first(x, u); s != -1; s = buckets_.next(x, s)) {
                    if (!finished_[s] && length_[s] == min_rank) {
                        try_edge(s, f, -1, true);
                    }
                }
            }

            for (int source : participants) {
                if (stacks_.empty(source)) {
                    finished_[source] = 1;
                } else {
                    settle(source, stacks_.top(source).vertex);
                    if (length_[source] == graph_.n) {
                        finished_[source] = 1;
                    }
                }
            }
        }
        return release();
    }
};

inline PathResult limited_prr(const Graph& graph) {
    return LimitedPrrSolver(graph).run_standard();
}

inline PathResult block_lim_prr(const Graph& graph) {
    return LimitedPrrSolver(graph).run_blocking();
}

}  // namespace prr_bench
