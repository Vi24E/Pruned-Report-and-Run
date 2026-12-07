#pragma once

#include "common.hpp"

#include <algorithm>
#include <cassert>
#include <numeric>
#include <utility>
#include <vector>

namespace prr_bench {

// Shared state and subroutines for PR&R (Section 4, Algorithms 3 and 4)
// and worst-case O(n(n + m)) Blocking PR&R (Section 6.2).
class PrrSolver {
    const Graph& graph_;
    Distances distance_;
    std::vector<int> hops_;
    std::vector<int> pred_;
    std::vector<int> first_hop_;
    std::vector<int> settled_order_;
    std::vector<int> length_;
    SettledPairs settled_;

    std::vector<int> ptr_;
    DeletableStacks<Key> stacks_;
    PrunedBuckets buckets_;

    std::vector<int> queue_;
    std::vector<unsigned char> in_queue_;
    std::vector<unsigned char> finished_;

    void settle(int source, int x) {
        const std::size_t base = graph_.row(source);
        settled_.insert(source, x);
        settled_order_[base + length_[source]++] = x;
        if (source != x) {
            buckets_.add(x, first_hop_[base + x], source);
        }

        const Real from_distance = distance_[base + x];
        const int next_hops = hops_[base + x] + 1;
        for (int e = graph_.offset[x]; e < graph_.offset[x + 1]; ++e) {
            const Edge& edge = graph_.edges[e];
            if (settled_.contains(source, edge.to)) {
                continue;
            }
            const std::size_t idx = base + edge.to;
            const Real candidate = from_distance + edge.weight;
            if (better_label(candidate, next_hops, x, distance_[idx], hops_[idx], pred_[idx])) {
                distance_[idx] = candidate;
                hops_[idx] = next_hops;
                pred_[idx] = x;
                first_hop_[idx] = (source == x) ? edge.to : first_hop_[base + x];
            }
        }

        while (!stacks_.empty(source) &&
               settled_.contains(source, stacks_.top(source).vertex)) {
            stacks_.pop(source);
        }
    }

    void offer(int source, int target) {
        if (settled_.contains(source, target)) {
            return;
        }
        const std::size_t idx = graph_.row(source) + target;
        const Key candidate{distance_[idx], hops_[idx], target};
        if (!precedes(candidate, stacks_.top(source))) {
            return;
        }
        stacks_.push(source, candidate);
        if (!in_queue_[source]) {
            in_queue_[source] = 1;
            queue_.push_back(source);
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

    void initial_report_source(int source) {
        for (int e = graph_.offset[source]; e < graph_.offset[source + 1]; ++e) {
            const int neighbor = graph_.edges[e].to;
            const int target = first_unsettled(source, e);
            if (target >= 0) {
                offer(source, target);
            } else if (!stacks_.empty(neighbor)) {
                offer(source, stacks_.top(neighbor).vertex);
            }
        }
    }

    // Run Phase step for Blocking PR&R: settle directly without Offer when
    // every outgoing edge is Found or Done. No lower bound is computed on NotFound.
    bool try_local_step(int source) {
        const std::size_t base = graph_.row(source);
        Key best;
        for (int e = graph_.offset[source]; e < graph_.offset[source + 1]; ++e) {
            const int neighbor = graph_.edges[e].to;
            const int target = first_unsettled(source, e);
            if (target >= 0) {
                const std::size_t idx = base + target;
                const Key candidate{distance_[idx], hops_[idx], target};
                if (precedes(candidate, best)) {
                    best = candidate;
                }
            } else if (!finished_[neighbor]) {
                return false;  // NotFound: wait for Report Phase.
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
        return {std::move(distance_), std::move(hops_), std::move(pred_)};
    }

public:
    explicit PrrSolver(const Graph& graph)
        : graph_(graph),
          distance_(graph.pairs(), infinity),
          hops_(graph.pairs(), 0),
          pred_(graph.pairs(), -1),
          first_hop_(graph.pairs(), -1),
          settled_order_(graph.pairs()),
          length_(graph.n, 0),
          settled_(graph.n),
          ptr_(graph.m(), 0),
          stacks_(graph.n),
          buckets_(graph.n),
          in_queue_(graph.n, 0),
          finished_(graph.n, 0) {
        queue_.reserve(graph.n);
    }

    // Standard PR&R (Algorithms 3 and 4).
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
                const int x = pred_[graph_.row(u) + target];
                assert(x >= 0);
                for (int s = buckets_.first(x, u); s != -1; s = buckets_.next(x, s)) {
                    offer(s, target);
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

    // Blocking / Bulldoze PR&R (Section 6.2): alternate an unbounded local
    // Run Phase with a single minimum-rank Report Phase until all sources finish.
    PathResult run_blocking() {
        init_sources();
        std::vector<int> participants;
        participants.reserve(graph_.n);

        for (;;) {
            // Run / Bulldoze Phase: advance each unfinished source locally
            // until a NotFound edge appears or the source finishes.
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

            // Report Phase: restrict Report to A = {s unfinished : |L[s]| = min_rank}.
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
                const int x = pred_[graph_.row(u) + target];
                assert(x >= 0);
                for (int s = buckets_.first(x, u); s != -1; s = buckets_.next(x, s)) {
                    if (!finished_[s] && length_[s] == min_rank) {
                        offer(s, target);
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

inline PathResult prr(const Graph& graph) {
    return PrrSolver(graph).run_standard();
}

inline PathResult blocking_prr(const Graph& graph) {
    return PrrSolver(graph).run_blocking();
}

}  // namespace prr_bench
