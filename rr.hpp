#pragma once

#include "common.hpp"

#include <numeric>
#include <vector>

namespace prr_bench {

// Basic Report-and-Run (Section 3, Algorithms 1 and 2).
// Additional Report notifies every incoming edge (s, u) of an updated source u.
inline Distances basic_rr(const Graph& graph) {
    const int n = graph.n;
    const int m = graph.m();

    Distances distance(graph.pairs(), infinity);
    std::vector<int> hops(graph.pairs(), 0);
    std::vector<int> settled_order(graph.pairs());
    std::vector<int> length(n, 0);
    SettledPairs settled(n);

    std::vector<int> ptr(m, 0);
    std::vector<std::vector<Key>> stacks(n);
    std::vector<Key> top(n);

    std::vector<int> queue;
    queue.reserve(n);
    std::vector<unsigned char> in_queue(n, 0);

    auto settle = [&](int source, int x) {
        const std::size_t base = graph.row(source);
        settled.insert(source, x);
        settled_order[base + length[source]++] = x;

        const Real from_distance = distance[base + x];
        const int next_hops = hops[base + x] + 1;
        for (int e = graph.offset[x]; e < graph.offset[x + 1]; ++e) {
            const Edge& edge = graph.edges[e];
            if (settled.contains(source, edge.to)) {
                continue;
            }
            const std::size_t idx = base + edge.to;
            const Real candidate = from_distance + edge.weight;
            if (better_distance(candidate, next_hops, distance[idx], hops[idx])) {
                distance[idx] = candidate;
                hops[idx] = next_hops;
            }
        }

        auto& stack = stacks[source];
        while (!stack.empty() && settled.contains(source, stack.back().vertex)) {
            stack.pop_back();
        }
        top[source] = stack.empty() ? Key{} : stack.back();
    };

    auto offer = [&](int source, int target) {
        if (settled.contains(source, target)) {
            return;
        }
        const std::size_t idx = graph.row(source) + target;
        const Key candidate{distance[idx], hops[idx], target};
        if (!precedes(candidate, top[source])) {
            return;
        }
        stacks[source].push_back(candidate);
        top[source] = candidate;
        if (!in_queue[source]) {
            in_queue[source] = 1;
            queue.push_back(source);
        }
    };

    auto first_unsettled = [&](int source, int edge_id) -> int {
        const int neighbor = graph.edges[edge_id].to;
        const std::size_t neighbor_base = graph.row(neighbor);
        int& pos = ptr[edge_id];
        while (pos < length[neighbor] &&
               settled.contains(source, settled_order[neighbor_base + pos])) {
            ++pos;
        }
        return pos < length[neighbor] ? settled_order[neighbor_base + pos] : -1;
    };

    std::vector<int> active(n), next_active;
    std::iota(active.begin(), active.end(), 0);
    next_active.reserve(n);

    for (int source : active) {
        distance[graph.row(source) + source] = 0;
        settle(source, source);
    }

    for (int rank = 1; rank < n && !active.empty(); ++rank) {
        // Initial Report.
        for (int source : active) {
            for (int e = graph.offset[source]; e < graph.offset[source + 1]; ++e) {
                const int neighbor = graph.edges[e].to;
                const int target = first_unsettled(source, e);
                if (target >= 0) {
                    offer(source, target);
                } else if (top[neighbor].exists()) {
                    offer(source, top[neighbor].vertex);
                }
            }
        }

        // Additional Report: notify all incoming edges of each updated source.
        while (!queue.empty()) {
            const int u = queue.back();
            queue.pop_back();
            in_queue[u] = 0;
            const int target = top[u].vertex;
            for (int i = graph.rev_offset[u]; i < graph.rev_offset[u + 1]; ++i) {
                offer(graph.rev_source[i], target);
            }
        }

        // Run: settle the next vertex for every source that still has a candidate.
        next_active.clear();
        for (int source : active) {
            if (top[source].exists()) {
                settle(source, top[source].vertex);
                next_active.push_back(source);
            }
        }
        active.swap(next_active);
    }

    return distance;
}

}  // namespace prr_bench
