#pragma once

#include "common.hpp"

#include <algorithm>
#include <vector>

namespace prr_bench {

// Indexed binary min-heap with decrease-key, keyed by the current distance row.
class IndexedBinaryHeap {
    const Real* distance_;
    std::vector<int> heap_;
    std::vector<int> position_;

    void place(int index, int vertex) {
        heap_[index] = vertex;
        position_[vertex] = index;
    }

public:
    IndexedBinaryHeap(int n, const Real* distance)
        : distance_(distance), position_(n, -1) {
        heap_.reserve(n);
    }

    bool empty() const { return heap_.empty(); }

    void offer(int vertex, bool newly_seen) {
        int index = position_[vertex];
        if (newly_seen) {
            index = static_cast<int>(heap_.size());
            heap_.push_back(vertex);
        }
        while (index > 0) {
            const int parent = (index - 1) / 2;
            if (distance_[heap_[parent]] <= distance_[vertex]) {
                break;
            }
            place(index, heap_[parent]);
            index = parent;
        }
        place(index, vertex);
    }

    int pop_min() {
        const int root = heap_.front();
        const int last = heap_.back();
        heap_.pop_back();
        const int size = static_cast<int>(heap_.size());
        if (size > 0) {
            int index = 0;
            while (2 * index + 1 < size) {
                int best = 2 * index + 1;
                if (best + 1 < size && distance_[heap_[best + 1]] < distance_[heap_[best]]) {
                    ++best;
                }
                if (distance_[last] <= distance_[heap_[best]]) {
                    break;
                }
                place(index, heap_[best]);
                index = best;
            }
            place(index, last);
        }
        return root;
    }
};

inline Distances dijkstra(const Graph& graph) {
    Distances result(graph.pairs(), infinity);
    enum State : unsigned char { kUnseen, kQueued, kSettled };

    for (int source = 0; source < graph.n; ++source) {
        Real* distance = result.data() + graph.row(source);
        std::vector<State> state(graph.n, kUnseen);
        IndexedBinaryHeap heap(graph.n, distance);

        distance[source] = 0;
        state[source] = kQueued;
        heap.offer(source, true);

        while (!heap.empty()) {
            const int u = heap.pop_min();
            state[u] = kSettled;
            for (int e = graph.offset[u]; e < graph.offset[u + 1]; ++e) {
                const Edge& edge = graph.edges[e];
                if (state[edge.to] == kSettled) {
                    continue;
                }
                const Real candidate = distance[u] + edge.weight;
                if (candidate < distance[edge.to]) {
                    distance[edge.to] = candidate;
                    heap.offer(edge.to, state[edge.to] == kUnseen);
                    state[edge.to] = kQueued;
                }
            }
        }
    }
    return result;
}

}  // namespace prr_bench
