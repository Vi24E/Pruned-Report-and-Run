#pragma once

#include <algorithm>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace prr_bench {

struct Edge {
    int to;
    double weight;
};

// An unbiased draw in [0, bound). Specifying the mapping makes a seed
// reproducible across standard libraries as well as across repeated runs.
inline std::uint64_t uniform_below(std::mt19937_64& engine, std::uint64_t bound) {
    const std::uint64_t first_accepted = (-bound) % bound;
    std::uint64_t value;
    do {
        value = engine();
    } while (value < first_accepted);
    return value % bound;
}

// Sample exactly m distinct ordered pairs from the n(n - 1) non-loop arcs.
// Outgoing adjacency lists are sorted in ascending order of destination ID.
inline std::vector<std::vector<Edge>> sample_graph(int n, int m, std::uint64_t seed) {
    if (n <= 0 || m < 0) {
        throw std::invalid_argument("n must be positive and m nonnegative");
    }
    const std::uint64_t possible = std::uint64_t(n) * (n - 1);
    if (std::uint64_t(m) > possible) {
        throw std::invalid_argument("m exceeds the number of non-loop arcs");
    }

    std::mt19937_64 topology(seed);
    std::mt19937_64 weights(seed ^ 0xd1b54a32d192ed03ULL);
    std::vector<std::vector<Edge>> outgoing(n);
    std::unordered_set<std::uint64_t> chosen;
    chosen.reserve(static_cast<std::size_t>(m));

    while (chosen.size() < static_cast<std::size_t>(m)) {
        const auto arc = uniform_below(topology, possible);
        if (!chosen.insert(arc).second) {
            continue;
        }
        const int source = static_cast<int>(arc / (n - 1));
        int target = static_cast<int>(arc % (n - 1));
        if (target >= source) {
            ++target;  // Skip the missing diagonal entry in this row.
        }
        const auto numerator = 1 + uniform_below(weights, 1000000000);
        outgoing[source].push_back({target, static_cast<double>(numerator) / (1 << 20)});
    }
    for (auto& row : outgoing) {
        std::sort(row.begin(), row.end(), [](const Edge& a, const Edge& b) {
            return a.to < b.to;
        });
    }
    return outgoing;
}

}  // namespace prr_bench
