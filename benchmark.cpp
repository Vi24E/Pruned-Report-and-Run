#include "dijkstra.hpp"
#include "limited_prr.hpp"
#include "prr.hpp"
#include "rr.hpp"

#include <charconv>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace {

template<class Integer>
Integer parse_integer(std::string_view argument) {
    Integer value{};
    const char* end = argument.data() + argument.size();
    const auto parsed = std::from_chars(argument.data(), end, value);
    if (parsed.ec != std::errc{} || parsed.ptr != end) {
        throw std::invalid_argument("expected a decimal integer: " + std::string(argument));
    }
    return value;
}

void write_counts(const char* name, const prr_bench::Counts& measured) {
    std::cout << name << ',' << measured.comparisons << ',' << measured.additions << '\n';
}

// Compare raw double values so verification is excluded from operation counters
// and matches infinities (unreachability) exactly.
void verify_distances(const char* name, int n,
                      const prr_bench::Distances& actual,
                      const prr_bench::Distances& reference) {
    if (actual.size() != reference.size()) {
        throw std::runtime_error(std::string(name) + " returned the wrong matrix size");
    }
    for (std::size_t i = 0; i < actual.size(); ++i) {
        if (actual[i].value != reference[i].value) {
            throw std::runtime_error(std::string(name) + " distance mismatch at source " +
                                     std::to_string(i / n) + ", target " +
                                     std::to_string(i % n));
        }
    }
}

void verify_canonical_paths(const char* name, int n,
                            const prr_bench::PathResult& actual,
                            const prr_bench::PathResult& reference) {
    verify_distances(name, n, actual.distance, reference.distance);
    if (actual.hops != reference.hops || actual.pred != reference.pred) {
        throw std::runtime_error(std::string(name) + " canonical path mismatch");
    }
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 4) {
        std::cerr << "Usage: benchmark N M SEED\n";
        return 2;
    }
    try {
        const int n = parse_integer<int>(argv[1]);
        const int m = parse_integer<int>(argv[2]);
        const auto seed = parse_integer<std::uint64_t>(argv[3]);
        const prr_bench::Graph graph(prr_bench::sample_graph(n, m, seed));

        // 1. Dijkstra (indexed binary heap)
        prr_bench::counts = {};
        const auto ref_dist = prr_bench::dijkstra(graph);
        write_counts("dijkstra", prr_bench::counts);

        // 2. Basic R&R
        prr_bench::counts = {};
        const auto rr_dist = prr_bench::basic_rr(graph);
        const auto rr_counts = prr_bench::counts;
        verify_distances("rr", n, rr_dist, ref_dist);
        write_counts("rr", rr_counts);

        // 3. PR&R (with deletable stack)
        prr_bench::counts = {};
        const auto prr_res = prr_bench::prr(graph);
        const auto prr_counts = prr_bench::counts;
        verify_distances("prr", n, prr_res.distance, ref_dist);
        write_counts("prr", prr_counts);

        // 4. Blocking / Bulldoze PR&R (Section 6.2)
        prr_bench::counts = {};
        const auto blocking_res = prr_bench::blocking_prr(graph);
        const auto blocking_counts = prr_bench::counts;
        verify_canonical_paths("blocking", n, blocking_res, prr_res);
        write_counts("blocking", blocking_counts);

        // 5. Limited / D-Pruned PR&R (Section 6.3, with last-edge cache)
        prr_bench::counts = {};
        const auto limited_res = prr_bench::limited_prr(graph);
        const auto limited_counts = prr_bench::counts;
        verify_canonical_paths("limited", n, limited_res, prr_res);
        write_counts("limited", limited_counts);

        // 6. Block+Lim / Bull+DP (combination of Sections 6.2 and 6.3)
        prr_bench::counts = {};
        const auto block_lim_res = prr_bench::block_lim_prr(graph);
        const auto block_lim_counts = prr_bench::counts;
        verify_canonical_paths("block_lim", n, block_lim_res, prr_res);
        write_counts("block_lim", block_lim_counts);
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
