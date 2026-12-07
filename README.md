# Pruned Report-and-Run (PR&R) Operation-Count Benchmark

Public benchmark code and measurement data for Section 7 (comparison and addition counts) of *Pruned Report-and-Run: An Optimal APSP Algorithm under the Path-Comparison Model* by Ken-ichi Kawarabayashi, Yu Kohara, and Takuma Masuda.

## Reproduction

Run from this directory (requires a C++17 compiler and Python 3; set `CXX` to choose a compiler):

```sh
python3 run.py --jobs 4
```

`run.py` compiles `benchmark.cpp` inside a temporary directory, runs all 192 graph instances, verifies exact output agreement across all six solvers on every instance, writes `results.csv` and `summary.csv`, and removes all temporary build artifacts automatically. Pass `--latex` to also print the LaTeX tables (`tab:ops-cmp` and `tab:ops-add`) to stdout.

To inspect a single instance directly:

```sh
c++ -std=c++17 -O3 benchmark.cpp -o /tmp/prr_benchmark
/tmp/prr_benchmark 1024 2048 202612020016
```

## Experimental Setup

- **Input graphs**: Random simple directed graphs $G(n, m)$ with $n \in \{1024, 2048, 4096\}$ vertices and $m = \rho n$ edges for $\rho \in \{1.5, 2, 4, 8\}$. Exactly $m$ distinct directed arcs are sampled uniformly without replacement from the $n(n - 1)$ non-loop ordered pairs (disconnected graphs are kept; no Hamiltonian cycle is added). Outgoing adjacency lists are sorted in ascending order of destination ID.
- **Edge weights**: Independent uniform draws from $\{1, 2, \ldots, 10^9\}$ divided by $2^{20}$, generated from a separate `mt19937_64` stream (`seed ^ 0xd1b54a32d192ed03ULL`) using unbiased rejection sampling so results are independent of standard-library distribution implementations.
- **Seeds**: 16 trials per $(n, \rho)$ setting (192 graphs total). Seeds are consecutive integers starting at `202612020000` in `(n, rho, trial)` order (`202612020000` through `202612020191`).
- **Counted operations**: Elementary comparisons (`<`, `<=`, `==`) between finite real distances and real additions (`+`) of a distance and an edge weight. Comparisons involving $\infty$, vertex IDs, hop counts, edge counts, graph generation, and verification are excluded. Short-circuit evaluation counts `<` and `==` separately whenever both operands are finite.

## Algorithms Compared

All six solvers run on the exact same weighted graph and are verified against indexed binary-heap Dijkstra for exact distance-matrix equality (including unreachability). In addition, the four PR&R variants are verified to produce identical canonical shortest paths `(distance, hops, predecessor)`:

1. `dijkstra` (`dijkstra.hpp`): Indexed binary min-heap Dijkstra with decrease-key (`Dijkstra`).
2. `rr` (`rr.hpp`): Basic Report-and-Run (`R&R`, Section 3, Algorithms 1–2).
3. `prr` (`prr.hpp`): Pruned Report-and-Run using per-source deletable stacks (`PR&R`, Section 4, Algorithms 3–4).
4. `blocking` (`prr.hpp`): Worst-case $O(n(n + m))$ Bulldoze / Blocking PR&R (`Bulldoze` / `Blocking`, Section 6.2; alternates an unbounded local Bulldoze/Run Phase whenever every outgoing edge is Found or Done with a single minimum-rank Report-and-Run Phase).
5. `limited` (`limited_prr.hpp`): Double-Pruned / Limited PR&R (`D-Pruned` / `Limited`, Section 6.3; stack key $(D[s, t], t, P[s, t])$, with per-edge last-edge witness caching).
6. `block_lim` (`limited_prr.hpp`): Combination of `blocking` and `limited` (`Bull+DP` / `Block+Lim`).

## Files

- `random_graph.hpp`: Deterministic $G(n, m)$ graph and weight generator.
- `common.hpp`: Instrumented `Real` counter, CSR graph with reverse adjacency, `SettledPairs`, `DeletableStacks`, and `PrunedBuckets`.
- `dijkstra.hpp`, `rr.hpp`, `prr.hpp`, `limited_prr.hpp`: Implementations of the six solvers.
- `benchmark.cpp`: Single-instance runner and output verifier.
- `run.py`: Full 192-instance reproduction and aggregation script.
- `results.csv`: Per-graph finite-real comparison and real addition counts for all 192 × 6 runs.
- `summary.csv`: Arithmetic means per $n^2$ over the 16 trials for each $(n, \rho)$ and algorithm.
