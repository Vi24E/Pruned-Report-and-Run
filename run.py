#!/usr/bin/env python3
"""Measure the 192 fixed G(n, m) instances and write results.csv and summary.csv."""

import argparse
import csv
import os
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SIZES = (1024, 2048, 4096)
DEGREES = (1.5, 2, 4, 8)
TRIALS = 16
FIRST_SEED = 202612020000
ALGORITHMS = ("dijkstra", "rr", "prr", "blocking", "limited", "block_lim")
LABELS = ("Dijkstra", "R\\&R", "PR\\&R", "Blocking", "Limited", "Block+Lim")


@dataclass(frozen=True)
class Case:
    n: int
    rho: float
    trial: int
    seed: int

    @property
    def m(self):
        return int(self.n * self.rho)


def experiment_cases():
    cases = []
    for n in SIZES:
        for rho in DEGREES:
            for trial in range(TRIALS):
                cases.append(Case(n, rho, trial, FIRST_SEED + len(cases)))
    return cases


def run_case(executable, case):
    command = [str(executable), str(case.n), str(case.m), str(case.seed)]
    process = subprocess.run(command, capture_output=True, text=True)
    if process.returncode:
        raise RuntimeError(f"{case}: {process.stderr.strip() or process.returncode}")

    rows = []
    for algorithm, comparisons, additions in csv.reader(process.stdout.splitlines()):
        rows.append({
            "n": case.n,
            "m": case.m,
            "rho": case.rho,
            "trial": case.trial,
            "seed": case.seed,
            "algorithm": algorithm,
            "finite_comparisons": int(comparisons),
            "additions": int(additions),
        })
    if [row["algorithm"] for row in rows] != list(ALGORITHMS):
        raise RuntimeError(f"incomplete solver output for {case}")
    return rows


def summarize(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["n"], row["rho"], row["algorithm"]].append(row)

    summary = {}
    for n in SIZES:
        for rho in DEGREES:
            for algorithm in ALGORITHMS:
                group = groups[n, rho, algorithm]
                if {r["trial"] for r in group} != set(range(TRIALS)) or len(group) != TRIALS:
                    raise ValueError(f"incomplete trials for {(n, rho, algorithm)}")
                denominator = n * n * TRIALS
                summary[n, rho, algorithm] = {
                    "n": n,
                    "rho": rho,
                    "algorithm": algorithm,
                    "trials": TRIALS,
                    "comparisons_per_n2": sum(r["finite_comparisons"] for r in group) / denominator,
                    "additions_per_n2": sum(r["additions"] for r in group) / denominator,
                }
    return summary


def save_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def format_latex_table(summary, metric, caption, label, decimals=3):
    lines = [
        r"\begin{table}[H]",
        r"\centering",
        rf"\caption{{{caption}}}\label{{{label}}}",
        r"\begin{tabular}{rrcccccc}",
        r"\toprule",
        r"$n$ & $\rho$ & " + " & ".join(LABELS) + r" \\",
        r"\midrule",
    ]
    for size_index, n in enumerate(SIZES):
        if size_index > 0:
            lines.append(r"\midrule")
        for deg_index, rho in enumerate(DEGREES):
            prefix = f"{n}" if deg_index == 0 else "\t"
            rho_str = f"{rho:g}"
            values = [f"{summary[n, rho, alg][metric]:.{decimals}f}" for alg in ALGORITHMS]
            lines.append(f"{prefix} & {rho_str:<3} & " + " & ".join(values) + r" \\")
    lines.extend([
        r"\bottomrule",
        r"\end{tabular}",
        r"\end{table}",
    ])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1,
                        help="number of graphs to process concurrently (default: 1)")
    parser.add_argument("--latex", action="store_true",
                        help="print LaTeX tables to stdout after writing CSV files")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")

    cases = experiment_cases()
    with tempfile.TemporaryDirectory(dir=ROOT, prefix=".run-") as temporary:
        stage = Path(temporary)
        executable = stage / "benchmark"
        subprocess.run(
            [os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
             str(ROOT / "benchmark.cpp"), "-o", str(executable)],
            check=True,
        )
        rows = []
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            results = pool.map(lambda case: run_case(executable, case), cases)
            for index, measured in enumerate(results, 1):
                rows.extend(measured)
                if index % 8 == 0:
                    print(f"{index}/{len(cases)} graphs verified", flush=True)

        summary = summarize(rows)
        save_csv(stage / "results.csv", rows)
        save_csv(stage / "summary.csv", list(summary.values()))
        for name in ("results.csv", "summary.csv"):
            (stage / name).replace(ROOT / name)

    if args.latex:
        print()
        print(format_latex_table(
            summary,
            "comparisons_per_n2",
            r"ランダム有向グラフ $G(n, \rho n)$ における $n^2$ あたりの平均有限実数比較回数。",
            "tab:ops-cmp",
        ))
        print()
        print(format_latex_table(
            summary,
            "additions_per_n2",
            r"ランダム有向グラフ $G(n, \rho n)$ における $n^2$ あたりの平均実数加算回数。",
            "tab:ops-add",
        ))


if __name__ == "__main__":
    main()
