#!/usr/bin/env python3
"""Paired comparison of two builds of single_thread_bench.

  paired_bench.py BASE CANDIDATE [--rounds N] [--seeds 1,2,3] [--isolated]
                  [--budget MS] [--csv FILE] [--no-gmp] [--order-prefix CASE]... CASE...

Each round runs both programs back to back on the same operands and swaps
which goes first. The table gives, per case, the median of the per-round
candidate/baseline ratios with a 95% bootstrap interval over rounds, and the
median candidate/GMP ratio. --isolated starts a fresh process for each case.
Warm times are the fastest sample of a process; first is its first call.
"""
import argparse
import csv
import math
import os
import random
import statistics
import subprocess
import sys

FIELDS = ("first_ns", "best_ns", "gmp_first_ns", "gmp_best_ns", "peak_rss_mib")


def run(program, seed, cases, args):
    command = [program, "--seed", str(seed), "--budget", str(args.budget)]
    if args.no_gmp:
        command.append("--no-gmp")
    for case in args.order_prefix:
        command += ["--order-prefix", case]
    # The length of the environment moves the stack. At about one position in 32
    # a transform loop runs some 25% slower, so a fixed one could bias a pair.
    env = dict(os.environ, BENCH_STACK_PAD="x" * random.randrange(16384))
    out = subprocess.run(command + cases, check=True, capture_output=True, text=True, env=env).stdout
    return {row["case"]: {f: float(row[f]) for f in FIELDS} for row in csv.DictReader(out.splitlines())}


def interval(values, rng):
    medians = sorted(statistics.median(rng.choices(values, k=len(values))) for _ in range(1000))
    return medians[25], medians[974]


def human(ns):
    return f"{ns:.1f}ns" if ns < 1e3 else f"{ns / 1e3:.2f}us" if ns < 1e6 else f"{ns / 1e6:.3f}ms"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("base")
    parser.add_argument("candidate")
    parser.add_argument("cases", nargs="+")
    parser.add_argument("--rounds", type=int, default=10)
    parser.add_argument("--seeds", default="1,2,3")
    parser.add_argument("--budget", type=float, default=40)
    parser.add_argument("--isolated", action="store_true")
    parser.add_argument("--no-gmp", action="store_true")
    parser.add_argument("--order-prefix", action="append", default=[])
    parser.add_argument("--csv")
    args = parser.parse_args()

    seeds = [int(s) for s in args.seeds.split(",")]
    groups = [[c] for c in args.cases] if args.isolated else [args.cases]
    records = []
    for index in range(args.rounds):
        seed = seeds[index % len(seeds)]
        order = [("base", args.base), ("candidate", args.candidate)]
        if index % 2:
            order.reverse()
        for group in groups:
            for position, (variant, program) in enumerate(order, 1):
                for case, values in run(program, seed, group, args).items():
                    records.append({"case": case, "round": index + 1, "seed": seed, "variant": variant,
                                    "position": position, **values})
    if args.csv:
        with open(args.csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(records)

    rng = random.Random(1)
    table = {(r["case"], r["round"], r["variant"]): r for r in records}
    print(f"{'case':26} {'base':>10} {'candidate':>10} {'cand/base':>9} {'95% interval':>15} "
          f"{'first':>6} {'base/GMP':>8} {'cand/GMP':>8} {'rss':>13}")
    logs = []
    for case in args.cases:
        pairs = [(table[case, r, "base"], table[case, r, "candidate"]) for r in range(1, args.rounds + 1)]
        ratios = [c["best_ns"] / b["best_ns"] for b, c in pairs]
        first = statistics.median(c["first_ns"] / b["first_ns"] for b, c in pairs)
        low, high = interval(ratios, rng)
        ratio = statistics.median(ratios)
        logs.append(math.log(ratio))
        med = lambda side, field: statistics.median(p[side][field] for p in pairs)
        against = ["-", "-"]
        if not args.no_gmp:
            against = [f"{statistics.median(p[s]['best_ns'] / min(p[0]['gmp_best_ns'], p[1]['gmp_best_ns']) for p in pairs):.3f}"
                       for s in (0, 1)]
        print(f"{case:26} {human(med(0, 'best_ns')):>10} {human(med(1, 'best_ns')):>10} {ratio:9.3f} "
              f"[{low:.3f}, {high:.3f}] {first:6.2f} {against[0]:>8} {against[1]:>8} "
              f"{med(0, 'peak_rss_mib'):6.1f}/{med(1, 'peak_rss_mib'):.1f}")
    print(f"{'geometric mean':26} {'':10} {'':10} {math.exp(sum(logs) / len(logs)):9.3f}")


if __name__ == "__main__":
    sys.exit(main())
