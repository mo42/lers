#!/usr/bin/env python3
"""Summarise bench_rr CSV files against a reference method.

usage: summarize_rr.py --ref bnb:2000 file.csv [file.csv ...]

For every method: mean, median and minimum of area / reference area over
the polygons, the fraction within 0.1%, the total time, invalid results
(containment factor < 1 - 1e-9), failures, and the median certified
precision (branch and bound only).
"""
import argparse
import csv
import math
import statistics
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", default="bnb:2000")
    ap.add_argument("files", nargs="+")
    args = ap.parse_args()

    rows = defaultdict(dict)  # input -> method -> row
    order = []
    for path in args.files:
        with open(path, newline="") as f:
            for r in csv.DictReader(f):
                rows[r["input"]][r["method"]] = r
                if r["method"] not in order:
                    order.append(r["method"])

    ref = {k: float(v[args.ref]["area"]) for k, v in rows.items()
           if args.ref in v and v[args.ref]["failed"] == "0"}
    print(f"{len(ref)} polygons with reference {args.ref}")
    head = ("method", "mean", "median", "min", ">=0.999", "time[s]",
            "invalid", "failed", "med.cert")
    print("{:<14}{:>8}{:>8}{:>8}{:>9}{:>10}{:>9}{:>8}{:>10}".format(*head))
    for m in order:
        ratios, time, invalid, failed, cert = [], 0.0, 0, 0, []
        for k, a in ref.items():
            r = rows[k].get(m)
            if r is None:
                continue
            if r["failed"] == "1":
                failed += 1
                ratios.append(0.0)
                continue
            time += float(r["seconds"])
            if float(r["factor"]) < 1 - 1e-9:
                invalid += 1
            ratios.append(float(r["area"]) / a if a > 0 else 1.0)
            c = float(r["certified"])
            if not math.isnan(c):
                cert.append(c)
        if not ratios:
            continue
        within = sum(x >= 0.999 for x in ratios) / len(ratios)
        print("{:<14}{:>8.4f}{:>8.4f}{:>8.4f}{:>8.1f}%{:>10.1f}{:>9}{:>8}{:>10}".format(
            m, statistics.mean(ratios), statistics.median(ratios), min(ratios),
            100 * within, time, invalid, failed,
            f"{statistics.median(cert):.1e}" if cert else "--"))


if __name__ == "__main__":
    main()
