"""Verify the CSV produced by ./linear N --all --cycles 2> cycles.csv.
Python 3.9 or later. All arithmetic is done with Python integers.
This checks the class data for internal consistency. Run the C++ code
to actually recompute the counts of fixed geometries.
"""
import csv
from pathlib import Path
import itertools
import sys
from collections import Counter
from functools import lru_cache
from math import factorial, gcd, lcm, prod


def partitions(n, lower=1):
    if n == 0:
        yield ()
    for x in range(lower, n + 1):
        for tail in partitions(n - x, x):
            yield (x,) + tail


def class_size(p):
    z = prod(i**c * factorial(c) for i, c in Counter(p).items())
    return factorial(sum(p)) // z


def read_csv(path):
    by_size = {}
    with open(path, encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            n = int(row["n"])
            fixed, *cycles = row["cycle_type"].split()
            if not fixed.startswith("1^"):
                raise ValueError("Expected number of fixed points")
            p = (1,) * int(fixed[2:]) + tuple(map(int, cycles))
            values = by_size.setdefault(n, {})
            if p in values or sum(p) != n or p != tuple(sorted(p)):
                raise ValueError(f"Unexpected or repeated cycle type {p}")
            val = int(row["fixed_count"])
            if val < 1 or class_size(p) != int(row["class_size"]):
                raise ValueError(f"Invalid row for {p}")
            if class_size(p) * val != int(row["contribution"]):
                raise ValueError(f"Incorrect weighted term for {p}")
            values[p] = val
    if not by_size:
        raise ValueError("Empty table")
    return by_size


def check_cyclic(values):
    # Number of elements whose least positive period under g is e.
    checks = 0
    for p in values:
        k = lcm(*p)
        periods = {}
        for e in range(1, k + 1):
            if k % e:
                continue
            power = tuple(sorted(j // gcd(j, e) for j in p
                                 for _ in range(gcd(j, e))))
            count = values[power] - sum(v for d, v in periods.items() if e % d == 0)
            if count % e or count < 0:
                raise ValueError(f"Impossible orbit counts for {p}, period {e}")
            periods[e] = count
            if 1 < e < k:
                checks += 1
    return checks


def check_young(values, n):
    # Each Young subgroup is a product of symmetric groups on disjoint sets.
    parts = [list(partitions(i)) for i in range(n + 1)]
    for blocks in parts[n]:
        total = 0
        for cycles in itertools.product(*(parts[i] for i in blocks if i > 1)):
            p = tuple(sorted((1,) * blocks.count(1) + sum(cycles, ())))
            total += values[p] * prod(class_size(x) for x in cycles)
        if total % prod(factorial(i) for i in blocks):
            raise ValueError(f"Burnside check failed for blocks {blocks}")


@lru_cache(None)
def chi(exponents, p):
    # Frobenius character formula, using ascending exponents.
    if not p:
        return int(all(v == i for i, v in enumerate(exponents)))
    k = p[-1]
    total = 0
    for i, v in enumerate(exponents):
        if v < k or v - k in exponents:
            continue
        smaller = list(exponents)
        smaller[i] -= k
        sign = (-1) ** sum(w > v - k for w in exponents[:i])
        total += sign * chi(tuple(sorted(smaller)), p[:-1])
    return total


def check_characters(values, n):
    for p in partitions(n):
        exponents = tuple(i + x for i, x in enumerate(p))
        numerator = sum(class_size(y) * chi(exponents, y) * f
                        for y, f in values.items())
        if numerator % factorial(n) or numerator < 0:
            raise ValueError(f"Character check failed for {p}")


def main():
    prefix = [1, 1, 1, 2, 3, 5, 10, 24, 69, 384, 5250, 232929,
              28872973, 8764098353, 6410233820202]
    path = sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("cycles.csv")
    print("n   types  proper_periods  A001200      labeled      nonidentity_sum")
    for n, values in sorted(read_csv(path).items()):
        if set(partitions(n)) != set(values):
            raise ValueError(f"Missing or unexpected types at n={n}")
        if sum(map(class_size, values)) != factorial(n):
            raise ValueError(f"Wrong class sizes at n={n}")
        labeled = values[(1,) * n]
        total = sum(class_size(p) * v for p, v in values.items())
        a, rem = divmod(total, factorial(n))
        if rem or (n < len(prefix) and a != prefix[n]):
            raise ValueError(f"Burnside check failed at n={n}")
        count = check_cyclic(values)
        check_young(values, n)
        check_characters(values, n)
        print(n, len(values), count, a, labeled, total - labeled)
    print("All totals, cyclic orders, Young subgroups and character checks passed.")


if __name__ == "__main__":
    main()
