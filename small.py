"""Direct independent check on small instances by exact cover in Python.
Use Python >= 3.9. Reads the CSV of ./linear N --all --cycles 2> cycles.csv
and checks every row up to n=8 by default (no graph canonicalization).
"""
import itertools
import sys
from functools import lru_cache
from pathlib import Path
from verify import read_csv, partitions

def fixed_count(lengths):
    n = sum(lengths)
    g = []
    for length in lengths:
        i = len(g)
        g += list(range(i+1, i+length)) + [i]
    pairs = {e: 1 << i for i, e in enumerate(itertools.combinations(range(n), 2))}
    bins = [[] for _ in pairs]
    seen = set()
    for k in range(2, n+1):
        for b in itertools.combinations(range(n), k):
            if b in seen:
                continue
            # Construct the entire orbit of this line, with all its pairs.
            orbit = []
            while b not in seen:
                orbit.append(b)
                seen.add(b)
                b = tuple(sorted(g[i] for i in b))
            mask = 0
            valid = True
            for line in orbit:
                edges = sum(pairs[p] for p in itertools.combinations(line, 2))
                if edges & mask:
                    valid = False
                    break
                mask |= edges
            if valid:
                bins[(mask & -mask).bit_length()-1].append(mask)
    @lru_cache(None)
    def ways(available):
        if not available:
            return 1
        i = (available & -available).bit_length()-1
        return sum(ways(available ^ m) for m in bins[i] if (m & available) == m)
    value = ways((1 << len(pairs)) - 1)
    ways.cache_clear()
    return value

def main():
    source = sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('cycles.csv')
    maximum = int(sys.argv[2]) if len(sys.argv)>2 else 8
    data = read_csv(source)
    for n in range(maximum+1):
        expected = data[n]
        computed = {p: fixed_count(p) for p in partitions(n)}
        if expected != computed:
            raise ValueError(f"Disagreement at n={n}")
        print(f"n={n}: all {len(computed)} cycle types agree.")

if __name__ == "__main__":
    main()
