"""Verify the eleven nonnegative graph combinations for 28 <= N <= 480."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path
import gzip
import json
import sys

# The same graph rules and rank terms occur in the 24-site verifier.
sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_partial as partial
from check_partial import add, check, tetra


def coefficients(roots):
    out = [1]
    for a in roots:
        t = [0] * (1 + len(out))
        for j, value in enumerate(out):
            t[j] += (28-a)*value
            t[j+1] += (480-a)*value
        out = t
    return out


def targets():
    sample = range(28, 50, 2)
    roots = range(1, 20, 2)
    denominator = coefficients(roots)
    check(min(denominator) > 0, "common denominator")
    arrays = [defaultdict(F) for _ in range(11)]
    graph_data = []
    for graph in partial.graphs():
        degrees = tuple(sorted(Counter(sum(graph, ())).values()))
        divisor = partial.automorphisms(graph)*prod(factorial(m) for m in Counter(graph).values())
        graph_data.append((graph, degrees, divisor))
    for n in sample:
        partial.N = n
        partial.graph_factor.cache_clear()
        p = defaultdict(F, {g: partial.graph_factor(d)/v for g, d, v in graph_data})
        p[()] -= sum(c*tetra(g) for g, c in p.items())
        rd, ra = (F(93, 50)-F(11, n-3))/(n-1), F(9, 20)
        p[()] -= rd/9 - ra/3
        add(p, ((0, 1),)*2, -rd/3-ra)
        add(p, ((0, 1),)*3, rd)
        others = [a for a in sample if a != n]
        weights = coefficients(others)
        multiplier = F(prod(n-a for a in roots), prod(n-a for a in others))
        for target, value, denom in zip(arrays, weights, denominator, strict=True):
            weight = multiplier*value/denom
            if not weight:
                continue
            for g, c in p.items():
                target[g] += weight*c
    return arrays


def verify(index, gap):
    with gzip.open(Path(__file__).with_name(f"corrected-{index}.json.gz"), "rt") as file:
        data = json.load(file)
    out = defaultdict(F)
    scale = data["scale"]
    check(scale > 0, "scale")
    for record in data["blocks"]:
        partial.block(*record, out)
    partial.add_rank(out, data["rank"])
    for g, c in out.items():
        gap[g] -= F(c, scale)
    check(all(len(g) <= 10 for g in gap), "degree")
    check(sum(c*tetra(g) for g, c in gap.items()) == 0, "zero at tetrahedron")
    size = sum(abs(c) for g, c in gap.items() if g)
    print(index, len(data["blocks"]), sum(len(H[0]) for key, rows, H, data_q in data["blocks"]),
          len(data["rank"]), len(gap), size, float(size), flush=True)
    check(size <= F(1, 10**7), "residual bound")


if __name__ == "__main__":
    arrays = targets()
    for i in map(int, sys.argv[1:]):
        check(0 <= i <= 10, "coefficient index")
        verify(i, arrays[i])
