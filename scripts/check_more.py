"""Exact sixteen- and twenty-spin verification using only the Python standard library."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from fractions import Fraction as F
from math import comb, factorial, prod
from pathlib import Path
import gzip
import json
import sys


N = int(sys.argv[1])
M = N//2


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def edges(pairs):
    return tuple(sorted((i, j) if i < j else (j, i) for i, j in pairs if i != j))


def vertices(g):
    return 1 + max((i for e in g for i in e), default=-1)


def ordering(a, cells):
    # Try the next vertex within its color class. Order remaining cells
    # by their multiplicities of edges to that vertex.
    if not cells:
        return ()
    best = None
    for i in cells[0]:
        blocks = []
        row = []
        for cell in cells:
            parts = defaultdict(list)
            for j in cell:
                if i != j:
                    parts[a[i][j]].append(j)
            for multiplicity in sorted(parts, reverse=True):
                block = parts[multiplicity]
                blocks.append(block)
                row.extend([multiplicity]*len(block))
        prefix = tuple(row)
        if best is not None and prefix < best[:len(prefix)]:
            continue
        candidate = prefix + ordering(a, blocks)
        if best is None or candidate > best:
            best = candidate
    return best


@lru_cache(160000)
def canonical(g):
    if not g:
        return ()
    degree = Counter(sum(g, ()))
    a = [[0]*vertices(g) for _ in range(vertices(g))]
    for i, j in g:
        a[i][j] += 1
        a[j][i] += 1
    colors = defaultdict(list)
    for i, d in degree.items():
        colors[d].append(i)
    row = ordering(a, [colors[d] for d in sorted(colors, reverse=True)])
    return tuple(e for e, count in zip(combinations(range(len(degree)), 2), row)
                 for _ in range(count))


@lru_cache(240000)
def moment(g):
    if 1 in Counter(sum(g, ())).values():
        return None
    return canonical(g)


def add(out, g, c):
    label = moment(edges(g))
    if label is not None:
        out[label] += c


def positive(packed, n):
    check(len(packed) == n*(n+1)//2 and n > 0, "matrix size")
    a = [packed[i*(i+1)//2:(i+1)*(i+2)//2] for i in range(n)]
    # Fraction-free symmetric elimination. Each pivot is a leading determinant.
    prev = 1
    for k in range(n):
        pivot = a[k][k]
        check(pivot > 0, "nonpositive pivot")
        for i in range(k+1, n):
            for j in range(k+1, i+1):
                num = a[i][j]*pivot - a[i][k]*a[j][k]
                a[i][j], remainder = divmod(num, prev)
                check(remainder == 0, "nonintegral Bareiss quotient")
        prev = pivot


def pair_rules(t, h):
    # Terms of the projected label inner product. Each tuple specifies
    # the shared or independent labels in the two arguments.
    if t == 3:
        yield (0, 1, 2), (0, 1, 2), F(1)
    elif t == 0:
        yield (), (), F(1)
    elif t == 1:
        yield (0,), (0,), F(1)
        yield (0,), (1,), F(-1)
    else:
        check(t == 2 and h in (-1, 1), "label projection")
        a = F(N, 2*(N-1))
        b = F(-(1+h), 2*(N-1))
        c = F(2*(N-1), N-1-h)
        yield (0, 1), (0, 1), a
        yield (0, 1), (1, 0), h*a
        yield (0, 0), (0, 0), b

        def average(i, j):
            return [((i, j), a), ((j, i), h*a), ((i, i), b)]

        for left, x in average(0, 1):
            for right, y in average(0, 2):
                yield left, right, -c*x*y
            if h == 1:
                for right, y in average(2, 3):
                    yield left, right, (c-1)*x*y


def block(key, rows, lift, data, total):
    k, t, h = key
    n = len(rows)
    rank = len(lift[0])
    positive(data, rank)
    check(len(lift) == n and all(len(row) == rank for row in lift), "lift")
    sparse = [[(i, val) for i, val in enumerate(row) if val] for row in lift]
    packed = []
    for i, row in enumerate(sparse):
        for col in sparse[:i+1]:
            packed.append(sum(u*v*data[max(a,b)*(max(a,b)+1)//2+min(a,b)]
                              for a, u in row for b, v in col))
    check(k in (0, 1, 2) and all(len(marks) == k for _, marks in rows), "tensor rank")
    width = max(max(vertices(g), max(marks, default=-1)+1) for g, marks in rows)

    def transform(q, start):
        def f(i):
            return q[i] if i < t else start+i
        return [(tuple((f(i), f(j)) for i, j in g), tuple(f(i) for i in marks))
                for g, marks in rows]

    denom = {16:1575, 20:3249}[N]
    out = defaultdict(int)
    for left, right, coeff in pair_rules(t, h):
        if not coeff:
            continue
        factor = coeff*denom
        check(factor.denominator == 1, "projection denominator")
        lhs = transform(left, 4)
        rhs = transform(right, 4+width)
        for i, (g, x) in enumerate(lhs):
            for j in range(i+1):
                b, y = rhs[j]
                v = g+b
                c = factor.numerator*packed[i*(i+1)//2+j]*(1 if i == j else 2)
                if k == 0:
                    add(out, v, c)
                elif k == 1:
                    add(out, v+((x[0], y[0]),), c)
                else:
                    add(out, v+((x[0], y[0]), (x[1], y[1])), 3*c)
                    add(out, v+((x[0], y[1]), (x[1], y[0])), 3*c)
                    add(out, v+(x, y), -2*c)
    for g, num in out.items():
        total[g] += F(num, denom)


def graphs():
    level = {()}
    for d in range(M+1):
        children = set()
        for g in level:
            count = Counter(sum(g, ()))
            leaves = sum(r == 1 for r in count.values())
            if not leaves:
                yield g
            if d == M or leaves > 2*(M-d):
                continue
            n = vertices(g)
            for u, v in combinations(range(n+2), 2):
                if v == n+1 and u < n:
                    continue
                children.add(canonical(edges(g+((u, v),))))
        level = children


def automorphisms(g):
    counts = Counter(g)
    degree = Counter(sum(g, ()))
    p = []

    def extend():
        i = len(p)
        if i == len(degree):
            return 1
        number = 0
        for v in degree:
            if v in p or degree[v] != degree[i]:
                continue
            if any(counts[j, i] != counts[min(u, v), max(u, v)] for j, u in enumerate(p)):
                continue
            p.append(v)
            number += extend()
            p.pop()
        return number

    return extend()


@lru_cache(None)
def graph_factor(degrees):
    d = sum(degrees)//2
    a = [F(1)]
    for j in range(1, M-d+1):
        a.append(-F(N, 2*j)*sum(a[j-h]*prod(range(1, 2*h, 2)) for h in range(1, j+1)))
    for r in degrees:
        f = [-F(N*factorial(r+2*h-1), 2**h*factorial(h)) for h in range(len(a))]
        a = [sum(f[j]*a[h-j] for j in range(h+1)) for h in range(len(a))]
    return sum(coef*(-1)**(d+j)*prod(range(1, N-2*(d+j), 2))
               for j, coef in enumerate(a))/prod(range(1, N, 2))


def objective():
    out = defaultdict(F)
    for g in graphs():
        degrees = tuple(sorted(Counter(sum(g, ())).values()))
        factor = automorphisms(g)*prod(factorial(v) for v in Counter(g).values())
        out[g] = graph_factor(degrees)/factor
    k = N//4
    fk = sum(comb(k, j)**2*comb(2*j, j) for j in range(k+1))
    target = F(4, 3)**M*factorial(k)**2*fk/prod(range(1, N, 2))
    print(N, "sites", len(out), "graphs", "target", target, flush=True)
    out[()] -= target + F(1, 900)
    add(out, ((0, 1),)*2, -F(1, 300))
    add(out, ((0, 1),)*3, F(1, 100))
    return out


def add_rank(out, records):
    signed = [(p, (-1)**sum(i > j for i, j in combinations(p, 2)))
              for p in permutations(range(4))]
    for c, graph, left, right in records:
        check(len(left) == len(right) == 4, "minor size")
        g = edges(graph)
        for p, sign in signed:
            add(out, g+tuple((left[i], right[j]) for i, j in enumerate(p)), c*sign)


def tetra(g):
    # Use 3g_ab = 4 times the equality indicator minus 1.
    n = vertices(g)
    totals = {tuple(range(n)): 1}
    for a, b in g:
        nxt = defaultdict(int)
        for state, coeff in totals.items():
            nxt[state] -= coeff
            smaller, larger = sorted((state[a], state[b]))
            merged = tuple(smaller if x == larger else x for x in state)
            nxt[merged] += 4*coeff
        totals = nxt
    return sum(F(c, 4**(n-len(set(state)))) for state, c in totals.items()) / 3**len(g)


def residual(data):
    scale = data["scale"]
    check(scale > 0, "scale")
    out = defaultdict(F)
    count = 0
    for key, rows, lift, packed in data["blocks"]:
        block(key, rows, lift, packed, out)
        count += len(lift[0])
    print(len(data["blocks"]), "positive blocks,", count, "positive pivots", flush=True)
    add_rank(out, data["rank"])
    print(len(data["rank"]), "rank minors", flush=True)
    gap = objective()
    for g, coeff in out.items():
        gap[g] -= F(coeff, scale)
    return {g: c for g, c in gap.items() if c}


def main():
    check(N in (16, 20), "site count")
    with gzip.open(Path(__file__).with_name(f"n{N}.json.gz"), "rt") as file:
        gap = residual(json.load(file))
    print("residual terms", len(gap), flush=True)
    check(all(len(g) <= M for g in gap), "degree")
    check(sum(c*tetra(g) for g, c in gap.items()) == 0, "tetrahedral constant")
    size = sum(abs(c) for g, c in gap.items() if g)
    print("residual l1 norm", size)
    check(size <= F(1, 10**8), "residual too large")
    print("Exact certificate verified.")


if __name__ == "__main__":
    main()
