"""Exact twelve-spin verification using only the Python standard library."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, permutations
from fractions import Fraction as F
from math import factorial, prod
from pathlib import Path
import gzip
import json


N = 12
TARGET = F(507904, 280665)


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
    if t == 0:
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

    denom = 605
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


def parts(d, limit=N):
    if d == 0:
        yield ()
    for j in range(min(d, limit), 1, -1):
        for q in parts(d-j, j):
            yield (j,)+q


def weight(q, degree):
    numerator = (-N)**len(q)*(-1)**(degree//2)*prod(range(1, N-degree, 2))
    denominator = prod(q)*prod(factorial(j) for j in Counter(q).values())*prod(range(1, N, 2))
    return F(numerator, denominator)


@lru_cache(None)
def pairings(labels):
    if not labels:
        return ((),)
    return tuple(((labels[0], labels[j]),)+rest
                 for j in range(1, len(labels))
                 for rest in pairings(labels[1:j]+labels[j+1:]))


def copies(q, first):
    return tuple(first+i for i, d in enumerate(q) for _ in range(d))


def objective():
    out = defaultdict(F)
    for d in range(0, N+1, 2):
        for q in parts(d):
            w = weight(q, d)
            for g, count in Counter(edges(p) for p in pairings(copies(q, 0))).items():
                add(out, g, count*w)
    out[()] -= TARGET + F(1, 9000)
    add(out, ((0, 1),)*2, -F(1, 3000))
    add(out, ((0, 1),)*3, F(1, 1000))
    return out


@lru_cache(None)
def derivative(a, b, offset):
    terms = defaultdict(F)
    for d in range(2, N+1, 2):
        for r in range(1, d+1):
            for q in parts(d-r):
                w = -N*weight(q, d)
                for i, j, sign in ((a, b, 1), (b, a, -1)):
                    labels = (i,) + (0,)*(r-1) + copies(q, offset)
                    for g, count in Counter(edges((*p, (0, j))) for p in pairings(labels)).items():
                        terms[g] += w*count*sign
    return [(g, w) for g, w in terms.items() if w]


def add_stationary(out, records):
    offset = max(max(vertices(g), a+1, b+1) for _, a, b, g in records)
    for c, a, b, g in records:
        for q, w in derivative(a, b, offset):
            add(out, edges(g)+q, c*w)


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
    add_stationary(out, data["stat"])
    print(len(data["rank"]), "rank minors,", len(data["stat"]), "stationary equations", flush=True)
    gap = objective()
    for g, coeff in out.items():
        gap[g] -= F(coeff, scale)
    return {g: c for g, c in gap.items() if c}


def main():
    with gzip.open(Path(__file__).with_name("certificate.json.gz"), "rt") as file:
        gap = residual(json.load(file))
    print("residual terms", len(gap), flush=True)
    check(all(len(g) <= 9 for g in gap), "degree")
    check(sum(c*tetra(g) for g, c in gap.items()) == 0, "tetrahedral constant")
    size = sum(abs(c) for g, c in gap.items() if g)
    print("residual l1 norm", size)
    check(size <= F(1, 10**8), "residual too large")
    print("Exact twelve-spin certificate verified.")


if __name__ == "__main__":
    main()
