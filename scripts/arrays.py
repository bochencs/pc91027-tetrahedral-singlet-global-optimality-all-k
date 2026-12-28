"""Compare BAND graph targets to direct spin integrals for three balanced laws."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, prod
from pathlib import Path
import sys

source = Path(__file__).resolve().parent
sys.path.insert(0, str(source))
sys.argv = [str(source / 'check_band.py'), '0']
from check_band import targets

# Four sign choices on a rectangular box. A coordinate character at i
# is X_i, Y_i or X_i Y_i for independent uniform signs X_i,Y_i.
def flow_moment(graph, lengths):
    if not graph:
        return F(1)
    count = 1 + max(max(e) for e in graph)
    components = list(range(count))
    forest, chords = [], []
    for u,v in graph:
        a,b = components[u],components[v]
        if a == b:
            chords.append((u,v))
        else:
            forest.append((u,v))
            components = [a if c == b else c for c in components]
    # Peel forest leaves once. The chord labels determine the edge
    # labels on this tree by the parity constraint at each vertex.
    order = []
    while forest:
        degree = [0]*count
        for u,v in forest:
            degree[u]+=1
            degree[v]+=1
        leaf = degree.index(1)
        edge = next(e for e in forest if leaf in e)
        order.append((leaf,sum(edge)-leaf))
        forest.remove(edge)
    total = 0
    for colors in product((1,2,3),repeat=len(chords)):
        residue = [0]*count
        weight = 1
        for (u,v),k in zip(chords,colors,strict=True):
            residue[u] ^= k
            residue[v] ^= k
            weight *= lengths[k-1]
        for u,v in order:
            k = residue[u]
            if not k:
                break
            residue[v] ^= k
            weight *= lengths[k-1]
        else:
            total += weight
    return F(total,sum(lengths)**len(graph))


def angular_parts(lengths):
    # Multiply all four linear factors in the three formal variables.
    zero = (0,0,0)
    factors = {zero:1}
    for signs in ((1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)):
        terms = defaultdict(int, factors)
        for powers,c in factors.items():
            for i,s in enumerate(signs):
                exponents = list(powers)
                exponents[i]+=1
                terms[tuple(exponents)] += s*c
        factors = {p:c for p,c in terms.items() if c}
    del factors[zero]
    # Binomial powers of the nonconstant part, then integrate.
    table = []
    terms = {zero:1}
    for r in range(11):
        integral = [F(0)]*11
        higher = defaultdict(int)
        for powers,c in terms.items():
            if all(p%2==0 for p in powers):
                j = sum(powers)//2
                weight = prod(l**(p//2)*prod(range(1,p,2)) for l,p in zip(lengths,powers,strict=True))
                integral[j] += F(c*weight, sum(lengths)**j * prod(range(1,2*j+2,2)))
            for delta,v in factors.items():
                if sum(powers)+sum(delta)<=20:
                    higher[tuple(a+b for a,b in zip(powers,delta,strict=True))] += c*v
        terms = higher
        table.append(integral)
    return table


def projection(table,n):
    return sum((-1)**j * F(prod(range(1,2*j+2,2)),prod(range(n-2*j+1,n,2)))
               * sum(comb(n//4,r)*row[j] for r,row in enumerate(table)) for j in range(11))


def evaluate(arrays,lengths):
    graphs = list(arrays[0])
    if any(set(arr) != set(graphs) for arr in arrays):
        raise ValueError("different graph bases")
    moments = {g:flow_moment(g,lengths) for g in graphs}
    coeff = [sum(v*moments[g] for g,v in row.items()) for row in arrays]
    # Independent law for two sites, including equal spins.
    dots = [F(1)] + [F(2*l,sum(lengths))-1 for l in lengths]
    D = sum((1-x)*(x+F(1,3))**2 for x in dots)/4
    delta = sum(F(l,sum(lengths))**2 for l in lengths)-F(1,3)
    table = angular_parts(lengths)
    star = angular_parts((1,1,1))
    for n in range(28,481,4):
        weights = [1]
        # Multiply factors Q after substituting t=(n-28)/(480-n)
        # and clearing the denominator before coefficient extraction.
        for root in range(1,20,2):
            x,y = (28-root)*(480-n), (480-root)*(n-28)
            weights = [x*a+y*b for a,b in zip(weights+[0],[0]+weights,strict=True)]
        got = sum(c*w for c,w in zip(coeff,weights,strict=True))/sum(weights)
        expected = projection(table,n)-projection(star,n)-(F(93,50)-F(11,n-3))*D/(n-1)-F(9,20)*delta
        if got!=expected:
            raise ArithmeticError((n,lengths,got-expected))
    print(lengths, len(graphs), "graph moments, all 114 comparisons exact",flush=True)


if __name__ == "__main__":
    common = targets()
    for lengths in ((5,3,2),(7,1,1),(1,2,0)):
        evaluate(common,lengths)

