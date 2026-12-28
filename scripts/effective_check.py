"""Independent rational remainder and Wick counts for the large-k argument."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod

degrees = [6, 4, 7, 5, 3]
weights = [d-2 for d in degrees]
amplitude = [Q('.064'), Q('.096'), Q('.055'), Q(1,15), Q(1,12)]
first = [17, 16, 18, 17, 15]
l2 = list(map(Q, ['2.3', '.57', '2.1', '.46', '.32']))


def remainder(cut, indices, axis):
    """Sum over the first variable at which the Taylor budget is exceeded."""
    grade = sum(weights[j] for j in indices)
    degree = sum(degrees[j] for j in indices)
    cost = 0
    for j, weight in enumerate(weights):
        choices = [range(1+(cut-grade)//w) for w in weights[:j]]
        for powers in product(*choices):
            start = grade+sum(i*w for i,w in zip(powers,weights))
            if j and start>cut:
                continue
            p = max(0,1+(cut-start)//weight)
            final = start+p*weight
            d = degree+p*degrees[j]+sum(i*w for i,w in zip(powers,degrees))
            assert final>cut
            term = prod(amplitude[i]**a/factorial(a) for i,a in enumerate(powers+(p,)))
            sine = final % 2
            suffix = range(max(2,j),5) if sine else [None]
            for extra in suffix:
                freq = d+2*axis
                shift = final+axis-2
                scalar = term
                if extra is not None:
                    freq += degrees[extra]
                    shift += weights[extra]
                    scalar *= amplitude[extra] / (1+p if extra == j else 1)
                assert freq % 2 == 0 and shift>=0
                moment = Q(109,100)*prod(range(3,freq+2,2))*Q(100,63)**(freq//2)
                cost += scalar*moment/48**shift
    return cost


def wick(groups, forbidden_loops):
    """Enumerate pairings on labelled slots first, suppressing only zero traces."""
    counts = Counter()
    slots = tuple(i for i,d in enumerate(groups) for _ in range(d))
    def pair(rem, edges):
        if not rem:
            counts[tuple(sorted(edges))] += 1
            return
        i = rem[0]
        for pos,j in enumerate(rem[1:],1):
            if i==j and i in forbidden_loops:
                continue
            pair(rem[1:pos]+rem[pos+1:], edges+((i,j),))
    pair(slots,())
    return counts


if __name__ == '__main__':
    linear = sum(first[i]*remainder(4,[i],0) for i in range(5))
    quadratic = sum(l2[i]*l2[j]*remainder(4,[i,j],0) for i,j in product(range(5),repeat=2))/2
    axis = Q('.183')*sum(l2[i]*remainder(2,[i],1) for i in range(5))
    print('costs', *(float(a) for a in [linear,quadratic,axis]))
    assert linear < Q('.599') and quadratic < Q('.149') and axis < Q('.069')
    for degrees_in, zero, expected in [
        ((2,2), {0,1}, [2]), ((2,4), {0}, [12]), ((3,3),{0,1},[6]),
        ((2,3,3),{0,1,2},[36]), ((4,4),set(),[9,24,72]),
        ((3,5),{0},[60]), ((4,3,3),{1,2},[18,216,216]),
        ((3,3,3,3),{0,1,2,3}, [36]*3+[324]*6+[1296]),
    ]:
        counts = wick(degrees_in,zero)
        print(degrees_in, sorted(counts.values()))
        assert sorted(counts.values()) == expected
