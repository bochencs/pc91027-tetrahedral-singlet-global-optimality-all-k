"""Exact rational bounds for the Legendre expansion in HARMONIC.md."""
from fractions import Fraction as Q
from math import comb, factorial, isqrt, prod
from itertools import combinations_with_replacement
from functools import lru_cache

grades = (4,2,3,1)
degrees = (6,4,5,3)
magnitude = tuple(map(Q,['.013','.039','.028',Q(1,12)]))
at_star = tuple(map(Q,['.013','.02223','.00241','.0741']))
l2_star = tuple(map(Q,['.0037','.0098','.00064','.0376']))
linear = tuple(map(Q,['2.2','5.4','.52','8.4']))
root = tuple(map(Q,['.13','.2','.041','.32']))
cut = Q(1,22)


def sqrt_upper(u):
    scale = 10**10
    return Q(isqrt((u.numerator*scale**2)//u.denominator)+1, scale)


def harmonics():
    # Tail for each parity from degree 18 or 19 uses ratio 1/4.
    for start,limits in ((6,['.013','.13','2.2']),(7,['.00241','.0255','.52'])):
        totals = [Q(0)]*3
        for j in range(start,start+13,2):
            a = Q(2**j,j*comb(2*j,j))*Q('.64')**(j-start+2*(start-6))
            b = sqrt_upper(Q(39*j*(j+1),4*j+2))+sqrt_upper(Q(117,4*j+2))
            t = 23*sqrt_upper(Q(j*(j+1)*(3*j*j+3*j-2),8*(2*j+1)))
            tail = Q(4,3) if j == start+12 else 1
            totals = [v+tail*c for v,c in zip(totals,(a,a*b,a*t))]
        for total,limit in zip(totals,limits):
            assert total < Q(limit)
        print('harmonics',start,'<',' '.join(limits))
    assert Q(8,315)*sqrt_upper(Q(4,11))+Q('.0255') < root[2]
    assert Q(2,35)*sqrt_upper((3+2*Q(35,6)*Q('8.5'))/9) < root[1]
    for j in (3,4):
        t = 23*sqrt_upper(Q(j*(j+1)*(3*j*j+3*j-2),8*(2*j+1)))
        assert Q(2**j,j*comb(2*j,j))*t < linear[3 if j==3 else 1]


@lru_cache(None)
def bound(d,extra=False):
    assert d%2==0
    gamma = Q(245,1000)
    shift = Q(48,1000)*extra
    def gaussian(k,tail):
        rate = Q(1,3)-shift-gamma*Q('.64')**2*tail
        c = (Q('1.28') if extra else 1) if not tail else (Q('2.5') if extra else Q('1.74'))
        assert (3*rate)**(-3) <= c**2
        return c*prod(range(3,k+2,2))/(2*rate)**(k//2)
    return sum(gaussian(d+4*i,i==14)*(gamma*cut**2)**i/factorial(i) for i in range(15))
def remainders(g, s, initial=()):
    # Real part after s differentiations in imaginary variables.
    j = len(initial)
    if j == 4:
        return
    p = max(0, g // grades[j] + 1)
    for a in range(p):
        yield from remainders(g-a*grades[j], s, initial+(a,))
    powers = initial+(p,)+(0,)*(3-j)
    denom = prod(factorial(a) for a in powers)
    if (s+sum(powers[2:])) % 2 == 0:
        yield powers, denom
        return
    # The remaining sine costs one power of a remaining imaginary argument.
    for k in range(max(j,2),4):
        powers2 = list(powers)
        powers2[k] += 1
        yield powers2, denom*(1+p*(j==k))


def error(order, derivative, scalar, with_axis):
    value = Q(0)
    w = sum(grades[i] for i in derivative)
    s = sum(i >= 2 for i in derivative)
    d = sum(degrees[i] for i in derivative)
    for a, den in remainders(order-w, s):
        h = w + sum(i*j for i,j in zip(a, grades))
        y = d + sum(i*j for i,j in zip(a, degrees))
        assert h % 2 == 0 and h > order
        c = prod(m**power for m,power in zip(at_star if not with_axis and len(derivative)==1 else magnitude,a))
        if not with_axis and len(derivative)==1:
            c *= min([Q(1)] + [y/x for x,y,k in zip(at_star,l2_star,a) if k])
        value += scalar*c*cut**(h-2+with_axis)*bound(y+2*with_axis)/den
    return value


def main():
    f = sum(error(4,(i,),linear[i],0) for i in range(4))
    g = sum(error(4,(i,j),root[i]*root[j]*Q(1,1+(i==j)),0)
                         for i,j in combinations_with_replacement(range(4),2))
    a = sum(error(2,(i,),Q(183,1000)*root[i],1) for i in range(4))
    for name,value,limit in zip(('linear','quadratic','axis'),(f,g,a),('.229','.333','.142')):
        assert value < Q(limit)
        print(name,'<',limit)
    for d,upper in zip((4,6,8,10,12),(37,400,5700,101000,2130000)):
        assert bound(d) < upper
        print('moment',d,'<',upper)
    for d,upper in ((8,15600),(10,491000)):
        assert bound(d,True) < upper
        print('moment with extra exponential',d,'<',upper)
    n = cut**(-2)
    assert 200*n**4*22 < Q('.002')*sum((Q('.082')*n)**k/factorial(k) for k in range(100))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    harmonics()
    main()
