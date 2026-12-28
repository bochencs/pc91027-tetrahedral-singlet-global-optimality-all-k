"""Independent positive moment sums and four-variable remainder enumeration."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import factorial, isqrt, prod

degree = [6,4,5,3]
grade = [d-2 for d in degree]
amplitude = [Q(".013"), Q(".039"), Q(".028"), Q(1,12)]
star = list(map(Q, [".013",".02223",".00241",".0741"]))
star_second = list(map(Q, [".0037",".0098",".00064",".0376"]))
first = list(map(Q, ["2.2","5.4",".52","8.4"]))
second = list(map(Q, [".13",".2",".041",".32"]))


@lru_cache(None)
def moment(d, shift=Q(0)):
    result = 0
    for p in range(15):
        rate = Q(1,3) - shift
        if p == 14:
            rate -= Q(".245") * Q(".64")**2
        value = (3*rate)**(-3)
        prefactor = Q(isqrt(value.numerator*10**64//value.denominator)+1,10**32)
        assert prefactor**2 >= value
        integral = prefactor * prod(range(1, d+4*p+2, 2)) / (2*rate)**(d//2+2*p)
        result += integral * (Q(".245")/484)**p / factorial(p)
    return result


def remainder(cut, indices, axis):
    """The first exceeded weighted degree fixes the terminal variable."""
    base = sum(grade[i] for i in indices)
    size = sum(degree[i] for i in indices)
    initial = len(indices)==1 and not axis
    norm = star if initial else amplitude
    result = 0
    for j, w in enumerate(grade):
        budgets = [range(1+(cut-base)//g) for g in grade[:j]]
        for prefix in product(*budgets):
            start = base+sum(x*g for x,g in zip(prefix,grade))
            if j and start>cut:
                continue
            p = max(0, 1+(cut-start)//w)
            powers = prefix+(p,)
            factor = prod(norm[i]**a/factorial(a) for i,a in enumerate(powers))
            phase = start+p*w
            assert phase>cut
            for h in range(max(j,2),4) if phase%2 else [None]:
                total = phase
                freq = size + 2*axis + sum(x*d for x,d in zip(powers,degree))
                scalar = factor
                used = [i for i,a in enumerate(powers) if a]
                if h is not None:
                    total += grade[h]
                    freq += degree[h]
                    scalar *= norm[h] / (1+p if h==j else 1)
                    used.append(h)
                if initial:
                    scalar *= min([1]+[star_second[i]/star[i] for i in used])
                assert freq%2==total%2==0
                result += scalar*moment(freq)/22**(total-2+axis)
    return result


if __name__ == '__main__':
    linear = sum(first[i]*remainder(4,[i],0) for i in range(4))
    quadratic = sum(second[i]*second[j]*remainder(4,[i,j],0)
                    for i,j in product(range(4),repeat=2))/2
    axis = Q(".183")*sum(second[i]*remainder(2,[i],1) for i in range(4))
    print("remainders", *(float(t) for t in [linear,quadratic,axis]))
    assert linear<Q(".229") and quadratic<Q(".333") and axis<Q(".142")
    for degree_index, maximum in zip([4,6,8,10,12],[37,400,5700,101000,2130000]):
        value = moment(degree_index)
        print("moment",degree_index,float(value))
        assert value<maximum
    for degree_index, maximum in zip([8,10],[15600,491000]):
        value = moment(degree_index,Q(".048"))
        print("moment+",degree_index,float(value))
        assert value<maximum
