"""Exact checks independent of the graph certificate for twenty-four spins."""
from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial, prod


def odd(a):
    return prod(range(1, a+1, 2))


# Tetrahedron coordinates sqrt(3) u_a are sign triples of product one.
poly = {(0, 0, 0): 1}
for sx in (-1, 1):
    for sy in (-1, 1):
        for _ in range(6):
            new = defaultdict(int, poly)
            for (i, j, k), c in poly.items():
                new[i+1, j, k] += c*sx
                new[i, j+1, k] += c*sy
                new[i, j, k+1] += c*sx*sy
            poly = new
total = [F(0)]*13
for (i,j,k), c in poly.items():
    if i%2 or j%2 or k%2:
        continue
    d = (i+j+k)//2
    total[d] += F((-1)**d*odd(23-2*d)*c*odd(i-1)*odd(j-1)*odd(k-1),
                  odd(23)*3**d)
tail = total[11]+total[12]
probability = sum(total)*odd(23)/(2**12*factorial(13))
print("tail, p", tail, probability)
assert tail == F(27882593,3952023264189) < F(".0000071")
assert probability == F(12004352,531972441)
assert F(5,96)-15552*F(1,10**9) >= F(".052")

for r in range(1, 13):
    a = F(r,24-r)
    x,y = [sum((-1)**l*comb(r,l)*comb(24-r, 2*j-l)*a**(j-l) for l in range(r+1))
           for j in (11,12)]
    assert -14 <= x <= 10 and F(-22,25)<= y <= 1
    assert (25*y+22)/4+F("3.7")>x


def envelope(s):
    def moment(j):
        return sum(comb(j,l)*(F(1,3)-s)**(j-l)*(3*s)**l/(2*l+1)
                   for l in range(j+1))
    return F("3.7")*moment(11)+22*moment(12)+F(10,4**11)+F(".0000071")


u0 = envelope(F(0))
assert u0 < F(".000072")
for s, cap, slope in [(".211",".046",".18"),(".008",".000074",".006")]:
    v = envelope(F(s))
    print("s, envelope, slope",s,float(v),float((v-u0)/(6*F(s)**2)))
    assert v < F(cap) and (v-u0)/(6*F(s)**2) < F(slope)
assert F(16,60)<6*F(".211")**2
assert F(".000072")/(F(".45")-F(".18")) < F(".000267") < 6*F(".008")**2
d, delta = F(".0014"), F(".00017")
assert F(".000072") < min(d*F(".052"), delta*(F(".45")-F(".006")))
S = 24**2*F(27,64)*d
assert S == F(".3402") < 6*F(".081")
assert F("1.6")/F(".36")*S/2+F(9*24,16)*F(".011")<1
assert F(".011")**2 > 2*delta/3
old = None
for t,c,r in [(".4",".60","2.25"),(".057",".342","1.039"),(".027",".245",".924")]:
    t,c,r = F(t),F(c),F(r)
    if old is not None:
        assert t >= 18*old
        assert F(".01304")**2>delta
        spare = c - 3*(F(".01304")+old)
        assert spare>0 and spare**2>F(9,16)*48*old
    exact = F("2.25")/((1-t)**2+(1-c)*(2-t))
    print("t,c,V/D", t,c,float(exact))
    assert r >= exact
    old = r*d
assert F(".01304")+old<F(".015")
assert F(".977")**2<1-3*F(".015") and 3/(1+F(".977"))**2 < F(".8")
assert r+F("1.6")*r*r*d < F(".94")
bound = sum(F(j*c,3**j)*(1+(2*j-1)*F("1.033")**(j-1)) for j,c in [(11,14),(12,25)])
print("Taylor ratio",float(bound))
assert bound < F(".046")
assert F(".052")-F(".94")*F(".046") > F(".008")
assert F(".45")-F("1.6")*F(".046") > F(".37")
