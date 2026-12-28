"""Independent exact checks for the finite spin range in BAND §§3–6."""

from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial, isqrt, prod

unit = 10**18


def upper_root(value):
    root = isqrt(value.numerator * unit**2 // value.denominator)
    return F(root + 1, unit)


def round_up(value):
    return F(-(-value.numerator * unit // value.denominator), unit)


def angular_coefficients():
    # Multiply the actual four axial factors in each new spin quartet.
    # Gaussian contraction leaves odd-factorial moments in even coordinates.
    odd = [prod(range(1, 2*i, 2)) for i in range(11)]
    terms = {(0, 0, 0): 1}
    for k in range(1, 121):
        for sx, sy in ((1,1),(-1,1),(1,-1),(-1,-1)):
            nxt = defaultdict(int, terms)
            for (i,j,h), scale in terms.items():
                if i+j+h < 20:
                    nxt[i+1,j,h] += sx * scale
                    nxt[i,j+1,h] += sy * scale
                    nxt[i,j,h+1] += sx * sy * scale
            terms = nxt
        if k < 7:
            continue
        values = [0]*11
        for (i,j,h), scale in terms.items():
            if (i | j | h) & 1:
                continue
            values[(i+j+h)//2] += scale * odd[i//2]*odd[j//2]*odd[h//2]
        prefix = sum(F(v, (-3)**j*prod(range(4*k-2*j+1,4*k,2))) for j,v in enumerate(values))
        # Direct three-color matching multiplicities for the full tetrahedron.
        exact = sum((comb(k,i)*comb(k-i,j))**2 for i in range(k+1) for j in range(k-i+1))
        yield 4*k, F(4,3)**(2*k)*factorial(k)**2*exact/prod(range(1,4*k,2))-prefix


def coefficient_bounds(n):
    top = min(32, n//2)
    maxima = [F(0)]*(top+1)
    for r in range(1,n//2+1):
        neg = [comb(r,i)*(r-n)**i for i in range(min(r, 2*top)+1)]
        pos = [comb(n-r,i)*r**i for i in range(2*top+1)]
        for j in range(11,top+1):
            numerator = sum(neg[i]*pos[2*j-i] for i in range(min(r,2*j)+1))
            maxima[j] = max(maxima[j],F(abs(numerator),(r*(n-r))**j))
    return {j:(maxima[j]*q[j] if j<=top else (n//2+1)*(2*j+1)) for j in range(11,n//2+1)}


def angular_integral(s, coefficients):
    # Integrate powers of a+b t² by parts, without expanding the polynomial.
    value = tetra_tail
    moment = F(1)
    endpoint = F(1,3)+2*s
    for j in range(1, min(32,n//2)+1):
        moment = (endpoint**j+2*j*(F(1,3)-s)*moment)/(2*j+1)
        if j >= 11:
            value += coefficients[j]*moment
    if n//2 >= 33:
        value += (n//2+1)*endpoint**33*(67-65*endpoint)/(1-endpoint)**2
    return value


def chord_integral(j):
    h = F(".013")
    low = F(1,3)
    high = low+h
    return (high*(high**j-low**j)/j-(high**(j+1)-low**(j+1))/(j+1))/h**2


def contour_constants(n):
    radius2 = F(66,n)
    radius = upper_root(radius2)-F(1,unit)
    base = 1+F(".346")*radius2
    common = base**(n//2)*sum(q[j]/radius2**j for j in range(11,24))
    quotients = [F(0), F(0)]
    for weight, cosine, factor in [(3,"0","0"),(1,".7071",".5"),(1,".866",".867"),(1,".9659","1")]:
        x = radius2*F(factor)
        v = F(".32")*n*max(0,2*radius*F(cosine)-F(".68")*radius2)**2/(12*base**2)
        attenuation = 1/sum(v**i/factorial(i) for i in range(15))
        squares = {}
        for l in range(2,25):
            # Start with the leading logarithm coefficient and bound the
            # series remainder after 96 terms by geometric ratio 3/4.
            term = total = F(2**l,l*comb(2*l,l))
            for j in range(1,97):
                ratio = x*(l+2*j-2)*(l+2*j-1)/(2*j*(2*l+2*j+1))
                term = round_up(term*ratio)
                total += term
            squares[l] = round_up(radius2**l*(total+3*term)**2)
        high = range(6,25)
        norm = upper_root(F(45,28)*squares[3]+F(175,12)*squares[4]+F(1,10**7)+sum(
            F(729*l*(l+1)*(3*l*l+3*l-2),800*(2*l+1))*squares[l] for l in high))
        for i,(D,delta) in enumerate(((F(1),F(0)), (F(0),F(1)))):
            d0 = D+delta/12
            d = F(".57")*d0
            second = (F(3,10)*delta*squares[2]
                      + (F(25,84)*delta+F(45,8)*F(".013")*d)*squares[3]
                      + (D/3+F(35,27)*d)*squares[4]
                      + F(4,11)*(D+delta)*squares[5]
                      + d0*(F(1,10**7)+sum(F(3*l,2)*squares[l] for l in high)))
            quotients[i] += common*weight*attenuation*(n*norm*d+n*n*second/2)/6
    return n*quotients[0],quotients[1]


assert F(".718")*(1+F(24*25,4*96**2)) < F(".75")
# For the Legendre tail, each displayed majorant after multiplication by 5
# lies below 10 l³, and the ratio from degree 25 onward is decreasing.
assert 10*25**3*F(".31")**25/(1-F(".31")*F(26,25)**3)<F(1,10**7)
assert F(1,3)+F(".012")<F(".346")
bound = [F(0)]*8
count = 0
for n,tetra_tail in angular_coefficients():
    q = {j:F((2*j+1)*comb(2*j,j)*comb(n-2*j,n//2-j),comb(n,n//2)*comb(n//2,j)) for j in range(11,n//2+1)}
    coefficients = coefficient_bounds(n)
    s = upper_root(F(16,15*n))
    intercept = angular_integral(F(0),coefficients)
    slope = (angular_integral(s,coefficients)-intercept)/(6*s*s)
    assert slope<F(".449") and intercept<(F(".449")-slope)*F(".0006")
    beta = (F("1.86")-F(11,n-3))/(n-1)-F(".0002")
    val = angular_integral(F(".01"),coefficients)
    d = val/beta
    delta = val/F(".449")
    if n<=88:
        cost = F("1.15")/beta *sum(j*c*(F(1,3**j)+F(2*(2*j-1),3)*chord_integral(j)) for j,c in coefficients.items())
        assert d<F(".00285") and delta<F(".00024") and 0<beta<F(".1") and cost<1
        bound[:3] = map(max,bound[:3],[d,delta,cost])
    else:
        assert d<F(".021") and delta<F(".0002") and n*beta>F("1.72")
        high = [(j,c) for j,c in coefficients.items() if j>=24]
        assert 2*sum(c*F(".346")**j for j,c in high)<F(1,10**9)
        cost = sum(j*c*(F(1,3**j)+F(2*j-1,3)*F(".346")**(j-1)) for j,c in high)
        assert cost<F(3,10**6)
        d_cost,delta_cost = contour_constants(n)
        assert d_cost<F("1.6") and delta_cost<F(".4")
        bound[3:] = map(max,bound[3:],[d,delta,cost,d_cost,delta_cost])
    count += 1
assert count == 114
print("verified sizes",count)
print("small maxima for D, variance, chord",*[float(x) for x in bound[:3]])
print("large maxima for D, variance, late chord, contour D, contour variance",*[float(x) for x in bound[3:]])
