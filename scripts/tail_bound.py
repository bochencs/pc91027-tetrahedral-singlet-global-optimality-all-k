from math import comb, prod, factorial, isqrt
from fractions import Fraction as F
from functools import lru_cache

def q(n,j):
    return F(prod(range(1, 2*j+2, 2)),prod(range(n-2*j+1,n,2)))

@lru_cache(None)
def tetra_factor(a,b):
    # Angular mean of (x*y*z)^(2a) times (1 - 4(x^2y^2 + y^2z^2 + z^2x^2))^b.
    total=F()
    for i in range(b+1):
        for j in range(b-i+1):
            for l in range(b-i-j+1):
                coeff=comb(b,i)*comb(b-i,j)*comb(b-i-j,l)*(-4)**(i+j+l)
                row=(a+i+l,a+j+i,a+l+j)
                total+=F(coeff*prod(prod(range(1,2*r,2))for r in row),prod(range(1,2*sum(row)+2,2)))
    return total

def tetra_tail(n):
    k=n//4
    value=F(4,3)**(2*k)*factorial(k)**2/prod(range(1,n,2))*sum(comb(k,a)**2*comb(2*a,a)for a in range(k+1))
    for j in range(11):
        for a in range(j//3+1):
            for b in range((j-3*a)//2+1):
                c=j-3*a-2*b
                if c+2*a+b>k:continue
                ways=comb(k,2*a)*comb(k-2*a,b)*comb(k-2*a-b,c)
                value-=q(n,j)*ways*F(-64,27)**a*F(1,9)**b*F(2,3)**c*tetra_factor(a,b)
    return value

def maxima(n):
    limit=min(32,n//2)
    best=[F(0)]*(limit+1)
    for r in range(1,n//2+1):
        x,y=1,0
        # The two-value product is rescaled by sqrt(r*(n-r)).
        for i in range(1,2*limit):
            x,(y,rem)=y,divmod((n-2*r)*i*y-(n-i+1)*r*(n-r)*x,i+1)
            if rem:
                raise ArithmeticError("nonintegral recurrence")
            if i%2:
                j=(i+1)//2
                best[j]=max(best[j], F(abs(y),(r*(n-r))**j))
    return [q(n,j)*best[j] if j<=limit else F((n//2+1)*(2*j+1)) for j in range(n//2+1)]

def f(s,j):
    return sum(comb(j,l)*(F(1,3)-s)**(j-l)*(3*s)**l/(2*l+1) for l in range(j+1))
def U(s,C,T):
    val=T+sum(C[j]*f(s,j) for j in range(11,min(32,len(C)-1)+1))
    a=F(1,3)+2*s
    if len(C)>33: val+=len(C)*a**33*(F(67)/(1-a)+2*a/(1-a)**2)
    return val
def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def ceiling(x,scale=10**15):
    return F(-(-x.numerator*scale//x.denominator),scale)


def sqrt_upper(x):
    return F(1+isqrt(10**24*x.numerator//x.denominator),10**12)


def legendre_square(j,u,x):
    # Bound the positive beta integral by 120 terms plus a geometric tail.
    term=total=F(1)
    for i in range(1,121):
        term=ceiling(term*x*(j+2*i-2)*(j+2*i-1)/(2*i*(2*j+2*i+1)))
        total+=term
    total+=3*term
    return ceiling(F(4**j,j*j*comb(2*j,j)**2)*u**j*total**2)


def contour(n):
    u=F(66,n)
    radius=sqrt_upper(u)-F(1,10**12)
    check(u<=F(".718"),"radius")
    W=(1+F(".346")*u)**(n//2)*sum(q(n,j)/u**j for j in range(11,24))
    D_cost=variance_cost=0
    sectors=[(3,"0","0"),(1,".7071",".5"),(1,".866",".867"),(1,".9659","1")]
    for weight,cosine,factor in sectors:
        c=max(F(0),2*radius*F(cosine)-F(".68")*u)
        x=n*F(".32")*c*c/(12*(1+F(".346")*u)**2)
        attenuation=ceiling(1/sum(x**i/factorial(i) for i in range(21)))
        A={j:legendre_square(j,u,u*F(factor)) for j in range(2,25)}
        invariant=F(45,28)*A[3]+F(175,12)*A[4]
        invariant+=sum(A[j]*F(729*j*(j+1)*(3*j*j+3*j-2),800*(2*j+1)) for j in range(6,25))
        invariant=sqrt_upper(invariant+F(1,10**7))
        cross=F("1.5")*sum(j*A[j] for j in range(6,25))+F(1,10**7)
        # d <= .57(D+Delta/12), d^2 <= .013 d
        shared=F(".57")*(n*invariant+n*n*F(1,2)*(
            F(5,14)*F("15.75")*F(".013")*A[3]+F(35,27)*A[4]))
        shared+=n*n*F(1,2)*cross
        direct=n*n*F(1,2)
        D_cost+=W*weight*attenuation*(shared+direct*(A[4]/3+F(4,11)*A[5]))/6
        variance_cost+=W*weight*attenuation*(shared/12+direct*(F(".3")*A[2]+F(25,84)*A[3]+F(4,11)*A[5]))/6
    return n*D_cost,variance_cost


def verify(n):
    C=maxima(n)
    T=tetra_tail(n)
    coef=(F("1.86")-F(11,n-3))/(n-1)-F(".0002")
    s0=sqrt_upper(F(32,30*n))
    intercept=U(F(0),C,T)
    slope=(U(s0,C,T)-intercept)/(6*s0*s0)
    check(slope<F(".449") and intercept<(F(".449")-slope)*F(".0006"),"first chord")
    second=U(F(".01"),C,T)
    check(second>=intercept,"monotonicity")
    D=second/coef
    delta=second/F(".449")
    check(D<F(".021") and delta<F(".00024"),"global defects")
    if n<=88:
        check(D<F(".00285"),"small cases")
        H=F(".013")
        cost=sum(C[j]*j/F(3**j)*(1+sum(F(2*(2*j-1)*comb(j-1,i),(i+1)*(i+2))*(3*H)**i
                    for i in range(j))) for j in range(11,len(C)))
        check(F("1.15")*cost<coef and coef<F(".1"),"chord")
        print(n,"chord",float(D),float(delta),float(F("1.15")*cost/coef),flush=True)
    else:
        check(delta<F(".0002") and n*coef>F("1.72"),"large cases")
        A=F(".346")
        absolute=2*sum(C[j]*A**j for j in range(24,len(C)))
        local=sum(C[j]*j*(F(1,3**j)+F(2*j-1,3)*A**(j-1)) for j in range(24,len(C)))
        check(absolute<F(1,10**9) and local<F(3,10**6),"late terms")
        D_cost,variance_cost=contour(n)
        check(D_cost<F("1.6") and variance_cost<F(".4"),"middle terms")
        print(n,"contour",float(D),float(delta),float(D_cost),float(variance_cost),float(absolute),float(local),flush=True)


if __name__=="__main__":
    for n in range(28,481,4):
        verify(n)
