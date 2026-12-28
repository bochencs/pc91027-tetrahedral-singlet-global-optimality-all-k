# The finite interval from 28 through 480 spins

Let \(N=4k\), \(28\le N\le480\). We prove that among all balanced arrays of \(N\) unit vectors the repeated regular tetrahedron uniquely minimizes the singlet probability, up to rotation and permutation.

As in [TWENTYFOUR.md](TWENTYFOUR.md) §1, write \(m=N/2\),
\[
 K=\frac{2^m(m+1)!}{(N-1)!!}\,p=\sum_{j=0}^m q_j\langle e_{2j}\rangle,\qquad
 q_j=(-1)^j\frac{(2j+1)!!(N-2j-1)!!}{(N-1)!!}.
\]
Here \(e_{2j}\) denotes the elementary symmetric polynomial of the scalar projections on a uniform axis \(e\), and brackets denote the angular average. Let \(P\) be the sum through \(j=10\) and \(\mathcal R=K-P\). Stars denote the uniform tetrahedral law. Use the defects
\[
 D=E(1-g)(g+1/3)^2,\quad H=M-I/3,\quad
 M=Euu^\top,\quad\Delta=\|H\|_F^2,\quad F=D+\Delta,
\]
where \(u,v\) are independent uniform site vectors and \(g=u\cdot v\). All finite decimals below are rational.

## 1. Alignment by the cubic tensor

Write \(T=Eu^{\otimes3}\). Choose the orientation of the tetrahedron to maximize \(\langle T,T_*\rangle_F\). Use coordinates in which its vertices are the normalized sign triples with positive product. Define
\[
 d(u)=2/9-T_*[u,u,u]=\tfrac29(1-3\sqrt3\,u_1u_2u_3),\qquad d=E d(u).
\]
This is the defect with the second site replaced by a uniform vertex. For a nearest vertex \(v(u)\) put \(L=E|u-v(u)|^2\). Since \(E_*[(u\cdot v+1/3)^2]=4/9\), we have \(L\le4.5d\). We claim
\[
 \begin{aligned}
 D\le.021,\quad\Delta\le.001&\quad\Longrightarrow\quad d\le .57(D+\Delta/12),\\
 D\le.00285,\quad\Delta\le.00024&\quad\Longrightarrow\quad d\le .52(D+\Delta/12).
 \end{aligned}                                                   \tag{B1}
\]

We have \(\|T\|^2=2/9+\Delta/3-D\). First point one tetrahedral vertex along an axis \(w\) with \(T[w,w,w]\ge\|T\|^2\), available by averaging. Rotate the other three vertices around it. Since \(T\) is traceless, the circular mean at height \(t\) is \((5t^3-3t)T[w,w,w]/2\) by expansion in axial and transverse coordinates. Thus the average tetrahedral pairing is \(5T[w,w,w]/9\), using heights \(1,-1/3,-1/3,-1/3\). At our optimum this gives \(d<.112\).

In the maximizing coordinates stationarity under the three plane rotations gives \(T_{ijj}=T_{ill}=-T_{iii}/2\) for cyclic \((i,j,l)\). Indeed one maximizes \(Eu_1u_2u_3\) and \(\sum_jT_{ijj}=0\). The all-distinct entries change by \(-\sqrt3\,d/2\) from the tetrahedron. Hence
\[
 2d-D+\Delta/3=\|T-T_*\|^2=\tfrac92 d^2+\tfrac52\sum_i T_{iii}^2.
\]
For each unit \(u\), direct squaring gives
\[
 \sum_{i=1}^3\left(u_i^3-\tfrac23u_i+\tfrac{u_j u_l}{\sqrt3}\right)^2
   =\tfrac19(1-3\sqrt3 u_1u_2u_3)^2=\tfrac94 d(u)^2,
\]
with the same cyclic convention. Balance and the off-diagonal entries of \(H\) therefore bound \((\sum T_{iii}^2)^{1/2}\) by \(1.5d+\sqrt{\Delta/6}\). In particular
\[
              d(2-10.125d-3.07\sqrt\Delta)\le D+\Delta/12.
\]
Using first \(d<.112\), then \(d<.028\), gives \(d<.0132\), proving the first bound of (B1) by one more substitution. Under the second hypotheses the first bound gives \(d<.00164\), which gives the second.

We use two consequences. First, writing \(p_a\) for the assigned vertex frequencies and \(v=v(u)\), we have
\[
 \max_a|p_a-1/4|\le\tfrac34|Ev|,\qquad
 |Ev|\le\sqrt{3\Delta/8}+1.25L.                                  \tag{B2}
\]
Indeed \(v_a\cdot Ev=(4p_a-1)/3\) at each vertex \(v_a\). With \(b=u-v\),
\(u_i+\sqrt3 u_j u_l=2v_i+\sqrt3 b_j b_l-(3/2)|b|^2 v_i\), since \(v\cdot b=-|b|^2/2\). The last two terms have vector norm at most \(2.5|b|^2\), proving (B2) by averaging.

Second, for any loopless graph without isolated vertices and of at most ten edges,
\[
                    |m_G-m_G^*|\le 2000F.                        \tag{B3}
\]
The graph moments use independent uniform labels as in [PROOF.md](PROOF.md) §2. For \(F\ge.001\) use the bound two. Otherwise \(L\le4.5\cdot.57F\). Interpolate the probability law from the uniform tetrahedron to the site law on the line segment of measures. For the first derivative at the tetrahedron, condition on the replaced site. The resulting polynomial in this argument of degree \(a\), its graph degree, has equal values at all vertices. Its gradient there is radial by tetrahedral symmetry, with norm at most \(a\). Its second derivative along a unit vector on the ball has modulus at most \(a(a-1)\), by the product rule. The first derivative contribution is therefore at most \(a^2L/2\).

For an ordered pair of distinct differentiated sites with degrees \(a,b\), the contribution to the second derivative at any parameter is bounded by \((a+\sqrt3)(b+\sqrt3)L\). Indeed split each law difference into displacement to the assigned vertex and the change of its frequencies. The former integrates lengths with mean at most \(\sqrt L\). The absolute sum of the latter is at most \(\sqrt3|Ev|\le\sqrt{3L}\), using \(p_a-1/4=3v_a\cdot Ev/4\) and \(Eu=0\). The mixed directional derivative of the edge product is at most \(ab\), including derivatives on the same edge. Graphs with leaves give zero by balance. In the remaining graphs there are at most ten vertices, \(\sum a\le20\) and \(a\le10\). Thus the two Taylor costs are at most \(100L\) and \((20+10\sqrt3)^2L/2\). For (B3) use the sharper sum over **distinct** pairs, subtracting \(\sum(a+\sqrt3)^2\) before adding \(\sum a^2\). The combined bound is at most \((20+10\sqrt3)^2 L/2<2000 F\) for \(F>0\). If \(F=0\) the graph moments agree.

## 2. Eleven fixed graph certificates

For all sizes in this interval we have
\[
 P-P_*\ge b_ND+.449\Delta,\qquad
 b_N=\frac{1.86-11/(N-3)}{N-1}-.0002.                            \tag{B4}
\]
Run [check_band.py](check_band.py) with [check_partial.py](check_partial.py) and the eleven files named 'corrected-0.json.gz' through 'corrected-10.json.gz' in the same directory.

~~~sh
python3 -I -B check_band.py 0 1 2 3 4 5 6 7 8 9 10
~~~

The certificate target before rounding loss is
\[
 B(N)=P-P_*-\frac{1.86-11/(N-3)}{N-1}D-.45\Delta.
\]
Treat the graph moments as formal symbols. For \(Q(N)=\prod_{a=1,3,\ldots,19}(N-a)\), each coefficient of \(Q(N)B(N)\) is a polynomial of degree at most ten. Indeed in [MORE.md](MORE.md) (7) restrict to \(d+j\le10\). The formal numerator before multiplication by \(Q\) has degree at most \(d+j\), since each factor \(N\) represents a vertex of degree at least two before erasing loops. The denominator uses the first \(d+j\) factors of \(Q\).

Substitute \(N=(28+480t)/(1+t)\) and multiply by \((1+t)^{10}\). Write \(c_i>0\) for the resulting coefficients for \(Q\) alone. The verifier computes the coefficient of \(t^i\) for the transformed \(QB\), divided by \(c_i\), by Lagrange interpolation at \(N=28,30,\ldots,48\). These sample points only evaluate the rational graph formulas. In particular the tetrahedral graph law stays uniform on four vertices regardless of the sample. The factors in 'coefficients' are exactly \(28-a+(480-a)t\).

Each of the eleven normalized coefficients has the certificate form of [TWENTYFOUR.md](TWENTYFOUR.md) §1. Each uses 13 positive blocks with 835 verified positive pivots and 17176 vanishing rank terms. The remainder has degree at most ten, vanishes at the tetrahedron, and has nonconstant absolute coefficient sum at most \(10^{-7}\). By (B3), each coefficient is at least \(-.0002F\). For \(t\ge0\) their weighted average with weights proportional to \(c_i t^i\) equals \(B(N)\). At 480 use the leading coefficient. This proves (B4).

## 3. Angular reduction to small defects

Assume from now on that \(K\le K_*\). Put \(s=\sqrt{\Delta/6}\). By (A1) in [AXES.md](AXES.md), \(s^2\le32/(30N)\). For an axis \(e\) write \(A=e^\top M e\). We bound
\[
 |q_j e_{2j}(z)|\le C_j A^j,\qquad z=(e\cdot u_i)_{1\le i\le N}.
\]
Up to \(j=32\) take the exact maximum on the balanced scalar sphere \(A=1\). By the three-coordinate variation in [TWENTYFOUR.md](TWENTYFOUR.md) §2, for \(1\le r\le m\) compute
\[
 F_r(t)=(1-(N-r)t)^r(1+rt)^{N-r}=\sum_i a_i t^i,\quad
 C_j=|q_j|\max_r\frac{|a_{2j}|}{(r(N-r))^j}.
\]
Here \(a_0=1,a_1=0\) and
\[
 (i+1)a_{i+1}=(N-2r)i a_i-(N-i+1)r(N-r)a_{i-1}
\]
by logarithmic differentiation. For \(j>32\) we use \(C_j=(m+1)(2j+1)\). Indeed on \(A=1\), arithmetic-geometric mean gives \(|\prod(1+t z_i)|\le(1+|t|^2)^m\). Cauchy's estimate at \(|t|^2=j/(m-j)\) bounds \(|e_{2j}|\) by \((m+1)\binom mj\), since \(j\) is a mode of a binomial with parameters \(m,j/m\). At \(j=m\) take the limiting radius. Finally
\[
 |q_j|\binom mj=(2j+1)\binom{2j}j\binom{2m-2j}{m-j}/\binom{2m}m\le 2j+1.
\]

As in [TWENTYFOUR.md](TWENTYFOUR.md) §2, \(\langle A^j\rangle\le f_j(s)=\int_0^1(1/3+s(3t^2-1))^j\,dt\). The \(f_j\) are nondecreasing and convex in \(6s^2=\Delta\). It follows that
\[
 b_N D+.449\Delta\le \mathcal R_*-\mathcal R
       \le V(s)=\mathcal R_*+\sum_{j=11}^m C_j f_j(s).              \tag{B5}
\]
For endpoint evaluation let \(U(s)\) bound \(V(s)\) by replacing the part from 33 on, when present, by
\((m+1)\sum_{j=33}^\infty(2j+1)(1/3+2s)^j\).
Use the chord between \(U(0)\) and \(U(s_0)\) as an upper bound on **\(V\)** in the variable \(6s^2\), with \(s_0\) the upper rounding of \(\sqrt{32/(30N)}\) to \(10^{-12}\). For each size, if \(\ell\) is the chord slope, then \(\ell<.449\) and \(U(0)<(.449-\ell)\cdot.0006\). Thus \(\Delta<.0006\). Now (B5) has upper bound \(U(.01)\). This gives
\[
\begin{array}{c|ccc}
 N & D\text{ below} &\Delta\text{ below}&\|H\|_{\rm op}\text{ below}\\ \hline
 28,\ldots,88 &.00285&.00024&.013\\
 92,\ldots,480&.021&.0002&.012
\end{array}                                                     \tag{B6}
\]
using \(\|H\|_{\rm op}\le\sqrt{2\Delta/3}\).

All finite scalar checks from this section onward are in [tail_bound.py](tail_bound.py), run by

~~~sh
python3 -I -B tail_bound.py
~~~

There are 114 sizes. The program uses fractions and integer square roots for all bounds. Floating-point conversions only display results. For \(\mathcal R_*\) it subtracts the first eleven terms from the exact \(K_*\) of [MORE.md](MORE.md). In coordinates \(e=(x,y,z)\), with \(i_{\rm c}^2=-1\), the four-vertex product is
\[
 \prod_{a=1}^4 (1+i_{\rm c} t\,e\cdot v_a)
 =1+\tfrac23 t^2-\tfrac{8 i_{\rm c}}{3\sqrt3} xyz t^3+
       \tfrac19(1-4(x^2y^2+y^2z^2+z^2x^2))t^4.
\]
Raise it to power \(k\), take the coefficient of \(t^{2j}\) and multiply by \(|q_j|\). With \(2a,b,c\) copies of the cubic, quartic, quadratic terms one has \(3a+2b+c=j\). The routine 'tetra_factor' uses \(\langle x^{2i}y^{2l}z^{2h}\rangle=(2i-1)!!(2l-1)!!(2h-1)!!/(2i+2l+2h+1)!!\).

## 4. The chord and the largest degrees

Write \(D_0=D+\Delta/12\). If the assigned counts all equal \(k\), we can interpolate by the straight chord from the assigned vertices to the original array. For any subset \(J\) of degrees, the corresponding portion of \(\mathcal R-\mathcal R_*\) has modulus at most
\[
 L \sum_{j\in J} j C_j
 \left[3^{-j}+\frac{2(2j-1)}3\int_0^1 (1-t)(1/3+t\|H\|_{\rm op})^{j-1}dt\right].
                                                                    \tag{B7}
\]
This is [TWENTYFOUR.md](TWENTYFOUR.md) §4, retaining the interpolation parameter in the second derivative. The polarization bound applies on the balanced scalar subspace. At parameter \(t\) the projected squared norm is at most \(1/3+t\|H\|_{\rm op}\) by convexity.

For \(N\le88\), (B1) and (B6) give \(Nd<.132\). At every site put \(h=u\cdot v(u)\). Then \(d(u)\le Nd\), so \(h\ge 1-9Nd/4>.70\). In polar coordinates about this vertex,
\[
 T_*[u,u,u]=\tfrac29(5h^3-3h)/2+
    \tfrac{\sqrt2}{9}(1-h^2)^{3/2}\cos(3\varphi)
\]
by summing over the three remaining vertices with azimuthal separation \(2\pi/3\), measuring \(\varphi\) from one of them. Hence
\[
 d(u)\ge |u-v(u)|^2 B(h),\quad
 B(h)=\frac{1}{9}\left(\frac{5h^2+5h+2}{2}
                   -\sqrt{(1-h)(1+h)^3/2}\right).
\]
This is increasing for \(h\ge .70\). Starting at .70, the bounds \(h\ge 1-.132/(2B(h))\) give \(h>.80\) and then \(h>.84\), whence \(B(h)>.46\). By (B1) we have \(L\le1.15D_0\). Formula (B2) now bounds \(\max|p_a-1/4|\) strictly below \(1/88\). Thus all counts equal \(k\). Apply (B7) for \(j=11,\ldots,m\), with the bound .013 in (B6). The program integrates by the binomial theorem, using \(\int_0^1(1-t)t^i\,dt=1/((i+1)(i+2))\). The sum multiplying \(L\), times \(1.15\), is below \(b_N<.1\). This contradicts (B5) unless \(D_0=0\).

Henceforth \(92\le N\le480\). Write \(\mathcal R_{\ge24}\) for the part starting at \(j=24\). We claim
\[
 |\mathcal R_{\ge24}-\mathcal R_{\ge24,*}|
              \le .06D/N+.001\Delta.                              \tag{B8}
\]
For equal counts the sum multiplying \(L\) in (B7) is below \(3\cdot10^{-6}\), even replacing \(1/3+t\|H\|_{\rm op}\) by .346. Equation (B1) gives \(L\le2.565 D_0\). Otherwise (B2) gives
\[
 1/N\le .46\sqrt\Delta+2.405 D_0,\qquad 1/N^2\le .45\Delta+.25 D.
\]
For the square use \(D_0^2\le.0211 D_0\) and twice the sum of squares. Now bound the left of (B8) by \(2\sum_{j=24}^m C_j(.346)^j<10^{-9}\), hence by \(10^{-9}N^2(.45\Delta+.25D)\). This proves (B8) for both count regimes.

## 5. Angular estimates for the middle degrees

We compare the remaining degrees \(11\le j\le23\) by coefficient extraction on a circle. Write \(\mu,\tau\) for the empirical and tetrahedral laws, \(\nu=\mu-\tau\), and \(\Pi\) for orthogonal projection onto invariants under the full symmetry group of \(\tau\). Put
\[
 \phi_l(e)=\int P_l(e\cdot w)\,d\nu(w)
\]
with the Legendre polynomials normalized at one. All \(L^2\) norms below use uniform angular probability. We use the following bounds.

| \(l\) | Upper bound on \(\|\phi_l\|_2^2\) | Upper bound on \(\|\Pi\phi_l\|_2^2\) |
|---:|---:|---:|
| 2 | \(.3\Delta\) | \(0\) |
| 3 | \(25\Delta/84+(5/14)15.75 d^2\) | \(45d^2/28\) |
| 4 | \(D/3+35d/27\) | \(175d^2/12\) |
| 5 | \(4F/11\) | \(0\) |
| \(l\ge6\) | \(1.5 l D_0\) | \(2.7^2 l(l+1)(3l^2+3l-2)d^2/(8(2l+1))\) |

For the first column use the addition formula
\[
 (2l+1)\|\phi_l\|_2^2=\iint P_l(u\cdot v)\,d\nu(u)d\nu(v).
\]
For \(l=2\) this is \(3\Delta/2\). For \(l=3\) the squared norm is \(5\|T-T_*\|^2/14\). The calculation in §1 bounds the tensor norm squared by \((5/6)\Delta+15.75d^2\), using twice the sum of squares. For degrees four and five use the identities
\[
\begin{aligned}
 P_4(z)&=-5z^2/6+35z/27+29/54-(35/8)(z+1/3) f(z),\\
 P_5(z)&=7z^2/6+2z/9-7/18+(-63z^2/8-21z/8+7/2) f(z),\\
 f(z)&=(1-z)(z+1/3)^2.
\end{aligned}
\]
The increment from \(\tau\otimes\tau\) to \(\mu\otimes\mu\) is at most \(3D\) for \(P_4\) and \(4F\) for \(P_5\). The mixed increment to \(\mu\otimes\tau\) has modulus at most \(35d/6\) for \(P_4\), since its second moment is unchanged. It is zero for \(P_5\) by the invariant calculation below.

For \(l\ge6\), split the law change as in (B3). The angular norm of \(P_l(e\cdot u)-P_l(e\cdot v)\) is at most
\(\sqrt{l(l+1)/(2(2l+1))}\,|u-v|\), by the addition formula and \(|P'_l(z)|\le P'_l(1)=l(l+1)/2\). The derivative bound follows by telescoping \(P'_{j+1}-P'_{j-1}=(2j+1)P_j\). Thus
\[
 \|\phi_l\|_2^2\le\frac{(\sqrt{l(l+1)/2}+\sqrt3)^2}{2l+1}L
 \le1.5lD_0 ,
\]
using \(L\le2.565D_0\).

For the invariant column, in degrees \(2,3,4,5\) the dimensions of invariant spherical harmonics are \(0,1,1,0\). Indeed the four tetrahedral coordinates sum to zero. An invariant homogeneous polynomial on that hyperplane extends to a symmetric one by subtracting the mean. Symmetric polynomials there are generated in degrees \(2,3,4\), with the quadratic generator radial. Passing to harmonics removes radial multiples. In degrees three and four the vector \(p_{l,*}(e)=\int P_l(e\cdot v)d\tau(v)\) is nonzero. Its squared norm times \(2l+1\) is \((1+3P_l(-1/3))/4\), respectively \(5/9,7/27\). Pairing with \(\phi_l\) gives the mixed increment divided by \(2l+1\). At degree three that increment is \(-5d/2\), and at degree four we use the bound \(35d/6\). This proves the entries.

In every degree, the projected feature at a moving site \(w\), namely \(\Pi[P_l(e\cdot w)]\), has a common value at all vertices and zero first tangential derivative there. Along a unit-speed great circle the unprojected feature has squared angular norm of the second derivative equal to
\[
 \left.\frac{d^4}{dx^4}\frac{P_l(\cos x)}{2l+1}\right|_{x=0}
 =\frac{l(l+1)(3l^2+3l-2)}{8(2l+1)}.
\]
Every site has a nearest vertex with inner product at least \(1/3\), by the inradius of the regular tetrahedron. The geodesic length to that vertex is at most \(1.08\) times the chord length. Taylor's inequality and \(1.08^2 L/2\le2.7d\) prove the final entry.

## 6. A complex circle for \(11\le j\le23\)

Write \(u_0=66/N\le.718,\ R=\sqrt{u_0}\), \(t=R e^{i\theta}\) with \(i^2=-1\). Define, using the logarithm analytic from zero,
\[
 B_\alpha(t,e)=\exp\left(N\int\log(1+t\,e\cdot w)\,d[(1-\alpha)\tau+\alpha\mu](w)\right),
 \quad \psi(t,e)=\int\log(1+t\,e\cdot w)\,d\nu(w).
\]
At \(\alpha=1,0\) these are the two product polynomials \(B_1,B_0\). The coefficients of \(t^{2j}\) are precisely the required elementary functions. If \(|B_\alpha|\le M_t\) uniformly in \(e,0\le\alpha\le1\), Taylor expansion in \(\alpha\) gives
\[
 |\langle B_1-B_0\rangle|\le M_t\big(N\|\Pi\psi\|_2+N^2\|\psi\|_2^2/2\big).
                                                                    \tag{B9}
\]
Indeed \(B_0\) is invariant. Only the first variation uses the invariant projection.

### 6.1. Angular sectors on the circle

By symmetry reduce to \(\theta\in[0,\pi/2]\). We use the following intervals. Each \(a\) bounds \(\cos\theta\) below and \(b\) bounds \(\max(\cos 2\theta,0)\) above.

| Interval | Fraction of circle | \(a\) | \(b\) |
|---|---:|---:|---:|
| \([\pi/4,\pi/2]\) | \(1/2\) | 0 | 0 |
| \([\pi/6,\pi/4]\) | \(1/6\) | .7071 | .5 |
| \([\pi/12,\pi/6]\) | \(1/6\) | .866 | .867 |
| \([0,\pi/12]\) | \(1/6\) | .9659 | 1 |

Let \(Z=e\cdot w\) under the interpolated law. Then \(EZ=0\), \(.32\le A=EZ^2\le .346\) by (B6). Also \(|EZ^3|\le A(1-A)\) by averaging \((1-Z)(Z+A)^2\ge0\) and reflecting. For \(Y=|1+tZ|^2\),
\[
 EY=1+u_0 A,\quad
 \operatorname{Var}Y\ge (EYZ)^2/A
 \ge .32(2Ra-.68u_0)_+^2 .
\]
The relative deviation \(Y/EY-1\) lies in \((-1,2]\), since \(Y\le(1+R)^2\) and \(EY\ge1+.32u_0\). On that interval \(\log(1+x)\le x-x^2/6\), by differentiation. Thus we can take
\[
 M_t=(1+.346u_0)^m e^{-v_a},\qquad
 v_a=\frac{.32N(2Ra-.68u_0)_+^2}{12(1+.346u_0)^2}.                 \tag{B10}
\]

### 6.2. Coefficient bounds

In the expansion of \(\psi\), the coefficient of \(\phi_l\) for \(l\ge2\) has squared modulus bounded by
\[
 A_l=\frac{4^l u_0^l}{l^2\binom{2l}l^2}
 \left(\sum_{j\ge0}
 \frac{(l/2)_j((l+1)/2)_j}{(l+3/2)_j j!}(u_0 b)^j\right)^2.
                                                                    \tag{B11}
\]
The degree zero and one changes vanish by mass and balance. To verify (B11), project the logarithm power series onto \(P_l\) as in [HARMONIC.md](HARMONIC.md) §2. Before taking the modulus, the coefficient is
\[
 \frac{(-1)^{l+1}2^l t^l}{l\binom{2l}l}
       E(1-t^2 S)^{-l/2},
 \quad S\sim \operatorname{Beta}((l+1)/2,(l+2)/2).
\]
Use \(|1-t^2 S|\ge1-u_0 bS\) and expand the resulting positive series. Orthogonal projections onto tetrahedral invariants preserve each harmonic degree, so squared bounds for the degrees add in both norms in (B9).

For \(l\le24\) the routine 'legendre_square' includes terms through \(j=120\), plus three times the last term. Indeed the ratio for the step from \(j\) to \(j+1\) is at most
\(.718(1+24\cdot25/(4j^2))<.75\) for \(j\ge120\).
For \(l\ge25\) use the bound \(A_l\le 5(.31)^l\). To see this, the positive majorant in (B11) is largest at \(b=1\). Rodrigues' formula with \(l\) integrations by parts bounds its square root by
\[
 \frac{2l+1}{2l}\int_{-1}^1
       \left(\frac{R(1-x^2)}{2(1-Rx)}\right)^l\,dx
 \le\frac{2l+1}{l}\left(\frac{R}{1+\sqrt{1-u_0}}\right)^l.
\]
The last base has square below .31. Thus the contribution from \(l\ge25\) in either column of §5, divided by \(d^2\) for the invariant column or \(D_0\) for the other, is bounded by
\(10\sum_{l\ge25}l^3(.31)^l<10^{-7}\).
The same inequalities apply by multiplication at zero.

### 6.3. Final scalar estimates

For each sector form \(I_b^2\) by multiplying \(A_l\) by the invariant column of §5 after removing \(d^2\) and summing through degree 24, plus \(10^{-7}\). Put
\[
 C_b=1.5\sum_{l=6}^{24} l A_l+10^{-7}.
\]
With \(d\le.57D_0<.013\), (B9) divided by \(M_t\) is bounded by
\[
\begin{aligned}
 S_b(D,\Delta)={}& .57D_0\left[NI_b+\frac{N^2}2
       \left(\frac5{14}15.75\cdot.013 A_3+\frac{35}{27}A_4\right)\right]\\
 &+\frac{N^2}2\left[D_0 C_b+.3\Delta A_2+\frac{25}{84}\Delta A_3
                          +(D/3) A_4+\frac4{11} F A_5\right].
\end{aligned}
\]
All coefficients are nonnegative. The routine 'contour' sums the sector estimates with their fractions \(w_a\) and checks
\[
 (1+.346u_0)^m\left(\sum_{j=11}^{23}|q_j|u_0^{-j}\right)
       \sum_{a,b} w_a e^{-v_a} S_b(D,\Delta)
 \ \le\ 1.6 D/N+.4\Delta.                                      \tag{B12}
\]
It checks the two coefficients separately. It rounds \(R\) down at step \(10^{-12}\) in (B10), then upper bounds the exponential by \(1/\sum_{i=0}^{20}v_a^i/i!\). Series terms, squared bounds and attenuation factors can be rounded upward at \(10^{-15}\), and the square root in \(I_b\) at \(10^{-12}\). The largest computed coefficient bounds are below \(1.212/N\) and .060 respectively.

Cauchy's coefficient formula bounds the absolute difference in degrees \(11\) through \(23\) by the left side of (B12). Together with (B8) this gives
\[
         |\mathcal R-\mathcal R_*|\le 1.66D/N+.401\Delta.
\]
Since \(Nb_N>1.72\) for every size in this last range, (B5) implies \(D=\Delta=0\). By the zero-defect characterization in [PROOF.md](PROOF.md) §2, with multiplicity \(N/4\), the entire interval has the claimed unique minimizer.
