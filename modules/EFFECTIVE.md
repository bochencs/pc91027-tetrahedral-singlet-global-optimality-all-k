# A finite cutoff for the tetrahedral singlet comparison

For every integer \(k\ge576\), the answer to **PC-91027** is affirmative, including the stated uniqueness. We give an explicit stability estimate in the region that can contain a minimizer. The proof uses [AXES.md](AXES.md) and the small rational sums in [cap.py](cap.py). It makes the asymptotic comparison in Zhang and Cui's #9169 effective. The cases \(k=3,4,5\) have separate finite certificates.

## 1. Notation and quantitative alignment

Set \(N=4k\ge2304,\ h=N^{-1/2}\le1/48\). Let \(\mu\) denote the empirical law of an arbitrary balanced array. All expectations without a subscript use independent draws from this law. Put
\[
 M=Euu^\top,\quad H=M-I/3,\quad \Delta=\|H\|_F^2,\quad
 T=Eu^{\otimes3},\quad Q_{ij}=\sum_{ab}T_{iab}T_{jab},\quad C=\|T\|_F^2 .
\]
For \(g=u\cdot v\) define
\[
 D=E(1-g)(g+1/3)^2=2/9+\Delta/3-C,\qquad F=D+\Delta.
\]
We may suppose
\[
 \Delta\le 6.4/N,\qquad \|H\|_{\rm op}\le\sqrt{2\Delta/3}\le .044,
 \qquad \|M\|_{\rm op}\le .38.                                     \tag{1}
\]
Indeed the first bound holds by (A1) at every array with probability no larger than the tetrahedral value. The others follow since \(H\) is traceless. Every terminating decimal in the proof denotes an exact rational number.

There is a uniform law \(\tau\) on a regular tetrahedron such that, writing stars for quantities of this law and \(v(u)\) for a nearest vertex,
\[
      \|T-T_*\|_F^2\le16F,\qquad E|u-v(u)|^2\le39F.                  \tag{2}
\]

Choose a pole whose mean defect against \(\mu\) is at most \(D\), by averaging over poles in the array. Use it as the third coordinate axis. Write \(t=u_3,\ w=u_1+i u_2,\ A=E t^2=1/3+a\), and
\[
 p=Et^3,\qquad l=Et^2 w,\qquad b=Etw^2,\qquad c=Ew^3,\qquad
 f=E(1-t)(t+1/3)^2=2/9+a/3-p\le D.
\]
A traceless symmetric cubic tensor has squared norm
\[
 C=\tfrac52p^2+\tfrac{15}4|l|^2+\tfrac32|b|^2+\tfrac14|c|^2.
\]
This follows by grouping entries according to their number of third indices. In particular the planar part has squared norm \(3|l|^2/4+|c|^2/4\). The tetrahedron with a vertex at the pole has \(p_*=2/9,\ l_*=b_*=0,\ |c_*|^2/4=8/81\). Rotate it around the pole so \(c_*\) has the same phase as \(c\), with arbitrary choice at zero.

Let \(J\) be the squared difference in the first three terms of the norm, using \(p-p_*,l,b\). Write
\[
 l=E(t+1/3)(t-1)w+\tfrac23Etw,\qquad b=E(t+1/3)w^2-\tfrac13Ew^2 .
\]
Cauchy–Schwarz for the first expectations and the Euclidean triangle inequality give
\[
 \sqrt J\le
 \sqrt{f[(5/2)f+(15/4)(1-A+p)+(3/2)(1-A-p)]}
 +\sqrt{5a^2/18+(5/3)|Etw|^2+|Ew^2|^2/6}.
\]
The first bracket is \(4+f/4-9a/2\le4.26\) using \(D\le2/9+\Delta/3\). The second radicand is at most \(5\Delta/6\) by the entries of \(H\). Hence \(J\le5.1 F\). If \(F\ge .01\), then \(|c|\le1\) gives \((|c|-|c_*|)^2/4\le8/81\le10F\). Otherwise
\[
 \left|(|c|^2-|c_*|^2)/4\right|
 =\left|-D+\Delta/3-J-(10/9)(p-p_*)\right|
 \le 6.1 F+.303\sqrt F .
\]
Here the terms \(-D+(10/9) f+\Delta/3\) have modulus at most \(F\). Divide the square of the last bound by \(8/81\) to bound \((|c|-|c_*|)^2/4\). This proves the tensor bound in (2).

Average the defect of \(u\) against the four vertices. The result is at least \((4/9)(1-u\cdot v(u))\), since the average of the squared factor is \(4/9\). Its mean over \(\mu\) is \(2/9-\langle T,T_*\rangle=(D-\Delta/3+\|T-T_*\|_F^2)/2\). This gives the distance estimate in (2).

## 2. Integral and remainder outside the central interval

Use the Haar coordinates of #9169 §8, with \(r\) the radius and \(e\) a uniform axis. Write angular average as \(\langle\cdot\rangle\) and set \(x=r/h\). Compare
\[
 {\cal J}=\frac{1}{Z}\int_0^\infty x^2
   \left\langle{\rm Re}\prod_{j=1}^N(1+i r e\cdot u_j)\right\rangle
     \frac{dx}{(1+r^2)^{N/2+2}},\qquad
 Z=\int_0^\infty x^2 e^{-x^2/3}\,dx=\frac{3\sqrt{3\pi}}4.
\]
The probability in the question is \(4h^3 Z{\cal J}/\pi\). We will show
\[
        {\cal J}-{\cal J}_*\ \ge\ .1(\Delta+D/N)                    \tag{3}
\]
under (1).

For \(r\ge .27\) the contribution to the difference has modulus below \(.01F/N\). To verify this, absorb one denominator \(\sqrt{1+r^2}\) into each linear factor. By \(1-z\le e^{-z}\) applied to squared moduli, any product missing at most two factors is bounded by
\[
 \exp\!\left(1-\tfrac N2(1-.38)\frac{r^2}{1+r^2}\right)
 \le \exp(1-.02N).
\]
When each vertex has count k, this holds throughout the straight chords from the assigned vertices, since the second moment along a chord is bounded in matrix order by the interpolated second moments. If a vertex has a count different from \(k\), then \(1/N\le(3/4)|E v(u)|\le(3/4)\sqrt{39F}\), by taking its dot product with the mean vertex. In this case use the absolute product bounds at the original array and the uniform repeated tetrahedron.

Otherwise the vertices start at a genuine repeated tetrahedron. The first derivative of the angular average at that endpoint vanishes on tangential velocities by the stabilizer at each vertex. Its radial contribution is at most \(\exp(1-.02N)\sum_i|u_i-v_i|^2/2\), since \(v_i\cdot(u_i-v_i)=-|u_i-v_i|^2/2\). The second derivative is bounded by \(\exp(1-.02N)(\sum_i |u_i-v_i|)^2\). Thus (2) and \(\int_0^\infty r^2(1+r^2)^{-2}\,dr=\pi/4\) bound either case by \(200N^{7/2}e^{-.02N}F\). The claimed bound follows at \(2304\) and then by monotonicity.

On \(0\le r\le .27\) absorb the baseline into the positive radial integration measure
\[
 d\eta=\frac{x^2}{Z}\frac{e^{Nr^2/6}}{(1+r^2)^{N/2+2}}\,dx,
 \qquad I_d=\int_{x\le .27/h}x^d\,d\eta.
\]
For even \(d\) the bounds used below are
\[
 I_d\le L_d=\frac{109}{100}\frac{(d+1)!!}{(.630)^{d/2}},\qquad
 I_4>33,\quad I_6>350.                                              \tag{4}
\]
Indeed \(\log(1+r^2)-r^2/3\) lies between \(2r^2/3-r^4/2\) and \(2r^2/3\), by integrating \(1/(1+s)\). Hence the weight after \(x^2/Z\) is between \(e^{-(1/3+2/N)x^2}\) and \(e^{-.315x^2}\). For the lower bound integrate the full Gaussian first and subtract the part \(x\ge12\), costing less than \(10^{-5}\) for \(d=4,6\) by domination by \(e^{-24}e^{-x^2/6}\). For the upper bound use \((3\cdot .315)^{-3/2}<109/100\). In particular
\[
     (I_4,I_6,I_8,I_{10},I_{12})<(42,458,6540,115000,2360000)
\]
componentwise. The same upper estimate with rate \(.293\) and prefactor \(5/4\) gives bounds \(10100,190000\) for the moments of degrees eight and ten with the extra factor \(e^{.022x^2}\).

## 3. Five linear features of the measure

Let \(m_j=E(e\cdot u)^j,\ a_e=m_2-1/3,\ A=x^2 a_e/2\). In this and subsequent sections \(A\) denotes this angular variable. The central integrand after extracting \(d\eta\) is
\[
             e^A \Phi,\qquad \Phi=e^{W+U}\cos(Y+V+B).
\]
For \(z=e\cdot u\), put
\[
\begin{aligned}
 U&=-Nr^4 m_4/4, & W+U&=\tfrac N2 E[\log(1+r^2 z^2)-r^2 z^2]
                     ,\\
 B&=-Nr^3 m_3/3,\quad V=Nr^5m_5/5,
 &Y+V+B&=N E[\arctan(rz)-rz].
\end{aligned}
\]
Balance gives the displayed representation. In particular \(0\le W\le -U\). Put \(\nu=\mu-\tau\). The estimates in the next table hold at every point of the segment between \(\mu\) and \(\tau\). Each feature \(Z_j\), in the indicated order, is normalized here by dividing by \(Nr^{d_j}=h^{w_j}x^{d_j}\), where \(w_j=d_j-2\) is its grade. The columns are bounds for
\[
 \|Z_j\|_\infty,\qquad
 \|Z_j(\nu)\|_{L^2(e)}/\sqrt F,\qquad
 |\langle G(e) Z_j(\nu)\rangle|/F
\]
after this normalization. In the last bound \(G\) is any tetrahedrally invariant function of modulus at most one. Ratios state inequalities by multiplication, also at zero.

| Feature | \(d_j\) | \(w_j\) | Supremum | Difference | Invariant integral |
|---|---:|---:|---:|---:|---:|
| \(W\) | 6 | 4 | .064 | 2.3 | 17 |
| \(U\) | 4 | 2 | .096 | .57 | 16 |
| \(Y\) | 7 | 5 | .055 | 2.1 | 18 |
| \(V\) | 5 | 3 | \(1/15\) | .46 | 17 |
| \(B\) | 3 | 1 | \(1/12\) | .32 | 15 |

Each normalized feature is an average of a function \(f_j(z)\) with
\[
 |f_j(z)|\le |z|^{d_j}/d_j,\quad
 |f'_j(z)|\le |z|^{d_j-1},\quad |f''_j(z)|\le(d_j-1)|z|^{d_j-2}.
\]
Indeed the two remainder derivatives have absolute values \(|z|^{d_j-1}/(1+r^2z^2)\). Use \(E z^2\le .38\) for the first three suprema. For \(V,B\) use balance and \(|z^5-2z/3|\le1/3,\ |z^3-3z/4|\le1/4\), respectively. Also
\[
       |W+U|\le .096Nr^4,\qquad |Y+V+B|\le Nr^3/12.                \tag{5}
\]
For the latter integrate \(z^3/(1+r^2 s^2 z^2)\) with weight \(s^2\,ds\) on \([0,1]\). For \(c\ge0\) subtract \(3z/(4(1+c))\) from \(z^3/(1+cz^2)\). Its modulus is at most \(1/4\) for \(c\le .27^2\). Indeed on \(z\in[0,1]\) the maximum is at an endpoint by convexity, and the negative part is bounded by \((3z/4-z^3)_+/(1+c)\).

For the invariant integral set \(\psi(u)=\langle G f_j(e\cdot u)\rangle\). Its values on the four vertices coincide and its gradient at a vertex is radial, by the stabilizer. Its radial derivative there has modulus at most \(1/(d_j+1)\). The directional second derivatives on the unit ball have modulus at most \((d_j-1)/(d_j+1)\), since
\(\langle|e\cdot u|^{d_j-2}|e\cdot v|^2\rangle\le1/(d_j+1)\)
for unit vectors by Hölder. Taylor expansion along the chord from \(v(u)\) gives the last column by (2), using \(39d_j/[2(d_j+1)]\).

To estimate the middle column, subtract the affine function interpolating \(f_j(e\cdot v)\) at the four vertices. Its linear coefficient is \(3 E_\tau v f_j(e\cdot v)\). In any unit direction its \(L^2(e)\) norm is at most \(\sqrt3/(d_j\sqrt{2d_j+1})\) by Cauchy–Schwarz. The directional derivative of \(f_j(e\cdot u)\) on the chord has \(L^2\) norm at most \(1/\sqrt{2d_j+1}\) by Hölder. Since \(\nu\) kills affine functions, (2) now gives the bounds for \(W,Y\) using
\(\sqrt{39}(1+\sqrt3/d_j)/\sqrt{2d_j+1}\).

For \(B\), spherical contraction of the traceless tensor difference gives squared norm \((2/315)\|T-T_*\|_F^2\) after normalization. For \(U,V\) use the Legendre identities
\[
 z^4/4=1/20+P_2(z)/7+2P_4(z)/35,\qquad
 z^5/5=3z/35+4P_3(z)/45+8P_5(z)/315.
\]
For any degree \(j\ge1\), the same affine interpolation argument gives
\[
 \Big\|\int P_j(e\cdot u)\,d\nu(u)\Big\|_2
 \le \sqrt{39F}\left(
     \sqrt{\frac{j(j+1)}{2(2j+1)}}+
     \sqrt{\frac{3(1-P_j(-1/3))}{4(2j+1)}}\right).                \tag{6}
\]
In fact the angular product of two such functions at \(u,v\) is \(P_j(u\cdot v)/(2j+1)\) by the addition formula. The first term in (6) bounds the difference along a chord by \(1-P_j(t)\le (1-t)j(j+1)/2\). This follows from the derivative expansion in lower Legendre polynomials with positive coefficients and \(|P_l|\le1\). The second term is the directional norm of the affine interpolant by the four-vertex Gram matrix. Use (6) at \(j=4,5\), and use the sharper degree-two and degree-three bounds
\(\tfrac32\sqrt{2\Delta/15}\) and \(\tfrac52\sqrt{(2/35)16F}\). These give the stated middle column.

## 4. A finite bound for the Taylor remainders

Let \(\Phi_{\le j}\) be the Taylor polynomial of \(\Phi\) in the five features, including all terms of grade at most \(j\). The two polynomials needed are
\[
 \Phi_{\le2}=1+U-B^2/2,\qquad
 \Phi_{\le4}=\Phi_{\le2}+W+U^2/2-BV-UB^2/2+B^4/24 .
\]
Write \(R_j=\Phi-\Phi_{\le j}\). We claim
\[
\begin{aligned}
 \left|\int \langle R_4-R_{4,*}\rangle\,d\eta\right| &\le .75 F/N,\\
 \left|\int \langle A R_2\rangle\,d\eta\right| &\le .07\sqrt{\Delta F/N}.  \end{aligned}\tag{7}
\]
All integrals with \(d\eta\) are over the central interval. Here is the calculation using [cap.py](cap.py), which needs only integer and rational arithmetic.

For the first line differentiate \(R_4\) on the probability segment from \(\tau\) to \(\mu\). The initial first derivative uses the invariant integral column because the differentiated coefficient is invariant there. The integral Taylor remainder uses the difference column for each of two factors by Cauchy–Schwarz. Its weight integrates to \(1/2\), so an unordered pair of different features has multiplier one and a double index has multiplier \(1/2\). For the second line, \(\langle A R_{2,*}\rangle=0\) since the angular integral of \(ee^\top R_{2,*}\) is scalar and \(H\) is traceless. Differentiate once on the segment, keeping \(A\) fixed. Use the difference column together with \(\|A\|_2=x^2\sqrt{\Delta/30}\le .183x^2\sqrt\Delta\).

For clarity, the following rule specifies the sums completely. Given a list \(I\) of one or two differentiation indices, the derivative of \(R_j\) in those variables is the Taylor remainder of the corresponding derivative of \(\Phi\), with remaining grade budget \(g=j-\sum_{i\in I}w_i\). The derivative of \(\Phi\) itself has the same exponential times the cosine shifted by \(s\pi/2\), where \(s\) counts imaginary indices \(Y,V,B\) in \(I\).

Expand successively in the table order. At a given variable of grade \(w\), take \(p=\max(0,1+\lfloor g/w\rfloor)\). For each \(a=0,\ldots,p-1\), keep power \(a\) with divisor \(a!\) and continue to the next variable with budget \(g-aw\). The remaining error term terminates this branch with power \(p\) and divisor \(p!\). Indeed along this Taylor segment \(W+U\le0\), since \(W\) is expanded to zero before \(U\). Hence the exponential can be bounded by one. At \(p=0\) use the unexpanded function. If the net number of imaginary derivatives, including the current and earlier Taylor powers, is odd, the trigonometric factor is bounded by the sum of the moduli of remaining imaginary arguments. Include the present argument if imaginary, with an extra divisor \(p+1\) when selecting it. This follows from the mean Taylor parameter \(1/(p+1)\) in the integral remainder. This is the routine 'remainders'.

In each resulting term let \(w_{\rm tot},d_{\rm tot}\) sum the grades and degrees of all powers, including the derivative list and any extra sine factor. Multiply the indicated derivative constants by the supremum column for each Taylor power, then divide by the prescribed divisors. Finally multiply by
\[
  48^{-(w_{\rm tot}-2+b)}L_{d_{\rm tot}+2b}
\]
with \(b=0\) on the first line and \(b=1\) on the second. This uses (4), \(h\le1/48\), and division by \(F/N\) or \(\sqrt{\Delta F/N}\), respectively. Each total grade is even and exceeds the polynomial cutoff. The rational checks bound the three contributions by \(.599,.149,.069\), which proves (7).

## 5. Exact retained contractions

We record the angular comparisons before assembling the estimates. Let \(S=E g^4\). We have
\[
 C-C_*=-D+\Delta/3,\qquad S-S_*\ge-4D/3+2\Delta/3 .
\]
For the second identity with inequality, square \(\epsilon=(g-1)(g+1/3)=g^2-2g/3-1/3\) and average. Equality holds for tetrahedral data. Also \(E\epsilon^2\le2D\), so
\[
 Q=\tfrac23 M^2+ E[\epsilon u v^\top],\qquad
 -.54\sqrt{D\Delta}\le {\rm tr}(HQ)\le .5\Delta+.54\sqrt{D\Delta}.    \tag{8}
\]
Indeed \(Q=E[g^2uv^\top]\), and \(E(u^\top H v)^2\le\|M\|_{\rm op}^2\Delta\). For the main term use \({\rm tr}(HM^2)=2\Delta/3+{\rm tr}(H^3)\) and (1).

The angular contractions used here are
\[
\begin{array}{ll}
 \langle a_e^2\rangle=2\Delta/15,&\langle a_e m_4\rangle=12\Delta/105,\\
 \langle m_3^2\rangle=6C/105,&\langle a_e m_3^2\rangle=36{\rm tr}(HQ)/945,\\
 \langle m_4^2\rangle=(9+72{\rm tr}(M^2)+24 S)/945,&
 \langle m_3 m_5\rangle=60 C/945,\\[2pt]
 11!!\langle m_4 m_3^2\rangle
 =18C+216{\rm tr}(MQ)+216 E\|T[u,u]\|^2,\\
 13!!\langle m_3^4\rangle
 =756 C^2+648{\rm tr}(Q^2).
\end{array}                                                       \tag{9}
\]
Here \(T[u,u]=E_v(v\cdot u)^2v\). The entries follow by Gaussian pairing, dividing each mean of degree \(2d\) by \((2d+1)!!\). For the first three lines, pairings tracing \(H\) or a cubic tensor vanish. In the fourth line the number of edges between the cubic tensors can be three, two or one, giving \(18,216,216\) pairings respectively.

For the last line view the four cubic factors as vertices of a loopless 3-regular multigraph. Opposite edges have the same multiplicity. The triples \((3,0,0),(2,1,0),(1,1,1)\) up to permutation give \(108,1944,1296\) pairings. The corresponding contractions are \(C^2,{\rm tr}(Q^2),J_4\), where \(J_4\) is the mean of the six-edge product on four independent labels. Multiply the vanishing four-vector Gram determinant by \(g_{12}g_{34}\). Terms with fixed points average to zero by balance. The three double transpositions give \(C^2+2{\rm tr}(Q^2)\), and the six negative four-cycles give \(-4{\rm tr}(Q^2)-2J_4\). Substitution gives (9).

In particular \(E\|T[u,u]\|^2\ge (E\, u\cdot T[u,u])^2=C^2\), and \({\rm tr}(Q^2)\ge C^2/3\). Both attain equality on the tetrahedron by symmetry. Thus the differences in the last two lines of (9), keeping the indicated factors on the left, are at least
\[
       -186D-117\sqrt{D\Delta},\qquad -432D.                         \tag{10}
\]
Indeed \(C_*=2/9\) gives \(C^2-C_*^2\ge-4D/9\). Use \({\rm tr}(MQ)=C/3+{\rm tr}(HQ)\) and (8).

## 6. Summation

Write \(P=\Delta,\ R=D/N,\ Z_1=\sqrt{\Delta F/N}\). Decompose
\[
 e^A\Phi-\Phi_*=(e^A-1-A)\Phi+A\Phi_{\le2}
 +(\Phi_{\le4}-\Phi_{\le4,*})+A R_2+(R_4-R_{4,*}).
\]

First, \(e^A-1-A\) lies between \(A^2/2-|A|^3/6\) and \(A^2 e^{A_+}/2\). By (5),
\(1-\Phi\le (.096x^4+x^6/288)/N\), and \(|A|\le .022 x^2\). Thus the integrated first term is at least
\[
 P\left(\frac{33}{60}-\frac{.022\cdot458}{180}
       -\frac{.096\cdot10100+190000/288}{60N}\right)>.47P
\]
when \(P>0\), with the non-strict bound always.

Second, the mean of \(A\) is zero. The means of \(AU\) and \(-AB^2/2\) integrate to
\[
       -\frac{I_6}{70N}P-\frac{I_8}{945N}{\rm tr}(HQ)
       \ge -.005P-.08Z_1
\]
by (8) and \(h\le1/48\).

Third, \(U,W\) have the same angular means for all probability laws on the unit sphere. The term \(-B^2/2\) contributes
\[
      \frac{I_6}{315N}(D-\Delta/3)\ge1.11R-.001P.
\]
The remaining four terms contribute at least
\[
 -\frac{I_8}{N^2}\left(\frac{32}{32\cdot945}+\frac4{945}\right) D
 -\frac{I_{10}}{72\cdot10395N^2}(186D+117\sqrt{D\Delta})
 -\frac{432 I_{12}}{1944\cdot135135N^2}D\ \ge\ -.04 F/N
\]
by (9)–(10), (4), and \(2\sqrt{D\Delta}\le F\).

Finally subtract the errors in (7) and the outer interval bound from Section 2. This yields
\[
 {\cal J}-{\cal J}_*\ge .464P+1.11R-.80 F/N-.15Z_1 .
\]
Since \(2 Z_1\le P+F/N\) and \(F/N=P/N+R\), (3) follows. Any array with probability at most the tetrahedral value must therefore have \(D=0\). Each distinct pair of directions then has dot product \(-1/3\), and balance forces exactly \(k\) copies of each direction. This proves the claim.

Run the arithmetic for (7) with a standard Python interpreter.

~~~sh
python3 -I -B cap.py
~~~
