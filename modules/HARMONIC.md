# A Legendre expansion for PC-91027

**Theorem.** For all \(N=4k\ge484\) the repeated regular tetrahedron is the unique minimizer up to isometry and relabeling. In the region \(\Delta\le6.4/N\) one has
\[
             {\cal J}-{\cal J}_*\ge .1(\Delta+D/N).                \tag{H1}
\]
Here we use the normalization and notation of [EFFECTIVE.md](EFFECTIVE.md). The calculation uses [AXES.md](AXES.md), the alignment and contraction arguments of EFFECTIVE, and the rational inequalities in [stronger.py](stronger.py). All displayed finite decimals are exact.

## 1. Reduction and radial interval

By (A1), we need only treat the region in the theorem. Thus
\[
 h=N^{-1/2}\le1/22,\qquad \|H\|_{\rm op}\le .095,\qquad
 \|M\|_{\rm op}\le .429 .
\]
Estimate (2) of EFFECTIVE holds unchanged. Indeed the first bracket in the bound on \(\sqrt J\) there is at most \(4+.227/4+9(.095)/2<4.49\). Hence \(J\le5.33F\). For \(F<.01\), the contribution of the remaining component is at most
\((81/8)(6.33F+.303\sqrt F)^2<9F\) when \(F>0\), and zero when \(F=0\). For \(F\ge.01\) the previous \(10F\) bound applies.

Cut at \(r=.64\). In the outer interval the absolute bound on a product missing up to two factors in EFFECTIVE §2 is now
\[
 \exp(1-(1-.429)N(.64)^2/(2(1+.64^2)))\le \exp(1-.082N).
\]
The chord and unequal-count arguments there bound the difference by
\(200N^{7/2}e^{-.082N} F\le .002F/N\), by monotonicity and evaluation at \(N=484\).

## 2. The angular features

Put \(p_j(e)=E P_j(e\cdot u)\) with the Legendre normalization \(P_j(1)=1\). For \(q=r^2\) define
\[
 c_0(q)=\tfrac14\int_{-1}^1\log(1+qt^2)\,dt,\quad
 a_j=\frac{2^j}{j\binom{2j}j},\quad
 C_j(q)=E_s(1+qs)^{-j/2},
\]
where \(s\) has the beta distribution with parameters \((j+1)/2,(j+2)/2\). On the central interval
\[
 E\log(1+i r e\cdot u)
 = c_0(q)+\sum_{j\ge2}(-1)^{j+1}i^j r^j a_j C_j(q)p_j(e).
\]
Indeed balance removes the linear harmonic. For degree \(j\ge1\), project the absolutely convergent logarithm series onto \(P_j\). By Rodrigues' formula
\[
 \tfrac{2j+1}{2}\int_{-1}^1 t^{j+2l}P_j(t)\,dt
 =\frac{(2j+1)(j+2l)!}{(2l)!!(2j+2l+1)!!}.
\]
The first logarithm coefficient has magnitude \(a_j\). Dividing the remaining coefficients by the first gives the factors
\((-q)^l(j/2)_l((j+1)/2)_l/(l!(j+3/2)_l)\) with rising factorials, as in \(C_j\). In particular
\[
   1-\frac{j(j+1)}{2(2j+3)}q\le C_j\le1 .
\]

Extract \(N c_0(q)\) from the logarithm of the product. The real integrand after this extraction is \(e^A\Phi\), where
\[
\begin{aligned}
 A&=C_2 x^2 a_e/2,\quad a_e=m_2-1/3,\quad m_i=E(e\cdot u)^i,\\
 U&=-C_4 h^2 x^4(m_4-1/5-6a_e/7)/4,\qquad
 B=-C_3 h x^3m_3/3,\\
 \Phi&=e^{W+U}\cos(V+B).
\end{aligned}
\]
The sum of the remaining even harmonics times \(N\) is \(W\). The remaining odd harmonics times \(N\) give \(iV\). In particular \(\langle AU\rangle=\langle BV\rangle=0\) by orthogonality.

Normalize each of \(W,U,V,B\) by dividing by \(Nr^d=h^{d-2} x^d\), with \(d\) as in the table. For each normalized feature \(Z\) the columns bound its supremum norm on the segment of probability laws from \(\tau\) to \(\mu\), its two norms at the tetrahedron, and
\(\|Z(\nu)\|_2/\sqrt F,\ \|\Pi Z(\nu)\|_2/F\). Here \(\nu=\mu-\tau\), and \(\Pi\) averages over the full tetrahedral symmetry group. Norms refer to the uniform spherical law. All inequalities hold by multiplication also when the denominator is zero.

| Feature | \(d\) | Supremum | Star supremum | Star \(L^2\) | Difference | Invariant difference |
|---|---:|---:|---:|---:|---:|---:|
| \(W\) | 6 | .013 | .013 | .0037 | .13 | 2.2 |
| \(U\) | 4 | .039 | .02223 | .0098 | .2 | 5.4 |
| \(V\) | 5 | .028 | .00241 | .00064 | .041 | .52 |
| \(B\) | 3 | \(1/12\) | .0741 | .0376 | .32 | 8.4 |

For \(B\), use \(|z^3-3z/4|\le1/4\) and the cubic tensor estimate following EFFECTIVE (6). For \(U\), use \(m_2^2\le m_4\le m_2\le .429\). At the tetrahedron the vertices are the normalized sign triples of positive product in suitable coordinates. Thus \(|m_3|\le2/9\), \(m_4=(3-2\sum_i e_i^4)/9\). By the addition formula
\[
 \|p_{j,*}\|_2^2=\frac{1+3P_j(-1/3)}{4(2j+1)} .
\]
In particular \(p_{5,*}=0\). In fact \(\Pi p_5(\nu)=0\) as well. An invariant homogeneous polynomial of degree five is a symmetric polynomial of the four tetrahedral linear coordinates with sum zero. One can extend from their hyperplane by subtracting the mean. Thus the polynomial is a multiple of the product of the elementary symmetric polynomials of degrees two and three. The quadratic factor is radial, so the projection onto spherical harmonics of degree five vanishes.

For any \(j\ge3\), EFFECTIVE (6) gives
\[
 \|p_j(\nu)\|_2\le b_j\sqrt F,\quad
 b_j=\sqrt{\frac{39j(j+1)}{4j+2}}+\sqrt{\frac{117}{4j+2}}.
\]
A second bound is
\[
 \|\Pi p_j(\nu)\|_2\le t_jF,\qquad
 t_j=23\sqrt{\frac{j(j+1)(3j^2+3j-2)}{8(2j+1)}} .
\]
Indeed, join the nearest vertex to \(u\) by a shortest spherical geodesic. Its length is at most \(1.08\) times the chord length since the vertex has scalar product at least \(1/3\) with \(u\). This last fact follows from the inscribed ball of radius \(1/3\) in the regular tetrahedron. After projection the initial values are independent of the vertex and the first derivative vanishes by symmetry. For a unit-speed geodesic the squared \(L^2\) norm of the second derivative before projection is
\[
 \left.\frac{d^4}{ds^4}\frac{P_j(\cos s)}{2j+1}\right|_{s=0}
 =\frac{P'_j(1)+3P''_j(1)}{2j+1}
\]
by the addition formula. Taylor's inequality, (2) and \(39(1.08)^2/2<23\) give \(t_j\).

For \(j=4,5\) use the sharper difference bound from the following divisions, where \(f(z)=(1-z)(z+1/3)^2\).
\[
\begin{aligned}
 P_4(z)&=-5z^2/6+35z/27+29/54-(35/8)(z+1/3) f(z),\\
 P_5(z)&=7z^2/6+2z/9-7/18+(-63z^2/8-21z/8+7/2) f(z).
\end{aligned}
\]
Since \(E g^2=1/3+\Delta\) and \(E f(g)=D\), the increments of \(E P_4(g), E P_5(g)\) from the tetrahedron are at most \(3D,4F\), respectively. The latter uses \(-63z^2/8-21z/8+7/2\le4\). When only one of the two laws changes, the degree-four increment is at least \(-(35/6)8.5 F\), since the mixed second moment is unchanged and the mixed defect is at most \(8.5 F\) by (2) and its proof. The degree-five mixed increment vanishes. Subtracting twice the mixed increments and applying the addition formula bounds \(\|p_4(\nu)\|_2^2\) by \((3+2(35/6)8.5)F/9\) and \(\|p_5(\nu)\|_2^2\) by \(4F/11\).

Finally sum \(a_j(.64)^{j-d}(1,b_j,t_j)\) componentwise over even \(j\ge6\) with \(d=6\) and odd \(j\ge7\) with \(d=5\). The respective bounds are
\[
 (.013,.13,2.2),\qquad (.00241,.0255,.52).
\]
The function 'harmonics' in stronger.py sums the first six degrees of each parity, then uses the next term times \(4/3\). Indeed \(a_{j+2}/a_j\le1/4\), while both \(b_j,t_j\) grow by a factor below two per step for \(j\ge18\). The star \(L^2\) bounds for these sums follow by dividing the first component by \(\sqrt{13}\) and \(\sqrt{15}\), respectively. For \(V\) add degree five, using \(a_5=8/315\). This proves the table.

## 3. Positive radial measure and Taylor remainders

Use the measure
\[
  d\eta=\frac{x^2 e^{N c_0(q)}}{Z(1+r^2)^{N/2+2}}\,dx,\qquad r\le.64 .
\]
Let \(I_d=\int x^d\,d\eta\). Let \(L_d\) include the extra factor \(e^{.045x^4/N}\) and \(L_d^+\) both that factor and \(e^{.048x^2}\). Then
\[
\begin{aligned}
 I_4&>32,\quad I_6>334,\\
 (L_4,L_6,L_8,L_{10},L_{12})&<(37,400,5700,101000,2130000),\\
 L_8^+&<15600,\qquad L_{10}^+<491000 .
\end{aligned}\tag{H2}
\]
Indeed \(q/6-q^2/20\le c_0(q)\le q/6-q^2/20+q^3/42\), by integrating two Taylor bounds for the logarithm. Also
\[
 q-q^2/2+q^3/(3(1+q))\le \log(1+q)\le q-q^2/(2(1+q)).
\]
It follows that the density after removing \(x^2/Z\) is between \(e^{-(1/3+2/N)x^2}\) and \(e^{-x^2/3+.2 x^4/N}\). Integrating the lower bound up to \(x=12\) suffices, as in EFFECTIVE (4). For the upper bounds, expand \(e^{.245 x^4/N}\) through order thirteen in its argument. Bound the remainder by its fourteenth term times \(e^{.245(.64)^2x^2}\). Integrate each term over the positive half-line. For Gaussian rate \(s\) the normalized moment of order \(j\) is \((3s)^{-3/2}(j+1)!!/(2s)^{j/2}\) for even \(j\). The function 'bound' checks (H2) with rational upper bounds on the prefactors.

As in EFFECTIVE §4, set
\[
 \Phi_{\le2}=1+U-B^2/2,\quad
 \Phi_{\le4}=\Phi_{\le2}+W+U^2/2-BV-UB^2/2+B^4/24,\quad
 R_j=\Phi-\Phi_{\le j}.
\]
We have
\[
\begin{aligned}
 \left|\int \langle R_4-R_{4,*}\rangle\,d\eta\right|&\le .562 F/N,\\
 \left|\int \langle A R_2\rangle\,d\eta\right|&\le .142\sqrt{\Delta F/N}.
\end{aligned}\tag{H3}
\]
Here the exact calculation follows the rule of EFFECTIVE §4 with four variables \(W,U,V,B\) in this order. Use grades \(d-2\) from the new table and \(22\) in place of \(48\). The exponential at every Taylor intermediate point is at most \(e^{.045x^4/N}\) because \(.039+.013(.64)^2<.045\). Use the moment bound for \(L_d\) above. The axis still satisfies \(\|A\|_2\le .183 x^2\sqrt\Delta\). Thus the second derivative and axis sums use the difference and supremum columns as in EFFECTIVE. For the initial first derivative the coefficient at \(\tau\) is invariant. Hence replace the differentiated feature by its invariant projection. Use the invariant difference column, and bound the remaining powers with the star supremum column. One factor among the remaining powers can use the star \(L^2\) column by Cauchy–Schwarz. Use the smallest ratio of the latter two columns among factors present. This applies also to the extra factor for an odd trigonometric derivative. The exact bounds from stronger.py for the initial first derivative, second-order remainder and axis sum are respectively \(.229,.333,.142\). This proves (H3).

## 4. Retained terms

Use \(P=\Delta,\ R=D/N,\ Z_1=\sqrt{\Delta F/N}\) and the decomposition of EFFECTIVE §6. With our new bound on \(M\), the proof of (8) gives
\[
  -.61\sqrt{D\Delta}\le {\rm tr}(HQ)\le .52\Delta+.61\sqrt{D\Delta}.
\]
Here \((2/3)(2/3+.095)<.52\) and \(\sqrt2(.429)<.61\).

First, \(|A|\le.048x^2\), \(C_2^2\ge1-(6/7)q\), and
\[
 1-\Phi\le e^{.045x^4/N}(.045x^4+.0045x^6)/N .
\]
For the last estimate use \((1/12+.028(.64)^2)^2/2<.0045\). Thus the integral of \(\langle(e^A-1-A)\Phi\rangle\) is at least
\[
 P\left(\frac{32}{60}-\frac{6\cdot400}{7\cdot60N}
  -\frac{.048\cdot400}{180}-\frac{.045\cdot15600+.0045\cdot491000}{60N}\right)
 \ge .314 P
\]
by the same exponential bounds as in EFFECTIVE §6.

Second, in \(\langle A\Phi_{\le2}\rangle\) only the cubic pair contributes. By (9) its integrated value is bounded below by
\[
 -\frac{5700}{945N}(.52P+.61\sqrt{DP})\ge -.007P-.168 Z_1 .
\]

Third, subtract the star value in \(\langle\Phi_{\le4}\rangle\). The two linear terms vanish identically as angular means, as does the cross term \(\langle BV\rangle\). Using \(C_3^2\ge1-4q/3\), the term \(-B^2/2\) contributes at least
\[
   \frac{334-(4/3)5700/N}{315}R-\frac{400}{945N}P
       \ge 1.01R-.001P .
\]
The \(U^2/2\) term costs at most \(.013F/N\), since the degree-four division above gives a lower bound \(-6F\) for the increment in \(E P_4(g)\). Its cost is thus at most \(6 a_4^2 I_8 F/(18N^2)\).

For \(-UB^2/2\), write \({\rm diff}\) for the value minus its tetrahedral value. By (9) and \(E\|T[u,u]\|^2\ge C^2\),
\[
\begin{aligned}
 11!!\,{\rm diff}\langle (m_4-1/5-6a_e/7)m_3^2\rangle
 &\ge(90-118.8)(C-C_*)+(216-396\cdot6/7){\rm tr}(HQ)
       +216(C^2-C_*^2)\\
 &\ge -68D-74\Delta-76\sqrt{D\Delta}\ge -113F .
\end{aligned}
\]
Indeed \(C^2-C_*^2\ge-4D/9\). The cost of this term is at most \(113 I_{10} F/(72\cdot10395 N^2)\le.032F/N\). The last term \(B^4/24\) costs at most \(432 I_{12}D/(1944\cdot135135 N^2)\le.008F/N\) by (10) of EFFECTIVE, whose second inequality is independent of (1).

Finally subtract (H3) and the exterior bound. We obtain
\[
 {\cal J}-{\cal J}_*\ge .306P+1.01R-.617 F/N-.310 Z_1 .
\]
Using \(2 Z_1\le P+F/N\) and \(F/N=R+P/N\) gives (H1). Equality at the minimum forces \(D=0\), and balance then gives exactly the repeated tetrahedron.

Run all interval and Taylor sums in this note with a standard Python interpreter.

~~~sh
python3 -I -B stronger.py
~~~
