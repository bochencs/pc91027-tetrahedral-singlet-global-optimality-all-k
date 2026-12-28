# The unrestricted twenty-four-spin minimum

For \(N=24\) and \(m=12\), every balanced array satisfies
\[
                 p\ge\frac{12004352}{531972441}.
\]
Equality requires six copies of each vertex of a regular tetrahedron. We allow all unit vectors, including coincident ones. We use \(K,M,\Delta\) of [AXES.md](AXES.md), \(D\) of [PROOF.md](PROOF.md) §2, and a star for tetrahedral evaluation.

## 1. A degree-ten truncated certificate

For a uniform axis \(e\in S^2\), write \(z_i=e\cdot u_i\), \(A=N^{-1}\sum_i z_i^2\), and \(e_j(z)\) for the elementary symmetric polynomial. Angular averages are denoted by brackets. Averaging the radial Gaussian and independent scalar Gaussian in [PROOF.md](PROOF.md) (1) gives
\[
 K=\left\langle\sum_{j=0}^m q_j e_{2j}(z)\right\rangle,\qquad
 q_j=(-1)^j\frac{(2j+1)!!(N-2j-1)!!}{(N-1)!!}.
\]
Let \(P\) denote the angular average through \(j=10\). Put \(T=K-P=\langle25e_{24}-e_{22}\rangle\). We certify
\[
          P-P_*\ge .052D+.45\Delta,\qquad T_*<.0000071.          \tag{24.1}
\]
Run [check_partial.py](check_partial.py) with [partial-24.json.gz](partial-24.json.gz) in the same directory.

~~~sh
python3 -I -B check_partial.py 24
~~~

The verifier uses [MORE.md](MORE.md) formula (7) with summation limited to \(d+j\le10\). Each term with \(d+j\) Wick pairs has precisely \(2(d+j)\) spatial Gaussian factors. Thus the restriction gives \(P\) exactly, keeping the normalization at \(N=24\). The graph sum at the tetrahedron determines \(P_*\). Subtraction from the full tetrahedral value in [MORE.md](MORE.md) gives \(T_*=27882593/3952023264189\).

The certificate identity of [MORE.md](MORE.md) §3 applies with left side \(P-P_*-(5/(4N))D-.45\Delta\) and the scale recorded in the data. There are no stationarity constraints. For two marked labels only, take independent uniform labels with replacement. In the notation of [PROOF.md](PROOF.md) §4, set \(B_i=\mathbb E_j U_{ij}\), \(b=\mathbb E_i B_i\). The Gram matrix now uses
\[
 U_{ij}-B_i-\epsilon B_j+b,\qquad
 \mathbb E\|U_{ij}-B_i-\epsilon B_j+b\|^2
 =\mathbb E\langle Y_{ij},U_{ij}\rangle-2\mathbb E\|B_i\|^2+\|b\|^2.
\]
Indeed the centered tensor has zero row and column means. For antisymmetric tensors \(b=0\). Polarization gives exactly the coefficients in the verifier.

The check gives 13 positive blocks, 835 positive pivots, 17176 rank records and 4446 graphs. The residual vanishes at the tetrahedron. Its nonconstant absolute coefficient sum is
\[
 \frac{157090555771153974149}{446185740000000000000000000000}<10^{-9}.
\]
Thus its modulus is below \(15552\cdot10^{-9}D\) when \(D>0\), by (6) of [MORE.md](MORE.md). This proves (24.1).

## 2. A global bound for the last two terms

Fix the sum and sum of squares of the 24 real coordinates. Every symmetric multiaffine polynomial attains each extremum at a tuple with at most two distinct values. Indeed, among its extremizers minimize the sum of cubes. If three entries are distinct, vary their product while holding their first two elementary functions fixed. Both directions are possible since the three roots are real and simple. The objective is affine in that product, so it must be constant on this variation. The sum of cubes has slope three, a contradiction. We impose no individual bounds on the coordinates in this argument.

At \(A=1\) the two values, up to a common sign, are \(-1/\sqrt a,\sqrt a\) with multiplicities \(r,24-r\) for \(1\le r\le12\) and \(a=r/(24-r)\). For \(j=11,12\), put
\[
  b_{j,r}=\sum_{\ell=0}^r(-1)^\ell\binom r\ell
                \binom{24-r}{2j-\ell}a^{j-\ell}.
\]
These are the corresponding \(e_{2j}\). Direct substitution gives
\[
 -14\le b_{11,r}\le10,\quad -22/25\le b_{12,r}\le1,\qquad
 (25b_{12,r}+22)/4+3.7-b_{11,r}>0.
\]
It follows by homogeneity and the two-value argument that
\[
 |e_{22}|\le14 A^{11},\quad |e_{24}|\le A^{12},\qquad
 25e_{24}-e_{22}\ge -(3.7+22A)A^{11}-10/4^{11}.                    \tag{24.2}
\]
For the last inequality use the final positive expression if \(A\ge1/4\), and \(b_{11,r}\le10\) otherwise.

Set \(s=\sqrt{\Delta/6}\) and \(H=M-I/3\). Then
\[
 \langle A^j\rangle\le f_j(s)=\int_0^1(1/3+s(3t^2-1))^j\,dt.
\]
Indeed the Gaussian quadratic moment generating series for \(H\) is
\(\det(I-zH)^{-1/2}=(1-z^2\Delta/2-z^3\det H)^{-1/2}\), with argument \(z/2\). At fixed squared norm \(\Delta\) the trace-zero eigenvalues give \(|\det H|\le 2s^3\), by maximizing the product or the cubic discriminant. Thus each coefficient is bounded above by the one for \(\operatorname{diag}(-s,-s,2s)\). Passing to angular moments divides by positive radial factors. Expanding \(A^j\) around \(1/3\) proves the claim. The same series shows that \(f_j\) has nonnegative coefficients and no linear term, so it is convex as a function of \(\Delta\).

Assume henceforth \(K\le K_*\). From (A1) of [AXES.md](AXES.md) we have \(s<.211\). We obtain
\[
 .052D+.45\Delta\le T_*-T\le U(s)
 =3.7 f_{11}(s)+22 f_{12}(s)+10/4^{11}+.0000071 .
\]
Rational expansion gives \(U(0)<.000072\), \(U(.211)<.046\) and \(U(.008)<.000074\). Convexity first gives \(U(s)\le .000072+.18\Delta\) on the entire interval, whence \(\Delta<.000267\) and \(s<.008\). The chord on the shorter interval gives \(U(s)\le.000072+.006\Delta\), so
\[
                      D<.0014,\qquad\Delta<.00017.               \tag{24.3}
\]

## 3. Equal cluster sizes and a nearby regular tetrahedron

Put \(h_{ij}=(1+3g_{ij})/4\). Then
\[
 S=\sum_{i,j} h_{ij}^2(1-h_{ij})=N^2(27/64)D<.3402.
\]
Declare \(i,j\) neighbors if \(h_{ij}\ge.6\), counting each vertex as its own neighbor. On \([-1/2,1]\) we have
\[
 |\mathbf1_{\{h\ge.6\}}-h^2|\le(1.6/.36)h^2(1-h).
\]
The sum of the nonnegative defects in each row is at most \(S/2\) by symmetry and zero diagonal. Also
\(\mathbb E_j h_{ij}^2=1/4+(9/16)u_i^\top H u_i\). Since \(\|H\|_{\rm op}\le\sqrt{2\Delta/3}<.011\), every neighbor count differs from six by at most \((1.6/.36)\cdot.1701+(9N/16)\cdot.011<1\). Each is therefore six.

At most two unordered neighbor pairs have \(h_{ij}\le.9\), because each costs at least \(2\cdot.081\) in \(S\). Every component has at least six vertices, so contains a vertex with no such pair. Its six neighbors are mutually adjacent by the triangle inequality and \(1-h_{ij}=3|u_i-u_j|^2/8\). Their neighbor counts are exhausted. Hence there are four components of six vertices.

Let \(m_a\) be the four component means. Put \(d_i=u_i-m_{a(i)}\), \(V=\mathbb E_i |d_i|^2\), \(M_0=\mathbb E_i m_{a(i)}m_{a(i)}^\top=M-\mathbb E_i d_i d_i^\top\). Suppose that \(1-h_{ij}\le t\) within components and \(h_{ij}\le c\) between components. Then
\[
 \mathbb E[\mathbf1_{\rm in}(1-h)]=3V/16,\qquad
 \mathbb E[\mathbf1_{\rm out}h^2]\ge(9/16)\Delta+(2-t)3V/16 .
\]
The latter follows from \(\mathbb E h^2=1/4+(9/16)\Delta\) by subtracting the internal pairs. Consequently
\[
       V\le \frac{9D}{4((1-t)^2+(1-c)(2-t))}.                  \tag{24.4}
\]
In particular \(V\le2.25D\) initially. Since \(\|M_0-I/3\|_F\le\sqrt\Delta+V\), \(M_0\) is invertible. The four vectors \(v_a=(3M_0)^{-1/2}m_a\) form a regular tetrahedron. Their columns sum to zero and their frame operator is \(4I/3\), which determines their Gram matrix.

We may replace \(t,c\) by
\[
          18V,\qquad (3/4)\sqrt{48V}+3(\sqrt\Delta+V)
\]
respectively. Indeed \(|d_i|+|d_j|\le\sqrt{48V}\) for distinct indices, and \(m_a\cdot m_b=3v_a^\top M_0 v_b\). Applying (24.3)–(24.4) successively gives the following upper bounds.

| \(t\) | \(c\) | Bound on \(V\) |
|---:|---:|---:|
| .4 | .60 | \(2.25D\) |
| .057 | .342 | \(1.039D\) |
| .027 | .245 | \(.924D\) |

In particular \(\sqrt\Delta+V<.015\). The mean squared displacement from the tetrahedron satisfies
\[
 L=\mathbb E_i|u_i-v_{a(i)}|^2
 =V+\tfrac13\|\sqrt{3M_0}-I\|_F^2
 \le V+.8(\sqrt\Delta+V)^2
 \le .94D+1.6\Delta.                                            \tag{24.5}
\]
For the middle estimate use \(3/(1+\sqrt{1-3\cdot.015})^2<.8\).

## 4. A local bound for the last two terms

For a symmetric multilinear form on a real finite-dimensional Hilbert space its maximum absolute value on unit vectors equals the diagonal maximum. To see this, take a maximizing tuple maximizing also the squared norm of its sum. For a nonparallel pair \(x,y\), let \(t=x\cdot y\), \(a=(x+y)/|x+y|\), \(b=(x-y)/|x-y|\). Fix the other arguments. Then
\[
 F(x,y)=\tfrac{1+t}2 F(a,a)-\tfrac{1-t}2 F(b,b).
\]
Both diagonal evaluations must attain the maximum in absolute value. Replacing \(x,y\) by \(a,a\) or by \(-a,-a\) strictly increases the norm of the sum for one choice of sign. This proves the assertion.

Apply this to the polarizations of \(-e_{22}\) and \(25e_{24}\) on the balanced scalar subspace with norm squared \(N^{-1}\sum_i z_i^2\). Their norms are at most \(c_{11}=14,c_{12}=25\) by (24.2). Interpolate linearly from \(v_{a(i)}\) to \(u_i\). For every axis and along the chord the squared scalar norm is at most \(1/3+.011\) by convexity. The average squared norm of the projected velocity is \(L/3\).

For each degree \(2j\) term let \(T_j\) denote its angular average. At the tetrahedron the gradient with respect to each site is a common scalar multiple of its vertex by permutation and rotational symmetry. Euler's identity fixes the scalar as \(2jT_{j,*}/N\). Hence the first derivative on our chord equals \(-jLT_{j,*}\). Bound \(|T_{j,*}|\le c_j/3^j\). For the second derivative use the multilinear bound with two velocity arguments and the \(2j(2j-1)\) ordered choices of their positions. Taylor's inequality gives
\[
 |T-T_*|\le L\sum_{j=11,12}\frac{jc_j}{3^j}
      \left(1+(2j-1)(1+.033)^{j-1}\right)<.046L
\]
when \(L>0\), with equality zero for \(L=0\). By (24.1) and (24.5), our assumption \(K\le K_*\) implies \(0\ge K-K_*\ge .008D+.37\Delta\). Thus \(D=0\), proving the claimed uniqueness. The displayed minimum for \(p\) follows from the formula in [MORE.md](MORE.md).
