# Twelve balanced spins have a unique tetrahedral minimizer

**PC-91027, the full case \(k=3\).** Let \(u_1,\ldots,u_{12}\) be any twelve unit Bloch vectors with zero sum, with repetitions allowed. The probability \(p\) of measuring total spin zero in the product state satisfies
\[
 p\ \ge\ \frac{496}{8505}.
\]
Equality holds exactly for three copies of each vertex of a regular tetrahedron, up to simultaneous rotation and permutation.

Zhang and Cui [proposal #9169] proved strict local minimality for each \(k\ge3\) and eventual global uniqueness, without an explicit cutoff. Qian [#10041] treated unions of antipodal pairs. Kuang [#10258] treated support on at most three directions. The theorem covers all twelve-site arrays, including nonisotropic arrays with twelve different directions. This proof leaves the unrestricted problem at \(k\ge4\) open.

## 1. A constrained minimizer is stationary on the whole product of spheres

Write \(N=12\), \(g_{ij}=u_i\cdot u_j\). Use the normalization
\[
 K=\frac{2^6\,7!}{11!!}\,p
   =\frac1{11!!}\sum_{\mathcal M}\prod_{\{i,j\}\in\mathcal M}(1-g_{ij})
   =\frac1{11!!}\mathbb E\prod_{i=1}^{12}(s+i_{\rm c}\,x\cdot u_i),
 \qquad i_{\rm c}^2=-1.                                      \tag{1}
\]
The sum runs over perfect matchings and \(s,x_1,x_2,x_3\) are independent standard real Gaussians. These are the pairing and Haar formulas of #9169. Indeed, the normalized Gaussian direction is Haar on \(SU(2)\) in quaternion coordinates. Averaging the twelve-fold tensor power projects onto its invariant subspace. The Gaussian radial moment is \(2^6 7!\), and Wick contraction gives \(1-g_{ij}\) for each pair.

For the repeated tetrahedron the value is
\[
 K_*=\frac{(4/3)^6(3!)^2}{11!!}\sum_{a+b+c=3}{3\choose a,b,c}^2
     =\frac{507904}{280665}.
\]
For a nonzero matching, counts on opposite tetrahedral edges must be equal. Partition the three labels in each group by their partners' groups and then match each pair of blocks. This gives the sum above.

A balanced minimizer exists by compactness. If all vectors lie on one axis, there are six of each sign and \(p=6!/7!=1/7\). Thus assume the minimizer is noncollinear. For any \(w\in\mathbb R^3\) take velocities
\[
 v_i=w-(w\cdot u_i)u_i.
\]
Then \(\dot g_{ij}=(1-g_{ij}) w\cdot(u_i+u_j)\). The product rule in every matching gives \(\dot K=-K w\cdot\sum_i u_i=0\), including when a factor vanishes. The derivative of the balance map on these velocities is \((NI-\sum_i u_i u_i^\top)w\). This matrix is positive definite by noncollinearity. Hence the constraint is regular, and any tangent velocity differs from one of the displayed velocities by a vector tangent to the balanced manifold. The differential of \(K\) vanishes on both spaces. In particular one may vary any single site in any tangent direction.

## 2. A geometric bound on all residual terms

Use independent uniform site indices \(I,J\). Take the defect of #9169, equation (9),
\[
 D=\mathbb E\,f(g_{IJ}),\qquad f(x)=(1-x)(x+1/3)^2,\qquad
 D=\frac19+\frac13\mathbb E\,g_{IJ}^2-\mathbb E\,g_{IJ}^3.
\]
The last formula uses balance. The defect vanishes precisely at the repeated tetrahedron. Indeed distinct directions then have dot product \(-1/3\). Dotting balance with each direction forces each multiplicity to be three. A reflection of a regular tetrahedron can be realized by a rotation and a relabeling.

For a finite loopless multigraph \(G\), let \(m_G\) be the mean of its edge product, using independent uniform site indices at its vertices. Write \(m_G^*\) for the tetrahedral value. For every such graph with at most nine edges,
\[
                 |m_G-m_G^*|\le 20000 D.                       \tag{2}
\]
This is immediate when \(D\ge 10^{-4}\). Otherwise each \(f(g_{ij})<144/10000\). Declare indices equivalent if \(g_{ij}\ge1/2\). Such pairs have
\(1-g_{ij}\le(36/25) f(g_{ij})\), so their Euclidean distance is less than \(1/4\). Transitivity follows from the triangle inequality.

Define \(h_{ij}=1\) on each class and \(-1/3\) between classes, and put \(e_{ij}=g_{ij}-h_{ij}\). For every pair \(e_{ij}^2\le 2 f(g_{ij})\). Thus
\[
 \left|\sum_j h_{ij}\right|\le\sqrt{12\cdot 2\cdot144D}<4/3.
\]
For a class of size \(r\) this row sum is \(4(r-3)/3\). All classes therefore have size three and \(h\) is a repeated tetrahedral Gram matrix.

Expand each product from \(h\) to \(g\) through first order. Its remaining absolute error is at most the sum of \(|e_a e_b|\) over unordered pairs of edge positions. This follows by telescoping the product, then telescoping the earlier factors of each summand once more. Each pair contributes at most \(2D\) in expectation, by Cauchy–Schwarz. In a first-order term, condition on the two endpoint labels of the differentiated edge. The mean of the remaining \(h\)-product depends only on whether their classes agree, by permutation symmetry of the four classes. Its modulus is at most one. As \(\mathbb E e_{IJ}=0\), the contribution is at most \(2\mathbb E[|e_{IJ}|\mathbf1_{\{h_{IJ}=1\}}]\le4D\). Summing gives at most \(108D\) in this regime, proving (2).

## 3. Certificate identity

The two files needed are [check.py](check.py) and [certificate.json.gz](certificate.json.gz). Run the following in their directory with Python 3.11 or newer.

~~~sh
python3 -I -B check.py
~~~

The verification uses only standard-library integer and rational arithmetic. At every balanced array the checked identity is
\[
 K-K_*-\frac{D}{1000}
 =\frac{\displaystyle\sum_{\rm blocks}\operatorname{tr}(H Q H^\top A)
      +\sum_{\rm rank} cZ+\sum_{\rm stat}cZ}{10^{20}}
    +\sum_G r_G m_G .                                          \tag{3}
\]
The integer matrix \(H\) and symmetric integer matrix \(Q\) are stored for each block. Section 4 gives \(A\succeq0\). Rank terms vanish everywhere and stationary terms vanish at any balanced minimizer by Section 1. The remaining coefficients pass these exact tests,
\[
 |E(G)|\le9,\qquad \sum_G r_G m_G^*=0,\qquad
 \sum_{G\ne\varnothing}|r_G|
   =\frac{178520030952281}{105875000000000000000000}
   \le 10^{-8}.                                                \tag{4}
\]
In particular no estimate of the smallest positive eigenvalue of an approximate matrix is needed. By (2)–(4), at a balanced minimizer
\[
      K-K_*\ \ge\ (10^{-3}-20000\cdot10^{-8})D
              =\frac{D}{1250}.
\]
The tetrahedron is feasible. Hence \(D=0\) at every minimizer, proving the theorem. This argument uses the displayed quantitative bound only at minimizers.

## 4. Why the twelve blocks are positive

Each block record gives a key \((k,t,\epsilon)\), seeds, \(H\), and the lower triangle of \(Q\) in row order. Here \(k\) denotes tensor rank only within this section. An input seed is a multigraph and an ordered list of \(k\) vertex marks. Multiply the edge monomial by the tensor
\[
 1\quad(k=0),\qquad u\quad(k=1),\qquad
 \sqrt6\left[\frac{uv^\top+vu^\top}{2}-\frac{u\cdot v}{3}I\right]\quad(k=2),
\]
where \(u,v\) are the vectors at marked vertices. Average over independent site indices for all vertices except the first \(t\), numbered from zero. Denote this conditional tensor by \(Y\). Use Euclidean or Frobenius inner products. At rank two the contraction with the tensor at \(a,b\) is
\[
  3(u\cdot a)(v\cdot b)+3(u\cdot b)(v\cdot a)-2(u\cdot v)(a\cdot b).
\]
The two conditional means use independent auxiliary labels in every contraction.

For \(t=0\), \(A\) is the Gram matrix of the tensors. For \(t=1\), center \(Y_i\) by subtracting its uniform mean and use the mean inner product over \(i\). For \(t=2\) use uniform ordered distinct pairs. Write
\[
 U_{ij}=\frac{Y_{ij}+\epsilon Y_{ji}}{2},\qquad
 B_i=\frac1{N-1}\sum_{j\ne i}U_{ij},\qquad b=\frac1N\sum_i B_i,
 \qquad c=\frac{2(N-1)}{N-1-\epsilon}
\]
with \(\epsilon=\pm1\). Use the Gram matrix of \(U-L\), where
\[
 L_{ij}=b+\frac{c}{2}\left(B_i-b+\epsilon(B_j-b)\right).
\]
Both \(U\) and \(L\) have the prescribed exchange sign, since \(b=0\) when \(\epsilon=-1\). The row means of \(L\) are \(B_i\). Consequently \(U-L\) has zero row and column means, and is orthogonal to every seed's \(L\). Expanding the square gives
\[
 \mathbb E_{i\ne j}\|U_{ij}-L_{ij}\|^2
   =\mathbb E_{i\ne j}\langle Y_{ij},U_{ij}\rangle
    -c\,\mathbb E_i\|B_i\|^2+(c-1)\|b\|^2.
\]
Indeed, the covariance of centered row means at distinct indices is minus their mean square divided by \(N-1\). The routine `pair_rules` polarizes this expression, replacing each distinct-partner average by
\((N\mathbb E_j F_{ij}-F_{ii})/(N-1)\) with \(j\) uniform. This produces the coefficients with common denominator 605.

For every block, the verifier checks positive leading minors of \(Q\) by fraction-free symmetric elimination. By the bordered determinant identity each pivot is a leading principal determinant. The verifier also checks exact division at each step. The twelve blocks give 515 positive pivots. Thus \(Q\succ0\), \(H Q H^\top\succeq0\), and all traces in (3) are nonnegative.

## 5. Exact graph expansion

The empty graph represents one. Erase loops and isolated vertices. A vertex of degree one gives zero by averaging its label and using balance. Combine graphs after relabeling. The routine `ordering` orders vertices within degree classes by recursive splitting. Each output is an actual relabeling, so no test of a proposed graph isomorphism is assumed.

A rank record \((c,G,L,R)\) gives the mean of the graph monomial times \(\det(g_{i_u i_v})_{u\in L,v\in R}\). Both lists have length four. The verifier uses all 24 signed terms and the same label assignment for graph and determinant. All 699 such minors vanish in dimension three.

For the objective and the five stationary records put \(z_i=x\cdot u_i\), \(P(t)=\prod_i(1-t z_i)\), and \(p_j=N^{-1}\sum_i z_i^j\). At balance, expansion of the formal logarithm gives
\[
 [t^d]P(t)=\sum_{\substack{q\vdash d\\q_a\ge2}}
 \frac{(-N)^{\ell(q)}}{\prod_a q_a\prod_j m_j(q)!}\,\prod_a p_{q_a}.
\]
Here \(m_j(q)\) counts occurrences of part \(j\). For even \(d\) multiply this expression by
\[
           (-1)^{d/2}\frac{(N-d-1)!!}{11!!},\qquad (-1)!!=1,
\]
and take the Gaussian mean in \(x\). Sum over \(d=0,2,\ldots,12\) to get (1). Each part uses an independent fresh label, and each Wick pairing contributes one graph. Subtract \(K_*+D/1000\) as in Section 3.

For a stationary record \((c,a,b,G)\) sample the labels of vertices \(0,a,b\) and \(G\) jointly, with independent draws at distinct vertices. Vary only the site labeled \(i_0\), with fixed tangent velocity
\[
 V=g_{i_0 i_b}u_{i_a}-g_{i_0 i_a}u_{i_b}.
\]
This prescription applies even when labels coincide. Take \(Z\) to be \(N\) times the mean graph monomial multiplied by the corresponding derivative of \(K\), averaging the product over the sampled indices. To compute it, differentiate the full product before applying balance,
\[
 \dot P(t)=-P(t)\,(x\cdot V)\sum_{r\ge1} t^r z_{i_0}^{\,r-1}.
\]
For even \(d=2,4,\ldots,12\), each \(r=1,\ldots,d\) thus uses partitions of \(d-r\) in the previous expansion of \(P\). The Gaussian scalar factor still uses \(d\). The Wick list includes the extra vector from \(x\cdot V\) and \(r-1\) copies of \(u_{i_0}\). Multiply by the indicated extra edge of \(V\), its sign, and the graph monomial. These are precisely the terms computed in `derivative` and `add_stationary`.

After subtracting the right-hand trace and zero terms in (3), the verifier obtains 1316 nonzero residual coefficients. To test their tetrahedral value, substitute \(3g_{ij}=4\mathbf1_{\{\text{same class}\}}-1\). For any chosen set of equality edges on \(n\) vertices, its probability is \(4^{s-n}\), where \(s\) counts connected components including isolated vertices. This gives the exact second test of (4). The other tests use edge counts and rational absolute values.

## 6. Reproduction and scope

Only the verifier and compressed data enter the proof. The data were found by projecting Gram blocks into their kernels at the tetrahedron, solving a semidefinite problem, then correcting and rounding coefficients. No numerical optimizer is called by the verifier. The computation certifies a polynomial inequality on balanced stationary arrays. Section 1 explains why it suffices for the original constrained global minimum.

The SHA-256 digests of the two inputs are

~~~text
52d43e4b158a3746fc4847dd54a92c0f4315e3f7fb72c8eb76fdc0383e3642f6  check.py
4662a228e9200182e13e21dce3f3390e9455bfcbae18d1d929127745b7ce4bc4  certificate.json.gz
~~~
