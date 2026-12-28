# Twelve-spin certificate review

I checked [the argument](modules/PROOF.md), digest prefix
29fb45f675d4, against the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9169).
The conclusion covers the complete finite case \(k=3\) with repetitions.
Its proof does not settle all \(k\ge4\). I found no gap in the twelve-spin
result.

## 1. Reduction and equality

The Gaussian radial sixth moment of the squared radius is
\(2^6\Gamma(8)/\Gamma(2)=2^6\,7!\). The pairing factors use bilinear
contraction. With \(F_3=1+18+54+20=93\), the proposal gives
\(p_*=496/8505\), hence \(K_*=507904/280665\).
A balanced collinear array has six of each sign and \(p=1/7>p_*\).
It cannot be a minimizing exception.

At any other minimizer the symmetric matrix
\(12I-\sum u_i u_i^\top\) has positive quadratic form on every
nonzero w, by the squared transverse lengths. The displayed
simultaneous velocities therefore span the quotient by the linearized
balance kernel. For each matched pair the factor derivative is
\(-(1-g_{ij}) w\cdot(u_i+u_j)\), even at collisions.
Each full product has zero derivative by balance.
The balance level is a regular submanifold here. This proves
stationarity on the whole sphere product. It legitimizes each
single-site tangent test even with several sampled indices equal.
The certificate inequality is required only at such minimizers.

If \(D=0\), the only two possible dot products are \(1,-1/3\).
The former means actual coincidence. Balance dotted against any one
direction gives \(r-(12-r)/3=0\), so every class has multiplicity
three. The four distinct directions have the regular tetrahedron
Gram matrix. Its span has dimension three, hence an orthogonal map
identifies them. An odd vertex permutation reverses orientation,
allowing a proper rotation. This also exhausts equality cases since
any array attaining \(p_*\) is itself a minimizer.

## 2. Graph estimate, with a stronger constant

For any \(N=4k\ge12\) and any loopless multigraph with e edges one has
\[
   |m_G-m_G^*|\le
       \max\{9N^3/8,\ e^2+3e\}\,D .
\]
Indeed \(D\ge16/(9N^3)\) gives the result by the bound two.
Otherwise symmetry and the zero diagonal give
\(\sum_j f(g_{ij})\le N^2D/2\) for each i.
When \(g_{ij}\ge1/2\), the squared distance obeys
\[
   2(1-g_{ij})\le(72/25)f(g_{ij})<64/(25N)<1/4 .
\]
Two consecutive such distances imply an endpoint distance below
one by the triangle inequality. The classes are well-defined.
Use the proposed ideal matrix h. The bound \((g_{ij}-h_{ij})^2\le
2f(g_{ij})\) follows separately on the two regions.
By balance the square of a row sum of h is at most \(N^3D<16/9\).
Each row sum is \(4(r-k)/3\), so all classes have size k.

In a first variation the conditional product of the other h factors
is constant separately for equal and unequal classes. Its modulus is
at most one. Since g and h have zero mean, only twice the same-class
mean absolute error is needed. This costs at most \(4D\) per edge.
Telescoping twice keeps every other factor at either g or h,
of modulus at most one. Any two edge errors cost at most \(2D\)
by Cauchy–Schwarz, including parallel edges with identical labels.
There are \(\binom e2\) such positions. This proves the claim.
The submitted \(20000D\) estimate has ample room since the stronger
constant here for \(N=12,e\le9\) is 1944.

## 3. Checking algebra and computation

The input SHA-256 digests coincide with the two full digests in §6.
I ran the unchanged verifier with Python 3.15.1 via
`python3 -I -B check.py` in its directory. It exited successfully,
with 12 blocks, 515 positive pivots, 699 minors, five stationary
identities and 1316 nonzero residual coefficients. It checked the
tetrahedral residual exactly zero. The nonconstant norm was exactly
\(178520030952281/105875000000000000000000\).

* The symmetric packed elimination updates only the lower trailing
  submatrix. It preserves the pivot column and uses exact divisions
  by the preceding determinant. The bordered determinant identity
  therefore checks strict positivity of Q. The sparse multiplication
  reconstructs \(HQH^\top\). Off-diagonal contraction terms are doubled.
* I checked the data types and nonnegative indices independently.
  Conditional labels use indices below four. The two copies of the
  auxiliary labels start at offsets 4 and \(4+\mathrm{width}\).
  The rank-two contraction has the two cross terms with coefficient
  3 and the two trace marks paired internally with coefficient
  \(-2\). Loop erasure uses the unit norm.
* [projection.py](projection.py) computes each exchange projection
  independently on matrix units, then compares the resulting quadratic
  form to every coefficient from the verifier's distinct-label rules.
  For a row-sum vector R after parity projection and diagonal deletion,
  subtract \(p_i+\epsilon p_j\). The symmetric case gives
  \(p_i=(R_i-\sum R/[2(N-1)])/(N-2)\). In the antisymmetric case take
  \(p_i=R_i/N\). These subtractions are orthogonal to every matrix
  with zero row and column sums. All 20,736 coefficients for each sign
  matched in exact arithmetic under `python3 -I -B projection.py`.
* In the graph recursion the prefix records edge multiplicities from
  the current vertex to all later cells in their new order.
  Every descendant keeps this cell order. The joined row is a valid
  relabeling, even if tied cells are split later. Missing an isomorphism
  would only prevent combination. Removing degree-one vertices by
  setting their moments to zero is valid after deletion of loops.
* The rank sums use all signed permutations with shared labels.
  In the normalized symmetric polynomial expansion each partition
  part uses an independent site. The scalar Gaussian moment is
  \((N-d-1)!!\), with the empty product for \(d=N\).
  For a tangent test one must differentiate before dropping the first
  power sum. The implementation uses \(-N\) times the coefficient
  with \(d-r\) partition degree but the **original d** scalar moment.
  One marked leg and \(r-1\) fixed copies give d Gaussian legs again.
  The extra edge and reversed signs match the stated tangent velocity.
  The fresh offset exceeds all labels in every stationary record.
* The tetrahedral routine adds each contracted equality edge with
  factor four, and the other option with factor minus one.
  A component of size j has equality probability \(4^{1-j}\), including
  j equal to one. This exactly implements the test with the constant
  term retained.

Consequently the residual costs at most \(20000\cdot10^{-8}D\),
strictly less than \(10^{-3}D\) for positive D. With the sharper
bound and actual norm the certified coefficient at a minimizer is
also larger than \(0.000996\). I did not repeat the floating-point
certificate search or the larger-N experiments. Neither enters the
twelve-site verification.

## 4. The separate sixteen- and twenty-site certificates

I subsequently checked [MORE.md](modules/MORE.md) 2d567eaa54b2.
The digests of all three inputs matched. The integer checks completed
successfully for 16 and 20 under Python 3.15.1. The runs reproduced
the two exact residual norms and all block, pivot, rank and graph
counts of §3. I separately checked the integer input and label ranges,
the scale \(10^{22}\) and the target probabilities
\(9088/229635,\ 12032/413343\).

Here completeness of the enumerator in [check_more.py](scripts/check_more.py)
needs canonical labeling. At each recursion level an isomorphism
identifies the first cell, its choices and the resulting ordered
multiplicity refinements. Induction gives identical lexicographic
maxima. Pruning a smaller prefix preserves that maximum.
Deleting any one edge of a target gives one parent after removing
isolated vertices. The three augmentation types add this edge back.
If there is one new vertex, using the first fresh index suffices.
Each remaining edge can absorb at most two leaves, validating the
early rejection rule.

In (7) an ordinary vertex with r off-diagonal incidences and h loops
has labeled-leg weight \(-N(r+2h-1)!/(2^h h!)\).
A bundle of m parallel edges has a single global divisor \(m!\),
since the individual assignments at its two ends can be matched
in \(m!\) orders. The remaining vertex divisor counts automorphisms
of the loopless graph, with h summed independently at each vertex.
Pure-loop vertices form their own exponential series, whose derivative
gives the implemented recursion. As an independent cross-check I
evaluated this generator at 12 and added back \(9D/1000\) to align
its defect subtraction with the old objective. All 54 rational
coefficients agreed with the explicit Wick pairing generator.

The extra block at 20 uses three shared independent site indices
without exclusion. Both auxiliary label sets remain disjoint.
No stationarity condition is used. The residual estimate from §2
above is at most \(9000\cdot10^{-8}D\) in either case.
Hence (5) holds globally. This establishes the full cases
\(k=4,5\) including equality. The range \(k\ge6\) was not tested
in this review.
