# Independent review of the 28–480 spin interval

I checked [BAND](modules/BAND.md) d3dbd6971a91 and its [scalar script](scripts/tail_bound.py) f2315d3baca9, [interpolation](scripts/check_band.py) 54be3042f5b9 and [graph routines](scripts/check_partial.py) c002d8532383. The interval comprises every multiple of four from 28 through 480. I found no mathematical obstruction in (B1)–(B12). I used the cited results of AXES and TWENTYFOUR. I did not re-audit the independent small- and large-size proofs in this check.

## Alignment and the finite certificates

The original [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9169) uses all singlets with repetitions allowed. The Gaussian radial moment and scalar Wick pairing give the K and the signed \(q_j\) in BAND. The unordered tetrahedron admits an orientation-reversing permutation. Thus orthogonal equivalence gives the desired equivalence up to rotations and permutations.

The mean of the cubic tensor at a uniform tetrahedron rotated about one prescribed vertex is \(5/9\) times its value at the prescribed vertex. Its first variation at an optimum makes the two repeated-index entries equal for each remaining index. Tracelessness then gives the factor \(5/2\) in the sum of squared diagonal entries. In the pointwise sum of three squares, set \(a_i=u_i^2\) and use \(\sum a_i=1\). The terms without \(u_1u_2u_3\) reduce to \(1/9+3a_1a_2a_3\), and the cross term is \(-2u_1u_2u_3/\sqrt3\). These give the stated identity. The successive upper bounds from (B1) are below \(0.02742,0.013,0.012\). In the smaller range \(d<0.00164\) permits the final factor \(0.52\).

In (B2) the norm of \((b_j b_l)_i\) is at most \(|b|^2/\sqrt3\). The variation of the vertex probabilities has total absolute mass at most \(\sqrt3 |Ev|\), by the tetrahedral frame. In (B3) each vertex contributes \(a_i^2L/2\) at first order, using radiality and the chord constraint. The ordered distinct pairs at second order exclude \(\sum_i(a_i+\sqrt3)^2\) from the squared sum. Thus the combined cost is at most \((20+10\sqrt3)^2 L/2<2000F\) when \(0<F<.001\). Isolated labels integrate to one and leaves vanish by balance.

For (B4) the degree bound uses one N per original graph vertex, with degree at least two before deleting loops. After multiplication by the common denominator, each formal graph coefficient has degree at most ten. Interpolating the numerator on the eleven distinct nodes and then homogenizing produces precisely the multipliers in the verifier. It is valid to include sizes not divisible by four as formal interpolation nodes. The star law is independent of N. The signs of the constant, doubled and tripled edges come from \(D=1/9+E g^2/3-Eg^3\) and \(\Delta=Eg^2-1/3\). The two-label Gram projection uses independent labels. Its main, row and constant terms have weights \(1,-2,1\) on the symmetrized tensor, with zero constant in the antisymmetric case. The sixfold factor for tensor rank two is positive and implements the traceless symmetric projection. The four-by-four determinants vanish by rank three. The verifier checks positive pivots by fraction-free elimination. The loss \(10^{-7}\cdot2000F=.0002F\) leaves both coefficients claimed in (B4).

## Scalar tail and contour

The chord in squared variance majorizes V by convexity. Only its endpoint values use U, so no convexity of the geometric tail in squared variance is needed. The binomial-mode estimate and Vandermonde give the stated coefficients for \(j>32\). The normalized trace-free Gaussian moment bound and (A1) give the interval for \(6s^2\).

At \(N\le88\), \(Nd<.132\). The bounds \(B(.70)>.3462\), \(B(.80)>.4262\), \(B(.84)>.4620\) imply \(L\le1.15D_0\). Then (B2) gives \(.75(\sqrt{3\cdot.00024/8}+1.25\cdot1.15\cdot.00287)<.01021<1/88\). This is enough to force equal integral counts. In (B7) the tangent term is fixed by Euler's identity, with \(v_i\cdot(u_i-v_i)=-|u_i-v_i|^2/2\). The Hessian along the chord uses two velocity arguments, of mean projected squared norm \(L/3\). For (B8) the larger unequal-count D cost is at most \(10^{-9}\cdot480^3/4<.028\) in units of \(D/N\).

For degree three the unprojected difference is bounded using
\(4.5d^2+2.5(4.5d^2+\Delta/3)=15.75d^2+5\Delta/6\).
The invariant bounds at degrees three and four follow by division by the corresponding star norm. The degree-five invariant vanishes because its sole symmetric polynomial is divisible by the quadratic radial invariant. The ratio in the higher-degree difference bound is already below \(1.5\) at degree six and decreases thereafter after division by the degree. In (B9) the invariant projection applies to the linear term only, including for complex coefficients.

The variance lower bound in (B10) follows from \(E(YZ)=2R\cos\theta\,A+u_0 EZ^3\), with \(|EZ^3|\le A(1-A)\). The sector proportions sum to one. (B11) uses the real part of \(1-t^2 S\), which is positive. Orthogonality is still valid in complex \(L^2\). The ratio estimate is valid already at series index 96. The neglected angular terms satisfy
\(10\sum_{l\ge25}l^3(.31)^l\le 10\cdot25^3(.31)^{25}/(1-.31(26/25)^3)<10^{-7}\).
The same bounds apply after multiplying by the defect even at zero. The strict gain \(Nb_N>1.72>1.66\) and \(.449>.401\) closes this interval.

## Independent computation

Run the following with assertions enabled.

    python3 -I -B independent.py

[The script](independent.py) uses no data or functions from the original verifiers. It multiplies the actual linear projection factors of the four vertices, truncates at degree twenty and contracts each coordinate by its Gaussian moment. It evaluates the full tetrahedral value by three color counts. It uses direct binomial multiplication for the scalar extrema and integration by parts for the moments \(f_j\), with
\[
 (2j+1)f_j=(1/3+2s)^j+2j(1/3-s)f_{j-1}.
\]
It uses endpoint powers for the chord integral. The contour sum retains 96 series terms, uses the first 15 exponential terms in the denominator and rounds upward to multiples of \(10^{-18}\). The square root used for the attenuation lower bound is rounded downward. The comparisons use exact fractions. These changes give independent checks with different errors.

Both scripts passed all 114 sizes. The small range gave \(D<.002829\), \(\Delta<.000236\) and chord ratio below .956. The other 98 sizes gave \(D<.020323\), \(\Delta<.000165\), a late chord coefficient below \(2.089\cdot10^{-7}\), and the coefficients in (B12) below \(1.211572/N\) and .059266. The original and independent contour checks differ by less than \(2\cdot10^{-10}\) in their reported maxima.

I ran the original graph verifier on nodes 0 through 10 in one process with assertions enabled. All eleven passed. The maximum absolute residual coefficient sum occurred at node 10 and was below \(2.732\cdot10^{-8}\). This run verifies the supplied graph data. The separate computation above covers the scalar part.
