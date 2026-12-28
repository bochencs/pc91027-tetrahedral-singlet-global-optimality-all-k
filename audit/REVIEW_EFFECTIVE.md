# Review of the effective cutoff

The revised [EFFECTIVE](modules/EFFECTIVE.md) 30de6d19f70d, [AXES](modules/AXES.md) d9cab1995777 and [cap.py](scripts/) a595fda4a88b pass my checks. These arguments settle all \(k\ge576\). Together with the smaller certificates available at review, the untreated range is \(6\le k\le575\).

## 1. Reduction to the near-isotropic case

The axis Fourier multiplier is \(1-\cos(2t)=2\sin^2t\), with the centered product and hemisphere normalization agreeing with the singlet probability in [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9169). At fixed two-entry sum, moving to the square of their difference preserves affinity of the success comparison. A minimizer with unequal interior entries forces both interval endpoints to be minimizers by concavity. Thus the reduction to a binomial law with deterministic trials is valid. The correction factor is \((r+2)/(2(x+1)(y+1))\) by the ratios of neighboring probabilities. Stirling costs \((1/x+1/y)/12=1/(6v)\). The rational comparison after the exponential tangent has exactly the stated positive excess. I checked the recurrence step for \(F_j/F_{j-1}\), the Gaussian limsup and the determinant inequality. In particular \(abc/\Delta\le a/6\le1/18\) when the eigenvalues of \(H\) are \((-a,b,c)\). The estimate implies (1).

For the cubic alignment the two Cauchy factors are \(E(1-t)|w|^2=1-A+p\) and \(E(1+t)|w|^2=1-A-p\). The two squared coefficients in the bound for \(\sqrt J\) sum to at most \(4.26+5/6<5.1\). For \(F<.01\) the last component costs at most \((.61+.303)^2(81/8)F<8.45F\). The tetrahedral average converts the full bound to a squared displacement at most \((9/4)17F<39F\).

The straight-chord argument in §2 needs equal assigned counts, which is now explicit in the revised draft. At unequal counts only the original array and the uniform repeated tetrahedron enter the product estimate. At \(N=2304\), \(200N^{9/2}e^{-.02N}<.00264\) and the expression decreases thereafter. The untruncated lower Gaussian moments are greater than \(33.44,350.25\). The two discarded tails are each below \(4\cdot10^{-7}\).

## 2. The Taylor comparison

The normalized real and imaginary remainder derivatives have moduli \(|z|^5/(1+r^2z^2)\) and \(|z|^6/(1+r^2z^2)\). The claimed second derivative bounds follow by differentiation. The odd suprema follow by subtracting multiples of the first moment, and the same subtraction under the integral gives (5). In (6) the difference of the two zonal harmonics has squared norm \(2(1-P_j(u\cdot v))/(2j+1)\). The four-vertex Gram matrix acts by \(1-P_j(-1/3)\) on zero-sum coefficient vectors before normalization. With the sharper second and third degree moments this gives respective upper bounds \(2.233,.557,2.012,.446,.319\) on the difference column.

I ran cap.py with assertions on. I also evaluated the sums independently by enumerating the first feature at which the Taylor budget is exceeded, and by using all ordered derivative pairs with weight \(1/2\). See [effective_check.py](effective_check.py). Expansion in \(W\) before \(U\) ensures a nonpositive real exponent everywhere on the remainder segments. If the cosine differentiations give odd parity, only the current and later arguments can occur in the sine. The current argument integrates against the Taylor remainder density with mean \(1/(p+1)\), including \(p=0\). The independent sums, rounded upward, are \(0.597799,0.147598,0.067781\) for the linear, quadratic and axis costs, respectively. This proves (7).

## 3. Pairings and final bound

My independent enumeration paired labelled slots and removed only vanishing traceless loops. The eight entries in (9) have multiplicities
\[
  2,\ 12,\ 6,\ 36,\ (9,72,24),\ 60,\ (18,216,216),\
      (3\cdot36,6\cdot324,1296).
\]
For the final contraction the Gram determinant gives \(2J_4=C^2-2\operatorname{tr}(Q^2)\). The four-cycles avoiding both distinguished edges contribute \(-2J_4\). The others contribute \(-4\operatorname{tr}(Q^2)\). Hence the two final coefficients are \(108+648=756\) and \(1944-1296=648\). The estimates \(\operatorname{tr}(MQ)\ge C/3-.54\sqrt{D\Delta}\), \(C^2-C_*^2\ge-4D/9\) give (10). The retained fourth-power terms lose less than \(0.03301F/N\), using the displayed integral caps. The first term of §6 gives over \(0.4822P\) for \(P>0\). The two negative coefficients of the second term have magnitudes below \(0.00435,0.07786\). These bounds leave the stated margin in (3). Finally \(D=0\) forces each dot product to equal \(1\) or \(-1/3\). Testing balance against each distinct direction gives mass \(1/4\) at it, hence the indicated equality case.
