# Independent Legendre comparison check

[HARMONIC](modules/HARMONIC.md) f9665a655179 and [stronger.py](scripts/stronger.py) 9dc630d6516a pass my checks. This proves the stated bound for \(k\ge121\) using the axis argument and contraction counts checked in [EFFECTIVE](EFFECTIVE.md). This review gives no certificate for \(6\le k\le120\).

## 1. Features

With \(N=484\), the operator bound from \(2\Delta/3\) is below \(.095^2\) after squaring. The last component of the alignment has coefficient at most \((.633+.303)^2\,81/8<9\) at small defect. The outer decay exponent before rounding is above .08296.

Rodrigues projection gives the stated logarithmic factors. In particular the leading absolute coefficients at degrees \(2,3,4,5\) are \(1/3,2/15,2/35,8/315\). The beta parameters sum to \(j+3/2\), and the tangent bound gives \(C_2^2\ge1-6q/7,\ C_3^2\ge1-4q/3\). In the fourth feature the expression \(m_4-1/5-6a_e/7\) lies between \(m_2^2-6m_2/7+3/35\) and \(m_2/7+3/35\). With \(m_2\le .429\) this yields the \(.039\) entry after division by four. Its star \(L^2\) value is below .00970, the cubic below .03757. The vanishing degree-five invariant uses the full tetrahedral group, including odd permutations. The second derivative norm follows by differentiating the geodesic addition kernel twice in each argument. The maximal arc to chord ratio is \(\arccos(1/3)/\sqrt{4/3}<1.08\).

I checked the fourth- and fifth-degree divisions, including the mixed moment cancellation and the bounds \(3D,4F\). The two-step tail uses ratio at most \((1/4)(.64)^2\cdot2<1/4\). The even and odd tail suprema divided by \(\sqrt{13}\) and \(\sqrt{15}\) give the star \(L^2\) entries. The separate degree-five term adds only to the raw supremum and difference.

## 2. Radial and Taylor checks

The exact formulas for the Gaussian lower moments before removing \(x>12\) give \(32.3255\ldots,335.2623\ldots\) at \(N=484\). The same tail as in the previous review suffices. I ran stronger.py with assertions enabled. My [independent enumeration](harmonic_check.py) computes rational upper bounds on the shifted Gaussian prefactor by integer square roots. It sums over ordered pairs of derivatives with weight \(1/2\) and groups terminal terms by the first over-budget variable. Results rounded up are
\[
 (L_4,L_6,L_8,L_{10},L_{12},L_8^+,L_{10}^+)
  \le (36.391,399.406,5697.385,100490,2125631,15349,480053).
\]
The three error coefficients are below .228116, .331756 and .141817. Star projection remains valid with the extra sine factor because the undifferentiated coefficient at the star is invariant. For that factor the mean parameter is \(1/(p+1)\) only in the current variable. The later arguments keep their full weight.

The first retained coefficient is at least .31460. The negative coefficients in the second step have magnitudes below .00649 and .16725. The \(D/N\) coefficient from \(-B^2/2\) exceeds 1.01046. In the mixed quartic-cubic contraction the two algebraic coefficients are \(-28.8\) and \(216-396\cdot6/7\). The latter has negative sign, requiring the upper estimate on \({\rm tr}(HQ)\). The three residual costs are below .01282, .03151 and .00724 in units of \(F/N\). The last displayed subtraction in HARMONIC uses the conservative rounded constants. It leaves both coefficients above .1 after \(2Z_1\le P+F/N\), and the equality argument is unchanged.
