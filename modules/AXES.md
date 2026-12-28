# A quantitative comparison with the second moment

Let \(N=2m=4k\), \(k\ge6\), and let the unit vectors sum to zero. Write
\[
 K=\frac{2^m (m+1)!}{(2m-1)!!}p,\qquad M=\frac1N\sum_i u_i u_i^\top,
 \qquad \Delta=\|M-I/3\|_F^2 .
\]
The tetrahedral value is \(K_*\). For every such array
\[
 K\ge \frac{(1+1/m)^2}{\sqrt{\det((1+3/(2m))I-M)}},
 \qquad K\le K_*\quad\Longrightarrow\quad \Delta<\frac{16}{5m}.       \tag{A1}
\]
The first inequality holds for every even \(N\ge24\). No lower bound on the smallest eigenvalue of \(I-M\) is needed.

## 1. A scalar convex minorant

For an axis \(e\), let \(z_i=e\cdot u_i\). Independently count successes with probabilities \((1+z_i)/2\). Let \(D_e\) be the probability of \(m\) successes less half the sum of the probabilities at \(m-1,m+1\). Its uniform spherical average is \(p\), as in #9169 §6. This also follows directly by Fourier inversion. Substitute the inversion angle \(2t\). The centered characteristic function is \(\prod_i(\cos t+i z_i\sin t)\), and the multiplier is \(2\sin^2t\). Averaging over \(e\) therefore gives the Haar integral of #9169 (1), using even \(N\) to restrict to a hemisphere.

Write \(w=1-\sum_i z_i^2/(2m)\) and \(c_m=(m+1)4^m/\binom{2m}{m}\). We claim
\[
        c_m D_e\ge (1+1/m)^2(w+3/(2m))^{-3/2}.                     \tag{A2}
\]
Hold the sum of any two entries \(z_i,z_j\) fixed and use their squared difference as parameter. By symmetry and separate affinity, the left side is affine. The right side is convex since \(w\) is affine. At the minimum of their difference on \(\sum z_i=0\) choose a vector with the fewest interior entries. If two interior entries differ, the parameter is interior. Concavity makes the endpoint with a boundary entry a minimizer too, which contradicts this choice. Hence all interior entries coincide.

After removing deterministic trials, let \(r=x+y\) trials remain, with required numbers \(x,y\) of successes and failures. Here \(x,y\le m\). If \(r>0\), both counts are positive integers and the common probability is \(x/r\). Set \(v=2xy/r=mw\ge1\). Binomial ratios give
\[
 D_e=\binom rx(x/r)^x(y/r)^y\frac{r+2}{2(x+1)(y+1)}.
\]
By the usual Stirling bounds with logarithmic error between zero and \(1/(12j)\), the binomial factor is at least \((\pi v)^{-1/2}\exp(-1/(6v))\). The central binomial bound \(\binom{2m}m\le4^m/\sqrt{\pi m}\) follows from the same bounds with lower error \(1/(12j+1)\), or Wallis' formula. Also
\[
 \frac{r+2}{2(x+1)(y+1)}
   =\frac1v\frac{1+2/r}{1+(2+2/r)/v}
   \ge\frac1v\frac{1+1/m}{1+(2+1/m)/v}
\]
by monotonicity in \(2/r\). It suffices that for \(q=1/v\in[0,1]\)
\[
 (1+3q/2)^3 e^{-q/3}\ge (1+25q/12)^2 .
\]
Replacing the exponential by \(1-q/3\) leaves difference
\(131q^2/144+9q^3(1-q)/8\). This proves (A2) because \(m\ge12\). If \(r=0\), then \(D_e=1\) and \(w=0\), so the same central binomial bound suffices.

Integrating (A2) yields the first part of (A1). Indeed, the uniform spherical mean of \((e^\top B e)^{-3/2}\) for a positive definite three-dimensional matrix \(B\) equals \((\det B)^{-1/2}\) by the volume of its unit ellipsoid.

## 2. The tetrahedral comparison

The tetrahedral values satisfy \(K_*<(3/2)^{3/2}\). To see this, recall \(F_j=\sum_{a=0}^j\binom ja^2\binom{2a}a\) from #9169. By the formula for \(K_*\) in [MORE.md](MORE.md), strict increase at step \(j\) is equivalent to
\[
 F_j/F_{j-1}>b_j=9(4j-1)(4j-3)/(16j^2).
\]
This holds at \(j=3\), and the recurrence of #9169 §5 propagates it for \(j\ge4\), since
\[
 \frac{10j^2-10j+3-9(j-1)^2/b_{j-1}}{j^2}-b_j
 =\frac{128j^2-544j+479}{16j^2(4j-7)(4j-5)}>0.
\]
For the limit use #9169 §10, or the arithmetic-geometric mean bound on the absolute Haar integrand for the tetrahedron. In polar angle \(t\in[0,\pi/2]\) this bound is \((1-2\sin^2t/3)^m\). With \(s=\sqrt m\, t\), Stirling and dominated convergence bound the limsup of \(K_*\) by
\(4\pi^{-1/2}\int_0^\infty s^2 e^{-2s^2/3}\,ds=(3/2)^{3/2}\).
Here \(\sin t\ge 2t/\pi\) supplies domination.

Write \(H=M-I/3\), \(z=2/3+3/(2m)\). Then
\[
 \det(zI-H)=z^3-z\Delta/2-\det H\le z^3-(z/2-1/18)\Delta.
\]
For negative determinant the eigenvalues are \((-a,b,c)\) with \(b,c>0\), \(b+c=a\le1/3\). Thus \(abc\le a^3/4\le\Delta/18\). If \(K\le K_*\), the first part of (A1) now gives
\[
 \Delta < \frac{z^3-(8/27)(1+1/m)^4}{z/2-1/18}<\frac{16}{5m}.
\]
For the last step put \(h=1/m\le1/12\). After clearing the denominator the difference on the right is
\(h(2/27-29h/90-473h^2/216+8h^3/27)>0\).
