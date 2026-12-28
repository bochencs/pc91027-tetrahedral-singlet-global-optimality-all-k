# Independent comparison of the graph target and the spin integral

I checked the degree-ten numerator and the change of variable in [BAND](modules/BAND.md) §§1–2. Erasing loops of a Wick graph with \(d+j\) pairs leaves at most \(d+j\) vertices contributing powers of \(N\), counting also the vertices erased entirely. The denominator is the first \(d+j\) odd shifts of \(N\). Multiplication by \(Q\) gives degree at most ten. Subtraction of the tetrahedral mean and the two defect terms preserves this degree. Substitution of \(N=(28+480t)/(1+t)\) turns a Lagrange factor \(N-a\) into \((28-a+(480-a)t)/(1+t)\). This justifies the normalized interpolation coefficients and their positive averaging weights. In particular the \(N=30,34,\ldots\) intermediate values need no nonintegral physical repetitions.

The following check uses exact rational numbers throughout. [arrays.py](arrays.py) imports the eleven targets under test from [check_band.py](scripts/check_band.py). It evaluates every graph independently of the target builder, as follows. For three weights \(w_i\ge0\) summing to one, use the four sign vectors
\[
       (\epsilon\sqrt{w_1},\delta\sqrt{w_2},\epsilon\delta\sqrt{w_3}),
       \quad \epsilon,\delta\in\{\pm1\}.
\]
An edge contraction assigns one of the three nontrivial characters of the sign group to the edge and contributes the corresponding weight. For a nonzero expectation the bitwise sum modulo two of the incident labels must vanish at every vertex. Assign labels to the chords of a spanning forest, then peel leaves. The missing label is uniquely determined. A zero required on a tree edge gives zero contribution. At the last vertex of each component conservation holds because every edge was counted twice. This gives the exact graph moment even with coincident vector directions.

Separately multiply the four linear factors in three formal variables and raise the product to the \(k\)-th power through degree twenty. Terms with an odd exponent integrate to zero on the sphere. For even exponents use the ratio of odd double factorials, restoring the coordinate weights and the signed radial projection factors. This computes the truncated spin expression without graph expansion. Subtract the similarly computed tetrahedral value and the two defect terms using the four possible independent dot products.

For each of the three weight ratios \(5:3:2,\ 7:1:1,\ 1:2:0\), all 4,446 graph moments were used. At each of the 114 physical sizes the resulting target agreed exactly with the integrated expression. This includes both interpolation endpoints and an array restricted to a plane. See [run output](arrays.log). Run `python3 -IB arrays.py` with Python 3.11 or later. These 342 comparisons supplement the general argument. They do not prove the graph inequality for arbitrary measures. The [independent band review](REVIEW_BAND.md) covers the positivity and angular estimates.

