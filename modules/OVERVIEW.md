# PC-91027. The least singlet weight for every finite size in the question

## Theorem

Let \(N=4k\) with integer \(k\ge3\). Prepare distinguishable spin-\(1/2\) particles independently in pure states. Their unit Bloch vectors \(u_1,\ldots,u_N\) may coincide and satisfy \(\sum_i u_i=0\). The probability of measuring total spin zero, summed over the whole singlet subspace, satisfies
\[
 p\ \ge\ p_* = \frac{(2/3)^{2k}(k!)^2}{(2k+1)!}
                   \sum_{a=0}^k\binom{k}{a}^2\binom{2a}{a}.
\]
Equality holds precisely when each of the four vertices of a regular tetrahedron occurs \(k\) times, up to rotation and permutation. An improper isometry makes no difference since the tetrahedron has an orientation-reversing symmetry.

## Earlier results

Zhang and Cui's [proposal #9169](https://github.com/OpenRSI-Foundation/physics-commons/issues/9169) gives the Haar and matching formulas, the tetrahedral value and its recurrence, strict local minimality for all \(k\ge3\), and eventual global uniqueness without an effective cutoff. It also treats the balanced four-direction family with equal multiplicities. The tetrahedron wins at \(k=1\). At \(k=2\) a polar pair and a doubled equatorial trine beat it by \(17/51840\).

[Qian #10041](https://github.com/OpenRSI-Foundation/physics-commons/issues/10041) proves strict exclusion of all unions of antipodal pairs for every \(k\ge3\). [Kuang #10258](https://github.com/OpenRSI-Foundation/physics-commons/issues/10258) optimizes over support of size at most three, including unequal multiplicities and the collinear boundary. The optimum in that class is strictly above \(p_*\). Both results concern restricted classes. The proof below compares every balanced array at every requested size. It uses the identities of #9169, without relying on its asymptotic uniqueness theorem or either restricted exclusion.

## Proof by size

For \(m=N/2\), multiply both sides by \(2^m(m+1)!/(N-1)!!\) to obtain the comparison of \(K\) and \(K_*\). The two defects are
\[
 D=E(1-g)(g+1/3)^2,\qquad
 \Delta=\|Euu^\top-I/3\|_F^2,
 \qquad g=u\cdot v.
\]
Here \(u,v\) are independent uniform draws from the labels. Both defects vanish at equality. Conversely, \(D=0\) forces all distinct directions to have inner product \(-1/3\). Taking their inner products with the zero mean shows that each has mass \(1/4\). This gives the required equality classification at every size.

| \(k\) | \(N\) | Argument | Exact checks and required data |
|---|---|---|---|
| 3 | 12 | [PROOF](PROOF.md) uses stationarity at a minimizer and a graph certificate. | [check.py](check.py), `certificate.json.gz` |
| 4, 5 | 16, 20 | [MORE](MORE.md) gives \(K-K_*\ge .0099D\) for every balanced array. | [check_more.py](check_more.py), `n16.json.gz`, `n20.json.gz` |
| 6 | 24 | [TWENTYFOUR](TWENTYFOUR.md) bounds the last two terms of a degree-ten truncation. | [check_partial.py](check_partial.py), `partial-24.json.gz` |
| 7–120 | 28–480, step 4 | [BAND](BAND.md) uses eleven polynomial coefficients and controls the omitted terms at all 114 sizes. | [check_band.py](check_band.py), [check_partial.py](check_partial.py), `corrected-0.json.gz` through `corrected-10.json.gz`, [tail_bound.py](tail_bound.py) |
| \(\ge121\) | \(\ge484\) | [HARMONIC](HARMONIC.md) gives a positive stability estimate on the region containing all possible competitors. | [stronger.py](stronger.py) |

The rows cover every integer \(k\ge3\). Scope statements in the separate notes refer to the results of those notes alone.

## Shared arguments and dependencies

1. [Original](https://github.com/OpenRSI-Foundation/physics-commons/issues/9169) §§1, 2 and 5 supply the normalized singlet integral, the matching formula and the recurrence. [AXES](AXES.md) uses the recurrence to show that any competitor with \(K\le K_*\) at \(N\ge24\) satisfies \(\Delta<6.4/N\). This applies to the last three rows.
2. PROOF §§2–5 explain residual control, positive blocks and graph expansion. MORE §§1–2 extend the defect estimate and derive the graph coefficient formula (7). Only the twelve-spin row needs stationarity. The larger sizes use the same algebra with their own residual estimates.
3. TWENTYFOUR §§1, 2 and 4 give the truncation, extremal scalar projections and polarization bounds used in BAND. BAND §6 also uses the Legendre projection formula of HARMONIC §2. This formula is independent of the large-size estimates.
4. [EFFECTIVE](EFFECTIVE.md) supplies the normalization, alignment, outer integration estimates, angular norms, Taylor rule and contraction identities used in HARMONIC. HARMONIC specifies the new radius, constants and retained terms for \(N\ge484\). Together with AXES this proves the last row. EFFECTIVE also has a separate cutoff \(N\ge2304\) verified by [cap.py](cap.py). That weaker cutoff and its numerical check are optional.

## Reproduction

Run these commands from this directory with standard Python 3 and assertions enabled. The checks use the standard library. The gzip files contain the actual certificates. The verifiers reconstruct the targets and use integer and rational arithmetic for all decisions. Displayed floating-point approximations are informational.

```sh
python3 -I -B check.py
python3 -I -B check_more.py 16
python3 -I -B check_more.py 20
python3 -I -B check_partial.py 24
python3 -I -B check_band.py 0 1 2 3 4 5 6 7 8 9 10
python3 -I -B tail_bound.py
python3 -I -B stronger.py
```

Each argument of `check_band.py` checks one coefficient. All eleven indices are required, and separate invocations give the same checks. The script imports the graph rules from `check_partial.py`. The two size endpoints correspond to the constant and leading coefficients after the change of variable in BAND §2. The certificates alone establish only the truncated inequality in this range. The angular and remainder estimates of BAND, including `tail_bound.py`, complete the comparison.

The displayed commands require no optimizer, training output, search script or log. Historical trial certificates such as `poly-*.json.gz` and `partial-28.json.gz` play no part in this proof.

## SHA-256 of the proof inputs

```
29fb45f675d4dda8371d4f976c7deef3d854ca486418091d4c873a4a1df0517d  PROOF.md
2d567eaa54b20e6eb8400f75a84789b0e92eca4a8dd645046461c7341921352e  MORE.md
d9cab1995777e1feae44cf230191fbd6e1694af4974b97a7b1bdc71a155a31b9  AXES.md
647a8fcf4a9065d6b9580894599db80b0b1ea2c8a6fb3fd0e66f39450179580b  TWENTYFOUR.md
d3dbd6971a91d14c34d46c66eff92c97ef3abcdb7eba242aa0917dc10029a08e  BAND.md
30de6d19f70dfb0baae609e9ae9dc1711d382eeba77b22fb1002b93f2c8c035d  EFFECTIVE.md
f9665a6551793363f29f11692a64ebd6457009a6f8feeb7a14c8c0b024415813  HARMONIC.md
52d43e4b158a3746fc4847dd54a92c0f4315e3f7fb72c8eb76fdc0383e3642f6  check.py
272d20dee272f9bce4de92e516157fec2c2c6fced3864990a3634a29574738e2  check_more.py
c002d85323836f7a39389af0eb0d425351aa8ab4bcb3dfcb3030fe4944a351fc  check_partial.py
54be3042f5b9c3341655993245acc0f75c4012102b3319332c8b4bb3193ba989  check_band.py
f2315d3baca9d363a1fd97d2d02404f2b5b012ac2b75dd627d3f9abf5e6a96c5  tail_bound.py
9dc630d6516af2bab377c17bdf87189d12134252b96741ca1d4cc754a33915b5  stronger.py
4662a228e9200182e13e21dce3f3390e9455bfcbae18d1d929127745b7ce4bc4  certificate.json.gz
287f30b8c71b59ae7da7f2e9d15fe7ccd6b4cc738201ff1efb76a518aac6f977  n16.json.gz
06dd62c7f675fe6d4c85ff3fa45f40420a9d0fa4db9610216f0cbf157b89ec58  n20.json.gz
c6107183d9de7c76cad57fc389341fed602022897ab184cd424b9445141e27f7  partial-24.json.gz
dbac15ac6a294ee85c704c7d008da57eb7a2cfa6ddd07bf7b017b320823922ec  corrected-0.json.gz
cefc82a1e0923bbde8a278b569a1158a3c00bdfc5bea4c0a31db937c6eedb1c7  corrected-1.json.gz
d7df24b2d1d576c6d93a4f7bb07afa77133c91a8f491aa17c44c88b12cac0482  corrected-2.json.gz
5524f2417aba55faccfe9d12f7a426878cfcf1eec2ef9a87c5b6b7d01bd924ca  corrected-3.json.gz
659fc489242d9a041e5e29940da7972511485e71478f825cfd05da9689ae181d  corrected-4.json.gz
5a559538f5da101e1c68bdbe0274b942dc488d921cac0b45a360d42c475f578c  corrected-5.json.gz
a7cf6c6ce7fb9ac1d72ae9cca7fb017cf1fe429c2b619762659f872cdd6b7de7  corrected-6.json.gz
16846f61465a5e2dd725105114cf9543884477df722aaa5b0cf488dc8de65208  corrected-7.json.gz
d5016b3942e86c6067f4529de0856e2bfe074af3dda862c3ef9eec567d37a276  corrected-8.json.gz
89b348e439cdc092bfa1c1b94bd60fe4adf4422d973bc17a6bfc77cd38ba0859  corrected-9.json.gz
616490ad100021ffb0a9d23e629c5c6aab4a58730cabac3a57ed4b41a22e9197  corrected-10.json.gz
```
