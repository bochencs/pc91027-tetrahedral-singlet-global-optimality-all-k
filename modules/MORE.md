# Global quantitative bounds for sixteen and twenty balanced spins

**PC-91027, \(k=4,5\).** Under the assumptions of [PROOF.md](PROOF.md), change the number of spins to \(N=4k\) and put \(M=N/2\). Let
\[
 K=\frac{2^M(M+1)!}{(N-1)!!}p,\qquad
 K_*=\frac{(4/3)^M(k!)^2}{(N-1)!!}
       \sum_{j=0}^{k}\binom{k}{j}^2\binom{2j}{j}.
\]
For **every** balanced array at either size, the defect \(D\) from Section 2 of [PROOF.md](PROOF.md) satisfies
\[
                 K-K_*\ \ge\ \frac{99}{10000}D.                 \tag{5}
\]
Thus the exact minima for \(p\) are \(9088/229635\) at sixteen spins and \(12032/413343\) at twenty spins. The complete equality cases are \(k\) copies of each tetrahedral vertex, up to rotation and permutation. Combined with the twelve-spin argument, these two certificates establish the conjecture at \(k=3,4,5\).

## 1. The defect bound for arbitrary size

For \(N=4k\ge12\) and \(d\) the edge count of \(G\), the proof of (2) gives
\[
              |m_G-m_G^*|\le\max(9N^3/8,\,d^2+3d)D.            \tag{6}
\]
Indeed, when \(D\ge16/(9N^3)\) use the trivial bound two. Otherwise symmetry and \(f(1)=0\) bound every row sum of \(f(g_{ij})\) by \(N^2D/2\). In the relation \(g_{ij}\ge 1/2\) each squared distance is bounded by
\[
 2(36/25)N^2 D/2 < 64/(25N)<1/4 .
\]
Transitivity follows as before. The same \(e_{ij}^2\le 2f(g_{ij})\) gives \(|\sum_j h_{ij}|^2\le N^3D<16/9\). Each class therefore has size \(N/4\). The first-order and higher-order terms contribute at most \(4dD\) and \(d(d-1)D\) respectively.

## 2. An expansion without enumerating all pairings

Write \(G\) for a loopless multigraph without isolated vertices or leaves. Let \(d=|E(G)|\), \(r_v\) be its vertex degrees, \(m_{vw}\) its edge multiplicities, and \(a(G)\) the order of its vertex automorphism group. Define the formal power series
\[
 A(z)=\exp\left(-N\sum_{h\ge1}\frac{(2h-1)!!}{2h}z^h\right),
 \qquad
 B_r(z)=-N\sum_{h\ge0}\frac{(r+2h-1)!}{2^h h!}z^h .
\]
In the graph expansion of \(K\), the coefficient of \(m_G\) is
\[
 \frac{1}{a(G)\prod_{v<w}m_{vw}!}
 \sum_{j=0}^{M-d}
 \frac{(-1)^{d+j}(N-2d-2j-1)!!}{(N-1)!!}
  [z^j]\left(A(z)\prod_{v} B_{r_v}(z)\right).                    \tag{7}
\]
This also gives the constant for the empty graph.

To prove (7), expand the exponential for \(P(t)\) in Section 5 of [PROOF.md](PROOF.md). A part of size \(l\) supplies a vertex with \(l\) distinguishable Gaussian factors and weight \(-N/l\). First order the vertices, dividing by the factorial of their number. Wick pairings produce loops and ordinary edges. Erase the loops, since every vector has norm one. A vertex with one remaining edge gives zero by balance.

For a fixed labeling of \(G\), suppose vertex \(v\) carries \(h_v\) additional loops. There are \(l_v=r_v+2h_v\) factors at that vertex. The count of pairings with these incidences is
\[
          \frac{\prod_v l_v!}
          {(\prod_v 2^{h_v}h_v!)\,(\prod_{v<w} m_{vw}!)} .
\]
For each vertex distribute the factors among its incident edges. Divide for swaps within loops, permutations of loops, and permutations of parallel edges matched at both ends. Multiplication by the vertex weights gives the \(B_r\) factors. Each vertex left with loops only contributes \(-N(2h-1)!!/(2h)\) for \(h\) loops. Summing over their number with the exponential factorial gives \(A\). The remaining label count cancels the factorial for the ordinary vertices except for \(a(G)\). This count uses the graph after erasing loops, with the loop counts summed independently on each vertex. The total number of contracted pairs is \(d+j\). Averaging the remaining scalar Gaussian gives the sign and double factorial in (7).

Writing \(A(z)=\sum a_j z^j\), the verifier computes \(a_0=1\) and
\[
         j a_j=-\frac N2\sum_{h=1}^j(2h-1)!!\, a_{j-h}
\]
by logarithmic differentiation. It truncates every series after degree \(M-d\).

The verifier generates all graphs by adjoining one edge at a time, allowing zero, one or two new vertices. A partial graph with more than twice the remaining edge count in leaves cannot end with minimum degree two. For canonical labeling it starts from descending degree classes. At each step it tries each vertex of the first class and splits the remaining classes by decreasing multiplicity to that vertex. The resulting candidate rows depend only on the graph and the chosen vertex sequence. Isomorphisms identify all choices in these recursions, so the lexicographically greatest resulting adjacency tuple is invariant. Distinct outputs cannot describe isomorphic graphs, and each output is a relabeling. The automorphism count separately enumerates degree-preserving permutations, retaining all edge multiplicities.

## 3. Verification

The certificate identity for each size is
\[
 K-K_*-\frac{D}{100}
  =10^{-22}\left(\sum_{\rm blocks}\operatorname{tr}(H Q H^\top A_{\rm block})
                  +\sum_{\rm rank} c Z\right)
      +\sum_G r_G m_G .
\]
Here all blocks and rank records have the definitions in Sections 4–5 of [PROOF.md](PROOF.md). There are no stationary terms. For twenty sites one extra block with \(t=3\) uses the ordinary mean Gram matrix over three independent uniform site labels, allowing coincidences. The common denominators for the distinct-pair projection are 1575 and 3249 respectively.

Run [check_more.py](check_more.py) in the same directory as [n16.json.gz](n16.json.gz) and [n20.json.gz](n20.json.gz) with a standard Python 3.11 or newer interpreter.

~~~sh
python3 -I -B check_more.py 16
python3 -I -B check_more.py 20
~~~

The integer and rational checks give the following counts.

| Sites | Positive blocks | Positive pivots | Rank records | Graphs |
|---:|---:|---:|---:|---:|
| 16 | 12 | 322 | 463 | 420 |
| 20 | 13 | 835 | 17176 | 4446 |

In both cases the residual has zero tetrahedral value and edge count at most \(M\). Its absolute coefficient sum excluding the constant is respectively
\[
 \frac{19477129669271119721}{1277025750000000000000000000000},
 \qquad
 \frac{7027825770448158904561}{8956693746000000000000000000000}.
\]
Both are below \(10^{-8}\). By (6) the residual has modulus at most \(9000\cdot10^{-8}D\). Subtract this from \(D/100\) to obtain (5).

The SHA-256 digests are

~~~text
272d20dee272f9bce4de92e516157fec2c2c6fced3864990a3634a29574738e2  check_more.py
287f30b8c71b59ae7da7f2e9d15fe7ccd6b4cc738201ff1efb76a518aac6f977  n16.json.gz
06dd62c7f675fe6d4c85ff3fa45f40420a9d0fa4db9610216f0cbf157b89ec58  n20.json.gz
~~~
