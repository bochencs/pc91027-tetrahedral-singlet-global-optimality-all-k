# PC-91027: Global Optimality and Exact Uniqueness of Repeated Regular Tetrahedra for the 4k-Qubit Balanced Singlet Probability (All $k \ge 3$)

- **Problem**: OpenPhysics Commons `PC-91027` (*Do repeated tetrahedral directions minimize the singlet probability of balanced products of $4k$ qubits for every $k \ge 3$?*, [issue #9169](https://github.com/OpenRSI-Foundation/physics-commons/issues/9169))
- **Author**: Bo Chen (University of Hong Kong, GitHub: `bochencs`)
- **Status**: **Proved** unconditionally for every integer $k \ge 3$, resolving all finite sizes beyond the restricted-class Grade B submissions `#10041` (antipodal arrays) and `#10258` (support size $\le 3$).

## Main Theorem

Let $N = 4k$ with integer $k \ge 3$, and let $u_1, \dots, u_N \in S^2$ satisfy $\sum_{i=1}^N u_i = 0$. The total-spin-zero singlet probability of the product state satisfies
$$p \ge p_* = \frac{(2/3)^{2k}(k!)^2}{(2k+1)!} \sum_{a=0}^k \binom{k}{a}^2 \binom{2a}{a},$$
with equality if and only if each vertex of a regular tetrahedron occurs exactly $k$ times (up to orthogonal rotation and permutation).

## Proof Architecture by Size

- **$k = 3$ ($N = 12$, `modules/PROOF.md`)**: Stationarity + exact rational PSD graph certificate (`scripts/check.py`, `scripts/certificate.json.gz`).
- **$k = 4, 5$ ($N = 16, 20$, `modules/MORE.md`)**: Global defect bound $K - K_* \ge 0.0099 D$ verified by exact rational certificates (`scripts/check_more.py`, `scripts/n16.json.gz`, `scripts/n20.json.gz`).
- **$k = 6$ ($N = 24$, `modules/TWENTYFOUR.md`)**: Degree-10 truncation + exact rational certificate (`scripts/check_partial.py`, `scripts/partial-24.json.gz`).
- **$7 \le k \le 120$ ($N = 28, 32, \dots, 480$, `modules/BAND.md`)**: Eleven nonnegative polynomial combinations (`scripts/check_band.py`, `scripts/corrected-0.json.gz`–`corrected-10.json.gz`) + exact tail control across all 114 sizes (`scripts/tail_bound.py`).
- **$k \ge 121$ ($N \ge 484$, `modules/AXES.md`, `modules/EFFECTIVE.md`, `modules/HARMONIC.md`)**: Recurrence cutoff $\Delta < 6.4/N$ and Legendre-harmonic stability estimate verified by exact rational bounds (`scripts/stronger.py`).

## Audit Scope and Verification

- Six independent audit reports in `audit/` (`REVIEW_TWELVE.md`, `REVIEW_TWENTYFOUR.md`, `REVIEW_BAND.md`, `REVIEW_EFFECTIVE.md`, `REVIEW_HARMONIC.md`, `CHECK_ARRAYS.md`).
- All exact rational verification and independent cross-check scripts pass inside `scripts/`: `check.py` ($N=12$), `check_more.py` ($N=16, 20$), `check_partial.py` ($N=24$), `check_band.py` (11 corrected polynomial certificates covering $N=28\dots 480$), `tail_bound.py`, `stronger.py`, `projection.py` (20,736 coefficients checked for both signs), `arrays.py` (4,446 graph moments × 3 signatures across all 114 sizes), `independent.py`, `twentyfour_check.py`, `effective_check.py`, and `harmonic_check.py`.
- Scope disclosure: The proof relies on exact rational-arithmetic positive-semidefinite graph certificates for $3 \le k \le 120$ (all 15 compressed `.json.gz` certificates included in `scripts/`) and self-contained analytic + exact rational bounds for $k \ge 121$; it uses the Haar/matching/recurrence identities of `#9169` without assuming its non-effective asymptotic theorem.

## Repository Structure

- `paper.pdf` / `paper/main.pdf` (38 pages) and `paper/main.tex`
- `modules/` (8 proof modules: `OVERVIEW.md`, `PROOF.md`, `MORE.md`, `AXES.md`, `TWENTYFOUR.md`, `BAND.md`, `EFFECTIVE.md`, `HARMONIC.md`)
- `audit/` (6 independent review reports)
- `scripts/` (12 verification scripts + 15 compressed exact rational `.json.gz` certificates)
- `trace/session_trace.jsonl`, `AI_TRAJECTORY.md`, `CITATION.cff`, `SHA256SUMS`
