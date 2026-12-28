# AI Trajectory and Verification Summary (`PC-91027`)

- **Contributor**: Bo Chen (University of Hong Kong, `bochencs`)
- **AI models and settings**: GPT-6 series
- **Scope**: Complete affirmative resolution of `PC-91027` for every integer $k \ge 3$ ($N = 4k$ balanced pure spin-$1/2$ arrays, global minimality and exact uniqueness of repeated regular tetrahedra).

## Derivation and Audit Workflow

1. **Prior-work audit**: Checked proposal `#9169` and restricted-class Grade B submissions `#10041` (antipodal pairs) and `#10258` (support size $\le 3$).
2. **Small sizes ($N = 12, 16, 20, 24$)**: Constructed exact rational PSD graph certificates (`PROOF.md`, `MORE.md`, `TWENTYFOUR.md`) verified by `check.py`, `check_more.py`, and `check_partial.py`.
3. **Asymptotic cutoff & intermediate band ($N \ge 484$ and $28 \le N \le 480$)**: Lowered the effective harmonic stability cutoff to $k \ge 121$ (`AXES.md`, `EFFECTIVE.md`, `HARMONIC.md`, `stronger.py`) and closed all 114 intermediate sizes via 11 certified polynomial combinations (`BAND.md`, `check_band.py`, `tail_bound.py`).
4. **Independent reviews & verification**: Six independent audit reports in `audit/` plus independent cross-checks (`projection.py`, `arrays.py`, `independent.py`, `twentyfour_check.py`, `effective_check.py`, `harmonic_check.py`), all passing cleanly inside `scripts/`.
5. **Trace (`trace/session_trace.jsonl`)**: Contains 10 chronological target-only events scrubbed for public release.
