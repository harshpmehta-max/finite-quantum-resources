# Phase 1: Repository Inventory & Python Verification Audit

**Repository:** `https://github.com/harshpmehta-max/finite-quantum-resources` (checked out locally on branch `lean-verification`, original files untouched)
**Zenodo Release 1.0.0:** `https://doi.org/10.5281/zenodo.25207380`
**Audit Environment:** Windows 11, Python 3.13.2 (isolated venv), `numpy==2.3.5`, `sympy==1.14.0`, `matplotlib==3.10.8`, `python-flint==0.9.0` (matching `requirements.txt` pins verbatim).

---

## 1. Repository Inventory Summary

`python scripts/check_repository.py` passed with **0 errors**:
- **457** inventory IDs / **456** distinct record keys across **55** capability families (`catalogue/`)
- **13** source volumes (`research/M1`–`research/M13`, **1,162** supplied-source files)
- **4** compiled manuscripts + full LaTeX sources (`papers/` and `papers/source/`):
  - `Paper_I_Construct.pdf` / `.tex` ("Designing Quantum Processes with Finite Sources")
  - `Paper_II_Verify.pdf` / `.tex` ("What Quantum Observations Establish about a Finite Implementation")
  - `Paper_III_Sustain.pdf` / `.tex` ("The Cost of Reusing Finite Quantum Resources")
  - `Master_Scientific_Overview.pdf` / `.tex`
- **6** portable verification scripts (`verification/`), plus figure generator `verification/make_figures.py`
- **Compendium & Metadata:** `compendium/`, `metadata/`, `reproduction/reference/`, `reproduction/reports/`, `scripts/`, `docs/`, `submissions/`

---

## 2. Python Verification Suite Execution Log

Every script in the full verification profile (`scripts/run_checks.py --profile full`) was executed in a clean temporary copy with `PYTHONOPTIMIZE` unset (assertions active), `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`. All 6 scripts exited with code `0` in **2.47 seconds total**, and all script SHA-256 digests match `reproduction/reports/full/summary.json`.

| Script | Exit Code | Runtime (s) | Script SHA-256 (prefix) | Output SHA-256 | Arithmetic Mode |
| --- | :---: | :---: | --- | --- | --- |
| `verification/verify_396.py` | `0` | `0.081` | `5dd67ae69dd833ac` | `4cca199db5e6945b15a837fa3c0686d7e6f5655ea1c33ce0593b3c2c6621db3a` | Exact `fractions.Fraction` + outward integer `isqrt` bounds |
| `verification/verify_revision_examples.py` | `0` | `0.821` | `73f08d31e637508d` | `1d2f9bd840bdb0ce56309a49cda202c4b94e4becc38710918e6acca8224ff191` | Mixed: 10 float64 NumPy Pauli fixtures (`max_err = 4.16e-17`); exact SymPy/Fraction for signed-perm, beta-swap (24 fixtures), common-shell |
| `verification/verify_finite_constructions.py` | `0` | `0.118` | `b08d8a1094514d27` | `43004518658bd7048fab25b5aab73e0f67d19fbb640b99b8e27daec87b8f11fa` | Exact `fractions.Fraction` over GF(4) affine/projective planes + headline rational checks |
| `verification/equatorial/closure_endpoint_check.py` | `0` | `0.481` | `ca99318c01bf600f` | `2e21accf0aadb6631efd1d34761c03586bdb19c004fbbfc2c6f5523fe744ae73` | 360-bit Arb (`python-flint`) rigorous interval arithmetic |
| `verification/verify_cap13.py` | `0` | `0.209` | `9deab5245de93282` | `52de3a80986079d8b720a8e904de9292229c33a527421dc3164acf092c1256c8` | Exact outward-rounded rational interval arithmetic (verified at 38 & 54 digits) |
| `verification/verify_m36_masks.py` | `0` | `0.759` | `bc02cd214d12b7d1` | `8054eb6c81e872e9c30f459a6ad7c8b201d4d96529f52b61f4227d40d91a6434` | Exact symbolic word algebra + SymPy integer matrix rank/determinant |

---

## 3. Audit Classification: Already Python-Certified vs. Requiring Lean 4

### A. Claims ALREADY Rigorously Certified by Exact/Interval Python (Lean unnecessary)
1. **396-shot five-port finite-sample bounds & explicit 4-bath target** (`verify_396.py`, Paper II Appendix F.2): exact rational binomial tails (`max_null < 0.045218`, `power > 0.97451064`) and outward `isqrt` bounds.
2. **364,448-shot cap-13 exact decision threshold & 364,447-shot Neyman–Pearson lower certificate** (`verify_cap13.py`, Paper II Appendix F): exact outward-rounded rational intervals for golden-ratio odds, dual cuts, and tie probabilities, cross-checked at 38- and 54-digit precisions.
3. **Six-port equatorial endpoint $r_* = (1+\sqrt{6})/4$ and 31-row dual matrix certificates** (`equatorial/closure_endpoint_check.py`, Paper II Theorem E.5): 360-bit Arb ball arithmetic certifying the 8-atom law and strict positivity $Q + I - P \succ I/25$.
4. **GF(4) affine completion ($16 \times 16$), projective plane ($21 \times 21$), and headline arithmetic** (`verify_finite_constructions.py`, Paper I Appendices D, E, G, H): exact rational matrix Gram/orthogonality/TV identities.
5. **36-level irrational-Weyl twisted crossed-product structural mask certificate** (`verify_m36_masks.py`, Paper II Appendix G): exact word algebra for 18 unitary blocks, 16 trace labels, rank-16 defect system, and rank-10/det-81 alternating form.
6. **Common-shell 8-height CHSH=3 comparison table** (`verify_revision_examples.py`, Paper III Example H.3): exact rational table check.

### B. Universal Theorems Requiring Lean 4 Formalization (Cannot Be Proved by Finite Python Checks)
Finite Python checks *cannot* certify universal quantifiers over continuous probability simplices, arbitrary bath dimensions $s \ge 1$, arbitrary algebraic phases, arbitrary odd primes $p$, or irrationality/non-attainment:

1. **Target 1 — Paper II, Theorem D.1 (Dykema–Juschenko Example 4.3 Exact Boundary & Non-Attainment):**
   - Exact sum-of-squares identity (Eq. D.1) over arbitrary scalar quadruples; cubic root uniqueness of $a_* \in [0, 1]$; explicit 4-atom realization; exact degree-6 primitive irreducible polynomial $2w^6 - 40w^5 + 156w^4 - 204w^3 + 106w^2 - 20w + 1 = 0$ and irrationality of $w = a_*^2 \cos^2(\pi/8)$ (hence non-attainment by any finite-dimensional matrix projection).
   - *(Early adversarial audit note: the paper's TeX Eq. in Appendix D has leading coefficient `2`, i.e., `2w^6 - 40w^5 + 156w^4 - 204w^3 + 106w^2 - 20w + 1 = 0`, which is algebraically exact; we will formalize the paper's exact polynomial.)*
2. **Target 2 — Paper III, Proposition B.11 (Exact 4-Qubit Adaptive Pauli-Reuse Circuit):**
   - `verify_revision_examples.py` only tested 10 float64 fixtures. Lean 4 will certify symbolically for **ALL** valid qubit Pauli probability distributions $(p_{00}, p_{10}, p_{11}, p_{01})$ (including $s = 0$ and $s = 1$ boundary cases) that the 3-bath-qubit state and 7 two-qubit gates across 6 layers are unitary and realize the exact two-use adaptive Pauli process with zero error.
3. **Target 3 — Paper III, Theorem F.8, Proposition F.9 & Counterexample F.10 (Bath-Dimension-Uniform $1/1764$ Thermal Floor & 6D Comparator):**
   - Universal over **ALL** finite bath dimensions $s \ge 1$ and arbitrary finite bath Hamiltonians/Gibbs states for $x = e^{-\beta\Omega} \in (0, 1]$ (giving $1/(36 C_{\mathrm{LS}}(x)^2)$ and $1/1764$ at $x=1$), plus the exact 6D signed-permutation comparator $\mathcal{T}$ with leakage $1/3$.
4. **Target 4 — Paper III, Proposition C.11 (Mahler-Measure $2^k$ Equivalence):**
   - Pure algebraic number theory over **ALL** algebraic numbers $z \in \mathbb{C}$ with $|z| = 1$: integrality over $\mathbb{Z}[1/2]$ with all Galois conjugates on the unit circle $\iff M(P_z) = 2^k$.
5. **Target 5 — Paper II, Theorem C.1 (finite-spectrum core) & Theorem H.5 (Odd-Prime Complete Weyl MUB Projection Classification):**
   - Universal over all finite-spectrum tracial unitary quadruples (Theorem C.1) and all odd primes $p$ and arbitrary projections $K$ without covariance assumptions (Theorem H.5).
