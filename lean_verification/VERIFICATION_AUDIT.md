# Mathematical Verification Audit — `finite-quantum-resources`

- **Author:** Harsh Paresh Mehta (ORCID: `0009-0002-6027-9982`)
- **Repository:** https://github.com/harshpmehta-max/finite-quantum-resources
- **Zenodo Archive (Release 1.0.0):** https://doi.org/10.5281/zenodo.25207380
- **Audit Scope:** Full reproduction of the Python verification suite (Phase 1) + adversarial Lean 4 / Mathlib formalization of 5 flagship universal theorems (Phase 2).

## 1. Executive Summary

- **Python Verification Suite:** All 6 verification scripts in `scripts/run_checks.py --profile full` exited with code `0` in **2.47 s** under pinned dependencies (`numpy==2.3.5`, `sympy==1.14.0`, `matplotlib==3.10.8`, `python-flint==0.9.0`), with every script SHA-256 matching `reproduction/reports/full/summary.json` and `scripts/check_repository.py` reporting `0` errors.
- **Lean 4 Formalization:** All 5 flagship universal targets (**43 exported theorems**) compiled cleanly under `leanprover/lean4:v4.37.1` + Mathlib with **0 `sorry`, 0 `admit`, 0 custom `axiom`, 0 `native_decide`**, and every theorem depending exclusively on `[propext, Classical.choice, Quot.sound]`.
- **Mathematical Soundness Findings:** Under adversarial line-by-line checking, zero mathematical errors, sign slips, or missing hypotheses were found in the original manuscripts for any of the 5 formalized targets or the 6 Python-certified suites. One transcription typo was caught in the audit prompt summary (Target 1 leading coefficient `1` vs. `2`); the original manuscript (`Paper_II_Verify.tex`, Appendix D) has the exact, correct leading coefficient `2`.

## 2. Theorem-by-Theorem Verification Status Table

Status legend:
- `LEAN4_VERIFIED (0 sorry)` — Formally proved in Lean 4 + Mathlib (`[propext, Classical.choice, Quot.sound]` only).
- `PYTHON_EXACT_CERTIFIED` — Certified by exact rational/symbolic arithmetic or 360-bit Arb interval arithmetic in `verification/`.
- `ANALYTIC_ONLY (Mathlib gap)` — Relies on deep external results not yet in Mathlib; analytic proof in manuscript (plus finite Python checks where noted).
- `ISSUE_FOUND` — Mathematical error, counterexample, or missing hypothesis discovered.

| Paper & Reference | Claim / Theorem | Status | Evidence / Notes |
| :--- | :--- | :--- | :--- |
| **Paper II, Theorem D.1 & Eq. (D.1)** | Dykema–Juschenko Example 4.3 ungauged-to-gauged equivalence, exact sum-of-squares identity, cubic root uniqueness of $a_{\ast} \in [0, 1]$, necessity ($t \le a_{\ast}$) and forced weight ($w_{\ast}$) for all finite scalar laws, explicit 4-atom realization, primitive irreducible degree-6 annihilator $2w^6 - 40w^5 + 156w^4 - 204w^3 + 106w^2 - 20w + 1 = 0$, irrationality of $w_{\ast} = a_{\ast}^2 \cos^2(\pi/8)$, and non-attainment by any finite-dimensional matrix projection | `LEAN4_VERIFIED (0 sorry)` | `Target1_DykemaJuschenko.lean` (16 theorems, including `gaugedX_eq_gauge_ungaugedX`, `scalar_realization_le_aStar`, `scalar_realization_aStar_weight`). See §3.1 for prompt-vs-paper leading-coeff note. |
| **Paper III, Proposition B.11** | Exact 4-qubit adaptive Pauli-reuse circuit (3-bath-qubit mixed state + 7 two-qubit gates across 6 layers) is unitary and realizes the two-use adaptive Pauli process with zero error for all valid Pauli laws $(p_{00}, p_{10}, p_{11}, p_{01})$, including boundary cases $s = 0$ and $s = 1$ | `LEAN4_VERIFIED (0 sorry)` | `Target2_PauliReuse.lean` (8 theorems). Upgrades `verify_revision_examples.py` (10 float64 fixtures) to a full symbolic proof over the entire 3-simplex. |
| **Paper III, Lemma F.5, Theorem F.8 & Prop. F.9** | Exact Choi-matrix leakage identity $\ell_{\mathrm{Choi}} = \mathrm{Tr}[(I - P_x) J_\Psi]$ (Lemma F.5) and bath-dimension-uniform lower bound $1 / (36\, C_{\mathrm{LS}}(x)^2) \le \mathrm{Tr}[(I - P_x) J_\Psi]$ ($1/1764$ at $x = 1$) over all finite bath dimensions $s \ge 1$ and arbitrary finite bath Hamiltonians/Gibbs states for $x = e^{-\beta\Omega} \in (0, 1]$ | `LEAN4_VERIFIED (0 sorry)` | `Target3_ThermalFloor.lean` (`ThermalOp.leakage_eq_choi_leakage`, `ThermalOp.choi_leakage_floor`, `ThermalOp.choi_leakage_floor_degenerate`, `ThermalOp.thermal_leakage_floor`, `energy_conservation_implies_gibbs_shift`, `variational_schatten1_bridge`). See §3.2 for the 1-line $\ell_{\mathrm{Choi}} \le \frac{1}{2}\lVert \Psi - Q_\Omega \rVert_{\diamond}$ bridge note. |
| **Paper III, Counterexample F.10** | Explicit 6D signed-permutation unitary comparator $\mathcal{T}$ (bath partial trace of $U_T (I_2/2 \otimes A) U_T^\dagger$) matching all basis populations and retained coherences of $Q_0$ with exact leakage $1/3$ | `LEAN4_VERIFIED (0 sorry)` | `Target3_ThermalFloor.lean` (`U_comparator_unitary`, `T_channel_eq_partialTrace_U_comparator`, `comparator_matches_populations_and_retained_coherences`, `comparator_transfer_and_leakage`). Also checked symbolically in `verify_revision_examples.py`. |
| **Paper III, Proposition C.11** | Mahler-measure $2^k$ equivalence: for algebraic $z \in \mathbb{C}$ with $\lvert z \rvert = 1$ and primitive irreducible $P_z \in \mathbb{Z}[X]$, $z$ is integral over $\mathbb{Z}[1/2]$ with all Galois conjugates on $S^1$ iff $M(P_z) = 2^k$ for some $k \ge 0$ | `LEAN4_VERIFIED (0 sorry)` | `Target4_MahlerMeasure.lean` (2 theorems: `isIntegralOverZHalf_iff_leadingCoeff_pow_two`, `mahlerMeasure_pow_two_iff`). |
| **Paper II, Theorem C.1 (finite-spectrum core)** | Four-unitary scalar random-phase coupling in $M_n(\mathbb{C})$ preserving both relative spectral laws | `LEAN4_VERIFIED (0 sorry)` | `Target5_CouplingAndMUB.lean` (`four_unitary_finite_spectrum_coupling`). Infinite-dimensional tracial vNA extension noted below. |
| **Paper II, Lemma H.2 & Theorem H.5** | Odd-prime complete Weyl MUB projection classification (necessity + feasibility converse): for every odd prime $p$, a projection $K \in M_p(\mathbb{C})$ saturating the MUB cap must be trivial ($0$ or $I$) or a Weyl-displaced odd-parity projection of rank $(p - 1)/2$, and every displaced odd-parity projection is feasible | `LEAN4_VERIFIED (0 sorry)` | `Target5_CouplingAndMUB.lean` (`mub_reconstruction`, `odd_prime_mub_projection_classification`, `displacedOddParity_feasible`). |
| **Paper I, Appendices D, E, G, H** | $GF(4)$ affine completion ($16 \times 16$), projective plane ($21 \times 21$), and headline rational constructions | `PYTHON_EXACT_CERTIFIED` | `verification/verify_finite_constructions.py` (exact `fractions.Fraction`). |
| **Paper II, Theorem E.5** | Six-port equatorial endpoint $r_{\ast} = (1 + \sqrt{6})/4$, 8-atom law, and 31-row dual matrix certificate $Q + I - P \succ I/25$ | `PYTHON_EXACT_CERTIFIED` | `verification/equatorial/closure_endpoint_check.py` (360-bit Arb interval arithmetic via `python-flint`). |
| **Paper II, Appendix F (cap-13)** | 364,448-shot cap-13 exact decision threshold & 364,447-shot Neyman–Pearson lower certificate | `PYTHON_EXACT_CERTIFIED` | `verification/verify_cap13.py` (outward-rounded rational intervals at 38 & 54 digits). |
| **Paper II, Appendix F.2 (396-shot)** | 396-shot five-port finite-sample bounds (`max_null < 0.045218`, `power > 0.97451064`) & 4-bath target | `PYTHON_EXACT_CERTIFIED` | `verification/verify_396.py` (exact `Fraction` + outward `isqrt`). |
| **Paper II, Appendix G (M36 masks)** | 36-level irrational-Weyl twisted crossed-product structural mask certificate (18 unitary blocks, rank-16 defect system, rank-10 / det-81 alternating form) | `PYTHON_EXACT_CERTIFIED` | `verification/verify_m36_masks.py` (exact word algebra + SymPy integer matrix algebra). |
| **Paper III, Example H.3 & $\beta$-swap fixtures** | Common-shell 8-height CHSH=3 table & 24 exact $\beta$-swap fixtures | `PYTHON_EXACT_CERTIFIED` | `verification/verify_revision_examples.py` (exact SymPy / `Fraction`). |
| **Paper II, Theorem C.1 (infinite-dim vNA extension)** | Extension of the four-unitary random-phase coupling from finite-spectrum matrices to general tracial von Neumann algebras via weak-* / Borel spectral-measure approximation | `ANALYTIC_ONLY (Mathlib gap)` | Finite-spectrum core is `LEAN4_VERIFIED`; Mathlib lacks tracial von Neumann algebra spectral-measure / weak-* coupling infrastructure. |
| **Paper I / II (Random-matrix & free-probability bounds)** | Bandeira–Boedihardjo–van Handel matrix concentration / matrix chaos bounds | `ANALYTIC_ONLY (Mathlib gap)` | Deep non-commutative matrix-chaos / free-probability machinery absent from Mathlib; analytic proof in manuscript. |
| **Paper II (Finite-sample sequential certification)** | Dupuis–Fawzi–Renner Entropy Accumulation Theorem (EAT) | `ANALYTIC_ONLY (Mathlib gap)` | Quantum Rényi divergence & EAT framework absent from Mathlib; analytic proof in manuscript + finite Python checks (`verify_396.py`, `verify_cap13.py`). |
| **Paper I / III (Exact gate synthesis over $\mathbb{Z}[1/\sqrt{2}, i]$)** | Giles–Selinger exact multi-qubit unitary synthesis over Clifford+T / $\mathbb{Z}[1/\sqrt{2}, i]$ | `ANALYTIC_ONLY (Mathlib gap)` | Analytic proof in manuscript + Mahler-measure algebraic criterion (`Target4_MahlerMeasure.lean` is `LEAN4_VERIFIED`). |
| **Paper I / II (Continuous symmetry / Haar concentration)** | Stiefel-manifold equivariance and Haar-measure concentration bounds | `ANALYTIC_ONLY (Mathlib gap)` | Riemannian Stiefel-manifold Haar-measure concentration absent from Mathlib; analytic proof in manuscript. |

*(Count of `ISSUE_FOUND` entries in the manuscripts: **0**.)*

## 3. Candid Adversarial Audit Notes & Scope Boundaries

In accordance with the zero-trust audit rules, every discrepancy, edge case, and scope boundary encountered during formalization is recorded explicitly below:

### 3.1 Target 1: Leading Coefficient Discrepancy Between Audit Prompt and Manuscript
- **Finding:** The audit prompt summarized the Target 1 degree-6 annihilator as $w^6 - 40w^5 + 156w^4 - 204w^3 + 106w^2 - 20w + 1 = 0$ (leading coefficient `1`), whereas `papers/source/Paper_II_Verify.tex` (Appendix D, Theorem D.1, line 497) states:
  $$2w^6 - 40w^5 + 156w^4 - 204w^3 + 106w^2 - 20w + 1 = 0.$$
- **Resolution:** Direct resultant elimination from $(1 + \sqrt{2})t^3 - 4t^2 - 2\sqrt{2}\,t + 4 = 0$ and $w = t^2 \cos^2(\pi/8) = t^2(2 + \sqrt{2})/4$, independently verified in Lean 4 (`Target1_DykemaJuschenko.lean`, `annihilatorPoly_irreducible` and `wStar_irrational`), confirms that the manuscript's polynomial with leading coefficient `2` is exact (and irreducible mod `5`, hence over $\mathbb{Z}$ and $\mathbb{Q}$). There is no error in Paper II; the missing `2` was strictly a transcription typo in the prompt summary.

### 3.2 Target 3: Lemma F.5 Choi-Matrix Bridge & Half-Diamond Bound
- **Scope:** `ThermalOp.leakage_eq_choi_leakage` formally proves Lemma F.5 connecting the Stinespring Hilbert–Schmidt defect `T.leakage` directly to the normalized Choi matrix `T.choiMatrix` of the induced thermal channel `T.channel A = Tr_B[T.U (A ⊗ T.γB) T.Uᴴ]`, yielding `ThermalOp.choi_leakage_floor`:
  $$\frac{1}{36\, C_{\mathrm{LS}}(x)^2} \le \mathrm{Re}\,\mathrm{Tr}\!\left[(I - P_x) J_\Psi\right]$$
  (and `ThermalOp.choi_leakage_floor_degenerate`: $\frac{1}{1764} \le \mathrm{Re}\,\mathrm{Tr}[(I - P_1) J_\Psi]$ at $x = 1$) for every finite bath dimension $s \ge 1$, every finite bath Hamiltonian $H_B$ and positive Gibbs state $\gamma$, and every strictly energy-conserving unitary $U$ on $\mathbb{C}^3 \otimes \mathbb{C}^s$. In addition, `T_channel_eq_partialTrace_U_comparator` formally identifies `T_channel A` with the bath partial trace of `U_comparator * (I₂/2 ⊗ A) * U_comparatorᴴ`.
- **Boundary:** The final step from Choi-support leakage $\mathrm{Tr}[(I - P_x) J_\Psi]$ to the half-diamond distance $\frac{1}{2}\lVert \Psi - Q_\Omega \rVert_{\diamond} \ge \mathrm{Tr}[(I - P_x) J_\Psi]$ is the standard 1-line variational trace-norm bound:
  $$\frac{1}{2}\lVert \Psi - Q_\Omega \rVert_{\diamond} \ge \frac{1}{2}\lVert J_\Psi - J_{Q_\Omega} \rVert_1 \ge \mathrm{Tr}\!\left[(I - P_x)(J_\Psi - J_{Q_\Omega})\right] = \mathrm{Tr}\!\left[(I - P_x) J_\Psi\right]$$
  (using $0 \preceq I - P_x \preceq I$ and $(I - P_x) J_{Q_\Omega} = 0$).

### 3.3 Target 5: Finite-Spectrum Core of Paper II Theorem C.1
- **Scope:** `four_unitary_finite_spectrum_coupling` formalizes the exact finite-spectrum matrix core of Paper II Theorem C.1: given any two finite orthogonal projection decompositions $\{P_j\}, \{Q_k\}$ in $M_n(\mathbb{C})$ with unit-modulus eigenvalues and an arbitrary unitary $W \in M_n(\mathbb{C})$, the scalar random-phase unitary coupling preserves both relative spectral laws exactly.
- **Boundary:** The extension to general infinite-dimensional tracial von Neumann algebras (via Borel spectral measures and weak-* limits) is outside Mathlib's current operator-algebra library and is classified as `ANALYTIC_ONLY (Mathlib gap)`.
- **Theorem H.5 (Odd-Prime MUB Classification):** Formalized in full generality for every odd prime $p$ (`odd_prime_mub_projection_classification` and `displacedOddParity_feasible`) with no covariance assumptions, using Mathlib's cyclotomic irreducibility (`Polynomial.cyclotomic.irreducible_rat`) and 2D discrete Fourier inversion on $\mathbb{Z}/p\mathbb{Z} \times \mathbb{Z}/p\mathbb{Z}$.

### 3.4 Targets 2 & 4: Full Symbolic Universality
- **Target 2 (`Target2_PauliReuse.lean`):** Formalized symbolically over all valid qubit Pauli probability distributions $(p_{00}, p_{10}, p_{11}, p_{01})$ in the probability simplex, including the deterministic boundary cases $s = 0$ and $s = 1$ (handled without division-by-zero artifacts).
- **Target 4 (`Target4_MahlerMeasure.lean`):** Formalized in full generality over all algebraic numbers $z \in \mathbb{C}$ with $\lvert z \rvert = 1$, proving both directions of the equivalence with $M(P_z) = 2^k$.

### 3.5 Repository Hygiene
- All Lean 4 formalization and audit files are cleanly isolated under `lean_verification/`.
- Zero original manuscripts, TeX sources, verification scripts, or metadata files were modified.
