import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

/-!
# Target 3: Paper III, Theorem F.8, Proposition F.9 & Counterexample F.10
## Bath-Dimension-Uniform `1/1764` Thermal Floor & 6D Signed-Permutation Comparator

Cross-reference: `papers/source/Paper_III_Sustain.tex`, Appendix F.1 (`\label{app:ls}`):
- Theorem F.8 (`\label{ls:res:E05}`): Bath-dimension-uniform Full-Bohr separation
  (`ℓ_Choi ≥ 1 / (36 C_LS(x)²)` and `≥ 1/1764` at `x = 1`).
- Proposition F.9 (`\label{ls:res:E09}`): Gauge-invariant channel-entry witness Eq. (F.27).
- Counterexample F.10 (`\label{ls:res:E10}`): Explicit 6D signed-permutation unitary comparator `𝒯`
  matching all basis populations and retained coherences of `Q₀` with support leakage `1/3`.

## Scope
All proofs hold universally over **ALL finite bath dimensions `s ≥ 1`** (`Fin s`), **ALL** `x ∈ (0, 1]`,
**ALL** finite bath Hamiltonians/Gibbs distributions `γ : Fin s → ℝ` (`∀ p, 0 < γ p`, `∑ p, γ p = 1`),
and **ALL** strictly energy-conserving joint unitaries `U : Matrix (Fin 3 × Fin s) (Fin 3 × Fin s) ℂ`.
-/

namespace FiniteQuantumResources.Target3

open Matrix Complex BigOperators

/-! ### Part 1: Target Landau–Streater Qutrit Channel `Q_Ω` & Support Projection `P_x` -/

/-- Exact thermal constant `C_LS(x) = 3 + x + x⁻¹ + √x + x⁻¹/²` (Paper III, Eq. F.24). -/
noncomputable def C_LS (x : ℝ) : ℝ :=
  3 + x + x⁻¹ + Real.sqrt x + (Real.sqrt x)⁻¹

lemma C_LS_one : C_LS 1 = 7 := by
  dsimp [C_LS]; norm_num

lemma floor_denom_one : 36 * (C_LS 1) ^ 2 = 1764 := by
  rw [C_LS_one]; norm_num

/-- Standard matrix unit `E_{ij} : Matrix (Fin 3) (Fin 3) ℂ`. -/
def E3 (i j : Fin 3) : Matrix (Fin 3) (Fin 3) ℂ :=
  Matrix.of fun a b => if a = i ∧ b = j then 1 else 0

/-- Target Kraus operators `K₀, K₊, K₋` of `Q_Ω` (Paper III, Eq. F.13). -/
noncomputable def K_ls (x : ℝ) : Fin 3 → Matrix (Fin 3) (Fin 3) ℂ
  | 0 => ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) • (E3 0 0 - ((Real.sqrt x : ℝ) : ℂ) • E3 2 2)
  | 1 => ((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) • (E3 1 0 + E3 2 1)
  | 2 => ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) • (E3 0 1 + E3 1 2)

/-- Orthonormal support vectors `v₀, v₊, v₋` of `J_{Q_Ω}` in output–input vectorization (Eq. F.14). -/
noncomputable def v_ls (x : ℝ) : Fin 3 → (Fin 3 × Fin 3) → ℂ
  | 0 => fun ⟨i, k⟩ =>
      if i = 0 ∧ k = 0 then ((1 / Real.sqrt (1 + x) : ℝ) : ℂ)
      else if i = 2 ∧ k = 2 then -((Real.sqrt x / Real.sqrt (1 + x) : ℝ) : ℂ)
      else 0
  | 1 => fun ⟨i, k⟩ =>
      if (i = 1 ∧ k = 0) ∨ (i = 2 ∧ k = 1) then ((1 / Real.sqrt 2 : ℝ) : ℂ) else 0
  | 2 => fun ⟨i, k⟩ =>
      if (i = 0 ∧ k = 1) ∨ (i = 1 ∧ k = 2) then ((1 / Real.sqrt 2 : ℝ) : ℂ) else 0

/-- Support projection `P_x = ∑_σ |v_σ⟩⟨v_σ|` of `J_{Q_Ω}` (Paper III, Eq. F.15). -/
noncomputable def P_x (x : ℝ) : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  ∑ σ : Fin 3, Matrix.vecMulVec (v_ls x σ) (star (v_ls x σ))

/-- Target Kraus operators satisfy the trace-preserving identity `∑_σ K_σᴴ K_σ = I₃`. -/
theorem K_ls_tp {x : ℝ} (hx : 0 < x) :
    ∑ σ : Fin 3, (K_ls x σ)ᴴ * K_ls x σ = 1 := by
  have h1x : 0 < 1 + x := by linarith
  have hs1x : Real.sqrt (1 + x) ^ 2 = 1 + x := Real.sq_sqrt (le_of_lt h1x)
  have hsx : Real.sqrt x ^ 2 = x := Real.sq_sqrt (le_of_lt hx)
  have hdiv : Real.sqrt (x / (1 + x)) ^ 2 = x / (1 + x) := Real.sq_sqrt (div_nonneg (le_of_lt hx) (le_of_lt h1x))
  have h1c : ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ * ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ +
      ((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) * ((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) = 1 := by
    have h1 : (Real.sqrt (1 + x))⁻¹ * (Real.sqrt (1 + x))⁻¹ +
        Real.sqrt (x / (1 + x)) * Real.sqrt (x / (1 + x)) = 1 := by
      rw [← mul_inv, ← sq, hs1x, ← sq, hdiv]; field_simp [ne_of_gt h1x]
    exact_mod_cast h1
  have h2c : ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ * ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ *
      (((Real.sqrt x : ℝ) : ℂ) * ((Real.sqrt x : ℝ) : ℂ)) +
      ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ * ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ = 1 := by
    have h2 : (Real.sqrt (1 + x))⁻¹ * (Real.sqrt (1 + x))⁻¹ * (Real.sqrt x * Real.sqrt x) +
        (Real.sqrt (1 + x))⁻¹ * (Real.sqrt (1 + x))⁻¹ = 1 := by
      rw [← mul_inv, ← sq, hs1x, ← sq, hsx]; field_simp [ne_of_gt h1x]; ring
    exact_mod_cast h2
  ext a b
  fin_cases a <;> fin_cases b <;>
    simp [Fin.sum_univ_three, K_ls, E3, Matrix.mul_apply, Matrix.conjTranspose_apply]
  · linear_combination h1c
  · linear_combination h1c
  · linear_combination h2c

/-- Helper: quadratic form `∑ a b, star (v a) * J a b * v b` for a 2-supported vector `v`. -/
private lemma quad_two_support {α : Type*} [Fintype α] [DecidableEq α]
    (J : Matrix α α ℂ) (p q : α) (hpq : p ≠ q) (cp cq : ℂ) :
    (∑ a : α, ∑ b : α,
      star (if a = p then cp else if a = q then cq else 0) * J a b *
      (if b = p then cp else if b = q then cq else 0)) =
    star cp * J p p * cp + star cp * J p q * cq +
    star cq * J q p * cp + star cq * J q q * cq := by
  have hinner : ∀ a : α,
      (∑ b : α, star (if a = p then cp else if a = q then cq else 0) * J a b *
        (if b = p then cp else if b = q then cq else 0)) =
      star (if a = p then cp else if a = q then cq else 0) * J a p * cp +
      star (if a = p then cp else if a = q then cq else 0) * J a q * cq := by
    intro a
    rw [← Finset.add_sum_erase _ _ (Finset.mem_univ p),
        ← Finset.add_sum_erase _ _ (Finset.mem_erase.mpr ⟨hpq.symm, Finset.mem_univ q⟩)]
    have h0 : ∑ b ∈ (Finset.univ.erase p).erase q,
        star (if a = p then cp else if a = q then cq else 0) * J a b *
          (if b = p then cp else if b = q then cq else 0) = 0 := by
      apply Finset.sum_eq_zero; intro b hb
      have hbp : b ≠ p := (Finset.mem_erase.mp (Finset.mem_erase.mp hb).2).1
      have hbq : b ≠ q := (Finset.mem_erase.mp hb).1
      simp [hbp, hbq]
    rw [h0, add_zero, if_pos rfl, if_neg hpq.symm, if_pos rfl]
  simp only [hinner]
  rw [← Finset.add_sum_erase _ _ (Finset.mem_univ p),
      ← Finset.add_sum_erase _ _ (Finset.mem_erase.mpr ⟨hpq.symm, Finset.mem_univ q⟩)]
  have h0 : ∑ a ∈ (Finset.univ.erase p).erase q,
      (star (if a = p then cp else if a = q then cq else 0) * J a p * cp +
       star (if a = p then cp else if a = q then cq else 0) * J a q * cq) = 0 := by
    apply Finset.sum_eq_zero; intro a ha
    have hap : a ≠ p := (Finset.mem_erase.mp (Finset.mem_erase.mp ha).2).1
    have haq : a ≠ q := (Finset.mem_erase.mp ha).1
    simp [hap, haq]
  rw [h0, add_zero, if_pos rfl, if_neg hpq.symm, if_pos rfl]
  ring

/-- **Proposition F.9 (Paper III, `\label{ls:res:E09}`, Eq. F.27):**
    Exact gauge-invariant channel-entry witness identity for ANY Hermitian Choi matrix `J`
    (with `J (i, k) (j, l) = (1/3) ⟨i|Ψ(E_{kl})|j⟩`). -/
theorem channel_entry_witness {x : ℝ} (hx : 0 < x)
    (J : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ) (hJ : J.IsHermitian) :
    let Ψ : Fin 3 → Fin 3 → Fin 3 → Fin 3 → ℂ := fun i k j l => 3 * J (i, k) (j, l)
    (Matrix.trace (P_x x * J)).re * 3 =
      ((Ψ 0 0 0 0).re + x * (Ψ 2 2 2 2).re - 2 * Real.sqrt x * (Ψ 0 0 2 2).re) / (1 + x) +
      ((Ψ 1 0 1 0).re + (Ψ 2 1 2 1).re + 2 * (Ψ 1 0 2 1).re) / 2 +
      ((Ψ 0 1 0 1).re + (Ψ 1 2 1 2).re + 2 * (Ψ 0 1 1 2).re) / 2 := by
  intro Ψ
  have h1x : 0 < 1 + x := by linarith
  have hs1x : Real.sqrt (1 + x) * Real.sqrt (1 + x) = 1 + x := Real.mul_self_sqrt (le_of_lt h1x)
  have hsx : Real.sqrt x * Real.sqrt x = x := Real.mul_self_sqrt (le_of_lt hx)
  have hs2 : Real.sqrt 2 * Real.sqrt 2 = 2 := Real.mul_self_sqrt (by norm_num)
  have hsym : ∀ a b : Fin 3 × Fin 3, (J b a).re = (J a b).re := by
    intro a b
    have h := congr_fun (congr_fun hJ a) b
    simp only [Matrix.conjTranspose_apply] at h
    simpa using congr_arg Complex.re h
  have htr : Matrix.trace (P_x x * J) =
      ∑ σ : Fin 3, ∑ a : Fin 3 × Fin 3, ∑ b : Fin 3 × Fin 3,
        star (v_ls x σ a) * J a b * v_ls x σ b := by
    dsimp [P_x]
    rw [Finset.sum_mul, Matrix.trace_sum]
    apply Finset.sum_congr rfl; intro σ _
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.vecMulVec_apply, Pi.star_apply]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl; intro a _
    apply Finset.sum_congr rfl; intro b _
    simp only [Complex.star_def]; ring
  rw [htr, Fin.sum_univ_three]
  -- Evaluate each of the 3 rank-1 terms via quad_two_support:
  have h0 : (∑ a : Fin 3 × Fin 3, ∑ b : Fin 3 × Fin 3, star (v_ls x 0 a) * J a b * v_ls x 0 b).re * 3 =
      ((Ψ 0 0 0 0).re + x * (Ψ 2 2 2 2).re - 2 * Real.sqrt x * (Ψ 0 0 2 2).re) / (1 + x) := by
    have hv0 : v_ls x 0 = fun a =>
        if a = (0, 0) then ((1 / Real.sqrt (1 + x) : ℝ) : ℂ)
        else if a = (2, 2) then -((Real.sqrt x / Real.sqrt (1 + x) : ℝ) : ℂ) else 0 := by
      ext ⟨i, k⟩; simp [v_ls]
    rw [hv0, quad_two_support J (0, 0) (2, 2) (by decide)]
    simp only [Complex.add_re, Complex.mul_re, Complex.neg_re, Complex.neg_im,
      Complex.ofReal_re, Complex.ofReal_im, star_neg, Complex.star_def, Complex.conj_ofReal,
      zero_mul, mul_zero, sub_zero, add_zero, hsym (0, 0) (2, 2), Ψ, Complex.re_ofNat, Complex.im_ofNat]
    have hsq1 : (1 / Real.sqrt (1 + x)) * (1 / Real.sqrt (1 + x)) = 1 / (1 + x) := by
      rw [one_div_mul_one_div, hs1x]
    have hsq2 : (Real.sqrt x / Real.sqrt (1 + x)) * (Real.sqrt x / Real.sqrt (1 + x)) = x / (1 + x) := by
      rw [div_mul_div_comm, hsx, hs1x]
    have hsq3 : (1 / Real.sqrt (1 + x)) * (Real.sqrt x / Real.sqrt (1 + x)) = Real.sqrt x / (1 + x) := by
      rw [div_mul_div_comm, one_mul, hs1x]
    linear_combination
      3 * (J (0, 0) (0, 0)).re * hsq1 +
      3 * (J (2, 2) (2, 2)).re * hsq2 -
      6 * (J (0, 0) (2, 2)).re * hsq3
  have h1 : (∑ a : Fin 3 × Fin 3, ∑ b : Fin 3 × Fin 3, star (v_ls x 1 a) * J a b * v_ls x 1 b).re * 3 =
      ((Ψ 1 0 1 0).re + (Ψ 2 1 2 1).re + 2 * (Ψ 1 0 2 1).re) / 2 := by
    have hv1 : v_ls x 1 = fun a =>
        if a = (1, 0) then ((1 / Real.sqrt 2 : ℝ) : ℂ)
        else if a = (2, 1) then ((1 / Real.sqrt 2 : ℝ) : ℂ) else 0 := by
      ext ⟨i, k⟩; fin_cases i <;> fin_cases k <;> simp [v_ls]
    rw [hv1, quad_two_support J (1, 0) (2, 1) (by decide)]
    simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
      Complex.star_def, Complex.conj_ofReal, zero_mul, mul_zero, sub_zero, add_zero,
      hsym (1, 0) (2, 1), Ψ, Complex.re_ofNat, Complex.im_ofNat]
    have hsq : (1 / Real.sqrt 2) * (1 / Real.sqrt 2) = 1 / 2 := by rw [one_div_mul_one_div, hs2]
    linear_combination
      3 * ((J (1, 0) (1, 0)).re + 2 * (J (1, 0) (2, 1)).re + (J (2, 1) (2, 1)).re) * hsq
  have h2 : (∑ a : Fin 3 × Fin 3, ∑ b : Fin 3 × Fin 3, star (v_ls x 2 a) * J a b * v_ls x 2 b).re * 3 =
      ((Ψ 0 1 0 1).re + (Ψ 1 2 1 2).re + 2 * (Ψ 0 1 1 2).re) / 2 := by
    have hv2 : v_ls x 2 = fun a =>
        if a = (0, 1) then ((1 / Real.sqrt 2 : ℝ) : ℂ)
        else if a = (1, 2) then ((1 / Real.sqrt 2 : ℝ) : ℂ) else 0 := by
      ext ⟨i, k⟩; fin_cases i <;> fin_cases k <;> simp [v_ls]
    rw [hv2, quad_two_support J (0, 1) (1, 2) (by decide)]
    simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
      Complex.star_def, Complex.conj_ofReal, zero_mul, mul_zero, sub_zero, add_zero,
      hsym (0, 1) (1, 2), Ψ, Complex.re_ofNat, Complex.im_ofNat]
    have hsq : (1 / Real.sqrt 2) * (1 / Real.sqrt 2) = 1 / 2 := by rw [one_div_mul_one_div, hs2]
    linear_combination
      3 * ((J (0, 1) (0, 1)).re + 2 * (J (0, 1) (1, 2)).re + (J (1, 2) (1, 2)).re) * hsq
  simp only [Complex.add_re]
  linarith

/-! ### Part 2: Counterexample F.10 — Explicit 6D Signed-Permutation Unitary Comparator `𝒯` -/

/-- The four raw Kraus blocks of `𝒯` before `/ √2` (Paper III, Eq. F.28). -/
def T_raw : Fin 4 → Matrix (Fin 3) (Fin 3) ℂ
  | 0 => E3 0 0 - E3 2 2
  | 1 => E3 1 0
  | 2 => E3 0 1
  | 3 => E3 2 1 + E3 1 2

/-- The explicit 6×6 signed-permutation unitary `U_T` in bath-first block order `Fin 2 × Fin 3`
    (Paper III, Counterexample F.10). -/
def U_comparator : Matrix (Fin 2 × Fin 3) (Fin 2 × Fin 3) ℂ :=
  Matrix.of fun ⟨b', s'⟩ ⟨b, s⟩ =>
    match b', b with
    | 0, 0 => T_raw 0 s' s
    | 0, 1 => T_raw 1 s' s
    | 1, 0 => T_raw 2 s' s
    | 1, 1 => T_raw 3 s' s

/-- `U_comparator` is a 6×6 unitary matrix (`Uᴴ U = I₆` and `U Uᴴ = I₆`). -/
theorem U_comparator_unitary :
    U_comparatorᴴ * U_comparator = 1 ∧ U_comparator * U_comparatorᴴ = 1 := by
  constructor <;>
  · ext ⟨b1, s1⟩ ⟨b2, s2⟩
    fin_cases b1 <;> fin_cases s1 <;> fin_cases b2 <;> fin_cases s2 <;>
      simp [U_comparator, T_raw, E3, Matrix.mul_apply, Matrix.conjTranspose_apply,
        Matrix.one_apply, Fintype.sum_prod_type, Fin.sum_univ_two, Fin.sum_univ_three]

/-- Channel action of comparator `𝒯` on a 3×3 matrix `A`. -/
noncomputable def T_channel (A : Matrix (Fin 3) (Fin 3) ℂ) : Matrix (Fin 3) (Fin 3) ℂ :=
  ((1 / 2 : ℝ) : ℂ) • ∑ k : Fin 4, T_raw k * A * (T_raw k)ᴴ

/-- `T_channel A` equals the bath partial trace of `U_comparator * (I₂/2 ⊗ A) * U_comparatorᴴ`. -/
theorem T_channel_eq_partialTrace_U_comparator (A : Matrix (Fin 3) (Fin 3) ℂ) :
    T_channel A = Matrix.of fun i j =>
      ∑ b : Fin 2,
        (U_comparator *
          (Matrix.of fun (x y : Fin 2 × Fin 3) =>
            if x.1 = y.1 then ((1 / 2 : ℝ) : ℂ) * A x.2 y.2 else 0) *
          U_comparatorᴴ) (b, i) (b, j) := by
  ext i j
  simp only [T_channel, Matrix.smul_apply, Matrix.add_apply, Matrix.of_apply, smul_eq_mul,
    Matrix.mul_apply, Matrix.conjTranspose_apply, Fintype.sum_prod_type,
    Fin.sum_univ_two, Fin.sum_univ_three, Fin.sum_univ_four, U_comparator, ↓reduceIte,
    Fin.isValue, Fin.zero_eta, Fin.mk_one, zero_ne_one, one_ne_zero, zero_mul, mul_zero,
    add_zero, zero_add]
  ring

/-- Channel action of target `Q₀` (degenerate `x = 1`) on a 3×3 matrix `A`. -/
noncomputable def Q0_channel (A : Matrix (Fin 3) (Fin 3) ℂ) : Matrix (Fin 3) (Fin 3) ℂ :=
  ∑ σ : Fin 3, K_ls 1 σ * A * (K_ls 1 σ)ᴴ

/-- **Counterexample F.10 (Part A):** `𝒯` and `Q₀` have identical basis populations
    `⟨i|𝒯(E_{kk})|i⟩ = ⟨i|Q₀(E_{kk})|i⟩` and identical retained coherences
    `⟨i|𝒯(E_{ij})|j⟩ = ⟨i|Q₀(E_{ij})|j⟩` for all `i, j, k : Fin 3`. -/
theorem comparator_matches_populations_and_retained_coherences :
    (∀ i k : Fin 3, T_channel (E3 k k) i i = Q0_channel (E3 k k) i i) ∧
    (∀ i j : Fin 3, T_channel (E3 i j) i j = Q0_channel (E3 i j) i j) := by
  have hs2 : ((Real.sqrt 2 : ℝ) : ℂ) * ((Real.sqrt 2 : ℝ) : ℂ) = 2 := by
    exact_mod_cast Real.mul_self_sqrt (show (0 : ℝ) ≤ 2 by norm_num)
  have h12 : ((Real.sqrt 2 : ℝ) : ℂ)⁻¹ * ((Real.sqrt 2 : ℝ) : ℂ)⁻¹ = (1 / 2 : ℂ) := by
    rw [← mul_inv, hs2]; norm_num
  have hq : ((Real.sqrt (2 : ℝ)⁻¹ : ℝ) : ℂ) * ((Real.sqrt (2 : ℝ)⁻¹ : ℝ) : ℂ) = (1 / 2 : ℂ) := by
    have h1 : Real.sqrt (2 : ℝ)⁻¹ * Real.sqrt (2 : ℝ)⁻¹ = (2 : ℝ)⁻¹ := Real.mul_self_sqrt (by norm_num)
    have h2 : ((Real.sqrt (2 : ℝ)⁻¹ : ℝ) : ℂ) * ((Real.sqrt (2 : ℝ)⁻¹ : ℝ) : ℂ) = (((2 : ℝ)⁻¹ : ℝ) : ℂ) := by
      exact_mod_cast h1
    simpa [one_div] using h2
  constructor
  · intro i k
    fin_cases i <;> fin_cases k <;>
      simp [T_channel, Q0_channel, T_raw, K_ls, E3, Matrix.mul_apply, Matrix.conjTranspose_apply,
        Fin.sum_univ_four, Fin.sum_univ_three, show (1 + 1 : ℝ) = 2 by norm_num, h12, hq] <;>
      ring
  · intro i j
    fin_cases i <;> fin_cases j <;>
      simp [T_channel, Q0_channel, T_raw, K_ls, E3, Matrix.mul_apply, Matrix.conjTranspose_apply,
        Fin.sum_univ_four, Fin.sum_univ_three, show (1 + 1 : ℝ) = 2 by norm_num, h12, hq] <;>
      ring

/-- **Counterexample F.10 (Part B):** Transferred coherences vanish for `𝒯` but equal `1/2` for `Q₀`,
    and the support leakage of `𝒯` is `Tr[(I - P₁) J_𝒯] = 1/3` (Paper III, Eq. F.29). -/
theorem comparator_transfer_and_leakage :
    T_channel (E3 0 1) 1 2 = 0 ∧
    Q0_channel (E3 0 1) 1 2 = (1 / 2 : ℂ) ∧
    T_channel (E3 1 2) 0 1 = 0 ∧
    Q0_channel (E3 1 2) 0 1 = (1 / 2 : ℂ) ∧
    let J_T : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
      Matrix.of fun ⟨i, k⟩ ⟨j, l⟩ => ((1 / 3 : ℝ) : ℂ) * T_channel (E3 k l) i j
    Matrix.trace ((1 - P_x 1) * J_T) = (1 / 3 : ℂ) := by
  have hs2 : ((Real.sqrt 2 : ℝ) : ℂ) * ((Real.sqrt 2 : ℝ) : ℂ) = 2 := by
    exact_mod_cast Real.mul_self_sqrt (show (0 : ℝ) ≤ 2 by norm_num)
  have h12 : ((Real.sqrt 2 : ℝ) : ℂ)⁻¹ * ((Real.sqrt 2 : ℝ) : ℂ)⁻¹ = (1 / 2 : ℂ) := by
    rw [← mul_inv, hs2]; norm_num
  have hq : ((Real.sqrt (2 : ℝ)⁻¹ : ℝ) : ℂ) * ((Real.sqrt (2 : ℝ)⁻¹ : ℝ) : ℂ) = (1 / 2 : ℂ) := by
    have h1 : Real.sqrt (2 : ℝ)⁻¹ * Real.sqrt (2 : ℝ)⁻¹ = (2 : ℝ)⁻¹ := Real.mul_self_sqrt (by norm_num)
    have h2 : ((Real.sqrt (2 : ℝ)⁻¹ : ℝ) : ℂ) * ((Real.sqrt (2 : ℝ)⁻¹ : ℝ) : ℂ) = (((2 : ℝ)⁻¹ : ℝ) : ℂ) := by
      exact_mod_cast h1
    simpa [one_div] using h2
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · simp [T_channel, T_raw, E3, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_four, Fin.sum_univ_three]
  · simp [Q0_channel, K_ls, E3, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_three,
      show (1 + 1 : ℝ) = 2 by norm_num, h12]
  · simp [T_channel, T_raw, E3, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_four, Fin.sum_univ_three]
  · simp [Q0_channel, K_ls, E3, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_three,
      show (1 + 1 : ℝ) = 2 by norm_num, h12]
  · intro J_T
    have htr : Matrix.trace ((1 - P_x 1) * J_T) = Matrix.trace J_T - Matrix.trace (P_x 1 * J_T) := by
      rw [sub_mul, Matrix.one_mul, Matrix.trace_sub]
    rw [htr]
    have h1 : Matrix.trace J_T = 1 := by
      simp [J_T, T_channel, T_raw, E3, Matrix.trace, Matrix.diag, Matrix.mul_apply,
        Matrix.conjTranspose_apply, Fintype.sum_prod_type, Fin.sum_univ_three, Fin.sum_univ_four]
      norm_num
    have h2 : Matrix.trace (P_x 1 * J_T) = (2 / 3 : ℂ) := by
      simp [J_T, P_x, v_ls, T_channel, T_raw, E3, Matrix.trace, Matrix.diag, Matrix.mul_apply,
        Matrix.vecMulVec_apply, Matrix.conjTranspose_apply, Fintype.sum_prod_type,
        Fin.sum_univ_three, Fin.sum_univ_four, show (1 + 1 : ℝ) = 2 by norm_num, h12]
      ring
    rw [h1, h2]; ring

/-! ### Part 3: Bath-Dimension-Uniform Thermal Floor (Theorem F.8) -/

/-- Exact derivation of the Gibbs-weight shift law from strict energy conservation
    `[H_S ⊗ I + I ⊗ H_B, U] = 0` with `H_S = Ω diag(0, 1, 2)` and `x = e^{-βΩ}`. -/
theorem energy_conservation_implies_gibbs_shift {s : ℕ} (β Ω : ℝ) (E_B : Fin s → ℝ)
    (U : Matrix (Fin 3 × Fin s) (Fin 3 × Fin s) ℂ)
    (hcomm : ∀ (a b : Fin 3) (p q : Fin s),
      ((((a : ℕ) : ℝ) * Ω + E_B p : ℝ) : ℂ) * U (a, p) (b, q) =
      U (a, p) (b, q) * ((((b : ℕ) : ℝ) * Ω + E_B q : ℝ) : ℂ)) :
    let x := Real.exp (-β * Ω)
    let Z := ∑ r : Fin s, Real.exp (-β * E_B r)
    let γ : Fin s → ℝ := fun r => Real.exp (-β * E_B r) / Z
    ∀ (a b : Fin 3) (p q : Fin s), U (a, p) (b, q) ≠ 0 →
      γ p = x ^ ((b : ℤ) - (a : ℤ)) * γ q := by
  intro x Z γ a b p q hne
  have hE : ((a : ℕ) : ℝ) * Ω + E_B p = ((b : ℕ) : ℝ) * Ω + E_B q := by
    have hc := hcomm a b p q
    have hdiff : (((((a : ℕ) : ℝ) * Ω + E_B p) - (((b : ℕ) : ℝ) * Ω + E_B q) : ℝ) : ℂ) *
        U (a, p) (b, q) = 0 := by
      rw [Complex.ofReal_sub, sub_mul, hc, mul_comm, sub_self]
    have h0 := (mul_eq_zero.mp hdiff).resolve_right hne
    have h0r : (((a : ℕ) : ℝ) * Ω + E_B p) - (((b : ℕ) : ℝ) * Ω + E_B q) = 0 := by exact_mod_cast h0
    linarith
  have hEp : -β * E_B p = (((b : ℤ) - (a : ℤ) : ℤ) : ℝ) * (-β * Ω) + (-β * E_B q) := by
    have hsub : (((b : ℤ) - (a : ℤ) : ℤ) : ℝ) = ((b : ℕ) : ℝ) - ((a : ℕ) : ℝ) := by
      push_cast; rfl
    rw [hsub]
    linear_combination -β * hE
  dsimp [γ, x]
  have hexp_zpow : Real.exp ((((b : ℤ) - (a : ℤ) : ℤ) : ℝ) * (-β * Ω)) =
      (Real.exp (-β * Ω)) ^ ((b : ℤ) - (a : ℤ)) := by
    rw [← Real.rpow_intCast, ← Real.exp_mul, mul_comm]
  rw [hEp, Real.exp_add, hexp_zpow, mul_div_assoc]

/-- Squared Frobenius (Hilbert–Schmidt) norm `‖M‖_F² = ∑_{i,j} |M_{ij}|²`. -/
noncomputable def frobSq {α β : Type*} [Fintype α] [Fintype β] (M : Matrix α β ℂ) : ℝ :=
  ∑ i : α, ∑ j : β, Complex.normSq (M i j)

lemma frobSq_nonneg {α β : Type*} [Fintype α] [Fintype β] (M : Matrix α β ℂ) : 0 ≤ frobSq M :=
  Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _

/-- Operator-norm bound `‖M‖_op ≤ c` (`c ≥ 0`), expressed directly via `ℓ²` vector norms. -/
def OpNormLe {α β : Type*} [Fintype α] [Fintype β] (M : Matrix α β ℂ) (c : ℝ) : Prop :=
  0 ≤ c ∧ ∀ v : β → ℂ, ∑ i : α, Complex.normSq ((M *ᵥ v) i) ≤ c ^ 2 * ∑ j : β, Complex.normSq (v j)

/-- Cauchy–Schwarz for finite complex sums (real form). -/
lemma norm_sum_star_mul_le {ι : Type*} [Fintype ι] (f g : ι → ℂ) :
    ‖∑ i : ι, star (f i) * g i‖ ^ 2 ≤
    (∑ i : ι, Complex.normSq (f i)) * (∑ i : ι, Complex.normSq (g i)) := by
  rw [← Complex.normSq_eq_norm_sq]
  set A : ℝ := ∑ i, Complex.normSq (f i)
  set B : ℝ := ∑ i, Complex.normSq (g i)
  set Z : ℂ := ∑ i, star (f i) * g i
  have hA : 0 ≤ A := Finset.sum_nonneg fun i _ => Complex.normSq_nonneg _
  by_cases hA0 : A = 0
  · have hf0 : ∀ i, f i = 0 := fun i =>
      Complex.normSq_eq_zero.mp (le_antisymm
        (by linarith [Finset.single_le_sum (fun j _ => Complex.normSq_nonneg (f j)) (Finset.mem_univ i)])
        (Complex.normSq_nonneg _))
    have hZ0 : Z = 0 := by dsimp [Z]; apply Finset.sum_eq_zero; intro i _; simp [hf0 i]
    rw [hZ0, map_zero, hA0, zero_mul]
  · have hApos : 0 < A := lt_of_le_of_ne hA (Ne.symm hA0)
    have hnn : 0 ≤ ∑ i : ι, Complex.normSq ((A : ℂ) * g i - Z * f i) :=
      Finset.sum_nonneg fun i _ => Complex.normSq_nonneg _
    have hexp : ∑ i : ι, Complex.normSq ((A : ℂ) * g i - Z * f i) = A ^ 2 * B - A * Complex.normSq Z := by
      have h1 : ∀ z : ℂ, (Complex.normSq z : ℂ) = star z * z := fun z => by
        rw [mul_comm]; exact (Complex.mul_conj z).symm
      have hsum : ((∑ i : ι, Complex.normSq ((A : ℂ) * g i - Z * f i) : ℝ) : ℂ) =
          ((A ^ 2 * B - A * Complex.normSq Z : ℝ) : ℂ) := by
        rw [Complex.ofReal_sum]
        have hpt : ∀ i : ι, (Complex.normSq ((A : ℂ) * g i - Z * f i) : ℂ) =
            ((A ^ 2 : ℝ) : ℂ) * (Complex.normSq (g i) : ℂ) +
            (Complex.normSq Z : ℂ) * (Complex.normSq (f i) : ℂ) -
            (A : ℂ) * Z * (star (g i) * f i) -
            (A : ℂ) * star Z * (star (f i) * g i) := by
          intro i; rw [h1, h1 (g i), h1 Z, h1 (f i)]
          simp only [star_sub, star_mul, Complex.star_def, Complex.conj_ofReal]; push_cast; ring
        simp only [hpt, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
        have hZstar : ∑ i : ι, star (g i) * f i = star Z := by
          dsimp [Z]; rw [map_sum]; apply Finset.sum_congr rfl; intro i _; simp [mul_comm]
        have hA1 : ∑ i : ι, (Complex.normSq (f i) : ℂ) = (A : ℂ) := by rw [← Complex.ofReal_sum]
        have hB1 : ∑ i : ι, (Complex.normSq (g i) : ℂ) = (B : ℂ) := by rw [← Complex.ofReal_sum]
        rw [hZstar, hA1, hB1]; change _ - (A : ℂ) * star Z * Z = _
        push_cast; rw [h1 Z]; ring
      exact_mod_cast hsum
    rw [hexp] at hnn; nlinarith

lemma frob_cauchy_schwarz {α β : Type*} [Fintype α] [Fintype β]
    (X Y : Matrix α β ℂ) :
    ‖Matrix.trace (Xᴴ * Y)‖ ≤ Real.sqrt (frobSq X) * Real.sqrt (frobSq Y) := by
  have htr : Matrix.trace (Xᴴ * Y) = ∑ ij : α × β, star (X ij.1 ij.2) * Y ij.1 ij.2 := by
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply, Fintype.sum_prod_type]
    rw [Finset.sum_comm]
  rw [htr]
  have hcs := norm_sum_star_mul_le (fun ij : α × β => X ij.1 ij.2) (fun ij : α × β => Y ij.1 ij.2)
  simp only [Fintype.sum_prod_type] at hcs
  change ‖∑ ij : α × β, star (X ij.1 ij.2) * Y ij.1 ij.2‖ ≤ Real.sqrt (frobSq X) * Real.sqrt (frobSq Y)
  have hcs' : ‖∑ ij : α × β, star (X ij.1 ij.2) * Y ij.1 ij.2‖ ^ 2 ≤ frobSq X * frobSq Y := by
    simpa [frobSq, Fintype.sum_prod_type] using hcs
  rw [← Real.sqrt_sq (norm_nonneg _), ← Real.sqrt_mul (frobSq_nonneg X)]
  exact Real.sqrt_le_sqrt hcs'

/-- Submultiplicativity of Frobenius norm under an operator-norm contraction:
    if `OpNormLe W 1`, then `frobSq (W * A) ≤ frobSq A` and `frobSq (A * Wᴴ) ≤ frobSq A`
    (assuming `OpNormLe Wᴴ 1` for the right action). -/
lemma frobSq_mul_left_le {α β γ : Type*} [Fintype α] [Fintype β] [Fintype γ]
    (W : Matrix α β ℂ) (A : Matrix β γ ℂ) (c : ℝ) (hW : OpNormLe W c) :
    frobSq (W * A) ≤ c ^ 2 * frobSq A := by
  dsimp [frobSq]
  rw [Finset.sum_comm, Finset.mul_sum]
  calc ∑ j : γ, ∑ i : α, Complex.normSq ((W * A) i j)
      = ∑ j : γ, ∑ i : α, Complex.normSq ((W *ᵥ fun k => A k j) i) := rfl
    _ ≤ ∑ j : γ, c ^ 2 * ∑ k : β, Complex.normSq (A k j) :=
          Finset.sum_le_sum fun j _ => hW.2 (fun k => A k j)
    _ = ∑ j : γ, ∑ k : β, c ^ 2 * Complex.normSq (A k j) := by
          apply Finset.sum_congr rfl; intro j _; rw [Finset.mul_sum]
    _ = ∑ k : β, ∑ j : γ, c ^ 2 * Complex.normSq (A k j) := Finset.sum_comm
    _ = ∑ k : β, c ^ 2 * ∑ j : γ, Complex.normSq (A k j) := by
          apply Finset.sum_congr rfl; intro k _; rw [← Finset.mul_sum]

lemma frobSq_conjTranspose {α β : Type*} [Fintype α] [Fintype β] (A : Matrix α β ℂ) :
    frobSq Aᴴ = frobSq A := by
  dsimp [frobSq]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl; intro i _
  apply Finset.sum_congr rfl; intro j _
  simp [Matrix.conjTranspose_apply]

lemma frobSq_mul_right_le {α β γ : Type*} [Fintype α] [Fintype β] [Fintype γ]
    (A : Matrix α β ℂ) (W : Matrix β γ ℂ) (c : ℝ) (hWh : OpNormLe Wᴴ c) :
    frobSq (A * W) ≤ c ^ 2 * frobSq A := by
  rw [← frobSq_conjTranspose (A * W), Matrix.conjTranspose_mul, ← frobSq_conjTranspose A]
  exact frobSq_mul_left_le Wᴴ Aᴴ c hWh

/-- **Variational Schatten-1 / Frobenius Bridge (Paper III, Lemma F.6):**
    For ANY two matrices `A, B` and ANY contraction `W` (`OpNormLe W 1` and `OpNormLe Wᴴ 1`):
    `‖Tr(W * (Aᴴ * A - Bᴴ * B))‖ ≤ (‖A‖_F + ‖B‖_F) * ‖A - B‖_F`. -/
theorem variational_schatten1_bridge {α β : Type*} [Fintype α] [Fintype β]
    (A B : Matrix α β ℂ) (W : Matrix β β ℂ)
    (hW : OpNormLe W 1) (hWh : OpNormLe Wᴴ 1) :
    ‖Matrix.trace (W * (Aᴴ * A - Bᴴ * B))‖ ≤
    (Real.sqrt (frobSq A) + Real.sqrt (frobSq B)) * Real.sqrt (frobSq (A - B)) := by
  have hsplit : Matrix.trace (W * (Aᴴ * A - Bᴴ * B)) =
      Matrix.trace ((A * Wᴴ)ᴴ * (A - B)) + Matrix.trace ((A - B)ᴴ * (B * W)) := by
    have h1 : W * (Aᴴ * A - Bᴴ * B) = W * Aᴴ * (A - B) + W * (A - B)ᴴ * B := by
      simp only [Matrix.conjTranspose_sub, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_assoc]; abel
    rw [h1, Matrix.trace_add]
    congr 1
    · rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc]
    · rw [Matrix.mul_assoc, Matrix.trace_mul_comm, Matrix.mul_assoc]
  rw [hsplit]
  have ht1 := frob_cauchy_schwarz (A * Wᴴ) (A - B)
  have ht2 := frob_cauchy_schwarz (A - B) (B * W)
  have hAW : Real.sqrt (frobSq (A * Wᴴ)) ≤ Real.sqrt (frobSq A) := by
    apply Real.sqrt_le_sqrt
    have := frobSq_mul_right_le A Wᴴ 1 (by simpa using hW)
    linarith
  have hBW : Real.sqrt (frobSq (B * W)) ≤ Real.sqrt (frobSq B) := by
    apply Real.sqrt_le_sqrt
    have := frobSq_mul_right_le B W 1 hWh
    linarith
  calc ‖Matrix.trace ((A * Wᴴ)ᴴ * (A - B)) + Matrix.trace ((A - B)ᴴ * (B * W))‖
      ≤ ‖Matrix.trace ((A * Wᴴ)ᴴ * (A - B))‖ + ‖Matrix.trace ((A - B)ᴴ * (B * W))‖ := norm_add_le _ _
    _ ≤ Real.sqrt (frobSq (A * Wᴴ)) * Real.sqrt (frobSq (A - B)) +
        Real.sqrt (frobSq (A - B)) * Real.sqrt (frobSq (B * W)) := add_le_add ht1 ht2
    _ ≤ Real.sqrt (frobSq A) * Real.sqrt (frobSq (A - B)) +
        Real.sqrt (frobSq (A - B)) * Real.sqrt (frobSq B) := by
          have hnn : 0 ≤ Real.sqrt (frobSq (A - B)) := Real.sqrt_nonneg _
          nlinarith
    _ = (Real.sqrt (frobSq A) + Real.sqrt (frobSq B)) * Real.sqrt (frobSq (A - B)) := by ring

/-- Operator norm closure under scaling, addition, and multiplication. -/
lemma opNormLe_smul {α β : Type*} [Fintype α] [Fintype β] (M : Matrix α β ℂ) (r c : ℝ)
    (hM : OpNormLe M c) : OpNormLe ((r : ℂ) • M) (|r| * c) := by
  refine ⟨mul_nonneg (abs_nonneg r) hM.1, fun v => ?_⟩
  have h1 : ∀ i, Complex.normSq ((((r : ℂ) • M) *ᵥ v) i) = r ^ 2 * Complex.normSq ((M *ᵥ v) i) := by
    intro i
    have : (((r : ℂ) • M) *ᵥ v) i = (r : ℂ) * (M *ᵥ v) i := by
      simp [Matrix.mulVec, dotProduct, Finset.mul_sum, mul_assoc]
    rw [this, map_mul, Complex.normSq_ofReal]; ring
  simp only [h1, ← Finset.mul_sum, mul_pow, sq_abs]
  nlinarith [hM.2 v, sq_nonneg r]

lemma opNormLe_add {α β : Type*} [Fintype α] [Fintype β] (M₁ M₂ : Matrix α β ℂ) (c₁ c₂ : ℝ)
    (h₁ : OpNormLe M₁ c₁) (h₂ : OpNormLe M₂ c₂) : OpNormLe (M₁ + M₂) (c₁ + c₂) := by
  refine ⟨add_nonneg h₁.1 h₂.1, fun v => ?_⟩
  set u₁ := M₁ *ᵥ v
  set u₂ := M₂ *ᵥ v
  have hsum : (M₁ + M₂) *ᵥ v = u₁ + u₂ := Matrix.add_mulVec M₁ M₂ v
  rw [hsum]
  have htri : ∑ i : α, Complex.normSq (u₁ i + u₂ i) ≤
      (Real.sqrt (∑ i, Complex.normSq (u₁ i)) + Real.sqrt (∑ i, Complex.normSq (u₂ i))) ^ 2 := by
    have hexp : ∑ i : α, Complex.normSq (u₁ i + u₂ i) =
        (∑ i, Complex.normSq (u₁ i)) + (∑ i, Complex.normSq (u₂ i)) +
        2 * (∑ i, star (u₁ i) * u₂ i).re := by
      have hpt : ∀ i, Complex.normSq (u₁ i + u₂ i) =
          Complex.normSq (u₁ i) + Complex.normSq (u₂ i) + 2 * (star (u₁ i) * u₂ i).re := by
        intro i; simp [Complex.normSq_apply, Complex.mul_re]; ring
      simp only [hpt, Finset.sum_add_distrib, ← Finset.mul_sum, Complex.re_sum]
    rw [hexp]
    have hcs := norm_sum_star_mul_le u₁ u₂
    have hre : (∑ i, star (u₁ i) * u₂ i).re ≤ ‖∑ i, star (u₁ i) * u₂ i‖ := Complex.re_le_norm _
    have hnn1 : 0 ≤ ∑ i, Complex.normSq (u₁ i) := Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _
    have hnn2 : 0 ≤ ∑ i, Complex.normSq (u₂ i) := Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _
    have hsq1 : Real.sqrt (∑ i, Complex.normSq (u₁ i)) ^ 2 = ∑ i, Complex.normSq (u₁ i) := Real.sq_sqrt hnn1
    have hsq2 : Real.sqrt (∑ i, Complex.normSq (u₂ i)) ^ 2 = ∑ i, Complex.normSq (u₂ i) := Real.sq_sqrt hnn2
    have hprod : ‖∑ i, star (u₁ i) * u₂ i‖ ≤ Real.sqrt (∑ i, Complex.normSq (u₁ i)) * Real.sqrt (∑ i, Complex.normSq (u₂ i)) := by
      rw [← Real.sqrt_sq (norm_nonneg _), ← Real.sqrt_mul hnn1]
      exact Real.sqrt_le_sqrt hcs
    nlinarith [hre, hprod, hsq1, hsq2]
  have hv_nn : 0 ≤ ∑ j : β, Complex.normSq (v j) := Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _
  have hs1 : Real.sqrt (∑ i, Complex.normSq (u₁ i)) ≤ c₁ * Real.sqrt (∑ j, Complex.normSq (v j)) := by
    have : Real.sqrt (∑ i, Complex.normSq (u₁ i)) ≤ Real.sqrt (c₁ ^ 2 * ∑ j, Complex.normSq (v j)) :=
      Real.sqrt_le_sqrt (h₁.2 v)
    rwa [Real.sqrt_mul (sq_nonneg c₁), Real.sqrt_sq h₁.1] at this
  have hs2 : Real.sqrt (∑ i, Complex.normSq (u₂ i)) ≤ c₂ * Real.sqrt (∑ j, Complex.normSq (v j)) := by
    have : Real.sqrt (∑ i, Complex.normSq (u₂ i)) ≤ Real.sqrt (c₂ ^ 2 * ∑ j, Complex.normSq (v j)) :=
      Real.sqrt_le_sqrt (h₂.2 v)
    rwa [Real.sqrt_mul (sq_nonneg c₂), Real.sqrt_sq h₂.1] at this
  have hsum_s : Real.sqrt (∑ i, Complex.normSq (u₁ i)) + Real.sqrt (∑ i, Complex.normSq (u₂ i)) ≤
      (c₁ + c₂) * Real.sqrt (∑ j, Complex.normSq (v j)) := by linarith
  have hsq_v : Real.sqrt (∑ j, Complex.normSq (v j)) ^ 2 = ∑ j, Complex.normSq (v j) := Real.sq_sqrt hv_nn
  calc ∑ i : α, Complex.normSq ((u₁ + u₂) i)
      ≤ (Real.sqrt (∑ i, Complex.normSq (u₁ i)) + Real.sqrt (∑ i, Complex.normSq (u₂ i))) ^ 2 := htri
    _ ≤ ((c₁ + c₂) * Real.sqrt (∑ j, Complex.normSq (v j))) ^ 2 := by gcongr
    _ = (c₁ + c₂) ^ 2 * ∑ j, Complex.normSq (v j) := by rw [mul_pow, hsq_v]

lemma opNormLe_mul {α β γ : Type*} [Fintype α] [Fintype β] [Fintype γ]
    (M₁ : Matrix α β ℂ) (M₂ : Matrix β γ ℂ) (c₁ c₂ : ℝ)
    (h₁ : OpNormLe M₁ c₁) (h₂ : OpNormLe M₂ c₂) : OpNormLe (M₁ * M₂) (c₁ * c₂) := by
  refine ⟨mul_nonneg h₁.1 h₂.1, fun v => ?_⟩
  rw [← Matrix.mulVec_mulVec]
  calc ∑ i : α, Complex.normSq ((M₁ *ᵥ (M₂ *ᵥ v)) i)
      ≤ c₁ ^ 2 * ∑ j : β, Complex.normSq ((M₂ *ᵥ v) j) := h₁.2 (M₂ *ᵥ v)
    _ ≤ c₁ ^ 2 * (c₂ ^ 2 * ∑ k : γ, Complex.normSq (v k)) :=
          mul_le_mul_of_nonneg_left (h₂.2 v) (sq_nonneg c₁)
    _ = (c₁ * c₂) ^ 2 * ∑ k : γ, Complex.normSq (v k) := by ring

/-- A finite-Gibbs-bath thermal operation for the qutrit Hamiltonian `H_S = Ω diag(0, 1, 2)`
    at inverse temperature `β` (`x = e^{-βΩ} ∈ (0, 1]`), for **arbitrary finite bath dimension `s`**. -/
structure ThermalOp (s : ℕ) (x : ℝ) where
  hx_pos : 0 < x
  hx_le : x ≤ 1
  γ : Fin s → ℝ
  hγ_pos : ∀ p, 0 < γ p
  hγ_sum : ∑ p : Fin s, γ p = 1
  U : Matrix (Fin 3 × Fin s) (Fin 3 × Fin s) ℂ
  hU_unitary_left : Uᴴ * U = 1
  hU_unitary_right : U * Uᴴ = 1
  hU_shift : ∀ (a b : Fin 3) (p q : Fin s),
    U (a, p) (b, q) ≠ 0 → γ p = x ^ ((b : ℤ) - (a : ℤ)) * γ q

namespace ThermalOp

variable {s : ℕ} {x : ℝ} (T : ThermalOp s x)

def Ublock (a b : Fin 3) : Matrix (Fin s) (Fin s) ℂ :=
  Matrix.of fun p q => T.U (a, p) (b, q)

def γB : Matrix (Fin s) (Fin s) ℂ := Matrix.diagonal fun p => (T.γ p : ℂ)

noncomputable def sqrtγB : Matrix (Fin s) (Fin s) ℂ :=
  Matrix.diagonal fun p => (Real.sqrt (T.γ p) : ℂ)

noncomputable def sqrtΓB : Matrix (Fin 3 × Fin s) (Fin 3 × Fin s) ℂ :=
  Matrix.diagonal fun ⟨_, p⟩ => (Real.sqrt (T.γ p) : ℂ)

noncomputable def B0 : Matrix (Fin s) (Fin s) ℂ :=
  ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) • (T.Ublock 0 0 - ((Real.sqrt x : ℝ) : ℂ) • T.Ublock 2 2)

noncomputable def Bplus : Matrix (Fin s) (Fin s) ℂ :=
  ((Real.sqrt ((1 + x) / x) / 2 : ℝ) : ℂ) • (T.Ublock 1 0 + T.Ublock 2 1)

noncomputable def Bminus : Matrix (Fin s) (Fin s) ℂ :=
  ((Real.sqrt (1 + x) / 2 : ℝ) : ℂ) • (T.Ublock 0 1 + T.Ublock 1 2)

noncomputable def V : Matrix (Fin 3 × Fin s) (Fin 3 × Fin s) ℂ :=
  Matrix.of fun ⟨a, p⟩ ⟨b, q⟩ =>
    K_ls x 0 a b * T.B0 p q + K_ls x 1 a b * T.Bplus p q + K_ls x 2 a b * T.Bminus p q

noncomputable def R : Matrix (Fin s) (Fin s) ℂ := T.B0ᴴ * T.Bminus

noncomputable def τ (X : Matrix (Fin s) (Fin s) ℂ) : ℝ :=
  (Matrix.trace (X * T.γB)).re

noncomputable def leakage : ℝ :=
  frobSq ((T.U - T.V) * T.sqrtΓB) / 3

lemma leakage_nonneg : 0 ≤ T.leakage := div_nonneg (frobSq_nonneg _) (by norm_num)

/-- Every system block `U_{ab}` and its adjoint `U_{ab}ᴴ` are contractions (`OpNormLe _ 1`). -/
lemma Ublock_opNormLe (a b : Fin 3) : OpNormLe (T.Ublock a b) 1 := by
  refine ⟨by norm_num, fun v => ?_⟩
  rw [one_pow, one_mul]
  let w : Fin 3 × Fin s → ℂ := fun ⟨c, q⟩ => if c = b then v q else 0
  have hUw : ∑ y : Fin 3 × Fin s, Complex.normSq ((T.U *ᵥ w) y) = ∑ y : Fin 3 × Fin s, Complex.normSq (w y) := by
    have h1 : ∀ u : Fin 3 × Fin s → ℂ, ((∑ y, Complex.normSq (u y) : ℝ) : ℂ) = dotProduct (star u) u := by
      intro u; simp only [dotProduct, Pi.star_apply, Complex.ofReal_sum]
      apply Finset.sum_congr rfl; intro y _; rw [mul_comm]; exact (Complex.mul_conj _).symm
    have hstar : star (T.U *ᵥ w) = star w ᵥ* T.Uᴴ := by
      ext y; simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
    have h2 : dotProduct (star (T.U *ᵥ w)) (T.U *ᵥ w) = dotProduct (star w) w := by
      rw [hstar, Matrix.dotProduct_mulVec, Matrix.vecMul_vecMul, T.hU_unitary_left, Matrix.vecMul_one]
    exact_mod_cast (by rw [h1, h1]; exact h2 :
      ((∑ y, Complex.normSq ((T.U *ᵥ w) y) : ℝ) : ℂ) = ((∑ y, Complex.normSq (w y) : ℝ) : ℂ))
  have hw_eq : ∑ y : Fin 3 × Fin s, Complex.normSq (w y) = ∑ q : Fin s, Complex.normSq (v q) := by
    rw [Fintype.sum_prod_type, Finset.sum_eq_single b]
    · simp only [w, ↓reduceIte]
    · intro c _ hc; apply Finset.sum_eq_zero; intro q _; have h0 : w (c, q) = 0 := if_neg hc; rw [h0, map_zero]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hUa : ∑ p : Fin s, Complex.normSq ((T.Ublock a b *ᵥ v) p) =
      ∑ p : Fin s, Complex.normSq ((T.U *ᵥ w) (a, p)) := by
    apply Finset.sum_congr rfl; intro p _; congr 1
    simp only [Matrix.mulVec, dotProduct, Ublock, Matrix.of_apply]
    rw [Fintype.sum_prod_type, Finset.sum_eq_single b]
    · simp only [w, ↓reduceIte]
    · intro c _ hc; apply Finset.sum_eq_zero; intro q _; have h0 : w (c, q) = 0 := if_neg hc; rw [h0, mul_zero]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hle : ∑ p : Fin s, Complex.normSq ((T.U *ᵥ w) (a, p)) ≤
      ∑ c : Fin 3, ∑ p : Fin s, Complex.normSq ((T.U *ᵥ w) (c, p)) :=
    Finset.single_le_sum (f := fun c : Fin 3 => ∑ p : Fin s, Complex.normSq ((T.U *ᵥ w) (c, p)))
      (fun c _ => Finset.sum_nonneg fun p _ => Complex.normSq_nonneg _) (Finset.mem_univ a)
  have hUw' : ∑ c : Fin 3, ∑ p : Fin s, Complex.normSq ((T.U *ᵥ w) (c, p)) = ∑ y : Fin 3 × Fin s, Complex.normSq (w y) :=
    (Fintype.sum_prod_type (fun y : Fin 3 × Fin s => Complex.normSq ((T.U *ᵥ w) y))).symm.trans hUw
  exact (le_of_eq hUa).trans (hle.trans (le_of_eq (hUw'.trans hw_eq)))

lemma Ublock_conjTranspose_opNormLe (a b : Fin 3) : OpNormLe (T.Ublock a b)ᴴ 1 := by
  refine ⟨by norm_num, fun v => ?_⟩
  rw [one_pow, one_mul]
  let w : Fin 3 × Fin s → ℂ := fun ⟨c, q⟩ => if c = a then v q else 0
  have hUw : ∑ y : Fin 3 × Fin s, Complex.normSq ((T.Uᴴ *ᵥ w) y) = ∑ y : Fin 3 × Fin s, Complex.normSq (w y) := by
    have h1 : ∀ u : Fin 3 × Fin s → ℂ, ((∑ y, Complex.normSq (u y) : ℝ) : ℂ) = dotProduct (star u) u := by
      intro u; simp only [dotProduct, Pi.star_apply, Complex.ofReal_sum]
      apply Finset.sum_congr rfl; intro y _; rw [mul_comm]; exact (Complex.mul_conj _).symm
    have hstar : star (T.Uᴴ *ᵥ w) = star w ᵥ* T.U := by
      ext y; simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
    have h2 : dotProduct (star (T.Uᴴ *ᵥ w)) (T.Uᴴ *ᵥ w) = dotProduct (star w) w := by
      rw [hstar, Matrix.dotProduct_mulVec, Matrix.vecMul_vecMul, T.hU_unitary_right, Matrix.vecMul_one]
    exact_mod_cast (by rw [h1, h1]; exact h2 :
      ((∑ y, Complex.normSq ((T.Uᴴ *ᵥ w) y) : ℝ) : ℂ) = ((∑ y, Complex.normSq (w y) : ℝ) : ℂ))
  have hw_eq : ∑ y : Fin 3 × Fin s, Complex.normSq (w y) = ∑ q : Fin s, Complex.normSq (v q) := by
    rw [Fintype.sum_prod_type, Finset.sum_eq_single a]
    · simp only [w, ↓reduceIte]
    · intro c _ hc; apply Finset.sum_eq_zero; intro q _; have h0 : w (c, q) = 0 := if_neg hc; rw [h0, map_zero]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hUa : ∑ p : Fin s, Complex.normSq (((T.Ublock a b)ᴴ *ᵥ v) p) =
      ∑ p : Fin s, Complex.normSq ((T.Uᴴ *ᵥ w) (b, p)) := by
    apply Finset.sum_congr rfl; intro p _; congr 1
    simp only [Matrix.mulVec, dotProduct, Ublock, Matrix.conjTranspose_apply, Matrix.of_apply]
    rw [Fintype.sum_prod_type, Finset.sum_eq_single a]
    · simp only [w, ↓reduceIte]
    · intro c _ hc; apply Finset.sum_eq_zero; intro q _; have h0 : w (c, q) = 0 := if_neg hc; rw [h0, mul_zero]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hle : ∑ p : Fin s, Complex.normSq ((T.Uᴴ *ᵥ w) (b, p)) ≤
      ∑ c : Fin 3, ∑ p : Fin s, Complex.normSq ((T.Uᴴ *ᵥ w) (c, p)) :=
    Finset.single_le_sum (f := fun c : Fin 3 => ∑ p : Fin s, Complex.normSq ((T.Uᴴ *ᵥ w) (c, p)))
      (fun c _ => Finset.sum_nonneg fun p _ => Complex.normSq_nonneg _) (Finset.mem_univ b)
  have hUw' : ∑ c : Fin 3, ∑ p : Fin s, Complex.normSq ((T.Uᴴ *ᵥ w) (c, p)) = ∑ y : Fin 3 × Fin s, Complex.normSq (w y) :=
    (Fintype.sum_prod_type (fun y : Fin 3 × Fin s => Complex.normSq ((T.Uᴴ *ᵥ w) y))).symm.trans hUw
  exact (le_of_eq hUa).trans (hle.trans (le_of_eq (hUw'.trans hw_eq)))

/-- Operator norm caps (Paper III, Eq. F.24):
    `‖B₀ᴴ‖_op ≤ (1 + √x) / √(1 + x)`, `‖B₋‖_op ≤ √(1 + x)`, `‖B₋ᴴ‖_op ≤ √(1 + x)`,
    `‖R‖_op ≤ 1 + √x`, `‖Rᴴ‖_op ≤ 1 + √x`. -/
lemma B0_conjTranspose_opNormLe : OpNormLe T.B0ᴴ ((1 + Real.sqrt x) / Real.sqrt (1 + x)) := by
  have h1x : 0 < 1 + x := by linarith [T.hx_pos]
  have hB0h : T.B0ᴴ = ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) •
      ((T.Ublock 0 0)ᴴ + ((-Real.sqrt x : ℝ) : ℂ) • (T.Ublock 2 2)ᴴ) := by
    dsimp [B0]; simp only [Matrix.conjTranspose_smul, Matrix.conjTranspose_sub, Complex.star_def,
      Complex.conj_ofReal, Complex.ofReal_neg, neg_smul]; abel
  rw [hB0h]
  have hsub := opNormLe_add (T.Ublock 0 0)ᴴ (((-Real.sqrt x : ℝ) : ℂ) • (T.Ublock 2 2)ᴴ) 1 (Real.sqrt x)
    (T.Ublock_conjTranspose_opNormLe 0 0)
    (by simpa [abs_neg, abs_of_nonneg (Real.sqrt_nonneg x)] using
      opNormLe_smul (T.Ublock 2 2)ᴴ (-Real.sqrt x) 1 (T.Ublock_conjTranspose_opNormLe 2 2))
  have hsm := opNormLe_smul _ (1 / Real.sqrt (1 + x)) (1 + Real.sqrt x) hsub
  have hval : |1 / Real.sqrt (1 + x)| * (1 + Real.sqrt x) = (1 + Real.sqrt x) / Real.sqrt (1 + x) := by
    rw [abs_of_pos (div_pos one_pos (Real.sqrt_pos.mpr h1x)), one_div_mul_eq_div]
  rw [hval] at hsm; exact hsm

lemma B0_opNormLe : OpNormLe T.B0 ((1 + Real.sqrt x) / Real.sqrt (1 + x)) := by
  have h1x : 0 < 1 + x := by linarith [T.hx_pos]
  have hB0 : T.B0 = ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) •
      (T.Ublock 0 0 + ((-Real.sqrt x : ℝ) : ℂ) • T.Ublock 2 2) := by
    dsimp [B0]; simp only [Complex.ofReal_neg, neg_smul]; abel
  rw [hB0]
  have hsub := opNormLe_add (T.Ublock 0 0) (((-Real.sqrt x : ℝ) : ℂ) • T.Ublock 2 2) 1 (Real.sqrt x)
    (T.Ublock_opNormLe 0 0)
    (by simpa [abs_neg, abs_of_nonneg (Real.sqrt_nonneg x)] using
      opNormLe_smul (T.Ublock 2 2) (-Real.sqrt x) 1 (T.Ublock_opNormLe 2 2))
  have hsm := opNormLe_smul _ (1 / Real.sqrt (1 + x)) (1 + Real.sqrt x) hsub
  have hval : |1 / Real.sqrt (1 + x)| * (1 + Real.sqrt x) = (1 + Real.sqrt x) / Real.sqrt (1 + x) := by
    rw [abs_of_pos (div_pos one_pos (Real.sqrt_pos.mpr h1x)), one_div_mul_eq_div]
  rw [hval] at hsm; exact hsm

lemma Bminus_opNormLe : OpNormLe T.Bminus (Real.sqrt (1 + x)) := by
  have h1x : 0 < 1 + x := by linarith [T.hx_pos]
  have hadd := opNormLe_add (T.Ublock 0 1) (T.Ublock 1 2) 1 1 (T.Ublock_opNormLe 0 1) (T.Ublock_opNormLe 1 2)
  have hsm := opNormLe_smul _ (Real.sqrt (1 + x) / 2) (1 + 1) hadd
  have hval : |Real.sqrt (1 + x) / 2| * (1 + 1) = Real.sqrt (1 + x) := by
    rw [abs_of_nonneg (by positivity)]; ring
  simpa [Bminus, hval] using hsm

lemma Bminus_conjTranspose_opNormLe : OpNormLe T.Bminusᴴ (Real.sqrt (1 + x)) := by
  have h1x : 0 < 1 + x := by linarith [T.hx_pos]
  have hBm : T.Bminusᴴ = ((Real.sqrt (1 + x) / 2 : ℝ) : ℂ) • ((T.Ublock 0 1)ᴴ + (T.Ublock 1 2)ᴴ) := by
    dsimp [Bminus]; simp [Matrix.conjTranspose_smul, Matrix.conjTranspose_add]
  rw [hBm]
  have hadd := opNormLe_add (T.Ublock 0 1)ᴴ (T.Ublock 1 2)ᴴ 1 1
    (T.Ublock_conjTranspose_opNormLe 0 1) (T.Ublock_conjTranspose_opNormLe 1 2)
  have hsm := opNormLe_smul _ (Real.sqrt (1 + x) / 2) (1 + 1) hadd
  have hval : |Real.sqrt (1 + x) / 2| * (1 + 1) = Real.sqrt (1 + x) := by
    rw [abs_of_nonneg (by positivity)]; ring
  simpa [hval] using hsm

lemma R_opNormLe : OpNormLe T.R (1 + Real.sqrt x) := by
  have h1x : 0 < 1 + x := by linarith [T.hx_pos]
  have hm := opNormLe_mul T.B0ᴴ T.Bminus _ _ T.B0_conjTranspose_opNormLe T.Bminus_opNormLe
  have hval : (1 + Real.sqrt x) / Real.sqrt (1 + x) * Real.sqrt (1 + x) = 1 + Real.sqrt x :=
    div_mul_cancel₀ _ (ne_of_gt (Real.sqrt_pos.mpr h1x))
  simpa [R, hval] using hm

lemma R_conjTranspose_opNormLe : OpNormLe T.Rᴴ (1 + Real.sqrt x) := by
  have h1x : 0 < 1 + x := by linarith [T.hx_pos]
  have hRh : T.Rᴴ = T.Bminusᴴ * T.B0 := by dsimp [R]; simp [Matrix.conjTranspose_mul]
  rw [hRh]
  have hm := opNormLe_mul T.Bminusᴴ T.B0 _ _ T.Bminus_conjTranspose_opNormLe T.B0_opNormLe
  have hval : Real.sqrt (1 + x) * ((1 + Real.sqrt x) / Real.sqrt (1 + x)) = 1 + Real.sqrt x :=
    mul_div_cancel₀ _ (ne_of_gt (Real.sqrt_pos.mpr h1x))
  simpa [hval] using hm

/-- Shift laws for `B₀`, `B₋`, and `R = B₀ᴴ B₋`. -/
lemma B0_shift (p q : Fin s) (h : T.B0 p q ≠ 0) : T.γ p = T.γ q := by
  dsimp [B0, Ublock] at h
  by_cases h00 : T.U (0, p) (0, q) ≠ 0
  · simpa using T.hU_shift 0 0 p q h00
  · push Not at h00
    have h22 : T.U (2, p) (2, q) ≠ 0 := by
      intro h22; apply h; simp [h00, h22]
    simpa using T.hU_shift 2 2 p q h22

lemma Bminus_shift (p q : Fin s) (h : T.Bminus p q ≠ 0) : T.γ p = x * T.γ q := by
  dsimp [Bminus, Ublock] at h
  by_cases h01 : T.U (0, p) (1, q) ≠ 0
  · simpa using T.hU_shift 0 1 p q h01
  · push Not at h01
    have h12 : T.U (1, p) (2, q) ≠ 0 := by
      intro h12; apply h; simp [h01, h12]
    simpa using T.hU_shift 1 2 p q h12

lemma R_shift (p q : Fin s) (h : T.R p q ≠ 0) : T.γ p = x * T.γ q := by
  dsimp [R] at h
  rw [Matrix.mul_apply] at h
  have hex : ∃ r : Fin s, T.B0ᴴ p r * T.Bminus r q ≠ 0 := by
    by_contra hall; push Not at hall
    exact h (Finset.sum_eq_zero fun r _ => hall r)
  obtain ⟨r, hr⟩ := hex
  have h1 : T.B0 r p ≠ 0 := by
    intro h0; apply hr; simp [Matrix.conjTranspose_apply, h0]
  have h2 : T.Bminus r q ≠ 0 := right_ne_zero_of_mul hr
  rw [← T.B0_shift r p h1, T.Bminus_shift r q h2]

/-- Frobenius norms: `‖U Γ_B^{1/2}‖_F² = 3` and `‖V Γ_B^{1/2}‖_F² ≤ 3` (Paper III, Eq. F.17). -/
lemma frobSq_U_sqrtΓB : frobSq (T.U * T.sqrtΓB) = 3 := by
  have htr : ((frobSq (T.U * T.sqrtΓB) : ℝ) : ℂ) = Matrix.trace ((T.U * T.sqrtΓB)ᴴ * (T.U * T.sqrtΓB)) := by
    dsimp [frobSq]
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply, Complex.ofReal_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl; intro i _
    apply Finset.sum_congr rfl; intro j _
    rw [mul_comm]; exact (Complex.mul_conj _).symm
  have hcalc : Matrix.trace ((T.U * T.sqrtΓB)ᴴ * (T.U * T.sqrtΓB)) = 3 := by
    rw [Matrix.conjTranspose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc T.Uᴴ T.U,
        T.hU_unitary_left, Matrix.one_mul]
    have hΓh : T.sqrtΓBᴴ = T.sqrtΓB := by
      ext ⟨a, p⟩ ⟨b, q⟩
      simp only [sqrtΓB, Matrix.conjTranspose_apply, Matrix.diagonal_apply]
      split_ifs with h1 h2 h2
      · simp only [Prod.mk.injEq] at h1; rw [h1.2]; simp
      · exact absurd h1.symm h2
      · exact absurd h2.symm h1
      · simp
    rw [hΓh]
    simp only [Matrix.trace, Matrix.diag, sqrtΓB, Matrix.diagonal_mul_diagonal, Matrix.diagonal_apply_eq,
      Fintype.sum_prod_type]
    have hsq : ∀ p : Fin s, (Real.sqrt (T.γ p) : ℂ) * (Real.sqrt (T.γ p) : ℂ) = (T.γ p : ℂ) := fun p => by
      exact_mod_cast Real.mul_self_sqrt (le_of_lt (T.hγ_pos p))
    simp only [hsq, ← Complex.ofReal_sum, T.hγ_sum, Complex.ofReal_one, Fin.sum_univ_three]
    norm_num
  rw [hcalc] at htr
  exact_mod_cast htr

/-- Orthogonal projection Pythagorean identity: `‖V Γ_B^{1/2}‖_F² + ‖(U - V) Γ_B^{1/2}‖_F² = 3`. -/
lemma frobSq_V_le_three : frobSq (T.V * T.sqrtΓB) ≤ 3 := by
  have h1x : 0 < 1 + x := by linarith [T.hx_pos]
  have hs1x : Real.sqrt (1 + x) * Real.sqrt (1 + x) = 1 + x := Real.mul_self_sqrt (le_of_lt h1x)
  have hsx : Real.sqrt x * Real.sqrt x = x := Real.mul_self_sqrt (le_of_lt T.hx_pos)
  have hdiv : Real.sqrt (x / (1 + x)) * Real.sqrt ((1 + x) / x) = 1 := by
    rw [← Real.sqrt_mul (div_nonneg (le_of_lt T.hx_pos) (le_of_lt h1x))]
    have : x / (1 + x) * ((1 + x) / x) = 1 := by field_simp [ne_of_gt T.hx_pos, ne_of_gt h1x]
    rw [this, Real.sqrt_one]
  -- Directly verify V_{a,b} entries and sum |V_{ab} p q|² ≤ sum |U_{ab} p q|² for each (p, q):
  have hpt : ∀ p q : Fin s,
      ∑ a : Fin 3, ∑ b : Fin 3, Complex.normSq (T.V (a, p) (b, q)) ≤
      ∑ a : Fin 3, ∑ b : Fin 3, Complex.normSq (T.U (a, p) (b, q)) := by
    intro p q
    -- For each (p, q), V is the orthogonal projection of the 3×3 matrix U(·,p)(·,q) onto span{K₀, K₊, K₋}!
    have hV00 : T.V (0, p) (0, q) = ((1 / (1 + x) : ℝ) : ℂ) * (T.U (0, p) (0, q) - (Real.sqrt x : ℂ) * T.U (2, p) (2, q)) := by
      simp only [V, K_ls, B0, E3, Ublock, Matrix.of_apply, Matrix.smul_apply, Matrix.sub_apply,
        Matrix.add_apply, smul_eq_mul, Fin.isValue, Fin.reduceEq, and_self, and_false, false_and,
        ↓reduceIte, sub_zero, add_zero, mul_zero, zero_mul, mul_one]
      have hsq : ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) = ((1 / (1 + x) : ℝ) : ℂ) := by
        exact_mod_cast (by rw [one_div_mul_one_div, hs1x] : (1 / Real.sqrt (1 + x)) * (1 / Real.sqrt (1 + x)) = 1 / (1 + x))
      calc ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * (((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * (T.U (0, p) (0, q) - (Real.sqrt x : ℂ) * T.U (2, p) (2, q)))
          = (((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * ((1 / Real.sqrt (1 + x) : ℝ) : ℂ)) * (T.U (0, p) (0, q) - (Real.sqrt x : ℂ) * T.U (2, p) (2, q)) := by ring
        _ = _ := by rw [hsq]
    have hV22 : T.V (2, p) (2, q) = -((Real.sqrt x / (1 + x) : ℝ) : ℂ) * (T.U (0, p) (0, q) - (Real.sqrt x : ℂ) * T.U (2, p) (2, q)) := by
      simp only [V, K_ls, B0, E3, Ublock, Matrix.of_apply, Matrix.smul_apply, Matrix.sub_apply,
        Matrix.add_apply, smul_eq_mul, Fin.isValue, Fin.reduceEq, and_self, and_false, false_and,
        ↓reduceIte, zero_sub, add_zero, mul_zero, zero_mul]
      have hsq : ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * (Real.sqrt x : ℂ) * ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) =
          ((Real.sqrt x / (1 + x) : ℝ) : ℂ) := by
        have : (1 / Real.sqrt (1 + x)) * Real.sqrt x * (1 / Real.sqrt (1 + x)) = Real.sqrt x / (1 + x) := by
          field_simp [ne_of_gt (Real.sqrt_pos.mpr h1x)]; rw [sq, hs1x]
        exact_mod_cast this
      linear_combination (T.U (0, p) (0, q) - (Real.sqrt x : ℂ) * T.U (2, p) (2, q)) * (-hsq)
    have hV10 : T.V (1, p) (0, q) = ((1 / 2 : ℝ) : ℂ) * (T.U (1, p) (0, q) + T.U (2, p) (1, q)) := by
      simp only [V, K_ls, Bplus, E3, Ublock, Matrix.of_apply, Matrix.smul_apply, Matrix.sub_apply,
        Matrix.add_apply, smul_eq_mul, Fin.isValue, Fin.reduceEq, and_self, and_false, false_and,
        ↓reduceIte, sub_zero, add_zero, zero_add, mul_zero, zero_mul]
      have hsq : ((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) * ((Real.sqrt ((1 + x) / x) / 2 : ℝ) : ℂ) = ((1 / 2 : ℝ) : ℂ) := by
        have : Real.sqrt (x / (1 + x)) * (Real.sqrt ((1 + x) / x) / 2) = 1 / 2 := by
          rw [mul_div_assoc', hdiv]
        exact_mod_cast this
      linear_combination (T.U (1, p) (0, q) + T.U (2, p) (1, q)) * hsq
    have hV21 : T.V (2, p) (1, q) = ((1 / 2 : ℝ) : ℂ) * (T.U (1, p) (0, q) + T.U (2, p) (1, q)) := by
      simp only [V, K_ls, Bplus, E3, Ublock, Matrix.of_apply, Matrix.smul_apply, Matrix.sub_apply,
        Matrix.add_apply, smul_eq_mul, Fin.isValue, Fin.reduceEq, and_self, and_false, false_and,
        ↓reduceIte, sub_zero, add_zero, zero_add, mul_zero, zero_mul]
      have hsq : ((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) * ((Real.sqrt ((1 + x) / x) / 2 : ℝ) : ℂ) = ((1 / 2 : ℝ) : ℂ) := by
        have : Real.sqrt (x / (1 + x)) * (Real.sqrt ((1 + x) / x) / 2) = 1 / 2 := by
          rw [mul_div_assoc', hdiv]
        exact_mod_cast this
      linear_combination (T.U (1, p) (0, q) + T.U (2, p) (1, q)) * hsq
    have hV01 : T.V (0, p) (1, q) = ((1 / 2 : ℝ) : ℂ) * (T.U (0, p) (1, q) + T.U (1, p) (2, q)) := by
      simp only [V, K_ls, Bminus, E3, Ublock, Matrix.of_apply, Matrix.smul_apply, Matrix.sub_apply,
        Matrix.add_apply, smul_eq_mul, Fin.isValue, Fin.reduceEq, and_self, and_false, false_and,
        ↓reduceIte, sub_zero, add_zero, zero_add, mul_zero, zero_mul]
      have hsq : ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * ((Real.sqrt (1 + x) / 2 : ℝ) : ℂ) = ((1 / 2 : ℝ) : ℂ) := by
        have : (1 / Real.sqrt (1 + x)) * (Real.sqrt (1 + x) / 2) = 1 / 2 := by
          field_simp [ne_of_gt (Real.sqrt_pos.mpr h1x)]
        exact_mod_cast this
      linear_combination (T.U (0, p) (1, q) + T.U (1, p) (2, q)) * hsq
    have hV12 : T.V (1, p) (2, q) = ((1 / 2 : ℝ) : ℂ) * (T.U (0, p) (1, q) + T.U (1, p) (2, q)) := by
      simp only [V, K_ls, Bminus, E3, Ublock, Matrix.of_apply, Matrix.smul_apply, Matrix.sub_apply,
        Matrix.add_apply, smul_eq_mul, Fin.isValue, Fin.reduceEq, and_self, and_false, false_and,
        ↓reduceIte, sub_zero, add_zero, zero_add, mul_zero, zero_mul]
      have hsq : ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * ((Real.sqrt (1 + x) / 2 : ℝ) : ℂ) = ((1 / 2 : ℝ) : ℂ) := by
        have : (1 / Real.sqrt (1 + x)) * (Real.sqrt (1 + x) / 2) = 1 / 2 := by
          field_simp [ne_of_gt (Real.sqrt_pos.mpr h1x)]
        exact_mod_cast this
      linear_combination (T.U (0, p) (1, q) + T.U (1, p) (2, q)) * hsq
    have hV02 : T.V (0, p) (2, q) = 0 := by simp [V, K_ls, E3]
    have hV11 : T.V (1, p) (1, q) = 0 := by simp [V, K_ls, E3]
    have hV20 : T.V (2, p) (0, q) = 0 := by simp [V, K_ls, E3]
    simp only [Fin.sum_univ_three, hV00, hV22, hV10, hV21, hV01, hV12, hV02, hV11, hV20, map_zero]
    -- Now each of the 3 orthogonal subspaces obeys the elementary 2-variable contraction inequality!
    have hpair : ∀ u w : ℂ, Complex.normSq (((1 / 2 : ℝ) : ℂ) * (u + w)) + Complex.normSq (((1 / 2 : ℝ) : ℂ) * (u + w)) ≤
        Complex.normSq u + Complex.normSq w := by
      intro u w
      simp only [map_mul, Complex.normSq_ofReal]
      have hnn : 0 ≤ Complex.normSq (u - w) := Complex.normSq_nonneg _
      have hpar : Complex.normSq (u + w) + Complex.normSq (u - w) = 2 * (Complex.normSq u + Complex.normSq w) := by
        simp [Complex.normSq_apply]; ring
      nlinarith
    have hdiag : Complex.normSq (((1 / (1 + x) : ℝ) : ℂ) * (T.U (0, p) (0, q) - (Real.sqrt x : ℂ) * T.U (2, p) (2, q))) +
        Complex.normSq (-((Real.sqrt x / (1 + x) : ℝ) : ℂ) * (T.U (0, p) (0, q) - (Real.sqrt x : ℂ) * T.U (2, p) (2, q))) ≤
        Complex.normSq (T.U (0, p) (0, q)) + Complex.normSq (T.U (2, p) (2, q)) := by
      set u := T.U (0, p) (0, q)
      set w := T.U (2, p) (2, q)
      simp only [map_mul, Complex.normSq_neg, Complex.normSq_ofReal]
      have hnn : 0 ≤ Complex.normSq ((Real.sqrt x : ℂ) * u + w) := Complex.normSq_nonneg _
      have hid : Complex.normSq (u - (Real.sqrt x : ℂ) * w) + Complex.normSq ((Real.sqrt x : ℂ) * u + w) =
          (1 + x) * (Complex.normSq u + Complex.normSq w) := by
        simp only [Complex.normSq_apply, Complex.sub_re, Complex.sub_im, Complex.add_re, Complex.add_im,
          Complex.mul_re, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero, add_zero]
        linear_combination (u.re ^ 2 + u.im ^ 2 + w.re ^ 2 + w.im ^ 2) * hsx
      have hcoeff : (1 / (1 + x)) * (1 / (1 + x)) + (Real.sqrt x / (1 + x)) * (Real.sqrt x / (1 + x)) = 1 / (1 + x) := by
        field_simp [ne_of_gt h1x]; linarith [hsx]
      have h1 : ((1 / (1 + x)) * (1 / (1 + x)) + (Real.sqrt x / (1 + x)) * (Real.sqrt x / (1 + x))) *
          Complex.normSq (u - (Real.sqrt x : ℂ) * w) ≤ Complex.normSq u + Complex.normSq w := by
        rw [hcoeff, one_div_mul_eq_div, div_le_iff₀ h1x]; linarith
      linarith
    linarith [hpair (T.U (1, p) (0, q)) (T.U (2, p) (1, q)),
              hpair (T.U (0, p) (1, q)) (T.U (1, p) (2, q)),
              Complex.normSq_nonneg (T.U (0, p) (2, q)),
              Complex.normSq_nonneg (T.U (1, p) (1, q)),
              Complex.normSq_nonneg (T.U (2, p) (0, q))]
  -- Multiply hpt by γ q and sum over p, q:
  have hle : frobSq (T.V * T.sqrtΓB) ≤ frobSq (T.U * T.sqrtΓB) := by
    have hmul_diag : ∀ M : Matrix (Fin 3 × Fin s) (Fin 3 × Fin s) ℂ,
        frobSq (M * T.sqrtΓB) = ∑ p : Fin s, ∑ q : Fin s, T.γ q * ∑ a : Fin 3, ∑ b : Fin 3, Complex.normSq (M (a, p) (b, q)) := by
      intro M
      dsimp [frobSq]
      simp only [Fintype.sum_prod_type]
      have hentry : ∀ a p b q, Complex.normSq ((M * T.sqrtΓB) (a, p) (b, q)) = T.γ q * Complex.normSq (M (a, p) (b, q)) := by
        intro a p b q
        dsimp [sqrtΓB]
        rw [Matrix.mul_diagonal]
        simp only [map_mul, Complex.normSq_ofReal]
        rw [Real.mul_self_sqrt (le_of_lt (T.hγ_pos q)), mul_comm]
      simp only [hentry]
      trans (∑ p : Fin s, ∑ q : Fin s, ∑ a : Fin 3, ∑ b : Fin 3, T.γ q * Complex.normSq (M (a, p) (b, q)))
      · rw [Finset.sum_comm]
        apply Finset.sum_congr rfl; intro p _
        calc ∑ a : Fin 3, ∑ b : Fin 3, ∑ q : Fin s, T.γ q * Complex.normSq (M (a, p) (b, q))
            = ∑ a : Fin 3, ∑ q : Fin s, ∑ b : Fin 3, T.γ q * Complex.normSq (M (a, p) (b, q)) := by
                apply Finset.sum_congr rfl; intro a _; exact Finset.sum_comm
          _ = ∑ q : Fin s, ∑ a : Fin 3, ∑ b : Fin 3, T.γ q * Complex.normSq (M (a, p) (b, q)) := Finset.sum_comm
      · apply Finset.sum_congr rfl; intro p _
        apply Finset.sum_congr rfl; intro q _
        simp only [← Finset.mul_sum]
    rw [hmul_diag T.V, hmul_diag T.U]
    exact Finset.sum_le_sum fun p _ => Finset.sum_le_sum fun q _ =>
      mul_le_mul_of_nonneg_left (hpt p q) (le_of_lt (T.hγ_pos q))
  linarith [T.frobSq_U_sqrtΓB]

/-- Variational bound specialized to `T`: for every contraction `W` (`OpNormLe W 1`, `OpNormLe Wᴴ 1`),
    `‖Tr(W * (Γ_B^{1/2} (Vᴴ V - I) Γ_B^{1/2}))‖ ≤ 6 √ℓ_Choi` (Paper III, Eq. F.18). -/
lemma trace_defect_le (W : Matrix (Fin 3 × Fin s) (Fin 3 × Fin s) ℂ)
    (hW : OpNormLe W 1) (hWh : OpNormLe Wᴴ 1) :
    ‖Matrix.trace (W * (T.sqrtΓB * (T.Vᴴ * T.V - 1) * T.sqrtΓB))‖ ≤ 6 * Real.sqrt T.leakage := by
  have heq : T.sqrtΓB * (T.Vᴴ * T.V - 1) * T.sqrtΓB =
      (T.V * T.sqrtΓB)ᴴ * (T.V * T.sqrtΓB) - (T.U * T.sqrtΓB)ᴴ * (T.U * T.sqrtΓB) := by
    have hΓh : T.sqrtΓBᴴ = T.sqrtΓB := by
      ext ⟨a, p⟩ ⟨b, q⟩
      simp only [sqrtΓB, Matrix.conjTranspose_apply, Matrix.diagonal_apply]
      split_ifs with h1 h2 h2
      · simp only [Prod.mk.injEq] at h1; rw [h1.2]; simp
      · exact absurd h1.symm h2
      · exact absurd h2.symm h1
      · simp
    simp only [Matrix.conjTranspose_mul, hΓh, Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_assoc]
    rw [← Matrix.mul_assoc T.Uᴴ T.U, T.hU_unitary_left, Matrix.one_mul]
  rw [heq]
  have hb := variational_schatten1_bridge (T.V * T.sqrtΓB) (T.U * T.sqrtΓB) W hW hWh
  have hdiff : frobSq (T.V * T.sqrtΓB - T.U * T.sqrtΓB) = 3 * T.leakage := by
    have h1 : T.V * T.sqrtΓB - T.U * T.sqrtΓB = -((T.U - T.V) * T.sqrtΓB) := by
      rw [Matrix.sub_mul]; abel
    rw [h1]
    have hneg : frobSq (-((T.U - T.V) * T.sqrtΓB)) = frobSq ((T.U - T.V) * T.sqrtΓB) := by
      dsimp [frobSq]; simp
    rw [hneg]; dsimp [leakage]; ring
  rw [hdiff, T.frobSq_U_sqrtΓB] at hb
  have hVle : Real.sqrt (frobSq (T.V * T.sqrtΓB)) ≤ Real.sqrt 3 := Real.sqrt_le_sqrt T.frobSq_V_le_three
  have hsq3 : Real.sqrt 3 * Real.sqrt 3 = 3 := Real.mul_self_sqrt (by norm_num)
  have h6 : (Real.sqrt 3 + Real.sqrt 3) * Real.sqrt (3 * T.leakage) = 6 * Real.sqrt T.leakage := by
    rw [Real.sqrt_mul (by norm_num)]
    linear_combination (2 * Real.sqrt T.leakage) * hsq3
  have hnn : 0 ≤ Real.sqrt (3 * T.leakage) := Real.sqrt_nonneg _
  nlinarith

/-- Helper: system-block multiplication of `Vᴴ * V - 1` (Paper III, Lemma F.7). -/
lemma VhV_sub_one_blocks :
    let D := T.Vᴴ * T.V - 1
    let Dblock : Fin 3 → Fin 3 → Matrix (Fin s) (Fin s) ℂ := fun a b => Matrix.of fun p q => D (a, p) (b, q)
    (Dblock 0 0 - Dblock 1 1 + Dblock 2 2 = T.B0ᴴ * T.B0 - 1) ∧
    (((-x : ℝ) : ℂ) • Dblock 0 0 + (x : ℂ) • Dblock 1 1 + Dblock 2 2 = T.Bminusᴴ * T.Bminus - 1) ∧
    (((1 + x : ℝ) : ℂ) • Dblock 0 1 = T.R) := by
  intro D Dblock
  have h1x : 0 < 1 + x := by linarith [T.hx_pos]
  have hs1x : Real.sqrt (1 + x) ^ 2 = 1 + x := Real.sq_sqrt (le_of_lt h1x)
  have hsx : Real.sqrt x ^ 2 = x := Real.sq_sqrt (le_of_lt T.hx_pos)
  have hdiv : Real.sqrt (x / (1 + x)) ^ 2 = x / (1 + x) := Real.sq_sqrt (div_nonneg (le_of_lt T.hx_pos) (le_of_lt h1x))
  have hc1 : ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) = ((1 / (1 + x) : ℝ) : ℂ) := by
    exact_mod_cast (by rw [← sq, div_pow, one_pow, hs1x] : (1 / Real.sqrt (1 + x)) * (1 / Real.sqrt (1 + x)) = 1 / (1 + x))
  have hc2 : ((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) * ((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) = ((x / (1 + x) : ℝ) : ℂ) := by
    exact_mod_cast (by rw [← sq, hdiv] : Real.sqrt (x / (1 + x)) * Real.sqrt (x / (1 + x)) = x / (1 + x))
  have hc3 : ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * ((Real.sqrt x : ℝ) : ℂ) *
      (((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * ((Real.sqrt x : ℝ) : ℂ)) = ((x / (1 + x) : ℝ) : ℂ) := by
    have : (1 / Real.sqrt (1 + x)) * Real.sqrt x * ((1 / Real.sqrt (1 + x)) * Real.sqrt x) = x / (1 + x) := by
      field_simp [ne_of_gt (Real.sqrt_pos.mpr h1x)]; rw [hsx, hs1x]; ring
    exact_mod_cast this
  -- Compute Dblock 0 0, Dblock 1 1, Dblock 2 2, Dblock 0 1 directly:
  have hD00 : Dblock 0 0 = ((1 / (1 + x) : ℝ) : ℂ) • (T.B0ᴴ * T.B0) + ((x / (1 + x) : ℝ) : ℂ) • (T.Bplusᴴ * T.Bplus) - 1 := by
    ext p q
    simp only [Dblock, D, Matrix.of_apply, Matrix.sub_apply, Matrix.mul_apply, Matrix.conjTranspose_apply,
      Matrix.one_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
      Fintype.sum_prod_type, Fin.sum_univ_three, V, K_ls, E3]
    simp only [Fin.isValue, Fin.reduceEq, and_self, and_false, false_and, ↓reduceIte,
      sub_zero, add_zero, zero_add, mul_zero, zero_mul, star_zero, star_mul,
      Complex.star_def, Complex.conj_ofReal, Prod.mk.injEq, true_and, mul_one]
    have hmul1 : ∀ r : Fin s,
        (starRingEnd ℂ) (T.B0 r p) * ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * (((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * T.B0 r q) =
        ((1 / (1 + x) : ℝ) : ℂ) * ((starRingEnd ℂ) (T.B0 r p) * T.B0 r q) := by
      intro r; linear_combination ((starRingEnd ℂ) (T.B0 r p) * T.B0 r q) * hc1
    have hmul2 : ∀ r : Fin s,
        (starRingEnd ℂ) (T.Bplus r p) * ((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) * (((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) * T.Bplus r q) =
        ((x / (1 + x) : ℝ) : ℂ) * ((starRingEnd ℂ) (T.Bplus r p) * T.Bplus r q) := by
      intro r; linear_combination ((starRingEnd ℂ) (T.Bplus r p) * T.Bplus r q) * hc2
    simp only [hmul1, hmul2, ← Finset.mul_sum, Finset.sum_const_zero]; ring
  have hD11 : Dblock 1 1 = ((1 / (1 + x) : ℝ) : ℂ) • (T.Bminusᴴ * T.Bminus) + ((x / (1 + x) : ℝ) : ℂ) • (T.Bplusᴴ * T.Bplus) - 1 := by
    ext p q
    simp only [Dblock, D, Matrix.of_apply, Matrix.sub_apply, Matrix.mul_apply, Matrix.conjTranspose_apply,
      Matrix.one_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
      Fintype.sum_prod_type, Fin.sum_univ_three, V, K_ls, E3]
    simp only [Fin.isValue, Fin.reduceEq, and_self, and_false, false_and, ↓reduceIte,
      sub_zero, add_zero, zero_add, mul_zero, zero_mul, star_zero, star_mul,
      Complex.star_def, Complex.conj_ofReal, Prod.mk.injEq, true_and, mul_one]
    have hmul1 : ∀ r : Fin s,
        (starRingEnd ℂ) (T.Bminus r p) * ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * (((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * T.Bminus r q) =
        ((1 / (1 + x) : ℝ) : ℂ) * ((starRingEnd ℂ) (T.Bminus r p) * T.Bminus r q) := by
      intro r; linear_combination ((starRingEnd ℂ) (T.Bminus r p) * T.Bminus r q) * hc1
    have hmul2 : ∀ r : Fin s,
        (starRingEnd ℂ) (T.Bplus r p) * ((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) * (((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) * T.Bplus r q) =
        ((x / (1 + x) : ℝ) : ℂ) * ((starRingEnd ℂ) (T.Bplus r p) * T.Bplus r q) := by
      intro r; linear_combination ((starRingEnd ℂ) (T.Bplus r p) * T.Bplus r q) * hc2
    simp only [hmul1, hmul2, ← Finset.mul_sum, Finset.sum_const_zero]; ring
  have hD22 : Dblock 2 2 = ((1 / (1 + x) : ℝ) : ℂ) • (T.Bminusᴴ * T.Bminus) + ((x / (1 + x) : ℝ) : ℂ) • (T.B0ᴴ * T.B0) - 1 := by
    ext p q
    simp only [Dblock, D, Matrix.of_apply, Matrix.sub_apply, Matrix.mul_apply, Matrix.conjTranspose_apply,
      Matrix.one_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
      Fintype.sum_prod_type, Fin.sum_univ_three, V, K_ls, E3]
    simp only [Fin.isValue, Fin.reduceEq, and_self, and_false, false_and, ↓reduceIte,
      sub_zero, zero_sub, add_zero, zero_add, mul_zero, zero_mul, star_zero, star_mul, star_neg,
      Complex.star_def, Complex.conj_ofReal, Prod.mk.injEq, true_and, mul_one]
    have hmul1 : ∀ r : Fin s,
        (starRingEnd ℂ) (T.Bminus r p) * ((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * (((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * T.Bminus r q) =
        ((1 / (1 + x) : ℝ) : ℂ) * ((starRingEnd ℂ) (T.Bminus r p) * T.Bminus r q) := by
      intro r; linear_combination ((starRingEnd ℂ) (T.Bminus r p) * T.Bminus r q) * hc1
    have hmul2 : ∀ r : Fin s,
        (starRingEnd ℂ) (T.B0 r p) * -((Real.sqrt x : ℂ) * ((1 / Real.sqrt (1 + x) : ℝ) : ℂ)) *
        (-(((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * (Real.sqrt x : ℂ)) * T.B0 r q) =
        ((x / (1 + x) : ℝ) : ℂ) * ((starRingEnd ℂ) (T.B0 r p) * T.B0 r q) := by
      intro r; linear_combination ((starRingEnd ℂ) (T.B0 r p) * T.B0 r q) * hc3
    have hmul2' : ∀ r : Fin s,
        (starRingEnd ℂ) (T.B0 r p) * (Real.sqrt x : ℂ) ^ 2 * ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ ^ 2 * T.B0 r q =
        ((x / (1 + x) : ℝ) : ℂ) * ((starRingEnd ℂ) (T.B0 r p) * T.B0 r q) := by
      intro r
      have h3 : (Real.sqrt x : ℂ) ^ 2 * ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ ^ 2 = ((x / (1 + x) : ℝ) : ℂ) := by
        simp only [one_div, Complex.ofReal_inv] at hc3
        linear_combination hc3
      linear_combination ((starRingEnd ℂ) (T.B0 r p) * T.B0 r q) * h3
    simp only [hmul1, ← Finset.mul_sum, Finset.sum_const_zero, neg_mul, mul_neg, neg_neg, mul_assoc]
    have hmul2_pos : ∀ r : Fin s,
        (starRingEnd ℂ) (T.B0 r p) * ((Real.sqrt x : ℂ) * (((1 / Real.sqrt (1 + x) : ℝ) : ℂ) *
          (((1 / Real.sqrt (1 + x) : ℝ) : ℂ) * ((Real.sqrt x : ℂ) * T.B0 r q)))) =
        ((x / (1 + x) : ℝ) : ℂ) * ((starRingEnd ℂ) (T.B0 r p) * T.B0 r q) := by
      intro r; linear_combination ((starRingEnd ℂ) (T.B0 r p) * T.B0 r q) * hc3
    simp only [hmul2_pos, ← Finset.mul_sum]; ring
  have hD01 : Dblock 0 1 = ((1 / (1 + x) : ℝ) : ℂ) • T.R := by
    ext p q
    simp only [Dblock, D, R, Matrix.of_apply, Matrix.sub_apply, Matrix.mul_apply, Matrix.conjTranspose_apply,
      Matrix.one_apply, Matrix.smul_apply, smul_eq_mul,
      Fintype.sum_prod_type, Fin.sum_univ_three, V, K_ls, E3]
    simp only [Fin.isValue, Fin.reduceEq, and_self, and_false, false_and, ↓reduceIte,
      sub_zero, zero_add, mul_zero, zero_mul,
      Complex.star_def, Prod.mk.injEq, mul_one]
    have hmul1 : ∀ r : Fin s,
        ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ * (starRingEnd ℂ) (T.B0 r p) * (((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ * T.Bminus r q) =
        ((1 + x : ℝ) : ℂ)⁻¹ * ((starRingEnd ℂ) (T.B0 r p) * T.Bminus r q) := by
      intro r
      have hc1' : ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ * ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ = ((1 + x : ℝ) : ℂ)⁻¹ := by
        simpa [one_div] using hc1
      linear_combination ((starRingEnd ℂ) (T.B0 r p) * T.Bminus r q) * hc1'
    have hsum1 : ∑ r : Fin s, ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ * (starRingEnd ℂ) (T.B0 r p) * (((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ * T.Bminus r q) =
        ((1 + x : ℝ) : ℂ)⁻¹ * ∑ r : Fin s, (starRingEnd ℂ) (T.B0 r p) * T.Bminus r q := by
      simp only [hmul1, ← Finset.mul_sum]
    simpa [one_div] using hsum1
  have h1x_ne : (1 : ℂ) + (x : ℂ) ≠ 0 := by exact_mod_cast ne_of_gt h1x
  refine ⟨?_, ?_, ?_⟩
  · rw [hD00, hD11, hD22]
    ext p q; simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
    push_cast; field_simp [h1x_ne]; ring
  · rw [hD00, hD11, hD22]
    ext p q; simp only [Matrix.add_apply, Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
    push_cast; field_simp [h1x_ne]; ring
  · rw [hD01, smul_smul]
    have : ((1 + x : ℝ) : ℂ) * ((1 / (1 + x) : ℝ) : ℂ) = 1 := by
      exact_mod_cast mul_one_div_cancel (ne_of_gt h1x)
    rw [this, one_smul]

/-- Every square complex matrix `X : Matrix n n ℂ` satisfies unitary equivalence `X Xᴴ = W (Xᴴ X) Wᴴ`. -/
lemma exists_unitary_mul_conjTranspose_eq {n : Type*} [Fintype n] [DecidableEq n]
    (X : Matrix n n ℂ) :
    ∃ W : Matrix n n ℂ, Wᴴ * W = 1 ∧ W * Wᴴ = 1 ∧ X * Xᴴ = W * (Xᴴ * X) * Wᴴ := by
  classical
  have hH : (Xᴴ * X).IsHermitian := Matrix.isHermitian_conjTranspose_mul_self X
  let ev : n → ℝ := hH.eigenvalues
  let U : Matrix n n ℂ := (hH.eigenvectorUnitary : Matrix n n ℂ)
  have hU_left : Uᴴ * U = 1 := Matrix.mem_unitaryGroup_iff'.mp hH.eigenvectorUnitary.2
  have hU_right : U * Uᴴ = 1 := Matrix.mem_unitaryGroup_iff.mp hH.eigenvectorUnitary.2
  -- Columns of U are orthonormal eigenvectors u_i of Xᴴ X with eigenvalues ev i ≥ 0:
  have hev_nn : ∀ i : n, 0 ≤ ev i := by
    intro i
    let u : n → ℂ := fun k => U k i
    have hu_norm : dotProduct (star u) u = 1 := by
      have h := congr_fun (congr_fun hU_left i) i
      simpa [u, Matrix.mul_apply, Matrix.conjTranspose_apply, dotProduct, Matrix.one_apply] using h
    have heig : (Xᴴ * X) *ᵥ u = (ev i : ℂ) • u := by
      have h := hH.mulVec_eigenvectorBasis i
      simpa [ev, U, u] using h
    have h1 : dotProduct (star u) ((Xᴴ * X) *ᵥ u) = (ev i : ℂ) := by
      rw [heig, dotProduct_smul, smul_eq_mul, hu_norm, mul_one]
    have h2 : dotProduct (star u) ((Xᴴ * X) *ᵥ u) = ((∑ k, Complex.normSq ((X *ᵥ u) k) : ℝ) : ℂ) := by
      have hstar : star (X *ᵥ u) = star u ᵥ* Xᴴ := by
        ext k; simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, map_sum, mul_comm]
      rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, ← hstar]
      simp only [dotProduct, Pi.star_apply, Complex.ofReal_sum]
      apply Finset.sum_congr rfl; intro k _; rw [mul_comm]; exact Complex.mul_conj _
    rw [h2] at h1
    have h3 : ∑ k, Complex.normSq ((X *ᵥ u) k) = ev i := by exact_mod_cast h1
    rw [← h3]
    exact Finset.sum_nonneg fun k _ => Complex.normSq_nonneg _
  -- Build an orthonormal basis {v_i} where for ev i > 0, v_i = (1 / √(ev i)) • (X *ᵥ u_i)!
  -- First show the vectors y_i = (1 / √(ev i)) • (X *ᵥ u_i) for i ∈ S_pos = {i | 0 < ev i} are orthonormal in EuclideanSpace ℂ n!
  let S_pos : Finset n := Finset.univ.filter (fun i => 0 < ev i)
  let S_zero : Finset n := Finset.univ.filter (fun i => ¬(0 < ev i))
  let y : {i : n // i ∈ S_pos} → EuclideanSpace ℂ n := fun ⟨i, _⟩ =>
    WithLp.equiv 2 (n → ℂ) |>.symm (((1 / Real.sqrt (ev i) : ℝ) : ℂ) • (X *ᵥ fun k => U k i))
  have hy_ortho : Orthonormal ℂ y := by
    rw [orthonormal_iff_ite]
    intro ⟨i, hi⟩ ⟨j, hj⟩
    have hi_pos : 0 < ev i := (Finset.mem_filter.mp hi).2
    have hj_pos : 0 < ev j := (Finset.mem_filter.mp hj).2
    rw [EuclideanSpace.inner_eq_star_dotProduct, dotProduct_comm]
    change dotProduct (star (((1 / Real.sqrt (ev i) : ℝ) : ℂ) • (X *ᵥ fun k => U k i)))
      (((1 / Real.sqrt (ev j) : ℝ) : ℂ) • (X *ᵥ fun k => U k j)) = if (⟨i, hi⟩ : {x // x ∈ S_pos}) = ⟨j, hj⟩ then 1 else 0
    have hstar : star (X *ᵥ fun k => U k i) = star (fun k => U k i) ᵥ* Xᴴ := by
      ext k; simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
    have heig : (Xᴴ * X) *ᵥ (fun k => U k j) = (ev j : ℂ) • (fun k => U k j) := by
      simpa [ev, U] using hH.mulVec_eigenvectorBasis j
    have hUij : dotProduct (star (fun k => U k i)) (fun k => U k j) = if i = j then 1 else 0 := by
      have h := congr_fun (congr_fun hU_left i) j
      simpa [Matrix.mul_apply, Matrix.conjTranspose_apply, dotProduct, Matrix.one_apply] using h
    simp only [Pi.star_apply, star_smul, smul_dotProduct, dotProduct_smul, smul_eq_mul,
      Complex.star_def, Complex.conj_ofReal]
    have hdot : dotProduct (star (X *ᵥ fun k => U k i)) (X *ᵥ fun k => U k j) =
        (ev j : ℂ) * (if i = j then 1 else 0) := by
      rw [hstar, Matrix.dotProduct_mulVec, Matrix.vecMul_vecMul, ← Matrix.dotProduct_mulVec, heig, dotProduct_smul, smul_eq_mul, hUij]
    rw [hdot]
    by_cases hij : i = j
    · subst hij
      simp only [↓reduceIte, mul_one]
      have : (1 / Real.sqrt (ev i)) * ((1 / Real.sqrt (ev i)) * ev i) = 1 := by
        rw [← mul_assoc, one_div_mul_one_div, Real.mul_self_sqrt (le_of_lt hi_pos), one_div_mul_cancel (ne_of_gt hi_pos)]
      exact_mod_cast this
    · have hne : (⟨i, hi⟩ : {x // x ∈ S_pos}) ≠ ⟨j, hj⟩ := fun h => hij (congr_arg Subtype.val h)
      simp [hne, hij]
  -- Extend y to a full orthonormal basis of EuclideanSpace ℂ n!
  let sub : Submodule ℂ (EuclideanSpace ℂ n) := Submodule.span ℂ (Set.range y)
  have hfin_sub : Module.finrank ℂ sub = S_pos.card := by
    have hli : LinearIndependent ℂ y := hy_ortho.linearIndependent
    rw [finrank_span_eq_card hli, Fintype.card_coe]
  have hfin_orth : Module.finrank ℂ subᗮ = S_zero.card := by
    have h1 := Submodule.finrank_add_finrank_orthogonal sub
    have h2 : Module.finrank ℂ (EuclideanSpace ℂ n) = Fintype.card n := finrank_euclideanSpace
    have h3 : S_pos.card + S_zero.card = Fintype.card n := by
      simpa [S_pos, S_zero] using Finset.card_filter_add_card_filter_not (s := Finset.univ) (p := fun i => 0 < ev i)
    omega
  let b_orth : OrthonormalBasis (Fin (Module.finrank ℂ subᗮ)) ℂ subᗮ := stdOrthonormalBasis ℂ subᗮ
  let e_zero : {i : n // i ∈ S_zero} ≃ Fin (Module.finrank ℂ subᗮ) :=
    (Fintype.equivFinOfCardEq (by rw [Fintype.card_coe, hfin_orth]))
  -- Define full orthonormal matrix Vmat with columns y_i (for i ∈ S_pos) and b_orth (e_zero i) (for i ∈ S_zero)!
  let vcol : n → EuclideanSpace ℂ n := fun i =>
    if hi : i ∈ S_pos then y ⟨i, hi⟩
    else (b_orth (e_zero ⟨i, by
      rw [Finset.mem_filter] at hi ⊢; exact ⟨Finset.mem_univ i, fun h => hi ⟨Finset.mem_univ i, h⟩⟩⟩) : EuclideanSpace ℂ n)
  let Vmat : Matrix n n ℂ := Matrix.of fun k i => (vcol i).ofLp k
  have hV_left : Vmatᴴ * Vmat = 1 := by
    ext i j
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Vmat, Matrix.of_apply, Matrix.one_apply]
    have hinner : ∑ k : n, star ((vcol i).ofLp k) * (vcol j).ofLp k = inner ℂ (vcol i) (vcol j) := by
      rw [EuclideanSpace.inner_eq_star_dotProduct]
      simp [dotProduct, mul_comm]
    rw [hinner]
    dsimp [vcol]
    by_cases hi : i ∈ S_pos <;> by_cases hj : j ∈ S_pos
    · rw [dif_pos hi, dif_pos hj]
      have := orthonormal_iff_ite.mp hy_ortho ⟨i, hi⟩ ⟨j, hj⟩
      simpa [Subtype.mk.injEq] using this
    · rw [dif_pos hi, dif_neg hj]
      have h1 : y ⟨i, hi⟩ ∈ sub := Submodule.subset_span ⟨⟨i, hi⟩, rfl⟩
      have hj0 : j ∈ S_zero := Finset.mem_filter.mpr ⟨Finset.mem_univ j, fun h => hj (Finset.mem_filter.mpr ⟨Finset.mem_univ j, h⟩)⟩
      have h2 := (b_orth (e_zero ⟨j, hj0⟩)).2 (y ⟨i, hi⟩) h1
      have hij : i ≠ j := fun h => hj (h ▸ hi)
      rw [if_neg hij, h2]
    · rw [dif_neg hi, dif_pos hj]
      have h1 : y ⟨j, hj⟩ ∈ sub := Submodule.subset_span ⟨⟨j, hj⟩, rfl⟩
      have hi0 : i ∈ S_zero := Finset.mem_filter.mpr ⟨Finset.mem_univ i, fun h => hi (Finset.mem_filter.mpr ⟨Finset.mem_univ i, h⟩)⟩
      have h2 := (b_orth (e_zero ⟨i, hi0⟩)).2 (y ⟨j, hj⟩) h1
      have hij : i ≠ j := fun h => hi (h ▸ hj)
      rw [if_neg hij, ← inner_conj_symm, h2, map_zero]
    · rw [dif_neg hi, dif_neg hj]
      have hi0 : i ∈ S_zero := Finset.mem_filter.mpr ⟨Finset.mem_univ i, fun h => hi (Finset.mem_filter.mpr ⟨Finset.mem_univ i, h⟩)⟩
      have hj0 : j ∈ S_zero := Finset.mem_filter.mpr ⟨Finset.mem_univ j, fun h => hj (Finset.mem_filter.mpr ⟨Finset.mem_univ j, h⟩)⟩
      have hsub_in : inner ℂ (b_orth (e_zero ⟨i, hi0⟩) : EuclideanSpace ℂ n)
          (b_orth (e_zero ⟨j, hj0⟩) : EuclideanSpace ℂ n) =
          inner ℂ (b_orth (e_zero ⟨i, hi0⟩)) (b_orth (e_zero ⟨j, hj0⟩)) := rfl
      rw [hsub_in, orthonormal_iff_ite.mp b_orth.orthonormal]
      by_cases hij : i = j
      · subst hij; simp
      · have hne : e_zero ⟨i, hi0⟩ ≠ e_zero ⟨j, hj0⟩ := fun h => hij (congr_arg Subtype.val (e_zero.injective h))
        simp [hij, hne]
  have hV_right : Vmat * Vmatᴴ = 1 := mul_eq_one_comm.mp hV_left
  -- Set W = Vmat * Uᴴ! Then W is unitary and W * (Xᴴ * X) * Wᴴ = Vmat * diag(ev) * Vmatᴴ = X * Xᴴ!
  refine ⟨Vmat * Uᴴ, ?_, ?_, ?_⟩
  · rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
        ← Matrix.mul_assoc Vmatᴴ Vmat, hV_left, Matrix.one_mul, hU_right]
  · rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose, Matrix.mul_assoc,
        ← Matrix.mul_assoc Uᴴ U, hU_left, Matrix.one_mul, hV_right]
  · -- Check (X * U) = Vmat * diag(√(ev i))!
    let Dsqrt : Matrix n n ℂ := Matrix.diagonal fun i => (Real.sqrt (ev i) : ℂ)
    have hXU : X * U = Vmat * Dsqrt := by
      ext k i
      rw [Matrix.mul_diagonal]
      dsimp [Vmat, Dsqrt, vcol]
      by_cases hi : i ∈ S_pos
      · rw [dif_pos hi]
        have hi_pos : 0 < ev i := (Finset.mem_filter.mp hi).2
        change (X * U) k i = (((1 / Real.sqrt (ev i) : ℝ) : ℂ) * (X *ᵥ fun j => U j i) k) * (Real.sqrt (ev i) : ℂ)
        simp only [Matrix.mulVec, dotProduct, Matrix.mul_apply]
        have hmul : (1 / Real.sqrt (ev i)) * Real.sqrt (ev i) = 1 := one_div_mul_cancel (ne_of_gt (Real.sqrt_pos.mpr hi_pos))
        have hmulc : ((1 / Real.sqrt (ev i) : ℝ) : ℂ) * (Real.sqrt (ev i) : ℂ) = 1 := by exact_mod_cast hmul
        calc ∑ j, X k j * U j i = 1 * ∑ j, X k j * U j i := (one_mul _).symm
          _ = (((1 / Real.sqrt (ev i) : ℝ) : ℂ) * (Real.sqrt (ev i) : ℂ)) * ∑ j, X k j * U j i := by rw [hmulc]
          _ = ((1 / Real.sqrt (ev i) : ℝ) : ℂ) * (∑ j, X k j * U j i) * (Real.sqrt (ev i) : ℂ) := by ring
      · rw [dif_neg hi]
        have hev0 : ev i = 0 := by
          have hle : ev i ≤ 0 := by
            by_contra hgt; push Not at hgt; exact hi (Finset.mem_filter.mpr ⟨Finset.mem_univ i, hgt⟩)
          exact le_antisymm hle (hev_nn i)
        have hsqrt0 : (Real.sqrt (ev i) : ℂ) = 0 := by rw [hev0, Real.sqrt_zero, Complex.ofReal_zero]
        rw [hsqrt0, mul_zero]
        -- Since ev i = 0, ‖X *ᵥ u_i‖² = ev i = 0, so (X *ᵥ u_i) k = 0!
        let u : n → ℂ := fun j => U j i
        have heig : (Xᴴ * X) *ᵥ u = 0 := by
          have h := hH.mulVec_eigenvectorBasis i
          simpa [ev, U, u, hev0] using h
        have hnorm0 : ∑ j, Complex.normSq ((X *ᵥ u) j) = 0 := by
          have hstar : star (X *ᵥ u) = star u ᵥ* Xᴴ := by
            ext j; simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, map_sum, mul_comm]
          have h1 : ((∑ j, Complex.normSq ((X *ᵥ u) j) : ℝ) : ℂ) = dotProduct (star u) ((Xᴴ * X) *ᵥ u) := by
            rw [← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, ← hstar]
            simp only [dotProduct, Pi.star_apply, Complex.ofReal_sum]
            apply Finset.sum_congr rfl; intro j _; rw [mul_comm]; exact (Complex.mul_conj _).symm
          rw [heig, dotProduct_zero] at h1
          exact_mod_cast h1
        have hk0 : Complex.normSq ((X *ᵥ u) k) = 0 :=
          le_antisymm (by linarith [Finset.single_le_sum (fun j _ => Complex.normSq_nonneg ((X *ᵥ u) j)) (Finset.mem_univ k)])
            (Complex.normSq_nonneg _)
        exact Complex.normSq_eq_zero.mp hk0
    have hDsq : Dsqrt * Dsqrtᴴ = Matrix.diagonal (fun i => (ev i : ℂ)) := by
      have hDh : Dsqrtᴴ = Dsqrt := by
        ext i j; simp only [Dsqrt, Matrix.conjTranspose_apply, Matrix.diagonal_apply]
        split_ifs with h1 h2 h2
        · rw [h1]; simp
        · exact absurd h1.symm h2
        · exact absurd h2.symm h1
        · simp
      rw [hDh]
      ext i j
      simp only [Dsqrt, Matrix.diagonal_mul_diagonal, Matrix.diagonal_apply]
      split_ifs
      · exact_mod_cast Real.mul_self_sqrt (hev_nn i)
      · rfl
    have hspec : Xᴴ * X = U * Matrix.diagonal (fun i => (ev i : ℂ)) * Uᴴ := by
      simpa [ev, U, Matrix.star_eq_conjTranspose, Function.comp_def] using hH.spectral_theorem
    calc X * Xᴴ = (X * U) * (X * U)ᴴ := by
            rw [Matrix.conjTranspose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc U Uᴴ, hU_right, Matrix.one_mul]
      _ = (Vmat * Dsqrt) * (Vmat * Dsqrt)ᴴ := by rw [hXU]
      _ = Vmat * (Dsqrt * Dsqrtᴴ) * Vmatᴴ := by
            rw [Matrix.conjTranspose_mul]; simp only [Matrix.mul_assoc]
      _ = Vmat * Matrix.diagonal (fun i => (ev i : ℂ)) * Vmatᴴ := by rw [hDsq]
      _ = (Vmat * Uᴴ) * (U * Matrix.diagonal (fun i => (ev i : ℂ)) * Uᴴ) * (Vmat * Uᴴ)ᴴ := by
            rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
            simp only [Matrix.mul_assoc]
            rw [← Matrix.mul_assoc Uᴴ U, hU_left, Matrix.one_mul, ← Matrix.mul_assoc Uᴴ U, hU_left, Matrix.one_mul]
      _ = (Vmat * Uᴴ) * (Xᴴ * X) * (Vmat * Uᴴ)ᴴ := by rw [← hspec]

/-- Shell-preserving unitary equivalence for `B₀`: there exists a unitary `W_shell` commuting with
    `γ_B` (`W_shell p q ≠ 0 → T.γ p = T.γ q`) such that `B₀ B₀ᴴ = W_shell (B₀ᴴ B₀) W_shellᴴ`. -/
lemma exists_shell_unitary_B0 :
    ∃ W : Matrix (Fin s) (Fin s) ℂ,
      Wᴴ * W = 1 ∧ W * Wᴴ = 1 ∧
      (∀ p q, W p q ≠ 0 → T.γ p = T.γ q) ∧
      T.B0 * T.B0ᴴ = W * (T.B0ᴴ * T.B0) * Wᴴ := by
  classical
  -- Decompose Fin s into constant-γ shells {p | T.γ p = c} and apply exists_unitary_mul_conjTranspose_eq on each shell!
  let block : ∀ c : ℝ, Matrix {p : Fin s // T.γ p = c} {p : Fin s // T.γ p = c} ℂ :=
    fun c => Matrix.of fun p q => T.B0 p.1 q.1
  let W_shell_fn : ∀ c : ℝ, Matrix {p : Fin s // T.γ p = c} {p : Fin s // T.γ p = c} ℂ :=
    fun c => Classical.choose (exists_unitary_mul_conjTranspose_eq (block c))
  have hW_spec : ∀ c : ℝ,
      (W_shell_fn c)ᴴ * W_shell_fn c = 1 ∧ W_shell_fn c * (W_shell_fn c)ᴴ = 1 ∧
      block c * (block c)ᴴ = W_shell_fn c * ((block c)ᴴ * block c) * (W_shell_fn c)ᴴ :=
    fun c => Classical.choose_spec (exists_unitary_mul_conjTranspose_eq (block c))
  let W : Matrix (Fin s) (Fin s) ℂ := Matrix.of fun p q =>
    if h : T.γ p = T.γ q then W_shell_fn (T.γ p) ⟨p, rfl⟩ ⟨q, h.symm⟩ else 0
  have hW_shift : ∀ p q, W p q ≠ 0 → T.γ p = T.γ q := by
    intro p q h; dsimp [W] at h; by_contra hne; exact h (dif_neg hne)
  have hW_left : Wᴴ * W = 1 := by
    ext p q
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, W, Matrix.of_apply, Matrix.one_apply]
    by_cases hpq : T.γ p = T.γ q
    · have hsum : (∑ r : Fin s,
          star (if h : T.γ r = T.γ p then W_shell_fn (T.γ r) ⟨r, rfl⟩ ⟨p, h.symm⟩ else 0) *
          (if h : T.γ r = T.γ q then W_shell_fn (T.γ r) ⟨r, rfl⟩ ⟨q, h.symm⟩ else 0)) =
          ((W_shell_fn (T.γ p))ᴴ * W_shell_fn (T.γ p)) ⟨p, rfl⟩ ⟨q, hpq.symm⟩ := by
        rw [Matrix.mul_apply]
        rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun r => T.γ r = T.γ p)]
        have hzero : ∑ r ∈ Finset.univ.filter (fun r => ¬T.γ r = T.γ p),
            star (if h : T.γ r = T.γ p then W_shell_fn (T.γ r) ⟨r, rfl⟩ ⟨p, h.symm⟩ else 0) *
            (if h : T.γ r = T.γ q then W_shell_fn (T.γ r) ⟨r, rfl⟩ ⟨q, h.symm⟩ else 0) = 0 := by
          apply Finset.sum_eq_zero; intro r hr
          rw [Finset.mem_filter] at hr; simp [hr.2]
        rw [hzero, add_zero]
        rw [Finset.sum_subtype (Finset.univ.filter (fun r => T.γ r = T.γ p)) (p := fun r => T.γ r = T.γ p) (fun r => by simp)]
        apply Finset.sum_congr rfl; intro ⟨r, hr⟩ _
        simp only [Matrix.conjTranspose_apply, dif_pos hr, dif_pos (hr.trans hpq)]
        have hcast : ∀ (c : ℝ) (hc : c = T.γ p) (hr' : T.γ r = c) (hp' : T.γ p = c) (hq' : T.γ q = c),
            star (W_shell_fn c ⟨r, hr'⟩ ⟨p, hp'⟩) * W_shell_fn c ⟨r, hr'⟩ ⟨q, hq'⟩ =
            star (W_shell_fn (T.γ p) ⟨r, hr⟩ ⟨p, rfl⟩) * W_shell_fn (T.γ p) ⟨r, hr⟩ ⟨q, hpq.symm⟩ := by
          intro c hc; subst hc; intro _ _ _; rfl
        exact hcast (T.γ r) hr rfl hr.symm (hr.trans hpq).symm
      rw [hsum, (hW_spec (T.γ p)).1, Matrix.one_apply]
      by_cases h : p = q <;> simp [h]
    · have hne : p ≠ q := fun h => hpq (congr_arg T.γ h)
      rw [if_neg hne]
      apply Finset.sum_eq_zero; intro r _
      by_cases h1 : T.γ r = T.γ p
      · have h2 : T.γ r ≠ T.γ q := fun h2 => hpq (h1.symm.trans h2)
        simp [dif_pos h1, dif_neg h2]
      · simp [dif_neg h1]
  have hW_right : W * Wᴴ = 1 := mul_eq_one_comm.mp hW_left
  refine ⟨W, hW_left, hW_right, hW_shift, ?_⟩
  ext p q
  by_cases hpq : T.γ p = T.γ q
  · have hEq := congr_fun (congr_fun (hW_spec (T.γ p)).2.2 ⟨p, rfl⟩) ⟨q, hpq.symm⟩
    -- Show LHS (T.B0 * T.B0ᴴ) p q = (block (T.γ p) * (block (T.γ p))ᴴ) ⟨p, rfl⟩ ⟨q, hpq.symm⟩
    have hL : (T.B0 * T.B0ᴴ) p q = (block (T.γ p) * (block (T.γ p))ᴴ) ⟨p, rfl⟩ ⟨q, hpq.symm⟩ := by
      simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, block, Matrix.of_apply]
      rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun r => T.γ r = T.γ p)]
      have hz : ∑ r ∈ Finset.univ.filter (fun r => ¬T.γ r = T.γ p), T.B0 p r * star (T.B0 q r) = 0 := by
        apply Finset.sum_eq_zero; intro r hr
        rw [Finset.mem_filter] at hr
        have h0 : T.B0 p r = 0 := by by_contra h; exact hr.2 (T.B0_shift p r h).symm
        simp [h0]
      rw [hz, add_zero]
      exact Finset.sum_subtype (Finset.univ.filter (fun r => T.γ r = T.γ p)) (p := fun r => T.γ r = T.γ p)
        (fun r => by simp) (fun r => T.B0 p r * star (T.B0 q r))
    have hR : (W * (T.B0ᴴ * T.B0) * Wᴴ) p q =
        (W_shell_fn (T.γ p) * ((block (T.γ p))ᴴ * block (T.γ p)) * (W_shell_fn (T.γ p))ᴴ) ⟨p, rfl⟩ ⟨q, hpq.symm⟩ := by
      have hB0hB0 : ∀ (r1 r2 : Fin s) (hr1 : T.γ r1 = T.γ p) (hr2 : T.γ r2 = T.γ p),
          (T.B0ᴴ * T.B0) r1 r2 = ((block (T.γ p))ᴴ * block (T.γ p)) ⟨r1, hr1⟩ ⟨r2, hr2⟩ := by
        intro r1 r2 hr1 hr2
        simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, block, Matrix.of_apply]
        rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun k => T.γ k = T.γ p)]
        have hz : ∑ k ∈ Finset.univ.filter (fun k => ¬T.γ k = T.γ p), star (T.B0 k r1) * T.B0 k r2 = 0 := by
          apply Finset.sum_eq_zero; intro k hk
          rw [Finset.mem_filter] at hk
          have h0 : T.B0 k r1 = 0 := by by_contra h; exact hk.2 ((T.B0_shift k r1 h).trans hr1)
          simp [h0]
        rw [hz, add_zero]
        exact Finset.sum_subtype (Finset.univ.filter (fun k => T.γ k = T.γ p)) (p := fun k => T.γ k = T.γ p)
          (fun k => by simp) (fun k => star (T.B0 k r1) * T.B0 k r2)
      rw [Matrix.mul_apply, Matrix.mul_apply]
      simp only [Matrix.conjTranspose_apply]
      rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun r2 => T.γ r2 = T.γ p)]
      have hz2 : ∑ r2 ∈ Finset.univ.filter (fun r2 => ¬T.γ r2 = T.γ p),
          (W * (T.B0ᴴ * T.B0)) p r2 * star (W q r2) = 0 := by
        apply Finset.sum_eq_zero; intro r2 hr2
        rw [Finset.mem_filter] at hr2
        have h0 : W q r2 = 0 := by by_contra h; exact hr2.2 ((hW_shift q r2 h).symm.trans hpq.symm)
        simp [h0]
      rw [hz2, add_zero]
      rw [Finset.sum_subtype (Finset.univ.filter (fun r2 => T.γ r2 = T.γ p)) (p := fun r2 => T.γ r2 = T.γ p) (fun r2 => by simp)]
      apply Finset.sum_congr rfl; intro ⟨r2, hr2⟩ _
      have hWq : W q r2 = W_shell_fn (T.γ p) ⟨q, hpq.symm⟩ ⟨r2, hr2⟩ := by
        dsimp [W]; rw [dif_pos (hpq.symm.trans hr2.symm)]
        have hcast : ∀ (c : ℝ) (hc : c = T.γ p) (hq : T.γ q = c) (hr : T.γ r2 = c),
            W_shell_fn c ⟨q, hq⟩ ⟨r2, hr⟩ = W_shell_fn (T.γ p) ⟨q, hpq.symm⟩ ⟨r2, hr2⟩ := by
          intro c hc; subst hc; intro _ _; rfl
        exact hcast (T.γ q) hpq.symm rfl (hr2.trans hpq)
      rw [hWq]
      congr 1
      rw [Matrix.mul_apply, Matrix.mul_apply]
      rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun r1 => T.γ r1 = T.γ p)]
      have hz1 : ∑ r1 ∈ Finset.univ.filter (fun r1 => ¬T.γ r1 = T.γ p),
          W p r1 * (T.B0ᴴ * T.B0) r1 r2 = 0 := by
        apply Finset.sum_eq_zero; intro r1 hr1
        rw [Finset.mem_filter] at hr1
        have h0 : W p r1 = 0 := by by_contra h; exact hr1.2 (hW_shift p r1 h).symm
        simp [h0]
      rw [hz1, add_zero]
      rw [Finset.sum_subtype (Finset.univ.filter (fun r1 => T.γ r1 = T.γ p)) (p := fun r1 => T.γ r1 = T.γ p) (fun r1 => by simp)]
      apply Finset.sum_congr rfl; intro ⟨r1, hr1⟩ _
      have hWp : W p r1 = W_shell_fn (T.γ p) ⟨p, rfl⟩ ⟨r1, hr1⟩ := by
        dsimp [W]; rw [dif_pos hr1.symm]
      rw [hWp, hB0hB0 r1 r2 hr1 hr2]
    rw [hL, hR, hEq]
  · -- Off-shell: both sides are 0!
    have hL0 : (T.B0 * T.B0ᴴ) p q = 0 := by
      rw [Matrix.mul_apply]; apply Finset.sum_eq_zero; intro r _
      by_cases h1 : T.B0 p r = 0
      · simp [h1]
      · by_contra hnz
        have h2' : T.B0 q r ≠ 0 := by intro h0; apply hnz; simp [Matrix.conjTranspose_apply, h0]
        exact hpq ((T.B0_shift p r h1).trans (T.B0_shift q r h2').symm)
    have hR0 : (W * (T.B0ᴴ * T.B0) * Wᴴ) p q = 0 := by
      simp only [Matrix.mul_apply, Matrix.conjTranspose_apply]
      apply Finset.sum_eq_zero; intro r2 _
      by_cases hWq : W q r2 = 0
      · simp [hWq]
      · apply mul_eq_zero_of_left
        apply Finset.sum_eq_zero; intro r1 _
        by_contra hnz
        have h1 : W p r1 ≠ 0 := left_ne_zero_of_mul hnz
        have h2 : (T.B0ᴴ * T.B0) r1 r2 ≠ 0 := right_ne_zero_of_mul hnz
        rw [Matrix.mul_apply] at h2
        have hex : ∃ k, star (T.B0 k r1) * T.B0 k r2 ≠ 0 := by
          by_contra hall; push Not at hall; exact h2 (Finset.sum_eq_zero fun k _ => hall k)
        obtain ⟨k, hk⟩ := hex
        have hk1 : T.B0 k r1 ≠ 0 := by intro h0; apply hk; simp [h0]
        have hk2 : T.B0 k r2 ≠ 0 := right_ne_zero_of_mul hk
        have hγ12 : T.γ p = T.γ r2 :=
          (hW_shift p r1 h1).trans ((T.B0_shift k r1 hk1).symm.trans (T.B0_shift k r2 hk2))
        exact hpq (hγ12.trans (hW_shift q r2 hWq).symm)
    rw [hL0, hR0]

private lemma trace_csmul_conj_comm {n : Type*} [Fintype n] (c : ℂ)
    (W X Y G : Matrix n n ℂ) (hWG : G * Wᴴ = Wᴴ * G) :
    Matrix.trace ((c • (Wᴴ * X * W)) * (Y * G)) = c * Matrix.trace (X * (W * Y * Wᴴ) * G) := by
  rw [Matrix.smul_mul, Matrix.trace_smul, smul_eq_mul]
  congr 1
  calc Matrix.trace (Wᴴ * X * W * (Y * G))
      = Matrix.trace (X * (W * Y * G) * Wᴴ) := by
          rw [Matrix.mul_assoc Wᴴ, Matrix.mul_assoc Wᴴ, Matrix.trace_mul_comm]; simp only [Matrix.mul_assoc]
    _ = Matrix.trace (X * (W * Y * Wᴴ) * G) := by
          simp only [Matrix.mul_assoc, hWG]

set_option maxHeartbeats 400000 in
/-- **Main Theorem (Paper III, Theorem F.8 / `\label{ls:res:E05}`):**
    For EVERY finite bath dimension `s ≥ 1`, EVERY `x ∈ (0, 1]`, EVERY finite Gibbs bath `γ`,
    and EVERY strictly energy-conserving unitary `U`, the target-support leakage satisfies:
    `1 / (36 * C_LS(x)²) ≤ ℓ_Choi`. -/
theorem thermal_leakage_floor :
    1 / (36 * (C_LS x) ^ 2) ≤ T.leakage := by
  have hx_pos := T.hx_pos
  have hx_le := T.hx_le
  have h1x : 0 < 1 + x := by linarith
  have hsx_pos : 0 < Real.sqrt x := Real.sqrt_pos.mpr hx_pos
  set δ : ℝ := 6 * Real.sqrt T.leakage
  have hδ_nn : 0 ≤ δ := by positivity
  obtain ⟨hR00, hRmm, hR0m⟩ := T.VhV_sub_one_blocks
  -- Helper: block-diagonal contraction W = diag(c₀, c₁, c₂) ⊗ M
  have hblock_contr : ∀ (c : Fin 3 → ℝ) (M : Matrix (Fin s) (Fin s) ℂ),
      (∀ a, |c a| ≤ 1) → OpNormLe M 1 → OpNormLe Mᴴ 1 →
      let W : Matrix (Fin 3 × Fin s) (Fin 3 × Fin s) ℂ :=
        Matrix.of fun ⟨a, p⟩ ⟨b, q⟩ => if a = b then (c a : ℂ) * M p q else 0
      OpNormLe W 1 ∧ OpNormLe Wᴴ 1 := by
    intro c M hc hM hMh W
    constructor
    · refine ⟨by norm_num, fun v => ?_⟩
      rw [one_pow, one_mul, Fintype.sum_prod_type, Fintype.sum_prod_type]
      apply Finset.sum_le_sum; intro a _
      have hvec : ∀ p, (W *ᵥ v) (a, p) = (c a : ℂ) * (M *ᵥ fun q => v (a, q)) p := by
        intro p; simp only [Matrix.mulVec, dotProduct, W, Matrix.of_apply, Fintype.sum_prod_type]
        rw [Finset.sum_eq_single a]
        · simp [Finset.mul_sum, mul_assoc]
        · intro b _ hb; apply Finset.sum_eq_zero; intro q _; simp [Ne.symm hb]
        · intro h; exact absurd (Finset.mem_univ _) h
      simp only [hvec, map_mul, Complex.normSq_ofReal, ← Finset.mul_sum]
      have hcsq : c a * c a ≤ 1 := by
        have h1 := abs_le.mp (hc a); nlinarith
      have hMv := hM.2 (fun q => v (a, q))
      rw [one_pow, one_mul] at hMv
      have hnn : 0 ≤ ∑ p, Complex.normSq ((M *ᵥ fun q => v (a, q)) p) :=
        Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _
      nlinarith
    · refine ⟨by norm_num, fun v => ?_⟩
      rw [one_pow, one_mul, Fintype.sum_prod_type, Fintype.sum_prod_type]
      apply Finset.sum_le_sum; intro a _
      have hvec : ∀ p, (Wᴴ *ᵥ v) (a, p) = (c a : ℂ) * (Mᴴ *ᵥ fun q => v (a, q)) p := by
        intro p; simp only [Matrix.mulVec, dotProduct, W, Matrix.conjTranspose_apply, Matrix.of_apply, Fintype.sum_prod_type]
        rw [Finset.sum_eq_single a]
        · simp [Finset.mul_sum, mul_assoc]
        · intro b _ hb; apply Finset.sum_eq_zero; intro q _; simp [hb]
        · intro h; exact absurd (Finset.mem_univ _) h
      simp only [hvec, map_mul, Complex.normSq_ofReal, ← Finset.mul_sum]
      have hcsq : c a * c a ≤ 1 := by
        have h1 := abs_le.mp (hc a); nlinarith
      have hMv := hMh.2 (fun q => v (a, q))
      rw [one_pow, one_mul] at hMv
      have hnn : 0 ≤ ∑ p, Complex.normSq ((Mᴴ *ᵥ fun q => v (a, q)) p) :=
        Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _
      nlinarith
  -- Helper: trace of (diag(c) ⊗ M) * (Γ_B^{1/2} * D * Γ_B^{1/2}) when M commutes with γ_B!
  have hdiag_trace : ∀ (c : Fin 3 → ℝ) (M : Matrix (Fin s) (Fin s) ℂ),
      (∀ p q, M p q ≠ 0 → T.γ p = T.γ q) →
      let D := T.Vᴴ * T.V - 1
      let Dblock : Fin 3 → Fin 3 → Matrix (Fin s) (Fin s) ℂ := fun a b => Matrix.of fun p q => D (a, p) (b, q)
      let W : Matrix (Fin 3 × Fin s) (Fin 3 × Fin s) ℂ :=
        Matrix.of fun ⟨a, p⟩ ⟨b, q⟩ => if a = b then (c a : ℂ) * M p q else 0
      Matrix.trace (W * (T.sqrtΓB * D * T.sqrtΓB)) =
      Matrix.trace (M * (((c 0 : ℂ) • Dblock 0 0 + (c 1 : ℂ) • Dblock 1 1 + (c 2 : ℂ) • Dblock 2 2) * T.γB)) := by
    intro c M hM_comm D Dblock W
    have hM_sqrt : ∀ p q, M p q * (Real.sqrt (T.γ q) : ℂ) * (Real.sqrt (T.γ p) : ℂ) = M p q * (T.γ p : ℂ) := by
      intro p q
      by_cases h0 : M p q = 0
      · simp [h0]
      · rw [← hM_comm p q h0, mul_assoc]
        congr 1; exact_mod_cast Real.mul_self_sqrt (le_of_lt (T.hγ_pos p))
    have hdiagL : ∀ (a b : Fin 3) (p q : Fin s),
        (T.sqrtΓB * D * T.sqrtΓB) (b, q) (a, p) = (Real.sqrt (T.γ q) : ℂ) * D (b, q) (a, p) * (Real.sqrt (T.γ p) : ℂ) := by
      intro a b p q
      dsimp [sqrtΓB]
      rw [Matrix.mul_diagonal, Matrix.diagonal_mul]
    have hdiagR : ∀ (M' : Matrix (Fin s) (Fin s) ℂ) (q p : Fin s),
        (M' * T.γB) q p = M' q p * (T.γ p : ℂ) := by
      intro M' q p; dsimp [γB]; rw [Matrix.mul_diagonal]
    have hsimp : ∀ a : Fin 3,
        (∑ p : Fin s, ∑ b : Fin 3, ∑ q : Fin s,
          W (a, p) (b, q) * (T.sqrtΓB * D * T.sqrtΓB) (b, q) (a, p)) =
        ∑ p : Fin s, ∑ q : Fin s, (c a : ℂ) * (M p q * (T.γ p : ℂ)) * D (a, q) (a, p) := by
      intro a
      apply Finset.sum_congr rfl; intro p _
      rw [Finset.sum_eq_single a]
      · apply Finset.sum_congr rfl; intro q _
        simp only [W, Matrix.of_apply, ↓reduceIte, hdiagL]
        calc (c a : ℂ) * M p q * ((Real.sqrt (T.γ q) : ℂ) * D (a, q) (a, p) * (Real.sqrt (T.γ p) : ℂ))
            = (c a : ℂ) * (M p q * (Real.sqrt (T.γ q) : ℂ) * (Real.sqrt (T.γ p) : ℂ)) * D (a, q) (a, p) := by ring
          _ = (c a : ℂ) * (M p q * (T.γ p : ℂ)) * D (a, q) (a, p) := by rw [hM_sqrt p q]
      · intro b _ hb; apply Finset.sum_eq_zero; intro q _; simp [W, Ne.symm hb]
      · intro h; exact absurd (Finset.mem_univ _) h
    have hL : Matrix.trace (W * (T.sqrtΓB * D * T.sqrtΓB)) =
        ∑ p : Fin s, ∑ q : Fin s, M p q * (((c 0 : ℂ) * D (0, q) (0, p) + (c 1 : ℂ) * D (1, q) (1, p) + (c 2 : ℂ) * D (2, q) (2, p)) * (T.γ p : ℂ)) := by
      rw [Matrix.trace, Fintype.sum_prod_type]
      have hdiag_expand : ∀ a : Fin 3,
          (∑ p : Fin s, Matrix.diag (W * (T.sqrtΓB * D * T.sqrtΓB)) (a, p)) =
          ∑ p : Fin s, ∑ b : Fin 3, ∑ q : Fin s, W (a, p) (b, q) * (T.sqrtΓB * D * T.sqrtΓB) (b, q) (a, p) := by
        intro a; apply Finset.sum_congr rfl; intro p _
        rw [Matrix.diag, Matrix.mul_apply, Fintype.sum_prod_type]
      rw [Fin.sum_univ_three, hdiag_expand 0, hdiag_expand 1, hdiag_expand 2, hsimp 0, hsimp 1, hsimp 2]
      simp only [← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl; intro p _
      apply Finset.sum_congr rfl; intro q _
      ring
    rw [hL, Matrix.trace]
    apply Finset.sum_congr rfl; intro p _
    rw [Matrix.diag, Matrix.mul_apply]
    apply Finset.sum_congr rfl; intro q _
    rw [hdiagR]
    simp only [Dblock, Matrix.add_apply, Matrix.smul_apply, Matrix.of_apply, smul_eq_mul]
  -- === Contraction 1: W₁ = diag(-x, x, 1) ⊗ I_s ⇒ 1 - τ(B₋ᴴ B₋) ≤ δ ===
  have hstep1 : 1 - T.τ (T.Bminusᴴ * T.Bminus) ≤ δ := by
    let c1 : Fin 3 → ℝ := fun a => match a with | 0 => -x | 1 => x | 2 => 1
    have hc1 : ∀ a, |c1 a| ≤ 1 := by
      intro a; fin_cases a <;> dsimp [c1] <;> simp [abs_of_pos hx_pos, hx_le]
    have hI : OpNormLe (1 : Matrix (Fin s) (Fin s) ℂ) 1 := ⟨by norm_num, fun v => by simp⟩
    have hI_comm : ∀ p q, (1 : Matrix (Fin s) (Fin s) ℂ) p q ≠ 0 → T.γ p = T.γ q := by
      intro p q h; rw [Matrix.one_apply] at h; split_ifs at h with hpq
      · rw [hpq]
      · exact absurd rfl h
    have ⟨hW1, hW1h⟩ := hblock_contr c1 1 hc1 hI (by simpa using hI)
    have htr1 := hdiag_trace c1 1 hI_comm
    have hbd := T.trace_defect_le _ hW1 hW1h
    rw [htr1, Matrix.one_mul] at hbd
    have hcomb1 : ((c1 0 : ℂ) • (Matrix.of fun p q => (T.Vᴴ * T.V - 1) (0, p) (0, q)) +
        (c1 1 : ℂ) • (Matrix.of fun p q => (T.Vᴴ * T.V - 1) (1, p) (1, q)) +
        (c1 2 : ℂ) • (Matrix.of fun p q => (T.Vᴴ * T.V - 1) (2, p) (2, q))) = T.Bminusᴴ * T.Bminus - 1 := by
      simpa [c1] using hRmm
    rw [hcomb1] at hbd
    have hval : (Matrix.trace ((T.Bminusᴴ * T.Bminus - 1) * T.γB)).re = T.τ (T.Bminusᴴ * T.Bminus) - 1 := by
      rw [Matrix.sub_mul, Matrix.one_mul, Matrix.trace_sub, Complex.sub_re]
      have htrγ : (Matrix.trace T.γB).re = 1 := by
        simp [γB, Matrix.trace, Matrix.diag, T.hγ_sum]
      rw [htrγ]; rfl
    have hre : -(Matrix.trace ((T.Bminusᴴ * T.Bminus - 1) * T.γB)).re ≤ ‖Matrix.trace ((T.Bminusᴴ * T.Bminus - 1) * T.γB)‖ := by
      calc -(Matrix.trace ((T.Bminusᴴ * T.Bminus - 1) * T.γB)).re
          = (-Matrix.trace ((T.Bminusᴴ * T.Bminus - 1) * T.γB)).re := by simp
        _ ≤ ‖-Matrix.trace ((T.Bminusᴴ * T.Bminus - 1) * T.γB)‖ := Complex.re_le_norm _
        _ = ‖Matrix.trace ((T.Bminusᴴ * T.Bminus - 1) * T.γB)‖ := norm_neg _
    linarith
  -- === Contraction 2: W₂ = diag(1, -1, 1) ⊗ ((1/(1+x)) • W_shellᴴ B₋ B₋ᴴ W_shell) ===
  -- Gives τ(B₋ᴴ B₋) - τ(Rᴴ R) ≤ x⁻¹ * (1 + x) * δ!
  have hstep2 : T.τ (T.Bminusᴴ * T.Bminus) - T.τ (T.Rᴴ * T.R) ≤ x⁻¹ * (1 + x) * δ := by
    obtain ⟨Ws, hWs_l, hWs_r, hWs_shift, hWs_eq⟩ := T.exists_shell_unitary_B0
    let M : Matrix (Fin s) (Fin s) ℂ := ((1 / (1 + x) : ℝ) : ℂ) • (Wsᴴ * (T.Bminus * T.Bminusᴴ) * Ws)
    have hWs_op : OpNormLe Ws 1 := by
      refine ⟨by norm_num, fun v => ?_⟩
      rw [one_pow, one_mul]
      have h1 : ∀ u : Fin s → ℂ, ((∑ p, Complex.normSq (u p) : ℝ) : ℂ) = dotProduct (star u) u := by
        intro u; simp only [dotProduct, Pi.star_apply, Complex.ofReal_sum]
        apply Finset.sum_congr rfl; intro p _; rw [mul_comm]; exact (Complex.mul_conj _).symm
      have hstar : star (Ws *ᵥ v) = star v ᵥ* Wsᴴ := by
        ext p; simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, map_sum, mul_comm]
      have h2 : dotProduct (star (Ws *ᵥ v)) (Ws *ᵥ v) = dotProduct (star v) v := by
        rw [hstar, Matrix.dotProduct_mulVec, Matrix.vecMul_vecMul, hWs_l, Matrix.vecMul_one]
      have h3 : ∑ p, Complex.normSq ((Ws *ᵥ v) p) = ∑ p, Complex.normSq (v p) := by
        exact_mod_cast (by rw [h1, h1]; exact h2 : ((∑ p, Complex.normSq ((Ws *ᵥ v) p) : ℝ) : ℂ) = ((∑ p, Complex.normSq (v p) : ℝ) : ℂ))
      exact le_of_eq h3
    have hWsh_op : OpNormLe Wsᴴ 1 := by
      refine ⟨by norm_num, fun v => ?_⟩
      rw [one_pow, one_mul]
      have h1 : ∀ u : Fin s → ℂ, ((∑ p, Complex.normSq (u p) : ℝ) : ℂ) = dotProduct (star u) u := by
        intro u; simp only [dotProduct, Pi.star_apply, Complex.ofReal_sum]
        apply Finset.sum_congr rfl; intro p _; rw [mul_comm]; exact (Complex.mul_conj _).symm
      have hstar : star (Wsᴴ *ᵥ v) = star v ᵥ* Ws := by
        ext p; simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, map_sum, mul_comm]
      have h2 : dotProduct (star (Wsᴴ *ᵥ v)) (Wsᴴ *ᵥ v) = dotProduct (star v) v := by
        rw [hstar, Matrix.dotProduct_mulVec, Matrix.vecMul_vecMul, hWs_r, Matrix.vecMul_one]
      have h3 : ∑ p, Complex.normSq ((Wsᴴ *ᵥ v) p) = ∑ p, Complex.normSq (v p) := by
        exact_mod_cast (by rw [h1, h1]; exact h2 : ((∑ p, Complex.normSq ((Wsᴴ *ᵥ v) p) : ℝ) : ℂ) = ((∑ p, Complex.normSq (v p) : ℝ) : ℂ))
      exact le_of_eq h3
    have hM_op : OpNormLe M 1 := by
      have hBB := opNormLe_mul T.Bminus T.Bminusᴴ _ _ T.Bminus_opNormLe T.Bminus_conjTranspose_opNormLe
      have h1 := opNormLe_mul (Wsᴴ * (T.Bminus * T.Bminusᴴ)) Ws _ _ (opNormLe_mul Wsᴴ _ _ _ hWsh_op hBB) hWs_op
      have h2 := opNormLe_smul _ (1 / (1 + x)) _ h1
      have hval : |1 / (1 + x)| * (1 * (Real.sqrt (1 + x) * Real.sqrt (1 + x)) * 1) = 1 := by
        rw [abs_of_pos (div_pos one_pos h1x), Real.mul_self_sqrt (le_of_lt h1x)]; field_simp [ne_of_gt h1x]
      rw [hval] at h2; exact h2
    have hMh : Mᴴ = M := by
      dsimp [M]; simp [Matrix.conjTranspose_smul, Matrix.conjTranspose_mul, Matrix.mul_assoc]
    have hM_comm : ∀ p q, M p q ≠ 0 → T.γ p = T.γ q := by
      intro p q h
      dsimp [M] at h
      simp only [Matrix.smul_apply, smul_eq_mul, Matrix.mul_apply] at h
      have hnz := right_ne_zero_of_mul h
      have hex1 : ∃ r1, (Wsᴴ * (T.Bminus * T.Bminusᴴ)) p r1 * Ws r1 q ≠ 0 := by
        by_contra hall; push Not at hall; exact hnz (Finset.sum_eq_zero fun r1 _ => hall r1)
      obtain ⟨r1, hr1⟩ := hex1
      have hW1 : Ws r1 q ≠ 0 := right_ne_zero_of_mul hr1
      have hL1 : (Wsᴴ * (T.Bminus * T.Bminusᴴ)) p r1 ≠ 0 := left_ne_zero_of_mul hr1
      rw [Matrix.mul_apply] at hL1
      have hex2 : ∃ r2, Wsᴴ p r2 * (T.Bminus * T.Bminusᴴ) r2 r1 ≠ 0 := by
        by_contra hall; push Not at hall; exact hL1 (Finset.sum_eq_zero fun r2 _ => hall r2)
      obtain ⟨r2, hr2⟩ := hex2
      have hW2 : Ws r2 p ≠ 0 := by intro h0; apply left_ne_zero_of_mul hr2; simp [Matrix.conjTranspose_apply, h0]
      have hBB : (T.Bminus * T.Bminusᴴ) r2 r1 ≠ 0 := right_ne_zero_of_mul hr2
      rw [Matrix.mul_apply] at hBB
      have hex3 : ∃ r3, T.Bminus r2 r3 * T.Bminusᴴ r3 r1 ≠ 0 := by
        by_contra hall; push Not at hall; exact hBB (Finset.sum_eq_zero fun r3 _ => hall r3)
      obtain ⟨r3, hr3⟩ := hex3
      have hB1 : T.Bminus r2 r3 ≠ 0 := left_ne_zero_of_mul hr3
      have hB2 : T.Bminus r1 r3 ≠ 0 := by intro h0; apply right_ne_zero_of_mul hr3; simp [Matrix.conjTranspose_apply, h0]
      have hγ21 : T.γ r2 = T.γ r1 := by rw [T.Bminus_shift r2 r3 hB1, T.Bminus_shift r1 r3 hB2]
      rw [← hWs_shift r2 p hW2, hγ21, hWs_shift r1 q hW1]
    let c2 : Fin 3 → ℝ := fun a => match a with | 0 => 1 | 1 => -1 | 2 => 1
    have hc2 : ∀ a, |c2 a| ≤ 1 := by intro a; fin_cases a <;> simp [c2]
    have ⟨hW2, hW2h⟩ := hblock_contr c2 M hc2 hM_op (by rw [hMh]; exact hM_op)
    have htr2 := hdiag_trace c2 M hM_comm
    have hbd := T.trace_defect_le _ hW2 hW2h
    rw [htr2] at hbd
    have hcomb2 : ((c2 0 : ℂ) • (Matrix.of fun p q => (T.Vᴴ * T.V - 1) (0, p) (0, q)) +
        (c2 1 : ℂ) • (Matrix.of fun p q => (T.Vᴴ * T.V - 1) (1, p) (1, q)) +
        (c2 2 : ℂ) • (Matrix.of fun p q => (T.Vᴴ * T.V - 1) (2, p) (2, q))) = T.B0ᴴ * T.B0 - 1 := by
      dsimp [c2]
      simp only [Complex.ofReal_one, one_smul, Complex.ofReal_neg, neg_smul, ← sub_eq_add_neg]
      exact hR00
    rw [hcomb2] at hbd
    -- Now relate Tr(M * ((B₀ᴴ B₀ - 1) * γ_B)) to (x / (1 + x)) * (τ(Rᴴ R) - τ(B₋ᴴ B₋))!
    have hBminus_γ : T.Bminus * T.γB = ((x⁻¹ : ℝ) : ℂ) • (T.γB * T.Bminus) := by
      ext p q
      simp only [Matrix.mul_diagonal, Matrix.diagonal_mul, γB, Matrix.smul_apply, smul_eq_mul]
      by_cases h0 : T.Bminus p q = 0
      · simp [h0]
      · rw [T.Bminus_shift p q h0]; push_cast
        have hxne : (x : ℂ) ≠ 0 := by exact_mod_cast ne_of_gt hx_pos
        field_simp [hxne]
    have hWs_γ : Ws * T.γB = T.γB * Ws := by
      ext p q
      simp only [Matrix.mul_diagonal, Matrix.diagonal_mul, γB]
      by_cases h0 : Ws p q = 0
      · simp [h0]
      · rw [hWs_shift p q h0, mul_comm]
    have htr_id : Matrix.trace (M * ((T.B0ᴴ * T.B0 - 1) * T.γB)) =
        ((x / (1 + x) : ℝ) : ℂ) * (Matrix.trace (T.Rᴴ * T.R * T.γB) - Matrix.trace (T.Bminusᴴ * T.Bminus * T.γB)) := by
      have h1 : Ws * (T.B0ᴴ * T.B0 - 1) * Wsᴴ = T.B0 * T.B0ᴴ - 1 := by
        rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one, ← hWs_eq, hWs_r]
      have h2 : Matrix.trace (M * ((T.B0ᴴ * T.B0 - 1) * T.γB)) =
          ((1 / (1 + x) : ℝ) : ℂ) * Matrix.trace (T.Bminus * T.Bminusᴴ * (T.B0 * T.B0ᴴ - 1) * T.γB) := by
        have hWsh_γ : T.γB * Wsᴴ = Wsᴴ * T.γB := by
          have h := congr_arg Matrix.conjTranspose hWs_γ
          have hγh : T.γBᴴ = T.γB := by
            ext p q; simp only [γB, Matrix.conjTranspose_apply, Matrix.diagonal_apply]
            split_ifs with h1 h2 h2
            · rw [h1]; simp
            · exact absurd h1.symm h2
            · exact absurd h2.symm h1
            · simp
          simpa [Matrix.conjTranspose_mul, hγh] using h
        have hstep := trace_csmul_conj_comm ((1 / (1 + x) : ℝ) : ℂ) Ws (T.Bminus * T.Bminusᴴ) (T.B0ᴴ * T.B0 - 1) T.γB hWsh_γ
        rw [h1] at hstep
        exact hstep
      rw [h2]
      have h3 : Matrix.trace (T.Bminus * T.Bminusᴴ * (T.B0 * T.B0ᴴ - 1) * T.γB) =
          (x : ℂ) * (Matrix.trace (T.Rᴴ * T.R * T.γB) - Matrix.trace (T.Bminusᴴ * T.Bminus * T.γB)) := by
        have hγB_Bminus : T.γB * T.Bminus = (x : ℂ) • (T.Bminus * T.γB) := by
          rw [hBminus_γ, smul_smul]
          have : (x : ℂ) * ((x⁻¹ : ℝ) : ℂ) = 1 := by exact_mod_cast mul_inv_cancel₀ (ne_of_gt hx_pos)
          rw [this, one_smul]
        calc Matrix.trace (T.Bminus * T.Bminusᴴ * (T.B0 * T.B0ᴴ - 1) * T.γB)
            = Matrix.trace (T.Bminusᴴ * (T.B0 * T.B0ᴴ - 1) * (T.γB * T.Bminus)) := by
                rw [Matrix.mul_assoc T.Bminus, Matrix.mul_assoc T.Bminus, Matrix.trace_mul_comm]; simp only [Matrix.mul_assoc]
          _ = (x : ℂ) * Matrix.trace (T.Bminusᴴ * (T.B0 * T.B0ᴴ - 1) * T.Bminus * T.γB) := by
                rw [hγB_Bminus, Matrix.mul_smul, Matrix.trace_smul, smul_eq_mul]; simp only [Matrix.mul_assoc]
          _ = (x : ℂ) * (Matrix.trace (T.Rᴴ * T.R * T.γB) - Matrix.trace (T.Bminusᴴ * T.Bminus * T.γB)) := by
                congr 1
                have hR : T.Bminusᴴ * (T.B0 * T.B0ᴴ - 1) * T.Bminus = T.Rᴴ * T.R - T.Bminusᴴ * T.Bminus := by
                  dsimp [R]; simp only [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose,
                    Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_one, Matrix.mul_assoc]
                rw [hR, Matrix.sub_mul, Matrix.trace_sub]
      rw [h3, ← mul_assoc]
      congr 1; push_cast; ring
    rw [htr_id] at hbd
    have hre : -(((x / (1 + x) : ℝ) : ℂ) * (Matrix.trace (T.Rᴴ * T.R * T.γB) - Matrix.trace (T.Bminusᴴ * T.Bminus * T.γB))).re ≤ δ := by
      calc -(((x / (1 + x) : ℝ) : ℂ) * _).re
          = (-(((x / (1 + x) : ℝ) : ℂ) * _)).re := by simp
        _ ≤ ‖-(((x / (1 + x) : ℝ) : ℂ) * _)‖ := Complex.re_le_norm _
        _ = ‖((x / (1 + x) : ℝ) : ℂ) * _‖ := norm_neg _
        _ ≤ δ := hbd
    simp only [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, Complex.sub_re, zero_mul, sub_zero] at hre
    change -((x / (1 + x)) * (T.τ (T.Rᴴ * T.R) - T.τ (T.Bminusᴴ * T.Bminus))) ≤ δ at hre
    have hpos_frac : 0 < x / (1 + x) := div_pos hx_pos h1x
    have hmul := mul_le_mul_of_nonneg_left hre (le_of_lt (inv_pos.mpr hpos_frac))
    have hcancel : (x / (1 + x))⁻¹ * (x / (1 + x)) = 1 := inv_mul_cancel₀ (ne_of_gt hpos_frac)
    have hinv : (x / (1 + x))⁻¹ = x⁻¹ * (1 + x) := by field_simp [ne_of_gt hx_pos, ne_of_gt h1x]
    rw [hinv] at hmul
    have hlhs : x⁻¹ * (1 + x) * -(x / (1 + x) * (T.τ (T.Rᴴ * T.R) - T.τ (T.Bminusᴴ * T.Bminus))) =
        T.τ (T.Bminusᴴ * T.Bminus) - T.τ (T.Rᴴ * T.R) := by
      field_simp [ne_of_gt hx_pos, ne_of_gt h1x]; ring
    linarith
  -- === Contraction 3: W₃ = E₁₀ ⊗ ((1 / (1 + √x)) • Rᴴ) ⇒ τ(Rᴴ R) ≤ ((1+√x)(1+x)/√x) * δ ===
  have hstep3 : T.τ (T.Rᴴ * T.R) ≤ ((1 + Real.sqrt x) * (1 + x) / Real.sqrt x) * δ := by
    let M3 : Matrix (Fin s) (Fin s) ℂ := ((1 / (1 + Real.sqrt x) : ℝ) : ℂ) • T.Rᴴ
    have hM3_op : OpNormLe M3 1 := by
      have h := opNormLe_smul T.Rᴴ (1 / (1 + Real.sqrt x)) (1 + Real.sqrt x) T.R_conjTranspose_opNormLe
      have hval : |1 / (1 + Real.sqrt x)| * (1 + Real.sqrt x) = 1 := by
        rw [abs_of_pos (by positivity), one_div_mul_cancel (by positivity)]
      rw [hval] at h; exact h
    have hM3h_op : OpNormLe M3ᴴ 1 := by
      have hM3h : M3ᴴ = ((1 / (1 + Real.sqrt x) : ℝ) : ℂ) • T.R := by
        dsimp [M3]; simp [Matrix.conjTranspose_smul]
      rw [hM3h]
      have h := opNormLe_smul T.R (1 / (1 + Real.sqrt x)) (1 + Real.sqrt x) T.R_opNormLe
      have hval : |1 / (1 + Real.sqrt x)| * (1 + Real.sqrt x) = 1 := by
        rw [abs_of_pos (by positivity), one_div_mul_cancel (by positivity)]
      rw [hval] at h; exact h
    let W3 : Matrix (Fin 3 × Fin s) (Fin 3 × Fin s) ℂ :=
      Matrix.of fun ⟨a, p⟩ ⟨b, q⟩ => if a = (1 : Fin 3) ∧ b = (0 : Fin 3) then M3 p q else 0
    have hW3_op : OpNormLe W3 1 := by
      refine ⟨by norm_num, fun v => ?_⟩
      rw [one_pow, one_mul, Fintype.sum_prod_type, Fintype.sum_prod_type]
      rw [Finset.sum_eq_single (1 : Fin 3)]
      · have hvec : ∀ p, (W3 *ᵥ v) (1, p) = (M3 *ᵥ fun q => v (0, q)) p := by
          intro p; simp only [Matrix.mulVec, dotProduct, W3, Matrix.of_apply, Fintype.sum_prod_type]
          rw [Finset.sum_eq_single (0 : Fin 3)]
          · simp
          · intro b _ hb; apply Finset.sum_eq_zero; intro q _; simp [hb]
          · intro h; exact absurd (Finset.mem_univ _) h
        simp only [hvec]
        calc ∑ p, Complex.normSq ((M3 *ᵥ fun q => v (0, q)) p)
            ≤ 1 ^ 2 * ∑ q, Complex.normSq (v (0, q)) := hM3_op.2 _
          _ = ∑ q, Complex.normSq (v (0, q)) := by ring
          _ ≤ ∑ a : Fin 3, ∑ q, Complex.normSq (v (a, q)) :=
              Finset.single_le_sum (fun a _ => Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _) (Finset.mem_univ (0 : Fin 3))
      · intro a _ ha
        apply Finset.sum_eq_zero; intro p _
        have : (W3 *ᵥ v) (a, p) = 0 := by
          simp only [Matrix.mulVec, dotProduct, W3, Matrix.of_apply]
          apply Finset.sum_eq_zero; intro ⟨b, q⟩ _; simp [ha]
        simp [this]
      · intro h; exact absurd (Finset.mem_univ _) h
    have hW3h_op : OpNormLe W3ᴴ 1 := by
      refine ⟨by norm_num, fun v => ?_⟩
      rw [one_pow, one_mul, Fintype.sum_prod_type, Fintype.sum_prod_type]
      rw [Finset.sum_eq_single (0 : Fin 3)]
      · have hvec : ∀ p, (W3ᴴ *ᵥ v) (0, p) = (M3ᴴ *ᵥ fun q => v (1, q)) p := by
          intro p; simp only [Matrix.mulVec, dotProduct, W3, Matrix.conjTranspose_apply, Matrix.of_apply, Fintype.sum_prod_type]
          rw [Finset.sum_eq_single (1 : Fin 3)]
          · simp
          · intro b _ hb; apply Finset.sum_eq_zero; intro q _; simp [hb]
          · intro h; exact absurd (Finset.mem_univ _) h
        simp only [hvec]
        calc ∑ p, Complex.normSq ((M3ᴴ *ᵥ fun q => v (1, q)) p)
            ≤ 1 ^ 2 * ∑ q, Complex.normSq (v (1, q)) := hM3h_op.2 _
          _ = ∑ q, Complex.normSq (v (1, q)) := by ring
          _ ≤ ∑ a : Fin 3, ∑ q, Complex.normSq (v (a, q)) :=
              Finset.single_le_sum (fun a _ => Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _) (Finset.mem_univ (1 : Fin 3))
      · intro a _ ha
        apply Finset.sum_eq_zero; intro p _
        have : (W3ᴴ *ᵥ v) (a, p) = 0 := by
          simp only [Matrix.mulVec, dotProduct, W3, Matrix.conjTranspose_apply, Matrix.of_apply]
          apply Finset.sum_eq_zero; intro ⟨b, q⟩ _; simp [ha]
        simp [this]
      · intro h; exact absurd (Finset.mem_univ _) h
    have hbd := T.trace_defect_le W3 hW3_op hW3h_op
    -- Compute Tr(W₃ * (Γ_B^{1/2} (Vᴴ V - I) Γ_B^{1/2})) = (√x / ((1+√x)(1+x))) * Tr(Rᴴ R γ_B)!
    have htr3 : Matrix.trace (W3 * (T.sqrtΓB * (T.Vᴴ * T.V - 1) * T.sqrtΓB)) =
        ((Real.sqrt x / ((1 + Real.sqrt x) * (1 + x)) : ℝ) : ℂ) * Matrix.trace (T.Rᴴ * T.R * T.γB) := by
      have hD01 : ∀ p q, (T.Vᴴ * T.V - 1) (0, p) (1, q) = ((1 / (1 + x) : ℝ) : ℂ) * T.R p q := by
        intro p q
        have h := congr_fun (congr_fun hR0m p) q
        simp only [Matrix.smul_apply, Matrix.of_apply, smul_eq_mul] at h
        have h1x_ne : (1 : ℂ) + (x : ℂ) ≠ 0 := by exact_mod_cast ne_of_gt h1x
        rw [← h]; push_cast; field_simp [h1x_ne]
      have hR_sqrt : ∀ p q, (Real.sqrt (T.γ p) : ℂ) * T.R p q = (Real.sqrt x : ℂ) * (T.R p q * (Real.sqrt (T.γ q) : ℂ)) := by
        intro p q
        by_cases h0 : T.R p q = 0
        · simp [h0]
        · rw [T.R_shift p q h0, Real.sqrt_mul (le_of_lt hx_pos)]; push_cast; ring
      have hdiagL3 : ∀ (b : Fin 3) (q p : Fin s),
          (T.sqrtΓB * (T.Vᴴ * T.V - 1) * T.sqrtΓB) (b, q) (1, p) =
          (Real.sqrt (T.γ q) : ℂ) * (T.Vᴴ * T.V - 1) (b, q) (1, p) * (Real.sqrt (T.γ p) : ℂ) := by
        intro b q p; dsimp [sqrtΓB]; rw [Matrix.mul_diagonal, Matrix.diagonal_mul]; rfl
      have hdiagR3 : ∀ (q p : Fin s), (T.Rᴴ * T.R * T.γB) q p = (T.Rᴴ * T.R) q p * (T.γ p : ℂ) := by
        intro q p; dsimp [γB]; rw [Matrix.mul_diagonal]
      rw [Matrix.trace, Fintype.sum_prod_type]
      rw [Finset.sum_eq_single (1 : Fin 3)]
      · have hinner : ∀ p : Fin s,
            Matrix.diag (W3 * (T.sqrtΓB * (T.Vᴴ * T.V - 1) * T.sqrtΓB)) (1, p) =
            ∑ q : Fin s, M3 p q * ((Real.sqrt (T.γ q) : ℂ) * (T.Vᴴ * T.V - 1) (0, q) (1, p) * (Real.sqrt (T.γ p) : ℂ)) := by
          intro p
          rw [Matrix.diag, Matrix.mul_apply, Fintype.sum_prod_type]
          rw [Finset.sum_eq_single (0 : Fin 3)]
          · apply Finset.sum_congr rfl; intro q _
            simp only [W3, Matrix.of_apply, and_self, ↓reduceIte, hdiagL3]
          · intro b _ hb; apply Finset.sum_eq_zero; intro q _; simp [W3, hb]
          · intro h; exact absurd (Finset.mem_univ _) h
        rw [Finset.sum_congr rfl (fun p _ => hinner p)]
        simp only [hD01, M3, Matrix.smul_apply, smul_eq_mul, Matrix.trace, Matrix.diag]
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl; intro p _
        rw [hdiagR3, Matrix.mul_apply, Finset.sum_mul, Finset.mul_sum]
        apply Finset.sum_congr rfl; intro q _
        have hsq : (Real.sqrt (T.γ p) : ℂ) * (Real.sqrt (T.γ p) : ℂ) = (T.γ p : ℂ) := by
          exact_mod_cast Real.mul_self_sqrt (le_of_lt (T.hγ_pos p))
        have hRsq := hR_sqrt q p
        calc ((1 / (1 + Real.sqrt x) : ℝ) : ℂ) * T.Rᴴ p q *
              ((Real.sqrt (T.γ q) : ℂ) * (((1 / (1 + x) : ℝ) : ℂ) * T.R q p) * (Real.sqrt (T.γ p) : ℂ))
            = ((1 / (1 + Real.sqrt x) : ℝ) : ℂ) * ((1 / (1 + x) : ℝ) : ℂ) * T.Rᴴ p q *
              ((Real.sqrt (T.γ q) : ℂ) * T.R q p) * (Real.sqrt (T.γ p) : ℂ) := by ring
          _ = ((1 / (1 + Real.sqrt x) : ℝ) : ℂ) * ((1 / (1 + x) : ℝ) : ℂ) * T.Rᴴ p q *
              ((Real.sqrt x : ℂ) * (T.R q p * (Real.sqrt (T.γ p) : ℂ))) * (Real.sqrt (T.γ p) : ℂ) := by rw [hRsq]
          _ = ((1 / (1 + Real.sqrt x) : ℝ) : ℂ) * ((1 / (1 + x) : ℝ) : ℂ) * (Real.sqrt x : ℂ) *
              (T.Rᴴ p q * T.R q p) * ((Real.sqrt (T.γ p) : ℂ) * (Real.sqrt (T.γ p) : ℂ)) := by ring
          _ = ((Real.sqrt x / ((1 + Real.sqrt x) * (1 + x)) : ℝ) : ℂ) * (T.Rᴴ p q * T.R q p * (T.γ p : ℂ)) := by
              have hden : ((1 / (1 + Real.sqrt x) : ℝ) : ℂ) * ((1 / (1 + x) : ℝ) : ℂ) * (Real.sqrt x : ℂ) =
                  ((Real.sqrt x / ((1 + Real.sqrt x) * (1 + x)) : ℝ) : ℂ) := by
                have h1 : (1 / (1 + Real.sqrt x)) * (1 / (1 + x)) * Real.sqrt x =
                    Real.sqrt x / ((1 + Real.sqrt x) * (1 + x)) := by
                  field_simp [ne_of_gt h1x, ne_of_gt (by positivity : 0 < 1 + Real.sqrt x)]
                exact_mod_cast h1
              rw [hsq, hden]; ring
      · intro a _ ha
        apply Finset.sum_eq_zero; intro p _
        rw [Matrix.diag, Matrix.mul_apply, Fintype.sum_prod_type]
        apply Finset.sum_eq_zero; intro b _
        apply Finset.sum_eq_zero; intro q _
        simp [W3, ha]
      · intro h; exact absurd (Finset.mem_univ _) h
    rw [htr3] at hbd
    have hre : (((Real.sqrt x / ((1 + Real.sqrt x) * (1 + x)) : ℝ) : ℂ) * Matrix.trace (T.Rᴴ * T.R * T.γB)).re ≤ δ :=
      le_trans (Complex.re_le_norm _) hbd
    simp only [Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero] at hre
    change (Real.sqrt x / ((1 + Real.sqrt x) * (1 + x))) * T.τ (T.Rᴴ * T.R) ≤ δ at hre
    have hpos_f : 0 < Real.sqrt x / ((1 + Real.sqrt x) * (1 + x)) := by positivity
    have hmul := mul_le_mul_of_nonneg_left hre (le_of_lt (inv_pos.mpr hpos_f))
    have hinv : (Real.sqrt x / ((1 + Real.sqrt x) * (1 + x)))⁻¹ = (1 + Real.sqrt x) * (1 + x) / Real.sqrt x := by
      field_simp [ne_of_gt hsx_pos, ne_of_gt h1x, ne_of_gt (by positivity : 0 < 1 + Real.sqrt x)]
    rw [hinv] at hmul
    have hlhs : (1 + Real.sqrt x) * (1 + x) / Real.sqrt x *
        (Real.sqrt x / ((1 + Real.sqrt x) * (1 + x)) * T.τ (T.Rᴴ * T.R)) = T.τ (T.Rᴴ * T.R) := by
      field_simp [ne_of_gt hsx_pos, ne_of_gt h1x, ne_of_gt (by positivity : 0 < 1 + Real.sqrt x)]
    linarith
  -- === Combine all 3 bounds: 1 ≤ C_LS(x) * δ = 6 * C_LS(x) * √ℓ_Choi ===
  have hcoeff_sum : 1 + x⁻¹ * (1 + x) + (1 + Real.sqrt x) * (1 + x) / Real.sqrt x = C_LS x := by
    dsimp [C_LS]
    have hsx : Real.sqrt x * Real.sqrt x = x := Real.mul_self_sqrt (le_of_lt hx_pos)
    field_simp [ne_of_gt hx_pos, ne_of_gt hsx_pos]
    linear_combination (-x) * hsx
  have h1_le : 1 ≤ C_LS x * δ := by
    have hsum : 1 ≤ (1 + x⁻¹ * (1 + x) + (1 + Real.sqrt x) * (1 + x) / Real.sqrt x) * δ := by
      linarith [hstep1, hstep2, hstep3]
    rwa [hcoeff_sum] at hsum
  have hC_pos : 0 < C_LS x := by dsimp [C_LS]; positivity
  have hsq : 1 ≤ (C_LS x * δ) ^ 2 := by nlinarith
  have hδ_sq : (C_LS x * δ) ^ 2 = 36 * (C_LS x) ^ 2 * T.leakage := by
    dsimp [δ]; rw [mul_pow, mul_pow, Real.sq_sqrt T.leakage_nonneg]; ring
  rw [hδ_sq] at hsq
  rw [div_le_iff₀ (by positivity)]
  linarith

/-- **Corollary (Paper III, Theorem F.8 at `H_S = 0`, Eq. F.26):**
    At the degenerate point `Ω = 0` (`x = 1`), every finite-Gibbs-bath thermal operation
    (of **ANY** finite bath dimension `s ≥ 1`) satisfies `ℓ_Choi ≥ 1 / 1764`. -/
theorem thermal_floor_degenerate (T : ThermalOp s 1) :
    (1 / 1764 : ℝ) ≤ T.leakage := by
  have h := T.thermal_leakage_floor
  rwa [floor_denom_one] at h

/-! ### Part 4: Lemma F.5 — Exact Choi-Matrix Leakage Bridge -/

/-- The induced thermal channel `Ψ(A) = Tr_B[U (A ⊗ γ_B) Uᴴ]` on `M₃(ℂ)`. -/
noncomputable def channel (A : Matrix (Fin 3) (Fin 3) ℂ) : Matrix (Fin 3) (Fin 3) ℂ :=
  Matrix.of fun i j =>
    ∑ p : Fin s,
      (T.U * (Matrix.of fun (u v : Fin 3 × Fin s) => A u.1 v.1 * T.γB u.2 v.2) * T.Uᴴ) (i, p) (j, p)

/-- The normalized Choi matrix `J_Ψ` with entry `((i, k), (j, l)) ↦ (1/3) ⟨i|Ψ(E_{kl})|j⟩`. -/
noncomputable def choiMatrix : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ :=
  Matrix.of fun ⟨i, k⟩ ⟨j, l⟩ => ((1 / 3 : ℝ) : ℂ) * T.channel (E3 k l) i j

private lemma P_x_isHermitian : (P_x x)ᴴ = P_x x := by
  ext a b
  simp only [P_x, Matrix.sum_apply, Matrix.conjTranspose_apply, Matrix.vecMulVec_apply,
    Pi.star_apply, star_sum, star_mul, star_star]

private lemma P_x_mul_self (hx : 0 < x) : P_x x * P_x x = P_x x := by
  have h1x : 0 < 1 + x := by linarith
  have h_ortho : ∀ σ τ : Fin 3,
      ∑ c : Fin 3 × Fin 3, star (v_ls x σ c) * v_ls x τ c = if σ = τ then 1 else 0 := by
    intro σ τ
    fin_cases σ <;> fin_cases τ <;>
      simp [v_ls, Fintype.sum_prod_type, Fin.sum_univ_three]
    · have h1 : (Real.sqrt (1 + x))⁻¹ * (Real.sqrt (1 + x))⁻¹ +
          (Real.sqrt x / Real.sqrt (1 + x)) * (Real.sqrt x / Real.sqrt (1 + x)) = 1 := by
        rw [← mul_inv, Real.mul_self_sqrt (le_of_lt h1x), div_mul_div_comm,
            Real.mul_self_sqrt (le_of_lt hx), Real.mul_self_sqrt (le_of_lt h1x)]
        field_simp [ne_of_gt h1x]
      exact_mod_cast h1
    · have h2 : (Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹ + (Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹ = 1 := by
        rw [← mul_inv, Real.mul_self_sqrt (by norm_num)]; norm_num
      exact_mod_cast h2
    · have h2 : (Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹ + (Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹ = 1 := by
        rw [← mul_inv, Real.mul_self_sqrt (by norm_num)]; norm_num
      exact_mod_cast h2
  ext a b
  simp only [P_x, Matrix.mul_apply, Matrix.sum_apply, Matrix.vecMulVec_apply, Pi.star_apply,
    Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl; intro σ _
  have hinner : ∑ c : Fin 3 × Fin 3, ∑ i : Fin 3,
      v_ls x i a * star (v_ls x i c) * (v_ls x σ c * star (v_ls x σ b)) =
      ∑ i : Fin 3, v_ls x i a * (∑ c : Fin 3 × Fin 3, star (v_ls x i c) * v_ls x σ c) * star (v_ls x σ b) := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl; intro i _
    rw [Finset.mul_sum, Finset.sum_mul]
    apply Finset.sum_congr rfl; intro c _
    ring
  rw [hinner]
  simp only [h_ortho, mul_ite, mul_one, mul_zero, ite_mul, zero_mul, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]

private lemma V_eq_P_x_mulVec (p q : Fin s) (i k : Fin 3) :
    T.V (i, p) (k, q) = (P_x x *ᵥ fun a : Fin 3 × Fin 3 => T.U (a.1, p) (a.2, q)) (i, k) := by
  have h1x : 0 < 1 + x := by linarith [T.hx_pos]
  have hx_pos := T.hx_pos
  have hs1x_ne : Real.sqrt (1 + x) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr h1x)
  have hsq1x : ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ * ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ = ((1 + x : ℝ) : ℂ)⁻¹ := by
    have : (Real.sqrt (1 + x))⁻¹ * (Real.sqrt (1 + x))⁻¹ = (1 + x)⁻¹ := by
      rw [← mul_inv, Real.mul_self_sqrt (le_of_lt h1x)]
    exact_mod_cast this
  have hsq2 : ((Real.sqrt 2 : ℝ) : ℂ)⁻¹ * ((Real.sqrt 2 : ℝ) : ℂ)⁻¹ = (1 / 2 : ℂ) := by
    have h1 : (Real.sqrt 2)⁻¹ * (Real.sqrt 2)⁻¹ = (2 : ℝ)⁻¹ := by
      rw [← mul_inv, Real.mul_self_sqrt (by norm_num)]
    have h2 : ((Real.sqrt 2 : ℝ) : ℂ)⁻¹ * ((Real.sqrt 2 : ℝ) : ℂ)⁻¹ = ((2 : ℝ) : ℂ)⁻¹ := by
      exact_mod_cast h1
    simpa [one_div] using h2
  have hc1 : ((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) * (((Real.sqrt ((1 + x) / x) : ℝ) : ℂ) / 2) = (1 / 2 : ℂ) := by
    have h1 : Real.sqrt (x / (1 + x)) * (Real.sqrt ((1 + x) / x) / 2) = (2 : ℝ)⁻¹ := by
      rw [mul_div_assoc', ← Real.sqrt_mul (div_nonneg (le_of_lt hx_pos) (le_of_lt h1x))]
      have : x / (1 + x) * ((1 + x) / x) = 1 := by field_simp [ne_of_gt hx_pos, ne_of_gt h1x]
      rw [this, Real.sqrt_one, one_div]
    have h2 : ((Real.sqrt (x / (1 + x)) : ℝ) : ℂ) * (((Real.sqrt ((1 + x) / x) : ℝ) : ℂ) / 2) = ((2 : ℝ) : ℂ)⁻¹ := by
      exact_mod_cast h1
    simpa [one_div] using h2
  have hc2 : ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ * (((Real.sqrt (1 + x) : ℝ) : ℂ) / 2) = (1 / 2 : ℂ) := by
    have h1 : (Real.sqrt (1 + x))⁻¹ * (Real.sqrt (1 + x) / 2) = (2 : ℝ)⁻¹ := by
      field_simp [hs1x_ne]
    have h2 : ((Real.sqrt (1 + x) : ℝ) : ℂ)⁻¹ * (((Real.sqrt (1 + x) : ℝ) : ℂ) / 2) = ((2 : ℝ) : ℂ)⁻¹ := by
      exact_mod_cast h1
    simpa [one_div] using h2
  have hsx_sq : ((Real.sqrt x : ℝ) : ℂ) * ((Real.sqrt x : ℝ) : ℂ) = (x : ℂ) := by
    exact_mod_cast Real.mul_self_sqrt (le_of_lt hx_pos)
  fin_cases i <;> fin_cases k <;>
    simp only [V, K_ls, B0, Bplus, Bminus, Ublock, E3, P_x, v_ls, Matrix.mulVec, dotProduct,
      Matrix.of_apply, Matrix.smul_apply, Matrix.sub_apply, Matrix.add_apply, Matrix.sum_apply,
      Matrix.vecMulVec_apply, Pi.star_apply, smul_eq_mul, Fintype.sum_prod_type,
      Fin.sum_univ_three, Fin.isValue, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk,
      Fin.reduceEq, and_self, and_false, false_and, or_self, or_true, or_false,
      true_or, false_or, ↓reduceIte, zero_mul, mul_zero, add_zero, zero_add, sub_zero, zero_sub,
      one_mul, mul_one, star_zero, star_neg, Complex.star_def, map_zero, map_neg, map_inv₀, map_div₀,
      Complex.conj_ofReal, Complex.ofReal_div, Complex.ofReal_one, Complex.ofReal_inv,
      Complex.ofReal_ofNat, one_div]
  · ring
  · linear_combination (T.U (0, p) (1, q) + T.U (1, p) (2, q)) * (hc2 - hsq2)
  · linear_combination (T.U (1, p) (0, q) + T.U (2, p) (1, q)) * (hc1 - hsq2)
  · linear_combination (T.U (0, p) (1, q) + T.U (1, p) (2, q)) * (hc2 - hsq2)
  · linear_combination (T.U (1, p) (0, q) + T.U (2, p) (1, q)) * (hc1 - hsq2)
  · ring

private lemma choiMatrix_eq_sum_outer (a b : Fin 3 × Fin 3) :
    T.choiMatrix a b =
      ((1 / 3 : ℝ) : ℂ) * ∑ p : Fin s, ∑ q : Fin s,
        (T.U (a.1, p) (a.2, q) * (Real.sqrt (T.γ q) : ℂ)) *
        star (T.U (b.1, p) (b.2, q) * (Real.sqrt (T.γ q) : ℂ)) := by
  rcases a with ⟨i, k⟩
  rcases b with ⟨j, l⟩
  simp only [choiMatrix, channel, Matrix.of_apply]
  congr 1
  apply Finset.sum_congr rfl; intro p _
  simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Fintype.sum_prod_type, Matrix.of_apply,
    E3, γB, Matrix.diagonal_apply]
  trans (∑ q : Fin s, T.U (i, p) (k, q) * (T.γ q : ℂ) * star (T.U (j, p) (l, q)))
  · rw [Finset.sum_eq_single l]
    · apply Finset.sum_congr rfl; intro q _
      rw [Finset.sum_eq_single k]
      · rw [Finset.sum_eq_single q]
        · simp
        · intro r _ hr; simp [hr]
        · intro h; exact absurd (Finset.mem_univ _) h
      · intro c _ hc; apply Finset.sum_eq_zero; intro r _; simp [hc]
      · intro h; exact absurd (Finset.mem_univ _) h
    · intro d _ hd; apply Finset.sum_eq_zero; intro q _
      have h0 : (∑ c : Fin 3, ∑ r : Fin s,
          T.U (i, p) (c, r) * ((if c = k ∧ d = l then (1 : ℂ) else 0) * if r = q then (T.γ r : ℂ) else 0)) = 0 := by
        apply Finset.sum_eq_zero; intro c _; apply Finset.sum_eq_zero; intro r _; simp [hd]
      rw [h0, zero_mul]
    · intro h; exact absurd (Finset.mem_univ _) h
  · apply Finset.sum_congr rfl; intro q _
    have hsq : (Real.sqrt (T.γ q) : ℂ) * (Real.sqrt (T.γ q) : ℂ) = (T.γ q : ℂ) := by
      exact_mod_cast Real.mul_self_sqrt (le_of_lt (T.hγ_pos q))
    simp only [star_mul, Complex.star_def, Complex.conj_ofReal]
    linear_combination T.U (i, p) (k, q) * (starRingEnd ℂ) (T.U (j, p) (l, q)) * hsq.symm

/-- **Lemma F.5 (Paper III, Appendix F.1):**
    The Hilbert–Schmidt Stinespring defect `T.leakage = (1/3) ‖(U - V) Γ_B^{1/2}‖_F²`
    equals the exact Choi-support leakage `Tr[(I - P_x) J_Ψ]` of the induced thermal channel `Ψ`. -/
theorem leakage_eq_choi_leakage :
    T.leakage = (Matrix.trace ((1 - P_x x) * T.choiMatrix)).re := by
  set Q : Matrix (Fin 3 × Fin 3) (Fin 3 × Fin 3) ℂ := 1 - P_x x
  have hQ_herm : Qᴴ = Q := by
    dsimp [Q]; rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_one, P_x_isHermitian]
  have hQ_idem : Q * Q = Q := by
    dsimp [Q]
    rw [Matrix.sub_mul, Matrix.one_mul, Matrix.mul_sub, Matrix.mul_one, P_x_mul_self T.hx_pos]
    abel
  let M : Fin s → Fin s → (Fin 3 × Fin 3) → ℂ :=
    fun p q a => T.U (a.1, p) (a.2, q) * (Real.sqrt (T.γ q) : ℂ)
  -- For each (p, q), ∑ a, normSq ((Q *ᵥ M p q) a) = ∑ a b, Q a b * (M p q b * star (M p q a))
  have hpt : ∀ p q : Fin s,
      ((∑ a : Fin 3 × Fin 3, Complex.normSq ((Q *ᵥ M p q) a) : ℝ) : ℂ) =
      ∑ a : Fin 3 × Fin 3, ∑ b : Fin 3 × Fin 3, Q a b * (M p q b * star (M p q a)) := by
    intro p q
    have h1 : ((∑ a : Fin 3 × Fin 3, Complex.normSq ((Q *ᵥ M p q) a) : ℝ) : ℂ) =
        dotProduct (star (Q *ᵥ M p q)) (Q *ᵥ M p q) := by
      simp only [dotProduct, Pi.star_apply, Complex.ofReal_sum]
      apply Finset.sum_congr rfl; intro a _; rw [mul_comm]; exact (Complex.mul_conj _).symm
    have hstar : star (Q *ᵥ M p q) = star (M p q) ᵥ* Qᴴ := by
      ext a; simp [Matrix.vecMul, Matrix.mulVec, dotProduct, Matrix.conjTranspose_apply, mul_comm]
    rw [h1, hstar, Matrix.dotProduct_mulVec, Matrix.vecMul_vecMul, hQ_herm, hQ_idem]
    simp only [Matrix.vecMul, dotProduct, Pi.star_apply, Finset.sum_mul]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl; intro a _
    apply Finset.sum_congr rfl; intro b _
    ring
  -- Express frobSq ((T.U - T.V) * T.sqrtΓB) in terms of Q *ᵥ M p q:
  have hUV : ∀ (p q : Fin s) (i k : Fin 3),
      ((T.U - T.V) * T.sqrtΓB) (i, p) (k, q) = (Q *ᵥ M p q) (i, k) := by
    intro p q i k
    have hmul : ((T.U - T.V) * T.sqrtΓB) (i, p) (k, q) =
        (T.U (i, p) (k, q) - T.V (i, p) (k, q)) * (Real.sqrt (T.γ q) : ℂ) := by
      dsimp [sqrtΓB]; rw [Matrix.mul_diagonal]; rfl
    rw [hmul, T.V_eq_P_x_mulVec p q i k]
    dsimp [Q, M]
    rw [Matrix.sub_mulVec, Matrix.one_mulVec, Pi.sub_apply]
    simp only [Matrix.mulVec, dotProduct]
    rw [sub_mul, Finset.sum_mul]
    congr 1
    apply Finset.sum_congr rfl; intro a _; ring
  have hswap : ∀ f : Fin s → Fin s → (Fin 3 × Fin 3) → (Fin 3 × Fin 3) → ℂ,
      (∑ p : Fin s, ∑ q : Fin s, ∑ a : Fin 3 × Fin 3, ∑ b : Fin 3 × Fin 3, f p q a b) =
      ∑ a : Fin 3 × Fin 3, ∑ b : Fin 3 × Fin 3, ∑ p : Fin s, ∑ q : Fin s, f p q a b := by
    intro f
    calc ∑ p, ∑ q, ∑ a, ∑ b, f p q a b
        = ∑ p, ∑ a, ∑ q, ∑ b, f p q a b := Finset.sum_congr rfl fun p _ => Finset.sum_comm
      _ = ∑ a, ∑ p, ∑ q, ∑ b, f p q a b := Finset.sum_comm
      _ = ∑ a, ∑ p, ∑ b, ∑ q, f p q a b := Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun p _ => Finset.sum_comm
      _ = ∑ a, ∑ b, ∑ p, ∑ q, f p q a b := Finset.sum_congr rfl fun a _ => Finset.sum_comm
  have hfrob : ((frobSq ((T.U - T.V) * T.sqrtΓB) : ℝ) : ℂ) =
      3 * Matrix.trace (Q * T.choiMatrix) := by
    have hreidx : frobSq ((T.U - T.V) * T.sqrtΓB) =
        ∑ p : Fin s, ∑ q : Fin s, ∑ a : Fin 3 × Fin 3, Complex.normSq ((Q *ᵥ M p q) a) := by
      dsimp [frobSq]
      simp only [Fintype.sum_prod_type, hUV]
      calc ∑ i : Fin 3, ∑ p : Fin s, ∑ k : Fin 3, ∑ q : Fin s, Complex.normSq ((Q *ᵥ M p q) (i, k))
          = ∑ i : Fin 3, ∑ p : Fin s, ∑ q : Fin s, ∑ k : Fin 3, Complex.normSq ((Q *ᵥ M p q) (i, k)) :=
            Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun p _ => Finset.sum_comm
        _ = ∑ p : Fin s, ∑ i : Fin 3, ∑ q : Fin s, ∑ k : Fin 3, Complex.normSq ((Q *ᵥ M p q) (i, k)) :=
            Finset.sum_comm
        _ = ∑ p : Fin s, ∑ q : Fin s, ∑ i : Fin 3, ∑ k : Fin 3, Complex.normSq ((Q *ᵥ M p q) (i, k)) :=
            Finset.sum_congr rfl fun p _ => Finset.sum_comm
    rw [hreidx, Complex.ofReal_sum]
    simp only [Complex.ofReal_sum, hpt]
    rw [hswap]
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, T.choiMatrix_eq_sum_outer]
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl; intro a _
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl; intro b _
    simp only [Finset.mul_sum, M]
    apply Finset.sum_congr rfl; intro p _
    apply Finset.sum_congr rfl; intro q _
    push_cast; ring
  have hre := congr_arg Complex.re hfrob
  simp only [Complex.ofReal_re, Complex.mul_re, Complex.re_ofNat, Complex.im_ofNat, zero_mul, sub_zero] at hre
  dsimp [leakage]
  linarith

/-- **Theorem F.8 (Choi-Matrix Form):**
    For ALL finite bath dimensions `s ≥ 1`, ALL `x ∈ (0, 1]`, and ALL strictly energy-conserving
    finite-Gibbs-bath thermal operations `T`, the normalized Choi matrix `T.choiMatrix` obeys
    `1 / (36 C_LS(x)²) ≤ Tr[(I - P_x) J_Ψ]`. -/
theorem choi_leakage_floor :
    1 / (36 * (C_LS x) ^ 2) ≤ (Matrix.trace ((1 - P_x x) * T.choiMatrix)).re := by
  rw [← T.leakage_eq_choi_leakage]
  exact T.thermal_leakage_floor

/-- **Theorem F.8 at `H_S = 0` (`x = 1`, Choi-Matrix Form):**
    `1 / 1764 ≤ Tr[(I - P₁) J_Ψ]` uniformly over ALL finite bath dimensions `s ≥ 1`. -/
theorem choi_leakage_floor_degenerate (T : ThermalOp s 1) :
    (1 / 1764 : ℝ) ≤ (Matrix.trace ((1 - P_x 1) * T.choiMatrix)).re := by
  rw [← T.leakage_eq_choi_leakage]
  exact T.thermal_floor_degenerate

end ThermalOp
end FiniteQuantumResources.Target3
