import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Analysis.Complex.Exponential
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Data.ZMod.Basic
import Mathlib.RingTheory.Polynomial.Cyclotomic.Basic
import Mathlib.RingTheory.RootsOfUnity.Complex
import Mathlib.Tactic

/-!
# Target 5: Paper II, Theorem C.1 (Finite-Spectrum Core) & Theorem H.5 (Odd-Prime MUB Classification)

Cross-references:
- Part 1: `papers/source/Paper_II_Verify.tex`, Appendix C (`\label{app:correlations}`),
  Theorem C.1 (`\label{m2:thm:four-coupling}`): Four-unitary moment representation (finite-spectrum core).
- Part 2: `papers/source/Paper_II_Verify.tex`, Appendix H (`\label{app:mub}`),
  Lemma H.2 (`\label{m11:res:W02}`) & Theorem H.5 (`\label{m11:res:W05}`):
  Complete exact-projection classification at odd primes.
-/

namespace FiniteQuantumResources.Target5

open Matrix Complex BigOperators

/-! ### Part 1: Paper II, Theorem C.1 — Four-Unitary Finite-Spectrum Coupling -/

/-- Normalized trace `τ(A) = (1/n) Tr(A)` on `M_n(ℂ)`. -/
noncomputable def normTrace {n : ℕ} (A : Matrix (Fin n) (Fin n) ℂ) : ℂ :=
  ((1 / (n : ℝ) : ℝ) : ℂ) * Matrix.trace A

/-- Real Cauchy–Schwarz inequality for finite complex sums:
    `‖∑ i, star (f i) * g i‖² ≤ (∑ i, normSq (f i)) * (∑ i, normSq (g i))`. -/
lemma complex_cauchy_schwarz {ι : Type*} [Fintype ι] (f g : ι → ℂ) :
    Complex.normSq (∑ i, star (f i) * g i) ≤
    (∑ i, Complex.normSq (f i)) * (∑ i, Complex.normSq (g i)) := by
  -- Use ∑_{i,j} normSq (f i * g j - f j * g i) ≥ 0, or standard quadratic discriminant:
  set A : ℝ := ∑ i, Complex.normSq (f i)
  set B : ℝ := ∑ i, Complex.normSq (g i)
  set Z : ℂ := ∑ i, star (f i) * g i
  have hA : 0 ≤ A := Finset.sum_nonneg fun i _ => Complex.normSq_nonneg _
  have hB : 0 ≤ B := Finset.sum_nonneg fun i _ => Complex.normSq_nonneg _
  by_cases hA0 : A = 0
  · have hf0 : ∀ i, f i = 0 := by
      intro i
      have hle : Complex.normSq (f i) ≤ A :=
        Finset.single_le_sum (fun j _ => Complex.normSq_nonneg (f j)) (Finset.mem_univ i)
      have h0 : Complex.normSq (f i) = 0 := le_antisymm (by linarith) (Complex.normSq_nonneg _)
      exact Complex.normSq_eq_zero.mp h0
    have hZ0 : Z = 0 := by dsimp [Z]; apply Finset.sum_eq_zero; intro i _; simp [hf0 i]
    rw [hZ0, map_zero, hA0, zero_mul]
  · have hApos : 0 < A := lt_of_le_of_ne hA (Ne.symm hA0)
    -- Expand 0 ≤ ∑ i, normSq (A • g i - Z • f i) = A² B - A normSq Z
    have hnn : 0 ≤ ∑ i : ι, Complex.normSq ((A : ℂ) * g i - Z * f i) :=
      Finset.sum_nonneg fun i _ => Complex.normSq_nonneg _
    have hexp : ∑ i : ι, Complex.normSq ((A : ℂ) * g i - Z * f i) =
        A ^ 2 * B - A * Complex.normSq Z := by
      have hpt : ∀ i : ι,
          ((Complex.normSq ((A : ℂ) * g i - Z * f i) : ℝ) : ℂ) =
          ((A ^ 2 : ℝ) : ℂ) * (Complex.normSq (g i) : ℂ) +
          (Complex.normSq Z : ℂ) * (Complex.normSq (f i) : ℂ) -
          (A : ℂ) * Z * (star (g i) * f i) -
          (A : ℂ) * star Z * (star (f i) * g i) := by
        intro i
        have h1 : ∀ z : ℂ, (Complex.normSq z : ℂ) = star z * z := fun z => by
          rw [mul_comm]; exact (Complex.mul_conj z).symm
        rw [h1, h1 (g i), h1 Z, h1 (f i)]
        simp only [star_sub, star_mul, Complex.star_def, Complex.conj_ofReal]
        push_cast; ring
      have hsum : ((∑ i : ι, Complex.normSq ((A : ℂ) * g i - Z * f i) : ℝ) : ℂ) =
          ((A ^ 2 * B - A * Complex.normSq Z : ℝ) : ℂ) := by
        rw [Complex.ofReal_sum]
        simp only [hpt, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
        have hZstar : ∑ i : ι, star (g i) * f i = star Z := by
          dsimp [Z]; rw [map_sum]
          apply Finset.sum_congr rfl; intro i _; simp [mul_comm]
        have hA1 : ∑ i : ι, (Complex.normSq (f i) : ℂ) = (A : ℂ) := by
          rw [← Complex.ofReal_sum]
        have hB1 : ∑ i : ι, (Complex.normSq (g i) : ℂ) = (B : ℂ) := by
          rw [← Complex.ofReal_sum]
        rw [hZstar, hA1, hB1]
        change ((A ^ 2 : ℝ) : ℂ) * (B : ℂ) + (Complex.normSq Z : ℂ) * (A : ℂ) -
          (A : ℂ) * Z * star Z - (A : ℂ) * star Z * Z = _
        have hZc : (Complex.normSq Z : ℂ) = star Z * Z := by
          rw [mul_comm]; exact (Complex.mul_conj Z).symm
        push_cast; rw [hZc]; ring
      exact_mod_cast hsum
    rw [hexp] at hnn
    nlinarith

/-- Helper: `Tr(Xᴴ * X)` is a nonnegative real equal to `∑ r c, normSq (X r c)`. -/
lemma trace_conjTranspose_mul_self {n : ℕ} (X : Matrix (Fin n) (Fin n) ℂ) :
    Matrix.trace (Xᴴ * X) = ((∑ r : Fin n, ∑ c : Fin n, Complex.normSq (X r c) : ℝ) : ℂ) := by
  simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Matrix.conjTranspose_apply,
    Complex.ofReal_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl; intro r _
  apply Finset.sum_congr rfl; intro c _
  rw [mul_comm]; exact Complex.mul_conj (X r c)

/-- **Paper II, Theorem C.1 (Finite-Spectrum Core / `\label{m2:thm:four-coupling}`):**
    Given ANY finite-dimensional matrix algebra `M_n(ℂ)` (`n > 0`), ANY finite orthogonal
    projection decompositions `P_j` and `Q_k` of `I_n`, unit-modulus eigenvalues `v_j, y_k`,
    and ANY unitary `W`, there exists an explicit finite scalar random-phase law on
    `Fin J × Fin K × Fin 2` with unit-modulus quadruple `(1, v_j, η, η y_k)` that:
    1. Is a valid probability distribution (`∀ ω, 0 ≤ prob ω` and `∑ ω, prob ω = 1`),
    2. Has unit-modulus phases (`∀ ω, ‖η ω‖ = 1`),
    3. Preserves BOTH relative spectral laws (`u₁* u₂ = V` and `u₃* u₄ = Y`), and
    4. Matches ALL 6 Gram overlaps of `(I, V, W, W Y)` **exactly**! -/
theorem four_unitary_finite_spectrum_coupling {n J K : ℕ} (hn : 0 < n)
    (P : Fin J → Matrix (Fin n) (Fin n) ℂ)
    (hP_herm : ∀ j, (P j)ᴴ = P j) (hP_idem : ∀ j, P j * P j = P j) (hP_sum : ∑ j, P j = 1)
    (Q : Fin K → Matrix (Fin n) (Fin n) ℂ)
    (hQ_herm : ∀ k, (Q k)ᴴ = Q k) (hQ_idem : ∀ k, Q k * Q k = Q k) (hQ_sum : ∑ k, Q k = 1)
    (v : Fin J → ℂ) (_hv : ∀ j, ‖v j‖ = 1)
    (y : Fin K → ℂ) (_hy : ∀ k, ‖y k‖ = 1)
    (W : Matrix (Fin n) (Fin n) ℂ) (hW_left : Wᴴ * W = 1) (hW_right : W * Wᴴ = 1) :
    let V := ∑ j, v j • P j
    let Y := ∑ k, y k • Q k
    ∃ (prob : Fin J × Fin K × Fin 2 → ℝ) (η : Fin J × Fin K × Fin 2 → ℂ),
      (∀ ω, 0 ≤ prob ω) ∧
      (∑ ω, prob ω = 1) ∧
      (∀ ω, ‖η ω‖ = 1) ∧
      -- Preserves relative spectral law of V = u₁* u₂:
      (∀ j : Fin J, ∑ k : Fin K, ∑ σ : Fin 2, prob (j, k, σ) = (normTrace (P j)).re) ∧
      -- Preserves relative spectral law of Y = u₃* u₄:
      (∀ k : Fin K, ∑ j : Fin J, ∑ σ : Fin 2, prob (j, k, σ) = (normTrace (Q k)).re) ∧
      -- Matches all 4 cross moments (and hence the full 4×4 Gram matrix of (1, V, W, WY)):
      (∑ ω : Fin J × Fin K × Fin 2, (prob ω : ℂ) * η ω = normTrace W) ∧
      (∑ ω : Fin J × Fin K × Fin 2, (prob ω : ℂ) * (η ω * y ω.2.1) = normTrace (W * Y)) ∧
      (∑ ω : Fin J × Fin K × Fin 2, (prob ω : ℂ) * (star (v ω.1) * η ω) = normTrace (Vᴴ * W)) ∧
      (∑ ω : Fin J × Fin K × Fin 2, (prob ω : ℂ) * (star (v ω.1) * (η ω * y ω.2.1)) = normTrace (Vᴴ * (W * Y))) := by
  intro V Y
  have hn_pos : (0 : ℝ) < (n : ℝ) := Nat.cast_pos.mpr hn
  let z : Fin J → Fin K → ℂ := fun j k => normTrace (P j * W * Q k)
  let a : Fin J → Fin K → ℝ := fun j k => (normTrace (P j * Q k)).re
  let b : Fin J → Fin K → ℝ := fun j k => (normTrace (P j * W * Q k * Wᴴ)).re
  let μ : Fin J → Fin K → ℝ := fun j k => (a j k + b j k) / 2
  -- Key identities: a j k = (1/n) ‖P_j Q_k‖_F² ≥ 0 and b j k = (1/n) ‖P_j W Q_k‖_F² ≥ 0
  have ha_eq : ∀ j k, a j k = (1 / (n : ℝ)) * ∑ r : Fin n, ∑ c : Fin n, Complex.normSq ((P j * Q k) r c) := by
    intro j k
    have htr : Matrix.trace (P j * Q k) = Matrix.trace ((P j * Q k)ᴴ * (P j * Q k)) := by
      calc Matrix.trace (P j * Q k)
          = Matrix.trace ((P j * P j) * (Q k * Q k)) := by rw [hP_idem, hQ_idem]
        _ = Matrix.trace (P j * (P j * Q k) * Q k) := by simp only [Matrix.mul_assoc]
        _ = Matrix.trace (Q k * P j * (P j * Q k)) := by rw [Matrix.trace_mul_cycle]
        _ = Matrix.trace ((Q k)ᴴ * (P j)ᴴ * (P j * Q k)) := by rw [hP_herm, hQ_herm]
        _ = Matrix.trace ((P j * Q k)ᴴ * (P j * Q k)) := by rw [Matrix.conjTranspose_mul]
    dsimp [a, normTrace]
    rw [htr, trace_conjTranspose_mul_self]
    simp [Complex.mul_re]
  have hb_eq : ∀ j k, b j k = (1 / (n : ℝ)) * ∑ r : Fin n, ∑ c : Fin n, Complex.normSq ((P j * W * Q k) r c) := by
    intro j k
    have htr : Matrix.trace (P j * W * Q k * Wᴴ) = Matrix.trace ((P j * W * Q k)ᴴ * (P j * W * Q k)) := by
      calc Matrix.trace (P j * W * Q k * Wᴴ)
          = Matrix.trace ((P j * P j) * W * (Q k * Q k) * Wᴴ) := by rw [hP_idem, hQ_idem]
        _ = Matrix.trace ((P j * (P j * W * Q k)) * Q k * Wᴴ) := by simp only [Matrix.mul_assoc]
        _ = Matrix.trace (Wᴴ * (P j * (P j * W * Q k)) * Q k) := by rw [Matrix.trace_mul_cycle]
        _ = Matrix.trace ((Wᴴ * P j) * (P j * W * Q k) * Q k) := by simp only [Matrix.mul_assoc]
        _ = Matrix.trace (Q k * (Wᴴ * P j) * (P j * W * Q k)) := by rw [Matrix.trace_mul_cycle]
        _ = Matrix.trace ((Q k)ᴴ * Wᴴ * (P j)ᴴ * (P j * W * Q k)) := by
              rw [hP_herm, hQ_herm]; simp only [Matrix.mul_assoc]
        _ = Matrix.trace ((P j * W * Q k)ᴴ * (P j * W * Q k)) := by
              simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
    dsimp [b, normTrace]
    rw [htr, trace_conjTranspose_mul_self]
    simp [Complex.mul_re]
  have ha_nn : ∀ j k, 0 ≤ a j k := fun j k => by
    rw [ha_eq]; exact mul_nonneg (by positivity) (Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _)
  have hb_nn : ∀ j k, 0 ≤ b j k := fun j k => by
    rw [hb_eq]; exact mul_nonneg (by positivity) (Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _)
  -- Cauchy–Schwarz + AM–GM: ‖z j k‖ ≤ μ j k!
  have hz_le_μ : ∀ j k, ‖z j k‖ ≤ μ j k := by
    intro j k
    have hz_ip : z j k = ((1 / (n : ℝ) : ℝ) : ℂ) *
        ∑ rc : Fin n × Fin n, star ((P j * Q k) rc.1 rc.2) * (P j * W * Q k) rc.1 rc.2 := by
      have htr : Matrix.trace (P j * W * Q k) = Matrix.trace ((P j * Q k)ᴴ * (P j * W * Q k)) := by
        calc Matrix.trace (P j * W * Q k)
            = Matrix.trace ((P j * P j) * W * (Q k * Q k)) := by rw [hP_idem, hQ_idem]
          _ = Matrix.trace (P j * (P j * W * Q k) * Q k) := by simp only [Matrix.mul_assoc]
          _ = Matrix.trace (Q k * P j * (P j * W * Q k)) := by rw [Matrix.trace_mul_cycle]
          _ = Matrix.trace ((Q k)ᴴ * (P j)ᴴ * (P j * W * Q k)) := by rw [hP_herm, hQ_herm]
          _ = Matrix.trace ((P j * Q k)ᴴ * (P j * W * Q k)) := by rw [Matrix.conjTranspose_mul]
      dsimp [z, normTrace]
      rw [htr]
      congr 1
      simp only [Matrix.trace, Matrix.diag_apply, Matrix.mul_apply, Matrix.conjTranspose_apply,
        Fintype.sum_prod_type]
      rw [Finset.sum_comm]
      rfl
    have hcs := complex_cauchy_schwarz
      (fun rc : Fin n × Fin n => (P j * Q k) rc.1 rc.2)
      (fun rc : Fin n × Fin n => (P j * W * Q k) rc.1 rc.2)
    have hns_z : Complex.normSq (z j k) ≤ a j k * b j k := by
      rw [hz_ip, map_mul, Complex.normSq_ofReal, ha_eq, hb_eq]
      simp only [Fintype.sum_prod_type] at hcs ⊢
      have h1 : (0 : ℝ) ≤ (1 / (n : ℝ)) * (1 / (n : ℝ)) := by positivity
      have h2 := mul_le_mul_of_nonneg_left hcs h1
      nlinarith
    have hamgm : ‖z j k‖ ^ 2 ≤ (μ j k) ^ 2 := by
      rw [← Complex.normSq_eq_norm_sq]
      dsimp [μ]
      nlinarith [ha_nn j k, hb_nn j k, sq_nonneg (a j k - b j k)]
    have hμ_nn : 0 ≤ μ j k := by dsimp [μ]; linarith [ha_nn j k, hb_nn j k]
    nlinarith [norm_nonneg (z j k)]
  -- Row sums and column sums of μ:
  have hrow_a : ∀ j, ∑ k : Fin K, a j k = (normTrace (P j)).re := by
    intro j
    dsimp [a, normTrace]
    rw [← Complex.re_sum, ← Finset.mul_sum, ← Matrix.trace_sum, ← Finset.mul_sum, hQ_sum, Matrix.mul_one]
  have hrow_b : ∀ j, ∑ k : Fin K, b j k = (normTrace (P j)).re := by
    intro j
    dsimp [b, normTrace]
    rw [← Complex.re_sum, ← Finset.mul_sum, ← Matrix.trace_sum, ← Finset.sum_mul, ← Finset.mul_sum,
        hQ_sum, Matrix.mul_one, Matrix.mul_assoc, hW_right, Matrix.mul_one]
  have hrow_μ : ∀ j, ∑ k : Fin K, μ j k = (normTrace (P j)).re := by
    intro j; dsimp [μ]
    rw [← Finset.sum_div, Finset.sum_add_distrib, hrow_a, hrow_b]; ring
  have hcol_a : ∀ k, ∑ j : Fin J, a j k = (normTrace (Q k)).re := by
    intro k
    dsimp [a, normTrace]
    rw [← Complex.re_sum, ← Finset.mul_sum, ← Matrix.trace_sum, ← Finset.sum_mul, hP_sum, Matrix.one_mul]
  have hcol_b : ∀ k, ∑ j : Fin J, b j k = (normTrace (Q k)).re := by
    intro k
    dsimp [b, normTrace]
    rw [← Complex.re_sum, ← Finset.mul_sum, ← Matrix.trace_sum]
    have hsum : ∑ j : Fin J, P j * W * Q k * Wᴴ = W * Q k * Wᴴ := by
      have : ∀ j, P j * W * Q k * Wᴴ = P j * (W * Q k * Wᴴ) := fun j => by simp only [Matrix.mul_assoc]
      simp only [this, ← Finset.sum_mul, hP_sum, Matrix.one_mul]
    rw [hsum, Matrix.trace_mul_comm, ← Matrix.mul_assoc, hW_left, Matrix.one_mul]
  have hcol_μ : ∀ k, ∑ j : Fin J, μ j k = (normTrace (Q k)).re := by
    intro k; dsimp [μ]
    rw [← Finset.sum_div, Finset.sum_add_distrib, hcol_a, hcol_b]; ring
  have hsum_μ : ∑ j : Fin J, ∑ k : Fin K, μ j k = 1 := by
    simp only [hrow_μ]
    dsimp [normTrace]
    rw [← Complex.re_sum, ← Finset.mul_sum, ← Matrix.trace_sum, hP_sum, Matrix.trace_one, Fintype.card_fin]
    simp [Complex.mul_re, ne_of_gt hn_pos]
  -- Define the explicit 2-sign random-phase law on Fin J × Fin K × Fin 2!
  let prob : Fin J × Fin K × Fin 2 → ℝ := fun ⟨j, k, σ⟩ =>
    if σ = 0 then (μ j k + ‖z j k‖) / 2 else (μ j k - ‖z j k‖) / 2
  let η : Fin J × Fin K × Fin 2 → ℂ := fun ⟨j, k, σ⟩ =>
    let base : ℂ := if z j k = 0 then 1 else z j k / (‖z j k‖ : ℂ)
    if σ = 0 then base else -base
  -- Key conditional expectation: ∑ σ, prob (j, k, σ) * η (j, k, σ) = z j k!
  have hcond : ∀ j k, ∑ σ : Fin 2, (prob (j, k, σ) : ℂ) * η (j, k, σ) = z j k := by
    intro j k
    rw [Fin.sum_univ_two]
    dsimp [prob, η]
    by_cases hz0 : z j k = 0
    · simp only [hz0, norm_zero, ↓reduceIte, add_zero, sub_zero, mul_one, mul_neg]
      ring
    · simp only [hz0, ↓reduceIte]
      have hnorm_ne : (‖z j k‖ : ℂ) ≠ 0 := by
        exact_mod_cast norm_ne_zero_iff.mpr hz0
      push_cast
      field_simp [hnorm_ne]
      ring
  have hprob_sum2 : ∀ j k, ∑ σ : Fin 2, prob (j, k, σ) = μ j k := by
    intro j k; rw [Fin.sum_univ_two]; dsimp [prob]; ring
  -- Cross-moment helper: for any weights α : Fin J → ℂ, β : Fin K → ℂ,
  -- ∑ ω, prob ω * (α ω.1 * η ω * β ω.2.1) = normTrace ((∑ j, α j • P j) * W * (∑ k, β k • Q k))
  have hcross : ∀ (α : Fin J → ℂ) (β : Fin K → ℂ),
      (∑ ω : Fin J × Fin K × Fin 2, (prob ω : ℂ) * (α ω.1 * (η ω * β ω.2.1))) =
      normTrace ((∑ j, α j • P j) * W * (∑ k, β k • Q k)) := by
    intro α β
    rw [Fintype.sum_prod_type]
    simp only [Fintype.sum_prod_type]
    have hstep : ∀ j k,
        (∑ σ : Fin 2, (prob (j, k, σ) : ℂ) * (α j * (η (j, k, σ) * β k))) =
        α j * β k * z j k := by
      intro j k
      calc ∑ σ : Fin 2, (prob (j, k, σ) : ℂ) * (α j * (η (j, k, σ) * β k))
          = α j * β k * ∑ σ : Fin 2, (prob (j, k, σ) : ℂ) * η (j, k, σ) := by
              rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intro σ _; ring
        _ = α j * β k * z j k := by rw [hcond]
    simp only [hstep]
    dsimp [z, normTrace]
    have hexp : (∑ j, α j • P j) * W * (∑ k, β k • Q k) =
        ∑ j : Fin J, ∑ k : Fin K, (α j * β k) • (P j * W * Q k) := by
      rw [Finset.sum_mul, Finset.sum_mul]
      apply Finset.sum_congr rfl; intro j _
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl; intro k _
      simp only [Matrix.smul_mul, Matrix.mul_smul, smul_smul, mul_comm (β k)]
    rw [hexp]
    simp only [Matrix.trace_sum, Matrix.trace_smul, smul_eq_mul, Finset.mul_sum]
    apply Finset.sum_congr rfl; intro j _
    apply Finset.sum_congr rfl; intro k _
    ring
  refine ⟨prob, η, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro ⟨j, k, σ⟩
    dsimp [prob]
    split_ifs <;> linarith [hz_le_μ j k, norm_nonneg (z j k)]
  · rw [Fintype.sum_prod_type]
    simp only [Fintype.sum_prod_type, hprob_sum2, hsum_μ]
  · intro ⟨j, k, σ⟩
    dsimp [η]
    split_ifs with h1 h2 h3
    · simp
    · rw [norm_div, Complex.norm_real, Real.norm_of_nonneg (norm_nonneg _), div_self (norm_ne_zero_iff.mpr h2)]
    · simp
    · rw [norm_neg, norm_div, Complex.norm_real, Real.norm_of_nonneg (norm_nonneg _), div_self (norm_ne_zero_iff.mpr h3)]
  · intro j; simp only [hprob_sum2, hrow_μ]
  · intro k; simp only [hprob_sum2, hcol_μ]
  · simpa [one_smul, hP_sum, hQ_sum] using hcross (fun _ => 1) (fun _ => 1)
  · simpa [one_smul, hP_sum, Y] using hcross (fun _ => 1) y
  · have hVh : Vᴴ = ∑ j, star (v j) • P j := by
      dsimp [V]
      rw [Matrix.conjTranspose_sum]
      apply Finset.sum_congr rfl; intro j _
      rw [Matrix.conjTranspose_smul, hP_herm]; rfl
    rw [hVh]
    simpa [one_smul, hQ_sum] using hcross (fun j => star (v j)) (fun _ => 1)
  · have hVh : Vᴴ = ∑ j, star (v j) • P j := by
      dsimp [V]
      rw [Matrix.conjTranspose_sum]
      apply Finset.sum_congr rfl; intro j _
      rw [Matrix.conjTranspose_smul, hP_herm]; rfl
    rw [hVh, ← Matrix.mul_assoc]
    simpa [Y] using hcross (fun j => star (v j)) y

/-! ### Part 2: Paper II, Lemma H.2 & Theorem H.5 — Odd-Prime Complete Weyl MUB Classification -/

section OddPrimeMUB

variable {p : ℕ} [hp : Fact p.Prime]

/-- Primitive `p`-th root of unity `ζ_p = exp(2πi / p)`. -/
noncomputable def zeta (p : ℕ) : ℂ :=
  Complex.exp (2 * Real.pi * Complex.I / (p : ℂ))

lemma zeta_isPrimitiveRoot : IsPrimitiveRoot (zeta p) p := by
  simpa [zeta] using Complex.isPrimitiveRoot_exp p hp.out.ne_zero

/-- Additive character `χ_p(a) = ζ_p^(a.val)` on `ZMod p`. -/
noncomputable def chi (p : ℕ) (a : ZMod p) : ℂ :=
  (zeta p) ^ a.val

lemma chi_zero : chi p 0 = 1 := by
  simp [chi]

lemma chi_add (a b : ZMod p) : chi p (a + b) = chi p a * chi p b := by
  have hp0 : 0 < p := hp.out.pos
  haveI : NeZero p := ⟨hp.out.ne_zero⟩
  dsimp [chi]
  rw [← pow_add, ZMod.val_add]
  have hpow : (zeta p) ^ p = 1 := zeta_isPrimitiveRoot.pow_eq_one
  have hmod : ∀ n : ℕ, (zeta p) ^ (n % p) = (zeta p) ^ n := by
    intro n
    conv_rhs => rw [← Nat.div_add_mod n p]
    rw [pow_add, pow_mul, hpow, one_pow, one_mul]
  exact hmod (a.val + b.val)

lemma chi_neg (a : ZMod p) : chi p (-a) = star (chi p a) := by
  have hnorm : ‖zeta p‖ = 1 := by
    dsimp [zeta]
    have hre : (2 * Real.pi * Complex.I / (p : ℂ)).re = 0 := by
      have : 2 * Real.pi * Complex.I / (p : ℂ) = ((2 * Real.pi / (p : ℝ) : ℝ) : ℂ) * Complex.I := by
        push_cast; ring
      rw [this]; simp
    rw [Complex.norm_exp, hre, Real.exp_zero]
  have hstar_z : star (zeta p) = (zeta p)⁻¹ := by
    have hmul : zeta p * star (zeta p) = 1 := by
      rw [Complex.star_def, Complex.mul_conj, Complex.normSq_eq_norm_sq, hnorm, one_pow, Complex.ofReal_one]
    exact eq_inv_of_mul_eq_one_left (by rwa [mul_comm])
  have hprod : chi p (-a) * chi p a = 1 := by
    rw [← chi_add, neg_add_cancel, chi_zero]
  have hstar_chi : star (chi p a) * chi p a = 1 := by
    dsimp [chi]; rw [map_pow, ← Complex.star_def, hstar_z, inv_pow]
    exact inv_mul_cancel₀ (pow_ne_zero _ (zeta_isPrimitiveRoot.ne_zero hp.out.ne_zero))
  have hne : chi p a ≠ 0 := pow_ne_zero _ (zeta_isPrimitiveRoot.ne_zero hp.out.ne_zero)
  exact mul_right_cancel₀ hne (hprod.trans hstar_chi.symm)

lemma chi_sub (a b : ZMod p) : chi p (a - b) = chi p a * star (chi p b) := by
  rw [sub_eq_add_neg, chi_add, chi_neg]

/-- Character orthogonality on `ZMod p`: `∑ x, χ(a * x) = p` if `a = 0`, else `0`. -/
lemma sum_chi_mul (a : ZMod p) :
    ∑ x : ZMod p, chi p (a * x) = if a = 0 then (p : ℂ) else 0 := by
  haveI : NeZero p := ⟨hp.out.ne_zero⟩
  by_cases ha : a = 0
  · subst ha; simp [chi_zero, ZMod.card]
  · rw [if_neg ha]
    -- Change of variable y = a * x (bijection since a ≠ 0 in the field ZMod p):
    have hsum_id : ∑ x : ZMod p, chi p (a * x) = ∑ y : ZMod p, chi p y := by
      refine Fintype.sum_equiv (Equiv.mulLeft₀ a ha) _ _ (fun x => rfl)
    rw [hsum_id]
    have hshift : chi p 1 * ∑ y : ZMod p, chi p y = ∑ y : ZMod p, chi p y := by
      rw [Finset.mul_sum]
      have : ∀ y : ZMod p, chi p 1 * chi p y = chi p (1 + y) := fun y => (chi_add 1 y).symm
      simp only [this]
      exact Fintype.sum_equiv (Equiv.addLeft (1 : ZMod p)) _ _ (fun y => rfl)
    have hne1 : chi p 1 ≠ 1 := by
      dsimp [chi]
      have h1val : (1 : ZMod p).val = 1 := ZMod.val_one p
      rw [h1val, pow_one]
      exact zeta_isPrimitiveRoot.ne_one hp.out.one_lt
    have h0 : (chi p 1 - 1) * ∑ y : ZMod p, chi p y = 0 := by linear_combination hshift
    exact (mul_eq_zero.mp h0).resolve_left (sub_ne_zero.mpr hne1)

/-- Cyclotomic vanishing lemma: if `N : ZMod p → ℚ` satisfies `∑ c, (N c : ℂ) * χ(c) = 0`,
    then `N` is constant on `ZMod p` (uses irreducibility of `Φ_p(X) = 1 + X + … + X^{p-1}` over `ℚ`). -/
lemma rational_sum_chi_eq_zero_imp_const (N : ZMod p → ℚ)
    (hsum : ∑ c : ZMod p, (N c : ℂ) * chi p c = 0) :
    ∀ c₁ c₂ : ZMod p, N c₁ = N c₂ := by
  haveI : NeZero p := ⟨hp.out.ne_zero⟩
  let P : Polynomial ℚ := ∑ i ∈ Finset.range p, Polynomial.C (N (i : ZMod p)) * Polynomial.X ^ i
  have hP_eval : Polynomial.aeval (zeta p) P = 0 := by
    dsimp [P]
    rw [map_sum]
    have hconv : ∑ i ∈ Finset.range p, Polynomial.aeval (zeta p) (Polynomial.C (N (i : ZMod p)) * Polynomial.X ^ i) =
        ∑ c : ZMod p, (N c : ℂ) * chi p c := by
      rw [← Fin.sum_univ_eq_sum_range (fun i => Polynomial.aeval (zeta p) (Polynomial.C (N (i : ZMod p)) * Polynomial.X ^ i)) p]
      let e : Fin p ≃ ZMod p :=
        { toFun := fun i => (i.val : ZMod p)
          invFun := fun c => ⟨c.val, ZMod.val_lt c⟩
          left_inv := fun i => Fin.ext (by simp [ZMod.val_natCast, Nat.mod_eq_of_lt i.isLt])
          right_inv := fun c => ZMod.natCast_zmod_val c }
      refine Fintype.sum_equiv e
        (fun i : Fin p => Polynomial.aeval (zeta p) (Polynomial.C (N ((i : ℕ) : ZMod p)) * Polynomial.X ^ (i : ℕ)))
        (fun c : ZMod p => (N c : ℂ) * chi p c) (fun i => ?_)
      simp only [map_mul, map_pow, Polynomial.aeval_C, Polynomial.aeval_X, Algebra.algebraMap_eq_smul_one,
        Rat.smul_one_eq_cast, chi, e, Equiv.coe_fn_mk]
      congr 2
      simp [ZMod.val_natCast, Nat.mod_eq_of_lt i.isLt]
    rw [hconv, hsum]
  have hmin : minpoly ℚ (zeta p) = Polynomial.cyclotomic p ℚ :=
    (zeta_isPrimitiveRoot.minpoly_eq_cyclotomic_of_irreducible (Polynomial.cyclotomic.irreducible_rat hp.out.pos)).symm
  have hdvd : Polynomial.cyclotomic p ℚ ∣ P := by
    rw [← hmin]; exact minpoly.dvd ℚ (zeta p) hP_eval
  rw [Polynomial.cyclotomic_prime ℚ p] at hdvd
  obtain ⟨Q, hQ⟩ := hdvd
  have hP_deg : P.natDegree < p := by
    by_cases hP0 : P = 0
    · rw [hP0, Polynomial.natDegree_zero]; exact hp.out.pos
    · refine lt_of_le_of_lt (Polynomial.natDegree_sum_le _ _) ?_
      rw [Finset.fold_max_lt]
      refine ⟨hp.out.pos, fun i hi => ?_⟩
      have hi' : i < p := Finset.mem_range.mp hi
      exact lt_of_le_of_lt (Polynomial.natDegree_C_mul_X_pow_le _ _) hi'
  have hΦ_monic : (∑ i ∈ Finset.range p, (Polynomial.X : Polynomial ℚ) ^ i).Monic := by
    rw [← Polynomial.cyclotomic_prime ℚ p]; exact Polynomial.cyclotomic.monic p ℚ
  have hΦ_deg : (∑ i ∈ Finset.range p, (Polynomial.X : Polynomial ℚ) ^ i).natDegree = p - 1 := by
    rw [← Polynomial.cyclotomic_prime ℚ p, Polynomial.natDegree_cyclotomic, Nat.totient_prime hp.out]
  have hQ_const : Q = Polynomial.C (Q.coeff 0) := by
    by_cases hQ0 : Q = 0
    · simp [hQ0]
    · have hmul_deg : P.natDegree = (p - 1) + Q.natDegree := by
        rw [hQ, hΦ_monic.natDegree_mul' hQ0, hΦ_deg]
      have hQ_deg0 : Q.natDegree = 0 := by omega
      exact Polynomial.eq_C_of_natDegree_eq_zero hQ_deg0
  have hcoeff : ∀ i : ℕ, i < p → P.coeff i = N (i : ZMod p) := by
    intro i hi
    dsimp [P]
    rw [← Polynomial.lcoeff_apply, map_sum]
    simp only [Polynomial.lcoeff_apply]
    rw [Finset.sum_eq_single i]
    · simp [Polynomial.coeff_C_mul_X_pow]
    · intro j _ hji; simp [Polynomial.coeff_C_mul_X_pow, Ne.symm hji]
    · intro h; exact absurd (Finset.mem_range.mpr hi) h
  have hΦ_coeff : ∀ i : ℕ, i < p → (∑ j ∈ Finset.range p, (Polynomial.X : Polynomial ℚ) ^ j).coeff i = 1 := by
    intro i hi
    rw [← Polynomial.lcoeff_apply, map_sum]
    simp only [Polynomial.lcoeff_apply]
    rw [Finset.sum_eq_single i]
    · simp [Polynomial.coeff_X_pow]
    · intro j _ hji; simp [Polynomial.coeff_X_pow, Ne.symm hji]
    · intro h; exact absurd (Finset.mem_range.mpr hi) h
  have hconst : ∀ c : ZMod p, N c = Q.coeff 0 := by
    intro c
    have hc : c.val < p := ZMod.val_lt c
    have h1 := hcoeff c.val hc
    rw [ZMod.natCast_zmod_val] at h1
    rw [← h1, hQ, hQ_const, Polynomial.coeff_mul_C, hΦ_coeff c.val hc, one_mul]
    simp
  intro c₁ c₂; rw [hconst c₁, hconst c₂]

/-- Computational-basis projector `P_∞(j) = |j⟩⟨j|` on `ZMod p`. -/
def P_inf (p : ℕ) (j : ZMod p) : Matrix (ZMod p) (ZMod p) ℂ :=
  Matrix.of fun x y => if x = j ∧ y = j then 1 else 0

/-- Finite-direction Weyl MUB vector `v_{s,b}(x) = p^{-1/2} ζ^{s x² + b x}` (Paper II, Appendix H). -/
noncomputable def v_weyl (p : ℕ) (s b : ZMod p) (x : ZMod p) : ℂ :=
  ((Real.sqrt p : ℝ) : ℂ)⁻¹ * chi p (s * x ^ 2 + b * x)

/-- Finite-direction Weyl MUB rank-1 projector `P_{s,b} = |v_{s,b}⟩⟨v_{s,b}|`. -/
noncomputable def P_fin (p : ℕ) (s b : ZMod p) : Matrix (ZMod p) (ZMod p) ℂ :=
  Matrix.vecMulVec (v_weyl p s b) (star (v_weyl p s b))

lemma P_fin_apply (s b x y : ZMod p) :
    P_fin p s b x y = ((p : ℝ) : ℂ)⁻¹ * chi p (s * (x ^ 2 - y ^ 2) + b * (x - y)) := by
  have hp_pos : (0 : ℝ) < (p : ℝ) := by exact_mod_cast hp.out.pos
  have hsq : ((Real.sqrt p : ℝ) : ℂ)⁻¹ * ((Real.sqrt p : ℝ) : ℂ)⁻¹ = ((p : ℝ) : ℂ)⁻¹ := by
    have : (Real.sqrt p)⁻¹ * (Real.sqrt p)⁻¹ = (p : ℝ)⁻¹ := by
      rw [← mul_inv, Real.mul_self_sqrt (le_of_lt hp_pos)]
    exact_mod_cast this
  simp only [P_fin, Matrix.vecMulVec_apply, Pi.star_apply, v_weyl, star_mul, Complex.star_def,
    Complex.conj_inv, Complex.conj_ofReal]
  have hphase : chi p (s * x ^ 2 + b * x) * (starRingEnd ℂ) (chi p (s * y ^ 2 + b * y)) =
      chi p (s * (x ^ 2 - y ^ 2) + b * (x - y)) := by
    rw [← Complex.star_def, ← chi_sub]
    congr 1; ring
  calc ((Real.sqrt p : ℝ) : ℂ)⁻¹ * chi p (s * x ^ 2 + b * x) *
        ((starRingEnd ℂ) (chi p (s * y ^ 2 + b * y)) * ((Real.sqrt p : ℝ) : ℂ)⁻¹)
      = (((Real.sqrt p : ℝ) : ℂ)⁻¹ * ((Real.sqrt p : ℝ) : ℂ)⁻¹) *
        (chi p (s * x ^ 2 + b * x) * (starRingEnd ℂ) (chi p (s * y ^ 2 + b * y))) := by ring
    _ = ((p : ℝ) : ℂ)⁻¹ * chi p (s * (x ^ 2 - y ^ 2) + b * (x - y)) := by rw [hsq, hphase]

lemma P_fin_sum_eq_one (s : ZMod p) : ∑ b : ZMod p, P_fin p s b = 1 := by
  have hp_ne : ((p : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hp.out.ne_zero
  ext x y
  simp only [Matrix.sum_apply, P_fin_apply, Matrix.one_apply]
  rw [← Finset.mul_sum]
  have hsplit : ∀ b : ZMod p, chi p (s * (x ^ 2 - y ^ 2) + b * (x - y)) =
      chi p (s * (x ^ 2 - y ^ 2)) * chi p ((x - y) * b) := fun b => by
    rw [chi_add, mul_comm b]
  simp only [hsplit, ← Finset.mul_sum, sum_chi_mul]
  by_cases hxy : x = y
  · subst hxy; simp [chi_zero, inv_mul_cancel₀ hp_ne]
  · have hsub : x - y ≠ 0 := sub_ne_zero.mpr hxy
    simp [hxy, hsub]

lemma P_inf_sum_eq_one : ∑ j : ZMod p, P_inf p j = 1 := by
  ext x y
  simp only [Matrix.sum_apply, P_inf, Matrix.of_apply, Matrix.one_apply]
  by_cases hxy : x = y
  · subst hxy; rw [Finset.sum_eq_single x]
    · simp
    · intro j _ hj; simp [Ne.symm hj]
    · intro h; exact absurd (Finset.mem_univ _) h
  · rw [if_neg hxy]; apply Finset.sum_eq_zero; intro j _
    simp [show ¬(x = j ∧ y = j) from fun ⟨h1, h2⟩ => hxy (h1.trans h2.symm)]

/-- **Paper II, Lemma H.2 (MUB Reconstruction Identity / Eq. H.3):**
    For any odd prime `p` and ANY matrix `K : Matrix (ZMod p) (ZMod p) ℂ`:
    `K = ∑ j, Tr(P_∞(j) K) • P_∞(j) + ∑ s, ∑ b, Tr(P_{s,b} K) • P_{s,b} - Tr(K) • I_p`. -/
theorem mub_reconstruction (hp_odd : p ≠ 2) (K : Matrix (ZMod p) (ZMod p) ℂ) :
    K = ∑ j : ZMod p, (Matrix.trace (P_inf p j * K)) • P_inf p j +
        ∑ s : ZMod p, ∑ b : ZMod p, (Matrix.trace (P_fin p s b * K)) • P_fin p s b -
        (Matrix.trace K) • 1 := by
  haveI : NeZero p := ⟨hp.out.ne_zero⟩
  have hp_ne : ((p : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hp.out.ne_zero
  have h2_ne : (2 : ZMod p) ≠ 0 := by
    intro h2
    have hdvd : p ∣ 2 := (ZMod.natCast_eq_zero_iff 2 p).mp (by simpa using h2)
    have hle : p ≤ 2 := Nat.le_of_dvd (by norm_num) hdvd
    have hge : 2 ≤ p := hp.out.two_le
    exact hp_odd (le_antisymm hle hge)
  ext x y
  simp only [Matrix.sub_apply, Matrix.add_apply, Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.one_apply]
  -- Evaluate the computational basis term:
  have hinf : (∑ j : ZMod p, Matrix.trace (P_inf p j * K) * P_inf p j x y) =
      if x = y then K x x else 0 := by
    by_cases hxy : x = y
    · subst hxy
      rw [if_pos rfl, Finset.sum_eq_single x]
      · have htr : Matrix.trace (P_inf p x * K) = K x x := by
          simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, P_inf, Matrix.of_apply]
          rw [Finset.sum_eq_single x]
          · rw [Finset.sum_eq_single x]
            · simp
            · intro v _ hv; simp [hv]
            · intro h; exact absurd (Finset.mem_univ _) h
          · intro u _ hu; apply Finset.sum_eq_zero; intro v _; simp [hu]
          · intro h; exact absurd (Finset.mem_univ _) h
        rw [htr]; simp [P_inf]
      · intro j _ hj; simp [P_inf, Ne.symm hj]
      · intro h; exact absurd (Finset.mem_univ _) h
    · rw [if_neg hxy]
      apply Finset.sum_eq_zero; intro j _
      simp [P_inf, show ¬(x = j ∧ y = j) from fun ⟨h1, h2⟩ => hxy (h1.trans h2.symm)]
  -- Evaluate the finite-direction sum:
  have hfin : (∑ s : ZMod p, ∑ b : ZMod p, Matrix.trace (P_fin p s b * K) * P_fin p s b x y) =
      if x = y then Matrix.trace K else K x y := by
    -- Expand Tr(P_{s,b} K) = ∑ u v, P_{s,b} u v * K v u:
    have hterm : ∀ s b : ZMod p,
        Matrix.trace (P_fin p s b * K) * P_fin p s b x y =
        ((p : ℝ) : ℂ)⁻¹ * ((p : ℝ) : ℂ)⁻¹ *
          ∑ u : ZMod p, ∑ v : ZMod p, K v u *
            chi p (s * (x ^ 2 - y ^ 2 + u ^ 2 - v ^ 2)) * chi p ((x - y + u - v) * b) := by
      intro s b
      simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, P_fin_apply, Finset.sum_mul, Finset.mul_sum]
      apply Finset.sum_congr rfl; intro u _
      apply Finset.sum_congr rfl; intro v _
      have hchi : chi p (s * (u ^ 2 - v ^ 2) + b * (u - v)) * chi p (s * (x ^ 2 - y ^ 2) + b * (x - y)) =
          chi p (s * (x ^ 2 - y ^ 2 + u ^ 2 - v ^ 2)) * chi p ((x - y + u - v) * b) := by
        rw [← chi_add, ← chi_add]; congr 1; ring
      linear_combination ((p : ℝ) : ℂ)⁻¹ * ((p : ℝ) : ℂ)⁻¹ * K v u * hchi
    simp only [hterm, ← Finset.mul_sum]
    -- Swap sums so b is innermost, then s:
    trans (((p : ℝ) : ℂ)⁻¹ * ((p : ℝ) : ℂ)⁻¹ *
      ∑ u : ZMod p, ∑ v : ZMod p, K v u *
        ∑ s : ZMod p, chi p (s * (x ^ 2 - y ^ 2 + u ^ 2 - v ^ 2)) *
          ∑ b : ZMod p, chi p ((x - y + u - v) * b))
    · congr 1
      rw [Finset.sum_comm]
      trans (∑ s : ZMod p, ∑ u : ZMod p, ∑ v : ZMod p,
          ∑ b : ZMod p, K v u * chi p (s * (x ^ 2 - y ^ 2 + u ^ 2 - v ^ 2)) * chi p ((x - y + u - v) * b))
      · rw [Finset.sum_comm]
        apply Finset.sum_congr rfl; intro s _
        rw [Finset.sum_comm]
        apply Finset.sum_congr rfl; intro u _
        rw [Finset.sum_comm]
      · rw [Finset.sum_comm]
        apply Finset.sum_congr rfl; intro u _
        rw [Finset.sum_comm]
        apply Finset.sum_congr rfl; intro v _
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl; intro s _
        rw [Finset.mul_sum, Finset.mul_sum]
        apply Finset.sum_congr rfl; intro b _
        ring
    · simp only [sum_chi_mul]
      by_cases hxy : x = y
      · subst hxy
        rw [if_pos rfl]
        -- x - x + u - v = u - v = 0 iff u = v:
        have hdiag : ∀ u : ZMod p,
            (∑ v : ZMod p, K v u * ∑ s : ZMod p, chi p (s * (x ^ 2 - x ^ 2 + u ^ 2 - v ^ 2)) *
              if x - x + u - v = 0 then (p : ℂ) else 0) =
            (p : ℂ) * (p : ℂ) * K u u := by
          intro u
          rw [Finset.sum_eq_single u]
          · simp [chi_zero, ZMod.card]; ring
          · intro v _ hvu
            have hne : u - v ≠ 0 := sub_ne_zero.mpr (Ne.symm hvu)
            simp [hne]
          · intro h; exact absurd (Finset.mem_univ _) h
        simp only [hdiag, ← Finset.mul_sum]
        have htr : ∑ u : ZMod p, K u u = Matrix.trace K := rfl
        rw [htr]
        have hinv : ((p : ℝ) : ℂ)⁻¹ * ((p : ℝ) : ℂ)⁻¹ * ((p : ℂ) * (p : ℂ)) = 1 := by
          have : ((p : ℝ) : ℂ) = (p : ℂ) := by simp
          rw [this]; field_simp [show (p : ℂ) ≠ 0 by exact_mod_cast hp.out.ne_zero]
        linear_combination (Matrix.trace K) * hinv
      · rw [if_neg hxy]
        -- For x ≠ y, only v = x + u - y survives the b-sum, and then s-sum forces u = y (so v = x)!
        rw [Finset.sum_eq_single y]
        · rw [Finset.sum_eq_single x]
          · have h1 : x - y + y - x = 0 := by ring
            have h2 : x ^ 2 - y ^ 2 + y ^ 2 - x ^ 2 = 0 := by ring
            simp only [h1, h2, ↓reduceIte, mul_zero, chi_zero, one_mul, Finset.sum_const, Finset.card_univ,
              ZMod.card, nsmul_eq_mul]
            have hinv : ((p : ℝ) : ℂ)⁻¹ * ((p : ℝ) : ℂ)⁻¹ * ((p : ℂ) * (p : ℂ)) = 1 := by
              have : ((p : ℝ) : ℂ) = (p : ℂ) := by simp
              rw [this]; field_simp [show (p : ℂ) ≠ 0 by exact_mod_cast hp.out.ne_zero]
            linear_combination K x y * hinv
          · intro v _ hvx
            have hne : x - v ≠ 0 := sub_ne_zero.mpr (Ne.symm hvx)
            simp [hne]
          · intro h; exact absurd (Finset.mem_univ _) h
        · intro u _ huy
          apply Finset.sum_eq_zero; intro v _
          by_cases huv : x - y + u - v = 0
          · rw [if_pos huv]
            have hv : v = x - y + u := by linear_combination -huv
            have hquad : x ^ 2 - y ^ 2 + u ^ 2 - v ^ 2 = 2 * (x - y) * (y - u) := by rw [hv]; ring
            have hqne : x ^ 2 - y ^ 2 + u ^ 2 - v ^ 2 ≠ 0 := by
              rw [hquad]
              exact mul_ne_zero (mul_ne_zero h2_ne (sub_ne_zero.mpr hxy)) (sub_ne_zero.mpr (Ne.symm huy))
            have hs0 : ∑ s : ZMod p, chi p (s * (x ^ 2 - y ^ 2 + u ^ 2 - v ^ 2)) = 0 := by
              have : ∀ s : ZMod p, chi p (s * (x ^ 2 - y ^ 2 + u ^ 2 - v ^ 2)) =
                  chi p ((x ^ 2 - y ^ 2 + u ^ 2 - v ^ 2) * s) := fun s => by rw [mul_comm]
              simp only [this, sum_chi_mul, if_neg hqne]
            rw [← Finset.sum_mul, hs0, zero_mul, mul_zero]
          · simp [huv]
        · intro h; exact absurd (Finset.mem_univ _) h
  rw [hinf, hfin]
  by_cases hxy : x = y <;> simp [hxy]

/-- **Paper II, Lemma H.2 (Parseval & Deficit Identities / Eqs. H.4–H.5):** -/
lemma mub_deficit_identity (hp_odd : p ≠ 2) (K : Matrix (ZMod p) (ZMod p) ℂ)
    (a : ℂ) (ha : a * ((p : ℂ) + 1) = Matrix.trace K + 1) :
    (∑ j : ZMod p, Matrix.trace (P_inf p j * K) * (a - Matrix.trace (P_inf p j * K))) +
    (∑ s : ZMod p, ∑ b : ZMod p, Matrix.trace (P_fin p s b * K) * (a - Matrix.trace (P_fin p s b * K))) =
    Matrix.trace K - Matrix.trace (K * K) := by
  have hrec := mub_reconstruction hp_odd K
  have hparseval : (∑ j : ZMod p, Matrix.trace (P_inf p j * K) * Matrix.trace (P_inf p j * K)) +
      (∑ s : ZMod p, ∑ b : ZMod p, Matrix.trace (P_fin p s b * K) * Matrix.trace (P_fin p s b * K)) =
      Matrix.trace K * Matrix.trace K + Matrix.trace (K * K) := by
    have hmul : Matrix.trace (K * K) =
        (∑ j : ZMod p, Matrix.trace (P_inf p j * K) * Matrix.trace (P_inf p j * K)) +
        (∑ s : ZMod p, ∑ b : ZMod p, Matrix.trace (P_fin p s b * K) * Matrix.trace (P_fin p s b * K)) -
        Matrix.trace K * Matrix.trace K := by
      conv_lhs => arg 1; arg 1; rw [hrec]
      simp only [Matrix.sub_mul, Matrix.add_mul, Finset.sum_mul, Matrix.smul_mul, Matrix.one_mul,
        Matrix.trace_sub, Matrix.trace_add, Matrix.trace_sum, Matrix.trace_smul, smul_eq_mul]
    linear_combination -hmul
  have hsum_inf : ∑ j : ZMod p, Matrix.trace (P_inf p j * K) = Matrix.trace K := by
    rw [← Matrix.trace_sum, ← Finset.sum_mul, P_inf_sum_eq_one, Matrix.one_mul]
  have hsum_fin : ∀ s : ZMod p, ∑ b : ZMod p, Matrix.trace (P_fin p s b * K) = Matrix.trace K := by
    intro s; rw [← Matrix.trace_sum, ← Finset.sum_mul, P_fin_sum_eq_one s, Matrix.one_mul]
  have hlin : (∑ j : ZMod p, Matrix.trace (P_inf p j * K) * a) +
      (∑ s : ZMod p, ∑ b : ZMod p, Matrix.trace (P_fin p s b * K) * a) =
      Matrix.trace K * (Matrix.trace K + 1) := by
    simp only [← Finset.sum_mul, hsum_inf, hsum_fin, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul]
    linear_combination Matrix.trace K * ha
  simp only [mul_sub, Finset.sum_sub_distrib]
  linear_combination hlin - hparseval

/-- Displaced odd-parity projection `P_odd(x₀, b₀)` on `ZMod p`:
    entry `(x, y)` is `(1/2) (δ_{x, y} - δ_{x + y, 2 x₀} ζ^{b₀ (x - y)})` (Paper II, Theorem H.5). -/
noncomputable def displacedOddParity (p : ℕ) (x₀ b₀ : ZMod p) : Matrix (ZMod p) (ZMod p) ℂ :=
  ((1 / 2 : ℝ) : ℂ) • Matrix.of fun x y =>
    (if x = y then (1 : ℂ) else 0) -
    (if x + y = 2 * x₀ then chi p (b₀ * (x - y)) else 0)

/-- **Paper II, Theorem H.5 (`\label{m11:res:W05}` — Complete Exact-Projection Classification at Odd Primes):**
    For EVERY odd prime `p` and EVERY orthogonal projection `K : Matrix (ZMod p) (ZMod p) ℂ`
    (`Kᴴ = K`, `K * K = K`) satisfying the MUB overlap cap
    `0 ≤ (Tr(P K)).re ≤ ((Tr K).re + 1) / (p + 1)` across all `p + 1` Weyl MUBs (with NO covariance
    assumption on `K`):
    `K = 0`, or `K = 1`, or `K = displacedOddParity p x₀ b₀` for some `x₀, b₀ : ZMod p`
    (in which case `Tr(K) = (p - 1) / 2`). -/
theorem odd_prime_mub_projection_classification (hp_odd : p ≠ 2)
    (K : Matrix (ZMod p) (ZMod p) ℂ)
    (hK_herm : Kᴴ = K) (hK_idem : K * K = K)
    (hcap_inf : ∀ j : ZMod p,
      0 ≤ (Matrix.trace (P_inf p j * K)).re ∧
      (Matrix.trace (P_inf p j * K)).re ≤ ((Matrix.trace K).re + 1) / ((p : ℝ) + 1))
    (hcap_fin : ∀ s b : ZMod p,
      0 ≤ (Matrix.trace (P_fin p s b * K)).re ∧
      (Matrix.trace (P_fin p s b * K)).re ≤ ((Matrix.trace K).re + 1) / ((p : ℝ) + 1)) :
    K = 0 ∨ K = 1 ∨ ∃ x₀ b₀ : ZMod p, K = displacedOddParity p x₀ b₀ ∧ (Matrix.trace K).re = ((p : ℝ) - 1) / 2 := by
  classical
  haveI : NeZero p := ⟨hp.out.ne_zero⟩
  have hp_pos : (0 : ℝ) < (p : ℝ) := by exact_mod_cast hp.out.pos
  have hp1_pos : (0 : ℝ) < (p : ℝ) + 1 := by linarith
  have h2_ne : (2 : ZMod p) ≠ 0 := by
    intro h2
    have hdvd : p ∣ 2 := (ZMod.natCast_eq_zero_iff 2 p).mp (by simpa using h2)
    exact hp_odd (le_antisymm (Nat.le_of_dvd (by norm_num) hdvd) hp.out.two_le)
  -- Reality of traces of Hermitian projections:
  have hK_diag_re : ∀ x : ZMod p, (K x x).im = 0 := by
    intro x
    have h := congr_fun (congr_fun hK_herm x) x
    simp only [Matrix.conjTranspose_apply, Complex.star_def] at h
    have him := congr_arg Complex.im h
    simp only [Complex.conj_im] at him; linarith
  have hTr_im : (Matrix.trace K).im = 0 := by
    simp only [Matrix.trace, Matrix.diag, Complex.im_sum, hK_diag_re, Finset.sum_const_zero]
  have hPinf_tr : ∀ j : ZMod p, Matrix.trace (P_inf p j * K) = K j j := by
    intro j
    simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, P_inf, Matrix.of_apply]
    rw [Finset.sum_eq_single j]
    · rw [Finset.sum_eq_single j]
      · simp
      · intro v _ hv; simp [hv]
      · intro h; exact absurd (Finset.mem_univ _) h
    · intro u _ hu; apply Finset.sum_eq_zero; intro v _; simp [hu]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hPfin_im : ∀ s b : ZMod p, (Matrix.trace (P_fin p s b * K)).im = 0 := by
    intro s b
    have hPh : (P_fin p s b)ᴴ = P_fin p s b := by
      ext x y; simp only [Matrix.conjTranspose_apply, P_fin, Matrix.vecMulVec_apply, Pi.star_apply,
        star_mul, star_star]
    have hconj : star (Matrix.trace (P_fin p s b * K)) = Matrix.trace (P_fin p s b * K) := by
      rw [← Matrix.trace_conjTranspose, Matrix.conjTranspose_mul, hK_herm, hPh, Matrix.trace_mul_comm]
    have him := congr_arg Complex.im hconj
    simp only [Complex.star_def, Complex.conj_im] at him; linarith
  set r : ℝ := (Matrix.trace K).re
  set a : ℝ := (r + 1) / ((p : ℝ) + 1)
  have hTrK : Matrix.trace K = (r : ℂ) := Complex.ext rfl (by simp [hTr_im])
  have ha_eq : (a : ℂ) * ((p : ℂ) + 1) = Matrix.trace K + 1 := by
    rw [hTrK]
    have : a * ((p : ℝ) + 1) = r + 1 := div_mul_cancel₀ _ (ne_of_gt hp1_pos)
    exact_mod_cast this
  -- Deficit identity gives every overlap ∈ {0, a}:
  have hdef := mub_deficit_identity hp_odd K (a : ℂ) ha_eq
  rw [hK_idem, sub_self] at hdef
  have hdef_re : (∑ j : ZMod p, (Matrix.trace (P_inf p j * K)).re * (a - (Matrix.trace (P_inf p j * K)).re)) +
      (∑ s : ZMod p, ∑ b : ZMod p, (Matrix.trace (P_fin p s b * K)).re * (a - (Matrix.trace (P_fin p s b * K)).re)) = 0 := by
    have hre := congr_arg Complex.re hdef
    simp only [Complex.add_re, Complex.re_sum, Complex.mul_re, Complex.sub_re, Complex.sub_im,
      Complex.ofReal_re, Complex.ofReal_im, Complex.zero_re] at hre
    have h1 : ∀ j : ZMod p, (Matrix.trace (P_inf p j * K)).im = 0 := fun j => by rw [hPinf_tr]; exact hK_diag_re j
    simpa only [h1, hPfin_im, sub_zero, mul_zero] using hre
  have hterm_inf_nn : ∀ j : ZMod p, 0 ≤ (Matrix.trace (P_inf p j * K)).re * (a - (Matrix.trace (P_inf p j * K)).re) :=
    fun j => mul_nonneg (hcap_inf j).1 (sub_nonneg.mpr (hcap_inf j).2)
  have hterm_fin_nn : ∀ s b : ZMod p, 0 ≤ (Matrix.trace (P_fin p s b * K)).re * (a - (Matrix.trace (P_fin p s b * K)).re) :=
    fun s b => mul_nonneg (hcap_fin s b).1 (sub_nonneg.mpr (hcap_fin s b).2)
  have hall_inf0 : ∀ j : ZMod p, (Matrix.trace (P_inf p j * K)).re = 0 ∨ (Matrix.trace (P_inf p j * K)).re = a := by
    intro j
    have hle : (Matrix.trace (P_inf p j * K)).re * (a - (Matrix.trace (P_inf p j * K)).re) ≤ 0 := by
      have h1 := Finset.single_le_sum (fun i _ => hterm_inf_nn i) (Finset.mem_univ j)
      have h2 : 0 ≤ ∑ s : ZMod p, ∑ b : ZMod p, (Matrix.trace (P_fin p s b * K)).re * (a - (Matrix.trace (P_fin p s b * K)).re) :=
        Finset.sum_nonneg fun s _ => Finset.sum_nonneg fun b _ => hterm_fin_nn s b
      linarith
    have heq0 : (Matrix.trace (P_inf p j * K)).re * (a - (Matrix.trace (P_inf p j * K)).re) = 0 :=
      le_antisymm hle (hterm_inf_nn j)
    rcases mul_eq_zero.mp heq0 with h | h
    · exact Or.inl h
    · exact Or.inr (by linarith)
  have hall_fin0 : ∀ s b : ZMod p, (Matrix.trace (P_fin p s b * K)).re = 0 ∨ (Matrix.trace (P_fin p s b * K)).re = a := by
    intro s b
    have hle : (Matrix.trace (P_fin p s b * K)).re * (a - (Matrix.trace (P_fin p s b * K)).re) ≤ 0 := by
      have h1 : 0 ≤ ∑ j : ZMod p, (Matrix.trace (P_inf p j * K)).re * (a - (Matrix.trace (P_inf p j * K)).re) :=
        Finset.sum_nonneg fun j _ => hterm_inf_nn j
      have h2 := Finset.single_le_sum (fun b' _ => hterm_fin_nn s b') (Finset.mem_univ b)
      have h3 := Finset.single_le_sum
        (f := fun s' : ZMod p => ∑ b' : ZMod p, (Matrix.trace (P_fin p s' b' * K)).re * (a - (Matrix.trace (P_fin p s' b' * K)).re))
        (fun s' _ => Finset.sum_nonneg fun b' _ => hterm_fin_nn s' b') (Finset.mem_univ s)
      linarith
    have heq0 : (Matrix.trace (P_fin p s b * K)).re * (a - (Matrix.trace (P_fin p s b * K)).re) = 0 :=
      le_antisymm hle (hterm_fin_nn s b)
    rcases mul_eq_zero.mp heq0 with h | h
    · exact Or.inl h
    · exact Or.inr (by linarith)
  -- Nonnegativity of r = Tr(K).re ≥ 0 and a > 0:
  have hr_nn : 0 ≤ r := by
    have : r = ∑ j : ZMod p, (Matrix.trace (P_inf p j * K)).re := by
      have h : ∑ j : ZMod p, Matrix.trace (P_inf p j * K) = Matrix.trace K := by
        rw [← Matrix.trace_sum, ← Finset.sum_mul, P_inf_sum_eq_one, Matrix.one_mul]
      simpa [r, Complex.re_sum] using (congr_arg Complex.re h).symm
    rw [this]; exact Finset.sum_nonneg fun j _ => (hcap_inf j).1
  have ha_pos : 0 < a := div_pos (by linarith) hp1_pos
  -- Define zero sets Z_inf and S:
  let Z_inf : Finset (ZMod p) := Finset.univ.filter (fun j => (Matrix.trace (P_inf p j * K)).re = 0)
  let S_s : ZMod p → Finset (ZMod p) := fun s => Finset.univ.filter (fun b => (Matrix.trace (P_fin p s b * K)).re = 0)
  -- Each basis has the same zero count z = Z_inf.card (since (p - z) * a = r):
  have hz_inf : ((p : ℝ) - (Z_inf.card : ℝ)) * a = r := by
    have hsum : ∑ j : ZMod p, (Matrix.trace (P_inf p j * K)).re = r := by
      have h : ∑ j : ZMod p, Matrix.trace (P_inf p j * K) = Matrix.trace K := by
        rw [← Matrix.trace_sum, ← Finset.sum_mul, P_inf_sum_eq_one, Matrix.one_mul]
      simpa [r, Complex.re_sum] using congr_arg Complex.re h
    rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun j => (Matrix.trace (P_inf p j * K)).re = 0)] at hsum
    have h0 : ∑ j ∈ Z_inf, (Matrix.trace (P_inf p j * K)).re = 0 :=
      Finset.sum_eq_zero fun j hj => (Finset.mem_filter.mp hj).2
    have h1 : ∑ j ∈ Finset.univ.filter (fun j => ¬(Matrix.trace (P_inf p j * K)).re = 0),
        (Matrix.trace (P_inf p j * K)).re = ((Finset.univ.filter (fun j => ¬(Matrix.trace (P_inf p j * K)).re = 0)).card : ℝ) * a := by
      have hpt : ∀ j ∈ Finset.univ.filter (fun j => ¬(Matrix.trace (P_inf p j * K)).re = 0),
          (Matrix.trace (P_inf p j * K)).re = a := fun j hj =>
        (hall_inf0 j).resolve_left (Finset.mem_filter.mp hj).2
      rw [Finset.sum_congr rfl hpt, Finset.sum_const, nsmul_eq_mul]
    have hcard : (Z_inf.card : ℝ) + ((Finset.univ.filter (fun j => ¬(Matrix.trace (P_inf p j * K)).re = 0)).card : ℝ) = (p : ℝ) := by
      have hc := Finset.card_filter_add_card_filter_not (s := Finset.univ) (p := fun j : ZMod p => (Matrix.trace (P_inf p j * K)).re = 0)
      rw [Finset.card_univ, ZMod.card] at hc
      exact_mod_cast hc
    change (∑ j ∈ Z_inf, _) + _ = r at hsum
    rw [h0, zero_add, h1] at hsum
    nlinarith
  have hz_fin : ∀ s : ZMod p, (S_s s).card = Z_inf.card := by
    intro s
    have hsum : ∑ b : ZMod p, (Matrix.trace (P_fin p s b * K)).re = r := by
      have h : ∑ b : ZMod p, Matrix.trace (P_fin p s b * K) = Matrix.trace K := by
        rw [← Matrix.trace_sum, ← Finset.sum_mul, P_fin_sum_eq_one s, Matrix.one_mul]
      simpa [r, Complex.re_sum] using congr_arg Complex.re h
    rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun b => (Matrix.trace (P_fin p s b * K)).re = 0)] at hsum
    have h0 : ∑ b ∈ S_s s, (Matrix.trace (P_fin p s b * K)).re = 0 :=
      Finset.sum_eq_zero fun b hb => (Finset.mem_filter.mp hb).2
    have h1 : ∑ b ∈ Finset.univ.filter (fun b => ¬(Matrix.trace (P_fin p s b * K)).re = 0),
        (Matrix.trace (P_fin p s b * K)).re = ((Finset.univ.filter (fun b => ¬(Matrix.trace (P_fin p s b * K)).re = 0)).card : ℝ) * a := by
      have hpt : ∀ b ∈ Finset.univ.filter (fun b => ¬(Matrix.trace (P_fin p s b * K)).re = 0),
          (Matrix.trace (P_fin p s b * K)).re = a := fun b hb =>
        (hall_fin0 s b).resolve_left (Finset.mem_filter.mp hb).2
      rw [Finset.sum_congr rfl hpt, Finset.sum_const, nsmul_eq_mul]
    have hcard : ((S_s s).card : ℝ) + ((Finset.univ.filter (fun b => ¬(Matrix.trace (P_fin p s b * K)).re = 0)).card : ℝ) = (p : ℝ) := by
      have hc := Finset.card_filter_add_card_filter_not (s := Finset.univ) (p := fun b : ZMod p => (Matrix.trace (P_fin p s b * K)).re = 0)
      rw [Finset.card_univ, ZMod.card] at hc
      exact_mod_cast hc
    change (∑ b ∈ S_s s, _) + _ = r at hsum
    rw [h0, zero_add, h1] at hsum
    have heq_r : ((S_s s).card : ℝ) = (Z_inf.card : ℝ) := by nlinarith
    exact_mod_cast heq_r
  -- Case split on Z_inf.card: 0, p, or 1 ≤ Z_inf.card < p!
  by_cases hz0 : Z_inf.card = 0
  · -- z = 0 ⇒ r = p ⇒ Tr((1 - K)ᴴ (1 - K)) = 0 ⇒ K = 1!
    right; left
    have hrp : r = (p : ℝ) := by
      rw [hz0, Nat.cast_zero, sub_zero] at hz_inf
      have h1 : (p : ℝ) * (r + 1) = r * ((p : ℝ) + 1) := by
        have := congr_arg (· * ((p : ℝ) + 1)) hz_inf
        dsimp [a] at this
        rwa [mul_assoc, div_mul_cancel₀ _ (ne_of_gt hp1_pos)] at this
      linarith
    have htr0 : Matrix.trace ((1 - K)ᴴ * (1 - K)) = 0 := by
      have hidem : (1 - K)ᴴ * (1 - K) = 1 - K := by
        rw [Matrix.conjTranspose_sub, Matrix.conjTranspose_one, hK_herm, Matrix.sub_mul,
            Matrix.one_mul, Matrix.mul_sub, Matrix.mul_one, hK_idem]; abel
      rw [hidem, Matrix.trace_sub, Matrix.trace_one, Fintype.card_eq_nat_card, Nat.card_zmod, hTrK, hrp]
      simp
    have hnorm0 : ∑ x : ZMod p, ∑ y : ZMod p, Complex.normSq ((1 - K) x y) = 0 := by
      have h : ((∑ x : ZMod p, ∑ y : ZMod p, Complex.normSq ((1 - K) x y) : ℝ) : ℂ) = 0 := by
        rw [← htr0]
        simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply, Complex.ofReal_sum]
        rw [Finset.sum_comm]
        apply Finset.sum_congr rfl; intro x _
        apply Finset.sum_congr rfl; intro y _
        rw [mul_comm]; exact (Complex.mul_conj _).symm
      exact_mod_cast h
    ext x y
    have hxy0 : Complex.normSq ((1 - K) x y) = 0 := by
      have h1 := Finset.single_le_sum (fun y' _ => Complex.normSq_nonneg ((1 - K) x y')) (Finset.mem_univ y)
      have h2 := Finset.single_le_sum (f := fun x' : ZMod p => ∑ y' : ZMod p, Complex.normSq ((1 - K) x' y'))
        (fun x' _ => Finset.sum_nonneg fun y' _ => Complex.normSq_nonneg ((1 - K) x' y')) (Finset.mem_univ x)
      linarith [Complex.normSq_nonneg ((1 - K) x y)]
    have hsub0 : (1 - K) x y = 0 := Complex.normSq_eq_zero.mp hxy0
    simp only [Matrix.sub_apply] at hsub0
    exact (sub_eq_zero.mp hsub0).symm
  · by_cases hzp : Z_inf.card = p
    · -- z = p ⇒ r = 0 ⇒ K = 0!
      left
      have hr0 : r = 0 := by rw [hzp, sub_self, zero_mul] at hz_inf; exact hz_inf.symm
      have htr0 : Matrix.trace (Kᴴ * K) = 0 := by rw [hK_herm, hK_idem, hTrK, hr0, Complex.ofReal_zero]
      have hnorm0 : ∑ x : ZMod p, ∑ y : ZMod p, Complex.normSq (K x y) = 0 := by
        have h : ((∑ x : ZMod p, ∑ y : ZMod p, Complex.normSq (K x y) : ℝ) : ℂ) = 0 := by
          rw [← htr0]
          simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, Matrix.conjTranspose_apply, Complex.ofReal_sum]
          rw [Finset.sum_comm]
          apply Finset.sum_congr rfl; intro x _
          apply Finset.sum_congr rfl; intro y _
          rw [mul_comm]; exact (Complex.mul_conj _).symm
        exact_mod_cast h
      ext x y
      have hxy0 : Complex.normSq (K x y) = 0 := by
        have h1 := Finset.single_le_sum (fun y' _ => Complex.normSq_nonneg (K x y')) (Finset.mem_univ y)
        have h2 := Finset.single_le_sum (f := fun x' : ZMod p => ∑ y' : ZMod p, Complex.normSq (K x' y'))
          (fun x' _ => Finset.sum_nonneg fun y' _ => Complex.normSq_nonneg (K x' y')) (Finset.mem_univ x)
        linarith [Complex.normSq_nonneg (K x y)]
      exact Complex.normSq_eq_zero.mp hxy0
    · -- Nontrivial case: 1 ≤ Z_inf.card < p!
      right; right
      have hz_lt : Z_inf.card < p := lt_of_le_of_ne (by simpa [ZMod.card] using Finset.card_le_univ Z_inf) hzp
      have hz_pos : 0 < Z_inf.card := Nat.pos_of_ne_zero hz0
      -- Reconstruction in terms of zero sets: K = 1 - a • (∑_{j ∈ Z_inf} P_inf j + ∑_s ∑_{b ∈ S_s s} P_fin s b)!
      have hK_zero_rec : K = 1 - (a : ℂ) • ((∑ j ∈ Z_inf, P_inf p j) + ∑ s : ZMod p, ∑ b ∈ S_s s, P_fin p s b) := by
        have hinf_eq : ∑ j : ZMod p, (Matrix.trace (P_inf p j * K)) • P_inf p j =
            (a : ℂ) • (1 - ∑ j ∈ Z_inf, P_inf p j) := by
          rw [smul_sub, ← P_inf_sum_eq_one, Finset.smul_sum, Finset.smul_sum]
          rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun j => (Matrix.trace (P_inf p j * K)).re = 0)]
          have h0 : ∑ j ∈ Z_inf, (Matrix.trace (P_inf p j * K)) • P_inf p j = 0 := by
            apply Finset.sum_eq_zero; intro j hj
            have hre := (Finset.mem_filter.mp hj).2
            have him : (Matrix.trace (P_inf p j * K)).im = 0 := by rw [hPinf_tr]; exact hK_diag_re j
            have hc0 : Matrix.trace (P_inf p j * K) = 0 := Complex.ext hre him
            rw [hc0, zero_smul]
          have h1 : ∑ j ∈ Finset.univ.filter (fun j => ¬(Matrix.trace (P_inf p j * K)).re = 0),
              (Matrix.trace (P_inf p j * K)) • P_inf p j =
              ∑ j ∈ Finset.univ.filter (fun j => ¬(Matrix.trace (P_inf p j * K)).re = 0), (a : ℂ) • P_inf p j := by
            apply Finset.sum_congr rfl; intro j hj
            have hre := (hall_inf0 j).resolve_left (Finset.mem_filter.mp hj).2
            have him : (Matrix.trace (P_inf p j * K)).im = 0 := by rw [hPinf_tr]; exact hK_diag_re j
            have hca : Matrix.trace (P_inf p j * K) = (a : ℂ) := Complex.ext hre him
            rw [hca]
          change (∑ j ∈ Z_inf, _) + _ = _
          rw [h0, zero_add, h1]
          have hsplit := Finset.sum_filter_add_sum_filter_not Finset.univ
            (fun j => (Matrix.trace (P_inf p j * K)).re = 0) (f := fun j => (a : ℂ) • P_inf p j)
          change (∑ j ∈ Z_inf, (a : ℂ) • P_inf p j) + _ = _ at hsplit
          rw [← hsplit]; abel
        have hfin_eq : ∀ s : ZMod p, ∑ b : ZMod p, (Matrix.trace (P_fin p s b * K)) • P_fin p s b =
            (a : ℂ) • (1 - ∑ b ∈ S_s s, P_fin p s b) := by
          intro s
          rw [smul_sub, ← P_fin_sum_eq_one s, Finset.smul_sum, Finset.smul_sum]
          rw [← Finset.sum_filter_add_sum_filter_not Finset.univ (fun b => (Matrix.trace (P_fin p s b * K)).re = 0)]
          have h0 : ∑ b ∈ S_s s, (Matrix.trace (P_fin p s b * K)) • P_fin p s b = 0 := by
            apply Finset.sum_eq_zero; intro b hb
            have hre := (Finset.mem_filter.mp hb).2
            have hc0 : Matrix.trace (P_fin p s b * K) = 0 := Complex.ext hre (hPfin_im s b)
            rw [hc0, zero_smul]
          have h1 : ∑ b ∈ Finset.univ.filter (fun b => ¬(Matrix.trace (P_fin p s b * K)).re = 0),
              (Matrix.trace (P_fin p s b * K)) • P_fin p s b =
              ∑ b ∈ Finset.univ.filter (fun b => ¬(Matrix.trace (P_fin p s b * K)).re = 0), (a : ℂ) • P_fin p s b := by
            apply Finset.sum_congr rfl; intro b hb
            have hre := (hall_fin0 s b).resolve_left (Finset.mem_filter.mp hb).2
            have hca : Matrix.trace (P_fin p s b * K) = (a : ℂ) := Complex.ext hre (hPfin_im s b)
            rw [hca]
          change (∑ b ∈ S_s s, _) + _ = _
          rw [h0, zero_add, h1]
          have hsplit := Finset.sum_filter_add_sum_filter_not Finset.univ
            (fun b => (Matrix.trace (P_fin p s b * K)).re = 0) (f := fun b => (a : ℂ) • P_fin p s b)
          change (∑ b ∈ S_s s, (a : ℂ) • P_fin p s b) + _ = _ at hsplit
          rw [← hsplit]; abel
        have hrec := mub_reconstruction hp_odd K
        rw [hinf_eq] at hrec
        simp only [hfin_eq, smul_sub, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, ZMod.card,
          ← Nat.cast_smul_eq_nsmul ℂ, smul_smul] at hrec
        -- (a : ℂ) • 1 + p • (a : ℂ) • 1 - Tr(K) • 1 = 1 (since a (p + 1) = r + 1)!
        have hcoeff1 : (a : ℂ) • (1 : Matrix (ZMod p) (ZMod p) ℂ) +
            ((p : ℂ) * (a : ℂ)) • (1 : Matrix (ZMod p) (ZMod p) ℂ) -
            (Matrix.trace K) • (1 : Matrix (ZMod p) (ZMod p) ℂ) = 1 := by
          rw [← add_smul, ← sub_smul]
          have : (a : ℂ) + (p : ℂ) * (a : ℂ) - Matrix.trace K = 1 := by linear_combination ha_eq
          rw [this, one_smul]
        rw [hrec, smul_add]
        calc (a : ℂ) • 1 - (a : ℂ) • ∑ j ∈ Z_inf, P_inf p j +
              (((p : ℂ) * (a : ℂ)) • 1 - ∑ x : ZMod p, (a : ℂ) • ∑ b ∈ S_s x, P_fin p x b) -
              Matrix.trace K • 1
            = ((a : ℂ) • 1 + ((p : ℂ) * (a : ℂ)) • 1 - Matrix.trace K • 1) -
              ((a : ℂ) • ∑ j ∈ Z_inf, P_inf p j + ∑ x : ZMod p, (a : ℂ) • ∑ b ∈ S_s x, P_fin p x b) := by abel
          _ = 1 - ((a : ℂ) • ∑ j ∈ Z_inf, P_inf p j + ∑ x : ZMod p, (a : ℂ) • ∑ b ∈ S_s x, P_fin p x b) := by rw [hcoeff1]
          _ = 1 - ((a : ℂ) • ∑ j ∈ Z_inf, P_inf p j + (a : ℂ) • ∑ x : ZMod p, ∑ b ∈ S_s x, P_fin p x b) := by
                rw [← Finset.smul_sum]
      -- Zero diagonal of a positive projection forces the entire row to vanish!
      have hrow0 : ∀ x ∈ Z_inf, ∀ y : ZMod p, K x y = 0 := by
        intro x hx y
        have hxx : K x x = 0 := by
          have hre := (Finset.mem_filter.mp hx).2
          rw [hPinf_tr] at hre
          exact Complex.ext hre (hK_diag_re x)
        have hsum : ∑ u : ZMod p, Complex.normSq (K x u) = 0 := by
          have h1 : ((∑ u : ZMod p, Complex.normSq (K x u) : ℝ) : ℂ) = (K * Kᴴ) x x := by
            simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Complex.ofReal_sum]
            apply Finset.sum_congr rfl; intro u _; exact (Complex.mul_conj _).symm
          rw [hK_herm, hK_idem, hxx] at h1
          exact_mod_cast h1
        have hy0 : Complex.normSq (K x y) = 0 :=
          le_antisymm (by linarith [Finset.single_le_sum (fun u _ => Complex.normSq_nonneg (K x u)) (Finset.mem_univ y)])
            (Complex.normSq_nonneg _)
        exact Complex.normSq_eq_zero.mp hy0
      -- Eq. H.11: for x ∈ Z_inf and y ≠ x, ∑_{s, b ∈ S_s s} χ((x - y)(s(x + y) + b)) = 0!
      have hline_sum : ∀ x ∈ Z_inf, ∀ y : ZMod p, y ≠ x →
          ∑ s : ZMod p, ∑ b ∈ S_s s, chi p ((x - y) * (s * (x + y) + b)) = 0 := by
        intro x hx y hyx
        have hKxy : K x y = 0 := hrow0 x hx y
        have hentry := congr_fun (congr_fun hK_zero_rec x) y
        rw [hKxy] at hentry
        simp only [Matrix.sub_apply, Matrix.one_apply, Matrix.smul_apply, Matrix.add_apply, Matrix.sum_apply,
          smul_eq_mul, if_neg (Ne.symm hyx), zero_sub] at hentry
        have hinf0 : ∑ j ∈ Z_inf, P_inf p j x y = 0 := by
          apply Finset.sum_eq_zero; intro j _
          simp [P_inf, show ¬(x = j ∧ y = j) from fun ⟨h1, h2⟩ => hyx (h2.trans h1.symm)]
        rw [hinf0, zero_add] at hentry
        simp only [P_fin_apply, ← Finset.mul_sum] at hentry
        have hmul0 : (a : ℂ) * ((p : ℝ) : ℂ)⁻¹ *
            ∑ s : ZMod p, ∑ b ∈ S_s s, chi p (s * (x ^ 2 - y ^ 2) + b * (x - y)) = 0 := by
          linear_combination hentry
        have ha_ne : (a : ℂ) * ((p : ℝ) : ℂ)⁻¹ ≠ 0 :=
          mul_ne_zero (by exact_mod_cast ne_of_gt ha_pos) (inv_ne_zero (by exact_mod_cast hp.out.ne_zero))
        have h0 := (mul_eq_zero.mp hmul0).resolve_left ha_ne
        have hrewrite : ∀ s b : ZMod p, s * (x ^ 2 - y ^ 2) + b * (x - y) = (x - y) * (s * (x + y) + b) :=
          fun s b => by ring
        simpa only [hrewrite] using h0
      -- Define indicator 1_S(s, b) and compute its 2D discrete Fourier coefficients F(u, t):
      let indS : ZMod p → ZMod p → ℂ := fun s b => if b ∈ S_s s then 1 else 0
      let F : ZMod p → ZMod p → ℂ := fun u t =>
        ∑ s : ZMod p, ∑ b : ZMod p, indS s b * chi p (u * s + t * b)
      -- 1) Vertical direction (t = 0, u ≠ 0): F u 0 = 0!
      have hF_vert : ∀ u : ZMod p, u ≠ 0 → F u 0 = 0 := by
        intro u hu
        dsimp [F, indS]
        have hinner : ∀ s : ZMod p, (∑ b : ZMod p, (if b ∈ S_s s then (1 : ℂ) else 0) * chi p (u * s + 0 * b)) =
            (Z_inf.card : ℂ) * chi p (u * s) := by
          intro s
          simp only [zero_mul, add_zero, ite_mul, one_mul, zero_mul, ← Finset.sum_filter]
          rw [Finset.sum_const, Finset.filter_mem_eq_inter, Finset.univ_inter, hz_fin s, nsmul_eq_mul]
        simp only [hinner, ← Finset.mul_sum, sum_chi_mul, if_neg hu, mul_zero]
      -- 2) Every direction (t * m, t) with t ≠ 0 and m ≠ 2 * x (for any x ∈ Z_inf) vanishes!
      have hF_dir : ∀ x ∈ Z_inf, ∀ m : ZMod p, m ≠ 2 * x → ∀ t : ZMod p, t ≠ 0 → F (t * m) t = 0 := by
        intro x hx m hm t ht
        let y : ZMod p := m - x
        have hyx : y ≠ x := by intro h; apply hm; dsimp [y] at h; linear_combination h
        have hxy_ne : x - y ≠ 0 := sub_ne_zero.mpr (Ne.symm hyx)
        have hls := hline_sum x hx y hyx
        have hxy_add : x + y = m := by dsimp [y]; ring
        rw [hxy_add] at hls
        -- Group by c = (x - y) * (s * m + b) to apply rational_sum_chi_eq_zero_imp_const!
        let N : ZMod p → ℚ := fun c =>
          ∑ s : ZMod p, ∑ b ∈ S_s s, if (x - y) * (s * m + b) = c then (1 : ℚ) else 0
        have hN_sum : ∑ c : ZMod p, (N c : ℂ) * chi p c = 0 := by
          have heq : ∑ c : ZMod p, (N c : ℂ) * chi p c =
              ∑ s : ZMod p, ∑ b ∈ S_s s, chi p ((x - y) * (s * m + b)) := by
            dsimp [N]
            simp only [Rat.cast_sum, apply_ite (Rat.cast : ℚ → ℂ), Rat.cast_one, Rat.cast_zero, Finset.sum_mul]
            rw [Finset.sum_comm]
            apply Finset.sum_congr rfl; intro s _
            rw [Finset.sum_comm]
            apply Finset.sum_congr rfl; intro b _
            rw [Finset.sum_eq_single ((x - y) * (s * m + b))]
            · simp
            · intro c _ hc; simp [Ne.symm hc]
            · intro h; exact absurd (Finset.mem_univ _) h
          rw [heq, hls]
        have hN_const := rational_sum_chi_eq_zero_imp_const N hN_sum
        -- Now evaluate F (t * m) t = ∑ c, (N c : ℂ) * chi p ((t * (x - y)⁻¹) * c) = 0!
        have hF_eq : F (t * m) t = ∑ c : ZMod p, (N c : ℂ) * chi p ((t * (x - y)⁻¹) * c) := by
          symm
          dsimp [F, indS, N]
          simp only [Rat.cast_sum, apply_ite (Rat.cast : ℚ → ℂ), Rat.cast_one, Rat.cast_zero, Finset.sum_mul]
          rw [Finset.sum_comm]
          apply Finset.sum_congr rfl; intro s _
          rw [Finset.sum_comm]
          have hsplit : ∑ b : ZMod p, (if b ∈ S_s s then (1 : ℂ) else 0) * chi p (t * m * s + t * b) =
              ∑ b ∈ S_s s, chi p (t * m * s + t * b) := by
            simp only [ite_mul, one_mul, zero_mul, ← Finset.sum_filter, Finset.filter_mem_eq_inter, Finset.univ_inter]
          rw [hsplit]
          apply Finset.sum_congr rfl; intro b _
          rw [Finset.sum_eq_single ((x - y) * (s * m + b))]
          · simp only [↓reduceIte, one_mul]
            congr 1
            have : (x - y)⁻¹ * (x - y) = 1 := inv_mul_cancel₀ hxy_ne
            calc t * (x - y)⁻¹ * ((x - y) * (s * m + b)) = t * ((x - y)⁻¹ * (x - y)) * (s * m + b) := by ring
              _ = t * 1 * (s * m + b) := by rw [this]
              _ = t * m * s + t * b := by ring
          · intro c _ hc; simp [Ne.symm hc]
          · intro h; exact absurd (Finset.mem_univ _) h
        rw [hF_eq]
        have hconst_c : ∀ c : ZMod p, (N c : ℂ) = (N 0 : ℂ) := fun c => by exact_mod_cast hN_const c 0
        simp only [hconst_c, ← Finset.mul_sum, sum_chi_mul]
        have hne : t * (x - y)⁻¹ ≠ 0 := mul_ne_zero ht (inv_ne_zero hxy_ne)
        simp [hne]
      -- 2D Discrete Fourier Inversion on ZMod p × ZMod p:
      have hFourier_inv : ∀ s b : ZMod p,
          ((p : ℝ) : ℂ) * ((p : ℝ) : ℂ) * indS s b =
          ∑ u : ZMod p, ∑ t : ZMod p, F u t * star (chi p (u * s + t * b)) := by
        intro s b
        dsimp [F]
        simp only [Finset.sum_mul]
        trans (∑ s' : ZMod p, ∑ b' : ZMod p, indS s' b' *
          ((∑ u : ZMod p, chi p ((s' - s) * u)) * (∑ t : ZMod p, chi p ((b' - b) * t))))
        · rw [Finset.sum_eq_single s]
          · rw [Finset.sum_eq_single b]
            · simp [sum_chi_mul, chi_zero]; ring
            · intro b' _ hb'; simp [sum_chi_mul, sub_ne_zero.mpr hb']
            · intro h; exact absurd (Finset.mem_univ _) h
          · intro s' _ hs'; apply Finset.sum_eq_zero; intro b' _
            simp [sum_chi_mul, sub_ne_zero.mpr hs']
          · intro h; exact absurd (Finset.mem_univ _) h
        · symm
          -- Swap (u, t) and (s', b') sums:
          rw [Finset.sum_comm]
          trans (∑ t : ZMod p, ∑ s' : ZMod p, ∑ b' : ZMod p, ∑ u : ZMod p,
              indS s' b' * chi p (u * s' + t * b') * star (chi p (u * s + t * b)))
          · apply Finset.sum_congr rfl; intro t _
            rw [Finset.sum_comm]
            apply Finset.sum_congr rfl; intro s' _
            rw [Finset.sum_comm]; rfl
          · rw [Finset.sum_comm]
            apply Finset.sum_congr rfl; intro s' _
            rw [Finset.sum_comm]
            apply Finset.sum_congr rfl; intro b' _
            rw [Finset.sum_comm]
            rw [Finset.sum_mul, Finset.mul_sum]
            apply Finset.sum_congr rfl; intro u _
            rw [Finset.mul_sum, Finset.mul_sum]
            apply Finset.sum_congr rfl; intro t _
            have hchi : chi p (u * s' + t * b') * star (chi p (u * s + t * b)) =
                chi p ((s' - s) * u) * chi p ((b' - b) * t) := by
              rw [← chi_sub, ← chi_add]; congr 1; ring
            linear_combination indS s' b' * hchi
      -- Show Z_inf.card = 1 (if ≥ 2, every (u, t) ≠ (0, 0) has F u t = 0 ⇒ indS constant ⇒ contradiction):
      have hz_eq_one : Z_inf.card = 1 := by
        by_contra hne1
        have hge2 : 2 ≤ Z_inf.card := by omega
        obtain ⟨x₁, hx₁, x₂, hx₂, hx12⟩ := Finset.one_lt_card.mp (by omega : 1 < Z_inf.card)
        have hF_zero : ∀ u t : ZMod p, (u ≠ 0 ∨ t ≠ 0) → F u t = 0 := by
          intro u t hut
          by_cases ht : t = 0
          · subst ht; exact hF_vert u (hut.resolve_right (by simp))
          · let m : ZMod p := u * t⁻¹
            have hum : u = t * m := by dsimp [m]; rw [mul_comm t, mul_assoc, inv_mul_cancel₀ ht, mul_one]
            by_cases hm1 : m = 2 * x₁
            · have hm2 : m ≠ 2 * x₂ := by
                rw [hm1]; intro h; exact hx12 (mul_left_cancel₀ h2_ne h)
              rw [hum]; exact hF_dir x₂ hx₂ m hm2 t ht
            · rw [hum]; exact hF_dir x₁ hx₁ m hm1 t ht
        have hind_const : ∀ s b : ZMod p, ((p : ℝ) : ℂ) * ((p : ℝ) : ℂ) * indS s b = F 0 0 := by
          intro s b
          rw [hFourier_inv s b, Finset.sum_eq_single (0 : ZMod p)]
          · rw [Finset.sum_eq_single (0 : ZMod p)]
            · simp [chi_zero]
            · intro t _ ht; simp [hF_zero 0 t (Or.inr ht)]
            · intro h; exact absurd (Finset.mem_univ _) h
          · intro u _ hu; apply Finset.sum_eq_zero; intro t _; simp [hF_zero u t (Or.inl hu)]
          · intro h; exact absurd (Finset.mem_univ _) h
        -- Pick b₁ ∈ S_s 0 and b₂ ∉ S_s 0 (exist since 0 < (S_s 0).card < p):
        have hcard0 : (S_s 0).card = Z_inf.card := hz_fin 0
        obtain ⟨b₁, hb₁⟩ := Finset.card_pos.mp (by omega : 0 < (S_s 0).card)
        have hnot_univ : S_s 0 ≠ Finset.univ := fun h => by
          have := congr_arg Finset.card h; rw [Finset.card_univ, ZMod.card, hcard0] at this; omega
        obtain ⟨b₂, hb₂⟩ : ∃ b₂ : ZMod p, b₂ ∉ S_s 0 := by
          by_contra hall; push Not at hall; exact hnot_univ (Finset.eq_univ_of_forall hall)
        have heq := (hind_const 0 b₁).trans (hind_const 0 b₂).symm
        dsimp [indS] at heq
        rw [if_pos hb₁, if_neg hb₂, mul_one, mul_zero] at heq
        have hp_ne : ((p : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hp.out.ne_zero
        exact mul_ne_zero hp_ne hp_ne heq
      -- Now Z_inf = {x₀}! Deduce r = (p - 1)/2, a = 1/2, and S = {(s, b) | 2 x₀ s + b = b₀}!
      obtain ⟨x₀, hx₀_eq⟩ := Finset.card_eq_one.mp hz_eq_one
      have hx₀_mem : x₀ ∈ Z_inf := by rw [hx₀_eq]; exact Finset.mem_singleton_self x₀
      have hr_val : r = ((p : ℝ) - 1) / 2 := by
        rw [hz_eq_one, Nat.cast_one] at hz_inf
        have h1 : ((p : ℝ) - 1) * (r + 1) = r * ((p : ℝ) + 1) := by
          have := congr_arg (· * ((p : ℝ) + 1)) hz_inf
          dsimp [a] at this
          rwa [mul_assoc, div_mul_cancel₀ _ (ne_of_gt hp1_pos)] at this
        linarith
      have ha_val : a = 1 / 2 := by
        dsimp [a]; rw [hr_val]; field_simp [ne_of_gt hp1_pos]; ring
      -- Only frequencies (2 * x₀ * t, t) survive in F:
      have hF_only : ∀ u t : ZMod p, u ≠ 2 * x₀ * t → F u t = 0 := by
        intro u t hut
        by_cases ht : t = 0
        · subst ht; rw [mul_zero] at hut; exact hF_vert u hut
        · let m : ZMod p := u * t⁻¹
          have hum : u = t * m := by dsimp [m]; rw [mul_comm t, mul_assoc, inv_mul_cancel₀ ht, mul_one]
          have hm : m ≠ 2 * x₀ := by
            intro h; apply hut; rw [hum, h]; ring
          rw [hum]; exact hF_dir x₀ hx₀_mem m hm t ht
      -- Therefore indS s b depends ONLY on 2 * x₀ * s + b!
      have hind_inv : ∀ s₁ b₁ s₂ b₂ : ZMod p, 2 * x₀ * s₁ + b₁ = 2 * x₀ * s₂ + b₂ → indS s₁ b₁ = indS s₂ b₂ := by
        intro s₁ b₁ s₂ b₂ hline
        have hmul : ((p : ℝ) : ℂ) * ((p : ℝ) : ℂ) * indS s₁ b₁ = ((p : ℝ) : ℂ) * ((p : ℝ) : ℂ) * indS s₂ b₂ := by
          rw [hFourier_inv s₁ b₁, hFourier_inv s₂ b₂]
          rw [Finset.sum_comm]
          symm; rw [Finset.sum_comm]; symm
          apply Finset.sum_congr rfl; intro t _
          rw [Finset.sum_eq_single (2 * x₀ * t), Finset.sum_eq_single (2 * x₀ * t)]
          · congr 3
            calc 2 * x₀ * t * s₁ + t * b₁ = t * (2 * x₀ * s₁ + b₁) := by ring
              _ = t * (2 * x₀ * s₂ + b₂) := by rw [hline]
              _ = 2 * x₀ * t * s₂ + t * b₂ := by ring
          · intro u _ hu; simp [hF_only u t hu]
          · intro h; exact absurd (Finset.mem_univ _) h
          · intro u _ hu; simp [hF_only u t hu]
          · intro h; exact absurd (Finset.mem_univ _) h
        have hp_ne : ((p : ℝ) : ℂ) ≠ 0 := by exact_mod_cast hp.out.ne_zero
        exact mul_left_cancel₀ (mul_ne_zero hp_ne hp_ne) hmul
      -- Since (S_s 0).card = 1, pick the unique b₀ ∈ S_s 0!
      have hcard0 : (S_s 0).card = 1 := by rw [hz_fin 0, hz_eq_one]
      obtain ⟨b₀, hb₀_eq⟩ := Finset.card_eq_one.mp hcard0
      have hb₀_mem : b₀ ∈ S_s 0 := by rw [hb₀_eq]; exact Finset.mem_singleton_self b₀
      have hS_eq : ∀ s : ZMod p, S_s s = {b₀ - 2 * x₀ * s} := by
        intro s
        have hmem : b₀ - 2 * x₀ * s ∈ S_s s := by
          have h := hind_inv s (b₀ - 2 * x₀ * s) 0 b₀ (by ring)
          dsimp [indS] at h
          rw [if_pos hb₀_mem] at h
          by_contra hnot
          rw [if_neg hnot] at h
          exact zero_ne_one h
        have hcard_s : (S_s s).card = 1 := by rw [hz_fin s, hz_eq_one]
        exact (Finset.eq_singleton_iff_unique_mem.mpr ⟨hmem, fun b hb => by
          have hsub : {b, b₀ - 2 * x₀ * s} ⊆ S_s s := Finset.insert_subset hb (Finset.singleton_subset_iff.mpr hmem)
          by_contra hne
          have h2 : 2 ≤ (S_s s).card := by
            have := Finset.card_le_card hsub
            rwa [Finset.card_pair hne] at this
          omega⟩)
      -- Plug Z_inf = {x₀}, S_s s = {b₀ - 2 x₀ s}, a = 1/2 into hK_zero_rec to get displacedOddParity p x₀ b₀!
      refine ⟨x₀, b₀, ?_, hr_val⟩
      ext x y
      rw [hK_zero_rec, hx₀_eq, ha_val]
      simp only [displacedOddParity, Matrix.sub_apply, Matrix.one_apply, Matrix.smul_apply, Matrix.add_apply,
        Matrix.sum_apply, Matrix.of_apply, smul_eq_mul, Finset.sum_singleton, hS_eq]
      have hp_inv : ((p : ℝ) : ℂ)⁻¹ * (p : ℂ) = 1 := by
        have : ((p : ℝ) : ℂ) = (p : ℂ) := by simp
        rw [this, inv_mul_cancel₀ (by exact_mod_cast hp.out.ne_zero)]
      by_cases hxy : x = y
      · subst hxy
        have hdiag_fin : (∑ s : ZMod p, P_fin p s (b₀ - 2 * x₀ * s) x x) = 1 := by
          simp only [P_fin_apply, sub_self, mul_zero, add_zero, chi_zero, mul_one,
            Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul]
          rw [mul_comm]; exact hp_inv
        have h2eq : (x + x = 2 * x₀) ↔ (x = x₀) := by
          constructor
          · intro h; apply mul_left_cancel₀ h2_ne; linear_combination h
          · intro h; rw [h]; ring
        rw [hdiag_fin, if_pos rfl, P_inf, Matrix.of_apply]
        by_cases hx : x = x₀
        · have hx2 : x + x = 2 * x₀ := h2eq.mpr hx
          rw [if_pos hx2]; simp [hx, chi_zero]; ring
        · have hx2 : x + x ≠ 2 * x₀ := mt h2eq.mp hx
          simp [hx, hx2]; ring
      · have hinf0 : P_inf p x₀ x y = 0 := by
          simp [P_inf, show ¬(x = x₀ ∧ y = x₀) from fun ⟨h1, h2⟩ => hxy (h1.trans h2.symm)]
        have hoff_fin : (∑ s : ZMod p, P_fin p s (b₀ - 2 * x₀ * s) x y) =
            if x + y = 2 * x₀ then chi p (b₀ * (x - y)) else 0 := by
          simp only [P_fin_apply, ← Finset.mul_sum]
          have hterm : ∀ s : ZMod p, chi p (s * (x ^ 2 - y ^ 2) + (b₀ - 2 * x₀ * s) * (x - y)) =
              chi p (b₀ * (x - y)) * chi p (((x - y) * (x + y - 2 * x₀)) * s) := fun s => by
            rw [← chi_add]; congr 1; ring
          simp only [hterm, ← Finset.mul_sum, sum_chi_mul]
          by_cases hline : x + y = 2 * x₀
          · have h0 : (x - y) * (x + y - 2 * x₀) = 0 := by rw [hline, sub_self, mul_zero]
            rw [if_pos h0, if_pos hline]; linear_combination chi p (b₀ * (x - y)) * hp_inv
          · have hne : (x - y) * (x + y - 2 * x₀) ≠ 0 :=
              mul_ne_zero (sub_ne_zero.mpr hxy) (sub_ne_zero.mpr hline)
            rw [if_neg hne, if_neg hline, mul_zero, mul_zero]
        rw [hinf0, zero_add, hoff_fin, if_neg hxy, zero_sub]
        by_cases hline : x + y = 2 * x₀ <;> simp [hline]

/-- **Paper II, Theorem H.5 (Converse / Feasibility of Displaced Odd-Parity Projections):**
    For EVERY odd prime `p` and EVERY `x₀, b₀ : ZMod p`, `displacedOddParity p x₀ b₀` is
    Hermitian, idempotent, has trace `(p - 1) / 2`, and satisfies the MUB overlap cap across
    all `p + 1` Weyl MUBs. -/
theorem displacedOddParity_feasible (hp_odd : p ≠ 2) (x₀ b₀ : ZMod p) :
    let K := displacedOddParity p x₀ b₀
    Kᴴ = K ∧
    K * K = K ∧
    (Matrix.trace K).re = ((p : ℝ) - 1) / 2 ∧
    (∀ j : ZMod p,
      0 ≤ (Matrix.trace (P_inf p j * K)).re ∧
      (Matrix.trace (P_inf p j * K)).re ≤ ((Matrix.trace K).re + 1) / ((p : ℝ) + 1)) ∧
    (∀ s b : ZMod p,
      0 ≤ (Matrix.trace (P_fin p s b * K)).re ∧
      (Matrix.trace (P_fin p s b * K)).re ≤ ((Matrix.trace K).re + 1) / ((p : ℝ) + 1)) := by
  intro K
  haveI : NeZero p := ⟨hp.out.ne_zero⟩
  have hp_pos : (0 : ℝ) < (p : ℝ) := by exact_mod_cast hp.out.pos
  have hp1_pos : (0 : ℝ) < (p : ℝ) + 1 := by linarith
  have h2_ne : (2 : ZMod p) ≠ 0 := by
    intro h2
    have hdvd : p ∣ 2 := (ZMod.natCast_eq_zero_iff 2 p).mp (by simpa using h2)
    exact hp_odd (le_antisymm (Nat.le_of_dvd (by norm_num) hdvd) hp.out.two_le)
  have h2eq : ∀ x : ZMod p, (x + x = 2 * x₀) ↔ (x = x₀) := by
    intro x
    constructor
    · intro h; apply mul_left_cancel₀ h2_ne; linear_combination h
    · intro h; rw [h]; ring
  let U : Matrix (ZMod p) (ZMod p) ℂ :=
    Matrix.of fun x y => if x + y = 2 * x₀ then chi p (b₀ * (x - y)) else 0
  have hK_eq : K = ((1 / 2 : ℝ) : ℂ) • (1 - U) := by
    ext x y; simp [K, U, displacedOddParity, Matrix.one_apply]
  have hU_herm : Uᴴ = U := by
    ext x y
    simp only [U, Matrix.conjTranspose_apply, Matrix.of_apply, apply_ite star, star_zero,
      add_comm y x, ← chi_neg]
    congr 2; ring
  have hU_sq : U * U = 1 := by
    ext x z
    simp only [U, Matrix.mul_apply, Matrix.of_apply, Matrix.one_apply]
    rw [Finset.sum_eq_single (2 * x₀ - x)]
    · have h1 : x + (2 * x₀ - x) = 2 * x₀ := by ring
      have h2 : (2 * x₀ - x + z = 2 * x₀) ↔ (x = z) := by
        constructor
        · intro h; linear_combination -h
        · intro h; rw [h]; ring
      rw [if_pos h1]
      by_cases hxz : x = z
      · rw [if_pos (h2.mpr hxz), if_pos hxz, ← chi_add]
        have h0 : b₀ * (x - (2 * x₀ - x)) + b₀ * (2 * x₀ - x - z) = 0 := by rw [hxz]; ring
        rw [h0, chi_zero]
      · rw [if_neg (mt h2.mp hxz), if_neg hxz, mul_zero]
    · intro y _ hy
      have hne : x + y ≠ 2 * x₀ := fun h => hy (by linear_combination h)
      rw [if_neg hne, zero_mul]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hTrU : Matrix.trace U = 1 := by
    simp only [Matrix.trace, Matrix.diag, U, Matrix.of_apply]
    rw [Finset.sum_eq_single x₀]
    · rw [if_pos (by ring), sub_self, mul_zero, chi_zero]
    · intro x _ hx; rw [if_neg (mt (h2eq x).mp hx)]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hTrK : Matrix.trace K = (((p : ℝ) - 1) / 2 : ℂ) := by
    rw [hK_eq, Matrix.trace_smul, Matrix.trace_sub, Matrix.trace_one, hTrU, ZMod.card]
    simp only [smul_eq_mul]; push_cast; ring
  have hTrK_re : (Matrix.trace K).re = ((p : ℝ) - 1) / 2 := by
    rw [hTrK]; simp
  have hcap_val : ((Matrix.trace K).re + 1) / ((p : ℝ) + 1) = 1 / 2 := by
    rw [hTrK_re]; field_simp [ne_of_gt hp1_pos]; ring
  refine ⟨?_, ?_, hTrK_re, ?_, ?_⟩
  · rw [hK_eq, Matrix.conjTranspose_smul, Matrix.conjTranspose_sub, Matrix.conjTranspose_one, hU_herm]
    simp [Complex.star_def]
  · rw [hK_eq, Matrix.smul_mul, Matrix.mul_smul, smul_smul, Matrix.sub_mul, Matrix.one_mul,
        Matrix.mul_sub, Matrix.mul_one, hU_sq]
    ext x y; simp; ring
  · intro j
    rw [hcap_val]
    have htr : Matrix.trace (P_inf p j * K) = K j j := by
      simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, P_inf, Matrix.of_apply]
      rw [Finset.sum_eq_single j]
      · rw [Finset.sum_eq_single j]
        · simp
        · intro v _ hv; simp [hv]
        · intro h; exact absurd (Finset.mem_univ _) h
      · intro u _ hu; apply Finset.sum_eq_zero; intro v _; simp [hu]
      · intro h; exact absurd (Finset.mem_univ _) h
    rw [htr]
    simp only [K, displacedOddParity, Matrix.smul_apply, Matrix.of_apply, smul_eq_mul, ↓reduceIte,
      sub_self, mul_zero, chi_zero]
    by_cases hj : j + j = 2 * x₀
    · rw [if_pos hj]; norm_num
    · rw [if_neg hj]; norm_num
  · intro s b
    rw [hcap_val]
    have htr_P : Matrix.trace (P_fin p s b) = 1 := by
      simp only [Matrix.trace, Matrix.diag, P_fin_apply, sub_self, mul_zero, add_zero, chi_zero,
        mul_one, Finset.sum_const, Finset.card_univ, ZMod.card, nsmul_eq_mul]
      have : ((p : ℝ) : ℂ) = (p : ℂ) := by simp
      rw [this, mul_inv_cancel₀ (by exact_mod_cast hp.out.ne_zero)]
    have htr_PU : Matrix.trace (P_fin p s b * U) = if 2 * s * x₀ + b - b₀ = 0 then 1 else 0 := by
      simp only [Matrix.trace, Matrix.diag, Matrix.mul_apply, P_fin_apply, U, Matrix.of_apply]
      have hinner : ∀ x : ZMod p,
          (∑ y : ZMod p, ((p : ℝ) : ℂ)⁻¹ * chi p (s * (x ^ 2 - y ^ 2) + b * (x - y)) *
            if y + x = 2 * x₀ then chi p (b₀ * (y - x)) else 0) =
          ((p : ℝ) : ℂ)⁻¹ * chi p ((2 * (2 * s * x₀ + b - b₀)) * (x - x₀)) := by
        intro x
        rw [Finset.sum_eq_single (2 * x₀ - x)]
        · rw [if_pos (by ring), mul_assoc, ← chi_add]
          congr 2; ring
        · intro y _ hy
          have hne : y + x ≠ 2 * x₀ := fun h => hy (by linear_combination h)
          rw [if_neg hne, mul_zero]
        · intro h; exact absurd (Finset.mem_univ _) h
      simp only [hinner, ← Finset.mul_sum]
      have hshift : ∑ x : ZMod p, chi p ((2 * (2 * s * x₀ + b - b₀)) * (x - x₀)) =
          ∑ u : ZMod p, chi p ((2 * (2 * s * x₀ + b - b₀)) * u) :=
        Fintype.sum_equiv (Equiv.subRight x₀) _ _ (fun x => rfl)
      rw [hshift, sum_chi_mul]
      have h2zero : (2 * (2 * s * x₀ + b - b₀) = 0) ↔ (2 * s * x₀ + b - b₀ = 0) :=
        ⟨fun h => (mul_eq_zero.mp h).resolve_left h2_ne, fun h => by rw [h, mul_zero]⟩
      by_cases hc : 2 * s * x₀ + b - b₀ = 0
      · rw [if_pos (h2zero.mpr hc), if_pos hc]
        have : ((p : ℝ) : ℂ) = (p : ℂ) := by simp
        rw [this, inv_mul_cancel₀ (by exact_mod_cast hp.out.ne_zero)]
      · rw [if_neg (mt h2zero.mp hc), if_neg hc, mul_zero]
    have htr_PK : Matrix.trace (P_fin p s b * K) =
        ((1 / 2 : ℝ) : ℂ) * (1 - if 2 * s * x₀ + b - b₀ = 0 then (1 : ℂ) else 0) := by
      rw [hK_eq, Matrix.mul_smul, Matrix.trace_smul, Matrix.mul_sub, Matrix.mul_one,
          Matrix.trace_sub, htr_P, htr_PU, smul_eq_mul]
    rw [htr_PK]
    by_cases hc : 2 * s * x₀ + b - b₀ = 0
    · rw [if_pos hc]; norm_num
    · rw [if_neg hc]; norm_num

end OddPrimeMUB

end FiniteQuantumResources.Target5
