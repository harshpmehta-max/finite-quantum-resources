import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Analysis.Complex.Exponential
import Mathlib.NumberTheory.Real.Irrational
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Trace
import Mathlib.RingTheory.Polynomial.GaussLemma
import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic

/-!
# Target 1: Paper II, Theorem D.1 — Dykema–Juschenko Example 4.3 Exact Boundary & Non-Attainment

Cross-reference: `papers/source/Paper_II_Verify.tex`, Appendix D (`\label{app:boundary}`),
Theorem D.1 (`\label{m2:prop:visibility}`), Eq. (D.1) (`\label{m2:eq:four-slack}`).

## Contents
1. `sum_of_squares_identity` & `sum_of_squares_le_one`: Exact sum-of-squares identity Eq. (D.1)
   for arbitrary finite probability laws.
2. `scalar_phase_moments_eq`: Exact reduction of complex scalar-phase overlaps `(C, D, R, S)`
   to principal angles `(f, g, H, K, δ)`.
3. `cubicPoly`, `crossing_iff_cubic`, `exists_unique_aStar`: Exact equivalence with the cubic
   `(1 + √2) t³ - 4 t² - 2√2 t + 4 = 0`, uniqueness of the root `a_* ∈ [0, 1]`, and `0.89 < a_* < 0.90`.
4. `four_atom_realization`: Explicit 4-atom unit-modulus scalar realization attaining the gauged
   Gram matrix `X_{a_*}` with zero error.
5. `annihilatorPoly_eval_wStar`, `annihilatorPoly_isPrimitive`, `annihilatorPoly_irreducible`,
   `wStar_irrational`: Proof that `w_* = a_*² cos²(π/8)` is a root of the primitive degree-6
   irreducible polynomial `2w⁶ - 40w⁵ + 156w⁴ - 204w³ + 106w² - 20w + 1 = 0` and is irrational.
6. `matrix_projection_normalized_trace_ne_wStar`: Non-attainment of `w_*` as the normalized
   trace of any finite-dimensional complex matrix projection `P² = P`.
-/

namespace FiniteQuantumResources.Target1

open Real Complex Polynomial BigOperators

/-! ### Part 1: Sum-of-Squares Identity (Paper II, Eq. D.1) -/

/-- Exact algebraic sum-of-squares identity (Paper II, Eq. D.1 / `\label{m2:eq:four-slack}`). -/
theorem sum_of_squares_identity {ι : Type*} [Fintype ι] (μ : ι → ℝ) (hμ_sum : ∑ i, μ i = 1)
    (θ φ δ : ι → ℝ)
    (hα : ∑ i, μ i * (Real.cos (θ i / 2)) ^ 2 ≠ 0)
    (hβ : ∑ i, μ i * (Real.sin (φ i / 2)) ^ 2 ≠ 0) :
    let f := fun i => Real.cos (θ i / 2)
    let K := fun i => Real.sin (θ i / 2)
    let H := fun i => Real.cos (φ i / 2)
    let g := fun i => Real.sin (φ i / 2)
    let α₀ := ∑ i, μ i * (f i) ^ 2
    let β₀ := ∑ i, μ i * (g i) ^ 2
    let a := ∑ i, μ i * (f i * H i * Real.cos (δ i))
    let b := ∑ i, μ i * (g i * K i * Real.sin (δ i))
    1 - a ^ 2 / α₀ - b ^ 2 / β₀ =
      ∑ i, μ i * ((H i * Real.cos (δ i) - a * f i / α₀) ^ 2 +
                  (K i * Real.sin (δ i) - b * g i / β₀) ^ 2) +
      ∑ i, μ i * ((g i) ^ 2 * (Real.cos (δ i)) ^ 2 +
                  (f i) ^ 2 * (Real.sin (δ i)) ^ 2) := by
  intro f K H g α₀ β₀ a b
  have h1 : ∀ i,
      (H i * Real.cos (δ i) - a * f i / α₀) ^ 2 +
      (K i * Real.sin (δ i) - b * g i / β₀) ^ 2 +
      ((g i) ^ 2 * (Real.cos (δ i)) ^ 2 + (f i) ^ 2 * (Real.sin (δ i)) ^ 2) =
      1 - 2 * (a / α₀) * (f i * H i * Real.cos (δ i)) + (a / α₀) ^ 2 * (f i) ^ 2
        - 2 * (b / β₀) * (g i * K i * Real.sin (δ i)) + (b / β₀) ^ 2 * (g i) ^ 2 := by
    intro i
    have hθ : (f i) ^ 2 + (K i) ^ 2 = 1 := by
      dsimp [f, K]; exact Real.cos_sq_add_sin_sq (θ i / 2)
    have hφ : (H i) ^ 2 + (g i) ^ 2 = 1 := by
      dsimp [H, g]; exact Real.cos_sq_add_sin_sq (φ i / 2)
    have hδ : (Real.cos (δ i)) ^ 2 + (Real.sin (δ i)) ^ 2 = 1 := Real.cos_sq_add_sin_sq (δ i)
    linear_combination
      (Real.cos (δ i)) ^ 2 * hφ + (Real.sin (δ i)) ^ 2 * hθ + hδ
  rw [← Finset.sum_add_distrib]
  have hcomb :
      ∑ i, (μ i * ((H i * Real.cos (δ i) - a * f i / α₀) ^ 2 +
                   (K i * Real.sin (δ i) - b * g i / β₀) ^ 2) +
            μ i * ((g i) ^ 2 * (Real.cos (δ i)) ^ 2 +
                   (f i) ^ 2 * (Real.sin (δ i)) ^ 2)) =
      ∑ i, (μ i - 2 * (a / α₀) * (μ i * (f i * H i * Real.cos (δ i)))
                + (a / α₀) ^ 2 * (μ i * (f i) ^ 2)
                - 2 * (b / β₀) * (μ i * (g i * K i * Real.sin (δ i)))
                + (b / β₀) ^ 2 * (μ i * (g i) ^ 2)) := by
    apply Finset.sum_congr rfl
    intro i _
    calc μ i * ((H i * Real.cos (δ i) - a * f i / α₀) ^ 2 +
                (K i * Real.sin (δ i) - b * g i / β₀) ^ 2) +
         μ i * ((g i) ^ 2 * (Real.cos (δ i)) ^ 2 +
                (f i) ^ 2 * (Real.sin (δ i)) ^ 2)
        = μ i * ((H i * Real.cos (δ i) - a * f i / α₀) ^ 2 +
                 (K i * Real.sin (δ i) - b * g i / β₀) ^ 2 +
                 ((g i) ^ 2 * (Real.cos (δ i)) ^ 2 +
                  (f i) ^ 2 * (Real.sin (δ i)) ^ 2)) := by ring
      _ = μ i * (1 - 2 * (a / α₀) * (f i * H i * Real.cos (δ i)) + (a / α₀) ^ 2 * (f i) ^ 2
                   - 2 * (b / β₀) * (g i * K i * Real.sin (δ i)) + (b / β₀) ^ 2 * (g i) ^ 2) := by
          rw [h1 i]
      _ = _ := by ring
  rw [hcomb]
  simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, hμ_sum]
  change 1 - a ^ 2 / α₀ - b ^ 2 / β₀ =
    1 - 2 * (a / α₀) * a + (a / α₀) ^ 2 * α₀ - 2 * (b / β₀) * b + (b / β₀) ^ 2 * β₀
  have hα' : α₀ ≠ 0 := hα
  have hβ' : β₀ ≠ 0 := hβ
  field_simp [hα', hβ']
  ring

/-- Immediate nonnegativity consequence of Eq. (D.1): `a² / α₀ + b² / β₀ ≤ 1`. -/
theorem sum_of_squares_le_one {ι : Type*} [Fintype ι] (μ : ι → ℝ)
    (hμ_nonneg : ∀ i, 0 ≤ μ i) (hμ_sum : ∑ i, μ i = 1)
    (θ φ δ : ι → ℝ)
    (hα : ∑ i, μ i * (Real.cos (θ i / 2)) ^ 2 ≠ 0)
    (hβ : ∑ i, μ i * (Real.sin (φ i / 2)) ^ 2 ≠ 0) :
    let f := fun i => Real.cos (θ i / 2)
    let K := fun i => Real.sin (θ i / 2)
    let H := fun i => Real.cos (φ i / 2)
    let g := fun i => Real.sin (φ i / 2)
    let α₀ := ∑ i, μ i * (f i) ^ 2
    let β₀ := ∑ i, μ i * (g i) ^ 2
    let a := ∑ i, μ i * (f i * H i * Real.cos (δ i))
    let b := ∑ i, μ i * (g i * K i * Real.sin (δ i))
    a ^ 2 / α₀ + b ^ 2 / β₀ ≤ 1 := by
  intro f K H g α₀ β₀ a b
  have hid := sum_of_squares_identity μ hμ_sum θ φ δ hα hβ
  have hnn1 : 0 ≤ ∑ i, μ i * ((H i * Real.cos (δ i) - a * f i / α₀) ^ 2 +
                               (K i * Real.sin (δ i) - b * g i / β₀) ^ 2) :=
    Finset.sum_nonneg fun i _ => mul_nonneg (hμ_nonneg i) (by positivity)
  have hnn2 : 0 ≤ ∑ i, μ i * ((g i) ^ 2 * (Real.cos (δ i)) ^ 2 +
                               (f i) ^ 2 * (Real.sin (δ i)) ^ 2) :=
    Finset.sum_nonneg fun i _ => mul_nonneg (hμ_nonneg i) (by positivity)
  linarith

private lemma cexp_ofReal_I_re (x : ℝ) : (Complex.exp ((x : ℂ) * Complex.I)).re = Real.cos x := by
  rw [Complex.exp_mul_I]; simp [Complex.cos_ofReal_re, Complex.sin_ofReal_im]

private lemma cexp_ofReal_I_im (x : ℝ) : (Complex.exp ((x : ℂ) * Complex.I)).im = Real.sin x := by
  rw [Complex.exp_mul_I]; simp [Complex.cos_ofReal_im, Complex.sin_ofReal_re]

private lemma one_add_cexp_div_two (x : ℝ) :
    (1 + Complex.exp ((x : ℂ) * Complex.I)) / 2 =
    (Real.cos (x / 2) : ℂ) * Complex.exp (((x / 2 : ℝ) : ℂ) * Complex.I) := by
  apply Complex.ext
  · simp only [Complex.div_ofNat_re, Complex.add_re, Complex.one_re, Complex.mul_re,
      Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero, cexp_ofReal_I_re]
    have := Real.cos_two_mul (x / 2)
    rw [show 2 * (x / 2) = x by ring] at this
    linarith
  · simp only [Complex.div_ofNat_im, Complex.add_im, Complex.one_im, zero_add, Complex.mul_im,
      Complex.ofReal_re, Complex.ofReal_im, zero_mul, add_zero, cexp_ofReal_I_im]
    have := Real.sin_two_mul (x / 2)
    rw [show 2 * (x / 2) = x by ring] at this
    linarith

private lemma one_sub_cexp_div_two (x : ℝ) :
    (1 - Complex.exp ((x : ℂ) * Complex.I)) / 2 =
    -(Complex.I * (Real.sin (x / 2) : ℂ) * Complex.exp (((x / 2 : ℝ) : ℂ) * Complex.I)) := by
  apply Complex.ext
  · simp only [Complex.div_ofNat_re, Complex.sub_re, Complex.one_re, Complex.neg_re,
      Complex.mul_re, Complex.mul_im, Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im,
      cexp_ofReal_I_re, cexp_ofReal_I_im]
    have hcos := Real.cos_two_mul' (x / 2)
    rw [show 2 * (x / 2) = x by ring] at hcos
    have hsq := Real.cos_sq_add_sin_sq (x / 2)
    linarith
  · simp only [Complex.div_ofNat_im, Complex.sub_im, Complex.one_im, Complex.neg_im,
      Complex.mul_im, Complex.mul_re, Complex.I_re, Complex.I_im, Complex.ofReal_re,
      Complex.ofReal_im, cexp_ofReal_I_re, cexp_ofReal_I_im]
    have hsin := Real.sin_two_mul (x / 2)
    rw [show 2 * (x / 2) = x by ring] at hsin
    linarith

/-- Pointwise reduction of complex scalar-phase variables `(C, D, R, S)` to principal angles. -/
theorem scalar_phase_moments_eq (θ γ φ : ℝ) :
    let V : ℂ := Complex.exp (θ * Complex.I)
    let W : ℂ := Complex.exp (γ * Complex.I)
    let Y : ℂ := Complex.exp (φ * Complex.I)
    let C : ℂ := (1 + V) / 2
    let D : ℂ := (1 - V) / 2
    let R : ℂ := W * (1 + Y) / 2
    let S : ℂ := W * (1 - Y) / (2 * Complex.I)
    let f := Real.cos (θ / 2)
    let K := Real.sin (θ / 2)
    let H := Real.cos (φ / 2)
    let g := Real.sin (φ / 2)
    let δ := γ + (φ - θ) / 2
    Complex.normSq C = f ^ 2 ∧
    Complex.normSq S = g ^ 2 ∧
    (star C * R).re = f * H * Real.cos δ ∧
    (star D * S).re = g * K * Real.sin δ := by
  intro V W Y C D R S f K H g δ
  have hC : C = (f : ℂ) * Complex.exp (((θ / 2 : ℝ) : ℂ) * Complex.I) := one_add_cexp_div_two θ
  have hD : D = -(Complex.I * (K : ℂ) * Complex.exp (((θ / 2 : ℝ) : ℂ) * Complex.I)) := one_sub_cexp_div_two θ
  have hR : R = (H : ℂ) * Complex.exp (((γ + φ / 2 : ℝ) : ℂ) * Complex.I) := by
    have : R = W * ((1 + Y) / 2) := by dsimp [R]; ring
    rw [this, one_add_cexp_div_two φ]
    dsimp [W, H]
    rw [show ((γ + φ / 2 : ℝ) : ℂ) * Complex.I = (γ : ℂ) * Complex.I + ((φ / 2 : ℝ) : ℂ) * Complex.I by push_cast; ring,
        Complex.exp_add]
    ring
  have hS : S = -(g : ℂ) * Complex.exp (((γ + φ / 2 : ℝ) : ℂ) * Complex.I) := by
    have h1 : (1 - Y) / (2 * Complex.I) = -(g : ℂ) * Complex.exp (((φ / 2 : ℝ) : ℂ) * Complex.I) := by
      calc (1 - Y) / (2 * Complex.I) = ((1 - Y) / 2) / Complex.I := by ring
        _ = -(Complex.I * (g : ℂ) * Complex.exp (((φ / 2 : ℝ) : ℂ) * Complex.I)) / Complex.I := by
            rw [one_sub_cexp_div_two φ]
        _ = -(g : ℂ) * Complex.exp (((φ / 2 : ℝ) : ℂ) * Complex.I) := by
            field_simp [Complex.I_ne_zero]
    have : S = W * ((1 - Y) / (2 * Complex.I)) := by dsimp [S]; ring
    rw [this, h1]
    dsimp [W]
    rw [show ((γ + φ / 2 : ℝ) : ℂ) * Complex.I = (γ : ℂ) * Complex.I + ((φ / 2 : ℝ) : ℂ) * Complex.I by push_cast; ring,
        Complex.exp_add]
    ring
  have hexp_norm : ∀ x : ℝ, Complex.normSq (Complex.exp ((x : ℂ) * Complex.I)) = 1 := by
    intro x; rw [Complex.normSq_eq_norm_sq, Complex.norm_exp_ofReal_mul_I]; norm_num
  have hstar_exp : ∀ x : ℝ, star (Complex.exp ((x : ℂ) * Complex.I)) =
      Complex.exp (((-x : ℝ) : ℂ) * Complex.I) := by
    intro x; rw [Complex.star_def, ← Complex.exp_conj]; simp
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [hC, map_mul, hexp_norm, Complex.normSq_ofReal, mul_one, sq]
  · rw [hS, map_mul, hexp_norm, mul_one, Complex.normSq_neg, Complex.normSq_ofReal, sq]
  · rw [hC, hR, star_mul, hstar_exp, Complex.star_def, Complex.conj_ofReal]
    have hprod :
        Complex.exp (((-(θ / 2) : ℝ) : ℂ) * Complex.I) * (f : ℂ) *
        ((H : ℂ) * Complex.exp (((γ + φ / 2 : ℝ) : ℂ) * Complex.I)) =
        ((f * H : ℝ) : ℂ) * Complex.exp ((δ : ℂ) * Complex.I) := by
      have : ((-(θ / 2) : ℝ) : ℂ) * Complex.I + ((γ + φ / 2 : ℝ) : ℂ) * Complex.I = (δ : ℂ) * Complex.I := by
        dsimp [δ]; push_cast; ring
      rw [← this, Complex.exp_add]; push_cast; ring
    rw [hprod]
    simp [Complex.mul_re, cexp_ofReal_I_re]
  · rw [hD, hS, star_neg, star_mul, star_mul, hstar_exp, Complex.star_def, Complex.conj_I, Complex.conj_ofReal]
    have hprod :
        -(Complex.exp (((-(θ / 2) : ℝ) : ℂ) * Complex.I) * ((K : ℂ) * -Complex.I)) *
        (-(g : ℂ) * Complex.exp (((γ + φ / 2 : ℝ) : ℂ) * Complex.I)) =
        -(((g * K : ℝ) : ℂ) * Complex.I * Complex.exp ((δ : ℂ) * Complex.I)) := by
      have : ((-(θ / 2) : ℝ) : ℂ) * Complex.I + ((γ + φ / 2 : ℝ) : ℂ) * Complex.I = (δ : ℂ) * Complex.I := by
        dsimp [δ]; push_cast; ring
      rw [← this, Complex.exp_add]; push_cast; ring
    rw [hprod]
    simp [Complex.mul_re, Complex.mul_im, cexp_ofReal_I_re, cexp_ofReal_I_im]

/-! ### Part 2: Trigonometric Constants at `π/8` and the Cubic Threshold Equation -/

lemma cos_pi_div_eight_sq : (Real.cos (Real.pi / 8)) ^ 2 = (2 + Real.sqrt 2) / 4 := by
  have h1 : Real.cos (Real.pi / 4) = 2 * (Real.cos (Real.pi / 8)) ^ 2 - 1 := by
    have := Real.cos_two_mul (Real.pi / 8)
    rwa [show 2 * (Real.pi / 8) = Real.pi / 4 by ring] at this
  rw [Real.cos_pi_div_four] at h1
  linarith

lemma sin_pi_div_eight_sq : (Real.sin (Real.pi / 8)) ^ 2 = (2 - Real.sqrt 2) / 4 := by
  have h1 := Real.cos_sq_add_sin_sq (Real.pi / 8)
  rw [cos_pi_div_eight_sq] at h1
  linarith

lemma cos_pi_div_eight_pos : 0 < Real.cos (Real.pi / 8) :=
  Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩

lemma sin_pi_div_eight_pos : 0 < Real.sin (Real.pi / 8) :=
  Real.sin_pos_of_pos_of_lt_pi (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])

/-- The cubic polynomial governing the Dykema–Juschenko visibility boundary (Paper II, Theorem D.1). -/
noncomputable def cubicPoly (t : ℝ) : ℝ :=
  (1 + Real.sqrt 2) * t ^ 3 - 4 * t ^ 2 - 2 * Real.sqrt 2 * t + 4

lemma sqrt_two_gt : (1414213 : ℝ) / 1000000 < Real.sqrt 2 := by
  rw [Real.lt_sqrt (by norm_num)]; norm_num

lemma sqrt_two_lt : Real.sqrt 2 < (1414214 : ℝ) / 1000000 := by
  rw [Real.sqrt_lt' (by norm_num)]; norm_num

/-- On `[0, 1]`, the crossing inequality `t² cos²(π/8) + t² sin²(π/8) / (1 - t/√2) ≤ 1`
    is equivalent to `0 ≤ cubicPoly t`. -/
theorem crossing_iff_cubic {t : ℝ} (ht : t ∈ Set.Icc (0 : ℝ) 1) :
    t ^ 2 * (Real.cos (Real.pi / 8)) ^ 2 +
    t ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 / (1 - t / Real.sqrt 2) ≤ 1 ↔
    0 ≤ cubicPoly t := by
  have hs2 : 0 < Real.sqrt 2 := by positivity
  have hden : 0 < 1 - t / Real.sqrt 2 := by
    have : t < Real.sqrt 2 := lt_of_le_of_lt ht.2 (by linarith [sqrt_two_gt])
    have : t / Real.sqrt 2 < 1 := (div_lt_one hs2).mpr this
    linarith
  rw [cos_pi_div_eight_sq, sin_pi_div_eight_sq]
  have heq :
      (t ^ 2 * ((2 + Real.sqrt 2) / 4) +
       t ^ 2 * ((2 - Real.sqrt 2) / 4) / (1 - t / Real.sqrt 2) - 1) *
      (4 * (1 - t / Real.sqrt 2)) = -cubicPoly t := by
    dsimp [cubicPoly]
    have hsq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
    have h1 : (t ^ 2 * ((2 + Real.sqrt 2) / 4) +
        t ^ 2 * ((2 - Real.sqrt 2) / 4) / (1 - t / Real.sqrt 2) - 1) * (4 * (1 - t / Real.sqrt 2)) =
        t ^ 2 * (2 + Real.sqrt 2) * (1 - t / Real.sqrt 2) +
        t ^ 2 * (2 - Real.sqrt 2) - 4 * (1 - t / Real.sqrt 2) := by
      have hden' : 1 - t / Real.sqrt 2 ≠ 0 := ne_of_gt hden
      have hcancel : t ^ 2 * ((2 - Real.sqrt 2) / 4) / (1 - t / Real.sqrt 2) * (4 * (1 - t / Real.sqrt 2)) =
          t ^ 2 * (2 - Real.sqrt 2) := by
        rw [div_mul_eq_mul_div, show t ^ 2 * ((2 - Real.sqrt 2) / 4) * (4 * (1 - t / Real.sqrt 2)) =
            t ^ 2 * (2 - Real.sqrt 2) * (1 - t / Real.sqrt 2) by ring,
            mul_div_cancel_right₀ _ hden']
      linear_combination hcancel
    rw [h1]
    have hs2' : Real.sqrt 2 ≠ 0 := ne_of_gt hs2
    field_simp [hs2']
    linear_combination (-2 * t + t ^ 3) * hsq
  constructor
  · intro h
    have : (t ^ 2 * ((2 + Real.sqrt 2) / 4) +
            t ^ 2 * ((2 - Real.sqrt 2) / 4) / (1 - t / Real.sqrt 2) - 1) *
           (4 * (1 - t / Real.sqrt 2)) ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg (by linarith) (by linarith)
    linarith
  · intro h
    have : (t ^ 2 * ((2 + Real.sqrt 2) / 4) +
            t ^ 2 * ((2 - Real.sqrt 2) / 4) / (1 - t / Real.sqrt 2) - 1) *
           (4 * (1 - t / Real.sqrt 2)) ≤ 0 := by linarith
    have hpos : 0 < 4 * (1 - t / Real.sqrt 2) := by linarith
    nlinarith

/-- `cubicPoly` is strictly decreasing on `[0, 1]`. -/
lemma cubicPoly_strictAntiOn : StrictAntiOn cubicPoly (Set.Icc (0 : ℝ) 1) := by
  intro x hx y hy hxy
  have hdiff : cubicPoly y - cubicPoly x =
      (y - x) * ((1 + Real.sqrt 2) * (y ^ 2 + y * x + x ^ 2) - 4 * (y + x) - 2 * Real.sqrt 2) := by
    dsimp [cubicPoly]; ring
  have hneg : (1 + Real.sqrt 2) * (y ^ 2 + y * x + x ^ 2) - 4 * (y + x) - 2 * Real.sqrt 2 < 0 := by
    have hx0 := hx.1; have hx1 := hx.2; have hy0 := hy.1; have hy1 := hy.2
    have hbound : y ^ 2 + y * x + x ^ 2 ≤ (3 / 2 : ℝ) * (y + x) := by nlinarith
    have hcoeff : (1 + Real.sqrt 2) * (3 / 2 : ℝ) < 4 := by linarith [sqrt_two_lt]
    have hsum_nn : 0 ≤ y + x := by linarith
    have hs1 := sqrt_two_gt
    nlinarith
  have : cubicPoly y - cubicPoly x < 0 := by
    rw [hdiff]; exact mul_neg_of_pos_of_neg (sub_pos.mpr hxy) hneg
  linarith

lemma cubicPoly_at_089 : 0 < cubicPoly (89 / 100) := by
  dsimp [cubicPoly]; linarith [sqrt_two_gt, sqrt_two_lt]

lemma cubicPoly_at_090 : cubicPoly (90 / 100) < 0 := by
  dsimp [cubicPoly]; linarith [sqrt_two_gt, sqrt_two_lt]

/-- Existence and uniqueness of the root `a_* ∈ [0, 1]` of `cubicPoly`, with `0.89 < a_* < 0.90`. -/
theorem exists_unique_aStar :
    ∃! t ∈ Set.Icc (0 : ℝ) 1, cubicPoly t = 0 := by
  have hcont : ContinuousOn cubicPoly (Set.Icc (89 / 100 : ℝ) (90 / 100)) := by
    unfold cubicPoly; fun_prop
  have h0_mem : (0 : ℝ) ∈ Set.Icc (cubicPoly (90 / 100)) (cubicPoly (89 / 100)) :=
    ⟨le_of_lt cubicPoly_at_090, le_of_lt cubicPoly_at_089⟩
  obtain ⟨t, ht_mem, ht_eq⟩ := intermediate_value_Icc' (by norm_num) hcont h0_mem
  refine ⟨t, ⟨⟨by linarith [ht_mem.1], by linarith [ht_mem.2]⟩, ht_eq⟩, ?_⟩
  intro s ⟨hs_mem, hs_eq⟩
  by_contra hne
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · have := cubicPoly_strictAntiOn hs_mem ⟨by linarith [ht_mem.1], by linarith [ht_mem.2]⟩ hlt
    linarith
  · have := cubicPoly_strictAntiOn ⟨by linarith [ht_mem.1], by linarith [ht_mem.2]⟩ hs_mem hgt
    linarith

/-- The exact Dykema–Juschenko visibility constant `a_* = 0.893866...`. -/
noncomputable def aStar : ℝ := Classical.choose exists_unique_aStar

lemma aStar_mem_Icc : aStar ∈ Set.Icc (0 : ℝ) 1 :=
  (Classical.choose_spec exists_unique_aStar).1.1

lemma cubicPoly_aStar : cubicPoly aStar = 0 :=
  (Classical.choose_spec exists_unique_aStar).1.2

lemma aStar_gt : (89 / 100 : ℝ) < aStar := by
  by_contra h
  push_neg at h
  have h1 : cubicPoly (89 / 100) ≤ cubicPoly aStar := by
    rcases eq_or_lt_of_le h with heq | hlt
    · rw [heq]
    · exact le_of_lt (cubicPoly_strictAntiOn aStar_mem_Icc ⟨by norm_num, by norm_num⟩ hlt)
  linarith [cubicPoly_at_089, cubicPoly_aStar]

lemma aStar_lt : aStar < (90 / 100 : ℝ) := by
  by_contra h
  push_neg at h
  have h1 : cubicPoly aStar ≤ cubicPoly (90 / 100) := by
    rcases eq_or_lt_of_le h with heq | hlt
    · rw [heq]
    · exact le_of_lt (cubicPoly_strictAntiOn ⟨by norm_num, by norm_num⟩ aStar_mem_Icc hlt)
  linarith [cubicPoly_at_090, cubicPoly_aStar]

/-- The forced projection weight `w_* = a_*² cos²(π/8)`. -/
noncomputable def wStar : ℝ := aStar ^ 2 * (Real.cos (Real.pi / 8)) ^ 2

lemma aStar_crossing_eq :
    wStar + aStar ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 / (1 - aStar / Real.sqrt 2) = 1 := by
  have hs2 : 0 < Real.sqrt 2 := by positivity
  have hden : 1 - aStar / Real.sqrt 2 ≠ 0 := by
    have : aStar < Real.sqrt 2 := by linarith [aStar_lt, sqrt_two_gt]
    have : aStar / Real.sqrt 2 < 1 := (div_lt_one hs2).mpr this
    linarith
  have hsq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hcub := cubicPoly_aStar
  have h1 : (wStar + aStar ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 / (1 - aStar / Real.sqrt 2) - 1) *
      (4 * (1 - aStar / Real.sqrt 2)) = -cubicPoly aStar := by
    dsimp [wStar, cubicPoly]
    rw [cos_pi_div_eight_sq, sin_pi_div_eight_sq]
    have hstep : (aStar ^ 2 * ((2 + Real.sqrt 2) / 4) +
        aStar ^ 2 * ((2 - Real.sqrt 2) / 4) / (1 - aStar / Real.sqrt 2) - 1) *
        (4 * (1 - aStar / Real.sqrt 2)) =
        aStar ^ 2 * (2 + Real.sqrt 2) * (1 - aStar / Real.sqrt 2) +
        aStar ^ 2 * (2 - Real.sqrt 2) - 4 * (1 - aStar / Real.sqrt 2) := by
      have hcancel : aStar ^ 2 * ((2 - Real.sqrt 2) / 4) / (1 - aStar / Real.sqrt 2) *
          (4 * (1 - aStar / Real.sqrt 2)) = aStar ^ 2 * (2 - Real.sqrt 2) := by
        rw [div_mul_eq_mul_div, show aStar ^ 2 * ((2 - Real.sqrt 2) / 4) * (4 * (1 - aStar / Real.sqrt 2)) =
            aStar ^ 2 * (2 - Real.sqrt 2) * (1 - aStar / Real.sqrt 2) by ring,
            mul_div_cancel_right₀ _ hden]
      linear_combination hcancel
    rw [hstep]
    field_simp [ne_of_gt hs2]
    linear_combination (-2 * aStar + aStar ^ 3) * hsq
  rw [hcub, neg_zero] at h1
  have h4 : 4 * (1 - aStar / Real.sqrt 2) ≠ 0 := mul_ne_zero (by norm_num) hden
  have h0 : wStar + aStar ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 / (1 - aStar / Real.sqrt 2) - 1 = 0 :=
    (mul_eq_zero.mp h1).resolve_right h4
  linarith

lemma wStar_gt_half : (1 / 2 : ℝ) < wStar := by
  dsimp [wStar]
  rw [cos_pi_div_eight_sq]
  nlinarith [aStar_gt, sqrt_two_gt]

lemma wStar_lt_one : wStar < 1 := by
  dsimp [wStar]
  rw [cos_pi_div_eight_sq]
  nlinarith [aStar_lt, aStar_mem_Icc.1, sqrt_two_lt]

/-! ### Part 3: Explicit 4-Atom Scalar Phase Realization Attaining `a_*` -/

/-- The gauged Gram matrix `X_t` from Paper II, Appendix D. -/
noncomputable def gaugedX (t : ℝ) : Fin 4 → Fin 4 → ℂ :=
  let p : ℝ := Real.pi / 8
  let s : ℂ := ((t / Real.sqrt 2 : ℝ) : ℂ)
  let ep : ℂ := Complex.exp ((p : ℂ) * Complex.I)
  let em : ℂ := Complex.exp (((-p : ℝ) : ℂ) * Complex.I)
  fun j k => match j, k with
  | 0, 0 => 1       | 0, 1 => 0       | 0, 2 => s * em  | 0, 3 => s * ep
  | 1, 0 => 0       | 1, 1 => 1       | 1, 2 => s * ep  | 1, 3 => s * em
  | 2, 0 => s * ep  | 2, 1 => s * em  | 2, 2 => 1       | 2, 3 => s
  | 3, 0 => s * em  | 3, 1 => s * ep  | 3, 2 => s       | 3, 3 => 1

/-- The explicit 4-atom probability weights `(w/2, w/2, (1-w)/2, (1-w)/2)`. -/
noncomputable def fourAtomWeights : Fin 4 → ℝ
  | 0 => wStar / 2
  | 1 => wStar / 2
  | 2 => (1 - wStar) / 2
  | 3 => (1 - wStar) / 2

/-- Angles `u, v ∈ [0, π]` for the 4-atom realization. -/
noncomputable def uAngle : ℝ := 2 * Real.arccos (1 / Real.sqrt (2 * wStar))
noncomputable def vAngle : ℝ := Real.arccos (aStar * Real.sin (Real.pi / 8) / (Real.sqrt 2 * (1 - wStar)))

lemma cos_uAngle_half : Real.cos (uAngle / 2) = 1 / Real.sqrt (2 * wStar) := by
  dsimp [uAngle]
  rw [show 2 * Real.arccos (1 / Real.sqrt (2 * wStar)) / 2 = Real.arccos (1 / Real.sqrt (2 * wStar)) by ring]
  apply Real.cos_arccos
  · have : 0 ≤ 1 / Real.sqrt (2 * wStar) := by positivity
    linarith
  · have h1 : (1 : ℝ) < 2 * wStar := by linarith [wStar_gt_half]
    have h2 : (1 : ℝ) < Real.sqrt (2 * wStar) := by rw [Real.lt_sqrt (by norm_num)]; linarith
    exact le_of_lt ((div_lt_one (by linarith)).mpr h2)

lemma cos_vAngle : Real.cos vAngle = aStar * Real.sin (Real.pi / 8) / (Real.sqrt 2 * (1 - wStar)) := by
  dsimp [vAngle]
  apply Real.cos_arccos
  · have h1 : 0 < aStar := by linarith [aStar_gt]
    have h2 : 0 < Real.sin (Real.pi / 8) := sin_pi_div_eight_pos
    have h3 : 0 < 1 - wStar := by linarith [wStar_lt_one]
    have h4 : 0 < Real.sqrt 2 := by positivity
    have : 0 ≤ aStar * Real.sin (Real.pi / 8) / (Real.sqrt 2 * (1 - wStar)) := by positivity
    linarith
  · have h1 : 0 < 1 - wStar := by linarith [wStar_lt_one]
    have h2 : 0 < Real.sqrt 2 := by positivity
    rw [div_le_one (by positivity)]
    have hw_lt : wStar < 7 / 10 := by
      dsimp [wStar]; rw [cos_pi_div_eight_sq]
      nlinarith [aStar_gt, aStar_lt, sqrt_two_lt]
    have hsin_lt : Real.sin (Real.pi / 8) < 2 / 5 := by
      have : (Real.sin (Real.pi / 8)) ^ 2 < (2 / 5 : ℝ) ^ 2 := by
        rw [sin_pi_div_eight_sq]; linarith [sqrt_two_gt]
      nlinarith [sin_pi_div_eight_pos]
    have h1w_gt : (3 / 10 : ℝ) < 1 - wStar := by linarith
    nlinarith [aStar_lt, aStar_gt, sqrt_two_gt, sin_pi_div_eight_pos]

/-- The 4 unit-modulus scalar phase vectors `A_+, A_-, B_+, B_-` from Paper II, Appendix D. -/
noncomputable def fourAtomPhases : Fin 4 → Fin 4 → ℂ :=
  let ep_u : ℂ := Complex.exp ((uAngle : ℂ) * Complex.I)
  let em_u : ℂ := Complex.exp (((-uAngle : ℝ) : ℂ) * Complex.I)
  let ep_uh : ℂ := Complex.exp (((uAngle / 2 : ℝ) : ℂ) * Complex.I)
  let em_uh : ℂ := Complex.exp (((-(uAngle / 2) : ℝ) : ℂ) * Complex.I)
  let ep_v : ℂ := Complex.exp ((vAngle : ℂ) * Complex.I)
  let em_v : ℂ := Complex.exp (((-vAngle : ℝ) : ℂ) * Complex.I)
  fun α j => match α, j with
  | 0, 0 => 1 | 0, 1 => ep_u | 0, 2 => ep_uh            | 0, 3 => ep_uh
  | 1, 0 => 1 | 1, 1 => em_u | 1, 2 => em_uh            | 1, 3 => em_uh
  | 2, 0 => 1 | 2, 1 => -1   | 2, 2 => -Complex.I * ep_v | 2, 3 => Complex.I * em_v
  | 3, 0 => 1 | 3, 1 => -1   | 3, 2 => -Complex.I * em_v | 3, 3 => Complex.I * ep_v

theorem four_atom_weights_valid :
    (∀ α, 0 < fourAtomWeights α) ∧ ∑ α, fourAtomWeights α = 1 := by
  constructor
  · intro α
    fin_cases α <;> dsimp [fourAtomWeights] <;> linarith [wStar_gt_half, wStar_lt_one]
  · rw [Fin.sum_univ_four]; dsimp [fourAtomWeights]; ring

theorem four_atom_phases_unit (α j : Fin 4) : ‖fourAtomPhases α j‖ = 1 := by
  fin_cases α <;> fin_cases j <;> dsimp [fourAtomPhases] <;>
    simp only [norm_one, norm_neg, norm_mul, Complex.norm_I, one_mul,
      Complex.norm_exp_ofReal_mul_I]

private lemma exp_add_exp_neg (x : ℝ) :
    Complex.exp ((x : ℂ) * Complex.I) + Complex.exp (((-x : ℝ) : ℂ) * Complex.I) =
    2 * (Real.cos x : ℂ) := by
  apply Complex.ext
  · simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
      Complex.re_ofNat, Complex.im_ofNat, cexp_ofReal_I_re, Real.cos_neg]; ring
  · simp only [Complex.add_im, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im,
      Complex.re_ofNat, Complex.im_ofNat, cexp_ofReal_I_im, Real.sin_neg]; ring

private lemma star_exp_ofReal_I (x : ℝ) :
    star (Complex.exp ((x : ℂ) * Complex.I)) = Complex.exp (((-x : ℝ) : ℂ) * Complex.I) := by
  rw [Complex.star_def, ← Complex.exp_conj]; simp

set_option maxHeartbeats 400000 in
/-- Exact attainment: the 4-atom scalar phase law reproduces every entry of `gaugedX aStar`. -/
theorem four_atom_realization (j k : Fin 4) :
    ∑ α : Fin 4, (fourAtomWeights α : ℂ) * star (fourAtomPhases α j) * fourAtomPhases α k =
    gaugedX aStar j k := by
  have hw_pos : 0 < wStar := by linarith [wStar_gt_half]
  have hw_lt : wStar < 1 := wStar_lt_one
  have ha_pos : 0 < aStar := by linarith [aStar_gt]
  have hs2_pos : 0 < Real.sqrt 2 := by positivity
  have hcos_uh : Real.cos (uAngle / 2) = 1 / Real.sqrt (2 * wStar) := cos_uAngle_half
  have hcos_v : Real.cos vAngle = aStar * Real.sin (Real.pi / 8) / (Real.sqrt 2 * (1 - wStar)) := cos_vAngle
  have hcos_u : wStar * Real.cos uAngle - (1 - wStar) = 0 := by
    have h2 : Real.cos uAngle = 2 * (Real.cos (uAngle / 2)) ^ 2 - 1 := by
      have := Real.cos_two_mul (uAngle / 2)
      rwa [show 2 * (uAngle / 2) = uAngle by ring] at this
    rw [h2, hcos_uh, div_pow, one_pow, Real.sq_sqrt (by linarith)]
    field_simp [ne_of_gt hw_pos]
    ring
  have h13_re : wStar * Real.cos (uAngle / 2) = aStar * Real.cos (Real.pi / 8) / Real.sqrt 2 := by
    rw [hcos_uh]
    have hsqrt_w : Real.sqrt (2 * wStar) = Real.sqrt 2 * (aStar * Real.cos (Real.pi / 8)) := by
      dsimp [wStar]
      rw [Real.sqrt_mul (by norm_num), ← mul_pow,
          Real.sqrt_sq (mul_nonneg (le_of_lt ha_pos) (le_of_lt cos_pi_div_eight_pos))]
    rw [hsqrt_w]
    dsimp [wStar]
    have hc_pos : 0 < Real.cos (Real.pi / 8) := cos_pi_div_eight_pos
    field_simp [ne_of_gt hs2_pos, ne_of_gt ha_pos, ne_of_gt hc_pos]
  have h13_im : (1 - wStar) * Real.cos vAngle = aStar * Real.sin (Real.pi / 8) / Real.sqrt 2 := by
    rw [hcos_v]
    field_simp [ne_of_gt hs2_pos, ne_of_gt (show 0 < 1 - wStar by linarith)]
  have h34_val : wStar - (1 - wStar) * Real.cos (2 * vAngle) = aStar / Real.sqrt 2 := by
    rw [Real.cos_two_mul, hcos_v]
    have hcr := aStar_crossing_eq
    have hden : 1 - aStar / Real.sqrt 2 ≠ 0 := by
      have : aStar < Real.sqrt 2 := by linarith [aStar_lt, sqrt_two_gt]
      have : aStar / Real.sqrt 2 < 1 := (div_lt_one hs2_pos).mpr this
      linarith
    have h1w : 1 - wStar ≠ 0 := by linarith
    have hsq2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
    have hkey : aStar ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 / (1 - wStar) = 1 - aStar / Real.sqrt 2 := by
      have h1 : aStar ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 / (1 - aStar / Real.sqrt 2) = 1 - wStar := by linarith
      have h2 : aStar ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 = (1 - wStar) * (1 - aStar / Real.sqrt 2) := by
        rwa [div_eq_iff hden] at h1
      rw [div_eq_iff h1w, h2]; ring
    have hstep : wStar - (1 - wStar) * (2 * (aStar * Real.sin (Real.pi / 8) / (Real.sqrt 2 * (1 - wStar))) ^ 2 - 1) =
        1 - aStar ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 / (1 - wStar) := by
      have hmul : (Real.sqrt 2 * (1 - wStar)) ^ 2 = 2 * (1 - wStar) ^ 2 := by
        rw [mul_pow, hsq2]
      rw [div_pow, hmul]
      field_simp [h1w]
      ring
    rw [hstep, hkey]; ring
  have h_em : ((aStar / Real.sqrt 2 : ℝ) : ℂ) * Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I) =
      ((wStar * Real.cos (uAngle / 2) : ℝ) : ℂ) - Complex.I * (((1 - wStar) * Real.cos vAngle : ℝ) : ℂ) := by
    rw [h13_re, h13_im]
    apply Complex.ext
    · simp only [Complex.mul_re, Complex.sub_re, Complex.I_re, Complex.I_im,
        Complex.ofReal_re, Complex.ofReal_im, cexp_ofReal_I_re, cexp_ofReal_I_im,
        Real.cos_neg, Real.sin_neg]; ring
    · simp only [Complex.mul_im, Complex.sub_im, Complex.I_re, Complex.I_im,
        Complex.ofReal_re, Complex.ofReal_im, cexp_ofReal_I_re, cexp_ofReal_I_im,
        Real.cos_neg, Real.sin_neg]; ring
  have h_ep : ((aStar / Real.sqrt 2 : ℝ) : ℂ) * Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) =
      ((wStar * Real.cos (uAngle / 2) : ℝ) : ℂ) + Complex.I * (((1 - wStar) * Real.cos vAngle : ℝ) : ℂ) := by
    rw [h13_re, h13_im]
    apply Complex.ext
    · simp only [Complex.mul_re, Complex.add_re, Complex.I_re, Complex.I_im,
        Complex.ofReal_re, Complex.ofReal_im, cexp_ofReal_I_re, cexp_ofReal_I_im]; ring
    · simp only [Complex.mul_im, Complex.add_im, Complex.I_re, Complex.I_im,
        Complex.ofReal_re, Complex.ofReal_im, cexp_ofReal_I_re, cexp_ofReal_I_im]; ring
  have hexp_mul : ∀ x y : ℝ,
      Complex.exp ((x : ℂ) * Complex.I) * Complex.exp ((y : ℂ) * Complex.I) =
      Complex.exp (((x + y : ℝ) : ℂ) * Complex.I) := by
    intro x y; rw [← Complex.exp_add]; congr 1; push_cast; ring
  have h_uh1 : Complex.exp (((-uAngle : ℝ) : ℂ) * Complex.I) * Complex.exp (((uAngle / 2 : ℝ) : ℂ) * Complex.I) =
      Complex.exp (((-(uAngle / 2) : ℝ) : ℂ) * Complex.I) := by
    rw [hexp_mul]; congr 2; push_cast; ring
  have h_uh2 : Complex.exp ((uAngle : ℂ) * Complex.I) * Complex.exp (((-(uAngle / 2) : ℝ) : ℂ) * Complex.I) =
      Complex.exp (((uAngle / 2 : ℝ) : ℂ) * Complex.I) := by
    rw [hexp_mul]; congr 2; push_cast; ring
  have h_uh3 : Complex.exp (((-(uAngle / 2) : ℝ) : ℂ) * Complex.I) * Complex.exp ((uAngle : ℂ) * Complex.I) =
      Complex.exp (((uAngle / 2 : ℝ) : ℂ) * Complex.I) := by
    rw [hexp_mul]; congr 2; push_cast; ring
  have h_uh4 : Complex.exp (((uAngle / 2 : ℝ) : ℂ) * Complex.I) * Complex.exp (((-uAngle : ℝ) : ℂ) * Complex.I) =
      Complex.exp (((-(uAngle / 2) : ℝ) : ℂ) * Complex.I) := by
    rw [hexp_mul]; congr 2; push_cast; ring
  have h_2v1 : Complex.exp (((-vAngle : ℝ) : ℂ) * Complex.I) * Complex.exp (((-vAngle : ℝ) : ℂ) * Complex.I) =
      Complex.exp (((-(2 * vAngle) : ℝ) : ℂ) * Complex.I) := by
    rw [hexp_mul]; congr 2; push_cast; ring
  have h_2v2 : Complex.exp ((vAngle : ℂ) * Complex.I) * Complex.exp ((vAngle : ℂ) * Complex.I) =
      Complex.exp (((2 * vAngle : ℝ) : ℂ) * Complex.I) := by
    rw [hexp_mul]; congr 2; push_cast; ring
  have h_inv1 : ∀ x : ℝ, Complex.exp (((-x : ℝ) : ℂ) * Complex.I) * Complex.exp ((x : ℂ) * Complex.I) = 1 := by
    intro x; rw [hexp_mul]; simp
  have h_inv2 : ∀ x : ℝ, Complex.exp ((x : ℂ) * Complex.I) * Complex.exp (((-x : ℝ) : ℂ) * Complex.I) = 1 := by
    intro x; rw [hexp_mul]; simp
  have hsum_u := exp_add_exp_neg uAngle
  have hsum_uh := exp_add_exp_neg (uAngle / 2)
  have hsum_v := exp_add_exp_neg vAngle
  have hsum_2v := exp_add_exp_neg (2 * vAngle)
  have hzero_u : ((wStar * Real.cos uAngle - (1 - wStar) : ℝ) : ℂ) = 0 := by exact_mod_cast hcos_u
  have h34c : ((wStar - (1 - wStar) * Real.cos (2 * vAngle) : ℝ) : ℂ) = ((aStar / Real.sqrt 2 : ℝ) : ℂ) := by
    exact_mod_cast h34_val
  have h01_re : wStar * Real.cos uAngle - (1 - wStar) = 0 := hcos_u
  have h13_c : wStar * Real.cos (uAngle / 2) = aStar / Real.sqrt 2 * Real.cos (Real.pi / 8) := by
    rw [h13_re]; ring
  have h13_s : (1 - wStar) * Real.cos vAngle = aStar / Real.sqrt 2 * Real.sin (Real.pi / 8) := by
    rw [h13_im]; ring
  have h34_c : wStar - (1 - wStar) * (Real.cos vAngle ^ 2 - Real.sin vAngle ^ 2) = aStar / Real.sqrt 2 := by
    rw [← Real.cos_two_mul']; exact h34_val
  fin_cases j <;> fin_cases k <;>
    (rw [Fin.sum_univ_four];
     simp only [fourAtomWeights, fourAtomPhases, gaugedX, Fin.isValue,
       star_one, star_neg, star_mul, star_exp_ofReal_I, neg_neg,
       Complex.star_def, Complex.conj_I,
       mul_assoc, h_inv1, h_inv2, h_uh1, h_uh2, h_uh3, h_uh4, h_2v1, h_2v2,
       Complex.I_mul_I, mul_one, one_mul, neg_mul, mul_neg, neg_neg];
     apply Complex.ext <;>
       simp only [Complex.add_re, Complex.add_im, Complex.sub_re, Complex.sub_im,
         Complex.neg_re, Complex.neg_im, Complex.mul_re, Complex.mul_im,
         Complex.one_re, Complex.one_im, Complex.zero_re, Complex.zero_im,
         Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im,
         cexp_ofReal_I_re, cexp_ofReal_I_im, Real.cos_neg, Real.sin_neg, Real.cos_two_mul'] <;>
       (first | linarith [h01_re, h13_c, h13_s] | linear_combination h34_c | linear_combination -h34_c | nlinarith [h34_c, Real.cos_sq_add_sin_sq vAngle]))

/-! ### Part 4: Primitive Degree-6 Irreducible Annihilator & Irrationality of `w_*` -/

/-- The primitive degree-6 annihilating polynomial of `w_* = a_*² cos²(π/8)` (Paper II, Appendix D). -/
noncomputable def annihilatorPoly : ℤ[X] :=
  C 2 * X ^ 6 - C 40 * X ^ 5 + C 156 * X ^ 4 - C 204 * X ^ 3 + C 106 * X ^ 2 - C 20 * X + C 1

private lemma wStar_quad_relation :
    (1 - 8 * wStar ^ 2) + (2 - Real.sqrt 2) * (-5 * wStar + 18 * wStar ^ 2 - wStar ^ 3) = 0 := by
  set κ : ℝ := 2 - Real.sqrt 2
  have hκ_sq : κ ^ 2 = 4 * κ - 2 := by
    dsimp [κ]; nlinarith [Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)]
  have ha_sq_half : aStar ^ 2 / 2 = κ * wStar := by
    dsimp [wStar, κ]
    rw [cos_pi_div_eight_sq]
    nlinarith [Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)]
  have h1w : 1 - wStar ≠ 0 := by linarith [wStar_lt_one]
  have hs2 : 0 < Real.sqrt 2 := by positivity
  have hden : 1 - aStar / Real.sqrt 2 ≠ 0 := by
    have : aStar < Real.sqrt 2 := by linarith [aStar_lt, sqrt_two_gt]
    have : aStar / Real.sqrt 2 < 1 := (div_lt_one hs2).mpr this
    linarith
  have ha_div_s2 : aStar / Real.sqrt 2 = (1 - 2 * κ * wStar) / (1 - wStar) := by
    have hcr := aStar_crossing_eq
    have hsin : aStar ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 = (2 * κ - 1) * wStar := by
      rw [sin_pi_div_eight_sq]
      change aStar ^ 2 * (κ / 4) = (2 * κ - 1) * wStar
      linear_combination (κ / 2) * ha_sq_half + (wStar / 2) * hκ_sq
    rw [hsin] at hcr
    have h1 : (2 * κ - 1) * wStar / (1 - aStar / Real.sqrt 2) = 1 - wStar := by linarith
    have h2 : (2 * κ - 1) * wStar = (1 - wStar) * (1 - aStar / Real.sqrt 2) := by
      rwa [div_eq_iff hden] at h1
    rw [eq_div_iff h1w]; linarith
  have hsq : (aStar / Real.sqrt 2) ^ 2 = aStar ^ 2 / 2 := by
    rw [div_pow, Real.sq_sqrt (by norm_num)]
  rw [ha_div_s2, ha_sq_half] at hsq
  have hsq2 : (1 - 2 * κ * wStar) ^ 2 = κ * wStar * (1 - wStar) ^ 2 := by
    rw [div_pow, div_eq_iff (pow_ne_zero 2 h1w)] at hsq; exact hsq
  linear_combination hsq2 - (4 * wStar ^ 2) * hκ_sq

lemma annihilatorPoly_eval_wStar : Polynomial.aeval wStar annihilatorPoly = 0 := by
  set κ : ℝ := 2 - Real.sqrt 2
  have hκ_sq : κ ^ 2 = 4 * κ - 2 := by
    dsimp [κ]; nlinarith [Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)]
  have hquad : (1 - 8 * wStar ^ 2) + κ * (-5 * wStar + 18 * wStar ^ 2 - wStar ^ 3) = 0 :=
    wStar_quad_relation
  have hprod : ((1 - 8 * wStar ^ 2) + κ * (-5 * wStar + 18 * wStar ^ 2 - wStar ^ 3)) *
               ((1 - 8 * wStar ^ 2) + (4 - κ) * (-5 * wStar + 18 * wStar ^ 2 - wStar ^ 3)) = 0 := by
    rw [hquad, zero_mul]
  dsimp [annihilatorPoly]
  simp only [map_add, map_sub, map_mul, map_pow, map_ofNat, map_one, aeval_C, aeval_X,
    eq_intCast, Int.cast_ofNat, Int.cast_one]
  linear_combination hprod + (-5 * wStar + 18 * wStar ^ 2 - wStar ^ 3) ^ 2 * hκ_sq

lemma annihilatorPoly_coeff_zero : annihilatorPoly.coeff 0 = 1 := by
  dsimp [annihilatorPoly]
  simp [Polynomial.coeff_add, Polynomial.coeff_sub, Polynomial.coeff_C_mul,
    Polynomial.coeff_X_pow, Polynomial.coeff_X, Polynomial.coeff_C, Polynomial.coeff_one]

lemma annihilatorPoly_natDegree : annihilatorPoly.natDegree = 6 := by
  have hlc : annihilatorPoly.coeff 6 = 2 := by
    dsimp [annihilatorPoly]
    simp [Polynomial.coeff_add, Polynomial.coeff_sub, Polynomial.coeff_C_mul,
      Polynomial.coeff_X_pow, Polynomial.coeff_X, Polynomial.coeff_C, Polynomial.coeff_one]
  have hle : annihilatorPoly.natDegree ≤ 6 := by
    dsimp [annihilatorPoly]; compute_degree!
  exact le_antisymm hle (Polynomial.le_natDegree_of_ne_zero (by rw [hlc]; norm_num))

lemma annihilatorPoly_leadingCoeff : annihilatorPoly.leadingCoeff = 2 := by
  rw [Polynomial.leadingCoeff, annihilatorPoly_natDegree]
  dsimp [annihilatorPoly]
  simp [Polynomial.coeff_add, Polynomial.coeff_sub, Polynomial.coeff_C_mul,
    Polynomial.coeff_X_pow, Polynomial.coeff_X, Polynomial.coeff_C, Polynomial.coeff_one]

lemma annihilatorPoly_isPrimitive : annihilatorPoly.IsPrimitive := by
  intro r hr
  obtain ⟨q, hq⟩ := hr
  have h0 := congr_arg (fun p => p.coeff 0) hq
  rw [annihilatorPoly_coeff_zero, Polynomial.coeff_C_mul] at h0
  exact isUnit_of_dvd_one ⟨q.coeff 0, h0⟩

/-- Direct irrationality of `w_*` from the quadratic relation over `ℚ(√2)`. -/
theorem wStar_irrational : Irrational wStar := by
  intro ⟨q, hq⟩
  have hquad := wStar_quad_relation
  rw [← hq] at hquad
  by_cases hB : (-5 * q + 18 * q ^ 2 - q ^ 3 : ℚ) = 0
  · have hB' : (-5 * (q : ℝ) + 18 * (q : ℝ) ^ 2 - (q : ℝ) ^ 3) = 0 := by exact_mod_cast hB
    rw [hB', mul_zero, add_zero] at hquad
    have h2 : (4 * (q : ℝ)) ^ 2 = 2 := by linarith
    have hsqrt : Real.sqrt 2 = |4 * (q : ℝ)| := by rw [← h2, Real.sqrt_sq_eq_abs]
    exact irrational_sqrt_two ⟨|4 * q|, by push_cast; exact hsqrt.symm⟩
  · have hB' : (-5 * (q : ℝ) + 18 * (q : ℝ) ^ 2 - (q : ℝ) ^ 3) ≠ 0 := by exact_mod_cast hB
    have hsqrt : (((1 - 8 * q ^ 2 + 2 * (-5 * q + 18 * q ^ 2 - q ^ 3)) /
                   (-5 * q + 18 * q ^ 2 - q ^ 3) : ℚ) : ℝ) = Real.sqrt 2 := by
      push_cast
      rw [div_eq_iff hB']
      linarith
    exact irrational_sqrt_two ⟨_, hsqrt⟩

/-- Mod-5 reduction of `annihilatorPoly` (monic: `2⁻¹ = 3 mod 5`). -/
private noncomputable def F5 : (ZMod 5)[X] :=
  X ^ 6 + C 3 * X ^ 4 + C 3 * X ^ 3 + C 3 * X ^ 2 + C 3

private lemma mod5_deg1_check : ∀ a : ZMod 5, a ^ 6 + 3 * a ^ 4 + 3 * a ^ 3 + 3 * a ^ 2 + 3 ≠ 0 := by
  decide

private lemma mod5_deg2_check : ∀ a b : ZMod 5,
    let c := -a
    let d := 3 - a * c - b
    let e := 3 - a * d - b * c
    let f := 3 - a * e - b * d
    ¬(a * f + b * e = 0 ∧ b * f = 3) := by decide

private lemma mod5_deg3_check : ∀ a b c : ZMod 5,
    let d := -a
    let e := 3 - a * d - b
    let f := 3 - a * e - b * d - c
    ¬(a * f + b * e + c * d = 3 ∧ b * f + c * e = 0 ∧ c * f = 3) := by decide

private lemma two_ne_zero_mod5 : (2 : ZMod 5) ≠ 0 := by decide

private lemma map_annihilatorPoly_mod5 :
    Polynomial.map (Int.castRingHom (ZMod 5)) annihilatorPoly = C (2 : ZMod 5) * F5 := by
  dsimp [annihilatorPoly, F5]
  simp only [Polynomial.map_add, Polynomial.map_sub, Polynomial.map_mul, Polynomial.map_pow,
    Polynomial.map_C, Polynomial.map_X, map_ofNat]
  ext n
  rcases n with _ | _ | _ | _ | _ | _ | _ | n <;>
    simp [Polynomial.coeff_add, Polynomial.coeff_sub, Polynomial.coeff_C_mul,
      Polynomial.coeff_X_pow, Polynomial.coeff_X, Polynomial.coeff_C, Polynomial.coeff_one]
  all_goals decide

private lemma F5_natDegree : F5.natDegree = 6 := by
  dsimp [F5]; compute_degree!

private lemma F5_monic : F5.Monic := by
  rw [Polynomial.Monic, Polynomial.leadingCoeff, F5_natDegree]
  dsimp [F5]; simp [coeff_X_pow]

/-- `F5` has no divisor of degree 1, 2, or 3 in `(ZMod 5)[X]`, hence is irreducible over `ZMod 5`. -/
private lemma F5_irreducible : Irreducible F5 := by
  have : Fact (Nat.Prime 5) := ⟨by decide⟩
  have hdeg1 : ∀ a : ZMod 5, F5.eval a ≠ 0 := by
    intro a
    dsimp [F5]
    simp only [Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
      Polynomial.eval_C, Polynomial.eval_X]
    exact mod5_deg1_check a
  have hdeg2 : ∀ a b : ZMod 5, ¬((X ^ 2 + C a * X + C b) ∣ F5) := by
    intro a b ⟨q, hq⟩
    have hq_deg : q.natDegree = 4 := by
      have hm : (X ^ 2 + C a * X + C b : (ZMod 5)[X]).Monic := by monicity!
      have hq0 : q ≠ 0 := fun h => by rw [h, mul_zero] at hq; exact F5_monic.ne_zero hq
      have h1 : (X ^ 2 + C a * X + C b : (ZMod 5)[X]).natDegree = 2 := by compute_degree!
      have h2 := congr_arg Polynomial.natDegree hq
      rw [F5_natDegree, Polynomial.natDegree_mul hm.ne_zero hq0, h1] at h2
      omega
    have hqhi : ∀ k, 4 < k → q.coeff k = 0 := fun k hk =>
      Polynomial.coeff_eq_zero_of_natDegree_lt (by omega)
    have hq4 : q.coeff 4 = 1 := by
      have h6 := congr_arg (fun p => p.coeff 6) hq
      have hF6 : F5.coeff 6 = 1 := by dsimp [F5]; simp [coeff_X_pow]
      rw [hF6] at h6
      simp [Polynomial.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk,
        Finset.sum_range_succ, coeff_X_pow, Polynomial.coeff_X, hqhi] at h6
      exact h6.symm
    have h5 := congr_arg (fun p => p.coeff 5) hq
    have h4 := congr_arg (fun p => p.coeff 4) hq
    have h3 := congr_arg (fun p => p.coeff 3) hq
    have h2 := congr_arg (fun p => p.coeff 2) hq
    have h1 := congr_arg (fun p => p.coeff 1) hq
    have h0 := congr_arg (fun p => p.coeff 0) hq
    simp [F5, Polynomial.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk,
      Finset.sum_range_succ, coeff_X_pow, Polynomial.coeff_X, hq4, hqhi] at h5 h4 h3 h2 h1 h0
    set c := q.coeff 3; set d := q.coeff 2; set e := q.coeff 1; set f := q.coeff 0
    have hc : c = -a := by linear_combination -h5
    have hd : d = 3 - a * c - b := by linear_combination -h4
    have he : e = 3 - a * d - b * c := by linear_combination -h3
    have hf : f = 3 - a * e - b * d := by linear_combination -h2
    have hr1 : a * f + b * e = 0 := by linear_combination -h1
    have hr0 : b * f = 3 := by linear_combination -h0
    exact mod5_deg2_check a b ⟨by rw [← hc, ← hd, ← he, ← hf]; exact hr1,
                               by rw [← hc, ← hd, ← he, ← hf]; exact hr0⟩
  have hdeg3 : ∀ a b c : ZMod 5, ¬((X ^ 3 + C a * X ^ 2 + C b * X + C c) ∣ F5) := by
    intro a b c ⟨q, hq⟩
    have hq_deg : q.natDegree = 3 := by
      have hm : (X ^ 3 + C a * X ^ 2 + C b * X + C c : (ZMod 5)[X]).Monic := by monicity!
      have hq0 : q ≠ 0 := fun h => by rw [h, mul_zero] at hq; exact F5_monic.ne_zero hq
      have h1 : (X ^ 3 + C a * X ^ 2 + C b * X + C c : (ZMod 5)[X]).natDegree = 3 := by compute_degree!
      have h2 := congr_arg Polynomial.natDegree hq
      rw [F5_natDegree, Polynomial.natDegree_mul hm.ne_zero hq0, h1] at h2
      omega
    have hqhi : ∀ k, 3 < k → q.coeff k = 0 := fun k hk =>
      Polynomial.coeff_eq_zero_of_natDegree_lt (by omega)
    have hq3 : q.coeff 3 = 1 := by
      have h6 := congr_arg (fun p => p.coeff 6) hq
      have hF6 : F5.coeff 6 = 1 := by dsimp [F5]; simp [coeff_X_pow]
      rw [hF6] at h6
      simp [Polynomial.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk,
        Finset.sum_range_succ, coeff_X_pow, Polynomial.coeff_X, hqhi] at h6
      exact h6.symm
    have h5 := congr_arg (fun p => p.coeff 5) hq
    have h4 := congr_arg (fun p => p.coeff 4) hq
    have h3 := congr_arg (fun p => p.coeff 3) hq
    have h2 := congr_arg (fun p => p.coeff 2) hq
    have h1 := congr_arg (fun p => p.coeff 1) hq
    have h0 := congr_arg (fun p => p.coeff 0) hq
    simp [F5, Polynomial.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk,
      Finset.sum_range_succ, coeff_X_pow, Polynomial.coeff_X, hq3, hqhi] at h5 h4 h3 h2 h1 h0
    set d := q.coeff 2; set e := q.coeff 1; set f := q.coeff 0
    have hd : d = -a := by linear_combination -h5
    have he : e = 3 - a * d - b := by linear_combination -h4
    have hf : f = 3 - a * e - b * d - c := by linear_combination -h3
    have hr2 : a * f + b * e + c * d = 3 := by linear_combination -h2
    have hr1 : b * f + c * e = 0 := by linear_combination -h1
    have hr0 : c * f = 3 := by linear_combination -h0
    exact mod5_deg3_check a b c ⟨by rw [← hd, ← he, ← hf]; exact hr2,
                                 by rw [← hd, ← he, ← hf]; exact hr1,
                                 by rw [← hd, ← he, ← hf]; exact hr0⟩
  rw [irreducible_iff]
  refine ⟨fun hu => by have := Polynomial.natDegree_eq_zero_of_isUnit hu; rw [F5_natDegree] at this; omega, ?_⟩
  intro p q hpq
  have hp0 : p ≠ 0 := fun h => by rw [h, zero_mul] at hpq; exact F5_monic.ne_zero hpq
  have hq0 : q ≠ 0 := fun h => by rw [h, mul_zero] at hpq; exact F5_monic.ne_zero hpq
  have hdeg : p.natDegree + q.natDegree = 6 := by
    rw [← Polynomial.natDegree_mul hp0 hq0, ← hpq, F5_natDegree]
  by_contra hnu
  push Not at hnu
  have hp_pos : 0 < p.natDegree := by
    by_contra h0; push Not at h0
    have h0' : p.natDegree = 0 := Nat.eq_zero_of_le_zero h0
    exact hnu.1 (Polynomial.isUnit_iff_degree_eq_zero.mpr (by rw [Polynomial.degree_eq_natDegree hp0, h0']; rfl))
  have hq_pos : 0 < q.natDegree := by
    by_contra h0; push Not at h0
    have h0' : q.natDegree = 0 := Nat.eq_zero_of_le_zero h0
    exact hnu.2 (Polynomial.isUnit_iff_degree_eq_zero.mpr (by rw [Polynomial.degree_eq_natDegree hq0, h0']; rfl))
  have hsmall : ∃ r : (ZMod 5)[X], r.Monic ∧ r ∣ F5 ∧ 1 ≤ r.natDegree ∧ r.natDegree ≤ 3 := by
    by_cases hle : p.natDegree ≤ 3
    · refine ⟨C p.leadingCoeff⁻¹ * p, ?_, ?_, ?_, ?_⟩
      · rw [Polynomial.Monic, Polynomial.leadingCoeff_mul, Polynomial.leadingCoeff_C,
            inv_mul_cancel₀ (Polynomial.leadingCoeff_ne_zero.mpr hp0)]
      · exact dvd_trans (dvd_of_mul_left_eq (C p.leadingCoeff) (by
          rw [← mul_assoc, ← map_mul, mul_inv_cancel₀ (Polynomial.leadingCoeff_ne_zero.mpr hp0), map_one, one_mul]))
          ⟨q, hpq⟩
      · rw [Polynomial.natDegree_C_mul (inv_ne_zero (Polynomial.leadingCoeff_ne_zero.mpr hp0))]; omega
      · rw [Polynomial.natDegree_C_mul (inv_ne_zero (Polynomial.leadingCoeff_ne_zero.mpr hp0))]; omega
    · refine ⟨C q.leadingCoeff⁻¹ * q, ?_, ?_, ?_, ?_⟩
      · rw [Polynomial.Monic, Polynomial.leadingCoeff_mul, Polynomial.leadingCoeff_C,
            inv_mul_cancel₀ (Polynomial.leadingCoeff_ne_zero.mpr hq0)]
      · exact dvd_trans (dvd_of_mul_left_eq (C q.leadingCoeff) (by
          rw [← mul_assoc, ← map_mul, mul_inv_cancel₀ (Polynomial.leadingCoeff_ne_zero.mpr hq0), map_one, one_mul]))
          ⟨p, by rw [mul_comm]; exact hpq⟩
      · rw [Polynomial.natDegree_C_mul (inv_ne_zero (Polynomial.leadingCoeff_ne_zero.mpr hq0))]; omega
      · rw [Polynomial.natDegree_C_mul (inv_ne_zero (Polynomial.leadingCoeff_ne_zero.mpr hq0))]; omega
  obtain ⟨r, hr_monic, hr_dvd, hr1, hr3⟩ := hsmall
  interval_cases hd : r.natDegree
  · have hr_eq : r = X + C (r.coeff 0) := by
      ext n; rcases n with _ | _ | n
      · simp
      · have hlc := hr_monic.leadingCoeff; rw [Polynomial.leadingCoeff, hd] at hlc; simp [hlc]
      · simp [Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : r.natDegree < n + 2), Polynomial.coeff_X]
    rw [hr_eq] at hr_dvd
    obtain ⟨s, hs⟩ := hr_dvd
    have hev := congr_arg (Polynomial.eval (-r.coeff 0)) hs
    simp at hev
    exact hdeg1 (-r.coeff 0) hev
  · have hr_eq : r = X ^ 2 + C (r.coeff 1) * X + C (r.coeff 0) := by
      ext n; rcases n with _ | _ | _ | n
      · simp
      · simp
      · have hlc := hr_monic.leadingCoeff; rw [Polynomial.leadingCoeff, hd] at hlc; simp [hlc]
      · simp [Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : r.natDegree < n + 3), coeff_X_pow]
    rw [hr_eq] at hr_dvd
    exact hdeg2 (r.coeff 1) (r.coeff 0) hr_dvd
  · have hr_eq : r = X ^ 3 + C (r.coeff 2) * X ^ 2 + C (r.coeff 1) * X + C (r.coeff 0) := by
      ext n; rcases n with _ | _ | _ | _ | n
      · simp
      · simp
      · simp
      · have hlc := hr_monic.leadingCoeff; rw [Polynomial.leadingCoeff, hd] at hlc; simp [hlc]
      · simp [Polynomial.coeff_eq_zero_of_natDegree_lt (by omega : r.natDegree < n + 4), coeff_X_pow]
    rw [hr_eq] at hr_dvd
    exact hdeg3 (r.coeff 2) (r.coeff 1) (r.coeff 0) hr_dvd

/-- `annihilatorPoly` is irreducible in `ℤ[X]` (Paper II, Appendix D). -/
theorem annihilatorPoly_irreducible : Irreducible annihilatorPoly := by
  have : Fact (Nat.Prime 5) := ⟨by decide⟩
  have hmap_irr : Irreducible (Polynomial.map (Int.castRingHom (ZMod 5)) annihilatorPoly) := by
    rw [map_annihilatorPoly_mod5]
    have h2u : IsUnit (C (2 : ZMod 5)) := Polynomial.isUnit_C.mpr (isUnit_iff_ne_zero.mpr two_ne_zero_mod5)
    exact (associated_unit_mul_left F5 (C (2 : ZMod 5)) h2u).irreducible_iff.mpr F5_irreducible
  have hdeg : (Polynomial.map (Int.castRingHom (ZMod 5)) annihilatorPoly).natDegree =
      annihilatorPoly.natDegree := by
    rw [map_annihilatorPoly_mod5, Polynomial.natDegree_C_mul two_ne_zero_mod5,
        F5_natDegree, annihilatorPoly_natDegree]
  rw [irreducible_iff]
  refine ⟨fun hu => by
    have := Polynomial.natDegree_eq_zero_of_isUnit hu
    rw [annihilatorPoly_natDegree] at this; omega, ?_⟩
  intro p q hpq
  have hmap_pq : Polynomial.map (Int.castRingHom (ZMod 5)) annihilatorPoly =
      Polynomial.map (Int.castRingHom (ZMod 5)) p *
      Polynomial.map (Int.castRingHom (ZMod 5)) q := by
    rw [hpq, Polynomial.map_mul]
  have hp0 : p ≠ 0 := fun h => by
    rw [h, zero_mul] at hpq
    have := annihilatorPoly_leadingCoeff; rw [hpq] at this; simp at this
  have hq0 : q ≠ 0 := fun h => by
    rw [h, mul_zero] at hpq
    have := annihilatorPoly_leadingCoeff; rw [hpq] at this; simp at this
  have hdeg_pq : p.natDegree + q.natDegree = 6 := by
    rw [← Polynomial.natDegree_mul hp0 hq0, ← hpq, annihilatorPoly_natDegree]
  have hdeg_map_p : (Polynomial.map (Int.castRingHom (ZMod 5)) p).natDegree ≤ p.natDegree :=
    Polynomial.natDegree_map_le
  have hdeg_map_q : (Polynomial.map (Int.castRingHom (ZMod 5)) q).natDegree ≤ q.natDegree :=
    Polynomial.natDegree_map_le
  have hmap_p0 : Polynomial.map (Int.castRingHom (ZMod 5)) p ≠ 0 := fun h => by
    rw [h, zero_mul] at hmap_pq; exact hmap_irr.ne_zero hmap_pq
  have hmap_q0 : Polynomial.map (Int.castRingHom (ZMod 5)) q ≠ 0 := fun h => by
    rw [h, mul_zero] at hmap_pq; exact hmap_irr.ne_zero hmap_pq
  have hdeg_map_sum : (Polynomial.map (Int.castRingHom (ZMod 5)) p).natDegree +
      (Polynomial.map (Int.castRingHom (ZMod 5)) q).natDegree = 6 := by
    rw [← Polynomial.natDegree_mul hmap_p0 hmap_q0, ← hmap_pq, hdeg, annihilatorPoly_natDegree]
  have hdeg_eq_p : (Polynomial.map (Int.castRingHom (ZMod 5)) p).natDegree = p.natDegree := by omega
  have hdeg_eq_q : (Polynomial.map (Int.castRingHom (ZMod 5)) q).natDegree = q.natDegree := by omega
  rcases hmap_irr.isUnit_or_isUnit hmap_pq with hpu | hqu
  · left
    have hp_deg0 : p.natDegree = 0 := by
      rw [← hdeg_eq_p]; exact Polynomial.natDegree_eq_zero_of_isUnit hpu
    have hp_eq : p = C (p.coeff 0) := Polynomial.eq_C_of_natDegree_eq_zero hp_deg0
    have hdvd : p.coeff 0 ∣ annihilatorPoly.coeff 0 := by
      have h0 := congr_arg (fun r => r.coeff 0) hpq
      rw [hp_eq, Polynomial.coeff_C_mul] at h0
      exact ⟨q.coeff 0, h0⟩
    rw [annihilatorPoly_coeff_zero] at hdvd
    rw [hp_eq]
    exact Polynomial.isUnit_C.mpr (isUnit_of_dvd_one hdvd)
  · right
    have hq_deg0 : q.natDegree = 0 := by
      rw [← hdeg_eq_q]; exact Polynomial.natDegree_eq_zero_of_isUnit hqu
    have hq_eq : q = C (q.coeff 0) := Polynomial.eq_C_of_natDegree_eq_zero hq_deg0
    have hdvd : q.coeff 0 ∣ annihilatorPoly.coeff 0 := by
      have h0 := congr_arg (fun r => r.coeff 0) hpq
      rw [hq_eq, mul_comm, Polynomial.coeff_C_mul] at h0
      exact ⟨p.coeff 0, h0⟩
    rw [annihilatorPoly_coeff_zero] at hdvd
    rw [hq_eq]
    exact Polynomial.isUnit_C.mpr (isUnit_of_dvd_one hdvd)

/-! ### Part 5: Non-Attainment by Any Finite-Dimensional Matrix Projection -/

/-- The trace of any idempotent complex matrix `P² = P` is a natural number (its rank). -/
theorem trace_idempotent_eq_nat {n : ℕ} (P : Matrix (Fin n) (Fin n) ℂ) (hP : P * P = P) :
    ∃ k : ℕ, Matrix.trace P = (k : ℂ) := by
  let f : (Fin n → ℂ) →ₗ[ℂ] (Fin n → ℂ) := P.mulVecLin
  have hf : f.comp f = f := by
    rw [← Matrix.mulVecLin_mul, hP]
  have hcompl : IsCompl (LinearMap.range f) (LinearMap.ker f) := by
    rw [isCompl_iff]
    constructor
    · rw [disjoint_iff]
      ext x
      simp only [Submodule.mem_inf, LinearMap.mem_range, LinearMap.mem_ker, Submodule.mem_bot]
      constructor
      · rintro ⟨⟨y, rfl⟩, hx⟩
        have := congr_arg (fun g : (Fin n → ℂ) →ₗ[ℂ] (Fin n → ℂ) => g y) hf
        simpa [LinearMap.comp_apply, hx] using this.symm
      · rintro rfl; exact ⟨⟨0, map_zero f⟩, map_zero f⟩
    · rw [codisjoint_iff, eq_top_iff]
      intro x _
      rw [Submodule.mem_sup]
      refine ⟨f x, ⟨x, rfl⟩, x - f x, ?_, by abel⟩
      rw [LinearMap.mem_ker, map_sub]
      have := congr_arg (fun g : (Fin n → ℂ) →ₗ[ℂ] (Fin n → ℂ) => g x) hf
      simp [LinearMap.comp_apply] at this
      rw [this, sub_self]
  let b1 := Module.Basis.ofVectorSpace ℂ (LinearMap.range f)
  let b2 := Module.Basis.ofVectorSpace ℂ (LinearMap.ker f)
  let b := b1.prod b2
  let e : (LinearMap.range f × LinearMap.ker f) ≃ₗ[ℂ] (Fin n → ℂ) :=
    Submodule.prodEquivOfIsCompl (LinearMap.range f) (LinearMap.ker f) hcompl
  let B := b.map e
  have htr : Matrix.trace P = LinearMap.trace ℂ (Fin n → ℂ) f := by
    rw [LinearMap.trace_eq_matrix_trace ℂ (Pi.basisFun ℂ (Fin n)) f]
    congr 1
    ext i j
    simp [f, Matrix.mulVec, dotProduct, Pi.single_apply]
  rw [htr, LinearMap.trace_eq_matrix_trace ℂ B f]
  have hdiag : ∀ i, LinearMap.toMatrix B B f i i = Sum.elim (fun _ => (1 : ℂ)) (fun _ => (0 : ℂ)) i := by
    intro i
    rw [LinearMap.toMatrix_apply]
    rcases i with i1 | i2
    · have hmem : B (Sum.inl i1) ∈ LinearMap.range f := by
        simp [B, b, e, Module.Basis.prod_apply]
      obtain ⟨y, hy⟩ := hmem
      have hfix : f (B (Sum.inl i1)) = B (Sum.inl i1) := by
        rw [← hy]
        exact congr_arg (fun g : (Fin n → ℂ) →ₗ[ℂ] (Fin n → ℂ) => g y) hf
      rw [hfix, Module.Basis.repr_self, Finsupp.single_eq_same]
      rfl
    · have hker : f (B (Sum.inr i2)) = 0 := by
        have hmem : B (Sum.inr i2) ∈ LinearMap.ker f := by
          simp [B, b, e, Module.Basis.prod_apply]
        exact LinearMap.mem_ker.mp hmem
      rw [hker, map_zero]
      rfl
  refine ⟨Fintype.card (Module.Basis.ofVectorSpaceIndex ℂ (LinearMap.range f)), ?_⟩
  simp [Matrix.trace, Matrix.diag, hdiag]

/-- Non-attainment (Paper II, Theorem D.1): no finite-dimensional matrix projection `P² = P`
    has normalized trace equal to `w_*`. -/
theorem matrix_projection_normalized_trace_ne_wStar {n : ℕ} (_hn : 0 < n)
    (P : Matrix (Fin n) (Fin n) ℂ) (hP : P * P = P) :
    (Matrix.trace P).re / (n : ℝ) ≠ wStar := by
  intro heq
  obtain ⟨k, hk⟩ := trace_idempotent_eq_nat P hP
  have hrat : ((k / n : ℚ) : ℝ) = wStar := by
    push_cast
    rw [← heq, hk]
    simp
  exact wStar_irrational ⟨(k : ℚ) / (n : ℚ), hrat⟩

/-! ### Part 6: Theorem D.1 — Ungauged Gram Matrix, Necessity (`t ≤ a_*`) & Forced Weight (`w_*`) -/

/-- The four Dykema–Juschenko Example 4.3 unit vectors in `ℂ²`:
    `e₁, e₂, (e₁ + e₂)/√2, (i e₁ + e₂)/√2`. -/
noncomputable def djVec : Fin 4 → Fin 2 → ℂ
  | 0 => ![1, 0]
  | 1 => ![0, 1]
  | 2 => ![((1 / Real.sqrt 2 : ℝ) : ℂ), ((1 / Real.sqrt 2 : ℝ) : ℂ)]
  | 3 => ![Complex.I * ((1 / Real.sqrt 2 : ℝ) : ℂ), ((1 / Real.sqrt 2 : ℝ) : ℂ)]

/-- The original ungauged Dykema–Juschenko Gram matrix `X_t^orig` with off-diagonal visibility `t`:
    diagonal entries `1` and off-diagonal entries `t ⟨djVec j, djVec k⟩`. -/
noncomputable def ungaugedX (t : ℝ) (j k : Fin 4) : ℂ :=
  if j = k then 1 else (t : ℂ) * ∑ r : Fin 2, star (djVec j r) * djVec k r

/-- Unit-modulus diagonal gauge `d = (1, e^{-2ip}, e^{-ip}, e^{-3ip})` with `p = π/8`. -/
noncomputable def gaugeDiag : Fin 4 → ℂ
  | 0 => 1
  | 1 => Complex.exp (((-(2 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I)
  | 2 => Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I)
  | 3 => Complex.exp (((-(3 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I)

lemma gaugeDiag_norm (j : Fin 4) : ‖gaugeDiag j‖ = 1 := by
  fin_cases j <;> dsimp [gaugeDiag]
  · exact norm_one
  · exact Complex.norm_exp_ofReal_mul_I _
  · exact Complex.norm_exp_ofReal_mul_I _
  · exact Complex.norm_exp_ofReal_mul_I _

/-- Exact gauge equivalence between `gaugedX t` and `ungaugedX t`:
    `gaugedX t j k = star (gaugeDiag j) * ungaugedX t j k * gaugeDiag k`. -/
theorem gaugedX_eq_gauge_ungaugedX (t : ℝ) (j k : Fin 4) :
    gaugedX t j k = star (gaugeDiag j) * ungaugedX t j k * gaugeDiag k := by
  have h12 : ((1 / Real.sqrt 2 : ℝ) : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ) = (1 / 2 : ℂ) := by
    have h1 : (1 / Real.sqrt 2) * (1 / Real.sqrt 2) = (2 : ℝ)⁻¹ := by
      rw [one_div_mul_one_div, Real.mul_self_sqrt (by norm_num), one_div]
    have h2 : ((1 / Real.sqrt 2 : ℝ) : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ) = ((2 : ℝ) : ℂ)⁻¹ := by
      exact_mod_cast h1
    simpa [one_div] using h2
  have hs2_inv : Real.sqrt 2 / 2 = 1 / Real.sqrt 2 := by
    rw [div_eq_div_iff (by norm_num) (ne_of_gt (Real.sqrt_pos.mpr (by norm_num))),
        Real.mul_self_sqrt (by norm_num), one_mul]
  have hexp_mul : ∀ x y : ℝ,
      Complex.exp ((x : ℂ) * Complex.I) * Complex.exp ((y : ℂ) * Complex.I) =
      Complex.exp (((x + y : ℝ) : ℂ) * Complex.I) := by
    intro x y; rw [← Complex.exp_add]; congr 1; push_cast; ring
  have h_e4p : Complex.exp (((4 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) = Complex.I := by
    rw [show (4 * (Real.pi / 8) : ℝ) = Real.pi / 2 by ring]
    apply Complex.ext
    · rw [cexp_ofReal_I_re, Real.cos_pi_div_two, Complex.I_re]
    · rw [cexp_ofReal_I_im, Real.sin_pi_div_two, Complex.I_im]
  have h_em4p : Complex.exp (((-(4 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I) = -Complex.I := by
    rw [show (-(4 * (Real.pi / 8)) : ℝ) = -(Real.pi / 2) by ring]
    apply Complex.ext
    · rw [cexp_ofReal_I_re, Real.cos_neg, Real.cos_pi_div_two]; simp
    · rw [cexp_ofReal_I_im, Real.sin_neg, Real.sin_pi_div_two]; simp
  have h_e2p : Complex.exp (((2 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) =
      ((1 / Real.sqrt 2 : ℝ) : ℂ) * (1 + Complex.I) := by
    rw [show (2 * (Real.pi / 8) : ℝ) = Real.pi / 4 by ring]
    apply Complex.ext
    · rw [cexp_ofReal_I_re, Real.cos_pi_div_four, hs2_inv]
      simp only [Complex.mul_re, Complex.add_re, Complex.add_im, Complex.one_re, Complex.one_im,
        Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im]; ring
    · rw [cexp_ofReal_I_im, Real.sin_pi_div_four, hs2_inv]
      simp only [Complex.mul_im, Complex.add_re, Complex.add_im, Complex.one_re, Complex.one_im,
        Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im]; ring
  have h_em2p : Complex.exp (((-(2 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I) =
      ((1 / Real.sqrt 2 : ℝ) : ℂ) * (1 - Complex.I) := by
    rw [show (-(2 * (Real.pi / 8)) : ℝ) = -(Real.pi / 4) by ring]
    apply Complex.ext
    · rw [cexp_ofReal_I_re, Real.cos_neg, Real.cos_pi_div_four, hs2_inv]
      simp only [Complex.mul_re, Complex.sub_re, Complex.sub_im, Complex.one_re, Complex.one_im,
        Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im]; ring
    · rw [cexp_ofReal_I_im, Real.sin_neg, Real.sin_pi_div_four, hs2_inv]
      simp only [Complex.mul_im, Complex.sub_re, Complex.sub_im, Complex.one_re, Complex.one_im,
        Complex.I_re, Complex.I_im, Complex.ofReal_re, Complex.ofReal_im]; ring
  fin_cases j <;> fin_cases k <;>
    simp only [gaugedX, ungaugedX, gaugeDiag, djVec, Fin.isValue, Fin.zero_eta, Fin.mk_one,
      Fin.reduceFinMk, Fin.reduceEq, ↓reduceIte,
      Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.head_cons,
      star_one, star_zero, star_mul, star_exp_ofReal_I, neg_neg, Complex.star_def,
      map_zero, map_one, map_mul, Complex.conj_I, Complex.conj_ofReal, zero_mul, mul_zero,
      one_mul, mul_one, add_zero, zero_add]
  · -- (0, 2)
    push_cast; ring
  · -- (0, 3)
    have hI4 : Complex.I * Complex.exp (((-(3 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I) =
        Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) := by
      calc Complex.I * Complex.exp (((-(3 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I)
          = Complex.exp (((4 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) *
            Complex.exp (((-(3 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I) := by rw [h_e4p]
        _ = Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) := by
            rw [hexp_mul]; congr 2; push_cast; ring
    rw [show (t : ℂ) * (Complex.I * ((1 / Real.sqrt 2 : ℝ) : ℂ)) *
        Complex.exp (((-(3 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I) =
        ((t / Real.sqrt 2 : ℝ) : ℂ) * (Complex.I *
          Complex.exp (((-(3 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I)) by push_cast; ring, hI4]
  · -- (1, 1)
    rw [hexp_mul]; simp
  · -- (1, 2)
    rw [show Complex.exp (((2 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) *
        ((t : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ)) *
        Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I) =
        ((t / Real.sqrt 2 : ℝ) : ℂ) * (Complex.exp (((2 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) *
          Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I)) by push_cast; ring,
        hexp_mul]
    congr 2; push_cast; ring
  · -- (1, 3)
    rw [show Complex.exp (((2 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) *
        ((t : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ)) *
        Complex.exp (((-(3 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I) =
        ((t / Real.sqrt 2 : ℝ) : ℂ) * (Complex.exp (((2 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) *
          Complex.exp (((-(3 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I)) by push_cast; ring,
        hexp_mul]
    congr 2; push_cast; ring
  · -- (2, 0)
    push_cast; ring
  · -- (2, 1)
    rw [show Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) *
        ((t : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ)) *
        Complex.exp (((-(2 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I) =
        ((t / Real.sqrt 2 : ℝ) : ℂ) * (Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) *
          Complex.exp (((-(2 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I)) by push_cast; ring,
        hexp_mul]
    congr 2; push_cast; ring
  · -- (2, 2)
    rw [hexp_mul]; simp
  · -- (2, 3)
    have hprod : Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) *
        ((t : ℂ) * (((1 / Real.sqrt 2 : ℝ) : ℂ) * (Complex.I * ((1 / Real.sqrt 2 : ℝ) : ℂ)) +
          ((1 / Real.sqrt 2 : ℝ) : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ))) *
        Complex.exp (((-(3 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I) =
        (t : ℂ) * (((1 / Real.sqrt 2 : ℝ) : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ) * (1 + Complex.I)) *
        (Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) *
          Complex.exp (((-(3 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I)) := by ring
    rw [hprod, hexp_mul, show (Real.pi / 8 + -(3 * (Real.pi / 8)) : ℝ) = -(2 * (Real.pi / 8)) by ring,
        h_em2p, h12]
    have hI : (1 + Complex.I) * (1 - Complex.I) = 2 := by
      linear_combination -Complex.I_mul_I
    calc ((t / Real.sqrt 2 : ℝ) : ℂ)
        = (t : ℂ) * ((1 / 2 : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ) * 2) := by push_cast; ring
      _ = (t : ℂ) * ((1 / 2 : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ) * ((1 + Complex.I) * (1 - Complex.I))) := by rw [hI]
      _ = _ := by ring
  · -- (3, 0)
    have hIm4 : Complex.exp (((3 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) * (-Complex.I) =
        Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I) := by
      calc Complex.exp (((3 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) * (-Complex.I)
          = Complex.exp (((3 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) *
            Complex.exp (((-(4 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I) := by rw [h_em4p]
        _ = Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I) := by
            rw [hexp_mul]; congr 2; push_cast; ring
    rw [show Complex.exp (((3 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) *
        ((t : ℂ) * (-Complex.I * ((1 / Real.sqrt 2 : ℝ) : ℂ))) =
        ((t / Real.sqrt 2 : ℝ) : ℂ) * (Complex.exp (((3 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) * (-Complex.I)) by
          push_cast; ring, hIm4]
  · -- (3, 1)
    rw [show Complex.exp (((3 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) *
        ((t : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ)) *
        Complex.exp (((-(2 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I) =
        ((t / Real.sqrt 2 : ℝ) : ℂ) * (Complex.exp (((3 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) *
          Complex.exp (((-(2 * (Real.pi / 8)) : ℝ) : ℂ) * Complex.I)) by push_cast; ring,
        hexp_mul]
    congr 2; push_cast; ring
  · -- (3, 2)
    have hprod : Complex.exp (((3 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) *
        ((t : ℂ) * ((-Complex.I * ((1 / Real.sqrt 2 : ℝ) : ℂ)) * ((1 / Real.sqrt 2 : ℝ) : ℂ) +
          ((1 / Real.sqrt 2 : ℝ) : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ))) *
        Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I) =
        (t : ℂ) * (((1 / Real.sqrt 2 : ℝ) : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ) * (1 - Complex.I)) *
        (Complex.exp (((3 * (Real.pi / 8) : ℝ) : ℂ) * Complex.I) *
          Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I)) := by ring
    rw [hprod, hexp_mul, show (3 * (Real.pi / 8) + -(Real.pi / 8) : ℝ) = 2 * (Real.pi / 8) by ring,
        h_e2p, h12]
    have hI : (1 - Complex.I) * (1 + Complex.I) = 2 := by
      linear_combination -Complex.I_mul_I
    calc ((t / Real.sqrt 2 : ℝ) : ℂ)
        = (t : ℂ) * ((1 / 2 : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ) * 2) := by push_cast; ring
      _ = (t : ℂ) * ((1 / 2 : ℂ) * ((1 / Real.sqrt 2 : ℝ) : ℂ) * ((1 - Complex.I) * (1 + Complex.I))) := by rw [hI]
      _ = _ := by ring
  · -- (3, 3)
    rw [hexp_mul]; simp

set_option maxHeartbeats 400000 in
/-- Helper: given any finite probability law matching `gaugedX t`, compute the four exact
    moments `α₀ = 1/2`, `β₀ = (1 - t/√2)/2`, `a = (t/√2) cos(π/8)`, `b = -(t/√2) sin(π/8)`. -/
private lemma gaugedX_moments {ι : Type*} [Fintype ι] {t : ℝ}
    (μ : ι → ℝ) (hμ_sum : ∑ i, μ i = 1) (θ γ φ : ι → ℝ)
    (hmatch : ∀ j k : Fin 4,
      let u : ι → Fin 4 → ℂ := fun i =>
        ![1, Complex.exp ((θ i : ℂ) * Complex.I),
          Complex.exp ((γ i : ℂ) * Complex.I),
          Complex.exp (((γ i + φ i : ℝ) : ℂ) * Complex.I)]
      ∑ i : ι, (μ i : ℂ) * star (u i j) * u i k = gaugedX t j k) :
    let f := fun i => Real.cos (θ i / 2)
    let K := fun i => Real.sin (θ i / 2)
    let H := fun i => Real.cos (φ i / 2)
    let g := fun i => Real.sin (φ i / 2)
    let δ := fun i => γ i + (φ i - θ i) / 2
    (∑ i, μ i * (f i) ^ 2) = 1 / 2 ∧
    (∑ i, μ i * (g i) ^ 2) = (1 - t / Real.sqrt 2) / 2 ∧
    (∑ i, μ i * (f i * H i * Real.cos (δ i))) = (t / Real.sqrt 2) * Real.cos (Real.pi / 8) ∧
    (∑ i, μ i * (g i * K i * Real.sin (δ i))) = -(t / Real.sqrt 2) * Real.sin (Real.pi / 8) := by
  intro f K H g δ
  let V : ι → ℂ := fun i => Complex.exp ((θ i : ℂ) * Complex.I)
  let W : ι → ℂ := fun i => Complex.exp ((γ i : ℂ) * Complex.I)
  let Y : ι → ℂ := fun i => Complex.exp ((φ i : ℂ) * Complex.I)
  have hWY : ∀ i, Complex.exp (((γ i + φ i : ℝ) : ℂ) * Complex.I) = W i * Y i := by
    intro i; dsimp [W, Y]; rw [← Complex.exp_add]; congr 1; push_cast; ring
  have hunit : ∀ x : ℝ, star (Complex.exp ((x : ℂ) * Complex.I)) * Complex.exp ((x : ℂ) * Complex.I) = 1 := by
    intro x; rw [star_exp_ofReal_I, ← Complex.exp_add]; simp
  have hnormSq_re : ∀ z : ℂ, Complex.normSq z = (star z * z).re := by
    intro z
    have h : (Complex.normSq z : ℂ) = star z * z := by rw [mul_comm]; exact (Complex.mul_conj z).symm
    exact_mod_cast congr_arg Complex.re h
  have h01 : ∑ i, (μ i : ℂ) * V i = 0 := by
    have h := hmatch 0 1
    dsimp only [gaugedX] at h; rw [← h]
    apply Finset.sum_congr rfl; intro i _; change (μ i : ℂ) * V i = (μ i : ℂ) * star (1 : ℂ) * V i; simp
  have h10 : ∑ i, (μ i : ℂ) * star (V i) = 0 := by
    have h := hmatch 1 0
    dsimp only [gaugedX] at h; rw [← h]
    apply Finset.sum_congr rfl; intro i _; change (μ i : ℂ) * star (V i) = (μ i : ℂ) * star (V i) * 1; ring
  have h23 : ∑ i, (μ i : ℂ) * Y i = ((t / Real.sqrt 2 : ℝ) : ℂ) := by
    have h := hmatch 2 3
    dsimp only [gaugedX] at h; rw [← h]
    apply Finset.sum_congr rfl; intro i _
    change (μ i : ℂ) * Y i = (μ i : ℂ) * star (W i) * Complex.exp (((γ i + φ i : ℝ) : ℂ) * Complex.I)
    rw [hWY i]
    calc (μ i : ℂ) * Y i = (μ i : ℂ) * (star (W i) * W i) * Y i := by rw [hunit]; ring
      _ = (μ i : ℂ) * star (W i) * (W i * Y i) := by ring
  have h32 : ∑ i, (μ i : ℂ) * star (Y i) = ((t / Real.sqrt 2 : ℝ) : ℂ) := by
    have h := hmatch 3 2
    dsimp only [gaugedX] at h; rw [← h]
    apply Finset.sum_congr rfl; intro i _
    change (μ i : ℂ) * star (Y i) = (μ i : ℂ) * star (Complex.exp (((γ i + φ i : ℝ) : ℂ) * Complex.I)) * W i
    rw [hWY i, star_mul]
    calc (μ i : ℂ) * star (Y i) = (μ i : ℂ) * star (Y i) * (star (W i) * W i) := by rw [hunit]; ring
      _ = (μ i : ℂ) * (star (Y i) * star (W i)) * W i := by ring
  have h02 : ∑ i, (μ i : ℂ) * W i = ((t / Real.sqrt 2 : ℝ) : ℂ) * Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I) := by
    have h := hmatch 0 2
    dsimp only [gaugedX] at h; rw [← h]
    apply Finset.sum_congr rfl; intro i _; change (μ i : ℂ) * W i = (μ i : ℂ) * star (1 : ℂ) * W i; simp
  have h03 : ∑ i, (μ i : ℂ) * (W i * Y i) = ((t / Real.sqrt 2 : ℝ) : ℂ) * Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) := by
    have h := hmatch 0 3
    dsimp only [gaugedX] at h; rw [← h]
    apply Finset.sum_congr rfl; intro i _
    change (μ i : ℂ) * (W i * Y i) = (μ i : ℂ) * star (1 : ℂ) * Complex.exp (((γ i + φ i : ℝ) : ℂ) * Complex.I)
    rw [hWY i, star_one, mul_one]
  have h12 : ∑ i, (μ i : ℂ) * (star (V i) * W i) = ((t / Real.sqrt 2 : ℝ) : ℂ) * Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) := by
    have h := hmatch 1 2
    dsimp only [gaugedX] at h; rw [← h]
    apply Finset.sum_congr rfl; intro i _; change (μ i : ℂ) * (star (V i) * W i) = (μ i : ℂ) * star (V i) * W i; ring
  have h13 : ∑ i, (μ i : ℂ) * (star (V i) * (W i * Y i)) = ((t / Real.sqrt 2 : ℝ) : ℂ) * Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I) := by
    have h := hmatch 1 3
    dsimp only [gaugedX] at h; rw [← h]
    apply Finset.sum_congr rfl; intro i _
    change (μ i : ℂ) * (star (V i) * (W i * Y i)) = (μ i : ℂ) * star (V i) * Complex.exp (((γ i + φ i : ℝ) : ℂ) * Complex.I)
    rw [hWY i]; ring
  have hμc : ∑ i, (μ i : ℂ) = 1 := by exact_mod_cast hμ_sum
  have hre_sum : ∀ z : ι → ℂ, (∑ i, (μ i : ℂ) * z i).re = ∑ i, μ i * (z i).re := by
    intro z; simp only [Complex.re_sum, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero]
  refine ⟨?_, ?_, ?_, ?_⟩
  · -- α₀ = 1/2
    have hpt : ∀ i, ((f i) ^ 2 : ℝ) = (star ((1 + V i) / 2) * ((1 + V i) / 2)).re := fun i =>
      ((scalar_phase_moments_eq (θ i) (γ i) (φ i)).1).symm.trans (hnormSq_re _)
    simp only [hpt, ← hre_sum]
    have hsum : ∑ i, (μ i : ℂ) * (star ((1 + V i) / 2) * ((1 + V i) / 2)) = (1 / 2 : ℂ) := by
      have hexp : ∀ i, (μ i : ℂ) * (star ((1 + V i) / 2) * ((1 + V i) / 2)) =
          (1 / 4 : ℂ) * (2 * (μ i : ℂ) + (μ i : ℂ) * V i + (μ i : ℂ) * star (V i)) := by
        intro i
        have hv : star (V i) * V i = 1 := hunit (θ i)
        have hst : star ((1 + V i) / 2) = (1 + star (V i)) / 2 := by
          simp [star_div₀, star_add]
        rw [hst]
        linear_combination ((μ i : ℂ) / 4) * hv
      simp only [hexp, ← Finset.mul_sum, Finset.sum_add_distrib, hμc, h01, h10]
      ring
    rw [hsum]; norm_num
  · -- β₀ = (1 - t/√2)/2
    have hpt : ∀ i, ((g i) ^ 2 : ℝ) = (star (W i * (1 - Y i) / (2 * Complex.I)) * (W i * (1 - Y i) / (2 * Complex.I))).re := fun i =>
      ((scalar_phase_moments_eq (θ i) (γ i) (φ i)).2.1).symm.trans (hnormSq_re _)
    simp only [hpt, ← hre_sum]
    have hsum : ∑ i, (μ i : ℂ) * (star (W i * (1 - Y i) / (2 * Complex.I)) * (W i * (1 - Y i) / (2 * Complex.I))) =
        (((1 - t / Real.sqrt 2) / 2 : ℝ) : ℂ) := by
      have hexp : ∀ i, (μ i : ℂ) * (star (W i * (1 - Y i) / (2 * Complex.I)) * (W i * (1 - Y i) / (2 * Complex.I))) =
          (1 / 4 : ℂ) * (2 * (μ i : ℂ) - (μ i : ℂ) * Y i - (μ i : ℂ) * star (Y i)) := by
        intro i
        have hw : star (W i) * W i = 1 := hunit (γ i)
        have hy : star (Y i) * Y i = 1 := hunit (φ i)
        have hst : star (W i * (1 - Y i) / (2 * Complex.I)) = (1 - star (Y i)) * star (W i) / (-(2 * Complex.I)) := by
          simp [star_div₀, star_mul, star_sub, Complex.star_def, Complex.conj_I]; ring
        rw [hst]
        have hmul : ((1 - star (Y i)) * star (W i) / -(2 * Complex.I)) * (W i * (1 - Y i) / (2 * Complex.I)) =
            (star (W i) * W i) * ((1 - star (Y i)) * (1 - Y i)) / (-(4 * (Complex.I * Complex.I))) := by ring
        rw [hmul, hw, Complex.I_mul_I]
        linear_combination ((μ i : ℂ) / 4) * hy
      simp only [hexp, ← Finset.mul_sum, Finset.sum_sub_distrib, hμc, h23, h32]
      push_cast; ring
    rw [hsum]; simp
  · -- a = (t/√2) cos(π/8)
    have hpt : ∀ i, f i * H i * Real.cos (δ i) = (star ((1 + V i) / 2) * (W i * (1 + Y i) / 2)).re :=
      fun i => ((scalar_phase_moments_eq (θ i) (γ i) (φ i)).2.2.1).symm
    simp only [hpt, ← hre_sum]
    have hsum : ∑ i, (μ i : ℂ) * (star ((1 + V i) / 2) * (W i * (1 + Y i) / 2)) =
        (((t / Real.sqrt 2) * Real.cos (Real.pi / 8) : ℝ) : ℂ) := by
      have hexp : ∀ i, (μ i : ℂ) * (star ((1 + V i) / 2) * (W i * (1 + Y i) / 2)) =
          (1 / 4 : ℂ) * ((μ i : ℂ) * W i + (μ i : ℂ) * (W i * Y i) +
            (μ i : ℂ) * (star (V i) * W i) + (μ i : ℂ) * (star (V i) * (W i * Y i))) := by
        intro i
        have hst : star ((1 + V i) / 2) = (1 + star (V i)) / 2 := by simp [star_div₀, star_add]
        rw [hst]; ring
      simp only [hexp, ← Finset.mul_sum, Finset.sum_add_distrib, h02, h03, h12, h13]
      have hcos := exp_add_exp_neg (Real.pi / 8)
      rw [Complex.ofReal_mul]
      linear_combination (((t / Real.sqrt 2 : ℝ) : ℂ) / 2) * hcos
    rw [hsum]; simp
  · -- b = -(t/√2) sin(π/8)
    have hpt : ∀ i, g i * K i * Real.sin (δ i) = (star ((1 - V i) / 2) * (W i * (1 - Y i) / (2 * Complex.I))).re :=
      fun i => ((scalar_phase_moments_eq (θ i) (γ i) (φ i)).2.2.2).symm
    simp only [hpt, ← hre_sum]
    have hsum : ∑ i, (μ i : ℂ) * (star ((1 - V i) / 2) * (W i * (1 - Y i) / (2 * Complex.I))) =
        ((-(t / Real.sqrt 2) * Real.sin (Real.pi / 8) : ℝ) : ℂ) := by
      have hexp : ∀ i, (μ i : ℂ) * (star ((1 - V i) / 2) * (W i * (1 - Y i) / (2 * Complex.I))) =
          (1 / (4 * Complex.I)) * ((μ i : ℂ) * W i - (μ i : ℂ) * (W i * Y i) -
            (μ i : ℂ) * (star (V i) * W i) + (μ i : ℂ) * (star (V i) * (W i * Y i))) := by
        intro i
        have hst : star ((1 - V i) / 2) = (1 - star (V i)) / 2 := by simp [star_div₀, star_sub]
        rw [hst]; ring
      simp only [hexp, ← Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_sub_distrib, h02, h03, h12, h13]
      have hsin : Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I) -
          Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) =
          -2 * Complex.I * (Real.sin (Real.pi / 8) : ℂ) := by
        apply Complex.ext
        · simp only [Complex.sub_re, Complex.mul_re, Complex.mul_im, Complex.neg_re, Complex.neg_im,
            Complex.re_ofNat, Complex.im_ofNat, Complex.I_re, Complex.I_im,
            Complex.ofReal_re, Complex.ofReal_im, cexp_ofReal_I_re, Real.cos_neg]; ring
        · simp only [Complex.sub_im, Complex.mul_re, Complex.mul_im, Complex.neg_re, Complex.neg_im,
            Complex.re_ofNat, Complex.im_ofNat, Complex.I_re, Complex.I_im,
            Complex.ofReal_re, Complex.ofReal_im, cexp_ofReal_I_im, Real.sin_neg]; ring
      have hsimp : ((t / Real.sqrt 2 : ℝ) : ℂ) * Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I) -
          ((t / Real.sqrt 2 : ℝ) : ℂ) * Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) -
          ((t / Real.sqrt 2 : ℝ) : ℂ) * Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I) +
          ((t / Real.sqrt 2 : ℝ) : ℂ) * Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I) =
          2 * ((t / Real.sqrt 2 : ℝ) : ℂ) *
            (Complex.exp (((-(Real.pi / 8) : ℝ) : ℂ) * Complex.I) -
             Complex.exp (((Real.pi / 8 : ℝ) : ℂ) * Complex.I)) := by ring
      rw [hsimp, hsin, Complex.ofReal_mul, Complex.ofReal_neg]
      field_simp [Complex.I_ne_zero]; ring
    rw [hsum]; simp

/-- **Paper II, Theorem D.1 (Necessity):**
    For ANY finite probability law `(μ, θ, γ, φ)` whose unit-modulus scalar quadruple
    `(1, e^{iθ}, e^{iγ}, e^{i(γ+φ)})` reproduces all entries of `gaugedX t` (`t ∈ [0, 1]`),
    the visibility obeys `t ≤ a_*`. -/
theorem scalar_realization_le_aStar {ι : Type*} [Fintype ι] {t : ℝ}
    (ht : t ∈ Set.Icc (0 : ℝ) 1)
    (μ : ι → ℝ) (hμ_nonneg : ∀ i, 0 ≤ μ i) (hμ_sum : ∑ i, μ i = 1)
    (θ γ φ : ι → ℝ)
    (hmatch : ∀ j k : Fin 4,
      let u : ι → Fin 4 → ℂ := fun i =>
        ![1, Complex.exp ((θ i : ℂ) * Complex.I),
          Complex.exp ((γ i : ℂ) * Complex.I),
          Complex.exp (((γ i + φ i : ℝ) : ℂ) * Complex.I)]
      ∑ i : ι, (μ i : ℂ) * star (u i j) * u i k = gaugedX t j k) :
    t ≤ aStar := by
  obtain ⟨hα, hβ, ha, hb⟩ := gaugedX_moments μ hμ_sum θ γ φ hmatch
  have hs2 : 0 < Real.sqrt 2 := by positivity
  have hden : 0 < 1 - t / Real.sqrt 2 := by
    have : t < Real.sqrt 2 := lt_of_le_of_lt ht.2 (by linarith [sqrt_two_gt])
    have : t / Real.sqrt 2 < 1 := (div_lt_one hs2).mpr this
    linarith
  have hα_ne : ∑ i, μ i * (Real.cos (θ i / 2)) ^ 2 ≠ 0 := by rw [hα]; norm_num
  have hβ_ne : ∑ i, μ i * (Real.sin (φ i / 2)) ^ 2 ≠ 0 := by rw [hβ]; linarith
  have hle := sum_of_squares_le_one μ hμ_nonneg hμ_sum θ φ (fun i => γ i + (φ i - θ i) / 2) hα_ne hβ_ne
  dsimp only at hle
  rw [hα, hβ, ha, hb] at hle
  have hsq2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hcr : t ^ 2 * (Real.cos (Real.pi / 8)) ^ 2 +
      t ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 / (1 - t / Real.sqrt 2) ≤ 1 := by
    have h1 : ((t / Real.sqrt 2) * Real.cos (Real.pi / 8)) ^ 2 / (1 / 2) =
        t ^ 2 * (Real.cos (Real.pi / 8)) ^ 2 := by
      rw [mul_pow, div_pow, hsq2]; ring
    have h2 : (-(t / Real.sqrt 2) * Real.sin (Real.pi / 8)) ^ 2 / ((1 - t / Real.sqrt 2) / 2) =
        t ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 / (1 - t / Real.sqrt 2) := by
      rw [mul_pow, neg_sq, div_pow, hsq2]; field_simp [ne_of_gt hden]
    linarith
  have hcub : 0 ≤ cubicPoly t := (crossing_iff_cubic ht).mp hcr
  by_contra hgt
  push Not at hgt
  have hstrict := cubicPoly_strictAntiOn aStar_mem_Icc ht hgt
  linarith [cubicPoly_aStar]

/-- **Paper II, Theorem D.1 (Equality & Forced Weight):**
    At equality `t = a_*`, every term in Eq. (D.1) vanishes, forcing the total probability mass
    on `{i | exp(i θ_i) ≠ -1}` to equal `w_* = a_*² cos²(π/8)` exactly. -/
theorem scalar_realization_aStar_weight {ι : Type*} [Fintype ι]
    (μ : ι → ℝ) (hμ_nonneg : ∀ i, 0 ≤ μ i) (hμ_sum : ∑ i, μ i = 1)
    (θ γ φ : ι → ℝ)
    (hmatch : ∀ j k : Fin 4,
      let u : ι → Fin 4 → ℂ := fun i =>
        ![1, Complex.exp ((θ i : ℂ) * Complex.I),
          Complex.exp ((γ i : ℂ) * Complex.I),
          Complex.exp (((γ i + φ i : ℝ) : ℂ) * Complex.I)]
      ∑ i : ι, (μ i : ℂ) * star (u i j) * u i k = gaugedX aStar j k) :
    letI := Classical.decPred (fun i : ι => Complex.exp ((θ i : ℂ) * Complex.I) ≠ -1)
    (Finset.univ.filter (fun i : ι => Complex.exp ((θ i : ℂ) * Complex.I) ≠ -1)).sum μ = wStar := by
  classical
  obtain ⟨hα, hβ, ha, hb⟩ := gaugedX_moments μ hμ_sum θ γ φ hmatch
  have hs2 : 0 < Real.sqrt 2 := by positivity
  have hden : 0 < 1 - aStar / Real.sqrt 2 := by
    have : aStar < Real.sqrt 2 := lt_of_le_of_lt aStar_mem_Icc.2 (by linarith [sqrt_two_gt])
    have : aStar / Real.sqrt 2 < 1 := (div_lt_one hs2).mpr this
    linarith
  have hα_ne : ∑ i, μ i * (Real.cos (θ i / 2)) ^ 2 ≠ 0 := by rw [hα]; norm_num
  have hβ_ne : ∑ i, μ i * (Real.sin (φ i / 2)) ^ 2 ≠ 0 := by rw [hβ]; linarith
  set δ : ι → ℝ := fun i => γ i + (φ i - θ i) / 2
  set aVal : ℝ := (aStar / Real.sqrt 2) * Real.cos (Real.pi / 8)
  set bVal : ℝ := -(aStar / Real.sqrt 2) * Real.sin (Real.pi / 8)
  set βVal : ℝ := (1 - aStar / Real.sqrt 2) / 2
  have hid := sum_of_squares_identity μ hμ_sum θ φ δ hα_ne hβ_ne
  dsimp only at hid
  rw [hα, hβ, ha, hb] at hid
  have hsq2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hlhs0 : 1 - aVal ^ 2 / (1 / 2) - bVal ^ 2 / βVal = 0 := by
    have h1 : aVal ^ 2 / (1 / 2) = wStar := by
      dsimp [aVal, wStar]; rw [mul_pow, div_pow, hsq2]; ring
    have h2 : bVal ^ 2 / βVal = aStar ^ 2 * (Real.sin (Real.pi / 8)) ^ 2 / (1 - aStar / Real.sqrt 2) := by
      dsimp [bVal, βVal]; rw [mul_pow, neg_sq, div_pow, hsq2]; field_simp [ne_of_gt hden]
    rw [h1, h2]; linarith [aStar_crossing_eq]
  change 1 - aVal ^ 2 / (1 / 2) - bVal ^ 2 / βVal = _ at hid
  rw [hlhs0] at hid
  let T1 : ι → ℝ := fun i =>
    μ i * ((Real.cos (φ i / 2) * Real.cos (δ i) - aVal * Real.cos (θ i / 2) / (1 / 2)) ^ 2 +
           (Real.sin (θ i / 2) * Real.sin (δ i) - bVal * Real.sin (φ i / 2) / βVal) ^ 2)
  let T2 : ι → ℝ := fun i =>
    μ i * ((Real.sin (φ i / 2)) ^ 2 * (Real.cos (δ i)) ^ 2 +
           (Real.cos (θ i / 2)) ^ 2 * (Real.sin (δ i)) ^ 2)
  have hadd_zero_of_nn : ∀ {x y : ℝ}, 0 ≤ x → 0 ≤ y → x + y = 0 → x = 0 ∧ y = 0 :=
    fun hx hy h => ⟨by linarith, by linarith⟩
  have hnn1 : ∀ i, 0 ≤ T1 i := fun i => mul_nonneg (hμ_nonneg i) (by positivity)
  have hnn2 : ∀ i, 0 ≤ T2 i := fun i => mul_nonneg (hμ_nonneg i) (by positivity)
  have hid' : (∑ i, T1 i) + (∑ i, T2 i) = 0 := hid.symm
  have hsums0 := hadd_zero_of_nn (Finset.sum_nonneg fun i _ => hnn1 i)
    (Finset.sum_nonneg fun i _ => hnn2 i) hid'
  have hsum1_0 : ∑ i, T1 i = 0 := hsums0.1
  have hsum2_0 : ∑ i, T2 i = 0 := hsums0.2
  -- Equivalence: exp(i θ_i) = -1 ↔ cos(θ_i / 2) = 0
  have hcos_zero_iff : ∀ i, Complex.exp ((θ i : ℂ) * Complex.I) = -1 ↔ Real.cos (θ i / 2) = 0 := by
    intro i
    have h := one_add_cexp_div_two (θ i)
    constructor
    · intro he
      rw [he, add_neg_cancel, zero_div] at h
      have hne : Complex.exp (((θ i / 2 : ℝ) : ℂ) * Complex.I) ≠ 0 := Complex.exp_ne_zero _
      have h0 : (Real.cos (θ i / 2) : ℂ) = 0 := (mul_eq_zero.mp h.symm).resolve_right hne
      exact_mod_cast h0
    · intro hc
      rw [hc, Complex.ofReal_zero, zero_mul] at h
      linear_combination 2 * h
  -- For every i with exp(i θ_i) ≠ -1, μ i * cos²(θ_i / 2) = μ i / (2 * wStar):
  have hw_pos : 0 < wStar := by linarith [wStar_gt_half]
  have hpt : ∀ i, μ i * (Real.cos (θ i / 2)) ^ 2 =
      if Complex.exp ((θ i : ℂ) * Complex.I) ≠ -1 then μ i / (2 * wStar) else 0 := by
    intro i
    by_cases hne : Complex.exp ((θ i : ℂ) * Complex.I) ≠ -1
    · rw [if_pos hne]
      by_cases hμ0 : μ i = 0
      · simp [hμ0]
      · have hμ_pos : 0 < μ i := lt_of_le_of_ne (hμ_nonneg i) (Ne.symm hμ0)
        have hf_ne : Real.cos (θ i / 2) ≠ 0 := fun hc => hne ((hcos_zero_iff i).mpr hc)
        have hle1 : T1 i ≤ ∑ j, T1 j := Finset.single_le_sum (fun j _ => hnn1 j) (Finset.mem_univ i)
        have hle2 : T2 i ≤ ∑ j, T2 j := Finset.single_le_sum (fun j _ => hnn2 j) (Finset.mem_univ i)
        have ht1 : T1 i = 0 := le_antisymm (hsum1_0 ▸ hle1) (hnn1 i)
        have ht2 : T2 i = 0 := le_antisymm (hsum2_0 ▸ hle2) (hnn2 i)
        have hsq_sum1 := (mul_eq_zero.mp ht1).resolve_left (ne_of_gt hμ_pos)
        have hsq_sum2 := (mul_eq_zero.mp ht2).resolve_left (ne_of_gt hμ_pos)
        have h2split := hadd_zero_of_nn (mul_nonneg (sq_nonneg _) (sq_nonneg _))
          (mul_nonneg (sq_nonneg _) (sq_nonneg _)) hsq_sum2
        have hsinδ : (Real.sin (δ i)) ^ 2 = 0 := (mul_eq_zero.mp h2split.2).resolve_left (pow_ne_zero 2 hf_ne)
        have hcosδ_sq : (Real.cos (δ i)) ^ 2 = 1 := by linarith [Real.cos_sq_add_sin_sq (δ i)]
        have hsinφ_sq : (Real.sin (φ i / 2)) ^ 2 = 0 := by
          have := h2split.1; rwa [hcosδ_sq, mul_one] at this
        have hcosφ_sq : (Real.cos (φ i / 2)) ^ 2 = 1 := by linarith [Real.cos_sq_add_sin_sq (φ i / 2)]
        have h1split := hadd_zero_of_nn (sq_nonneg _) (sq_nonneg _) hsq_sum1
        have heq1 : Real.cos (φ i / 2) * Real.cos (δ i) = aVal * Real.cos (θ i / 2) / (1 / 2) :=
          sub_eq_zero.mp (sq_eq_zero_iff.mp h1split.1)
        have hsq_eq : (Real.cos (φ i / 2) * Real.cos (δ i)) ^ 2 = 1 := by
          rw [mul_pow, hcosφ_sq, hcosδ_sq, mul_one]
        rw [heq1] at hsq_eq
        have h2w : (aVal * Real.cos (θ i / 2) / (1 / 2)) ^ 2 = 2 * wStar * (Real.cos (θ i / 2)) ^ 2 := by
          dsimp [aVal, wStar]; rw [div_pow, mul_pow, mul_pow, div_pow, hsq2]; ring
        rw [h2w] at hsq_eq
        rw [eq_div_iff (by positivity : (2 : ℝ) * wStar ≠ 0)]
        linear_combination μ i * hsq_eq
    · rw [if_neg hne]
      push Not at hne
      rw [(hcos_zero_iff i).mp hne]; ring
  have hsum_eq : (1 / 2 : ℝ) = ((Finset.univ.filter (fun i : ι => Complex.exp ((θ i : ℂ) * Complex.I) ≠ -1)).sum μ) / (2 * wStar) := by
    rw [← hα]
    simp only [hpt, Finset.sum_ite, Finset.sum_const_zero, add_zero, Finset.sum_div]
  rw [eq_div_iff (by positivity : (2 : ℝ) * wStar ≠ 0)] at hsum_eq
  have hfinal : (Finset.univ.filter (fun i : ι => Complex.exp ((θ i : ℂ) * Complex.I) ≠ -1)).sum μ = wStar := by
    linarith
  convert hfinal using 1
  congr 1
  exact Finset.filter_congr_decidable _ _ _

end FiniteQuantumResources.Target1
