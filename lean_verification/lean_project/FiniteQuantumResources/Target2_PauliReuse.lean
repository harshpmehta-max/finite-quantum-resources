import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Tactic

/-!
# Target 2: Paper III, Proposition B.11 — Exact 4-Qubit Adaptive Pauli-Reuse Circuit

Cross-reference: `papers/source/Paper_III_Sustain.tex`, Appendix B.5 (`\label{app:pauli}`),
Proposition B.11 (`\label{new3:prop:E09}`).

## Contents
For ANY valid qubit Pauli probability distribution `p : Fin 2 → Fin 2 → ℝ`
(`∀ a b, 0 ≤ p a b` and `∑ a, ∑ b, p a b = 1`, including deterministic boundary cases `s = 0` and `s = 1`):
1. Explicit 2×2 unitary rotations `V j`, unit-norm program vectors `u 0, u 1`, and 3-qubit initial
   mixed bath state `σ` (proved Hermitian and trace 1).
2. Explicit 7 two-qubit gates across 6 matching layers on the 4-qubit line `(S, B₀, T₁, T₂)`:
   - Round 1: `CX(B₀ → S)`, `SWAP(B₀, T₁)`, disjoint `CZ(B₀ → S)` & `SWAP(T₁, T₂)`.
   - Round 2: `Pulse(S, B₀) = √(1-s) I + i√s (X ⊗ X)`, `Refresh(B₀, T₁)`, `CZ(B₀ → S)`.
3. Proof that every gate is unitary (`Gᴴ * G = 1` and `G * Gᴴ = 1`), hence `U_round1` and `U_round2`
   are unitary, and the two Layer-3 gates commute (disjoint supports).
4. Exact symbolic action of Round 1 and Round 2 on arbitrary system states (and with an arbitrary
   reference system `R`), proving that the two-use adaptive Pauli process is realized with **zero error**.
-/

namespace FiniteQuantumResources.Target2

open Matrix Complex BigOperators

/-- A valid qubit Pauli probability distribution `p a b` for `Z^b X^a` (`a, b ∈ Fin 2`). -/
structure PauliLaw where
  p : Fin 2 → Fin 2 → ℝ
  nonneg : ∀ a b, 0 ≤ p a b
  sum_one : ∑ a : Fin 2, ∑ b : Fin 2, p a b = 1

namespace PauliLaw

variable (L : PauliLaw)

/-- Marginal probability of bit-flip `a = j`: `rowSum 0 = 1 - s`, `rowSum 1 = s`. -/
def rowSum (j : Fin 2) : ℝ := L.p j 0 + L.p j 1

/-- Bit-flip probability `s = p_{10} + p_{11}`. -/
def s : ℝ := L.rowSum 1

lemma rowSum_nonneg (j : Fin 2) : 0 ≤ L.rowSum j := by
  dsimp [rowSum]; linarith [L.nonneg j 0, L.nonneg j 1]

lemma rowSum_zero_add_one : L.rowSum 0 + L.rowSum 1 = 1 := by
  have h := L.sum_one
  simp [Fin.sum_univ_two, rowSum] at h ⊢
  linarith

lemma s_nonneg : 0 ≤ L.s := L.rowSum_nonneg 1

lemma s_le_one : L.s ≤ 1 := by
  have h0 := L.rowSum_nonneg 0
  have h1 := L.rowSum_zero_add_one
  dsimp [s]; linarith

lemma one_sub_s_eq : 1 - L.s = L.rowSum 0 := by
  have := L.rowSum_zero_add_one; dsimp [s]; linarith

/-- Conditional amplitudes `c_j = √(Pr(b=0 | a=j))`, `d_j = √(Pr(b=1 | a=j))`,
    defaulting to `(1, 0)` on an unused row (`rowSum j = 0`). -/
noncomputable def c (j : Fin 2) : ℝ :=
  if L.rowSum j = 0 then 1 else Real.sqrt (L.p j 0 / L.rowSum j)

noncomputable def d (j : Fin 2) : ℝ :=
  if L.rowSum j = 0 then 0 else Real.sqrt (L.p j 1 / L.rowSum j)

lemma c_sq_add_d_sq (j : Fin 2) : L.c j ^ 2 + L.d j ^ 2 = 1 := by
  dsimp [c, d]
  split_ifs with h
  · norm_num
  · have hr : 0 < L.rowSum j := lt_of_le_of_ne (L.rowSum_nonneg j) (Ne.symm h)
    rw [Real.sq_sqrt (div_nonneg (L.nonneg j 0) (le_of_lt hr)),
        Real.sq_sqrt (div_nonneg (L.nonneg j 1) (le_of_lt hr)), ← add_div]
    exact div_self h

lemma rowSum_mul_c_sq (j : Fin 2) : L.rowSum j * L.c j ^ 2 = L.p j 0 := by
  dsimp [c]
  split_ifs with h
  · have h0 := L.nonneg j 0; have h1 := L.nonneg j 1
    dsimp [rowSum] at h ⊢; linarith
  · have hr : 0 < L.rowSum j := lt_of_le_of_ne (L.rowSum_nonneg j) (Ne.symm h)
    rw [Real.sq_sqrt (div_nonneg (L.nonneg j 0) (le_of_lt hr))]
    exact mul_div_cancel₀ _ h

lemma rowSum_mul_d_sq (j : Fin 2) : L.rowSum j * L.d j ^ 2 = L.p j 1 := by
  dsimp [d]
  split_ifs with h
  · have h0 := L.nonneg j 0; have h1 := L.nonneg j 1
    dsimp [rowSum] at h ⊢; linarith
  · have hr : 0 < L.rowSum j := lt_of_le_of_ne (L.rowSum_nonneg j) (Ne.symm h)
    rw [Real.sq_sqrt (div_nonneg (L.nonneg j 1) (le_of_lt hr))]
    exact mul_div_cancel₀ _ h

/-- The 2×2 real orthogonal rotation `V_j = [[c_j, d_j], [-d_j, c_j]]`. -/
noncomputable def V (j : Fin 2) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(L.c j : ℂ), (L.d j : ℂ);
     -(L.d j : ℂ), (L.c j : ℂ)]

lemma V_unitary (j : Fin 2) :
    (L.V j)ᴴ * L.V j = 1 ∧ L.V j * (L.V j)ᴴ = 1 := by
  have hsq : ((L.c j : ℂ) ^ 2 + (L.d j : ℂ) ^ 2) = 1 := by
    exact_mod_cast L.c_sq_add_d_sq j
  constructor <;>
  · ext a b
    fin_cases a <;> fin_cases b <;>
      simp [V, Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose_apply]
    · simpa [sq] using hsq
    · ring
    · ring
    · simpa [sq, add_comm] using hsq

/-- Program vectors `u 0 = (1, 0)ᵀ` and `u 1 = (c₀c₁ - d₀d₁, d₀c₁ + c₀d₁)ᵀ`. -/
noncomputable def u : Fin 2 → Fin 2 → ℂ
  | 0 => ![1, 0]
  | 1 => ![((L.c 0 * L.c 1 - L.d 0 * L.d 1 : ℝ) : ℂ),
           ((L.d 0 * L.c 1 + L.c 0 * L.d 1 : ℝ) : ℂ)]

lemma u_norm_sq (m : Fin 2) : ∑ b : Fin 2, Complex.normSq (L.u m b) = 1 := by
  fin_cases m
  · simp [u, Fin.sum_univ_two]
  · simp only [u, Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one, Complex.normSq_ofReal]
    nlinarith [L.c_sq_add_d_sq 0, L.c_sq_add_d_sq 1]

/-- Key algebraic identity: `|(V_j u_m)_b|² = (c_{j ⊕ m})²` if `b = 0` else `(d_{j ⊕ m})²`. -/
lemma V_mulVec_u_normSq (j m b : Fin 2) :
    Complex.normSq ((L.V j *ᵥ L.u m) b) =
    if b = 0 then L.c (j + m) ^ 2 else L.d (j + m) ^ 2 := by
  have h0c : (L.c 0 : ℂ) ^ 2 + (L.d 0 : ℂ) ^ 2 = 1 := by exact_mod_cast L.c_sq_add_d_sq 0
  have h1c : (L.c 1 : ℂ) ^ 2 + (L.d 1 : ℂ) ^ 2 = 1 := by exact_mod_cast L.c_sq_add_d_sq 1
  have hns : ∀ x : ℝ, Complex.normSq (x : ℂ) = x ^ 2 := fun x => by
    rw [Complex.normSq_ofReal]; ring
  fin_cases j <;> fin_cases m <;> fin_cases b <;>
    simp [V, u, Matrix.mulVec, dotProduct, Fin.sum_univ_two, hns, Complex.normSq_neg]
  · have h : (L.c 0 : ℂ) * ((L.c 0 : ℂ) * (L.c 1 : ℂ) - (L.d 0 : ℂ) * (L.d 1 : ℂ)) +
        (L.d 0 : ℂ) * ((L.d 0 : ℂ) * (L.c 1 : ℂ) + (L.c 0 : ℂ) * (L.d 1 : ℂ)) = (L.c 1 : ℂ) := by
      linear_combination (L.c 1 : ℂ) * h0c
    rw [h, hns]
  · have h : -((L.d 0 : ℂ) * ((L.c 0 : ℂ) * (L.c 1 : ℂ) - (L.d 0 : ℂ) * (L.d 1 : ℂ))) +
        (L.c 0 : ℂ) * ((L.d 0 : ℂ) * (L.c 1 : ℂ) + (L.c 0 : ℂ) * (L.d 1 : ℂ)) = (L.d 1 : ℂ) := by
      linear_combination (L.d 1 : ℂ) * h0c
    rw [h, hns]
  · have h : (L.c 1 : ℂ) * ((L.c 0 : ℂ) * (L.c 1 : ℂ) - (L.d 0 : ℂ) * (L.d 1 : ℂ)) +
        (L.d 1 : ℂ) * ((L.d 0 : ℂ) * (L.c 1 : ℂ) + (L.c 0 : ℂ) * (L.d 1 : ℂ)) = (L.c 0 : ℂ) := by
      linear_combination (L.c 0 : ℂ) * h1c
    rw [h, hns]
  · have h : -((L.d 1 : ℂ) * ((L.c 0 : ℂ) * (L.c 1 : ℂ) - (L.d 0 : ℂ) * (L.d 1 : ℂ))) +
        (L.c 1 : ℂ) * ((L.d 0 : ℂ) * (L.c 1 : ℂ) + (L.c 0 : ℂ) * (L.d 1 : ℂ)) = (L.d 0 : ℂ) := by
      linear_combination (L.d 0 : ℂ) * h1c
    rw [h, hns]

/-- Round-2 pulse amplitude: `t 0 = √(1 - s)`, `t 1 = i √s`. -/
noncomputable def pulseAmp : Fin 2 → ℂ
  | 0 => (Real.sqrt (1 - L.s) : ℂ)
  | 1 => Complex.I * (Real.sqrt L.s : ℂ)

lemma pulseAmp_normSq (e : Fin 2) : Complex.normSq (L.pulseAmp e) = L.rowSum e := by
  fin_cases e
  · simp only [pulseAmp, Complex.normSq_ofReal]
    rw [← sq, Real.sq_sqrt (by linarith [L.s_le_one]), L.one_sub_s_eq]; rfl
  · simp only [pulseAmp, map_mul, Complex.normSq_I, one_mul, Complex.normSq_ofReal]
    rw [← sq, Real.sq_sqrt L.s_nonneg]; rfl

/-- Fundamental squared-weight identity (valid for ALL Pauli laws, including `s = 0` and `s = 1`):
    `|t_e · (V_{m ⊕ e} u_m)_b|² = p_{e, b}`, independent of `m`. -/
theorem round2_kraus_weight (m e b : Fin 2) :
    Complex.normSq (L.pulseAmp e * (L.V (m + e) *ᵥ L.u m) b) = L.p e b := by
  rw [map_mul, L.pulseAmp_normSq, L.V_mulVec_u_normSq]
  have hme : m + e + m = e := by fin_cases m <;> fin_cases e <;> decide
  rw [hme]
  fin_cases b
  · simp [L.rowSum_mul_c_sq]
  · simp [L.rowSum_mul_d_sq]

/-! ### Explicit 4-Qubit (System + 3-Qubit Bath) Unitary Gates across 6 Matching Layers -/

/-- Index type for `(S, B₀, T₁, T₂)` (1 system qubit + 3 bath qubits = 4 qubits, dim 16). -/
abbrev Q4 := Fin 2 × Fin 2 × Fin 2 × Fin 2

/-- Sign `(-1)^(a * b)` as a complex number. -/
def czPhase (a b : Fin 2) : ℂ :=
  if a = 1 ∧ b = 1 then -1 else 1

lemma czPhase_mul_self (a b : Fin 2) : czPhase a b * czPhase a b = 1 := by
  fin_cases a <;> fin_cases b <;> simp [czPhase]

lemma star_czPhase (a b : Fin 2) : star (czPhase a b) = czPhase a b := by
  fin_cases a <;> fin_cases b <;> simp [czPhase]

/-- Single-qubit Pauli operator `Z^b X^a` as a 2×2 complex matrix. -/
def pauliMat (a b : Fin 2) : Matrix (Fin 2) (Fin 2) ℂ :=
  Matrix.of fun y x => if y = x + a then czPhase b y else 0

/-- Helper: permutation matrix for an involution `f : Q4 → Q4` is unitary. -/
private def permMat (f : Q4 → Q4) : Matrix Q4 Q4 ℂ :=
  Matrix.of fun y x => if y = f x then 1 else 0

private lemma permMat_unitary_of_invol (f : Q4 → Q4) (hf : ∀ x, f (f x) = x) :
    (permMat f)ᴴ * permMat f = 1 ∧ permMat f * (permMat f)ᴴ = 1 := by
  have hsymm : ∀ y x, y = f x ↔ f y = x := fun y x =>
    ⟨fun h => by rw [h, hf], fun h => by rw [← h, hf]⟩
  constructor
  · ext x y
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, permMat, Matrix.of_apply, Matrix.one_apply]
    rw [Finset.sum_eq_single (f x)]
    · by_cases h : x = y
      · subst h; simp
      · have hne : f x ≠ f y := fun heq => h (by rw [← hf x, ← hf y, heq])
        simp [h, hne]
    · intro z _ hz; simp [hz]
    · intro h; exact absurd (Finset.mem_univ _) h
  · ext x y
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, permMat, Matrix.of_apply, Matrix.one_apply]
    rw [Finset.sum_eq_single (f x)]
    · by_cases h : x = y
      · subst h; simp [hf]
      · simp [h, Ne.symm h, hf]
    · intro z _ hz
      have : x ≠ f z := fun heq => hz ((hsymm x z).mp heq).symm
      simp [this]
    · intro h; exact absurd (Finset.mem_univ _) h

/-- Gate 1 (Round 1, Layer 1): `CX(B₀ → S)`. -/
def gate_CX_B0_S : Matrix Q4 Q4 ℂ :=
  permMat fun ⟨s, b0, t1, t2⟩ => (s + b0, b0, t1, t2)

/-- Gate 2 (Round 1, Layer 2): `SWAP(B₀, T₁)`. -/
def gate_SWAP_B0_T1 : Matrix Q4 Q4 ℂ :=
  permMat fun ⟨s, b0, t1, t2⟩ => (s, t1, b0, t2)

/-- Gate 3a (Round 1, Layer 3a): `CZ(B₀ → S)`. -/
def gate_CZ_B0_S : Matrix Q4 Q4 ℂ :=
  Matrix.of fun y x => if y = x then czPhase x.2.1 x.1 else 0

/-- Gate 3b (Round 1, Layer 3b, disjoint from Gate 3a): `SWAP(T₁, T₂)`. -/
def gate_SWAP_T1_T2 : Matrix Q4 Q4 ℂ :=
  permMat fun ⟨s, b0, t1, t2⟩ => (s, b0, t2, t1)

/-- Gate 4 (Round 2, Layer 4): `Pulse(S, B₀) = √(1-s) I + i√s (X_S ⊗ X_{B₀})`. -/
noncomputable def gate_Pulse_S_B0 : Matrix Q4 Q4 ℂ :=
  Matrix.of fun ⟨s', b0', t1', t2'⟩ ⟨s, b0, t1, t2⟩ =>
    if t1' = t1 ∧ t2' = t2 then
      (if s' = s ∧ b0' = b0 then L.pulseAmp 0 else 0) +
      (if s' = s + 1 ∧ b0' = b0 + 1 then L.pulseAmp 1 else 0)
    else 0

/-- Gate 5 (Round 2, Layer 5): `Refresh U(B₀, T₁)` mapping `|j, w⟩ ↦ |V_j w, j⟩`. -/
noncomputable def gate_Refresh_B0_T1 : Matrix Q4 Q4 ℂ :=
  Matrix.of fun ⟨s', b0', t1', t2'⟩ ⟨s, b0, t1, t2⟩ =>
    if s' = s ∧ t1' = b0 ∧ t2' = t2 then L.V b0 b0' t1 else 0

/-- Gate 6 (Round 2, Layer 6): `CZ(B₀ → S)` (same 2-qubit gate as Gate 3a, applied to Round 2). -/
def gate_CZ_B0_S2 : Matrix Q4 Q4 ℂ := gate_CZ_B0_S

/-! ### Unitarity of All 7 Gates -/

theorem gate_CX_unitary :
    gate_CX_B0_Sᴴ * gate_CX_B0_S = 1 ∧ gate_CX_B0_S * gate_CX_B0_Sᴴ = 1 :=
  permMat_unitary_of_invol _ fun ⟨s, b0, t1, t2⟩ => by
    simp only [Prod.mk.injEq, and_true]; fin_cases s <;> fin_cases b0 <;> decide

theorem gate_SWAP_B0_T1_unitary :
    gate_SWAP_B0_T1ᴴ * gate_SWAP_B0_T1 = 1 ∧ gate_SWAP_B0_T1 * gate_SWAP_B0_T1ᴴ = 1 :=
  permMat_unitary_of_invol _ fun ⟨_, _, _, _⟩ => rfl

theorem gate_SWAP_T1_T2_unitary :
    gate_SWAP_T1_T2ᴴ * gate_SWAP_T1_T2 = 1 ∧ gate_SWAP_T1_T2 * gate_SWAP_T1_T2ᴴ = 1 :=
  permMat_unitary_of_invol _ fun ⟨_, _, _, _⟩ => rfl

theorem gate_CZ_unitary :
    gate_CZ_B0_Sᴴ * gate_CZ_B0_S = 1 ∧ gate_CZ_B0_S * gate_CZ_B0_Sᴴ = 1 := by
  constructor
  · ext x y
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, gate_CZ_B0_S, Matrix.of_apply, Matrix.one_apply]
    rw [Finset.sum_eq_single x]
    · by_cases h : x = y
      · subst h; simp [star_czPhase, czPhase_mul_self]
      · simp [h]
    · intro z _ hz; simp [hz]
    · intro h; exact absurd (Finset.mem_univ _) h
  · ext x y
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, gate_CZ_B0_S, Matrix.of_apply, Matrix.one_apply]
    rw [Finset.sum_eq_single x]
    · by_cases h : x = y
      · subst h; simp [star_czPhase, czPhase_mul_self]
      · simp [h, Ne.symm h]
    · intro z _ hz; simp [Ne.symm hz]
    · intro h; exact absurd (Finset.mem_univ _) h

/-- Gate 3a and Gate 3b act on disjoint qubit pairs `{S, B₀}` and `{T₁, T₂}`, so they commute. -/
theorem layer3_gates_commute :
    gate_CZ_B0_S * gate_SWAP_T1_T2 = gate_SWAP_T1_T2 * gate_CZ_B0_S := by
  ext ⟨s1, b1, t1, u1⟩ ⟨s2, b2, t2, u2⟩
  simp only [Matrix.mul_apply, gate_CZ_B0_S, gate_SWAP_T1_T2, permMat, Matrix.of_apply]
  rw [Finset.sum_eq_single (s1, b1, t1, u1), Finset.sum_eq_single (s2, b2, t2, u2)]
  · by_cases h : (s1, b1, t1, u1) = (s2, b2, u2, t2)
    · rcases Prod.mk.inj h with ⟨rfl, h2⟩
      rcases Prod.mk.inj h2 with ⟨rfl, h3⟩
      rcases Prod.mk.inj h3 with ⟨rfl, rfl⟩
      simp
    · simp [h]
  · intro z _ hz; simp [hz]
  · intro h; exact absurd (Finset.mem_univ _) h
  · intro z _ hz; simp [Ne.symm hz]
  · intro h; exact absurd (Finset.mem_univ _) h

theorem gate_Pulse_unitary :
    L.gate_Pulse_S_B0ᴴ * L.gate_Pulse_S_B0 = 1 ∧ L.gate_Pulse_S_B0 * L.gate_Pulse_S_B0ᴴ = 1 := by
  have hsum : star (L.pulseAmp 0) * L.pulseAmp 0 + star (L.pulseAmp 1) * L.pulseAmp 1 = 1 := by
    simp only [pulseAmp, Complex.star_def, map_mul, Complex.conj_I, Complex.conj_ofReal]
    have h1 : (Real.sqrt (1 - L.s) : ℂ) * (Real.sqrt (1 - L.s) : ℂ) = ((1 - L.s : ℝ) : ℂ) := by
      exact_mod_cast Real.mul_self_sqrt (by linarith [L.s_le_one])
    have h2 : (Real.sqrt L.s : ℂ) * (Real.sqrt L.s : ℂ) = (L.s : ℂ) := by
      exact_mod_cast Real.mul_self_sqrt L.s_nonneg
    have h3 : (-Complex.I * (Real.sqrt L.s : ℂ)) * (Complex.I * (Real.sqrt L.s : ℂ)) =
        (Real.sqrt L.s : ℂ) * (Real.sqrt L.s : ℂ) := by ring_nf; simp [Complex.I_sq]
    rw [h1, h3, h2]; push_cast; ring
  have hcross : star (L.pulseAmp 0) * L.pulseAmp 1 + star (L.pulseAmp 1) * L.pulseAmp 0 = 0 := by
    simp only [pulseAmp, Complex.star_def, map_mul, Complex.conj_I, Complex.conj_ofReal]; ring
  have hsum' : L.pulseAmp 0 * star (L.pulseAmp 0) + L.pulseAmp 1 * star (L.pulseAmp 1) = 1 := by
    simpa [mul_comm] using hsum
  have hcross' : L.pulseAmp 0 * star (L.pulseAmp 1) + L.pulseAmp 1 * star (L.pulseAmp 0) = 0 := by
    simp only [pulseAmp, Complex.star_def, map_mul, Complex.conj_I, Complex.conj_ofReal]; ring
  constructor
  · ext ⟨s1, b1, t1, u1⟩ ⟨s2, b2, t2, u2⟩
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, gate_Pulse_S_B0, Matrix.of_apply, Matrix.one_apply]
    simp only [Fintype.sum_prod_type]
    by_cases htu : t1 = t2 ∧ u1 = u2
    · rcases htu with ⟨rfl, rfl⟩
      simp only [Prod.mk.injEq, and_true]
      have htu_sum : ∀ f g : Fin 2 → Fin 2 → ℂ,
          (∑ s' : Fin 2, ∑ b' : Fin 2, ∑ t' : Fin 2, ∑ u' : Fin 2,
            star (if t' = t1 ∧ u' = u1 then f s' b' else 0) *
            (if t' = t1 ∧ u' = u1 then g s' b' else 0)) =
          ∑ s' : Fin 2, ∑ b' : Fin 2, star (f s' b') * g s' b' := by
        intro f g
        apply Finset.sum_congr rfl; intro s' _
        apply Finset.sum_congr rfl; intro b' _
        rw [Finset.sum_eq_single t1]
        · rw [Finset.sum_eq_single u1]
          · simp
          · intro u' _ hu'; simp [hu']
          · intro h; exact absurd (Finset.mem_univ _) h
        · intro t' _ ht'; apply Finset.sum_eq_zero; intro u' _; simp [ht']
        · intro h; exact absurd (Finset.mem_univ _) h
      rw [htu_sum (fun x y => (if x = s1 ∧ y = b1 then L.pulseAmp 0 else 0) +
                               if x = s1 + 1 ∧ y = b1 + 1 then L.pulseAmp 1 else 0)
                  (fun x y => (if x = s2 ∧ y = b2 then L.pulseAmp 0 else 0) +
                               if x = s2 + 1 ∧ y = b2 + 1 then L.pulseAmp 1 else 0)]
      fin_cases s1 <;> fin_cases b1 <;> fin_cases s2 <;> fin_cases b2 <;>
        simp only [Fin.sum_univ_two, Fin.isValue, Fin.reduceAdd, Fin.reduceEq,
          and_self, and_true, and_false, true_and, false_and, ↓reduceIte,
          add_zero, zero_add, mul_zero, zero_mul, star_zero, Complex.star_def]
      all_goals
        first
        | rfl
        | (simpa [Complex.star_def] using hsum)
        | (simpa [Complex.star_def, add_comm] using hsum)
        | (simpa [Complex.star_def] using hcross)
        | (simpa [Complex.star_def, add_comm] using hcross)
    · have hne : (s1, b1, t1, u1) ≠ (s2, b2, t2, u2) := fun h => by
        simp only [Prod.mk.injEq] at h; exact htu ⟨h.2.2.1, h.2.2.2⟩
      rw [if_neg hne]
      apply Finset.sum_eq_zero; intro s' _
      apply Finset.sum_eq_zero; intro b' _
      apply Finset.sum_eq_zero; intro t' _
      apply Finset.sum_eq_zero; intro u' _
      by_cases h1 : t' = t1 ∧ u' = u1
      · have h2 : ¬(t' = t2 ∧ u' = u2) := fun h2 => htu ⟨h1.1.symm.trans h2.1, h1.2.symm.trans h2.2⟩
        rw [if_neg h2, mul_zero]
      · simp [h1]
  · ext ⟨s1, b1, t1, u1⟩ ⟨s2, b2, t2, u2⟩
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, gate_Pulse_S_B0, Matrix.of_apply, Matrix.one_apply]
    simp only [Fintype.sum_prod_type]
    by_cases htu : t1 = t2 ∧ u1 = u2
    · rcases htu with ⟨rfl, rfl⟩
      simp only [Prod.mk.injEq, and_true]
      have htu_sum : ∀ f g : Fin 2 → Fin 2 → ℂ,
          (∑ s' : Fin 2, ∑ b' : Fin 2, ∑ t' : Fin 2, ∑ u' : Fin 2,
            (if t1 = t' ∧ u1 = u' then f s' b' else 0) *
            star (if t1 = t' ∧ u1 = u' then g s' b' else 0)) =
          ∑ s' : Fin 2, ∑ b' : Fin 2, f s' b' * star (g s' b') := by
        intro f g
        apply Finset.sum_congr rfl; intro s' _
        apply Finset.sum_congr rfl; intro b' _
        rw [Finset.sum_eq_single t1]
        · rw [Finset.sum_eq_single u1]
          · simp
          · intro u' _ hu'; simp [Ne.symm hu']
          · intro h; exact absurd (Finset.mem_univ _) h
        · intro t' _ ht'; apply Finset.sum_eq_zero; intro u' _; simp [Ne.symm ht']
        · intro h; exact absurd (Finset.mem_univ _) h
      rw [htu_sum (fun x y => (if s1 = x ∧ b1 = y then L.pulseAmp 0 else 0) +
                               if s1 = x + 1 ∧ b1 = y + 1 then L.pulseAmp 1 else 0)
                  (fun x y => (if s2 = x ∧ b2 = y then L.pulseAmp 0 else 0) +
                               if s2 = x + 1 ∧ b2 = y + 1 then L.pulseAmp 1 else 0)]
      fin_cases s1 <;> fin_cases b1 <;> fin_cases s2 <;> fin_cases b2 <;>
        simp only [Fin.sum_univ_two, Fin.isValue, Fin.reduceAdd, Fin.reduceEq,
          and_self, and_true, and_false, true_and, false_and, ↓reduceIte,
          add_zero, zero_add, mul_zero, zero_mul, star_zero, Complex.star_def]
      all_goals
        first
        | rfl
        | (simpa [Complex.star_def] using hsum')
        | (simpa [Complex.star_def, add_comm] using hsum')
        | (simpa [Complex.star_def] using hcross')
        | (simpa [Complex.star_def, add_comm] using hcross')
    · have hne : (s1, b1, t1, u1) ≠ (s2, b2, t2, u2) := fun h => by
        simp only [Prod.mk.injEq] at h; exact htu ⟨h.2.2.1, h.2.2.2⟩
      rw [if_neg hne]
      apply Finset.sum_eq_zero; intro s' _
      apply Finset.sum_eq_zero; intro b' _
      apply Finset.sum_eq_zero; intro t' _
      apply Finset.sum_eq_zero; intro u' _
      by_cases h1 : t1 = t' ∧ u1 = u'
      · have h2 : ¬(t2 = t' ∧ u2 = u') := fun h2 => htu ⟨h1.1.trans h2.1.symm, h1.2.trans h2.2.symm⟩
        simp [h1, h2]
      · simp [h1]

theorem gate_Refresh_unitary :
    L.gate_Refresh_B0_T1ᴴ * L.gate_Refresh_B0_T1 = 1 ∧
    L.gate_Refresh_B0_T1 * L.gate_Refresh_B0_T1ᴴ = 1 := by
  constructor
  · ext ⟨s1, b1, t1, u1⟩ ⟨s2, b2, t2, u2⟩
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, gate_Refresh_B0_T1, Matrix.of_apply, Matrix.one_apply]
    by_cases hsu : s1 = s2 ∧ b1 = b2 ∧ u1 = u2
    · rcases hsu with ⟨rfl, rfl, rfl⟩
      have hentry := congr_fun (congr_fun (L.V_unitary b1).1 t1) t2
      simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply] at hentry
      simp only [Fintype.sum_prod_type, Prod.mk.injEq]
      rw [Finset.sum_eq_single s1]
      · simp only [true_and]
        have hinner : ∀ b' : Fin 2,
            (∑ t' : Fin 2, ∑ u' : Fin 2,
              star (if t' = b1 ∧ u' = u1 then L.V b1 b' t1 else 0) *
              (if t' = b1 ∧ u' = u1 then L.V b1 b' t2 else 0)) =
            star (L.V b1 b' t1) * L.V b1 b' t2 := by
          intro b'
          rw [Finset.sum_eq_single b1]
          · rw [Finset.sum_eq_single u1]
            · simp
            · intro u' _ hu'; simp [hu']
            · intro h; exact absurd (Finset.mem_univ _) h
          · intro t' _ ht'; apply Finset.sum_eq_zero; intro u' _; simp [ht']
          · intro h; exact absurd (Finset.mem_univ _) h
        simp only [hinner]
        simpa using hentry
      · intro s' _ hs'; apply Finset.sum_eq_zero; intro b' _; apply Finset.sum_eq_zero; intro t' _
        apply Finset.sum_eq_zero; intro u' _; simp [hs']
      · intro h; exact absurd (Finset.mem_univ _) h
    · have hne : (s1, b1, t1, u1) ≠ (s2, b2, t2, u2) := fun h => by
        simp only [Prod.mk.injEq] at h; exact hsu ⟨h.1, h.2.1, h.2.2.2⟩
      rw [if_neg hne]
      apply Finset.sum_eq_zero; intro ⟨s', b', t', u'⟩ _
      by_cases h1 : s' = s1 ∧ t' = b1 ∧ u' = u1
      · have h2 : ¬(s' = s2 ∧ t' = b2 ∧ u' = u2) := fun h2 =>
          hsu ⟨h1.1.symm.trans h2.1, h1.2.1.symm.trans h2.2.1, h1.2.2.symm.trans h2.2.2⟩
        rw [if_neg h2, mul_zero]
      · simp [h1]
  · ext ⟨s1, b1, t1, u1⟩ ⟨s2, b2, t2, u2⟩
    simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, gate_Refresh_B0_T1, Matrix.of_apply, Matrix.one_apply]
    by_cases hsu : s1 = s2 ∧ t1 = t2 ∧ u1 = u2
    · rcases hsu with ⟨rfl, rfl, rfl⟩
      have hentry := congr_fun (congr_fun (L.V_unitary t1).2 b1) b2
      simp only [Matrix.mul_apply, Matrix.conjTranspose_apply, Matrix.one_apply] at hentry
      simp only [Fintype.sum_prod_type, Prod.mk.injEq]
      rw [Finset.sum_eq_single s1]
      · simp only [true_and]
        rw [Finset.sum_eq_single t1]
        · have hinner : ∀ t' : Fin 2,
              (∑ u' : Fin 2,
                (if u1 = u' then L.V t1 b1 t' else 0) *
                star (if u1 = u' then L.V t1 b2 t' else 0)) =
              L.V t1 b1 t' * star (L.V t1 b2 t') := by
            intro t'
            rw [Finset.sum_eq_single u1]
            · simp
            · intro u' _ hu'; simp [Ne.symm hu']
            · intro h; exact absurd (Finset.mem_univ _) h
          simp only [true_and, hinner]
          simpa using hentry
        · intro b' _ hb'; apply Finset.sum_eq_zero; intro t' _; apply Finset.sum_eq_zero; intro u' _
          simp [Ne.symm hb']
        · intro h; exact absurd (Finset.mem_univ _) h
      · intro s' _ hs'; apply Finset.sum_eq_zero; intro b' _; apply Finset.sum_eq_zero; intro t' _
        apply Finset.sum_eq_zero; intro u' _; simp [Ne.symm hs']
      · intro h; exact absurd (Finset.mem_univ _) h
    · have hne : (s1, b1, t1, u1) ≠ (s2, b2, t2, u2) := fun h => by
        simp only [Prod.mk.injEq] at h; exact hsu ⟨h.1, h.2.2.1, h.2.2.2⟩
      rw [if_neg hne]
      apply Finset.sum_eq_zero; intro ⟨s', b', t', u'⟩ _
      by_cases h1 : s1 = s' ∧ t1 = b' ∧ u1 = u'
      · have h2 : ¬(s2 = s' ∧ t2 = b' ∧ u2 = u') := fun h2 =>
          hsu ⟨h1.1.trans h2.1.symm, h1.2.1.trans h2.2.1.symm, h1.2.2.trans h2.2.2.symm⟩
        simp [h1, h2]
      · simp [h1]

/-- Round 1 unitary (3 matching layers, 4 two-qubit gates). -/
def U_round1 : Matrix Q4 Q4 ℂ :=
  gate_SWAP_T1_T2 * gate_CZ_B0_S * gate_SWAP_B0_T1 * gate_CX_B0_S

/-- Round 2 unitary (3 matching layers, 3 two-qubit gates). -/
noncomputable def U_round2 : Matrix Q4 Q4 ℂ :=
  gate_CZ_B0_S2 * L.gate_Refresh_B0_T1 * L.gate_Pulse_S_B0

theorem U_round1_unitary : U_round1ᴴ * U_round1 = 1 ∧ U_round1 * U_round1ᴴ = 1 := by
  have h1 := gate_CX_unitary
  have h2 := gate_SWAP_B0_T1_unitary
  have h3 := gate_CZ_unitary
  have h4 := gate_SWAP_T1_T2_unitary
  dsimp [U_round1]
  constructor
  · simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
    rw [← Matrix.mul_assoc gate_SWAP_T1_T2ᴴ gate_SWAP_T1_T2, h4.1, Matrix.one_mul]
    rw [← Matrix.mul_assoc gate_CZ_B0_Sᴴ gate_CZ_B0_S, h3.1, Matrix.one_mul]
    rw [← Matrix.mul_assoc gate_SWAP_B0_T1ᴴ gate_SWAP_B0_T1, h2.1, Matrix.one_mul, h1.1]
  · simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
    rw [← Matrix.mul_assoc gate_CX_B0_S gate_CX_B0_Sᴴ, h1.2, Matrix.one_mul]
    rw [← Matrix.mul_assoc gate_SWAP_B0_T1 gate_SWAP_B0_T1ᴴ, h2.2, Matrix.one_mul]
    rw [← Matrix.mul_assoc gate_CZ_B0_S gate_CZ_B0_Sᴴ, h3.2, Matrix.one_mul, h4.2]

theorem U_round2_unitary : L.U_round2ᴴ * L.U_round2 = 1 ∧ L.U_round2 * L.U_round2ᴴ = 1 := by
  have h4 := L.gate_Pulse_unitary
  have h5 := L.gate_Refresh_unitary
  have h6 := gate_CZ_unitary
  dsimp [U_round2, gate_CZ_B0_S2]
  constructor
  · simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
    rw [← Matrix.mul_assoc gate_CZ_B0_Sᴴ gate_CZ_B0_S, h6.1, Matrix.one_mul]
    rw [← Matrix.mul_assoc L.gate_Refresh_B0_T1ᴴ L.gate_Refresh_B0_T1, h5.1, Matrix.one_mul, h4.1]
  · simp only [Matrix.conjTranspose_mul, Matrix.mul_assoc]
    rw [← Matrix.mul_assoc L.gate_Pulse_S_B0 L.gate_Pulse_S_B0ᴴ, h4.2, Matrix.one_mul]
    rw [← Matrix.mul_assoc L.gate_Refresh_B0_T1 L.gate_Refresh_B0_T1ᴴ, h5.2, Matrix.one_mul, h6.2]

/-! ### Exact Action of Round 1 and Round 2 & Adaptive Process Identity -/

/-- Initial bath branch vector `|a, m, u_m⟩` on `(B₀, T₁, T₂)`. -/
noncomputable def initBathVec (a m : Fin 2) : (Fin 2 × Fin 2 × Fin 2) → ℂ :=
  fun ⟨b0, t1, t2⟩ => (if b0 = a ∧ t1 = m then 1 else 0) * L.u m t2

/-- Initial 3-qubit mixed bath density matrix `σ = ∑_{a,m} p_{am} |a, m, u_m⟩⟨a, m, u_m|`. -/
noncomputable def initBathState : Matrix (Fin 2 × Fin 2 × Fin 2) (Fin 2 × Fin 2 × Fin 2) ℂ :=
  ∑ a : Fin 2, ∑ m : Fin 2,
    (L.p a m : ℂ) • Matrix.vecMulVec (L.initBathVec a m) (star (L.initBathVec a m))

theorem initBathState_isHermitian : L.initBathState.IsHermitian := by
  rw [Matrix.IsHermitian]
  dsimp [initBathState]
  simp only [Matrix.conjTranspose_sum, Matrix.conjTranspose_smul, Complex.star_def]
  apply Finset.sum_congr rfl; intro a _
  apply Finset.sum_congr rfl; intro m _
  congr 1
  ext i j
  simp [Matrix.conjTranspose_apply, Matrix.vecMulVec_apply, mul_comm]

theorem initBathState_trace : Matrix.trace L.initBathState = 1 := by
  dsimp [initBathState]
  simp only [Matrix.trace_sum, Matrix.trace_smul]
  have hbranch : ∀ a m : Fin 2,
      Matrix.trace (Matrix.vecMulVec (L.initBathVec a m) (star (L.initBathVec a m))) = 1 := by
    intro a m
    simp only [Matrix.trace, Matrix.diag, Matrix.vecMulVec_apply, Pi.star_apply, initBathVec]
    have hsum : ∑ t2 : Fin 2, L.u m t2 * (starRingEnd ℂ) (L.u m t2) = 1 := by
      have hu := L.u_norm_sq m
      have h1 : ∀ z : ℂ, z * (starRingEnd ℂ) z = (Complex.normSq z : ℂ) := fun z => Complex.mul_conj z
      simp only [h1, ← Complex.ofReal_sum, hu, Complex.ofReal_one]
    simp only [Fintype.sum_prod_type]
    rw [Finset.sum_eq_single a]
    · rw [Finset.sum_eq_single m]
      · simpa [Complex.star_def] using hsum
      · intro t1 _ ht1; apply Finset.sum_eq_zero; intro t2 _; simp [ht1]
      · intro h; exact absurd (Finset.mem_univ _) h
    · intro b0 _ hb0; apply Finset.sum_eq_zero; intro t1 _; apply Finset.sum_eq_zero; intro t2 _; simp [hb0]
    · intro h; exact absurd (Finset.mem_univ _) h
  simp only [hbranch, Algebra.smul_def, mul_one, ← map_sum, L.sum_one, map_one]

/-- Helper: action of a permutation involution matrix on a vector. -/
private lemma permMat_mulVec (f : Q4 → Q4) (hf : ∀ x, f (f x) = x) (v : Q4 → ℂ) (y : Q4) :
    (permMat f *ᵥ v) y = v (f y) := by
  simp only [Matrix.mulVec, dotProduct, permMat, Matrix.of_apply]
  rw [Finset.sum_eq_single (f y)]
  · simp [hf]
  · intro x _ hx
    have : y ≠ f x := fun h => hx (by rw [h, hf])
    simp [this]
  · intro h; exact absurd (Finset.mem_univ _) h

private lemma gate_CZ_mulVec (v : Q4 → ℂ) (y : Q4) :
    (gate_CZ_B0_S *ᵥ v) y = czPhase y.2.1 y.1 * v y := by
  simp only [Matrix.mulVec, dotProduct, gate_CZ_B0_S, Matrix.of_apply]
  rw [Finset.sum_eq_single y]
  · simp
  · intro x _ hx; simp [Ne.symm hx]
  · intro h; exact absurd (Finset.mem_univ _) h

/-- Exact Round 1 action: on input `|s⟩_S ⊗ |a, m, u_m⟩_{B₀,T₁,T₂}`,
    `U_round1` applies `Z^m X^a` to `S` and maps the bath deterministically to `|m, u_m, a⟩`. -/
theorem round1_exact_action (a m s_in : Fin 2) :
    U_round1 *ᵥ (fun ⟨s, b0, t1, t2⟩ => (if s = s_in then 1 else 0) * L.initBathVec a m (b0, t1, t2)) =
    fun ⟨s', b0', t1', t2'⟩ =>
      pauliMat a m s' s_in * (if b0' = m ∧ t2' = a then L.u m t1' else 0) := by
  ext ⟨s', b0', t1', t2'⟩
  dsimp only [U_round1]
  simp only [← Matrix.mulVec_mulVec, gate_SWAP_T1_T2, gate_SWAP_B0_T1, gate_CX_B0_S]
  rw [permMat_mulVec _ (fun ⟨_, _, _, _⟩ => rfl)]
  rw [gate_CZ_mulVec]
  rw [permMat_mulVec _ (fun ⟨_, _, _, _⟩ => rfl)]
  rw [permMat_mulVec _ (fun ⟨s, b0, t1, t2⟩ => by
    simp only [Prod.mk.injEq, and_true]; fin_cases s <;> fin_cases b0 <;> decide)]
  simp only [initBathVec, pauliMat, Matrix.of_apply]
  by_cases hbm : b0' = m ∧ t2' = a
  · rcases hbm with ⟨rfl, rfl⟩
    have hiff : s' + t2' = s_in ↔ s' = s_in + t2' := by
      fin_cases s' <;> fin_cases t2' <;> fin_cases s_in <;> decide
    simp [hiff]
  · have hnot : ¬(t2' = a ∧ b0' = m) := fun h => hbm ⟨h.2, h.1⟩
    simp [hbm, hnot]

/-- Exact Round 2 action: on any Round-2 input `|s₂⟩_S` and Round-1 output bath `|m, u_m, a⟩_{B₀,T₁,T₂}`,
    `U_round2` produces the exact superposition over orthogonal bath states `|b, m ⊕ e, a⟩`
    with Kraus operator `t_e · (V_{m ⊕ e} u_m)_b · Z^b X^e`. -/
theorem round2_exact_action (a m s2_in : Fin 2) :
    L.U_round2 *ᵥ (fun ⟨s, b0, t1, t2⟩ =>
      (if s = s2_in then 1 else 0) * (if b0 = m ∧ t2 = a then L.u m t1 else 0)) =
    fun ⟨s', b, j, a'⟩ =>
      if a' = a then
        L.pulseAmp (m + j) * (L.V j *ᵥ L.u m) b * pauliMat (m + j) b s' s2_in
      else 0 := by
  ext ⟨s', b, j, a'⟩
  dsimp only [U_round2, gate_CZ_B0_S2]
  simp only [← Matrix.mulVec_mulVec]
  rw [gate_CZ_mulVec]
  -- Evaluate gate_Refresh_B0_T1 *ᵥ (gate_Pulse_S_B0 *ᵥ v) at (s', b, j, a'):
  have hpulse : ∀ s0 b0 t0 u0,
      (L.gate_Pulse_S_B0 *ᵥ (fun ⟨s, b0, t1, t2⟩ =>
        (if s = s2_in then 1 else 0) * (if b0 = m ∧ t2 = a then L.u m t1 else 0))) (s0, b0, t0, u0) =
      if u0 = a then
        ((if s0 = s2_in ∧ b0 = m then L.pulseAmp 0 else 0) +
         (if s0 = s2_in + 1 ∧ b0 = m + 1 then L.pulseAmp 1 else 0)) * L.u m t0
      else 0 := by
    intro s0 b0 t0 u0
    simp only [Matrix.mulVec, dotProduct, gate_Pulse_S_B0, Matrix.of_apply]
    rw [Finset.sum_eq_single (s2_in, m, t0, a)]
    · by_cases hu : u0 = a
      · subst hu; simp
      · simp [hu]
    · intro ⟨s, b0', t1, t2⟩ _ hne
      by_cases h1 : s = s2_in ∧ b0' = m ∧ t2 = a
      · rcases h1 with ⟨rfl, rfl, rfl⟩
        have ht : t0 ≠ t1 := fun h => hne (by subst h; rfl)
        simp [ht]
      · have : (if s = s2_in then (1 : ℂ) else 0) * (if b0' = m ∧ t2 = a then L.u m t1 else 0) = 0 := by
          split_ifs with hs hba
          · exact absurd ⟨hs, hba.1, hba.2⟩ h1
          · ring
          · ring
          · ring
        rw [this, mul_zero]
    · intro h; exact absurd (Finset.mem_univ _) h
  have hsum_ref :
      (L.gate_Refresh_B0_T1 *ᵥ (L.gate_Pulse_S_B0 *ᵥ (fun ⟨s, b0, t1, t2⟩ =>
        (if s = s2_in then 1 else 0) * (if b0 = m ∧ t2 = a then L.u m t1 else 0)))) (s', b, j, a') =
      ∑ t0 : Fin 2, L.V j b t0 *
        (L.gate_Pulse_S_B0 *ᵥ (fun ⟨s, b0, t1, t2⟩ =>
          (if s = s2_in then 1 else 0) * (if b0 = m ∧ t2 = a then L.u m t1 else 0))) (s', j, t0, a') := by
    change ∑ x : Q4, (if s' = x.1 ∧ j = x.2.1 ∧ a' = x.2.2.2 then L.V x.2.1 b x.2.2.1 else 0) *
      (L.gate_Pulse_S_B0 *ᵥ (fun ⟨s, b0, t1, t2⟩ =>
        (if s = s2_in then 1 else 0) * (if b0 = m ∧ t2 = a then L.u m t1 else 0))) x = _
    rw [Fintype.sum_prod_type]
    rw [Finset.sum_eq_single s']
    · rw [Fintype.sum_prod_type]
      rw [Finset.sum_eq_single j]
      · rw [Fintype.sum_prod_type]
        apply Finset.sum_congr rfl; intro t0 _
        rw [Finset.sum_eq_single a']
        · simp
        · intro u _ hu; simp [Ne.symm hu]
        · intro h; exact absurd (Finset.mem_univ _) h
      · intro b0 _ hb0; apply Finset.sum_eq_zero; intro x _; simp [Ne.symm hb0]
      · intro h; exact absurd (Finset.mem_univ _) h
    · intro s0 _ hs0; apply Finset.sum_eq_zero; intro x _; simp [Ne.symm hs0]
    · intro h; exact absurd (Finset.mem_univ _) h
  rw [hsum_ref]
  simp only [hpulse]
  by_cases ha : a' = a
  · subst ha
    simp only [↓reduceIte, pauliMat, Matrix.of_apply]
    have hfactor :
        (∑ t0 : Fin 2, L.V j b t0 *
          (((if s' = s2_in ∧ j = m then L.pulseAmp 0 else 0) +
            (if s' = s2_in + 1 ∧ j = m + 1 then L.pulseAmp 1 else 0)) * L.u m t0)) =
        ((if s' = s2_in ∧ j = m then L.pulseAmp 0 else 0) +
         (if s' = s2_in + 1 ∧ j = m + 1 then L.pulseAmp 1 else 0)) * (L.V j *ᵥ L.u m) b := by
      simp only [Matrix.mulVec, dotProduct, Finset.mul_sum]
      apply Finset.sum_congr rfl; intro t0 _; ring
    rw [hfactor]
    fin_cases m <;> fin_cases j <;> fin_cases s2_in <;> fin_cases s' <;> simp <;> ring
  · simp [ha]

/-- **Main Theorem (Paper III, Proposition B.11):**
    For EVERY qubit Pauli law `L` (including `s = 0` and `s = 1`), conditioned on any initial
    bath branch `(a, m)`, the Round-2 channel acting on any system+reference operator `ρ`
    (arbitrary finite reference dimension `R`) equals the exact target Pauli channel `Φ_L ⊗ id_R`
    independently of `(a, m)`.

    Combined with `round1_exact_action` (which applies `Z^m X^a` with probability `p_{a,m}`),
    the 3-bath-qubit, 7-gate, 6-layer unitary circuit realizes two independent adaptive uses
    of the Pauli channel `Φ_L` with **zero error**. -/
theorem round2_channel_exact {R : Type*} [Fintype R] [DecidableEq R]
    (m : Fin 2) (ρ : Matrix (Fin 2 × R) (Fin 2 × R) ℂ) :
    (∑ b : Fin 2, ∑ j : Fin 2,
      let K : Matrix (Fin 2 × R) (Fin 2 × R) ℂ :=
        Matrix.of fun ⟨s', r'⟩ ⟨s, r⟩ =>
          if r' = r then L.pulseAmp (m + j) * (L.V j *ᵥ L.u m) b * pauliMat (m + j) b s' s else 0
      K * ρ * Kᴴ) =
    ∑ e : Fin 2, ∑ b : Fin 2,
      (L.p e b : ℂ) •
        ((Matrix.of fun ⟨s', r'⟩ ⟨s, r⟩ => if r' = r then pauliMat e b s' s else 0) * ρ *
         (Matrix.of fun ⟨s', r'⟩ ⟨s, r⟩ => if r' = r then pauliMat e b s' s else 0)ᴴ) := by
  rw [Finset.sum_comm]
  have hbij : ∀ f : Fin 2 → Matrix (Fin 2 × R) (Fin 2 × R) ℂ,
      ∑ j : Fin 2, f j = ∑ e : Fin 2, f (m + e) := by
    intro f; fin_cases m <;> simp [Fin.sum_univ_two, add_comm]
  rw [hbij]
  apply Finset.sum_congr rfl; intro e _
  apply Finset.sum_congr rfl; intro b _
  have hme : m + (m + e) = e := by fin_cases m <;> fin_cases e <;> decide
  simp only [hme]
  set c_amp : ℂ := L.pulseAmp e * (L.V (m + e) *ᵥ L.u m) b
  set P : Matrix (Fin 2 × R) (Fin 2 × R) ℂ :=
    Matrix.of fun ⟨s', r'⟩ ⟨s, r⟩ => if r' = r then pauliMat e b s' s else 0
  have hK : (Matrix.of fun ⟨s', r'⟩ ⟨s, r⟩ =>
      if r' = r then c_amp * pauliMat e b s' s else 0) = c_amp • P := by
    ext ⟨s', r'⟩ ⟨s, r⟩; simp [P]
  rw [hK, Matrix.smul_mul, Matrix.conjTranspose_smul, Matrix.mul_smul, Matrix.smul_mul, smul_smul,
      mul_comm (star c_amp) c_amp]
  congr 1
  calc c_amp * star c_amp = (Complex.normSq c_amp : ℂ) := Complex.mul_conj c_amp
    _ = (L.p e b : ℂ) := by exact_mod_cast L.round2_kraus_weight m e b

end PauliLaw
end FiniteQuantumResources.Target2
