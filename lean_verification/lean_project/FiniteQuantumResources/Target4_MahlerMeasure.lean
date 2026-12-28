import Mathlib.FieldTheory.Galois.Basic
import Mathlib.FieldTheory.IntermediateField.Adjoin.Basic
import Mathlib.FieldTheory.SplittingField.Construction
import Mathlib.RingTheory.Polynomial.GaussLemma
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Complex.Polynomial.Basic
import Mathlib.Analysis.Normed.Field.Basic
import Mathlib.Data.Nat.Factorization.Basic
import Mathlib.Tactic

/-!
# Target 4: Paper III, Proposition C.11 — Mahler-Measure `2^k` Equivalence

Cross-reference: `papers/source/Paper_III_Sustain.tex`, Appendix C (`\label{app:arithmetic}`),
Proposition C.11 ("Equivalent Mahler-measure criterion").

## Statement
Let `z : ℂ` be algebraic over `ℚ` with `‖z‖ = 1`, and let `P : ℤ[X]` be its primitive irreducible
polynomial with positive leading coefficient (`P.IsPrimitive`, `Irreducible P`, `0 < P.leadingCoeff`,
`Polynomial.aeval z P = 0`).

Then the following are equivalent:
1. `z` is integral over `ℤ[1/2]` (equivalently, `P.leadingCoeff = 2^k` for some `k : ℕ`) AND
   every complex root `w` of `P` lies on the unit circle (`‖w‖ = 1`).
2. The Mahler measure `M(P) = |P.leadingCoeff| * ∏_{w ∈ roots(P)} max(1, ‖w‖)` equals `2^k`
   for some `k : ℕ`.
-/

namespace FiniteQuantumResources.Target4

open Polynomial Complex BigOperators

/-- Standard Mahler measure of an integer polynomial `P ∈ ℤ[X]`:
    `M(P) = |lc(P)| * ∏_{w ∈ roots_ℂ(P)} max(1, ‖w‖)`. -/
noncomputable def mahlerMeasure (P : ℤ[X]) : ℝ :=
  |(P.leadingCoeff : ℝ)| *
    ((P.map (Int.castRingHom ℂ)).roots.map (fun w : ℂ => max 1 ‖w‖)).prod

/-- Integrality over `ℤ[1/2]`: `z` is a root of an integer polynomial whose leading coefficient
    is a power of `2` (equivalently, a monic polynomial over `ℤ[1/2]`). -/
def IsIntegralOverZHalf (z : ℂ) : Prop :=
  ∃ (m : ℕ) (Q : ℤ[X]), Q.leadingCoeff = (2 : ℤ) ^ m ∧ Polynomial.aeval z Q = 0

private lemma aeval_map_int_rat (P : ℤ[X]) (w : ℂ) :
    Polynomial.aeval w (P.map (Int.castRingHom ℚ)) = Polynomial.aeval w P := by
  rw [Polynomial.aeval_def, Polynomial.aeval_def, Polynomial.eval₂_map]
  congr 1

private lemma eval_map_int_complex (P : ℤ[X]) (w : ℂ) :
    Polynomial.eval w (P.map (Int.castRingHom ℂ)) = Polynomial.aeval w P := by
  rw [Polynomial.aeval_def, Polynomial.eval_map]; rfl

private lemma aeval_rat_eq_eval_complex (P : ℤ[X]) (w : ℂ) :
    Polynomial.aeval w (P.map (Int.castRingHom ℚ)) = Polynomial.eval w (P.map (Int.castRingHom ℂ)) := by
  rw [aeval_map_int_rat, eval_map_int_complex]

/-- Gauss's lemma over `ℤ[1/2]`: for a primitive irreducible `P : ℤ[X]` with `0 < P.leadingCoeff`
    and `aeval z P = 0`, `z` is integral over `ℤ[1/2]` iff `P.leadingCoeff = 2^k` for some `k : ℕ`. -/
theorem isIntegralOverZHalf_iff_leadingCoeff_pow_two
    {z : ℂ} {P : ℤ[X]} (hPrim : P.IsPrimitive) (hIrr : Irreducible P)
    (hPos : 0 < P.leadingCoeff) (hRoot : Polynomial.aeval z P = 0) :
    IsIntegralOverZHalf z ↔ ∃ k : ℕ, P.leadingCoeff = (2 : ℤ) ^ k := by
  constructor
  · rintro ⟨m, Q, hQlc, hQroot⟩
    have hPQ_rat : P.map (Int.castRingHom ℚ) ∣ Q.map (Int.castRingHom ℚ) := by
      have hIrrQ : Irreducible (P.map (Int.castRingHom ℚ)) :=
        (Polynomial.IsPrimitive.irreducible_iff_irreducible_map_fraction_map hPrim).mp hIrr
      have hP_ne : P.map (Int.castRingHom ℚ) ≠ 0 := hIrrQ.ne_zero
      have hP_rootQ : Polynomial.aeval z (P.map (Int.castRingHom ℚ)) = 0 := by
        rw [aeval_map_int_rat]; exact hRoot
      have hQ_rootQ : Polynomial.aeval z (Q.map (Int.castRingHom ℚ)) = 0 := by
        rw [aeval_map_int_rat]; exact hQroot
      have hmin_dvd_P : minpoly ℚ z ∣ P.map (Int.castRingHom ℚ) := minpoly.dvd ℚ z hP_rootQ
      have hmin_dvd_Q : minpoly ℚ z ∣ Q.map (Int.castRingHom ℚ) := minpoly.dvd ℚ z hQ_rootQ
      have hInt_z : IsIntegral ℚ z :=
        IsAlgebraic.isIntegral ⟨P.map (Int.castRingHom ℚ), hP_ne, hP_rootQ⟩
      have hmin_nu : ¬IsUnit (minpoly ℚ z) := by
        intro hu
        have hdeg := Polynomial.natDegree_eq_zero_of_isUnit hu
        have hpos : 0 < (minpoly ℚ z).natDegree := minpoly.natDegree_pos hInt_z
        omega
      rcases hIrrQ.dvd_iff.mp hmin_dvd_P with h | hassoc
      · exact absurd h hmin_nu
      · exact dvd_trans hassoc.dvd hmin_dvd_Q
    have hPQ_int : P ∣ Q :=
      (Polynomial.IsPrimitive.dvd_iff_fraction_map_dvd_fraction_map ℚ hPrim).mpr hPQ_rat
    obtain ⟨R, hR⟩ := hPQ_int
    have hlc_dvd : P.leadingCoeff ∣ Q.leadingCoeff := by
      rw [hR, Polynomial.leadingCoeff_mul]
      exact dvd_mul_right _ _
    rw [hQlc] at hlc_dvd
    have hnat_dvd : P.leadingCoeff.natAbs ∣ 2 ^ m := by
      have := Int.natAbs_dvd_natAbs.mpr hlc_dvd
      simpa using this
    obtain ⟨k, _, hk⟩ := (Nat.dvd_prime_pow Nat.prime_two).mp hnat_dvd
    refine ⟨k, ?_⟩
    have hcast : (P.leadingCoeff.natAbs : ℤ) = P.leadingCoeff := Int.natAbs_of_nonneg (le_of_lt hPos)
    rw [← hcast, hk]; push_cast; rfl
  · rintro ⟨k, hk⟩
    exact ⟨k, P, hk, hRoot⟩

private lemma real_prod_le_one {α : Type*} (s : Finset α) (f : α → ℝ)
    (h0 : ∀ x ∈ s, 0 ≤ f x) (h1 : ∀ x ∈ s, f x ≤ 1) : ∏ x ∈ s, f x ≤ 1 := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | insert a s ha ih =>
    rw [Finset.prod_insert ha]
    have ha0 := h0 a (Finset.mem_insert_self a s)
    have ha1 := h1 a (Finset.mem_insert_self a s)
    have hs0 : 0 ≤ ∏ x ∈ s, f x := Finset.prod_nonneg fun x hx => h0 x (Finset.mem_insert_of_mem hx)
    have hs1 : ∏ x ∈ s, f x ≤ 1 := ih (fun x hx => h0 x (Finset.mem_insert_of_mem hx))
                                      (fun x hx => h1 x (Finset.mem_insert_of_mem hx))
    nlinarith

private lemma real_one_le_prod {α : Type*} (s : Finset α) (f : α → ℝ)
    (h1 : ∀ x ∈ s, 1 ≤ f x) : 1 ≤ ∏ x ∈ s, f x := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | insert a s ha ih =>
    rw [Finset.prod_insert ha]
    have ha1 := h1 a (Finset.mem_insert_self a s)
    have hs1 : 1 ≤ ∏ x ∈ s, f x := ih (fun x hx => h1 x (Finset.mem_insert_of_mem hx))
    nlinarith

/-- Key combinatorial lemma: among subsets `T ⊆ R` of the same cardinality as
    `S = {w ∈ R | 1 < ‖w‖}`, `S` uniquely maximizes `∏ w ∈ T, ‖w‖`. -/
private lemma prod_norm_lt_of_ne_outside {R S T : Finset ℂ}
    (hS : S = R.filter (fun w => 1 < ‖w‖))
    (hTR : T ⊆ R) (hcard : T.card = S.card) (hne : T ≠ S) :
    ∏ w ∈ T, ‖w‖ < ∏ w ∈ S, ‖w‖ := by
  have hdisj1 : Disjoint (T ∩ S) (T \ S) :=
    Finset.disjoint_left.mpr fun x hx1 hx2 => (Finset.mem_sdiff.mp hx2).2 (Finset.mem_inter.mp hx1).2
  have hdisj2 : Disjoint (S ∩ T) (S \ T) :=
    Finset.disjoint_left.mpr fun x hx1 hx2 => (Finset.mem_sdiff.mp hx2).2 (Finset.mem_inter.mp hx1).2
  have h1 : ∏ w ∈ T, ‖w‖ = (∏ w ∈ T ∩ S, ‖w‖) * (∏ w ∈ T \ S, ‖w‖) := by
    rw [mul_comm, ← Finset.prod_union hdisj1.symm, Finset.sdiff_union_inter]
  have h2 : ∏ w ∈ S, ‖w‖ = (∏ w ∈ T ∩ S, ‖w‖) * (∏ w ∈ S \ T, ‖w‖) := by
    rw [Finset.inter_comm, mul_comm, ← Finset.prod_union hdisj2.symm, Finset.sdiff_union_inter]
  rw [h1, h2]
  have hinter_pos : 0 < ∏ w ∈ T ∩ S, ‖w‖ := by
    apply Finset.prod_pos
    intro w hw
    have hwS : w ∈ S := (Finset.mem_inter.mp hw).2
    rw [hS, Finset.mem_filter] at hwS
    linarith
  have hTS_le : ∏ w ∈ T \ S, ‖w‖ ≤ 1 := by
    apply real_prod_le_one
    · intro w _; exact norm_nonneg w
    · intro w hw
      rw [Finset.mem_sdiff] at hw
      have hwR : w ∈ R := hTR hw.1
      by_contra hgt
      push Not at hgt
      exact hw.2 (by rw [hS, Finset.mem_filter]; exact ⟨hwR, hgt⟩)
  have hST_nonempty : (S \ T).Nonempty := by
    rw [Finset.sdiff_nonempty]
    intro hsub
    exact hne (Finset.eq_of_subset_of_card_le hsub (le_of_eq hcard)).symm
  have hST_gt : 1 < ∏ w ∈ S \ T, ‖w‖ := by
    obtain ⟨w0, hw0⟩ := hST_nonempty
    rw [← Finset.mul_prod_erase _ _ hw0]
    have hw0_gt : 1 < ‖w0‖ := by
      have hw0S : w0 ∈ S := (Finset.mem_sdiff.mp hw0).1
      rw [hS, Finset.mem_filter] at hw0S
      exact hw0S.2
    have hrest_ge : 1 ≤ ∏ w ∈ (S \ T).erase w0, ‖w‖ := by
      apply real_one_le_prod
      intro w hw
      have hwS : w ∈ S := (Finset.mem_sdiff.mp (Finset.mem_of_mem_erase hw)).1
      rw [hS, Finset.mem_filter] at hwS
      exact le_of_lt hwS.2
    nlinarith
  exact mul_lt_mul_of_pos_left (lt_of_le_of_lt hTS_le hST_gt) hinter_pos

/-- **Main Theorem (Paper III, Proposition C.11):**
    For an algebraic number `z : ℂ` with `‖z‖ = 1` and primitive irreducible polynomial `P : ℤ[X]`
    with `0 < P.leadingCoeff`, `z` is integral over `ℤ[1/2]` with all Galois conjugates on the unit
    circle if and only if `M(P) = 2^k` for some `k : ℕ`. -/
theorem mahlerMeasure_pow_two_iff
    {z : ℂ} (hz_norm : ‖z‖ = 1)
    {P : ℤ[X]} (hPrim : P.IsPrimitive) (hIrr : Irreducible P)
    (hPos : 0 < P.leadingCoeff) (hRoot : Polynomial.aeval z P = 0) :
    (IsIntegralOverZHalf z ∧ ∀ w ∈ (P.map (Int.castRingHom ℂ)).roots, ‖w‖ = 1) ↔
    ∃ k : ℕ, mahlerMeasure P = (2 : ℝ) ^ k := by
  rw [isIntegralOverZHalf_iff_leadingCoeff_pow_two hPrim hIrr hPos hRoot]
  constructor
  · rintro ⟨⟨k, hk⟩, hall⟩
    refine ⟨k, ?_⟩
    dsimp [mahlerMeasure]
    have hprod1 : ((P.map (Int.castRingHom ℂ)).roots.map (fun w : ℂ => max 1 ‖w‖)).prod = 1 := by
      apply Multiset.prod_eq_one
      intro x hx
      rw [Multiset.mem_map] at hx
      obtain ⟨w, hw, rfl⟩ := hx
      rw [hall w hw, max_self]
    rw [hprod1, mul_one, hk]
    have hpos_r : (0 : ℝ) ≤ (2 : ℝ) ^ k := by positivity
    push_cast
    exact abs_of_nonneg hpos_r
  · rintro ⟨k, hM⟩
    classical
    set PC : ℂ[X] := P.map (Int.castRingHom ℂ)
    set PQ : ℚ[X] := P.map (Int.castRingHom ℚ)
    have hIrrQ : Irreducible PQ :=
      (Polynomial.IsPrimitive.irreducible_iff_irreducible_map_fraction_map hPrim).mp hIrr
    have hPQ_ne : PQ ≠ 0 := hIrrQ.ne_zero
    have hPC_ne : PC ≠ 0 := by
      intro h
      have hlc : PC.leadingCoeff = 0 := by rw [h]; simp
      have hlc' : PC.leadingCoeff = (P.leadingCoeff : ℂ) := by
        dsimp [PC]; exact Polynomial.leadingCoeff_map_of_injective Int.cast_injective P
      rw [hlc'] at hlc
      exact ne_of_gt hPos (Int.cast_eq_zero.mp hlc)
    have hPC_sep : PC.Separable := by
      have hsepQ : PQ.Separable := hIrrQ.separable
      have hmap : PC = PQ.map (algebraMap ℚ ℂ) := by
        dsimp [PC, PQ]
        rw [Polynomial.map_map]
        congr 1
      rw [hmap]
      exact hsepQ.map
    have hnodup : PC.roots.Nodup := Polynomial.nodup_roots hPC_sep
    set R : Finset ℂ := PC.roots.toFinset
    have hmem_R : ∀ w : ℂ, w ∈ R ↔ w ∈ PC.roots := fun w => Multiset.mem_toFinset
    have hz_mem_R : z ∈ R := by
      rw [hmem_R, Polynomial.mem_roots hPC_ne, Polynomial.IsRoot]
      rw [eval_map_int_complex]; exact hRoot
    have hconj_R : ∀ w ∈ R, (starRingEnd ℂ) w ∈ R := by
      intro w hw
      rw [hmem_R, Polynomial.mem_roots hPC_ne, Polynomial.IsRoot] at hw ⊢
      have h1 : Polynomial.eval ((starRingEnd ℂ) w) PC = (starRingEnd ℂ) (Polynomial.eval w PC) := by
        dsimp [PC]
        rw [← Polynomial.eval₂_eq_eval_map, ← Polynomial.eval₂_eq_eval_map]
        have hcomp : (starRingEnd ℂ).comp (Int.castRingHom ℂ) = Int.castRingHom ℂ := by
          ext; simp
        rw [Polynomial.hom_eval₂, hcomp]
      rw [h1, hw, map_zero]
    set S : Finset ℂ := R.filter (fun w => 1 < ‖w‖)
    -- Step A: ∏ w ∈ S, w is real.
    have hprod_real : (starRingEnd ℂ) (∏ w ∈ S, w) = ∏ w ∈ S, w := by
      rw [map_prod]
      apply Finset.prod_bij (fun w _ => (starRingEnd ℂ) w)
      · intro w hw
        rw [Finset.mem_filter] at hw ⊢
        exact ⟨hconj_R w hw.1, by simpa using hw.2⟩
      · intro w1 _ w2 _ h; exact (starRingEnd ℂ).injective h
      · intro w hw
        refine ⟨(starRingEnd ℂ) w, ?_, by simp⟩
        rw [Finset.mem_filter] at hw ⊢
        exact ⟨hconj_R w hw.1, by simpa using hw.2⟩
      · intro w _; rfl
    -- Step B: ‖∏ w ∈ S, w‖ = 2^k / a ∈ ℚ, hence ∏ w ∈ S, w ∈ ℚ.
    have ha_pos_r : (0 : ℝ) < (P.leadingCoeff : ℝ) := by exact_mod_cast hPos
    have hprod_norm : ‖∏ w ∈ S, w‖ = (2 : ℝ) ^ k / (P.leadingCoeff : ℝ) := by
      rw [norm_prod]
      have hM_eq : mahlerMeasure P = (P.leadingCoeff : ℝ) * ∏ w ∈ S, ‖w‖ := by
        dsimp [mahlerMeasure]
        rw [abs_of_pos ha_pos_r]
        congr 1
        have htoFinset : (PC.roots.map (fun w : ℂ => max 1 ‖w‖)).prod = ∏ w ∈ R, max 1 ‖w‖ := by
          have : R.val = PC.roots := (Multiset.toFinset_val _).trans (Multiset.dedup_eq_self.mpr hnodup)
          rw [← this]; rfl
        rw [htoFinset]
        have hsplit : ∏ w ∈ R, max 1 ‖w‖ = (∏ w ∈ S, max 1 ‖w‖) * (∏ w ∈ R \ S, max 1 ‖w‖) := by
          rw [← Finset.prod_union Finset.disjoint_sdiff, Finset.union_sdiff_of_subset (Finset.filter_subset _ _)]
        rw [hsplit]
        have h1 : ∏ w ∈ S, max 1 ‖w‖ = ∏ w ∈ S, ‖w‖ := by
          apply Finset.prod_congr rfl; intro w hw
          rw [Finset.mem_filter] at hw; exact max_eq_right (le_of_lt hw.2)
        have h2 : ∏ w ∈ R \ S, max 1 ‖w‖ = 1 := by
          apply Finset.prod_eq_one; intro w hw
          rw [Finset.mem_sdiff, Finset.mem_filter] at hw
          have hle : ‖w‖ ≤ 1 := by by_contra hgt; push Not at hgt; exact hw.2 ⟨hw.1, hgt⟩
          exact max_eq_left hle
        rw [h1, h2, mul_one]
      rw [hM_eq] at hM
      field_simp [ne_of_gt ha_pos_r]
      linarith
    have hprod_rat : ∃ q : ℚ, (q : ℂ) = ∏ w ∈ S, w := by
      have him : (∏ w ∈ S, w).im = 0 := by
        have h1 : -(∏ w ∈ S, w).im = (∏ w ∈ S, w).im := by
          rw [← Complex.conj_im, hprod_real]
        linarith
      have hre_abs : |(∏ w ∈ S, w).re| = (2 : ℝ) ^ k / (P.leadingCoeff : ℝ) := by
        rw [← hprod_norm, Complex.norm_def, Complex.normSq_apply, him]
        simp [Real.sqrt_mul_self_eq_abs]
      rcases abs_eq (by positivity : (0 : ℝ) ≤ (2 : ℝ) ^ k / (P.leadingCoeff : ℝ)) |>.mp hre_abs with hpos_re | hneg_re
      · refine ⟨(2 : ℚ) ^ k / (P.leadingCoeff : ℚ), ?_⟩
        have hq : (((2 : ℚ) ^ k / (P.leadingCoeff : ℚ) : ℚ) : ℂ) =
            (((2 : ℝ) ^ k / (P.leadingCoeff : ℝ) : ℝ) : ℂ) := by push_cast; rfl
        rw [hq]
        apply Complex.ext
        · simp only [Complex.ofReal_re, hpos_re]
        · simp only [Complex.ofReal_im, him]
      · refine ⟨-((2 : ℚ) ^ k / (P.leadingCoeff : ℚ)), ?_⟩
        have hq : ((-((2 : ℚ) ^ k / (P.leadingCoeff : ℚ)) : ℚ) : ℂ) =
            (((-((2 : ℝ) ^ k / (P.leadingCoeff : ℝ))) : ℝ) : ℂ) := by push_cast; rfl
        rw [hq]
        apply Complex.ext
        · simp only [Complex.ofReal_re, hneg_re]
        · simp only [Complex.ofReal_im, him]
    -- Step C & D: Galois invariance of S in L = ℚ(R) forces S = ∅!
    let L : IntermediateField ℚ ℂ := IntermediateField.adjoin ℚ (R : Set ℂ)
    have hsplit_L : (PQ.map (algebraMap ℚ L)).Splits := by
      rw [Polynomial.splits_iff_card_roots]
      have hcardC : PC.roots.card = PQ.natDegree := by
        have h1 : PC.Splits := IsAlgClosed.splits PC
        have h2 := Polynomial.splits_iff_card_roots.mp h1
        have hdeg : PC.natDegree = PQ.natDegree := by
          dsimp [PC, PQ]
          rw [Polynomial.natDegree_map_eq_of_injective Int.cast_injective,
              Polynomial.natDegree_map_eq_of_injective Int.cast_injective]
        omega
      have hmap_eq : (PQ.map (algebraMap ℚ L)).map L.val.toRingHom = PC := by
        dsimp [PC, PQ]
        rw [Polynomial.map_map, Polynomial.map_map]
        congr 1
      have hdegL : (PQ.map (algebraMap ℚ L)).natDegree = PQ.natDegree :=
        Polynomial.natDegree_map_eq_of_injective (algebraMap ℚ L).injective _
      have hcard_le : (PQ.map (algebraMap ℚ L)).roots.card ≤ PQ.natDegree := by
        rw [← hdegL]; exact Polynomial.card_roots' _
      have hcard_ge : PQ.natDegree ≤ (PQ.map (algebraMap ℚ L)).roots.card := by
        rw [← hcardC]
        have hval : R.val = PC.roots := (Multiset.toFinset_val _).trans (Multiset.dedup_eq_self.mpr hnodup)
        have hsub : R.val ≤ ((PQ.map (algebraMap ℚ L)).roots.map L.val) := by
          rw [Multiset.le_iff_subset (hval ▸ hnodup)]
          intro w hw
          rw [Multiset.mem_map]
          have hwR : w ∈ R := by simpa using hw
          have hwL : w ∈ L := IntermediateField.subset_adjoin ℚ (R : Set ℂ) hwR
          refine ⟨⟨w, hwL⟩, ?_, rfl⟩
          rw [Polynomial.mem_roots (Polynomial.map_ne_zero hPQ_ne), Polynomial.IsRoot]
          apply L.val.injective
          have hhom : L.val.toRingHom (Polynomial.eval ⟨w, hwL⟩ (PQ.map (algebraMap ℚ L))) =
              Polynomial.eval (L.val.toRingHom ⟨w, hwL⟩) ((PQ.map (algebraMap ℚ L)).map L.val.toRingHom) :=
            (Polynomial.eval_map_apply L.val.toRingHom ⟨w, hwL⟩).symm
          rw [map_zero, hhom, hmap_eq]
          exact (Polynomial.mem_roots hPC_ne).mp ((hmem_R w).mp hwR)
        rw [← hval]
        calc R.val.card ≤ ((PQ.map (algebraMap ℚ L)).roots.map L.val).card := Multiset.card_le_card hsub
          _ = (PQ.map (algebraMap ℚ L)).roots.card := Multiset.card_map _ _
      omega
    have hIsSF : Polynomial.IsSplittingField ℚ L PQ := by
      refine ⟨hsplit_L, ?_⟩
      rw [eq_top_iff]
      intro x _
      have hroot_mem : ∀ w (hw : w ∈ R),
          (⟨w, IntermediateField.subset_adjoin ℚ (R : Set ℂ) hw⟩ : L) ∈ PQ.rootSet L := by
        intro w hw
        rw [Polynomial.mem_rootSet_of_ne hPQ_ne]
        apply Subtype.ext
        change L.val (Polynomial.aeval (⟨w, IntermediateField.subset_adjoin ℚ (R : Set ℂ) hw⟩ : L) PQ) = 0
        rw [← Polynomial.aeval_algHom_apply L.val _ PQ]
        change Polynomial.aeval w PQ = 0
        rw [aeval_rat_eq_eval_complex]
        exact (Polynomial.mem_roots hPC_ne).mp ((hmem_R w).mp hw)
      have hfin_adjoin : ∀ w ∈ (R : Set ℂ), IsIntegral ℚ w := fun w hw =>
        IsAlgebraic.isIntegral ⟨PQ, hPQ_ne, by
          rw [aeval_rat_eq_eval_complex]; exact (Polynomial.mem_roots hPC_ne).mp ((hmem_R w).mp hw)⟩
      have hL_eq : L.toSubalgebra = Algebra.adjoin ℚ (R : Set ℂ) :=
        IntermediateField.adjoin_toSubalgebra_of_isAlgebraic fun w hw =>
          (hfin_adjoin w hw).isAlgebraic
      have hle : L.toSubalgebra ≤ (Algebra.adjoin ℚ (PQ.rootSet L)).map L.val := by
        rw [hL_eq, Algebra.adjoin_le_iff]
        intro w hw
        exact ⟨⟨w, IntermediateField.subset_adjoin ℚ (R : Set ℂ) hw⟩,
          Algebra.subset_adjoin (hroot_mem w hw), rfl⟩
      obtain ⟨y, hy, hyx⟩ := hle x.2
      have : y = x := Subtype.ext hyx
      rwa [← this]
    haveI : Normal ℚ L := Normal.of_isSplittingField PQ
    haveI : FiniteDimensional ℚ L := Polynomial.IsSplittingField.finiteDimensional L PQ
    have hS_empty : S = ∅ := by
      by_contra hne
      obtain ⟨w0, hw0⟩ := Finset.nonempty_iff_ne_empty.mpr hne
      have hw0R : w0 ∈ R := (Finset.mem_filter.mp hw0).1
      have hw0L : w0 ∈ L := IntermediateField.subset_adjoin ℚ (R : Set ℂ) hw0R
      have hzL : z ∈ L := IntermediateField.subset_adjoin ℚ (R : Set ℂ) hz_mem_R
      have hmonic : (C PQ.leadingCoeff⁻¹ * PQ).Monic := by
        rw [Polynomial.Monic, Polynomial.leadingCoeff_mul, Polynomial.leadingCoeff_C,
            inv_mul_cancel₀ (Polynomial.leadingCoeff_ne_zero.mpr hPQ_ne)]
      have hirr' : Irreducible (C PQ.leadingCoeff⁻¹ * PQ) := by
        have hu : IsUnit (C PQ.leadingCoeff⁻¹) :=
          Polynomial.isUnit_C.mpr (isUnit_iff_ne_zero.mpr (inv_ne_zero (Polynomial.leadingCoeff_ne_zero.mpr hPQ_ne)))
        exact (associated_unit_mul_left PQ (C PQ.leadingCoeff⁻¹) hu).irreducible_iff.mpr hIrrQ
      have hmin_of_mem : ∀ (u : ℂ) (huR : u ∈ R),
          minpoly ℚ (⟨u, IntermediateField.subset_adjoin ℚ (R : Set ℂ) huR⟩ : L) =
          C PQ.leadingCoeff⁻¹ * PQ := by
        intro u huR
        have hroot' : Polynomial.aeval (⟨u, IntermediateField.subset_adjoin ℚ (R : Set ℂ) huR⟩ : L)
            (C PQ.leadingCoeff⁻¹ * PQ) = 0 := by
          apply Subtype.ext
          change L.val (Polynomial.aeval (⟨u, IntermediateField.subset_adjoin ℚ (R : Set ℂ) huR⟩ : L)
              (C PQ.leadingCoeff⁻¹ * PQ)) = 0
          rw [← Polynomial.aeval_algHom_apply L.val _ _]
          change Polynomial.aeval u (C PQ.leadingCoeff⁻¹ * PQ) = 0
          simp only [map_mul, Polynomial.aeval_C]
          have : Polynomial.aeval u PQ = 0 := by
            rw [aeval_rat_eq_eval_complex]
            exact (Polynomial.mem_roots hPC_ne).mp ((hmem_R u).mp huR)
          rw [this, mul_zero]
        exact (minpoly.eq_of_irreducible_of_monic hirr' hroot' hmonic).symm
      have hmin_eq : minpoly ℚ (⟨w0, hw0L⟩ : L) = minpoly ℚ (⟨z, hzL⟩ : L) :=
        (hmin_of_mem w0 hw0R).trans (hmin_of_mem z hz_mem_R).symm
      have halg_w0 : IsIntegral ℚ (⟨w0, hw0L⟩ : L) := Algebra.IsIntegral.isIntegral _
      have halg_z : IsIntegral ℚ (⟨z, hzL⟩ : L) := Algebra.IsIntegral.isIntegral _
      let pb1 := IntermediateField.adjoin.powerBasis halg_w0
      let pb2 := IntermediateField.adjoin.powerBasis halg_z
      have hpb_min : minpoly ℚ pb1.gen = minpoly ℚ pb2.gen := by
        have h1 : minpoly ℚ pb1.gen = minpoly ℚ (⟨w0, hw0L⟩ : L) :=
          (minpoly.algHom_eq (IntermediateField.val _) (IntermediateField.val _).injective pb1.gen).symm
        have h2 : minpoly ℚ pb2.gen = minpoly ℚ (⟨z, hzL⟩ : L) :=
          (minpoly.algHom_eq (IntermediateField.val _) (IntermediateField.val _).injective pb2.gen).symm
        rw [h1, h2, hmin_eq]
      let e1 := pb1.equivOfMinpoly pb2 hpb_min
      let σ : L ≃ₐ[ℚ] L := AlgEquiv.liftNormal e1 L
      have hσ_w0 : (σ ⟨w0, hw0L⟩ : ℂ) = z := by
        have h1 := AlgEquiv.liftNormal_commutes e1 L pb1.gen
        have h2 : e1 pb1.gen = pb2.gen := pb1.equivOfMinpoly_gen pb2 hpb_min
        have h3 : (σ (pb1.gen : L) : L) = (pb2.gen : L) := by
          simpa [h2] using h1
        exact congr_arg Subtype.val h3
      let σC : ℂ → ℂ := fun w => if hw : w ∈ L then (σ ⟨w, hw⟩ : ℂ) else w
      have hσ_mem_R : ∀ w ∈ R, σC w ∈ R := by
        intro w hw
        have hwL : w ∈ L := IntermediateField.subset_adjoin ℚ (R : Set ℂ) hw
        dsimp [σC]; rw [dif_pos hwL]
        rw [hmem_R, Polynomial.mem_roots hPC_ne, Polynomial.IsRoot]
        have hroot_w : Polynomial.aeval (⟨w, hwL⟩ : L) PQ = 0 := by
          apply Subtype.ext
          change L.val (Polynomial.aeval (⟨w, hwL⟩ : L) PQ) = 0
          rw [← Polynomial.aeval_algHom_apply L.val _ _]
          change Polynomial.aeval w PQ = 0
          rw [aeval_rat_eq_eval_complex]
          exact (Polynomial.mem_roots hPC_ne).mp ((hmem_R w).mp hw)
        have hroot_σ : Polynomial.aeval (σ ⟨w, hwL⟩) PQ = 0 := by
          rw [Polynomial.aeval_algEquiv, AlgHom.comp_apply, hroot_w, map_zero]
        have hval : Polynomial.aeval (L.val (σ ⟨w, hwL⟩)) PQ = 0 := by
          rw [Polynomial.aeval_algHom_apply, hroot_σ, map_zero]
        dsimp [PC, PQ] at hval ⊢
        rw [← aeval_rat_eq_eval_complex]
        exact hval
      let T : Finset ℂ := S.image σC
      have hTR : T ⊆ R := by
        intro x hx
        obtain ⟨w, hw, rfl⟩ := Finset.mem_image.mp hx
        exact hσ_mem_R w (Finset.mem_filter.mp hw).1
      have hσ_inj : Set.InjOn σC (S : Set ℂ) := by
        intro w1 hw1 w2 hw2 heq
        have hw1L : w1 ∈ L := IntermediateField.subset_adjoin ℚ (R : Set ℂ) (Finset.mem_filter.mp hw1).1
        have hw2L : w2 ∈ L := IntermediateField.subset_adjoin ℚ (R : Set ℂ) (Finset.mem_filter.mp hw2).1
        dsimp [σC] at heq
        rw [dif_pos hw1L, dif_pos hw2L] at heq
        exact congr_arg Subtype.val (σ.injective (Subtype.ext heq))
      have hcard : T.card = S.card := Finset.card_image_of_injOn hσ_inj
      have hprod_eq : ∏ x ∈ T, x = ∏ w ∈ S, w := by
        rw [Finset.prod_image (fun w1 hw1 w2 hw2 h => hσ_inj hw1 hw2 h)]
        obtain ⟨q, hq⟩ := hprod_rat
        have hprod_L : (∏ w ∈ S.attach, (⟨w.1, IntermediateField.subset_adjoin ℚ (R : Set ℂ) (Finset.mem_filter.mp w.2).1⟩ : L)) =
            algebraMap ℚ L q := by
          apply Subtype.ext
          change L.val (∏ w ∈ S.attach, (⟨w.1, IntermediateField.subset_adjoin ℚ (R : Set ℂ) (Finset.mem_filter.mp w.2).1⟩ : L)) = L.val (algebraMap ℚ L q)
          rw [map_prod]
          have hq' : L.val (algebraMap ℚ L q) = (q : ℂ) := rfl
          rw [hq', hq]
          exact Finset.prod_attach S (fun w => w)
        have hσ_fix := congr_arg σ hprod_L
        rw [map_prod, AlgEquiv.commutes] at hσ_fix
        have hval : L.val (∏ x ∈ S.attach, σ ⟨x.1, IntermediateField.subset_adjoin ℚ (R : Set ℂ) (Finset.mem_filter.mp x.2).1⟩) =
            L.val (algebraMap ℚ L q) := congr_arg L.val hσ_fix
        rw [map_prod] at hval
        have hq' : L.val (algebraMap ℚ L q) = (q : ℂ) := rfl
        rw [hq'] at hval
        rw [← hq, ← hval]
        calc ∏ w ∈ S, σC w
            = ∏ w ∈ S.attach, σC w.1 := (Finset.prod_attach S (fun w => σC w)).symm
          _ = ∏ x ∈ S.attach, L.val (σ ⟨x.1, IntermediateField.subset_adjoin ℚ (R : Set ℂ) (Finset.mem_filter.mp x.2).1⟩) := by
              apply Finset.prod_congr rfl
              intro ⟨w, hw⟩ _
              dsimp [σC]
              have hwL : w ∈ L := IntermediateField.subset_adjoin ℚ (R : Set ℂ) (Finset.mem_filter.mp hw).1
              exact dif_pos hwL
      have hTS : T = S := by
        by_contra hne_TS
        have hlt := prod_norm_lt_of_ne_outside rfl hTR hcard hne_TS
        have heq_norm : ∏ x ∈ T, ‖x‖ = ∏ w ∈ S, ‖w‖ := by
          rw [← norm_prod, ← norm_prod, hprod_eq]
        linarith
      have hzT : z ∈ T := by
        rw [Finset.mem_image]
        refine ⟨w0, hw0, ?_⟩
        dsimp [σC]; rw [dif_pos hw0L]; exact hσ_w0
      rw [hTS, Finset.mem_filter] at hzT
      linarith [hzT.2, hz_norm]
    -- Step E: S = ∅ and reciprocal symmetry ⇒ ∀ w ∈ PC.roots, ‖w‖ = 1.
    have hle_one : ∀ w ∈ R, ‖w‖ ≤ 1 := by
      intro w hw
      by_contra hgt; push Not at hgt
      have : w ∈ S := Finset.mem_filter.mpr ⟨hw, hgt⟩
      rw [hS_empty] at this; exact Finset.notMem_empty w this
    have hall_one : ∀ w ∈ PC.roots, ‖w‖ = 1 := by
      intro w hw
      have hwR : w ∈ R := (hmem_R w).mpr hw
      have hw_le : ‖w‖ ≤ 1 := hle_one w hwR
      have hz_ne0 : z ≠ 0 := fun h => by rw [h, norm_zero] at hz_norm; norm_num at hz_norm
      have hPQ0 : PQ.coeff 0 ≠ 0 := by
        intro h0
        have hX_dvd : Polynomial.X ∣ PQ := Polynomial.X_dvd_iff.mpr h0
        rcases hIrrQ.dvd_iff.mp hX_dvd with hXu | hXassoc
        · exact Polynomial.not_isUnit_X hXu
        · obtain ⟨u, hu⟩ := hXassoc
          have hz0 : Polynomial.aeval z PQ = 0 := by
            rw [aeval_rat_eq_eval_complex]
            exact (Polynomial.mem_roots hPC_ne).mp ((hmem_R z).mp hz_mem_R)
          have hzX : Polynomial.aeval z (Polynomial.X : ℚ[X]) = 0 := by
            rw [← hu, map_mul, hz0, zero_mul]
          simp only [Polynomial.aeval_X] at hzX
          exact hz_ne0 hzX
      have hw_ne0 : w ≠ 0 := by
        intro hw0
        subst hw0
        have h1 : Polynomial.eval 0 PC = 0 := (Polynomial.mem_roots hPC_ne).mp hw
        have h2 : (PQ.coeff 0 : ℂ) = 0 := by
          rw [← Polynomial.coeff_zero_eq_eval_zero] at h1
          dsimp [PC, PQ] at h1 ⊢
          rw [Polynomial.coeff_map] at h1 ⊢
          simpa using h1
        exact hPQ0 (by exact_mod_cast h2)
      have hz_inv_root : Polynomial.eval z⁻¹ PC = 0 := by
        have hinv : z⁻¹ = (starRingEnd ℂ) z := by
          have hmul : z * (starRingEnd ℂ) z = 1 := by
            rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, hz_norm]; simp
          exact (eq_inv_of_mul_eq_one_right hmul).symm
        rw [hinv]
        exact (Polynomial.mem_roots hPC_ne).mp ((hmem_R _).mp (hconj_R z hz_mem_R))
      set d := PQ.natDegree
      let revPQ : ℚ[X] := ∑ i ∈ Finset.range (d + 1), C (PQ.coeff i) * X ^ (d - i)
      have hrev_eval : ∀ u : ℂ, u ≠ 0 →
          Polynomial.aeval u revPQ = u ^ d * Polynomial.eval u⁻¹ PC := by
        intro u hu
        dsimp [revPQ, PC, PQ]
        rw [map_sum, Polynomial.eval_map, Polynomial.eval₂_eq_sum_range, Finset.mul_sum]
        have hdeg_eq : (P.map (Int.castRingHom ℚ)).natDegree = P.natDegree :=
          Polynomial.natDegree_map_eq_of_injective Int.cast_injective P
        change ∑ i ∈ Finset.range (d + 1), Polynomial.aeval u (C (PQ.coeff i) * X ^ (d - i)) =
          ∑ i ∈ Finset.range (P.natDegree + 1), u ^ d * ((P.coeff i : ℂ) * (u⁻¹) ^ i)
        rw [show d = P.natDegree from hdeg_eq]
        apply Finset.sum_congr rfl
        intro i hi
        have hid : i ≤ P.natDegree := Nat.lt_succ_iff.mp (Finset.mem_range.mp hi)
        simp only [map_mul, Polynomial.aeval_C, map_pow, Polynomial.aeval_X, PQ,
          Polynomial.coeff_map, eq_intCast]
        have hpow : u ^ P.natDegree * (u⁻¹) ^ i = u ^ (P.natDegree - i) := by
          calc u ^ P.natDegree * (u⁻¹) ^ i
              = u ^ (P.natDegree - i + i) * (u⁻¹) ^ i := by rw [Nat.sub_add_cancel hid]
            _ = u ^ (P.natDegree - i) * (u * u⁻¹) ^ i := by rw [pow_add, mul_assoc, mul_pow]
            _ = u ^ (P.natDegree - i) := by rw [mul_inv_cancel₀ hu, one_pow, mul_one]
        calc (P.coeff i : ℂ) * u ^ (P.natDegree - i)
            = (P.coeff i : ℂ) * (u ^ P.natDegree * (u⁻¹) ^ i) := by rw [hpow]
          _ = u ^ P.natDegree * ((P.coeff i : ℂ) * (u⁻¹) ^ i) := by ring
      have hrev_root_z : Polynomial.aeval z revPQ = 0 := by
        rw [hrev_eval z hz_ne0, hz_inv_root, mul_zero]
      have hz_PQ : Polynomial.aeval z PQ = 0 := by
        rw [aeval_rat_eq_eval_complex]
        exact (Polynomial.mem_roots hPC_ne).mp ((hmem_R z).mp hz_mem_R)
      have hPQ_dvd_rev : PQ ∣ revPQ := by
        have hmin_dvd_PQ : minpoly ℚ z ∣ PQ := minpoly.dvd ℚ z hz_PQ
        have hmin_dvd_rev : minpoly ℚ z ∣ revPQ := minpoly.dvd ℚ z hrev_root_z
        have hInt_z : IsIntegral ℚ z := IsAlgebraic.isIntegral ⟨PQ, hPQ_ne, hz_PQ⟩
        have hmin_nu : ¬IsUnit (minpoly ℚ z) := by
          intro hu
          have hdeg0 := Polynomial.natDegree_eq_zero_of_isUnit hu
          have hpos : 0 < (minpoly ℚ z).natDegree := minpoly.natDegree_pos hInt_z
          omega
        rcases hIrrQ.dvd_iff.mp hmin_dvd_PQ with h | hassoc
        · exact absurd h hmin_nu
        · exact dvd_trans hassoc.dvd hmin_dvd_rev
      have hw_inv_root : Polynomial.eval w⁻¹ PC = 0 := by
        obtain ⟨Q, hQ⟩ := hPQ_dvd_rev
        have hrev_w : Polynomial.aeval w revPQ = 0 := by
          rw [hQ, map_mul]
          have hw_PQ : Polynomial.aeval w PQ = 0 := by
            rw [aeval_rat_eq_eval_complex]
            exact (Polynomial.mem_roots hPC_ne).mp hw
          rw [hw_PQ, zero_mul]
        rw [hrev_eval w hw_ne0] at hrev_w
        exact (mul_eq_zero.mp hrev_w).resolve_left (pow_ne_zero d hw_ne0)
      have hw_inv_mem : w⁻¹ ∈ R := (hmem_R w⁻¹).mpr ((Polynomial.mem_roots hPC_ne).mpr hw_inv_root)
      have hw_inv_le : ‖w⁻¹‖ ≤ 1 := hle_one w⁻¹ hw_inv_mem
      rw [norm_inv] at hw_inv_le
      have hw_pos : 0 < ‖w‖ := norm_pos_iff.mpr hw_ne0
      have hw_ge : 1 ≤ ‖w‖ := (inv_le_one_iff₀.mp hw_inv_le).resolve_left (not_le.mpr hw_pos)
      exact le_antisymm hw_le hw_ge
    refine ⟨⟨k, ?_⟩, hall_one⟩
    have hprod1 : (PC.roots.map (fun w : ℂ => max 1 ‖w‖)).prod = 1 := by
      apply Multiset.prod_eq_one
      intro x hx
      rw [Multiset.mem_map] at hx
      obtain ⟨w, hw, rfl⟩ := hx
      rw [hall_one w hw, max_self]
    dsimp [mahlerMeasure] at hM
    rw [hprod1, mul_one, abs_of_pos ha_pos_r] at hM
    exact_mod_cast hM

end FiniteQuantumResources.Target4
