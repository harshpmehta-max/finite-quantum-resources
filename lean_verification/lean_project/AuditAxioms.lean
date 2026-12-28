import FiniteQuantumResources

/-!
# Zero-Trust Axiom Audit for `FiniteQuantumResources`

Running `lake env lean AuditAxioms.lean` prints the exact Lean axioms used by every flagship
theorem across Targets 1–5. Every theorem must depend ONLY on standard Lean axioms
(`propext`, `Classical.choice`, `Quot.sound`) — zero `sorryAx`, zero custom axioms,
zero `Lean.ofReduceBool`.
-/

-- Target 1 (Paper II, Theorem D.1 — Dykema–Juschenko Example 4.3 Exact Boundary & Non-Attainment)
#print axioms FiniteQuantumResources.Target1.sum_of_squares_identity
#print axioms FiniteQuantumResources.Target1.sum_of_squares_le_one
#print axioms FiniteQuantumResources.Target1.scalar_phase_moments_eq
#print axioms FiniteQuantumResources.Target1.crossing_iff_cubic
#print axioms FiniteQuantumResources.Target1.exists_unique_aStar
#print axioms FiniteQuantumResources.Target1.four_atom_weights_valid
#print axioms FiniteQuantumResources.Target1.four_atom_phases_unit
#print axioms FiniteQuantumResources.Target1.four_atom_realization
#print axioms FiniteQuantumResources.Target1.annihilatorPoly_eval_wStar
#print axioms FiniteQuantumResources.Target1.annihilatorPoly_irreducible
#print axioms FiniteQuantumResources.Target1.wStar_irrational
#print axioms FiniteQuantumResources.Target1.trace_idempotent_eq_nat
#print axioms FiniteQuantumResources.Target1.matrix_projection_normalized_trace_ne_wStar
#print axioms FiniteQuantumResources.Target1.gaugedX_eq_gauge_ungaugedX
#print axioms FiniteQuantumResources.Target1.scalar_realization_le_aStar
#print axioms FiniteQuantumResources.Target1.scalar_realization_aStar_weight

-- Target 2 (Paper III, Proposition B.11 — Exact 4-Qubit Adaptive Pauli-Reuse Circuit)
#print axioms FiniteQuantumResources.Target2.PauliLaw.U_round1_unitary
#print axioms FiniteQuantumResources.Target2.PauliLaw.U_round2_unitary
#print axioms FiniteQuantumResources.Target2.PauliLaw.initBathState_isHermitian
#print axioms FiniteQuantumResources.Target2.PauliLaw.initBathState_trace
#print axioms FiniteQuantumResources.Target2.PauliLaw.layer3_gates_commute
#print axioms FiniteQuantumResources.Target2.PauliLaw.round1_exact_action
#print axioms FiniteQuantumResources.Target2.PauliLaw.round2_exact_action
#print axioms FiniteQuantumResources.Target2.PauliLaw.round2_channel_exact

-- Target 3 (Paper III, Theorem F.8, Proposition F.9 & Counterexample F.10 — Thermal Floor & 6D Comparator)
#print axioms FiniteQuantumResources.Target3.K_ls_tp
#print axioms FiniteQuantumResources.Target3.channel_entry_witness
#print axioms FiniteQuantumResources.Target3.U_comparator_unitary
#print axioms FiniteQuantumResources.Target3.T_channel_eq_partialTrace_U_comparator
#print axioms FiniteQuantumResources.Target3.comparator_matches_populations_and_retained_coherences
#print axioms FiniteQuantumResources.Target3.comparator_transfer_and_leakage
#print axioms FiniteQuantumResources.Target3.energy_conservation_implies_gibbs_shift
#print axioms FiniteQuantumResources.Target3.variational_schatten1_bridge
#print axioms FiniteQuantumResources.Target3.ThermalOp.thermal_leakage_floor
#print axioms FiniteQuantumResources.Target3.ThermalOp.thermal_floor_degenerate
#print axioms FiniteQuantumResources.Target3.ThermalOp.leakage_eq_choi_leakage
#print axioms FiniteQuantumResources.Target3.ThermalOp.choi_leakage_floor
#print axioms FiniteQuantumResources.Target3.ThermalOp.choi_leakage_floor_degenerate

-- Target 4 (Paper III, Proposition C.11 — Mahler-Measure 2^k Equivalence)
#print axioms FiniteQuantumResources.Target4.isIntegralOverZHalf_iff_leadingCoeff_pow_two
#print axioms FiniteQuantumResources.Target4.mahlerMeasure_pow_two_iff

-- Target 5 (Paper II, Theorem C.1 finite-spectrum core & Lemma H.2 / Theorem H.5 — Coupling & MUB Classification)
#print axioms FiniteQuantumResources.Target5.four_unitary_finite_spectrum_coupling
#print axioms FiniteQuantumResources.Target5.mub_reconstruction
#print axioms FiniteQuantumResources.Target5.odd_prime_mub_projection_classification
#print axioms FiniteQuantumResources.Target5.displacedOddParity_feasible
