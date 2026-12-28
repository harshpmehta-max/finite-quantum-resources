# Lean 4 & Zero-Trust Verification Package — `finite-quantum-resources`

- **Author:** Harsh Paresh Mehta (ORCID: `0009-0002-6027-9982`)
- **Repository:** <https://github.com/harshpmehta-max/finite-quantum-resources>
- **Zenodo Archive (Release 1.0.0):** <https://doi.org/10.5281/zenodo.25207380>
- **Lean Toolchain:** `leanprover/lean4:v4.37.1` + Mathlib (`v4.37.1`)

This directory contains a standalone, zero-trust verification package auditing the existing Python certification suite and providing **zero-`sorry`, zero-custom-`axiom` Lean 4 + Mathlib proofs** for five flagship universal theorems across Papers I–III.

---

## 1. Quickstart: Audit Everything in Under 2 Minutes

### Step A — Verify All Lean 4 Proofs & Axioms

From the repository root:

```bash
cd lean_verification/lean_project
lake build
lake env lean AuditAxioms.lean
```

- `lake build` compiles all 5 target modules and the root library `FiniteQuantumResources` (exit code `0`).
- `lake env lean AuditAxioms.lean` prints the exact axiom dependencies of all **43 flagship theorems** and confirms every single one depends **only** on Lean's three standard axioms: `[propext, Classical.choice, Quot.sound]`.

To double-check that no escape hatches exist anywhere in the proof files:

```bash
# POSIX / Git Bash
grep -rnE '\b(sorry|admit|axiom|native_decide)\b' FiniteQuantumResources/

# PowerShell
Select-String -Path FiniteQuantumResources\*.lean -Pattern '\b(sorry|admit|axiom|native_decide)\b'
```

Expected output: **0 matches**.

### Step B — Reproduce the Python Verification Suite

From the repository root (using a Python 3.13 environment with `requirements.txt` installed):

```bash
python scripts/check_repository.py
python scripts/run_checks.py --profile full
```

All 6 verification scripts pass with exit code `0` in ~2.5 seconds. See [`PHASE1_PYTHON_AUDIT.md`](./PHASE1_PYTHON_AUDIT.md) for exact runtimes, script SHA-256 digests, and output hashes.

---

## 2. Directory Layout

```text
lean_verification/
├── README.md                                  # This guide
├── PHASE1_PYTHON_AUDIT.md                     # Phase 1 Python audit & hash log
├── VERIFICATION_AUDIT.md                      # Complete theorem-by-theorem audit table & findings
└── lean_project/
    ├── lean-toolchain                         # leanprover/lean4:v4.37.1
    ├── lakefile.toml                          # Lake + Mathlib configuration
    ├── FiniteQuantumResources.lean            # Root library importing all 5 targets
    ├── AuditAxioms.lean                       # `#print axioms` audit script for all 43 theorems
    └── FiniteQuantumResources/
        ├── Target1_DykemaJuschenko.lean       # Paper II, Theorem D.1 & Eq. D.1
        ├── Target2_PauliReuse.lean            # Paper III, Proposition B.11
        ├── Target3_ThermalFloor.lean          # Paper III, Theorem F.8, Prop. F.9, Counterex. F.10
        ├── Target4_MahlerMeasure.lean         # Paper III, Proposition C.11
        └── Target5_CouplingAndMUB.lean        # Paper II, Theorem C.1 (finite-spectrum) & Theorem H.5
```

---

## 3. Formalized Theorems & Paper Cross-Reference

| Target | Lean Module | Paper Reference | Flagship Lean Theorems |
| :---: | --- | --- | --- |
| **1** | `Target1_DykemaJuschenko.lean` | **Paper II**, Theorem D.1, Eq. (D.1) | `sum_of_squares_identity`, `sum_of_squares_le_one`, `scalar_phase_moments_eq`, `crossing_iff_cubic`, `exists_unique_aStar`, `four_atom_weights_valid`, `four_atom_phases_unit`, `four_atom_realization`, `annihilatorPoly_eval_wStar`, `annihilatorPoly_irreducible`, `wStar_irrational`, `trace_idempotent_eq_nat`, `matrix_projection_normalized_trace_ne_wStar`, `gaugedX_eq_gauge_ungaugedX`, `scalar_realization_le_aStar`, `scalar_realization_aStar_weight` |
| **2** | `Target2_PauliReuse.lean` | **Paper III**, Proposition B.11 | `PauliLaw.U_round1_unitary`, `PauliLaw.U_round2_unitary`, `PauliLaw.initBathState_isHermitian`, `PauliLaw.initBathState_trace`, `PauliLaw.layer3_gates_commute`, `PauliLaw.round1_exact_action`, `PauliLaw.round2_exact_action`, `PauliLaw.round2_channel_exact` |
| **3** | `Target3_ThermalFloor.lean` | **Paper III**, Lemma F.5, Theorem F.8, Prop. F.9, Counterexample F.10 | `K_ls_tp`, `channel_entry_witness`, `U_comparator_unitary`, `T_channel_eq_partialTrace_U_comparator`, `comparator_matches_populations_and_retained_coherences`, `comparator_transfer_and_leakage`, `energy_conservation_implies_gibbs_shift`, `variational_schatten1_bridge`, `ThermalOp.thermal_leakage_floor`, `ThermalOp.thermal_floor_degenerate`, `ThermalOp.leakage_eq_choi_leakage`, `ThermalOp.choi_leakage_floor`, `ThermalOp.choi_leakage_floor_degenerate` |
| **4** | `Target4_MahlerMeasure.lean` | **Paper III**, Proposition C.11 | `isIntegralOverZHalf_iff_leadingCoeff_pow_two`, `mahlerMeasure_pow_two_iff` |
| **5** | `Target5_CouplingAndMUB.lean` | **Paper II**, Theorem C.1 (finite-spectrum core), Lemma H.2 & Theorem H.5 | `four_unitary_finite_spectrum_coupling`, `mub_reconstruction`, `odd_prime_mub_projection_classification`, `displacedOddParity_feasible` |

---

## 4. Exact `#print axioms` Audit Output

Captured verbatim from `lake env lean AuditAxioms.lean` after a clean `lake build` (`Build completed successfully (7435 jobs)`, `EXIT=0`):

```text
'FiniteQuantumResources.Target1.sum_of_squares_identity' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.sum_of_squares_le_one' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.scalar_phase_moments_eq' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.crossing_iff_cubic' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.exists_unique_aStar' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.four_atom_weights_valid' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.four_atom_phases_unit' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.four_atom_realization' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.annihilatorPoly_eval_wStar' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.annihilatorPoly_irreducible' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.wStar_irrational' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.trace_idempotent_eq_nat' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.matrix_projection_normalized_trace_ne_wStar' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target1.gaugedX_eq_gauge_ungaugedX' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.scalar_realization_le_aStar' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target1.scalar_realization_aStar_weight' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target2.PauliLaw.U_round1_unitary' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target2.PauliLaw.U_round2_unitary' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target2.PauliLaw.initBathState_isHermitian' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target2.PauliLaw.initBathState_trace' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target2.PauliLaw.layer3_gates_commute' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target2.PauliLaw.round1_exact_action' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target2.PauliLaw.round2_exact_action' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target2.PauliLaw.round2_channel_exact' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target3.K_ls_tp' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target3.channel_entry_witness' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target3.U_comparator_unitary' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target3.T_channel_eq_partialTrace_U_comparator' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target3.comparator_matches_populations_and_retained_coherences' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target3.comparator_transfer_and_leakage' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target3.energy_conservation_implies_gibbs_shift' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target3.variational_schatten1_bridge' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target3.ThermalOp.thermal_leakage_floor' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target3.ThermalOp.thermal_floor_degenerate' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target3.ThermalOp.leakage_eq_choi_leakage' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target3.ThermalOp.choi_leakage_floor' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target3.ThermalOp.choi_leakage_floor_degenerate' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target4.isIntegralOverZHalf_iff_leadingCoeff_pow_two' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target4.mahlerMeasure_pow_two_iff' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target5.four_unitary_finite_spectrum_coupling' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target5.mub_reconstruction' depends on axioms: [propext, Classical.choice, Quot.sound]
'FiniteQuantumResources.Target5.odd_prime_mub_projection_classification' depends on axioms: [propext,
 Classical.choice,
 Quot.sound]
'FiniteQuantumResources.Target5.displacedOddParity_feasible' depends on axioms: [propext, Classical.choice, Quot.sound]
```

---

## 5. Integrity Checklist

- **Zero `sorry` / `admit` / custom `axiom` / `native_decide`** across all `.lean` files.
- **Standard Mathlib definitions:** Matrices (`Matrix`), conjugate transpose (`Matrix.conjTranspose`), trace (`Matrix.trace`), Hermitian (`Matrix.IsHermitian`), polynomials (`Polynomial`), irreducibility (`Irreducible`), cyclotomic polynomials (`Polynomial.cyclotomic`), Galois theory (`IntermediateField`, `SplittingField`), `ZMod`, and `Irrational` are all standard Mathlib definitions.
- **No modifications to archived originals:** All work is strictly isolated under `lean_verification/` on local branch `lean-verification`.
