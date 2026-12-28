# Finite Quantum Resources

[![Code License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![Docs & Data: CC BY 4.0](https://img.shields.io/badge/Docs%20%26%20Data-CC%20BY%204.0-lightgrey.svg)](LICENSES/CC-BY-4.0.txt)
[![Zenodo Archive](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.25207380-007C83.svg)](https://doi.org/10.5281/zenodo.25207380)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](pyproject.toml)
[![Tests: Pytest](https://img.shields.io/badge/Tests-12%20passed-brightgreen.svg)](tests/)

**Harsh Paresh Mehta** · Independent Researcher, Sydney, Australia · [ORCID 0009-0002-6027-9982](https://orcid.org/0009-0002-6027-9982)

**Finite Quantum Resources** is an open-science mathematical benchmark hub and Python verification suite for designing, verifying, and sustaining quantum operations with finite auxiliary systems. It pairs three standalone theoretical manuscripts with exact rational, interval-arithmetic, and symbolic certificates—plus a 60-second CLI (`fqr`) for running every finite check and closed-form resource calculator locally.

---

## 60-Second Quickstart

Install the package locally (including optional `python-flint` for the 360-bit Arb interval Cholesky certificate) and run all deterministic verification checks across Papers I, II, and III:

```bash
pip install -e ".[flint]"
fqr verify --all
```

Captured output (Python 3.13, ~3 seconds total):

```text
+----------------------------------+---------+--------+---------+--------------------------------------------------------------------------------------------------+
| Check                            | Paper   | Status | Time(s) | Certificate / Summary                                                                            |
+----------------------------------+---------+--------+---------+--------------------------------------------------------------------------------------------------+
| paper1_finite_field_and_loss     | Paper 1 | PASS   | 0.164   | GF(4) affine TV=21/64, PG(2,4) r0=1/36, q=128 loss ranks=[128, 129, 16642]                       |
| paper2_396_call_five_port        | Paper 2 | PASS   | 0.150   | 396 calls: null<=0.045218 (<0.045218), power=0.97451065 (>0.97451064)                            |
| paper2_cap13_364448_certificate  | Paper 2 | PASS   | 0.228   | exact min=364,448 calls (364,447 excluded; 16-digit agreement=True)                              |
| paper2_equatorial_6port_cholesky | Paper 2 | PASS   | 0.541   | All 36 entries: explicit eight-atom law. Ordered bound r* < 7/8 < cos(pi/8). | Two 31-row blo... |
| paper2_weyl_m36_masks            | Paper 2 | PASS   | 0.845   | M36: 18 blocks, 16 masks, defect_rank=16, alt_rank=10                                            |
| paper3_pauli_comparator_betaswap | Paper 3 | PASS   | 1.031   | Pauli 4q/6-layer (10 fixtures, err<=4.2e-17); comparator leak=1/3; 24 beta-swap; CHSH=3          |
| paper3_thermal_floor_and_ladder  | Paper 3 | PASS   | 0.000   | qutrit floor=1/1764; R=2 ladder bounds: eps=1/10 [52, 1023], eps=1/20 [26215, 1048575], eps=1... |
+----------------------------------+---------+--------+---------+--------------------------------------------------------------------------------------------------+
Summary: 7/7 deterministic checks passed.
```

You can also run paper-specific checks or evaluate exact closed-form formulas directly from the CLI:

```bash
fqr verify --paper 2
fqr calc flat-bath --n 16 --s 2 --mode dephasing
fqr calc beta-swap --z 1/2 --s 7
fqr calc exchange --R 2 --eps 1/100
fqr calc loss-ranks --q 128
fqr calc norm-cap --q 128
fqr calc thermal-floor --x 1
pytest
```

---

## Standalone Manuscripts & Reader's Guide

| Manuscript | Focus & Target Venue | Headline Theorems & Benchmarks | Standalone PDF | Preprint DOI |
| --- | --- | --- | --- | --- |
| **Designing Quantum Processes with Finite Sources** | Channel synthesis, incidence geometry, stationary flows, erasure models (*Phys. Rev. A* target) | $E^{\ast}(n)=E_u^{\ast}(n)=\frac{1}{2}\log_2 n+O(1)$; rank $n-1$; cap vs. plane ranks $q^5/2$ vs. $q^4$; noisy floor $\eta_q$; $\mathrm{PG}(2,q)$ loss ranks $(q, q+1, n+q+1)$ | [PDF](submissions/zenodo_osf_v2/Paper_I_Construct.pdf) | `[VERIFY: Zenodo/OSF DOI]` |
| **What Quantum Observations Establish about a Finite Implementation** | Flat-bath calibration, unitary correlations, minimax distance, finite-shot tests (*Quantum Sci. Technol.* target) | Flat-bath floor $(1-s^2/R)_+$; 4-unitary coupling & 8-overlap threshold; 6-port equatorial floor $(3-\sqrt{6})/6$ (360-bit Cholesky); **396-call** & exact **364,448-call** tests; odd-prime MUB rank $(p-1)/2$ | [PDF](submissions/zenodo_osf_v2/Paper_II_Verify.pdf) | `[VERIFY: Zenodo/OSF DOI]` |
| **The Cost of Reusing Finite Quantum Resources** | Repeated-use memory, 2D locality, Clifford+T eigenprograms, catalytic return, finite Gibbs baths (*Commun. Math. Phys.* target) | Sharp fixed-error threshold $0<\epsilon<1/2$; 2D local excess $e^{-\Theta(d^2)}$; 4-qubit 6-layer Pauli circuit; Mahler-measure $2^k$ eigenprograms; $\eta=1/9$ vs. $1/2$; qutrit floor $\ge 1/1764$; $\ln s_{\rm thermal}(\epsilon)=(\ln R)/\epsilon+O_R(\ln(1/\epsilon))$ | [PDF](submissions/zenodo_osf_v2/Paper_III_Sustain.pdf) | `[VERIFY: Zenodo/OSF DOI]` |
| **Finite Resources in Quantum Processing: What Can Be Built, Verified, and Reused?** | Public Reader's Guide & 55-family research map (GitHub / Zenodo v2.0 / OSF — not a journal submission) | Twelve scientific messages, five concrete comparisons, shared resource glossary, practical routing table, and complete 55-family / 457-entry archive map | [PDF](submissions/zenodo_osf_v2/Master_Scientific_Overview.pdf) | [10.5281/zenodo.25207380](https://doi.org/10.5281/zenodo.25207380) |

---

## Who Can Use This? (Practical Routing Table)

Adapted from Section 5 of the *Master Scientific Overview*, each row maps a practitioner role to a concrete mathematical specification and runnable benchmark:

| User & Task | Construction or Protocol | Available Result & Implementation Requirement | CLI Command |
| --- | --- | --- | --- |
| **Small-system experimentalist** | 5-level, 396-call resource test | Basis inputs & readout; false exclusion < 4.5218%, power > 97.451%. Requires stationary channel, fresh flat-bath alternatives, calibrated SPAM. | `fqr verify --paper 2` |
| **Circuit / chip designer** | Two adaptive Pauli calls on $S-B_0-T_1-T_2$ | Explicit initial bath state & 7 two-qubit gates in 6 matching layers (no intermediate measurement); compile continuous gates to native set. | `fqr verify --paper 3` |
| **Network experimentalist** | 8-edge overlap witness with retention rule | Fixed 6-Pauli graph separates phase mixtures; record per-edge retention and apply sufficient disk threshold $p > (h+K_H)/(S+K_H)$. | `fqr calc retention ...` |
| **Thermal researcher** | Qutrit coherence-transfer witness & qubit beta-swap | Tests bath-dimension-independent floor $1/1764$ and exact beta-swap curve $e_s=(1-z)z^{s-1}/(1-z^s)$ under strict energy conservation. | `fqr calc beta-swap ...` |
| **Compiler developer** | Row factors, finite-field constructions & stationary transport | Generate valid channels with explicit marginals and error budgets; compare against exact rank & entropy benchmarks. | `fqr calc norm-cap --q 128` |
| **Verification developer** | Flat-bath curves, 6-port equatorial dual, MUB & moment fixtures | Exact optima and deliberately insufficient moment summaries test what a numerical solver's output actually certifies. | `fqr calc flat-bath ...` |
| **Architecture researcher** | Reuse, locality, fresh-supply & Gibbs-bath calculators | Compare workloads under one process-error convention; count initialization, retained registers, reset supply, and access restrictions separately. | `fqr calc exchange --R 2 --eps 1/100` |

---

## Repository Directory Guide

```text
finite-quantum-resources/
├── pyproject.toml               # Installable Python package (fqr CLI)
├── src/fqr/                     # CLI, deterministic verification runners, closed-form calculators
├── tests/                       # Pytest unit & integration suite (12 tests)
├── verification/                # Original standalone verification & figure-generation scripts
├── submissions/                 # Standalone v2.0 preprint PDFs, figures, and LaTeX sources
├── papers/                      # Editable v2.0 LaTeX sources (papers/source/) & compiled PDFs
├── lean_verification/           # Lean 4 formal verification package (43 theorems, 0 sorry)
├── compendium/                  # Complete Mathematical Compendium & 13 supporting source volumes
├── catalogue/                   # Full 457-entry / 456-distinct-record / 55-family research register
├── research/                    # Complete archival source mathematics and native inputs
└── reproduction/                # Saved execution logs, script hashes, and runtime environment reports
```

*Note on archival preservation:* All original archival paths (`verification/`, `research/`, `catalogue/`, `compendium/`, `scripts/`, `reproduction/`, `lean_verification/`) remain completely intact and backwards-compatible. You can still run `python scripts/run_checks.py --profile full` directly.

---

## Citation & Licensing

- **Cite this repository:** Click GitHub's **"Cite this repository"** button (powered by [CITATION.cff](CITATION.cff)) or cite the Zenodo archive `doi:10.5281/zenodo.25207380` alongside the relevant standalone manuscript.
- **Licenses:** Original source code is licensed under the **MIT License** ([LICENSE](LICENSE)). Original manuscripts, documentation, and research data are licensed under **CC BY 4.0** ([LICENSES/CC-BY-4.0.txt](LICENSES/CC-BY-4.0.txt)).
