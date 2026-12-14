# Reproducing the selected finite calculations

The analytic statements and assumptions are printed in the papers. These scripts check specified finite constructions, probability bounds and certificates; they are not an automated proof of the entire programme.

## Added in manuscript revision 1.1

```bash
python verification/verify_396.py
python verification/verify_revision_examples.py
python verification/equatorial/closure_endpoint_check.py
```

The first command uses Python's exact fractions and outward square-root bounds to check the five-port test. It also checks the support and marking of the explicit four-state flat-bath target. The second uses NumPy for the ten Pauli process fixtures and exact SymPy/Fraction arithmetic for the signed-permutation, beta-swap and shell-table checks. Both write JSON records next to their scripts.

The equatorial command requires python-flint. It reconstructs the eight-atom law, the two 31-row word lists, their integer symmetry-coordinate assembly, the projected dual matrices, and the strict positivity margin using 360-bit Arb ball arithmetic. It uses no optimization solver, fitted matrix file, external research directory or network connection. A successful run prints two acceptance lines. The provided `equatorial_results.json` records this release's execution.

Install the Python dependencies from `requirements.txt` in an environment of your choice. The checked implementation used Python 3.12 and python-flint 0.9.0. Ordinary floating-point fixture residuals and rigorous interval acceptance are identified separately.

## Further selected checks

```bash
python verification/verify_cap13.py
python verification/verify_finite_constructions.py
python verification/verify_m36_masks.py
```

These accompany the exact cap-thirteen sample result, the finite GF(4) affine/projective-plane examples and the structural Weyl-mask construction. The research-package build reran all six selected checks successfully; current execution logs, script hashes and runtime versions are in `reproduction/reports/full/`. Earlier saved JSON outputs are retained separately as reference material. The Weyl-mask check validates the finite mask identities and ranks, not the whole asymptotic theorem.

## Figures

```bash
python verification/make_figures.py
```

This produces seven vector PDF figures from the displayed equations and finite graph/circuit data. The local-depth envelope is deliberately schematic and has no calibrated constants. The retention curve uses the stated conservative witness bound, not an inferred optimal attack. These are deterministic mathematical diagrams, not generated experimental data.

## Failure behaviour and scope

The checks stop on failed assertions; a missing dependency is not classified as a mathematical counterexample. Successful finite checks are evidence for their stated inputs. They do not establish arbitrary-horizon circuit reuse, platform-native performance, a universal compiler, all historical certificates, or proof of conditional statements retained in the catalogue.
