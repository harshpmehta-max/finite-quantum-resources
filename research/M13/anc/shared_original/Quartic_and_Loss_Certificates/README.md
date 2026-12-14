# Quartic and projective-plane certificates

Run `python verify_all.py` with Python 3.10 or later and NumPy installed. The runner checks the complete JSON records. Only the direct two-marginal matrix check uses NumPy, solely for integer matrix products. The other checks use the Python standard library.

| Script | Quantity checked |
| --- | --- |
| quartic_cones.py | Signed overlap histograms, row eigenvalue multiplicities, output-character sums, and the noncube obstruction. The JSON records the number of checked slope pairs. All field parameters follow from the note, with explicit test samples of the larger fields. |
| direct_quartic.py | Builds the odd-degree two-marginal construction directly at field size eight. Checks each principal group's input Gram, every exceptional matching and the total output covariance using integer arithmetic. |
| quartic_fourier_rank.py | Enumerates fibres, prunes the associated graph, verifies signed circulations and optimizes the remaining exact Fourier probabilities in the translation-invariant model. |
| random_supports.py | Tests twisted quadratic row spectra and solves the singleton-avoidance and row-capacity subset problem exactly on seeded equipartition instances. |
| projective_loss.py | Checks small-loss cap vectors, excluded projection ranks, and all affine character multiplicities on five odd-square planes. |
| singer_modes.py | Builds finite Singer difference sets and records exact sign tests for a two-mode interpolation model. |

**[PROVED]** The Fourier rank records concern the specified translation-invariant group construction. The equipartition subset optima concern the two stated combinatorial constraints. All proofs concerning general lifts and growing field size are in the accompanying PDF. Different witnesses can optimize different objectives.
