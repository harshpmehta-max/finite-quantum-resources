# Cycle 5 finite certificates

Run **python verify_all.py** in this directory with Python 3 and NumPy installed. The verifier compares each script with its paired JSON output. Only the random Singer eigenvalue computation and displayed logarithms use a numerical tolerance.

* **c5_inc_checks** enumerates the binary critical supports, verifies their exact marginal sums with integer signs, and packs disjoint three-by-three squares at orders five and seven.
* **c5_crosscheck** verifies the modified difference-set incidence, the local weighing matrix, all column supports at order sixteen, and the rational probabilistic bounds for the mask construction.
* **local_relaxation** evaluates secondary-row assignments for the one-row and two-row-batch relaxations, including the global input Rayleigh quotient.
* **affine_loss** searches scalar affine frequency sets at odd prime orders, then checks every line occupancy and computes feasibility, rank and projection defect with rational arithmetic. The output includes the frequency sets.
* **c5_loss_checks** constructs and verifies Singer difference sets, then tests pair minors and full line eigenvalues under seeded frequency selection.

[HEURISTIC] Greedy packing, affine-set search and the sampled random losses are finite diagnostics. The analytical probability and asymptotic statements are proved separately in the accompanying proof note. The archive includes its Markdown source as proof_note.md.
