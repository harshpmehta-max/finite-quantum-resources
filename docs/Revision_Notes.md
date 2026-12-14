# Scientific revision 1.1

## What changed

The revision keeps the four-document architecture. It adds concrete capabilities and worked examples while retaining short main texts and integrated proof appendices. The explanatory heading is **Scientific implications**, with more specific headings such as **Design consequences**, **Control design** and **Experiment and verification uses** where appropriate. “Why this matters” is not used.

The shared premise is that the finite auxiliary system belongs in the operation's specification. Its initial state, interactions, return obligations and conservation constraints determine the available constructions and tests. This states the positive scientific contribution without an unsupported generalization that existing quantum engineering relies on brute force.

## Decisions on the eight proposed additions

| Proposed addition | Treatment in this release | Scientific consequence and scope |
| --- | --- | --- |
| Full-Bohr Landau–Streater floor and signed-permutation comparator | Added to Sustain, main section 6 and its thermal appendix; described in the overview. | A larger Gibbs bath cannot remove the stated coherent mismatch. The constant 1/1764 is a dimension-independent lower bound at zero system Hamiltonian, not an optimized error value or a universal all-temperature constant. The appendix gives the temperature-dependent expression. |
| 396-call five-port resource test | Added to Verify, section 6 and its statistical appendix; added to the overview's practical table. | Basis observations exclude a normalized flat bath of dimension at most two under independent stationary trials. An explicit supported four-state flat-bath target is supplied. The sufficient budget is not asserted optimal, and arbitrary mixed two-state baths are a different model. |
| Exact six-port equatorial distance and separate qubit-bath Schur separation | The exact equatorial curve, attaining phase mixture and full certificate specification are added to Verify. The separate icosahedral Schur-separation benchmark remains in the catalogue. | One worked benchmark now connects a correlation inequality to an attained operational distance. The newly executed certificate applies to this equatorial construction; it does not close every M6 computational item. |
| Two adaptive Pauli uses in six matching layers | Added to Sustain with the full initialization, seven gates, schedule figure and local proof; added to the overview. | A finite four-qubit circuit provides a direct simulation and compilation benchmark. Continuous two-qubit unitaries are elementary in this model. The result covers two calls; no arbitrary-horizon continuation or native hardware gate count is inferred. |
| Finite thermal spans and common-shell CHSH test | The common-shell factorization, inequality and eight-height comparison table are included. The separate 5E/6E span optimizations remain in the catalogue. | Multi-round records can pass separate scalar checks yet fail a common physical-shell condition. The CHSH value of 3 belongs to the excluded comparison table. The finite-span examples require their full multiplicity/construction and optimality arguments; they are not presented as already demonstrated small hardware experiments. |
| Universal stationary simplex and simultaneous orthogonalization | Added to Construct, section 6 and Appendix F, including fractional cloning and finite-size comparison dependencies. | The stationary discussion extends from the one-spike illustration to every full-support finite prior. The profile uses finite rectangular optimization values; the paper does not pretend those values all have a known closed formula. The second marginal costs less than two entropy bits in the stated thin-rectangle regime. |
| W22 nearest-unitary comparison and exact qutrit bridge crossing | Retained in the catalogue; not added as another main-text branch. | Both remain visible capabilities. They would require additional model and optimality development distinct from the selected compression, stationary-prior and loss narrative. Their placement is a scope decision, not a judgment that the results are weak or conditional. |
| Three-regime identical-table thermal hierarchy and exact beta-swap | The beta-swap profile and complete short proof are added to Sustain. The larger identical-table hierarchy remains indexed in the catalogue. | The exact qubit curve gives a small thermal calibration example alongside the much larger balanced-exchange requirement. This comparison uses different specified targets; it is not substituted for the separate stronger identical-table theorem. |

The specialist K3/certificate-rank material, conditional Fourier–Airy branches, incomplete active-algebra reductions, general compiler hypothesis and larger numerical families remain documented individually. Their inherited conditions are unchanged. Inclusion in the catalogue is not a claim that every historical proof has been reconstructed or revalidated.

## Editorial and visual changes

- Removed broken stripped citations and internal report tags from Construct; replaced recovery-style attribution with direct mathematical prose.
- Corrected clipping in the loss-architecture figure and annotated the stationary-profile peak and uniform limit. The finite uniform prior occurs at the stated finite-dimensional parameter, not exactly at the asymptotic endpoint.
- Merged the duplicate Watrous bibliography entry and replaced bare script paths in reader-facing prose with accompanying-script descriptions.
- Added the seven/eight-overlap graph comparison and a sufficient retention curve. The displayed witness's conservative loss requirement is identified; the curve is not an optimal adversarial masking threshold.
- Added the finite Pauli circuit schedule and the return/depth comparison. The depth envelopes are explicitly schematic rather than calibrated numerical resource estimates.
- Harmonized matching depth as d, retained D for the thermal excited-band degeneracy, and used separate symbols for the local program/bath dimensions. The irreversibility and unrestricted-rate notation is consistent across the main text and proofs.
- Added the shared resource/error table and practical decision table. Moved inventory bookkeeping away from the overview's opening argument.
- Grouped model restrictions where useful, while retaining qualifications that are part of an individual theorem's statement.
- Added a substantive AI-use record and author-preparation materials. No funding, competing-interest declaration, public DOI, human verification history or reviewer-AI consent was invented.

## Newly executed checks

The 396-call test uses exact rational binomial probabilities and rational bounds on square roots. Its worst null upper bound is approximately 0.04521778672553761; its supported-target power is approximately 0.9745106461207186. The explicit permutation-mixture target has the required support and marked probability.

The equatorial calculation reconstructs the eight-atom law and both 31-row certificate blocks using the stated symmetry generators and deterministic word indexing. At 360-bit interval precision the contact identities enclose zero and both projected dual blocks satisfy the stated strict positivity margin. This acceptance was reproduced from the packaged verifier without a numerical optimizer or private numerical payload.

The two-call Pauli process was compared with the product-channel Choi matrix for ten explicit probability fixtures, including all four deterministic channels and zero-row endpoints. The largest entry discrepancy was below 5e-17 in floating-point arithmetic. This is a finite implementation check; the paper contains the analytic all-probability adaptive argument.

The signed-permutation comparator was checked with exact rational/surd matrices: its six-dimensional joint operation is unitary; populations and retained coherences match the target; the transferred coherences differ; and its target-support leakage is exactly one third. Twenty-four rational beta-swap ladder fixtures reproduce the stated column errors and coherence destruction. The eight-height conditional table has exact average CHSH score three and respects its stated height bookkeeping.

The earlier cap-thirteen, finite-field and Weyl-mask outputs remain part of the package. They are identified as earlier executed checks, rather than reported as fresh reruns. Document builds resolve local references; rendered main pages and selected appendix pages were inspected for layout.

## Publication preparation

The official-policy review is separate from the scientific argument. The current PDFs are neutral drafts, with proofs inside the manuscript, not a claim that every venue's template and declaration requirements are already satisfied. The guide records Quantum's open-source recommendation, TIT's format-specific limits, the current npj article-type guidance, and the appropriate disclosure locations. Four draft Popular Summaries and an author information sheet are supplied.

No journal submission, repository publication or DOI deposit was made. The four revised PDFs and editable package are complete for this revision; author-specific submission facts remain to be supplied when a venue is chosen.
