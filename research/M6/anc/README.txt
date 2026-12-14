Reader entry points, from archive root. Python 3.13, NumPy 2.3.4, SciPy 1.16.3; keep Python assertions enabled. Set OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1. No solver or network is used on these paths.
python -B anc/charts/check_X02.py : 384 positive leading minors, 96 positive weighted blocks, four corrected charts; the score quotient is arithmetic conditional on its input endpoints. No Level-2 upper dual is supplied.
python -B anc/contacts/verify_seven.py --optimize : read the stored optimized Gram, test rank 746, exact coefficient repair and a strictly positive corrected floor. The option selects fixed data.
python -B anc/contacts/geometry.py : rational Hessian, one exceptional rank-one cut and modular jet/evaluation tests.
python -B anc/contacts/verify_algebraic.py : fourfold eight-contact case; dyadic interval and coefficient-repair checks.
python -B anc/contacts/cold_isolate.py : cold seven-contact case; interval isolation and Gram checks. Exact checks use rational or outward dyadic arithmetic; floating proposals require the subsequent bound.
The contact tables include coefficient, jet and Hessian data. Fixed-input commands for the separate Fourier families are given below. Public redistribution of inputs is subject to author confirmation. Build the single main .tex from the archive root with pdflatex, without shell escape, three passes.

Visibility checks: python-flint 0.9.0, SymPy, NumPy and SciPy; keep assertions enabled. Run with one BLAS thread.
python -B anc/rays/five/check_five.py : five-port endpoint six-atom equations and 65-word coefficient correction with corrected floor > 1/2000000.
python -B anc/rays/kl/check_pauli.py : full Gram and eight-edge projection each have their own weighted law, isolation and corrected scalar upper Gram. Positive floor > 1/2000000 on contact complement; the six-port Pauli tracial distance is zero throughout.
python -B anc/rays/closure_endpoint_check.py : 36 enclosure checks for the eight-atom equatorial law, two 31-row blocks and strictly positive corrected matrix on the kernel complement. Algebraic equalities use the derivation in the paper in addition to the interval tests. The half-diamond equatorial formula uses the separate minimax argument. These upper certificates are distinct from the unavailable four-chart upper dual in Example 9.1.
The separate proof used in Theorem 2.1 for preservation of two disjoint relative spectral laws is at rays/four-unitary-coupling.txt.

Additional fixed inputs for the results on pages containing Propositions 6.20, 6.29 and 6.30
Use Python 3.13, python-flint 0.9.0, NumPy, SciPy, SymPy, mpmath, and the scs Python module (an import in common definitions). Enable assertions. Use fresh extracted copies with one BLAS thread. The deformation checker writes its computed local box to that scratch copy. No fit, search or optimizer runs on the following verification paths.

python -B anc/quaternion-trial/trial37_peak0.py verify anc/quaternion-trial/trial37_peak0.json.gz
python -B anc/quaternion-common/attack2_verify.py verify anc/quaternion-common/attack2.json.gz
Each isolates the specified stationary point, checks the centered Hermitian Gram against its exact Cholesky data, and bounds the cyclic residual after imposing both unitary identities. The respective lower endpoints start 4.70341043596712343722572 and 4.58335759557189231444662. Each box has width 1e-23. The common-base corrected certificate margin is at least 79/10000000.

python -B anc/fourier-seeds/c6_verify_sweep.py
python -B anc/fourier-seeds/count_distinct.py
The first tests both lists including duplicate occurrences, from the integer Hermitian coefficients over 4096. The second compares the full ordered coefficient vectors. The sufficient word counts 5, 8, 24 occur for respectively 86, 17, 1 distinct objectives. The last also has a twenty-word bounded splitting.
python -B anc/fourier-seeds/c6_contacts.py
For each pair (n,k)=(1,8),(1,4),(3,10), replace n and k below by those integers:
python -B anc/fourier-seeds/c6_sharp.py n k --verify
python -B anc/fourier-seeds/c6_sharp.py n k --split --verify
python -B anc/fourier-deformed/c7_deform.py n k 1000 --replay
Require a positive corrected Gram reserve >1/2000000 and the seed/deformation contact checks described in the proof. The deformation checks six distinct nondegenerate contacts, common heights, all ten edge coefficients, a rank-20 jet and the interpolation minor for exclusion of additional contacts. The equality concerns each of three stated objectives.

Proposition 6.20 gives the centered correction in its proof (16, 80, 25).
In collision/, python -B c5_cert.py checks the 24-word boundary Gram and
twelve independent constraints on the optimal triangle. In finite-membership/
run python -B push_verify_primal.py (112 fixed tuples). In higher-membership/
run python -B c4_primal.py --verify, python -B c4_free.py --verify, and
python -B c4_frontier_primal.py --verify for the 18+6 matrix and 3+3
free-product tuples. These commands accept saved inputs with directed
arithmetic. All quoted commands for these cases require assertions enabled.

For the first three heights in Proposition 6.26, run
python -B closure_face_replay.py from three-objectives/. The fixed inputs
are closure_search.json, six truncation matrices, and the three corrected
contact Grams in closure_newfaces/. This entry point tests the stored
objects. The fourier-face bijection in Proposition 6.15 is an observable
Gram projection; it asserts no uniqueness of its moment extension.
