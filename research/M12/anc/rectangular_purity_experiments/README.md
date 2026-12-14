# Rectangular purity experiments

Inputs are uniform on the positive cells of an output-regular bipartite graph with m output rows and k=m² input columns. Each CSV line lists the output neighbours of one input, using zero-based labels. The column degree is d, the row degree is md and each positive mass equals 1/(kd).

## Contents and reproduction

The released CSVs are the frozen inputs. Raw floating solver output is in results.jsonl. Exact rational attained purities and strict integer positive-definiteness margins are in certificates.json. Each degree-three certificate contains the integer matrices A,K and scalar den. The density on supported cells is A/(den k d).

Run the following from this folder with NumPy and SciPy installed.

    OPENBLAS_NUM_THREADS=1 python verify.py

To regenerate the experiment in a fresh working copy, remove its output JSONL files or move them before starting. These scripts append one record per solved case.

    OPENBLAS_NUM_THREADS=1 python finite.py --set pair
    OPENBLAS_NUM_THREADS=1 python finite.py --set rich
    OPENBLAS_NUM_THREADS=1 python finite.py --set fano
    OPENBLAS_NUM_THREADS=1 python certify.py
    OPENBLAS_NUM_THREADS=1 python unitary_probe.py random
    OPENBLAS_NUM_THREADS=1 python unitary_probe.py twist
    OPENBLAS_NUM_THREADS=1 python verify.py

Inputs from random switches use one seeded NumPy Generator (seed 1771+100m+d). A cyclic d-regular table, independently relabelled for each of m copies, gives the initial graph. There are 80m² proposed column switches. The Fano twist uses independent row permutations of the seven listed lines in each of seven copies. The seed is fixed by the same formula. Node and edge labels are preserved in the CSVs. The degree-three tests address finite feasibility rather than a statistical population of random graphs.

## SDP

[PROVED] In supported-cell coordinates, the feasible real PSD cone obeys diag G=1. Each distinct input pair imposes a zero sum on its shared-row entries. Each additional output-pair constraint in the 'both' fibre likewise imposes a zero sum over shared columns. These affine constraint coordinate groups are disjoint, allowing exact orthogonal projection by group means. The cell-state density is G/(kd). Real feasible witnesses also belong to the complex problem.

[HEURISTIC] To seek high purity, solve successive linear SDPs with objective tr(CG), setting C to the latest repaired state. PSD- and affine-projection ADMM is implemented directly via SciPy dense symmetric eigensolves. For degree three the initial seed perturbs the best of 20 proper edge colorings. There are six linear searches, with 180 projection steps for the first five and 450 for the final one, stopping early when both primal and step Frobenius residuals are below 10⁻⁷. Degree-two controls use one 500-step maximum with the exact optimal witness as the objective. Each linear solve's stopping values, attained support objective, floating dual upper estimate, and diagonal repair shift are logged. The support-SDP dual addresses its linear objective only. No linear support-SDP upper estimate is used as a global upper for the convex purity maximization.

[PROVED] Certifying A uses the fixed denominator 2³⁶, an interior shift 2×10⁻⁶ before rounding, and exact correction of one integer entry in each disjoint constraint group. Independently generated K obeys exact strict diagonal dominance with positive diagonal for den A−KKᵀ. This integer certificate proves A positive definite. The verifier rechecks affine constraints and the exact rational purity via sum Aᵢⱼ²/(den k d)². Numerical eigenvalue signs play no role in accepting the bounds.

[PROVED] For every complex feasible cell state, write ρ for its environment covariance and G_i for input-normalized row effects with sum I. Each row contributes a positive environment matrix of norm at most 1/k. Therefore λ_max(ρ)≤m/k=1/m and tr ρ²≤1/m. This is the global upper bound used for the degree-three cases. The lower bounds from 'both' apply to 'input' too. The separate starting paths can give a stronger numerical witness in the smaller feasible set.

## Exact frustrated two-support controls

[PROVED] Let N_ih be the multiplicity of columns with support {i,h}. Set h_i equal to the number of neighbours whose multiplicity is odd. In each output row different support types must be mutually orthogonal. In one type with N columns the effects at the two ends are A and I−A, both with diagonal 1/2. Their eigenvalues are majorized by the vector of floor(N/2) ones, a half when N is odd, and zeros. Therefore each row's eigenvalues are majorized by f_i, made of m−h_i/2 ones, then h_i halves, then zeros. Ky Fan's inequality gives a common majorizer k⁻¹ sum_i f_i (all lists aligned). Every h_i is even because the total multiplicity in row i is 2m.

[PROVED] The majorizer is attained simultaneously with both marginals diagonal. Pair columns of each support type and use a two-column Hadamard block, allocating a separate one-eigenvalue environment label to its occurrence in each output row. The two columns' cross-output contributions cancel. Orient the graph of the remaining singleton columns by Euler circuits. At each vertex allocate the outgoing singletons to labels m−h_i/2+1 through m, the incoming singletons to m+1 through m+h_i/2. Each such column now has orthogonal output directions at its two ends. Rows share the same aligned label system. This constructs the majorizer and proves its optimality even among complex channels. Exact spectra, their denominator, and the optimum purity for all four controls appear in results.jsonl. The entropy is at most log₂(2m).

## Rank-floor probes

[HEURISTIC] At k=m² exact attainment of purity 1/m is equivalent to k orthonormal columns in an m-by-m output-environment grid with the prescribed column/output-cell squared norms. Alternating between the polar unitary factor and exact cell-norm rescaling tests this condition. The final operator norm residuals for one seeded complex start, after 3000 projections, appear in rank_floor_probes.jsonl. Nonzero residuals prove no nonattainment statement.

## Exact even-field cap construction

Run "OPENBLAS_NUM_THREADS=1 python even_cap.py". The program uses integer polynomial-basis field arithmetic. It enumerates all input incidences, environment labels and signs for q=2,4. It checks both marginal identities rectangle by rectangle, the number of cells of each label, the affine cap property, and the decomposition of all local overlapping-column triangles into unique second-row cliques (using translation symmetry in y). Result counts and purities are recorded in even_cap_results.json.

[PROVED] For q=4 the 262,144 incidences form 65,536 signed squares. There are 512 environment labels, each with 512 cells. Every local row graph has 23,040 edges and 107,520 triangles, all accounted for by the second-row cliques. The resulting spectrum is uniform on 512 labels. The cubic cancellation argument gives the global purity upper 1/512 in either fibre, attained by this construction. Its minimum entropy is exactly 9 bits. For q=2 the corresponding optimal purity is 1/16 and the minimum entropy is 4 bits.

## GF(4) Fourier controls and pair-codegree matched mixtures

Run "OPENBLAS_NUM_THREADS=1 python fourier_controls.py". The script uses integer arithmetic with the GF(4) field polynomial z²+z+1. It enumerates the complete scalar cubic dual, computes its signed character table, and checks all 16 projection identities and their sum. For the affine-line spectrum it uses an integer Walsh–Hadamard transform to obtain the full Fourier kernel on 16,384 coefficient differences. Translation by constant polynomials identifies the fibers for each output ordinate. The script checks idempotence and rank on one representative for each evaluation point, and checks invariance on every dual coefficient under every evaluation-direction translation.

[PROVED] The scalar cubic's 16 output projections of rank 16 give the uniform 16-label spectrum and purity 1/16 in both fibers. A single complete affine line of leading coefficients gives the uniform 64-label spectrum and purity 1/64 for 256 outputs and 16,384 inputs.

[PROVED] For each number of plane lines t=0,1,2,3,4, all 65,536 input columns of the mixture are enumerated. All five tables have 16 distinct leading coefficients, row degree 1,024 and column degree 4. Among unordered pairs of distinct output rows, 8,064 have codegree zero and 24,576 have codegree 16. They therefore share the exact rectangle count 2,949,120. The mixed-table enumeration verifies these structural data. The individual mixed-branch rank formulas in the JSON use the previously proved Fourier and cap constructions.
