# Which constraints can bound the trace-tail area?

[PROVED] At the critical degree a tuple of input-feasible row Grams consists of \(m=q^2\) positive matrices \(A_i\) on \(k=q^4\) column labels. Each is supported on the \(D=q^3\) inputs incident with its row, has unit diagonal there, and \(\sum_i A_i=qI_k\). Write \(T_A(z)=\sum_i\operatorname{tr}(A_i\mathbf1_{[z,\infty)}(A_i))/(mD)\). For \(0\le A_i\le qI\), its area is exactly \(\sum_i\operatorname{tr}(A_i\log_q^+ A_i)/(mD)\), by scalar integration on each eigenvalue. The supplied trace-tail theorem gives \(e_{\rm unr}(Q)=(3-\mathcal A(Q))\log_2q+O(\log\log q)\) for the maximum over feasible tuples. Thus a lower bound beyond the known exponent needs an upper bound on a maximum, while a uniform saving from the upper exponent needs an existence construction for each support.

## A barrier for one-row and bounded-group spectral tests

[PROVED] On every critical support consider the one-row relaxation which retains positivity, the diagonal, the cap \(A_i\le qI\), and the exact zero at every pair of inputs meeting only at \(i\). Even with all these constraints, there is a tuple with integrated area at least \(1-\log_q 2\). No estimate valid throughout this relaxation, including an estimate involving the full row eigenvalue lists, can certify an area below \(1/2\) on any critical family as \(q\) grows.

[PROVED] In row \(i\), assign each incident input to any other row it meets. Partition each assigned list into pieces of size at most \(q\), using consecutive blocks of size \(q\) and at most one remainder. Set \(A_i\) to an all-ones matrix within each piece and zero between pieces. Each nonzero pair has a shared secondary row. Every piece has rank one and norm at most \(q\), and there are at most \(D/q+m-1\le2q^2\) pieces. Their eigenvalues sum to \(D\). For any such row of rank \(s\), convexity gives \(D^{-1}\operatorname{tr}(A_i\log_q^+ A_i)\ge\log_q(D/s)\). The construction has high area regardless of the arrangement of the incidences. Its pair phases across different rows need not cancel.

[PROVED] More generally, fix any partition of the output rows into batches of size at most \(b<q\). Retain the full partial contraction \(\sum_{i\in C}A_i\le qI\) in every batch \(C\) and enforce exact input-pair cancellation whenever all rows shared by a pair belong to a single batch. Choose the secondary row outside the current batch and use pieces of size at most \(s=\lfloor q/b\rfloor\). All entries of any internally constrained pair then vanish. Each batch sum has norm at most \(bs\le q\). Each row has rank at most \(D/s+m-1\), giving area at least \(\log_q[D/(D/s+m-1)]\). Consequently \(b=q^{o(1)}\) still allows area \(1-o(1)\) in this relaxation. This proves a barrier for lower-bound certificates that release cancellation across the chosen batches. Kraus-amplitude grouping, treated separately below, is a restriction on actual lifts.

[PROVED] The diagonal tuple \(A_i=I_{\mathrm{supp}(i)}\) is globally feasible and has zero area on every support. Hence pointwise positive area for every lift is false. This leaves open a uniform positive lower bound at the maximizing tuple.

[PROVED] The failed global constraint is quantitatively visible. For the single-row construction, the all-ones input Rayleigh quotient of \(\sum_i A_i\) is at least \(q^2/2\), versus the required \(q\). Indeed each row contributes the sum of its squared piece sizes divided by \(k\), at least \(D^2/(2q^2 k)\). More generally, a feasible tuple whose row entries are simultaneously real nonnegative in a common diagonal input gauge must have all off-diagonals zero. Thus dropping the phases can reverse what the area test reports.

# A uniform finite saving in the trace-tail test

[PROVED] Every critical-degree biregular support admits a tuple with
\[
 \int_0^1T_A(q^t)dt\ \ge\ (1-O(q^{-1/3}))\log_q3.
\]
In particular in both fibres its optimum entropy is at most \(\log_2(D/3)+O(q^{-1/3}\log q)\). This gives a constant asymptotic entropy saving from the universal bounded-size subgraph construction. Its area lower bound tends to zero.

[PROVED] Greedily delete edge-disjoint copies of \(K_{3,3}\) until the residual graph is \(K_{3,3}\)-free. If the residual has \(N\) cells, then \(\sum_j\binom{d_j'}3\le2\binom m3\) by counting triples of rows. Convexity therefore gives \(N\le2k+C m k^{2/3}=O(q^{14/3})\). The residual fraction \(\xi=N/(mD)\) is \(O(q^{-1/3})\). Use a single order-three Fourier matrix on each deleted copy, scaled for the specified cell weights, and a fresh label on each residual cell. Both marginals are diagonal. Each row Gram has eigenvalues three (one per copy touching that row) and one (one per residual cell). Thus a trace fraction \(1-\xi\) has eigenvalue three, giving the integral estimate for \(q\ge3\).

[PROVED] For the sharp entropy bound, align the sorted row eigenvectors. On the first \(b=\lceil D/3\rceil\) spectral positions all the weight of the eigenvalue-three modes is captured, hence all but at most \(\xi\) total weight. Impose also the second marginal by separately placing these first \(b\) positions and the remaining \(D-b\) into spaces of their respective size plus \(m-1\), using the Cycle 3 row-mode construction. All original Grams are preserved. Pinching by these two spaces costs no more than the binary mixing bound plus the logarithms of their dimensions, weighted by their masses. Since \(m/D=1/q\), this is \(\log_2(D/3)+O(1/q+h_2(\xi)+\xi)\). At the other extreme the identity row Grams are feasible on every support and have integral zero. Thus pointwise positivity for *every* tuple is false, while positivity bounded away from zero at the maximizing tuple is open.

[PROVED] The full scalar cubic evaluation code over any \(q>3\) has no two distinct inputs on four distinct common rows, since two different cubics agree at most three times. Thus no \(K_{4,4}\) packing theorem on all supports of the specified degrees is possible. This obstruction concerns guaranteed balanced bicliques; it leaves nonlocal Gram constructions available.

# Rank bound from shared row triples

[PROVED] Every critical support has rank at most
\[
D/3+O(q^2(\ln q)^2)
\]
in both fibres. In particular both entropy minima are at most \(\log_2(D/3)+O((\ln q)^2/q)\). All bases in the construction may be chosen complex.

[PROVED] Let \(m=q^2,k=q^4,D=q^3\). In each input neighborhood discard a uniform independent set of \(q\bmod 3\) elements, so that the remaining family has size \(N\) divisible by three. For each fixed row its discard count is binomial of mean at most \(2D/q\); Chernoff and a union bound make the largest discard count \(O(q^2)\) simultaneously. Fix such discards. On the set of all \(m\) rows, independently sample \(T=\lceil 8\log_2 q\rceil\) binomial 3-uniform hypergraphs, of density \(p_0=C\ln q/q^2\) for a sufficiently large absolute constant. The Johansson–Kahn–Vu theorem for Shamir's problem gives, on each fixed input's \(N\)-set, probability at least one half of a perfect matching in each library, since \(N=q-O(1)\). One may alternatively take \(p_0=(\ln q)^2/q^2\) using only the diverging-ratio threshold statement; this costs an additional logarithm. The uniform constant claim follows directly from the proved \(m_i\ge K n\log n\) edge criterion for the uniform hypergraph model and binomial concentration. Thus the probability that any of the \(k=q^4\) inputs fails in all libraries is at most \(q^42^{-T}\). Also, the count of library triples touching any one row is at most \(O(Tp_0 m^2)=O(q^2(\ln q)^2)\) with high probability by Chernoff. Fix such libraries and a perfect matching for every retained input.

[PROVED] For each fixed library triple, group into threes all columns assigned that triple. Each group is an edge-disjoint \(K_{3,3}\); at most two unmatched cell incidences per row remain for that triple. Hence the entire residual degree of each row is \(r_i=O(q^2(\ln q)^2)\). Take the order-three Fourier phases on every square and singleton labels on the residue. Each row Gram is a direct sum of rank-one three-by-three blocks and singletons: its rank is \((D-r_i)/3+r_i\). Sum-input feasibility follows from cancellation of each Fourier square's off-diagonals. Independently align row amplitudes in a common environment of the maximum row rank; then the Cycle 3 two-marginal rank bound adds at most \(m-1\). These errors give the asserted entropy upper bound and construct a tuple of integrated area at least \((1-O((\ln q)^2/q))\log_q3\).

[PROVED] The matching theorem is due to [Johansson, Kahn and Vu, *Factors in random graphs*, Corollary 2.6](https://arxiv.org/abs/0803.3406).

# Exact finite classification for the entire binary critical slice

[PROVED] At \(q=2\), all uniform critical supports are described by the multiplicities \((a,b,c)\) of the three different opposite-edge pairs of the complete graph on four rows, with \(a+b+c=8\). Indeed the four row sum equations force equal multiplicities for opposite edges. Each column is one edge. For each row all unit-diagonal Grams are block diagonal by incident edge, since columns on different edges incident to this row share only this row. For an edge of multiplicity \(N\), its two incident Gram blocks sum to \(2I_N\), with individual trace \(N\). Its sharp majorizing vector has \(\lfloor N/2\rfloor\) eigenvalues equal to two and one eigenvalue one when \(N\) is odd. Both ends realize this spectrum through two-by-two real Hadamards and any leftover singleton. Pairwise block majorization gives a common row majorizer. Align all eigenvalue-two modes across the four rows into identical early positions, with each row's different doublets assigned different such positions. As the row modes on the two sides of a Hadamard square are orthogonal as column vectors, such choices produce zero contribution to the second marginal between distinct rows. When precisely two of \(a,b,c\) are odd, their four leftover edges form a four-cycle. Orient the cycle. Assign its singleton modes in each row one of the two final positions according to whether the incident edge is incoming or outgoing. Then the two ends of each edge occupy different environmental positions and give zero off-diagonal output contribution. This realizes the common row majorizer with both marginals.

[PROVED] In increasing case order (all even, then two odd) the exact optimum environment spectra are \((1/4,1/4,1/4,1/4)\) and \((1/4,1/4,1/4,1/8,1/8)\). The exact minimum entropies are \(2,9/4\) bits; maximum purities \(1/4,7/32\); minimum ranks \(4,5\); maximum tail areas \(1,3/4\). For the last quantity \(x\mapsto x\max(\ln x,0)\) is convex and each row majorization is attained. For the iid ensemble, eight independent draws from the three perfect matchings give multinomial counts \(a,b,c\). By the parity Fourier filter the all-even case has probability \((3^8+3)/(4\cdot3^8)=1641/6561\) and the remaining case has probability \(4920/6561\).

# Cancellation width on random equipartitions

[PROVED] Let a support be obtained from \(q^3\) independent uniform equipartitions of \(q^2\) rows into \(q\) sets of size \(q\). For a deterministic integer \(R\ge1\) of at most polynomial size, with probability tending to one *simultaneously for every Kraus representation* partitioned into groups of at most \(R\) amplitudes with diagonal summed effect in each group, each individual amplitude has at most \(Cq^2 R^3(\ln q)^4\) nonzero cells. Entries and cell deletions within each group are arbitrary. Consequently
\[
 \|J\|\le C R^3(\ln q)^4/q^3,\qquad S(J)\ge3\log_2 q-3\log_2 R-O(\log\log q).
\]
The corresponding rank lower bound is the reciprocal norm bound. In particular any fixed saving \(\epsilon\log_2 q\) requires group width at least \(c q^{\epsilon/3}/(\ln q)^{4/3}\) with high probability, by taking that threshold as a deterministic \(R\). For a saving expressed as \(\epsilon\log_2 k\), replace \(\epsilon\) by \(4\epsilon\). Subpolynomially growing group sizes still have coefficient \(3/4\).

[PROVED] We use a sparse-basis version of the minrank zero-pattern argument, specialized here to positive Gram matrices. Among any given \(t\) unit vectors in \(\mathbb C^s\), take a nonempty sublist maximizing the ratio of cardinality to rank. Denote its size, rank and number of nonzero Gram entries by \(u,l,e\). Then \(l/u\le s/t\), and every \(j\)-subset has rank at least \(jl/u\). Sort the vectors by the numbers of nonzeros in their Gram columns and find a basis greedily in that order. At every prefix of length \(j\) the greedy basis contains at least \(jl/u\) vectors, so summation by parts bounds the number of nonzero entries in its \(l\) Gram columns by \(le/u\). Let \(I\) be the basis indices and \(C_0=G[:,I]\). Since \(G\) is a positive Gram, \(G=C_0 G[I,I]^{-1}C_0^*\). Also \(e\ge u^2/l\), by the trace, rank, and unit diagonal.

[PROVED] For specified \(u,l,e\) the possible Gram patterns of these selected sublists number at most \(\exp[O((le/u)\ln q)]\) when \(u\le q^4\). Choosing \(I\) and the at most \(le/u\) locations of the nonzeros in \(C_0\) costs this much, since \(le/u\ge u\ge l\). Multiplying the reconstruction by the nonzero determinant of \(G[I,I]\) gives entries polynomial of degree at most \(l+1\) in the underlying real variables. Their squared absolute values use degree at most \(2(l+1)\). There are at most \(2le/u\) variables. For \(M\) polynomials of degree at most \(g\) in \(b\) variables the count of nonzero patterns is bounded by \(\binom{b+gM}{b}\): the products of the polynomials indexed by each realized nonzero set have a triangular evaluation matrix on witnesses sorted by cardinality. They are therefore linearly independent within the space of degree at most \(gM\). Taking \(M\le u^2\) finishes the count. This is the positive-semidefinite sparse-basis pattern method of the random-graph minrank literature; the petal constraints below use a different probability model. [Alon et al., *The Minrank of Random Graphs over Arbitrary Fields*, Lemmas 2.2–2.4](https://web.math.princeton.edu/~nalon/PDFS/minrank8.pdf)

[PROVED] In a group, regard each column as a vector in \(\mathbb C^{q^2}\otimes\mathbb C^R\), pairwise orthogonal across inputs. For a set \(C\) of \(p\) rows write \(\mathcal F_C\) for the input columns whose original supports contain \(C\) and whose group vector restricted to \(C\) is nonzero. At \(p=4\), with high probability every raw core belongs to at most \(B_4=O(\ln q)\) columns by a binomial tail (its mean is bounded); this argument is deterministic conditional on the support. If all \((p+1)\)-core counts are at most \(B\), then within \(\mathcal F_C\) each residual row in the *original* supports has multiplicity at most \(B\), because a nonzero restriction to \(C\) remains nonzero after adjoining a row.

[PROVED] Fix a core \(C\) of size \(1\le p\le3\). Suppose its family has at least \(t=\lceil C_1 sB\ln q\rceil\) columns, \(s=pR\). Apply the preceding extraction to their unit normalized restrictions in \(\mathbb C^s\); the ratio \(l/u\le (C_1 B\ln q)^{-1}\) is small. Only the resulting \(u\) labels need to be union bounded, along with their possible pattern, core, and cut. Distinct labels from one packet cannot both contain \(C\). There are \(\Omega(e)\) nonzero off-diagonal unordered pairs because \(e\ge u^2/l\gg u\). Choose a cut of the sublist carrying at least half these edges. For every such pair orthogonality of the whole columns requires the two original residual supports outside \(C\) to meet.

[PROVED] Condition on all \(u\) listed columns containing \(C\). Their original residual supports are independent uniform \((q-p)\)-subsets of \(q^2-p\) rows. Expose the first cut side and require its residual degrees at most \(B\). For any fixed fresh vertex with \(d_v\) prescribed neighbors across the cut, a Bernoulli sample of density \((q-p)/(q^2-p)\) misses each prescribed residual with probability bounded below by an absolute constant. Each coordinate is read at most \(B\) times, so product-space generalized Hölder bounds probability of hitting all these residuals by \(\exp(-c d_v/B)\). This inequality follows by integrating one coordinate at a time, applying Hölder of exponent \(B\) and filling unused factors with ones. Conditioning the sample size to be exactly \(q-p\) costs at most \(C\sqrt q\) by the binomial probability at its mean. The fresh vertices are independent, hence the cut requirements cost \(\exp[O(u\ln q)-c'e/B]\). The unconditional probability only decreases on including the event that the listed columns contain \(C\); we have avoided conditioning on any global higher-core good event.

[PROVED] The choices of \(u,l,e\), the core, its \(u\) selected labels, and the cut cost at most \(\exp[O(u\ln q)]\), and the sparse-basis pattern enumeration costs \(\exp[O(el\ln q/u)]\). As \(u\le el/u\), all these terms together are dominated by \(\exp[c'e/(2B)]\) for sufficiently large \(C_1\). The remaining probability tends to zero even after summing the parameters: \(e/B\ge u^2/(lB)\ge C_1u\ln q\). This excludes every violating family on the higher-core good event, with probability tending to one. If the chosen threshold exceeds the total number of available labels the estimate is automatic.

[PROVED] The induction gives \(B_p=C_1(pR)B_{p+1}\ln q\), whence \(B_1=O(R^3(\ln q)^4)\). Summing over the singleton cores bounds the packet's number of occupied cells by \(q^2 B_1\). For any unit cell vector \(z\), Cauchy applied to each Kraus amplitude and then summed gives \(\langle z,Jz\rangle\le q^2 B_1\sum_c |z_c|^2 J_{cc}\le B_1/q^3\), since each supported cell has weight \(q^{-5}\). This proves the bounds.

[PROVED] The polynomial-width theorem also controls the area for the very Gram tuple furnished by the grouped representation. For fixed row \(i\), each group's row restriction has at most \(B_1\) occupied columns. Cauchy's inequality per amplitude, followed by summation, gives \(z^* A_i z\le B_1\sum_j |z_j|^2 (A_i)_{jj}= B_1\|z\|^2\) on the row support. Thus \(T_A(z)=0\) for \(z>B_1\) and the integrated area is at most \(\min(1,\log_q B_1)\) for every such tuple. This statement persists under any rowwise realignment that preserves those Grams.

# Exact optimal cancellation width at the critical degree

[PROVED] For infinitely many \(q\), there is an exactly equal-weight table with \(m=q^2,\ k=q^4,\ d=q,\ D=q^3\) and pairwise distinct column supports with the following properties. Both minimum ranks are \(r=q^2\) and both minimum entropies are \(\log_2 r\). Every Kraus representation of every entropy-minimizing lift requires a group of at least \(q/4\) amplitudes if every group must have diagonal summed input effect. For all sufficiently large orders in the construction, a choice of masks makes the least possible maximal group width exactly \(q/2-1\). On the same table, a representation using only individually column-orthogonal Kraus matrices has rank below \(2r\) and entropy at most \(\log_2 r+O((\log q)/q)\). Thus the compulsory width at the exact optimum does not persist at leading entropy order on this example.

## The environmental algebra at the marginal floor

[PROVED] When \(r=k/m\) is an integer, each feasible cell density has operator norm at most \(1/r\). Equality in the Shannon lower bound \(S\ge\log_2r\) requires a flat rank-\(r\) environment. A minimal Stinespring isometry \(V:\mathbb C^k\to\mathbb C^m\otimes\mathbb C^r\) is then square unitary. In particular the second marginal is automatically uniform. Write \(v_{ij}\) for its cell vectors on unit input columns. Any Kraus decomposition into groups gives positive operators \(B_g\) with \(\sum_g B_g=I_r\), by the isometry relating the minimal Kraus family to the given family. Each \(B_g\) has rank at most the corresponding group size, and its input effect is \(V^*(I_m\otimes B_g)V\). If the latter is diagonal then so is \(V^*(I_m\otimes E)V\) for each spectral projection \(E\) of \(B_g\), by unitarity and spectral calculus. This diagonal projection selects a set \(F\) of complete input columns. An input in \(F\) has every cell vector in the range of \(E\); other input cell vectors lie in the orthogonal complement.

[PROVED] For an individual optimum there is an exact algebraic description. Join two input labels when some two of their cell vectors at any row positions have nonzero inner product. The environmental spans of distinct connected components are orthogonal. Any admissible \(B_g\) is scalar on the span of every component: each input column has a single eigenvalue and nonorthogonal eigenvectors of a Hermitian matrix must share that eigenvalue. Conversely the projection onto each such span selects just the corresponding inputs and has rank equal to the number of selected inputs divided by \(m\), since \(V\) maps them unitarily onto the full output tensor that span. The least possible maximal group size for this particular channel is therefore the largest component size divided by \(m\). Independent generic unitaries on the environments of different output rows preserve all row Grams and keep \(V\) unitary; they make every pair of nonzero cell vectors from different rows nonorthogonal. When \(m\ge2\) and column degree is at least two, this gives an optimal channel with intrinsic group width exactly \(r\). The stronger table-wide lower bound below applies to all choices of the optimum.

## Constructing the macro incidence structure

[PROVED] Let \(L=2^{2h+1}\) with \(h\ge1\), and set \(q=2L\). Begin with the cyclic group \(G=\mathbb F_{L^2}^*\) and subgroup \(H=\mathbb F_L^*\). For \(\theta\notin\mathbb F_L\) put \(C=\{\theta+x:x\in\mathbb F_L\}\). A nonidentity ratio of two distinct members never belongs to \(H\). Equal nonidentity ordered ratios imply identical ordered pairs, by cross multiplication and equality of the linear and constant coefficients in the basis \(1,\theta\). There are \(L(L-1)=|G\setminus H|\) such ratios. The \(L^2-1\) translates \(g C\) give square incidence with degree \(L\), and different blocks meet at most once. Partition points and blocks into parallel classes by cosets of \(H\), each of size \(L-1\). Each block meets every point class but one, in one point each. Relabel classes so that the class incidence has zero diagonal and permutation incidence matrices off the diagonal. For the incidence matrix \(N\),
\[
 N^*N=L I+J-\bigoplus_{a=1}^{L+1}J_{L-1}.
\]
In particular its singular values on vectors with coordinate sum zero in each class are all \(\sqrt L\).

[PROVED] Choose different point and block classes \(a,b\). Remove the entire matching between them. Add a point \(x_*\) joined to every old block in \(b\), a block \(B_*\) joined to every old point in \(a\), and the edge \((x_*,B_*)\). The resulting incidence \(N'\) has \(L^2\) points and blocks, all of degree \(L\). Distinct blocks still meet at most once. Old blocks in \(b\) were disjoint and now meet only at \(x_*\); \(B_*\) meets each such block only at \(x_*\), and meets each other old block in at most one old point. Erasing the matching has operator norm one, so the old classwise zero-sum space, paired with zero new coordinate, still maps injectively to its counterpart. The remaining subspace is class-constant. On it \(N'\) acts by
\[
 \begin{pmatrix}J-I-e_ae_b^\top &e_a\\(L-1)e_b^\top&1\end{pmatrix}.
\]
Eliminating the new coordinate gives \(J-I-L e_a e_b^\top\). Its kernel has dimension one: \((J-I)^{-1}=J/L-I\) and \(a\ne b\). In the full matrix the kernel vector has value \(-(L-1)\) on \(P=\{B_*\}\cup\{\text{old blocks of class }a\}\) and value one on its complement \(O\). Every point is in exactly one block in \(P\). It follows that any vector \(u\) satisfying \(N'u=c\mathbf1\) is constant on \(O\) and separately on \(P\), with \((L-1)u_O+u_P=c\).

## Local squares and the exact global unitary

[PROVED] Replace each macro point by four physical rows. On each macro block use \(t=4L\) independent input packets of \(4L\) columns. Each packet will be a square real unitary on the \(4L\) physical rows belonging to that block. Write \(2L=s^2\) where \(s=2^{h+1}\). On the binary space \(X=\mathbb F_s^2\) of size \(2L\), choose \(c\in\mathbb F_s\setminus\{0,1\}\) and set
\[
 f(x,y)=\operatorname{Tr}(cxy),\qquad g(x,y)=\operatorname{Tr}(xy).
\]
The local unitary on \(X\times\mathbb F_2\) is additive convolution with \((2L)^{-1/2}(-1)^{g(x,y)}\mathbf1_{z=f(x,y)}\). Its Fourier eigenvalues are signs: for the two characters of \(z\) the remaining Walsh sum of \((-1)^{\operatorname{Tr}(dxy)+\ell(x,y)}\), \(d=1\) or \(1+c\), equals \(\pm s\), by summing first in \(y\). Partition \(X\) into \(L\) two-element sets, one per macro point. A local column has exactly two of the four corresponding bit rows per macro point and \(2L=q\) cells in total. The polar form of \(f\) is nondegenerate, so its translates, plus a constant bit, are precisely \(f\) plus the \(4L\) binary affine functions on \(X\). Distinct columns have distinct supports. Within each packet, flip the output bit \(z\) by an arbitrary Boolean function on \(X\). Its support patterns are now a coset of the space of affine functions, translated by \(f\). Choose different cosets for the \(4L\) packets in each block, possible since \(2^{2L}/(4L)\ge4L\). Across different blocks the macro supports already differ. Thus all input trajectories on the complete table are distinct.

[PROVED] Each of the \(m=4L^2=q^2\) physical rows belongs to \(tL=4L^2=r\) packets. In each row bijectively assign those incident packets to \(r\) environment basis vectors. In packet \(p\), replace each scalar cell of its local unitary by that scalar times its row's assigned vector. Columns from different packets are orthogonal term by term wherever they share a row. Within a packet their column inner products are those of the real local unitary. There are \(k=16L^4=q^4=mr\) columns, so the resulting isometry is unitary. The support has row degree \(rq=q^3\); each joint cell has weight \(1/(kq)\). This realizes flat environment rank \(r\) with both marginals exactly diagonal. Each row of this unitary spans the full environmental space, so its scaled row Gram is \(q\) times a rank-\(q^2\) projection and \(\mathcal A(Q)=1\) exactly. With one packet per block in each of the \(t\) groups, the construction can allocate disjoint environmental subspaces of dimension \(L\) to the groups, since each output is in exactly \(L\) blocks. Each group's summed input effect is diagonal.

## Rigidity over all optimizers and its quantitative limitation

[PROVED] Fix any optimal unitary and a spectral projection \(E\) of any positive group effect at a positive eigenvalue. Let \(w=\operatorname{rank}E\) and \(F\) be the selected inputs. For any macro point \(x\), let \(P_x=V^*(\Pi_x\otimes I_r)V\), where \(\Pi_x\) projects onto its four physical outputs. The projection \(P_x\) is block diagonal in the outer macro blocks of the inputs. Indeed two distinct blocks share at most one macro point, so the input column inner product at a shared macro point is their full input inner product, zero. Also \(P_x\) commutes with \(D_F=V^*(I_m\otimes E)V\). Their product is a projection with trace \(4w\). On inputs of block \(B\ni x\) its trace is \(u_B=|F\cap B|/L\), since every selected input has mass \(1/L\) at each macro point in its block, and this trace is an integer. Here \(F\cap B\) denotes selected inputs attached to \(B\). Summing these ranks gives \(N'u=4w\mathbf1\).

[PROVED] The value \(u_B=1\) is impossible. It would select \(L\) input columns from \(B\) whose nonzero restrictions at each of its macro points span a common one-dimensional subspace, because the corresponding Gram block has rank one. Their support bits at each macro point would consequently be identical, making their entire physical trajectories identical. The construction forbids repeated trajectories. Thus any eigenspace selecting an input of \(O\) satisfies \(u_O\ge2\) and \(4w\ge2(L-1)\), hence \(w\ge L/2=q/4\). Every grouped Kraus decomposition has at least one such spectral projection, since the group effects sum to identity. That group has at least \(q/4\) amplitudes. In particular this lower bound is intrinsic to every entropy optimizer of the specified equal-weight table.

[PROVED] Nevertheless a width-one lift approaches the floor. Partition the macro blocks into the \(L\) disjoint blocks of \(P\), the \(L-1\) untouched old classes (each consisting of \(L-1\) disjoint blocks), and the \(L-1\) singleton blocks of class \(b\). For each of these groups and each packet index, use one scalar amplitude, the direct sum of the local unitaries on its disjoint blocks. Its input effect is diagonal and its output effect is diagonal. The labels are mutually orthogonal in the environment as they act on disjoint input columns. Their rank is \(t(2L-1)<2r\). Their entropy is exactly
\[
 \log_2(tL^2)-
 \frac{L\log_2L+(L-1)^2\log_2(L-1)}{L^2}
 =\log_2r+O((\log L)/L).
\]
This also demonstrates that exact rigidity does not by itself imply that any leading-order entropy saving on the independent equipartition ensemble can actually be realized.

## Sharp cancellation width by local list recovery

[PROVED] For a suitable choice of packet masks at every sufficiently large order in the family, the least possible maximal diagonal-effect group width over all optimal lifts is exactly \(L-1=q/2-1\).

[PROVED] At a macro point the two elements of its domain pair each carry two possible output bits. A selected column uses one vertex in each of these two parts, hence one edge of \(K_{2,2}\). A local frame of rank at most three whose frame operator is an orthogonal projection cannot include all four edge supports. Any three edge vectors are linearly independent, by examining the degree-one endpoints of the three-edge path. If all four are present in dimension three, their dependence has all four coefficients nonzero; hence their components in each of the four physical vertex subspaces span one coordinate line there. Replacing any edge representative by another vector on that edge gives the same dependence property with the other three. All selected vectors consequently lie in the same four coordinate lines. In their four-dimensional direct sum the frame operator would be a rank-three projection \(I-zz^*\) for a unit vector \(z\). Orthogonality of \(z\) to the representatives and connectedness of the four-cycle require every coordinate of \(z\) to be nonzero. Between the two vertices on the same side, every edge outer product has zero entry, whereas \(I-zz^*\) has a nonzero entry. This proves the obstruction, including arbitrary phases and vertex subspace dimensions. The frame here is a projection because its column Gram is the projection block of \(P_xD_F\).

[PROVED] Take the binary domain \(X\) of size \(2L\) and identify it linearly with \(\mathbb F_L\times\mathbb F_2\). Pair \((x,0)\) with \((\omega x,1)\) for a fixed \(\omega\notin\{0,1\}\). All pair differences are distinct. For a fixed packet, prescribe one forbidden two-bit pattern at every pair, and let \(s_0\) be the number of its columns avoiding the forbidden pattern at all \(L\) pairs. Then \(s_0\le12\). Indeed after subtracting the fixed mask and quadratic function, the surviving columns identify with a subset of the \(4L\) binary affine functions. Under their uniform distribution, the missing pattern at a pair \(u,v\) implies that the absolute biases of \(f(u),f(v),f(u)+f(v)\) sum to at least one by two-bit Fourier inversion. Their squared biases sum to at least \(1/3\). The underlying frequency labels \((1,u),(1,v),(0,u+v)\) are distinct across all pairs. Parseval on the coefficient group gives \(L/3\le4L/s_0\).

[PROVED] Sample independent uniform Boolean bit masks for the \(4L\) packets in one block. For any fixed forbidden-pattern list, a given column avoids it with probability \((3/4)^L\), hence a packet meets the list of allowed patterns with probability at most \(4L(3/4)^L\). Any fixed list containing at least \(L\) trajectories meets at least \(b=\lceil L/12\rceil\) packets. Its probability, unioned over all lists, is at most
\[
 4^L\binom{4L}{b}\big[4L(3/4)^L\big]^b=o(1).
\]
Coinciding mask cosets have probability at most \(\binom{4L}{2}4L/2^{2L}=o(1)\). Fix one family satisfying both properties and reuse its coordinate pattern separately in every block. If \(1\le u_B\le3\), its \(L u_B\ge L\) selected trajectories would miss one pattern at every macro point, contradicting the list bound. Therefore \(u_O\ge4\) for a spectral projection covering any input from \(O\), which implies \(w\ge L-1\). For the matching upper construction, use each packet index twice, grouping its blocks in \(O\) and in \(P\) separately. Each macro point is incident with exactly \(L-1\) blocks in \(O\) and one in \(P\). Assign disjoint environments of dimensions \(L-1\) and one per index and perform the same rowwise injection. Their total dimension is \(tL=r\); summed input effects are diagonal in each group. This proves the exact result.

## Finite checks of the scope of the bounds

[PROVED] For the full scalar cubic and a seeded independent equipartition at \(q=7\), the greedy triple construction covered trace fractions \(288/343\) and \(11583/16807\), respectively. On the same supports, the one-row secondary assignment had areas \(1\) and approximately \(0.8820\), with global all-ones Rayleigh quotients \(49\) and approximately \(41.4215\) instead of the required \(7\). The constructions illustrate opposite feasibility outcomes. These areas do not give upper bounds on the feasible maxima.

[PROVED] At \(q=16\), integer incidence and sign computations verify all \(65{,}536\) input supports distinct, the \(32\)-dimensional unitary packet, and the physical row degree \(4096\). The exact optimal rank is \(256\). The table-wide optimal cancellation width is between \(4\) and \(7\) inclusive in this instance. The masks existence estimate for exact width \(q/2-1\) is already positive at \(q=256\) and \(1024\); it is inconclusive at \(q=16\) and \(64\).

# Projective-plane loss at every prime power

[PROVED] Write \(n=q^2+q+1,\ d=q+1,\ t=1-\delta,\ a=\delta+t/d\). The loss effect \(B\) is positive with constant diagonal \(\delta\), and the good effect on any line \(L\) is precisely \(G_L=aI_L-B_L\), where \(B_L\) is the principal compression. This follows from the unique line through any two distinct points. Conversely, positivity of these effects suffices because the diagonals sum to one and each off-diagonal cancels. Write \(E_{\mathrm{post}}\) for the minimum entropy of the normalized success Choi state (conditioning the maximally entangled input), and \(E_{\mathrm{full}}\) for the minimum including the loss output. For fixed effects the decreasingly aligned row spectra in a common environment majorize every other attainable spectrum, by Ky Fan. They can be attained simultaneously for success and full outcomes. We assume loss prescribed on basis inputs, as in the original loss curve.

[PROVED] For \(0\le\delta\le1/n\), put \(b=(1-n\delta)/d\). The exact majorizers for the post-selected and full fibres are respectively
\[
 \frac1t\big(a^{[q]},b\big),\qquad
 \big(a+\delta,a^{[q-1]},b\big).
\]
Indeed \(B=\delta J\) has rank one for positive loss and top eigenvalue \(n\delta\le1\). Each \(G_L\) has the \(q\) repeated eigenvalues \(a\) and one eigenvalue \(a-d\delta=b\). The trace cap \(t\) and norm cap \(a\) majorize every success row by this list; every normalized loss contribution has total mass \(\delta\). The displayed lists are attained by alignment. In particular both optimal ranks are \(q+1\) up to the endpoint, where they drop to \(q\).

[PROVED] At \(\delta_*=1/n\), \(E_{\mathrm{post}}=\log_2q\), so its entropy drop is exactly \(\log_2(1+1/q)\). The aligned full spectrum is \(p=((q+2)/n,((q+1)/n)^{[q-1]})\), hence the full drop is strictly larger, by \(D_{\rm KL}(p\Vert u_q)=\Theta(q^{-3})\) bits. For the order, write the first mass as \(1/q+(q-1)/(qn)\) and each other mass as \(1/q-1/(qn)\), then use Taylor's formula for relative entropy about the uniform law. Relative entropy uses binary logarithms.

[PROVED] At the critical loss, every minimum-rank realization has a rank-one loss effect up to diagonal phases, in both the post-selected and full problems. This also holds for every minimizer of either entropy. Indeed \(\operatorname{tr}B=1\) and \(\operatorname{tr}B_L=a=d/n\). A good row of rank at most \(q\) forces its complementary \(B_L\) to have an eigenvalue \(a\), hence rank one. Every pair of points is on a line. Thus the Gram vectors of \(B\) are pairwise proportional, and their common squared norm is \(1/n\). The entropy assertion follows from strict Schur concavity and the attainable majorizers of rank \(q\).

[PROVED] The audited bounded-loss law in these same conventions gives, at fixed \(c=n\delta\),
\[
 q\ln(2)\,[\log_2 d-E_{\rm post/full}(c/n)]\ \longrightarrow\
 c+(1-\{c\})\ln(1-\{c\}).
\]
Both minimum ranks stay \(q\) for \(1\le c\le2\) at sufficiently large \(q\). In the interior \(\delta=n^{-\beta},\ 0<\beta<1/2\), the universal entropy coefficients lie in \([\beta,\min(2\beta,1/2)]\) under the supplied results. Odd square orders achieve \(1/4\) at \(\beta=1/4\). The following tests concern loss-effect rank, a stronger requirement than a leading entropy coefficient.

## Line effects in the interior

[PROVED] Write \(n=q^2+q+1,\ d=q+1,\ t=1-\delta,\ a=\delta+t/d,\ c=n\delta\). For a feasible loss effect \(B\), define \(X_L=B_L-\delta I_L=(t/d)I_L-G_L\) on the points of each line. Both sides have zero trace after centering. As in the critical collar, \(0\le B\le I\), \(0\le G_L\le a I\), \(\operatorname{tr}G_L=t\), and \(D_B=\operatorname{tr}(B-B^2)=\sum_L\operatorname{tr}G_L(aI-G_L)\). The following tests use basis-prescribed loss and normalized post-selection on the maximally entangled input.

## A signed collinear triangle requirement

[PROVED] Set \(M_j=n^{-1}\sum_L\operatorname{tr}G_L^j\). Whenever \(\sum_L\operatorname{tr}X_L^3\ge0\), all post-selected Choi states from this loss effect have purity at most \(2/d\) and entropy at least \(\log_2 d-1\). Indeed, expansion gives \(M_3\le3(t/d)M_2-2t^3/d^2\), while Cauchy–Schwarz on the list of all row eigenvalues gives \(M_2^2\le tM_3\). Thus \((dM_2/t^2-1)(dM_2/t^2-2)\le0\). Purity is convex for the uniform mixture of normalized row environments. The full entropy is at least \(t(\log_2d-1)+\delta\log_2\max(1,n\delta)\).

[PROVED] The signed statistic sums \(6\Re B_{xy}B_{yz}B_{zx}\) over unordered collinear triples, since the diagonal of \(X_L\) vanishes. It is invariant under arbitrary rephasing of the input points. Thus all real entrywise-nonnegative loss effects, even after arbitrary diagonal-unitary conjugation, are subject to the above obstruction at every order. At the rank-one critical point this statistic is positive; the exact collar spectra and its \(\Theta(1/q)\) entropy drop respect the one-bit bound. In the interior \(\delta\to0,\ q\delta\to\infty\), the rank ratio for the nonnegative-statistic class must diverge. Indeed \(\operatorname{tr}B^2=n\delta^2+n[M_2-t^2/d]\le n(\delta^2+t^2/d)\) by pair counting or the defect identity. Cauchy gives \(\operatorname{rank}B/(n\delta)\ge\delta/(\delta^2+t^2/d)\).

[PROVED] The stronger near-projection requirement fixes every normalized collinear trace moment. If \(D_B=o(n\delta)\) and \(q\delta\longrightarrow\infty,\ \delta\to0\), then for every fixed integer \(m\ge2\),
\[
 \frac1n\sum_L\operatorname{tr}X_L^m=(-1)^m\delta^{m-1}(1+o(1)).
\]
In fact \(0\le t a^{j-1}-M_j\le(j-1)a^{j-2}D_B/n\) for \(j\ge2\), by factoring \(a^{j-1}-g^{j-1}\) for an eigenvalue \(g\) of \(G_L\). Thus \(M_j\sim\delta^{j-1}\). The other terms in expanding \(((t/d)I-G_L)^m\) contribute \(o(\delta^{m-1})\), since \((d\delta)^{-1}\to0\). A near-minimum-rank effect, in particular, must generate total negative collinear triangle weight \(-(1+o(1))n\delta^2\). The weaker sign obstruction also has a quantitative form: writing \(K=-d^2(\sum_L\operatorname{tr}X_L^3)/(nt^3)\), the same expansion gives \(Z^2\le3Z-2+K\) for \(Z=dM_2/t^2\). Hence any post-selected entropy at most \(\log_2 d-s\) requires \(Z\ge 2^s\) by purity, and for \(s\ge1\) requires \(K\ge (2^s-1)(2^s-2)\).

## Uniform random higher-rank Singer modes

[PROVED] Identify points with the cyclic Singer group. Restricted to one Singer difference set of size \(d\), the normalized global characters form \(n\) unit vectors \(u_j\in\mathbb C^d\) with \(\sum_j u_j u_j^*=(n/d)I\), \(|\langle u_i,u_j\rangle|^2=q/d^2\) for \(i\ne j\). The latter follows because each nonidentity point difference occurs precisely once. Select a uniform \(r\)-subset of the characters, \(c\le r\le n/2\), and let \(B\) have global weight \(c/r\) on each selected character and zero elsewhere. For \(r\ge d\),
\[
 \Pr(B\ \mathrm{feasible})\le \min(1,Cdr/c^2)
\]
with an absolute constant. This rejects the random selection with probability tending to one for every fixed interior exponent at rank \((1+o(1))n\delta\), in even and odd order alike.

[PROVED] Define \(Y=\sum_{j\in S}(u_j u_j^*-I/d)\). Equiangularity gives the deterministic identity \(\operatorname{tr}Y^2=r(1-1/d)(n-r)/(n-1)\ge r/4\). Moreover feasibility on that one line requires \(\lambda_{\max}(Y)\le rnt/(cd^2)\le r/c\). Since \(Y\) has zero trace, \(\operatorname{tr}|Y|\le2d r/c\). Hölder now forces \(\operatorname{tr}Y^4\ge(\operatorname{tr}Y^2)^3/(\operatorname{tr}|Y|)^2\ge r c^2/(256d^2)\).

[PROVED] For \(r\) independent draws with replacement, put \(H=u_j u_j^*-I/d\); then \(\mathbb EH=0\), \(\mathbb EH^2=(1-1/d)I/d\), and \(\operatorname{tr}H^4\le1\). Expanding the fourth moment of the independent sum leaves at most \(r+3r(r-1)/d\), using \(\operatorname{tr}ABAB\le\operatorname{tr} A^2B^2\) for Hermitian \(A,B\). This also bounds the mean without replacement. To see this, generate the multiplicity list of \(r\) independent draws, pad it by zeroes to length \(r\), then randomly permute and assign it to the members of an independent, uniform \(r\)-subset. The resulting weighted sum has the independent-draw law. Its conditional mean given the subset is the unweighted subset sum by exchangeability. Jensen's inequality applies to the fourth power of the Schatten four-norm. Markov now proves the probability bound. In particular for rank \(r=o(c^2/d)\) with \(d\ll c\le r\le n/2\), the success probability tends to zero. The argument concerns random unweighted spectral selections, not deterministic frequency sets or fractional weights chosen after seeing the line restrictions.

## Finite arithmetic obstruction and an interior positive case

[PROVED] Exact projection feasibility at positive loss requires the integer local success rank \(u=t/a\) and global rank \(r=n(d-u)/(d+qu)\). In particular, if \(n=q^2+q+1\) is prime, the only exact loss projections have ranks \(0,1,n\). Indeed an interior integer \(1\le u<q\) implies \(d+qu\mid n d^2\) by multiplying the rank equation by \(q\); since \(d+qu<n\) and \(\gcd(q,d+qu)=1\), primality gives \(d+qu\mid d^2\). The quotient is \(1\) modulo \(q\) but lies strictly between 1 and \(q+1\), an impossibility. The remaining \(u=d,q,0\) give the stated ranks and each is feasible. For example \(q=3,5,17\) give prime \(n=13,31,307\). This exact obstruction allows a small positive projection defect.

[PROVED] For odd squares \(q=s^2\) at \(\delta_0=q/(ds+q)\), the affine loss has \(qs\) equal nonzero eigenvalues \(q(1-\delta_0)/d=1-O(1/s)\) and the infinity block is \(\delta_0 I_d\). Thus \(\operatorname{rank}B_0=qs+d=(1+O(1/s))n\delta_0\), and \(D_{B_0}=O(n\delta_0/s)\). At the exact target \(\delta_*=n^{-1/4}\), set \(\varepsilon=(\delta_*-\delta_0)/(1-\delta_0)=O(1/q)\) and \(B=(1-\varepsilon)B_0+\varepsilon I\), with good effects scaled by \(1-\varepsilon\). This is feasible. Since its eigenvalues move upward by at most \(\varepsilon\), the 1-Lipschitz property of \(x(1-x)\) on \([0,1]\) gives \(D_B\le D_{B_0}+n\varepsilon=O(n\delta_*/s)\). Its rank is full.

[PROVED] Every continuation by positive removal on each good line has a macroscopic rank cost, at every prime power. If \(G_L(\delta_2)\preceq G_L(\delta_1)\) for all lines and \(\Delta=\delta_2-\delta_1>0\), let \(R_L=G_L(\delta_1)-G_L(\delta_2)\) and \(C=\sum R_L=B_2-B_1\). Each \(R_L\) has diagonal \(\Delta/d\) on its support and trace \(\Delta\). Unique line intersections give \(\operatorname{tr}R_LR_M=(\Delta/d)^2\) for every \(L\ne M\), and \(\operatorname{tr}R_L^2\le\Delta^2\). Since \(\operatorname{tr}C=n\Delta\),
\[
 \operatorname{rank}B_2\ge\operatorname{rank}C\ge\frac{(\operatorname{tr}C)^2}{\operatorname{tr}C^2}\ge\frac{n}{1+(n-1)/d^2}=\frac{n(q+1)}{2q+1}.
\]
Thus a vanishing-loss family achieving near-minimal loss rank at distinct parameters must redesign line effects nonmonotonically. The proof applies for arbitrarily small parameter increments.

[FALSIFIED / BLOCKED] At the prescribed odd-square target the exact rank ratio remains unresolved. Small defect already suffices for the entropy coefficient. The random and signed-triangle obstructions leave general complex noncirculant effects, as well as specially selected signed circulant effects, open throughout the general odd-order interior.

[PROVED] For fixed interior exponents the pairwise and whole-line random Singer tests separate. For a uniform spectral \(r\)-subset, the physical off-diagonal at any nonidentity difference is \((\delta/r)\sum_{\chi\in S}\chi(x)\). The real and imaginary finite populations have mean zero and lie in \([-1,1]\). Jensen's multiplicity coupling above bounds their exponential moments by those of independent draws. The bounded-variable exponential-moment estimate and a union bound over the \(n-1\) differences show that \(\max_{i\ne j}|B_{ij}|=O(\delta\sqrt{\log n/r})\) with probability \(1-o(1)\). At \(r=(1+o(1))n\delta\) and \(\delta=n^{-\beta},\ \beta>0\), this is \(o(1/q)\), satisfying every two-by-two good-effect positivity test simultaneously even as a whole-line cap fails with probability tending to one when \(\beta<1/2\).

[PROVED] A signed all-odd construction also works at fixed loss. Fix a nontrivial additive unit character \(\psi\) of \(\mathbb F_q\); on the affine points let \(U_{xy}=\psi(\det(x,y))/q\). Character orthogonality and antisymmetry give \(U=U^*=U^{-1}\). Every affine-line compression of \(U\) is a rank-one projection, since on \(x=x_0+sv,y=x_0+tv\) its character separates and the line has \(q\) points. Put \(B_{\rm aff}=(I-U)/2,\ B_\infty=\delta I_d,\ \delta=(q-1)/(2q)\), so \(a=1/2\). Ordinary good lines have rank two, the infinity line rank \(d\), and the loss has rank \(q(q-1)/2+d=(1+o(1))n\delta\). The normalized success entropy is \(O(1)\) by alignment, and \(D_B=d\delta(1-\delta)\). For the unshifted family \(U_j(x,y)=q^{-1}\psi(j\det(x,y)), j\ne0\), any nonnegative combination \(B_{\rm aff}=bI-\sum_j w_j U_j\succeq0\) obeys \(\sum w_j\le b\). All \(U_j\) interchange the origin basis vector and the normalized all-ones vector, fixing their sum. Hence \(\|B_{\rm aff}\|\le2b\le2\delta/(1-1/q)\) for diagonal \(\delta\). This family cannot approach minimum rank at vanishing loss.

[HEURISTIC] A seeded floating-point replay used 32 independent uniform character selections for each of four odd primes, at \(\delta=n^{-1/3}\), \(r=\lceil1.01n\delta\rceil\). For \(q=13,31,61,127\) respectively, the counts passing all pair constraints were \(11,31,32,32\). The counts passing the whole-line constraint were \(0,0,0,0\). For \(q=127\) the largest loss-line eigenvalue divided by its cap ranged from 1.648 to 1.700, even as the largest pair magnitude divided by its cap ranged from 0.558 to 0.719. The code verifies the exact difference-set property by integer arithmetic and tests line eigenvalues numerically.

[PROVED] In fact the last unshifted involution obstruction permits arbitrary real coefficients \(w_j\). Let \(D_jf(x)=f(jx)\), so \(U_j=D_jU_1\) and \(U_1D_j=D_j^{-1}U_1\). The dilation action splits into multiplicative character spaces, and \(U_1\) exchanges the \(\chi\) and \(\bar\chi\) spaces. For each nonreal character pair, \(C=\sum_j w_jU_j\) has an off-diagonal Hermitian block and hence symmetric spectrum. On the real quadratic character space \(C\) is a scalar multiple of the involution \(U_1\). Its trace there is zero because \(\operatorname{tr}(D_jU_1)=q\) for every \(j\) and the nontrivial character sums to zero. Thus its nonzero extremal eigenvalues have both signs. On the trivial character space \(C=(\sum_j w_j)U_1\) and \(U_1\) has both signs since it exchanges the origin basis vector and the normalized all-ones vector. Consequently \(\|C\|=\lambda_{\max}(C)\), so positivity of \(bI-C\) implies \(\|C\|\le b\). The common diagonal of \(C\) is \((\sum_j w_j)/q\) with absolute value at most \(b/q\), giving the same norm ceiling \(2\delta/(1-1/q)\). Translated modulations can break this representation-theoretic argument.

## What the loss projection defect controls

[PROVED] For any loss effect \(B\) with \(0<t<1\), let \(\rho_{\rm post}\) be the normalized successful cell state. In an environment realization the success spectrum is that of a uniform mixture of normalized row environments, individually isospectral to \(G_L/t\) up to zeros. Convexity of the squared Hilbert–Schmidt norm gives
\[
 \operatorname{tr}\rho_{\rm post}^2
 \le\frac1{nt^2}\sum_L\operatorname{tr}G_L^2
 =\frac at-\frac{D_B}{nt^2},\qquad
 S(\rho_{\rm post})-\log_2(t/a)\ge-\log_2\!\left(1-\frac{D_B}{nta}\right).
\]
In the interior \(nta\sim n\delta=c\). Approaching this entropy cap lower bound within \(o(1)\) bits requires \(D_B=o(c)\). A rank \((1+o(1))c\) already implies \(D_B=o(c)\) by \(\operatorname{tr}B^2\ge c^2/\operatorname{rank}B\).

[PROVED] Leading-order cusp entropy alone imposes a weaker condition on the realizing channel. Mix \(s\) diagonal-sign input conjugates of a feasible channel with equal weights. Each conjugate has the same post-selected and full entropy as the original. The mixture costs at most \(\log_2 s\) bits in either convention. For independent signs the new loss effect \(\widetilde B\) satisfies
\[
 \mathbb E\operatorname{tr}\widetilde B^2
 =s^{-1}\operatorname{tr}B^2+(1-s^{-1})n\delta^2
 \le c(s^{-1}+\delta).
\]
Indeed diagonal signs discard off-diagonals in expectation and leave the prescribed diagonal unchanged. Some choice therefore has \(D_{\widetilde B}/c\ge1-s^{-1}-\delta\) and \(\operatorname{rank}\widetilde B\ge c/(s^{-1}+\delta)\). At polynomially vanishing loss, taking \(s=\lceil\ln n\rceil\) preserves the leading coefficient of any cusp realization, while its defect fraction tends to one. This does not settle existence of a different, low-defect witness at the same loss.

## A deterministic rank guarantee at arbitrary order

[PROVED] For \(0<\delta\le1/2\), any projective plane \(\mathrm{PG}(2,q)\) admits a loss effect of rank
\[
 O\!\left(\min\{n,\;1+c+c^2/d\}\right).
\]
For every global Singer character \(\chi\), let \(u_\chi\) be its normalized restriction to a fixed line. Their mean outer product is \(I/d\). For independent uniform draws with replacement, the finite-support vector theorem of Marcus, Spielman and Srivastava applied to the rescaled vectors \(\sqrt{d/R}\,u_\chi\) supplies a choice of \(R\) draws satisfying
\(\|\sum_j u_j u_j^*\|\le(1+\sqrt{R/d})^2\).
Add \(c/R\) to the global Fourier weight of each drawn character, with multiplicities. The global positive operator has diagonal \(\delta\); on every translated line it satisfies
\[
 (n/d)\|B_L\|\le(\sqrt{c/R}+\sqrt{c/d})^2,\qquad
 (n/d)a=c/d+K,\quad K=nt/d^2.
\]
It suffices to take \(R=\lceil c(\sqrt{c/d+K}+\sqrt{c/d})^2/K^2\rceil\). All line effects are then positive, and \(\sum G_L+B=I\) also implies \(B\le I\), even with repeated draws. The alternative \(B=\delta I\) has rank \(n\). Here \(K\) is bounded away from zero. [Marcus, Spielman and Srivastava, Theorem 1.4](https://arxiv.org/abs/1306.3969)

[FALSIFIED / BLOCKED] In the interior \(c/d\to\infty\), this guarantee exceeds the target rank by a growing factor. The random Singer obstruction above applies to uniform equal-weight frequency subsets. It leaves open exceptional deterministic subsets and adapted weights.

## Two finite-geometry tests for near-minimal loss rank

[PROVED] Take two distinct parallel affine lines of \(q\) points each, \(X,Y\). Their principal loss blocks satisfy \(\|B_X\|,\|B_Y\|\le a\) because they are contained in projective lines. Factoring \(B=V^*V\) gives \(\|B_{XY}\|_F^2\le\|B_X\|\operatorname{tr} B_Y\le aq\delta\). On the unique successful line through any cross pair, its off-diagonal entry is the negative of the loss entry. Consequently at most a fraction \(a\delta d^2/(q\lambda^2t^2)\) of these pairs can have successful coherence of magnitude at least \(\lambda t/d\). Saturating Cauchy on every pair requires \(\delta\ge t(\sqrt{1+4q}-1)/(2d)\). Complete pair saturation is therefore impossible for \(\delta=n^{-\beta}\) with \(\beta>1/4\).

[PROVED] A separate computable test uses a scaled projection on affine Fourier frequencies \(S\subseteq\mathbb F_q^2\). Put \(N=|S|>0\), let \(K\) be its largest affine-line occupancy, use equal weight \(\gamma\) on \(S\), and put an independent \(\delta I\) on the \(d\) infinity points, where \(\delta=\gamma N/q^2\). Fourier restriction to a physical affine line diagonalizes its compression: frequencies on the same dual line coalesce, each giving weight \(\gamma/q\). Thus the cap is equivalent to
\[
 \gamma\le\frac{q}{(q+1)K-N}.
\]
Lines through any selected frequency give \(N\le1+(q+1)(K-1)\), so the displayed ceiling is at most one. At maximal weight the affine rank divided by its trace is exactly
\[
 \frac1\gamma=1+\frac{1+(q+1)(K-1)-N}{q}.
\]
This isolates the needed accuracy for this scalar ansatz: affine arc deficit \(o(q)\), with the loss matched to the desired parameter. In the interior the \(d\) infinity ranks are negligible compared with \(n\delta\). The nonexistence of nontrivial exact maximal arcs at odd order excludes zero deficit in this class, but says nothing by itself about sublinear deficit. [Ball and Blokhuis, An easier proof of the maximal arcs conjecture](https://web.mat.upc.edu/simeon.michael.ball/finalsimplemax.pdf)

[PROVED] The following rational witnesses come from seeded searches followed by enumeration of every dual line. They verify feasibility at the listed losses. No optimum is asserted.

| \(q\) | cap \(K\) | frequencies \(N\) | \(\gamma\) | \(\delta\) | full loss-effect rank |
|---:|---:|---:|---:|---:|---:|
| 5 | 3 | 11 | \(5/7\) | \(11/35\) | 17 |
| 7 | 3 | 15 | \(7/9\) | \(5/21\) | 23 |
| 11 | 4 | 29 | \(11/19\) | \(29/209\) | 41 |
| 13 | 4 | 32 | \(13/24\) | \(4/39\) | 46 |
| 17 | 5 | 56 | \(1/2\) | \(28/289\) | 74 |
| 19 | 5 | 58 | \(19/42\) | \(29/399\) | 78 |

## An odd-order reduction to \(q\)-dimensional subspaces

[PROVED] Let \(D_x\), \(x\in\mathbb F_q^2\), be the phase-adjusted Weyl shifts on \(\mathbb C^q\), orthogonal in Hilbert–Schmidt inner product with squared norm \(q\). At odd order one may take \(D_{(u,v)}f(z)=\psi(v(z+u/2))f(z+u)\) for a nontrivial additive character \(\psi\). Let \(0\le K\le I_q\) with \(\operatorname{tr}K=q\delta\). On affine points set
\[
 B_{xy}=q^{-1}\operatorname{tr}(D_x^*KD_y),
\]
and use \(\delta I_d\) on points at infinity. In the orthonormal operator basis \(D_x/\sqrt q\) the affine block represents left multiplication by \(K\). Its rank is \(q\operatorname{rank}K\), its diagonal is \(\delta\), and its contribution to the defect is \(q\operatorname{tr}(K-K^2)\).

[PROVED] On a line through the origin, the Weyl subgroup is commuting, and its \(q\) characters each occur once in the joint eigenbasis. Fourier diagonalization of the restricted Gram therefore yields exactly the \(q\) diagonal entries of \(K\) in that eigenbasis. On a translated line, Weyl multiplication changes phases and conjugates \(K\) by a displacement, which permutes this same basis up to phases. Thus \(B\) is feasible precisely when all \(q(q+1)\) overlaps \(\langle v,Kv\rangle\) in the \(q+1\) direction bases are at most \(a\). If such a \(K\) has rank \((1+o(1))q\delta\), then \(B\) meets the rank and defect targets throughout the interior. This gives a subspace-packing problem involving matrices of order \(q\), allowing complex off-diagonal entries in the physical loss effect.

[PROVED] For an exact projection \(K\) of rank \(r\), the overlap test is rigid. The nonidentity Weyl matrices partition by direction; Parseval on each commuting subgroup gives
\[
 \sum_{L,j}p_{Lj}^2=(\operatorname{tr}K)^2+\operatorname{tr}K^2=r^2+r,
 \quad p_{Lj}=\langle v_{Lj},Kv_{Lj}\rangle .
\]
Since \(a=(r+1)/(q+1)\) and \(\sum p_{Lj}=(q+1)r\), feasibility gives \(\sum p_{Lj}(a-p_{Lj})=0\). Every overlap must be \(0\) or \(a\). Each basis has \(r(q+1)/(r+1)\) nonzero overlaps, hence \(r+1\mid q+1\). Fractional spectra allow nonzero defect and evade this exact divisibility test.

# Status of the two asymptotic questions

[FALSIFIED / BLOCKED] For the full feasible set, no family in this analysis has a proved critical-degree area upper bound \(1/2-\epsilon\), and no support-independent construction yields area bounded below by a fixed \(\epsilon>0\). The common worst-case exponent remains in \([5/8,3/4]\). A result proved solely for exact equal-weight tuples at \(d=q\) would also need a transfer to nearby degrees and heterogeneous weights to determine the worst case for all rectangular tables. The full-simplex transport reduction therefore retains its finite rectangular cost \(F\).

[FALSIFIED / BLOCKED] The interior cusp for arbitrary odd orders and all \(0<\beta<1/2\) remains open. A useful construction target is a spectrally weighted set of affine frequencies with a simultaneous cap on all dual-line sums, or a signed loss effect with sufficiently negative collinear triangle sum. In the equal-weight Fourier construction, an arc deficit \(o(q)\) and control of the target loss would suffice for near-minimal rank. For arbitrary complex effects, the positive-removal obstruction requires any low-rank interpolation to redistribute coherence among successful line effects.
