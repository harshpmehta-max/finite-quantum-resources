# Failure operations in the two-response construction

**Failure-buffer and sign-reversal test.** Keep two success response classes with the constant and full-ratio transfers of the two-class construction, and a spline of fixed order at least four. Subdivide either class into arbitrarily many internal types. On each all-up success require the incoming flat class to propagate flat within its successor class and the adjoint success effect to be constant on that class, with the original scalars. Require the opposite sector's incoming success capacities to be the locked two-class capacities. Allow arbitrary failure routing, different at every time and height. The monotone exactly-one-failure test still has a deficit at least
\[
 \frac{e^{-\lambda}}{12}(t/K)^3
       \int (f_\ell')_+(f_\ell'/f_\ell)^2+o((t/K)^3).
\]
This includes a three- or four-type failure buffer with arbitrary non-diagonal mixing inside the success classes. It includes reversing the failure routing at the midpoint. It is a subclass bound, not a stationary finite-type impossibility theorem.

For a failure at height \(g\), let \(x\) be the unscaled flow that both starts and ends in class \(A\). The row and column margins force the class \(B\)-to-\(B\) flow also to equal \(x\). In the interior
\[
 0\le x\le\min(bm_g,\ m_g-a m_{g+1}).
\]
Compared with the maximal \(x\) of the two-class construction, the decrease in the single-record probability is the additional reduction \(\Delta x\ge0\) times
\[
 \frac{a^{t-1}}{2Z}
       (m_{g-j}/m_g-1)(1-m_{g+k}/m_g),
       \qquad j+k=t-1 .
\]
This follows by multiplying the two class prefix densities and the two suffix success effects by the failure table. On either side of the spline maximum, whenever the whole path stays on that side, the two factors have the same sign. A negative contribution is possible only within \(t+O(1)\) sites of the midpoint: the discrete convolution is symmetric and unimodal, as follows inductively from differencing convolution with a uniform interval. There the two relative differences are \(O((t/K)^2+t/K^2)\) by symmetry, the centered zero slope and the second-difference bound. This strip has mass \(O(t/K)\); \(\Delta x\le b m_g\) and \(tb=O_\lambda(1)\). Hence all possible negative terms at the peak sum to \(O((t/K)^5)\) in the horizon limit. Bad starting levels near the endpoints have total mass \(O((t/K)^\ell)\), also for the original and altered full one-failure events. Adding the locked maximal-diagonal deficit proves the claim.

**Coherent test.** The same failure-buffer conclusion permits an arbitrary coherent CP failure operation between the degenerate spaces whenever the preceding success density and subsequent success effect have the class-flat forms above, with the stipulated forward and reverse capacities. If \(P_i,Q_j\) are the class projections immediately before and after the failure, the only entries probed on this event are proportional to \(\operatorname{Tr}[Q_j\,\mathcal F(P_i)]\). They are nonnegative by positivity, and their row and column sums are the residual capacities by completeness in the two time directions. No dephasing at the failure or subsequent measurement of its type is assumed. In particular a permutation on the failure complement can be replaced by an arbitrary unitary between the unused incident and outgoing subspaces of that sector. A two-dimensional Hadamard on one residual direction of each type produces coherent amplitudes while preserving the successes. The later class-flat success effect cannot see the off-diagonal term. Coherent changes of the successful transfers which destroy these two flat forms are outside this proof.

**Limitation.** Merely undoing the sign of a failure routing in a later half cannot cancel this cubic term in the stated two-response class. Fast cyclic switching in the tested finite examples loses already at order two. A general fixed-cardinality stationary converse and an extra improvement from unrestricted coherent shells remain unproved. The positive construction uses a different resource, namely nonstationary allocations for distinct low-failure prefixes and suffixes.

**Details of the spline estimates used above.** For \(m_h=[z^h](1+\cdots+z^K)^\ell\), \(\sum_h m_h=(K+1)^\ell\), the exact expression is
\[
 m_h=\sum_{j=0}^\ell(-1)^j{\ell\choose j}
             {h-j(K+1)+\ell-1\choose\ell-1}
\]
where terms below the binomial support are zero. On each first/last spline interval \(m_h\) is a reflected binomial, so first and second log differences are bounded by \(C/d_h,C/d_h^2\). In the interior away from the endpoints \(m_h\ge c_\ell K^{\ell-1}\), by the positive continuous spline density there and the finite binomial formula. First and second differences are \(O(K^{\ell-2})\) and \(O(K^{\ell-3})\) by differencing that formula. This also proves the centered peak estimate, since the two adjacent first differences there are opposite or one is zero. For the variation formula around maximal failure pairing, the class-dependent prefix and suffix factors are respectively proportional to \((m_{g-j}/m_g,1)\) and \((1,m_{g+k}/m_g)\). The difference of two admissible failure tables is a scalar multiple of \((1,-1)^\top(1,-1)\), giving the displayed product exactly.

For \(\ell>4\) the extension of the locked maximal-diagonal coefficient can also be seen directly. In the one-failure identity of the two-class construction the continuum summand at position \(j\), after stripping \(a^t/(2K)\), is
\[
 (f_\ell'(x))_+
 \left[f_\ell(x-j/K)/f_\ell(x)-1\right]
 \left[1-f_\ell(x+k/K)/f_\ell(x)\right].
\]
Divide by \((j/K)(k/K)\) for nonzero \(j,k\). On compact interior intervals it converges uniformly to \((f_\ell')_+(f_\ell'/f_\ell)^2\) as \(u=t/K\downarrow0\), by the mean value theorem. On good endpoint strips the divided product is bounded by \(C\operatorname{dist}(x,\{0,\ell\})^{\ell-4}\) by the explicit endpoint monomial, integrable for \(\ell\ge4\). Exact endpoint starts clipped from the ideal comparison cost \(O_\lambda(u^\ell)\) after summing failure positions by the endpoint binomial and first-difference formulas. For the physical word event their probability is bounded by their starting Gibbs mass. Terms with \(j k=0\) have a zero correction. Finally \(K^{-3}\sum_{j=0}^{t-1}j(t-1-j)\to u^3/6\), proving the stated coefficient. It is positive on \((0,1)\).
