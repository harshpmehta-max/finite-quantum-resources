# Certified finite Weyl–MUB contractions

[PROVED] The feasible set is a spectrahedron. Maximizing the convex function \(\operatorname{tr}K^2\) on it is a nonconvex optimization problem. The nuclear norm of a feasible \(K\) equals its prescribed trace \(t=q\delta\), so that proxy is constant. A linear objective \(\operatorname{tr}(HK)\) gives an ordinary SDP, for which
\[
 h(H)\le\theta t+a\sum_v y_v+\operatorname{tr}Z,\qquad
 y_v\ge0,\quad Z\ge0,\quad Z+\theta I+\sum_v y_vP_v-H\ge0 .
\]
Here \(a=(t+1)/(q+1)\) and \(P_v=vv^*\). The primary reported witnesses use \(H=K_{\rm witness}\). Their tangent SDP bounds constrain that linearization. A global purity upper follows separately from the MUB identity \(\sum_v\langle v,Kv\rangle^2=t^2+\operatorname{tr}K^2\) and capped-simplex majorization. If \(j=\lfloor t/a\rfloor\), this gives \(U=(q+1)[ja^2+(t-ja)^2]-t^2\), further bounded by \(\lfloor t\rfloor+\{t\}^2\).

[PROVED] In the complete basis parametrization at odd prime-power \(q\), set \(v_{s,j}(x)=q^{-1/2}\psi(sx^2/2+jx)\) and include the computational basis. For a nonsplit parameter \(c\), the unitary \(U_{xy}=q^{-1/2}\psi(cx^2/2+xy)\) permutes the direction bases by \(s\mapsto c-1/s\). For objectives diagonal in a simple eigenbasis of \(U\), averaging over its adjoint cyclic group preserves the feasible set and objective. The full linear SDP then reduces to an LP in \(q\) eigenweights. This generates symmetry-constrained seeds and full-region linear oracles for those seeds. Grid field arithmetic uses the absolute trace on \(\mathbb F_9,\mathbb F_{25},\mathbb F_{27}\).

[HEURISTIC] The torus search used 54 seeded starting objectives per row, recentering the linear objective at the resulting contraction for up to 12 iterations. A second search used unrestricted complex Hermitian matrices and split the spectral and MUB-measurement constraints. Its spectrum step is Euclidean projection onto \(0\le\lambda\le1,\sum\lambda=t\). In centered coordinates the measurement transform is an isometry onto the direct sum of the \(q+1\) zero-sum subspaces, so its cap projection reduces to \(q+1\) independent simplex projections of the deficits. The nonconvex splitting iteration used 3 or 4 starts and 165 or 300 iterations, depending on dimension. A separate rank-deficient scan first deleted torus eigenmodes and then used unrestricted low-rank alternating projections. Feasible factors were rationalized and checked. A failed finite search does not exclude that rank.

[PROVED] Every row carries exact primal and tangent dual certificates. The archived Hermitian Gaussian-integer \(M,Z_0\), nonnegative integer basis weights \(y_0\), integer \(\theta_0\), and common denominator \(s=2^{36}\) specify
\[
 K=(t/q)I+M/s,\quad Z=Z_0/s,\quad \theta=t/q+\theta_0/s,\quad y=y_0/s .
\]
The feasible lower bound on optimal purity is exactly \(t^2/q+\operatorname{tr}M^2/s^2\). The primary tangent dual equals \(t^2/q+(\theta_0t+a\sum y_0+\operatorname{tr}Z_0)/s\). These rounded witnesses have positive definite \(K\) and \(I-K\). The separate Gram files encode exactly deficient-rank feasible matrices \(K=tCC^*/\operatorname{tr}(C^*C)\) with Gaussian-integer \(C\). Each eigenvalue list in the JSON is displayed numerically. For primary certificates the exact spectrum is defined by \(\det(s(\lambda-t/q)I-M)=0\). For Gram files it consists of zeroes and the roots of \(\det(\lambda\operatorname{tr}(C^*C)I-tC^*C)=0\).

[PROVED] The checker uses integer root bracketing for \(t\), Gaussian-integer Bareiss elimination for the Sylvester tests, and rigorous sine/cosine intervals at denominator \(2^{50}\) to enclose the roots of unity. Every primal cap is checked by collecting integer coefficients of \(\psi(x)\). To verify the dual slack, round the sum of weighted projectors to a Gaussian-integer matrix at scale \(s\) and subtract its proved operator-norm error before checking positivity. These checks cover all 55 order/trace rows, including repeated trace values within orders nine and twenty-seven.

[FALSIFIED / BLOCKED] Outside the parity branch, no certificate of a global optimizer was obtained for the primary grid. The spectra in the data are feasible witnesses. The discrepancy between the global upper and the witnessed value prevents a conclusion about the limiting optimum defect fraction for prime or prime-power order.
