# A nonreciprocal Gibbs comb with cubic adaptive error

For the unrestricted physical model in the directive, every \(D\ge2\), every fixed \(0<\lambda<\infty\), and every \(a_t=1-\lambda/t+o(1/t)\) satisfy
\[
 \mathcal R_{\beta}(\lambda,\epsilon)\le
 \mathcal R^{\rm ad}_{\beta}(\lambda,\epsilon)
 \le 4+\log_2 D+C_\lambda\log_2(D)\epsilon^{-1/3}
\]
for sufficiently small fixed \(\epsilon>0\). In particular the unrestricted upper bound is \(o(\epsilon^{-1/2})\) at fixed \(D,\lambda\). An order-four discrete spline suffices. The inverse-square-root converse for stationary **reciprocal** switch transfers does not apply to these shell gates.

## Integer flows and the same unitary for both directions

Use the level multiplicities \(m_h\), \(Z=(K+1)^\ell\), \(N=\ell K\), \(d_h=1+\min(h,N-h)\) of the alternating-schedule proof, with \(\ell=4\). Write \(b=1-a_t\) for the failure probability, \(a=a_t\), and \(u=t/K\). At each occupied level use two types, \(A,B\), each with \(M_h=t^3m_h\) labels and \(D^h\) digits per label. The Gibbs start assigns mass \(m_h/(2Z)\) to each type at that level. The type is a physical two-valued multiplicity, with equal energy for both values.

On incident level \(h\) and input sector with switch displacement \(e=\pm1\), put \(h'=h+e\) and
\[
 s=\min\{\lfloor a M_h\rfloor,M_{h'}\},\qquad
 s'=\min\{\lfloor a M_{h'}\rfloor,M_h\}.
\]
Absent levels have zero labels. Match \(s\) incident \(A\) labels on the switched branch to type \(A\) at \(h'\), and \(s'\) incident \(B\) labels to type \(B\) there. The opposite incident sector uses the opposite orientation of this same edge and hence interchanges \(s,s'\). The unswitched branch at \(h\) therefore has row sums \(l=M_h-s,\ r=M_h-s'\) and **column sums \(r,l\)**. With rows and columns in \(A,B\) order, use the integer table
\[
 \begin{pmatrix} x & l-x\\ r-x & x\end{pmatrix},\qquad x=\min(l,r).
\]
It is nonnegative and uses every incident and every outgoing label exactly once across the two branches. Each specified source and destination cell has the same microscopic dimension: a label at input sector \(i\in\{0,1\}\) and height \(h\) occupies \(D^{h+i}\) joint states, and this total-energy exponent is unchanged. Partition and biject matching cells, for instance lexicographically on the joint digits. This gives a single basis permutation in each total-energy shell, including the unpaired edges. Its inverse exists; it is unnecessary for the inverse to coincide with the forward permutation. In particular the switched counts associated with a given type in opposite directions differ when \(s\ne s'\).

Before each use uniformly permute the labels inside each \((h,\text{type})\), independently in the averaging construction. The new level and type now follow the stated table for every conditioned sector history. Use complete label cells in the partitions, so the decision does not inspect the digits. The two phase bits and data digit per use and the finite Gibbs program implementing the permutation average are exactly as in the accompanying thermal proof. Equivalently, the wrapper replaces incident excited data by a flat probe, while retaining the actual digit for its correct conditional output. There is no clean memory, work reservoir, input readout, or uncompensated change of bath Hamiltonian. The counted dimension is at most
\[
    (4D)^t(4^t+1)\,2t^3\sum_{h=0}^N D^h m_h.
\]
The same shell routing rule is used at every time. In the interior its normalized upward success matrix on the two types is \(\operatorname{diag}(a,a m_{h+1}/m_h)\). Its Gibbs adjoint downward from \(h+1\) has entries \(\operatorname{diag}(a m_h/m_{h+1},a)\); the physical downward transfer has the opposite order. This distinction persists even when the random label mixing is represented exactly.

## Comparison on switch and failure records

Fix an incident sector word and a prescribed switch/failure record. Conditional on its initial height its full sequence of heights is determined. Let \(J\) be its number of failures; the ideal record mass is \(p=a^{t-J}b^J\). Take a good initial height \(d_h>Lt\), with fixed \(L=L_\lambda\) large enough as in the alternating-schedule proof. On every reachable edge the two ratios needed for both matches avoid clipping. Temporarily use the unrounded real counts. On each input at current height \(g\) put \(r=m_{g+e}/m_g,\ z=(a/b)(r-1)\), and \(d=(1,-1)^\top\). Divide the actual per-record transfer by its ideal probability, acting on row type masses from the right. For a success the relative matrix is \(M_1=\operatorname{diag}(1,r)\). For a failure it is
\[
 M_0=\underbrace{\begin{pmatrix}1&0\\-z&1\end{pmatrix}}_{S_0}
          -z_+\, d d^\top,\qquad S_1=M_1.
\]
Indeed if \(z>0\) the physical failure matrix is \(\left(\begin{smallmatrix}1-z&z\\0&1-z\end{smallmatrix}\right)\); for \(z\le0\) it is \(S_0\). The good-strip bounds ensure \(|z|<1\) by increasing \(L\). Only the auxiliary \(S_0\) can have a negative entry. All physical gates use the preceding integer table.

For the signed comparison \(S\), write \(s_j\) for the cumulative displacement through round \(j\), with \(s_0=0\); use indices \(j=1,\ldots,t\). At initial level \(h\) the signed contribution divided by \(p\) is exactly
\[
 \frac{1}{2Z}\left[
 m_h+m_{h+s_t}-\frac{a}{b}
 \sum_{j\ {\rm failure}}
   (m_{h+s_{j-1}+e_j}-m_{h+s_{j-1}})
 \right].                                                    \tag{1}
\]
The path can stay in \(A\), stay in \(B\), or go from \(B\) to \(A\) precisely once. While in \(B\), success ratios telescope since failures do not move the height. The off-diagonal failure term is exactly the displayed first difference. Extending **the numerator formula** to all integer starts (also outside physical support) gives total one after summation in \(h\): both translated mass sums equal \(Z\) and every first-difference sum vanishes. No signed inverse probabilities are assigned to zero-mass physical levels.

For the good-start sum, the difference from one is bounded in absolute value by \(C_\lambda (1+J)u^\ell\) for large \(t\), uniformly in both words. To see this, the missing nonzero summands of any translated mass are within \((L+2)t+2\) of an end of the support. Their total divided by \(Z\) is \(O(u^\ell)\). On the same strips the summed absolute first differences divided by \(Z\) are at most \(C t^{\ell-1}/Z\), using the endpoint binomial bound. Multiply by \(a/b\le C_\lambda t\) and sum \(J\) times. The total physical probability of a bad start is also \(O_\lambda(u^\ell)\), independent of all inputs.

## Why positivity costs cubic error

At a good initial height \(h\) write \(v_h=t/d_h\). Each success matrix differs from \(I\) in spectral norm by at most \(C/d_h\). Each physical or signed failure matrix differs by at most \(C_\lambda t/d_h\). Thus any partial product \(P\) of the physical matrices, and any partial product of their signed comparisons, obeys
\[
 \|P-I\|\le X e^X,\qquad X=C_\lambda(1+J)v_h.
\]
This follows by multiplying the \(1+\|M-I\|\) factors and subtracting one, with no lower bound on record probabilities involved. Telescope the difference of the two full products, with physical prefix \(P\) and signed suffix \(Q\). Each nonzero insertion is the rank-one term \(-z_+dd^\top\) at a failure. For the initial type row \(l=(1/2,1/2)\) and the final column \({\bf1}=(1,1)^\top\), its scalar contribution is exactly
\[
 -z_+\,[l(P-I)d]\,[d^\top(Q-I){\bf1}] .
\]
Both cancellations are required. The insertion is \(O_\lambda(v_h)\) and the two brackets are each \(O(Xe^X)\). The entire relative record error at that height is at most
\[
 C_\lambda J(1+J)^2 v_h^3\,\exp(C_\lambda(1+J)v_h).
                                                               \tag{2}
\]
The bound is uniform over all incident sector words, including words chosen using earlier data.

For precision about adaptive testing, fix a complete flip word first. The wrapper's conditional input-sector instruments generate positive final tester operators indexed by the incident sector word; their traces sum to one, because at each node the prescribed flip supplies the trace-preserving conditional data operation after the input-sector measurement. Ideal and physical final states use these same operators, with coefficients equal to the corresponding forced-word record probabilities. Consequently an absolute coefficient bound of the form \(p C(J)\) contributes at most \(\mathbb E C(J)\) in trace norm, where \(J\sim\operatorname{Bin}(t,b)\). Bad actual starting mass is bounded directly as a positive subcomb, without an individual record estimate. For every fixed \(c>0\), \(\mathbb E e^{cJ}=(1+b(e^c-1))^t\le\exp(tb(e^c-1))\). Since \(tb\to\lambda\) and \(v_h<1/L\), (2) contributes at most \(C_\lambda v_h^3\) at a good level. The signed boundary error from (1) contributes \(O_\lambda(u^\ell)\). Rounding \(s,s'\) alters each row's physical outcome/type law in total variation by \(O(t^{-3})\) on the good region: the changes of the successive minima in the failure table are at most one label, and \(M_g\ge t^3\). First-disagreement coupling costs \(O(t^{-2})\) over the horizon.

For \(\ell=4\), \(\sum_h(m_h/Z)d_h^{-3}\le C/K^3\) since \(m_h\le C d_h^3\) and \(Z=(K+1)^4\). The half strategy error is therefore at most \(C_\lambda(u^3+u^4)+O(t^{-2})\). Choose \(K\) as the next even integer above \(c_\lambda t\epsilon^{-1/3}\), with fixed \(c_\lambda\) sufficiently large; take \(t\to\infty\) first. Superposed inputs, counted seed, phase controls and spent registers are already covered by the wrapper. The dimension estimate gives the theorem.

For a literal order-three initializer, summing only the good strip gives \(C K^{-3}[1+\ln(K/t)]\) in place of \(C K^{-3}\), by the harmonic sum from \(Lt\) to \(3K/2\). This gives rate \(O_{\lambda,D}((\ln(1/\epsilon)/\epsilon)^{1/3})\), also strictly below inverse square root. The fourth spline order removes this endpoint logarithm.

## A matching diagnostic inside this construction

At \(\ell=4\) the monotone upward probe and the event of exactly one failed switch detect the third-order error of this specific rule. In the stated order of limits the target probability minus the physical probability is
\[
 \frac{e^{-\lambda}}{12}\,u^3
     \int_0^4 (f_4')_+\,(f_4'/f_4)^2\,dx+o(u^3).
\]
The coefficient is finite and at least \(3e^{-\lambda}/8\): on \(0<x<1\), \(f_4=x^3/6\) and \((f_4')^3/f_4^2=9/2\). Thus the new rule has cubic order for the full static and adaptive error. This lower statement is restricted to the constructed family.

For a failure with \(j\) upward successes before it and \(k=t-1-j\) after it, put \(g=h+j\). The single telescope insertion, weighted by \(p m_h/Z\), gives signed minus physical mass on good starts precisely
\[
 \frac{a^t}{2Z}\sum_{g:\,g-j\ {\rm good}}(m_{g+1}-m_g)_+
 \frac{(m_{g-j}-m_g)(m_g-m_{g+k})}{m_g^2}.
\]
Indeed the prefix and suffix have success diagonals \(1,m_g/m_{g-j}\) and \(1,m_{g+k}/m_g\), respectively. Summing (1) over good starts differs from the ideal by \(O(u^4)\) for this event after summing over the failure position; the physical bad starts also cost \(O(u^4)\). At fixed \(u\) the difference formula divided by \(a^t/2\) has Riemann limit per position with a factor \(1/K\), using \(K^2\Delta m_{\lfloor Kx\rfloor}/Z\to f_4'(x)\) uniformly on compact interior sets, by the same first-difference binomial formula. With \(s=j/K,\ v=k/K\), the remaining integral equals
\[
 s v \int_0^4(f_4')_+(f_4'/f_4)^2\,dx+o(u^2)
\]
uniformly in the failure position. On any fixed compact inside \((0,4)\), the two differences of \(f_4\) have uniform first-order expansions. On the retained endpoint strips, \(f_4\) is a reflected cubic monomial; for \(d\ge(L-1)u\) each relative difference is bounded by \(C s/d\) or \(C v/d\), and \(|f_4'|\le C d^2\). Thus the integrand divided by \(sv\) is uniformly bounded there, including in the shrinking part of the strips (when \(sv=0\) the integrand is zero). Taking the strips' widths arbitrarily small proves the uniform expansion and convergence of the coefficient. Its integrand is positive on the first spline interval. Summing \(sv/K\) over \(j\) gives \(u^3/6\) in the horizon limit. This establishes the formula without a numerical extrapolation.

**Limitation.** The new nonreciprocal construction falsifies a universal \(\Omega(\epsilon^{-1/2})\) converse at finite positive Poisson intensity. The unrestricted lower bound of order \([\ln\ln(1/\epsilon)]^2\) still leaves a gap. No claim of unrestricted optimal cubic order or of an arbitrary-order hierarchy is made.
