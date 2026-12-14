# Alternating shell gates

Fix \(D\ge2,\lambda>0\), a fixed integer \(\ell\ge3\), and \(a=a_t\) with \(t(1-a)\to\lambda\). The following finite Gibbs comb has a period-two schedule on its energy levels. Write \(u=t/K\), where \(K\) is even. All asymptotic comparisons first take \(t,K\to\infty\) at fixed limiting \(u>0\), then \(u\downarrow0\). For **every** forced input-sector word the error in its all-switch probability is \(O_{\ell,\lambda}(u^\ell)\) in this order of limits. On the all-excited input the deficit in the probability of *exactly one failure* is
\[
  \frac{\lambda e^{-\lambda}}{12}\,I_\ell u^2+o(u^2),
  \qquad I_\ell=\int_0^\ell\frac{f_\ell'(x)^2}{f_\ell(x)}\,dx>0 ,
\]
where \(f_\ell\) is the density of the sum of \(\ell\) uniforms on \([0,1]\). The full adaptive error is \(O_{\ell,\lambda}(u^2)\). Thus this particular nonstationary family achieves order \(\epsilon^{-1/2}\) in rate and cannot improve that order. For \(\ell=3\), \(I_3=4\sqrt3\,\operatorname{artanh}(1/\sqrt3)\). The exact identity for \(I_3\) follows from the locked spline derivative integral.

## Gates, physical resources and conditional paths

Put \(N=\ell K\) and \(m_h=[z^h](1+\cdots+z^K)^\ell\), zero off \([0,N]\). At \(hE\) use \(D^h t^3m_h\) microstates. The Gibbs level law is \(m_h/Z,\ Z=(K+1)^\ell\). At round \(j=0,\ldots,t-1\) call levels with \(h+j\) even active. At each edge \(\{h,h+1\}\) there is just one active endpoint \(b\). Use
\[
 n_{j,h}=\min\{t^3m_h,\ t^3m_{h+1},\ \lfloor a\,t^3m_b\rfloor\}
\]
matched labels at both ends. Complete the shell permutation by exchanging the two entire matched band sectors and fixing the unmatched microstates. For example, pair a length-\((h+1)\) base-\(D\) word on the ground side with its first digit in the excited band and the remaining length-\(h\) word in the bath. The dimensions on both sides of each matched label are \(D^{h+1}\). At absent edges there is no switch. Uniformly permute the labels at each level before the gate. For sector probes this gives switch probability \(n_{j,\min(h,h+e)}/(t^3m_h)\) for displacement \(e=+1\) on excited input or \(-1\) on ground input.

The core level mechanism is nonstationary. A switch preserves active/passive status at the next round, whereas a failure reverses it. Wherever clipping is absent, the two switch probabilities, up to a per-step floor error at most \(t^{-3}\), are
\[
 q_A(h,e)=a,\qquad q_B(h,e)=a\,m_{h+e}/m_h .
\]
The second is a full ratio; this is the source of the telescoping below.

Use the counted sector-to-quantum wrapper: pinch the incident band with a flat sign bit, swap its excited digit with a flat zero-energy digit, run the core, pinch the outgoing band with another flat bit, and swap back on the excited band. All operations conserve total energy. On each recorded sector path the data operation is the ideal one: a surviving excited digit returns unchanged including its reference correlations, absorption discards it, and emission gives a fresh flat digit. This follows because the pre-swap supplies precisely a flat sector probe to the core, independent of the stored input digit. Past spent registers may be traced for the analysis; physically they all remain in the bath. The external tester can retain quantum memory throughout.

To implement the fresh-permutation average without a fresh randomness assumption, record all \(4^t\) forced input/output word probabilities for each deterministic schedule of label permutations. Their mean is a convex combination of at most \(4^t+1\) schedules by eliminating affine dependences. Implement its weights \(w_i>0\) as Gibbs eigenvalues of a counted seed of energies \(-\ln(w_i)/\beta\). Since the wrapper fixes the conditional data maps, these coefficients reproduce the whole classical-sector comb also under feedback. Each deterministic system interaction is controlled by the unchanged seed. The total dimension is at most
\[
 (4D)^t(4^t+1)t^3\sum_{h=0}^N D^h m_h ,
\]
and the core includes \(D^N\) states at its top. Thus for this family the rate is between \((\ell/u)\log_2D\) and that number plus \(4+\log_2D+o_t(1)\). The displayed \(N\) is the core width; a nondegenerate program Hamiltonian can enlarge total energy span. The theorem concerns the counted dimension.

## Boundary estimates

Write \(d_h=1+\min(h,N-h)\). Constants in this proof may depend on \(\ell,\lambda\). One has
\[
 m_h\asymp d_h^{\ell-1},\qquad
 |\Delta m_h|\le C d_h^{\ell-2},\qquad
 |\Delta^2 m_h|\le C d_h^{\ell-3}
\]
for differences involving adjacent occupied levels, with a constant enlargement at the ends. Up to \(K\) the coefficients are \(\binom{h+\ell-1}{\ell-1}\); the upper end is their reflection. In the interior \(d_h\asymp K\); expand \((1-z^{K+1})^\ell/(1-z)^\ell\), multiplying by \(1-z\) or \((1-z)^2\) for the difference bounds. For the interior lower bound divide the coefficient formula by \(K^{\ell-1}\); the resulting splines converge uniformly to the positive \(f_\ell\) on compact interior subintervals by expansion of the finitely many truncated binomials. Positivity follows by convolution on the interior of the interval sum. These arguments also give \(m_{\lfloor Kx\rfloor}K/Z\to f_\ell(x)\) there.

Choose a fixed \(L>2\) large enough that at every level reachable from \(d_h>Lt\) both adjacent ratios are at most \(1+\lambda/(3t)\); this follows from the first-difference bound with \(d\ge(L-1)t\). For sufficiently large \(t\) both directions then avoid clipping. The total starting mass with \(d_h\le Lt\) is \(O(u^\ell)\). Discarding these starts costs this much for any one full-horizon event or tester. On good starts the exact path kernel and its unrounded version differ by at most \(t^{-2}\) in total variation even under feedback, by coupling up to the first difference. For fixed \(u\) these floor errors vanish.

## All switches versus a single failure

For an all-switch word of net displacement \(s\), the good-start contributions divided by \(a^t\) are \(m_h/Z\) on the initially active parity and \(m_{h+s}/Z\) on the other parity. The omitted boundary strips, shifted by at most \(t\), have mass \(O(u^\ell)\). Each parity has mass \(1/2+O(1/Z)\), by evaluating the generating function at \(-1\). This proves the uniform all-switch claim for arbitrary orderings of the signs. In particular quadratic loss on this event can be eliminated by changing the routing rule alone.

For the monotone upward input fix a unique failed switch, preceded by \(j\) successes and followed by \(k=t-1-j\) successes, and put \(b=1-a\). On the good starting levels the two contributions, before division by \(Z\), are
\[
 \begin{array}{ll}
 A:&a^{t-1}b\,m_h m_{h+j+k}/m_{h+j},\\
 B:&a^{t-1}(m_{h+j}-a m_{h+j+1}).
 \end{array}
\]
These formulas follow by multiplying the conditional probabilities on the two sides of the failure. For the second line one can sum over the entire translated half-lattice instead, with total absolute error \(O(u^\ell)+o_t(1)\) **after summing over all failure positions**. Indeed decompose its signed factor as \(b m_z+a(m_z-m_{z+1})\). The omitted strips have total mass \(O(u^\ell)\) and total first variation divided by \(Z\) at most \(C(1+t)^{\ell-1}/Z\). Multiply these bounds by \(tb=O(1)\) and \(t\), respectively. Outside the strips the extension adds zeros. The full half-lattice sum divided by \(Z\) is \(b/2+O(1/Z)\), with \(t/Z\to0\).

For the first line take the Riemann limit on the good strip and put \(s=j/K,\ v=k/K\). After the parity factor \(1/2\), its coefficient of \(a^{t-1}b\) is the integral of \(f(z-s)f(z+v)/f(z)\) on the shifted good strip, \(f=f_\ell\). Uniformity as \(j\) varies follows from uniform coefficient convergence on each trimmed compact set and uniform continuity there at fixed \(u\). Its expansion is
\[
 1-sv I_\ell+o(u^2),\qquad 0\le s,v\le u ,
\]
uniformly. Specifically the integrand expands as
\[
 f+(v-s)f'+\tfrac12(s^2+v^2)f''-sv(f')^2/f.
\]
At the two ends \(f\) is a constant times distance to the end to the power \(\ell-1\). On the retained strip the remainder there is bounded by \(C u^3 d^{\ell-4}\) for distance \(d\) from that end, by multiplying the two binomial expansions and using \(d\ge(L-1)u\). Its integral is \(O(u^3[1+|\ln u|])\) also for \(\ell=3\). In the interior, off the finitely many knot strips of width \(2u\), polynomial Taylor remainders are \(O(u^3)\). Across those strips the first derivative is Lipschitz and the quadratic remainder is bounded by \(C u^2\), giving \(O(u^3)\) after integration. Extending the four displayed terms to the full interval costs \(O(u^\ell)\) by the endpoint monomials. Both \(\int f'\) and \(\int f''\) vanish since \(f,f'\) vanish at both ends. Finally \(\sum_{j=0}^{t-1} j(t-1-j)=t(t-1)(t-2)/6\). Combining both parities, \(tba^{t-1}\to\lambda e^{-\lambda}\) gives the stated deficit relative to the target probability \(tba^{t-1}\). Counting output sectors on this fixed input is a static diamond test.

## Full adaptive upper bound for this schedule

At a good initial level use the signed slope \(z_h=(m_{h+1}-m_{h-1})/(2m_h)\). At any reachable level \(g\), the preceding difference estimates give
\[
 |m_{g+e}/m_g-1-ez_h|\le C(t+1)/d_h^2,\qquad |z_h|\le C/d_h .
\]
For example, the one-step centered difference in the logarithmic slope is bounded by a second difference divided by \(m_g\) plus a product of first differences divided by adjacent masses, both \(O(d_h^{-2})\). Telescope over at most \(t\) steps. Freeze the passive switch probabilities to \(a(1+e z_h)\) and keep the active ones \(a\). Increase \(L\) if necessary so these are probabilities. Including the active/passive bit as an internal record which toggles exactly on failure, the conditional laws couple up to a first disagreement of probability \(O(t^2/d_h^2)+t^{-2}\). Conditional data maps are identical, also for coherent testers.

Because \(N\) is even, reflection \(h\mapsto N-h\) preserves initial phase and weight, and reverses \(z_h\). A frozen round on the data and classical phase bit is affine in \(z_h\). Its derivative has diamond norm at most two: on the passive part it is \(a\) times a signed difference of the two fixed instruments, with the sign determined by the pinched input sector; equivalently group the positive and negative branches into two trace-nonincreasing maps. On the active part the derivative vanishes. In the tester's multilinear expansion all odd degrees cancel between the two reflected starts. The trace norm of the remaining difference from the zero-slope tester is at most \((2t|z_h|)^2\exp(2t|z_h|)\). At zero slope the observed process is the independent target regardless of the hidden phase bit. Averaging uses \(\sum_h (m_h/Z)d_h^{-2}\le C/K^2\) for \(\ell\ge3\), from summing \(d_h^{\ell-3}\). Add the bad starting mass. Together with the one-failure lower bound this proves the claimed order. A bounded \(K/t\) subsequence at errors tending to zero would also contradict the locked unrestricted rate divergence, by the displayed dimension bound.
