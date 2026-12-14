# A polylogarithmic Gibbs bath rate at finite Poisson intensity

Fix \(D\ge2,\ 0<\lambda<\infty\), and \(t(1-a_t)\to\lambda\). In the full sequential thermal model, including adaptive testers,
\[
 \mathcal R_\beta(\lambda,\epsilon)\le\mathcal R_\beta^{\rm ad}(\lambda,\epsilon)
 \le 2+\log_2 D+
 O_\lambda\!\left(\log_2 D\,
 \frac{[\ln(1/\epsilon)]^2}{\ln\ln(1/\epsilon)}\right)
\]
as \(\epsilon\downarrow0\), with \(t\to\infty\) first. No fresh bath or program is supplied between calls. The number of logical record labels is polynomial in \(t\) at each fixed tolerance; it is not held fixed in this theorem.

## The two families of labels

Write \(a=a_t,\ b=1-a,\ p(1)=a,\ p(0)=b\); a bit equal to one means a switch. Extend \(p\) multiplicatively to words. Write \(J(w)\) for the number of zeros in \(w\). Let \(L\ge1\) be a failure cutoff. At the cut after \(j\) uses, \(A\) labels specify a future word \(v\) of length \(t-j\); \(B\) labels specify a past word \(u\) of length \(j\). Keep words with \(J\le L\). All labels refer to one physical space whose partition is specified in advance at every cut. A designated path stays in \(B\), stays in \(A\), or crosses once from \(B\) to \(A\). A label in \(A\) supplies switches in forward order. A label in \(B\) certifies the switches that produced it in reverse order. No observed input is used to select the gate.

Set
\[
 \mu=[32(L+tb+1)]^{-1},\quad
 \alpha_j=\tfrac12-\tfrac12\mu tb+2j\mu b,\quad
 \beta_j=1+\mu tb-\alpha_j .
\]
At energy \(hE,\ 0\le h\le N\), start with the following real label counts (the integer construction is below):
\[
 A_{j,v}(h)=p(v)(\alpha_j-\mu J(v))m_h,\qquad
 B_{j,u}(h)=p(u)(\beta_j-\mu J(u))m_h.
\]
The multipliers after removing \(p\) and \(m_h\) lie between \(1/4\) and \(3/4\) on retained words and their one-bit extensions, for all sufficiently large \(t\). With all words included *formally*, the two totals add to \(m_h\) because the mean of \(J\) in a length-\(n\) word is \(nb\). Some of those formal counts can be negative; none of them is physically allocated.

Let \(Z=\sum m_h,\ \kappa=\mu b/16,\ m_h=(1+\kappa)^{\min(h,N-h)}\), and extend \(m\) by zero outside the ladder. Real counts are allowed in the interim algebra; the Gibbs multiplicities used in the simulator are integers.

## Common-shell equations

At the next round the incident sector bit \(x\in\{0,1\}\) has potential displacement \(e=2x-1\). On branch \(f\) the outgoing sector is \(y=x\mathbin{\mathrm{xor}}f\) and the new height is \(h+ef\). Consider a total-energy shell in which *both* incident sectors exist. Every incident \(A\) label with word \(fv\) must land in outgoing \(A_v\) following its prescribed \(f\). Conversely every outgoing \(B\) label with word \(uf\) must come from incident \(B_u\) on its specified \(f\). These two requirements fix entire sources and entire destinations, respectively.

Define \(k_1=\mu b,\ k_0=\mu b+2\mu\). For a crossing indexed by \(u,f,v\), set
\[
 P=\alpha_j-\mu J(v),\quad Q=\beta_{j+1}-\mu J(u),\quad
 c=(P-Q+k_1)/2,\qquad d=-(P+Q+k_1)/2.
\]
Prescribe the following label flow from \(B_u\) to \(A_v\):
\[
 T_{ufv}(h,e)=p(u)p(v)
 \left[p(f)k_f m_h+a\,q_f(m_{h+e}-m_h)\right],
 \qquad q_1=c,\ q_0=d.                                      \tag{1}
\]
In particular a failure can transfer appreciable mass *per failed record*. The nonstationary partitions pay for this transfer. Since \(|c|,|d|\le1\), \(|m_{h+e}-m_h|\le\kappa m_h\), \(a\ge1/2\) eventually, and \(p(f)k_f\ge \mu b/2\), each bracket is at least \((\mu b/4)m_h\). All retained flows are positive.

Here is the capacity check for a single common unitary. Fix \(h,e,u\). After reserving both reverse-certified \(B\) children, the available input count, allowing the formal extra child with \(J=L+1\), is
\[
 p(u)\,[3\mu b m_h-a Q(m_{h+e}-m_h)] .
\]
This follows by subtracting \(a p(u)Q m_{h+e}+b p(u)(Q-\mu)m_h\) from \(B_{j,u}(h)\). For **each** \(v\), summing (1) over \(f\) gives \(p(v)\) times this availability: \(ak_1+bk_0=3\mu b,\ c+d=-Q\). Conversely fix output sector \(x\) at \(h\) and suffix \(v\). Its incident sources are the unswitched \(x,h\) and the switched opposite sector at \(h+e\). Subtracting their prescribed \(A\) counts from \(A_{j+1,v}(h)\) leaves
\[
 p(v)\,[3\mu b m_h-a P(m_{h+e}-m_h)] .
\]
The two crossing contributions for each \(u\) give \(p(u)\) times this availability because the switched source is at \(h+e\) and \(k_1-c+d=-P\). Truncation drops nonnegative children and multiplies crossing sums by probabilities at most one. Hence both capacities hold simultaneously. Checking only the forward row equation would not suffice.

## Bounded truncation and integer unitaries

Set \(\Lambda=2\lambda+1\), so \(tb\le\Lambda\) and \(tb\ge\lambda/2\) eventually. For a cutoff \(L\) sufficiently large relative to \(\Lambda\), let \(\delta_L=(1+\Lambda)(e\Lambda/L)^L\). If \(J\sim{\rm Bin}(n,b),\ n\le t\), then \(\Pr(J>L)\le(e\Lambda/L)^L\), by the exponential moment bound. Also \(\mathbb E[J{\bf1}_{J>L}]=nb\,\Pr({\rm Bin}(n-1,b)\ge L)\le\Lambda(e\Lambda/L)^L\). Thus the total retained \(A,B\) counts at any cut are at most \((1+2\delta_L)m_h\), by bounding the absolute discarded formal mass in each family. Take \(\delta_L\le1/8\).

Use scale \(S=t^{3L+10}\). The physical number of labels at \(h\) is \(n_h=\lceil S(1+2\delta_L)m_h\rceil\), with \(D^h\) digit states per label. At every cut allocate the floors of \(S A_{j,v}\) and \(S B_{j,u}\) and use the remainder as unused labels. Round each retained crossing to \(\lfloor (1-t^{-2})S T_{ufv}\rfloor\). The deterministic \(A\) sources and the reverse-certified \(B\) destinations keep their *entire* allocated sizes. For example a floored \(B\) source loses less than one label, and flooring its reserved children only increases its residual capacity. Shrinking its crossing flows saves at least
\[
 t^{-2}S\,p(u)(\mu b/4)m_h(1-\delta_L)
\]
by retaining even just the \(f=1\) sum over suffixes. The analogous saving on a receiving \(A\) cell uses the failure sum over prefixes at that height. For fixed \(L,\lambda\), all retained word probabilities satisfy \(p(u)\ge c_{\lambda,L}t^{-L}\) since \(a^t\) stays positive. With \(m_h\ge1\), these savings exceed one for all sufficiently large \(t\). The real capacity inequalities therefore survive integer rounding. This argument does not require rational \(a\) or exponentially precise spectral weights.

Within each shell partition the input and output cells according to those integer counts. Fill the remaining transportation table by pairing unused input and output intervals in any fixed order; their totals agree because both sides are the entire same energy shell. Each physical label interval of length one counts \(D^{h+x}=D^{h+ef+y}\) joint basis states, so a bijection on equally sized intervals, with the joint digits matched lexicographically, is a genuine energy-preserving unitary. At each of the two one-sector boundary shells choose identity. Which intervals encode which words changes with the predetermined round, including for idle or boundary labels. No reinitialization or change of Hamiltonian occurs.

## Record accuracy, including feedback

Fix the complete incident word and flip pattern \(w\) with \(J(w)\le L\). Let \(s_i\) be cumulative actual displacement through step \(i\). Start at a good height \(h_0\in[t+1,N-t-1]\), ensuring every required shell is two-sided. A designated no-crossing \(A\) path contributes its initial label count. A no-crossing \(B\) path contributes its *final* count at \(h_0+s_t\). An individual one-crossing path contributes the crossing count at its cut height \(h_0+s_j\). All are divided by the common Gibbs label normalization \(\sum_h n_h\). To check the reverse statement, flat incident sector and Gibbs microstates have equal mass per joint microstate within each shell, after removing the common label normalization. On any prescribed \(B\) prefix the whole destination cell comes from the prescribed source and the prescribed sectors. Tracing the emitted digit restores uniform mass per label in this whole cell. Induction backward identifies every such source history. After crossing, every source in the chosen \(A\) suffix supplies all its prescribed flips. These designated trajectories are disjoint in the basis permutation. Arbitrary completion can add probability but cannot subtract it. This is a CP subbranch on the lifted sector records.

For the formal unrounded sum over **all integer** \(h_0\), use the expressions only as translated sequences, without assigning physical states off the ladder. Divide each contribution by \(p(w)\). Initial and final sums are \(Z(\alpha_0-\mu J)\), \(Z(\beta_t-\mu J)\). At a crossing they are \(Z k_f\): \(m_{h+s_j+e}-m_{h+s_j}\) sums to zero, and the prefix/suffix word probabilities cancel. Hence the total is exactly \(Z\), by
\[
   \alpha_0+\beta_t=1-\mu tb,\qquad \sum_{j=1}^t k_{w_j}=\mu tb+2\mu J(w).
\]
This is a separate identity for every forced input word and each retained record.

For clarity, choose \(N\) even and \(N/2>2t+4+2/\kappa\), and put \(\theta=(1+\kappa)^{-(N/2-2t-4)}\). On omitting bad starting heights, the mass of any shifted \(m\) lost in those sums is at most \(C Z\theta\); the total absolute first differences lost are at most \(C\kappa Z\theta\). Indeed the omitted nonzero terms lie within \(2t+3\) sites of either end, counting a jump from zero to one outside support. The geometric sums there are bounded by \(2(1+\kappa)^{2t+4}/\kappa\); total variation by \(4(1+\kappa)^{2t+4}\). The geometric sum up to the midpoint gives \(Z\ge c(1+\kappa)^{N/2}/\kappa\). After the division by \(p(w)\), the gradient terms cost at most \(C\kappa\theta(t+J/b)\le C'\theta\), because \(\mu(tb+L)\le1/32\). The mass terms cost at most \(C'\theta\) too. The constants here are absolute.

The crossing shrink costs \(O(t^{-2})\) relative to \(p(w)\) by the same absolute mass and difference estimates (on the whole ladder the variation sum is at most \(C\kappa Z\)). Floors cost at most \((N+1)(t+2)/(S Z p(w))=o_t(1)\), since \(Z\ge N+1\). The physical normalization obeys \(\sum n_h\le SZ(1+2\delta_L+S^{-1})\). Uniformly in both words with \(J\le L\) the physical coefficient therefore dominates
\[
                 p(w)\,[1-C(\delta_L+\theta)-o_t(1)] .        \tag{2}
\]

To lift (2), use one flat zero-energy \(D\)-level digit and two independent flat phase bits per use, all kept to the end. Pinch the incident band, swap its possibly entangled excited digit into the flat register, run the conserving core on the resulting flat sector probe, pinch the emitted band, and swap back if excited. On each forced sector/flip history the data operation is exactly the target conditional data operation. A surviving excited digit is returned coherently; an emitted new digit is flat. The core decisions inspect only labels. For a fixed flip word, the tester's final positive operators summed over incident words have trace one, since pinching the incident bands is an instrument and the prescribed conditional data maps preserve trace. Thus ideal and physical final states share a positive substate of trace at least \([1-C(\delta_L+\theta)-o_t(1)]\Pr({\rm Bin}(t,b)\le L)\), for every adaptive tester. Half trace distance is at most the missing mass. No signed comparison is physically executed.

## Rate and scope

**Quantum implementation detail.** The two conditional swaps exchange digits only within the excited band, so each commutes with total energy even though its auxiliary digit has zero Hamiltonian. Each pinch is controlled by an independent flat, zero-energy phase bit, retained thereafter. At a two-sided shell \(H=h+x\), a flat input digit and a full Gibbs label have weight \(1/(D^H\sum n_h)\) per joint basis state. Tracing the emitted core digit of dimension \(D^y\) gives \(1/(D^{H-y}\sum n_h)\) per destination bath basis state. This proves the flat-cell transfer used in reverse certification. The actual output digit comes from the saved auxiliary register when the output is excited. If the input was ground, this register is independent and flat. If the input was excited, it still holds the original data, including its tester correlations. At an excited-to-ground switch it retains those spent data in the counted bath and never acts again.

The same routing bounds allow coherent unitaries on a routed interval in place of its basis bijection: use any unitary between the equal-dimensional joint spaces of that designated interval, separately for each fixed source cell, destination cell and sector pair. A flat complete reverse-certified destination has the same flat preimage on its whole prescribed incident portion; positivity lets this component be followed separately in the forward proof. All incident states on a forward-certified cell lead to its assigned sector and next suffix cell. After crossing, later data swaps keep the released data independent of the core conditional on the sector record. This variant can mix labels and digits coherently inside an interval. The permutation choice already proves the upper bound.

Choose \(L\) so \(C\delta_L\le\epsilon/4\), increasing the absolute multiplier to cover all the preceding losses. One may take \(L=O_\lambda(\ln(1/\epsilon)/\ln\ln(1/\epsilon))\) by taking logs of \(\delta_L\). Choose \(N\) so \(C\theta\le\epsilon/4\); since \(\ln(1+\kappa)\ge\kappa/2\) and \(\kappa^{-1}=O_\lambda(t(L+1))\), this requires \(N/t=O_\lambda((L+1)\ln(1/\epsilon))\). Leave slack so (2) meets the tolerance for all sufficiently large horizons. The total counted dimension is \((4D)^t\sum_h D^h n_h\). At fixed tolerance, \(\ln S=O_L(\ln t)\), \(\ln(N+1)=O_\epsilon(\ln t)\) and \(\ln\max_h m_h\le\kappa N/2=O_\lambda(1+\ln(1/\epsilon))\) for the chosen width. Taking \(t\to\infty\) proves the stated rate. There is no additional permutation seed, work reservoir, or system-facing circuit-depth assumption.

**Limitation.** A cube-root lower bound for unrestricted classical conserving permutations is false. The construction uses growing record spaces and a nonstationary partition, so it does not decide the optimal exponent for every stationary router with a fixed number of types. The sharp unrestricted order remains between the locked squared iterated logarithm and this polylogarithmic upper bound.
