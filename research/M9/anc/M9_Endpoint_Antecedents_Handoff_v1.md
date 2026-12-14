# M9 F07 endpoint-converse antecedents: exact Thread 3 handoff

## Ownership and scope

This handoff supplies the original lower-bound antecedents 3C.6 and 3K.5, their one-use shell/energy-test dependencies, and the 3P.1 cross-index. It does not edit M9, reproduce the shared-pool upper construction, or add another baseline result count. All original files are unchanged. The source proof texts are recovered, with their fixed-instance and horizon-first qualifications retained.

The general cut statement and the sharper two-band translation statement are separate retained antecedents. The first gives the explicitly displayed continuous energy-width bound. The second gives the integer ceiling and the continuous lower bound used in frozen M9 Theorem 1.2 / F07.

## Exact model and error convention

Fix a finite system Hamiltonian \(H_S\) and \(\beta>0\). A finite bath of total dimension \(s_N\) starts in its Gibbs state, independently of all system inputs and testers. Each round couples the current system to that same bath by a prescribed total-energy-conserving unitary. The output leaves after its round. All finite bath, seed, control and discarded registers are included in the counted dimension. Intermediate bath correlations are allowed; no uncounted fresh reservoirs are allowed.

For the static model, error is half-diamond distance for the complete product target on arbitrary joint inputs and references. For the adaptive model, error is half strategy-norm distance against causal testers. The nonadaptive energy-subspace test below belongs to both test classes. The lower argument also applies to a collective conserving unitary, so it does not impose reciprocity of elementary couplings.

The joint population table is \(P_{ij}=\pi_jW_{ij}\), with \(\pi_j=e^{-\beta E_j}/Z_S\); the original shell definitions and shell-flow argument are included below before their use in the cut bound.

For a Gibbs-balanced cut, \(P_A,P_B\) commute with \(H_S\), have equal nonzero Gibbs weight, and the target transfers the normalized conditional Gibbs input on \(A\) into \(B\) with certainty (or with the specified near-saturation probability). Let \(\mu_A,\mu_B\) be their conditional energy laws,
\[
\Delta_{AB}=\left|\mathbb E_{\mu_B}E-\mathbb E_{\mu_A}E\right|>0,
\qquad H=\max E_j-\min E_j.
\]
For each fixed tolerance and intensity, the horizon limit is taken first. The bath may depend on the horizon and tolerance. There is no asserted uniform convergence rate for a simultaneous horizon/error/intensity limit.

## Original shell-capacity and bounded-energy-test proofs

### 3C.1 General thermal shell-flow theorem

**[PROVED]** Let the system have arbitrary finite energy levels \(E_j\), with degeneracies represented by repeated basis indices, and Gibbs populations

\[
\pi_j=\frac{e^{-\beta E_j}}{Z_S}.
\]

Let a finite bath have Gibbs energy distribution \(w(e)\), including its energy multiplicities. For each total energy \(u\), define the system-coordinate shell masses

\[
v_j(u)=\pi_jw(u-E_j).
\]

For every strictly energy-conserving joint unitary, the classical joint transition law has a decomposition

\[
\boxed{
P^\Psi=\sum_u X(u),
\qquad
X(u)\ge0,
\qquad
X(u)\mathbf1=X(u)^\top\mathbf1=v(u).
}
\]

### Proof

**[PROVED]** In a joint total-energy shell, every system–bath basis vector has the same Gibbs weight,

\[
\frac{e^{-\beta u}}{Z_SZ_B}.
\]

The squared moduli of the unitary entries form a doubly stochastic microstate transition matrix in that shell. Aggregate its entries according to the input and output system indices. Unitarity gives both shell marginals \(v(u)\)\.

This is the population-level counterpart of Thread 1's use of the same microscopic amplitudes in its forward and reverse Choi constructions. The Gibbs weighting now makes the forward and reverse microstate weights agree within each conserved shell.

**[PROVED]** The convex hull of all attainable population tables for a fixed bath equals the sum of these shell transportation polytopes.

Indeed, after dividing by the common shell Gibbs weight, the margins are integers. Integral transportation vertices are realized by microstate permutations. Conversely, every unitary-induced table satisfies the transportation constraints.

This equality concerns the convex hull of population tables; arbitrary convex weights may require an additional counted classical seed to implement them physically.

### Exact shell dual

**[PROVED]** For an arbitrary real transport cost \(C\), every attainable joint table obeys

\[
\langle C,P^\Psi\rangle
\le
\sum_u
\min_{\alpha(u),\gamma(u)}
\left\{
\langle\alpha(u)+\gamma(u),v(u)\rangle:
\alpha_i(u)+\gamma_j(u)\ge C_{ij}
\right\}.
\]

This follows from finite transportation duality.

If \(\Psi\) approximates a target channel \(\Phi\) within half-diamond error \(\epsilon\), with target joint table \(P\), then

\[
\boxed{
\langle C,P\rangle
\le
\sum_u h_{\mathcal T(v(u))}(C)
+\epsilon\sum_j\pi_j
\big(\max_i C_{ij}-\min_i C_{ij}\big).
}
\]

Here \(\mathcal T(v)\) is the transportation polytope with both margins \(v\)\.

This produces a general finite-resource converse valid for arbitrary energy degeneracies and nonuniform energy gaps. It is a support-function certificate, not merely a Kraus-rank bound.

### 3C.2 The balanced-cut convolution obstruction

**[PROVED]** For subsets \(A,B\) of system basis states, let

\[
x_{BA}=\sum_{j\in A,\ i\in B}P_{ij}.
\]

Define

\[
v_A(u)=\sum_{j\in A}v_j(u),
\qquad
v_B(u)=\sum_{i\in B}v_i(u).
\]

The shell theorem gives

\[
\boxed{
x_{BA}-\pi(A)\epsilon
\le\sum_u\min\{v_A(u),v_B(u)\}.
}
\]

This inequality holds for every bath and every energy-conserving approximant.

Now suppose the target has a saturated balanced cut\:

\[
\pi(A)=\pi(B)>0,
\qquad
x_{BA}=\pi(A).
\]

Thus every input in \(A\) goes into \(B\) with probability one, and both sets have the same Gibbs mass.

Let \(\mu_A,\mu_B\) be their normalized Gibbs energy distributions. Then

\[
\boxed{
\epsilon\ge
\operatorname{TV}(w*\mu_A,w*\mu_B).
}
\]

**[PROVED]** This generalizes the balanced two-band shift obstruction. It replaces a single translated bath distribution by two convolutions with arbitrary conditional system-energy distributions.

No common gap, regular ladder or integer degeneracy ratio is required.

### 3C.3 General exponential thermal dimension converse

**[PROVED]** Suppose the saturated balanced cut has nonzero energy contrast

\[
\Delta_{AB}
=
\left|
\mathbb E_{\mu_B}E-\mathbb E_{\mu_A}E
\right|>0.
\]

Let \(H=\max_j E_j-\min_j E_j\)\. Every finite Gibbs bath of dimension \(s\) implementing the target within half-diamond error \(\epsilon\) satisfies

\[
\boxed{
\ln s\ge
\frac{\beta\Delta_{AB}}{\epsilon}
-\ln\frac1\epsilon-3\beta H.
}
\]

In particular,

\[
\boxed{
\liminf_{\epsilon\downarrow0}
\epsilon\ln s_{\mathrm{thermal}}(\epsilon)
\ge\beta\Delta_{AB}.
}
\]

### Proof

**[PROVED]** Shift the system and bath minimum energies to zero. This does not change either Gibbs state.

For the bath energy random variable \(E_B\),

\[
\Pr(E_B>x)\le s e^{-\beta x},
\]

because the bath partition function is at least one.

Use the bounded energy test

\[
f_L(u)=\min\{u/L,1\}.
\]

Assume, without loss of generality, that \(\mu_B\) has larger mean energy. When \(E_B\le L-H\), the difference between the two conditional expectations of \(f_L\) is exactly \(\Delta_{AB}/L\)\.

On the remaining bath-energy event, that difference is at least \(-H/L\)\. Therefore,

\[
\operatorname{TV}(w*\mu_A,w*\mu_B)
\ge
\frac{\Delta_{AB}-2H\Pr(E_B>L-H)}{L}.
\]

Choose

\[
L=H+\frac{\ln s+\ln(1/\epsilon)}{\beta}.
\]

The tail probability is at most \(\epsilon\)\. Combining with the balanced-cut bound and rearranging proves the result.

**[PROVED]** Taking the maximum energy contrast over all saturated balanced cuts gives a potentially stronger converse for networks with multiple energy bands.

The original two-band law is recovered at \(\beta\Delta_{AB}=\ln R\)\.

## Original deterministic causal-comb proof: 3C.6

### 3C.6 Causal-comb extension of the thermal converse

**[PROVED]** The saturated-cut argument also gives a sequential thermal memory lower bound.

Consider \(N\) channel uses on distinct system inputs, simulated using one initially independent finite Gibbs bath of dimension \(s_N\)\. Every sequential coupling conserves total energy, and no fresh uncounted reservoirs are allowed.

Prepare all inputs independently from the Gibbs law conditioned on \(A\)\. The ideal process sends every output into \(B\)\.

A simulator with half strategy-norm error at most \(\epsilon\) must reproduce this event with probability at least \(1-\epsilon\)\.

The composite energy-conserving unitary acts on all \(N\) systems and the bath. The two conditional system-energy distributions are now

\[
\mu_A^{*N},\qquad\mu_B^{*N}.
\]

Their Gibbs masses agree, and their mean-energy contrast is \(N\Delta_{AB}\)\.

Applying the preceding converse gives

\[
\boxed{
\ln s_N
\ge
\frac{\beta N\Delta_{AB}}{\epsilon}
-3\beta NH-\ln(1/\epsilon).
}
\]

Consequently,

\[
\boxed{
\liminf_{N\to\infty}
\frac{\ln s_N}{N}
\ge
\beta\left(\frac{\Delta_{AB}}{\epsilon}-3H\right)_+.
}
\]

**[PROVED]** This is a causal-comb converse because its nonadaptive energy-sector test is contained in the admissible adaptive testing class. It holds without assuming that the bath is reset or uncorrelated after intermediate uses.

For multiple saturated balanced cuts, the strongest available contrast can be selected.

**[FALSIFIED / BLOCKED]** A matching adaptive compiler for every such channel has not been established. In particular, this deterministic-cut theorem does not settle Thread 1's distinct fractional-switch thermal memory problem.

The reverse-Choi inequality in Thread 1's Appendix G1 was also not applied indiscriminately to these channels: its displayed formulation assumes a positive-definite target Choi matrix, whereas deterministic transport targets are generally rank deficient. 

---

## Original nearly saturated-cut proof: 3K.5

### 3K.5 Sequential thermal contrast: an explicit nearly saturated-cut converse

**[PROVED]** Let a target channel transfer the conditional Gibbs state of a balanced subspace \(A\) into another balanced subspace \(B\) with probability at least \(1-\delta_N\)\.

Use the channel independently on \(N\) inputs. An initially independent finite Gibbs bath must simulate the entire process to half strategy error at most \(\epsilon\)\.

Define the effective cut error

\[
\boxed{
e_N=\epsilon+1-(1-\delta_N)^N.
}
\]

Preparing all inputs from the conditional Gibbs law on \(A\), the ideal probability of the event that all outputs belong to \(B\) is at least \((1-\delta_N)^N\)\.

The same aggregate shell-capacity argument as in the locked deterministic converse therefore gives

\[
\boxed{
\operatorname{TV}
(w*\mu_A^{*N},w*\mu_B^{*N})
\le e_N.
}
\]

If their one-use mean-energy contrast is \(\Delta_{AB}>0\), and the system energy range is \(H\), then

\[
\boxed{
\ln s_N
\ge
\frac{\beta N\Delta_{AB}}{e_N}
-3\beta NH-\ln(1/e_N)
}
\]

whenever \(0<e_N<1\)\.

This bound does not assume reciprocal shell gates, stationarity of the implementation, or absence of correlations between intermediate bath states.

**[PROVED]** In the Poisson regime

\[
N\delta_N\longrightarrow\lambda,
\]

the effective error converges to

\[
e=\epsilon+1-e^{-\lambda}.
\]

Thus, for sufficiently small \(\lambda,\epsilon\),

\[
\boxed{
\liminf_{N\to\infty}\frac{\ln s_N}{N}
=\Omega\left(\frac{\beta\Delta_{AB}}{\epsilon+\lambda}\right).
}
\]

In particular, the deterministic inverse-error obstruction persists uniformly whenever the expected total failure count is \(O(\epsilon)\)\.

For fixed positive \(\lambda\), this particular cut test no longer forces an inverse-\(\epsilon\) divergence. This is consistent with the imported nonreciprocal cubic construction.

## Sharper original two-band translation antecedent

### Receiving M9 model and two-band endpoint

The original S4 source fixes \(0<\beta<\infty\), an arbitrary finite bath Hamiltonian \(H_B\), its initial Gibbs state, and energy conservation ([U_j,H_S+H_B]=0) at every round. The receiving M9 source spells out the resource and tester convention:

> The bath starts independently of the system and of every tester. The predetermined unitary \(U_j\) on the present input and the same bath conserves total energy. The system leaves after its round. Baths containing several registers are counted as one bath of the full joint dimension. Classical controls, digits, phase registers and any finite seed are included. The bath may be discarded after the final use. Time-dependent gates and arbitrary finite spectra are allowed.

For integer \(D\ge2\), let \(P_0=|0\rangle\langle0|\), let \(P\) have rank \(D\), set

\[
E=\frac{\ln D}{\beta},\qquad H_S=EP,
\]

and take the endpoint channel

\[
\Phi(X)=\langle0|X|0\rangle\frac{P}{D}
             +\operatorname{Tr}(PX)P_0.
\]

Its Gibbs band weights are (1/2,1/2). The source also notes that its individual ground–excited equilibrium fluxes are (1/(2D)), and that it kills off-diagonal matrix units. Those facts identify the target; the endpoint converse below does not assume reversibility on additional input sectors.

The receiving draft defines \(b_{\beta,t}(a,\epsilon)\) as the minimum total bath dimension at static half-diamond error \(\epsilon\), with arbitrary joint inputs and references. The adaptive version uses half strategy-norm error against a coherent causal tester. Rates are

\[
R_\beta(\{a_t\},\epsilon)
=\liminf_{t\to\infty}\frac1t\log_2 b_{\beta,t}(a_t,\epsilon),
\]

and similarly for the adaptive model. The bath may depend on \(t\) and on the fixed tolerance. The horizon limit is first.

### S4 exact two-band energy-shell passage

The following is a mathematical transcription of the original S4 passage, with its notation and normalizations retained.

Write \(g(y)\) for the degeneracy at bath energy \(y\), extending it by zero outside the finite spectrum, and

\[
P_B(y)=\frac{g(y)e^{-\beta y}}{Z}.
\]

For the all-ground input to \(t\) rounds, test whether every output is excited. The simulator success probability is at most

\[
\frac1Z\sum_y e^{-\beta y}
   \min\{g(y),D^t g(y-tE)\}
=\sum_y\min\{P_B(y),P_B(y-tE)\}.
\]

Indeed, the global unitary preserves total energy. On shell \(y\), the incoming system subspace has joint dimension \(g(y)\), and the tested output subspace has dimension \(D^t g(y-tE)\). The overlap trace of their projections is at most their smaller rank, and the all-ground state times the initial bath is scalar on the input shell. The displayed equality uses \(D^t e^{-\beta tE}=1\).

Half-diamond error \(\epsilon\) requires success at least \(1-\epsilon\). Hence the total variation between \(P_B\) and its translate by (tE) is at most \(\epsilon\). Testing a half-line shows that every half-open interval of length (tE) has probability at most \(\epsilon\). Shift the bath ground energy to zero. For every integer \(m\ge0\) with \(m\epsilon<1\),

\[
1-m\epsilon\le P_B([mtE,\infty))
            \le b e^{-\beta mtE}.
\]

The last inequality uses \(Z\ge1\) and total bath dimension \(b\). Therefore the original source concludes

\[
\boxed{
R_\beta(\Phi,\epsilon)
\ge \bigl(\lceil1/\epsilon\rceil-1\bigr)\log_2D.}
\]

The original text explicitly states that this shell argument also works for collective energy-conserving unitaries and permits arbitrary, possibly incommensurate, finite bath energy spectra.

### Original equal-Gibbs-weight subspace extension

The next original paragraph considers system subspaces (A,B) of single energies \(E_A,E_B\), ranks \(g_A,g_B\), satisfying

\[
E_A\ne E_B,\qquad g_Ae^{-\beta E_A}=g_Be^{-\beta E_B}.
\]

Suppose the normalized projector on \(A\) is mapped with certainty into \(B\). On \(t\) copies, the shell ranks become \(g_A^t g(y)\) and (g_B^t g(y-t(E_B-E_A))), after division by \(g_A^t\). Gibbs balance cancels their rank ratio. Total variation is insensitive to the sign of a translate. The source concludes

\[
\boxed{
R_\beta(\epsilon)
\ge \bigl(\lceil1/\epsilon\rceil-1\bigr)
       \frac{\beta|E_B-E_A|}{\ln2}.}
\]

The source explicitly allows arbitrary dynamics on the other input sectors; it need not be reversible there. This is a theorem about two energy eigensubspaces. It is not a proof of the broader source-guard statement involving arbitrary conditional energy laws and first unequal moments.

### MN horizon-first tolerance transfer

The original MN source fixes \(D\ge2\), \(e^{\beta E}=D\), rates in \(\log_2\) dimension, and \(b_t=1-a_t\). It states:

> For each tolerance the horizon limit is taken first, with \(tb_t\to\lambda\). Only after that limit may \(\epsilon\) and the prescribed \(\lambda(\epsilon)\) vary.

For

\[
\mathcal M(X)=PXP+P_0XP_0,
\qquad \Phi_a=a\Phi+(1-a)\mathcal M,
\]

the same source gives the lower transfer as follows:

> The product target contains the all-switch comb with convex weight \(a_t^t\). A simulator at error \(\epsilon\) therefore simulates the endpoint at error at most \(\epsilon+1-a_t^t\). Apply the locked endpoint translation converse at any fixed tolerance \(u>\epsilon+1-e^{-\lambda}\) and then let \(u\) decrease to that value. The static rate is at least \([1/(\epsilon+1-e^{-\lambda})-1]\log_2D\).

The receiving frozen M9 proof makes the quantifier explicit: for each fixed tolerance \(\epsilon\), assume

\[
t(1-a_{t,\epsilon})\longrightarrow\lambda_\epsilon.
\]

For every \(u>\epsilon+1-e^{-\lambda_\epsilon}\), the endpoint comparison holds for all sufficiently large \(t\). Take the horizon liminf at that fixed \(u\), then decrease \(u\) to the displayed tolerance. M9 deliberately uses the weaker continuous consequence

\[
\boxed{
R_\beta(\lambda_\epsilon,\epsilon)
\ge
\left(\frac1{\epsilon+1-e^{-\lambda_\epsilon}}-1\right)\log_2D.}
\]

The source explains that this order of limits covers an integer reciprocal tolerance. It does not interchange horizon and tolerance limits or assert a uniform horizon convergence rate in a shrinking intensity parameter.

The static endpoint test is among the tests allowed by the receiving adaptive model; the receiving draft consistently uses \(R_\beta\le R_\beta^{\rm ad}\). Thus the same lower bound is used for the adaptive rate. The present handoff supplies the lower side only. The shared-pool upper construction, constants, and record count remain owned by M9.


## Cross-index 3P.1 and what is not duplicated

For the two-band target and every fixed \(\alpha>0\), with \(\lambda(\epsilon)\asymp\epsilon^\alpha\), the original 3P.1 record states matched static/adaptive order \(\epsilon^{-\min(\alpha,1)}\). Its lower side is the near-saturated-cut antecedent supplied above. Its matching common-pool upper construction is owned by M9/Thread 1 and is not reproduced here. The conclusion is \(\asymp\) (two-sided order), not a ratio-one assertion. Constants may depend on \(\alpha,D\), and on comparison constants implicit in \(\lambda\asymp\epsilon^\alpha\).

For the exact receiving two-band model, the complete lower transfer is
\[
R_\beta(\lambda_\epsilon,\epsilon)
\ge\left(\frac1{\epsilon+1-e^{-\lambda_\epsilon}}-1\right)\log_2D,
\]
where \(t(1-a_{t,\epsilon})\to\lambda_\epsilon\) for each fixed \(\epsilon\). First fix \(u>\epsilon+1-e^{-\lambda_\epsilon}\), take the horizon liminf, then let \(u\) decrease to that value. This is the original tolerance transfer, including integer reciprocal endpoints.

## Primary source identity

- 3C.1--3C.3 and 3C.6: [48464bcb-8bcc-45eb-9cd0-13828321c51b]([private-conversation-link-removed] `sources/ABC_48464bcb-8bcc-45eb-9cd0-13828321c51b.txt`; SHA-256 `160c8e920b386bafe3f2c93d826c08f97a0643f52df65ff68ecb92333e1d7587`.
- 3K.5: [eda03386-640d-46dc-b58b-4d0f9c274e39]([private-conversation-link-removed] `sources/JKL_eda03386-640d-46dc-b58b-4d0f9c274e39.txt`; SHA-256 `7029d0d8cdcf11802c212503091c17b1d6be369085c0a44b10290b7c9ff1355a`.
- 3P.1: [f6b799af-92c1-4b1b-a37c-e2bd3dd4b76d]([private-conversation-link-removed] `sources/PQ_f6b799af-92c1-4b1b-a37c-e2bd3dd4b76d.txt`; SHA-256 `b44d15ee7ca71b61340bb11c6063411751e1400c9b036512d507393c4639b5e6`.
- 1.11: [847c3420-b6a9-4af8-a130-508e47b11639]([private-conversation-link-removed] `sources/audit_847c3420-b6a9-4af8-a130-508e47b11639.txt`; SHA-256 `6a28a6a0a96eb5bd017739f319fe2d05955a66e3082a200d3adfd35b238d6f2c`.
- `Sequential_Bath_Cycle_4.pdf`, §4, PDF pp.10--11: original two-band translation proof; SHA-256 `1bef91482cff88774f5242208ae676895bda7f555ce598c54e0c9eb3113d5345`.
- `Thread_1_MN_Frontier_Proofs.md`, §1M, shrinking-intensity lower transfer: SHA-256 `08e6ea2e4bbc89ed7121c40e45efcd8dd983b3610bd1d79c5156d860284f35f9`.
- Frozen receiving M9 draft label `thm:F07` and `lem:translate`: SHA-256 `9d5dcd4af89f598652fc33f81fc3b5de3c611448ca9fb30698d933b56987d63d`; unchanged.
