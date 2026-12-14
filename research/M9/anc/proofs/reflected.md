# A physical polynomial-multiplicity ladder

For fixed \(0<\lambda<\infty\) there is a finite constant \(C_\lambda\) such that, for sufficiently small \(\epsilon>0\), the adaptive full-product rate satisfies
\[
 \mathcal R_\beta^{\rm ad}(\lambda,\epsilon)
 \ \le\ 3+C_\lambda\,\log_2D\,\epsilon^{-1/2}.
\]
The bound holds for every \(a_t=1-\lambda/t+o(1/t)\) with exact finite Gibbs initialization and roundwise energy conservation.

*Construction.* Fix \(R\) sufficiently large as a function of \(\lambda\), \(N=\lceil Rt\rceil\), and \(v_k=(k+1)(N+1-k)\), \(m_k=v_k^2\) for \(0\le k\le N\). At energy \(kE\) use the \(D^k\) digit words and \(m_k\) multiplicity labels. Gibbs chooses \(k\) with probability \(m_k/Z_m\), \(Z_m=\sum m_k\), and conditional words and labels are uniform. For the shell joining ground \(k\) to excited \(k-1\), pair exactly
\[
 n_k=\min\{m_k,m_{k-1},\lfloor a_t v_k v_{k-1}\rfloor\}
\]
labels. The paired labels on each side use the two complete FIFO word bijections: reading the oldest digit emits it on a ground input, and appending an excited input stores it on the other direction. These two independently specified maps are bijections between opposite sectors of equal size, giving a shell unitary. Leave unpaired labels and unpaired extreme shells fixed. Uniformly permute labels on each level before each round; their full independent average will be implemented with one counted finite seed. A fresh flat zero-energy bit controlling a relative sign pinches the input bands. All gates commute with total energy. There is no readout, work battery or externally sampled classical program.

Conditional on the initial level and earlier records, the fresh permutation makes the current label uniform, even when the prior label distribution was skewed. A ground or excited input at level \(k\) with candidate displacement \(e=-1,+1\) switches with probability \(n_{\max(k,k+e)}/m_k\). The switch changes the level by \(e\), and a failure leaves it fixed. This decision reads no digit. If the starting level has at least \(t\) digits and \(t\) vacant levels above it, every path fits. At most \(t\) original digits are read; none of the appended quantum inputs reappear. For each fixed record of input sectors and switches this yields the ideal conditional data operation including coherence within an unflipped excited band. This follows by induction on the trailing stored inputs and unused independent flat digits. The same argument is valid when the emitted systems feed a coherent external tester, after conditioning its state on the sector and flip records.

*Frozen slope comparison.* Let \(u=\min(k+1,N+1-k)\), \(z_k=1/(k+1)-1/(N+1-k)\). Good starting levels satisfy \(u\ge C_\lambda' t\), with a fixed constant chosen below. After any history the level \(j\) differs from \(k\) by at most \(t\), and both \(j+1,N+1-j\) are at least \(u-t\). The exact identity
\[
 \frac{v_{j+e}}{v_j}=1+e z_j-\frac1{v_j}
\]
holds for \(e=\pm1\). It gives \(|z_j|,|z_k|\le1/(u-t)\), \(|z_j-z_k|\le2t/[u(u-t)]\), and \(|1/v_j|\le(u-t)^{-2}\). For all large \(t\), \(1-a_t\ge\lambda/(2t)\). Choosing \(C_\lambda'>4+16/\lambda\) therefore ensures both \(a_t v_{j+e}/v_j\le1\) and \(a_t v_j/v_{j+e}\le1\) for every reachable \(j\); use the same identity at \(j+e\) for the reverse ratio. The minimum with the two label counts does not clip the floor. The frozen probabilities \(a_t(1+e z_k)\) also belong to \([0,1]\). Thus, uniformly over histories and sectors, the switch probability differs from its frozen value by at most
\[
 a_t\big(2t/[u(u-t)]+(u-t)^{-2}\big)+1/m_j\le C t/u^2.
\]
The conditional instrument with frozen switch probabilities has the same data operation on each branch. Couple the binary choices each round while their histories agree, including the tester's input-sector choice and conditional quantum state. The first mismatch has probability at most \(Ct^2/u^2\), bounding half strategy error at this starting level. Equivalently this follows by telescoping the two instruments, retaining their classical records.

*Reflection.* Write the frozen single-use channel as \(N_z=\Phi_{a_t}+zB\), where on sector \(s\) the signed map \(B\) is \(a_t e(s)\) times the switched map minus the unflipped map, acting on the pinched sector. Its diamond norm is at most \(2a_t\): it is \(a_t\) times a difference of two channels, each choosing the appropriate one of the two operations on each sector. Levels \(k,N-k\) have equal Gibbs weights and \(z_{N-k}=-z_k\). Insert the expansions of \(N_{z_k}\) and \(N_{-z_k}\) into the same arbitrary \(t\)-use tester with its channels interleaved. Odd terms cancel on averaging. The remaining difference from the product target is bounded in trace norm by
\[
 \sum_{j\ge2}\binom tj(2a_t|z_k|)^j
 \le (2t|z_k|)^2 e^{2t|z_k|}\le C t^2/u^2 .
\]
The bound on each term is the product of the amplified trace-norm bounds, independent of tester memory. Together with the two coupling bounds it gives adaptive half-error at most \(Ct^2/u^2\) after reflection. The phase pinching does not measure the emitted data.

*Level average.* There are \(\Theta(N)\) central levels with \(m_k\ge cN^4\), so \(Z_m\ge c' N^5\); also \(m_k\le (N+2)^2u^2\). Thus the averaged good-level error is at most \(C(t/N)^2\), and the mass of all other levels is at most \(C_\lambda''(t/N)^3\) by summing \(u^2\) up to \(C_\lambda't\) at both ends. Bad levels may have arbitrary quantum behavior and contribute at most their weight. Choose \(R=C_\lambda/\sqrt{\epsilon}\) large enough to bound the sum by \(\epsilon\), for all large \(t\).

*Physical derandomization and cost.* For each full list of level permutations, record the joint **good-initial-level** coefficient of each forced sector word \(w\) and each possible switch word \(x\), a vector in \(\mathbb R^{4^t}\). Those coefficients are independent of the data, and each record's quantum data map is the same on all good levels. Their mean lies in the convex hull of finitely many such vectors and is achieved by a mixture of at most \(4^t+1\) lists by finite-dimensional Carathéodory. This reproduces the good subcomb exactly, even under adaptive tests: contracting each assigned local record instrument with a tester and summing it uses exactly those coefficients. The initial bad weight is independent of the selected list and still bounds the whole bad contribution. Assign the positive mixture weights \(w_i\) to the uncoupled seed Hamiltonian eigenstates with energies \(-\ln w_i/\beta\). A list is selected coherently by this unaltered Gibbs register; all permutation choices are hardwired into predetermined level-preserving controlled unitaries. Counting phase bits, seed, digits and labels, the bath dimension is at most \(2^t(4^t+1)\sum_{k=0}^N D^km_k\), and the polynomial \(m_k\le(N+2)^4\) adds zero to the fixed-\(\epsilon\) rate. No efficient circuit-synthesis or local-depth claim is made in this thermal model.
