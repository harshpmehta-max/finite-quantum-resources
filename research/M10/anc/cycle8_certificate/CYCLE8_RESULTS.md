# Thread 3, Cycle 8: Paper F miniature certificates

This record concerns only finite-dimensional channel realizations of the two incidence models. All ranks below are Kraus-rank budgets. Noise is maximum-column total variation, not average table error or diamond distance:

eta(V) = max_j (1/2) sum_i | ||v_ij||^2 - Wref_ij |,

where V*V=I and Wref is 1/q on the specified incidence support.

## Status register

- [Established in the supplied source] Miniature 1 has exact minimum rank q for every even prime power q. In particular q=4 has rank 4 at zero noise.
- [Established in the supplied source] Miniature 1 at q=3 has an exact rank-six realization, certified by rational contraction. Its minimum is in [5,6]; rank five remains [OPEN].
- [OPEN] Miniature 1 at q=5 has only the certified bracket [5,17] here. No D/2 lower bound is asserted for this model.
- [Established in the supplied source] Miniature 2 has rank at least ceil(c q^2/2). If q and c are even, equality is attained.
- [Established in the supplied source] Miniature 2 at q=3,c=4 cannot attain rank 18; its minimum is in [19,24]. The q=3,c=3 bracket is [14,21]. Exact minima in these intervals remain [OPEN].
- [Established in the supplied source] Miniature 2 at q=3,c=3 admits a certified exact isometry of rank at most 13 with eta <27/500. At c=4 it admits rank at most 17 with eta <11/500. Both witnesses are provably non-covariant and have nonorthogonal, linearly independent cell directions.
- [NARROWED SCOPE] The noisy witnesses are finite-size feasible upper bounds, not globally optimal noise and not an asymptotic construction for the full norm cap. The full [1/8,3/8] window remains [OPEN].

## 1. Exact characteristic-two construction for Miniature 1

Rows are (x,y) in F_q^2; columns are (a,b,h) in F_q^3; incidence is y=a+bx+hx^2. Let q=2^t, chi(z)=(-1)^Tr(z), choose kappa with Tr(kappa)=1, and write s(h)=h^(q/2), the unique square root. In an environment with basis e_c, c in F_q, put

v[(x,y);(a,b,h)] = q^(-1/2) chi(kappa s(h) x) e_(b+s(h))

on the incidence support, and zero elsewhere.

If two columns have unequal environment labels, their inner product is zero. If their labels agree and h=h', they have b=b' and, unless identical, a!=a', so have no common row. Otherwise u=h-h'!=0 and b-b'=s(u). The common roots of their difference polynomial are absent or occur in a pair separated by t=s(u)/u. The relative phase changes by

chi(kappa s(u)t)=chi(kappa u^(q-1))=-1.

The common-row contributions cancel. Thus V*V=I_(q^3), and V is square because q^2 times q equals q^3. The dimension bound r>=k/m=q proves minimality.

Each row Gram A_i=q V_i*V_i has eigenvalues q with multiplicity q and zero with multiplicity q^2-q. All nonzero off-diagonal overlaps are double overlaps, so singleton energy is zero. With G_i=V_i*V_i and P_i its range projection, the explicitly normalized Universal Lift 4 charge

C_univ=(1/k) sum_(i!=h) tr[(P_i-diag P_i)G_h]

equals -1+1/q. For H_i(s)=(A_i-s I)_+, the normalized off-diagonal tail is

(1/(mD)) sum_i ||off H_i(s)||_F^2 = ((q-s)_+)^2 (q-1)/q^2.

This construction refutes a D/2 zero-noise rank theorem based only on codegree two and the sector partition. It does not refute the theorem with the triangle-in-one-partner hypothesis.

## 2. Geometry of Miniature 2

Let C be a no-three-collinear cap in F_q^2, of cardinality c. The parameters are m=q^3, k=cq^4, d=q, D=cq^2, L=cq. Pair codegree is at most two. A fixed h-sector has codegree at most one. Two rows at different abscissae have exactly c common columns, one for each h; partner-block size is c, not q^2.

For a triangle of column pairs in one row x, let z_ab be the second common root. From

b_a-b_b=-(x+z_ab)(h_a-h_b)

and the independence of two secant directions of the cap, summation forces z_12=z_13=z_23. Thus all-double triangles lie in one partner block.

At zero noise the locked global cubic cancellation gives Y3=3Y2-2 and Y3>=Y2^2, hence Y2<=2. Rank and unit diagonal give Y2>=D/r, so r>=ceil(D/2). This is used only as the existing zero-noise baseline.

For even q and even c, pair cap points and choose a nonzero t0 and a character with chi(omega t0)=-1. Use environment labels (cap-pair,b+t0 h) and phases 1 or chi(omega x) according to the member of the pair. Any coincident pair has roots x,x+t0 and cancels. This attains r=D/2.

For odd q, a cap-pair construction gives rank q^2+q per pair. Choose delta=h0-h1, a linear functional ell(delta)=s!=0, and alpha!=0,-1/s. In h0 set t=alpha ell(b), and in h1 set t=alpha ell(b)/(1+s alpha). At row x pair h0,a,b with h1,a-x(t-x)delta,b+t delta. Their second root is t-x. Pair when t!=2x, with opposite signs on the two rows, and leave tangent cells diagonal. Exactly 1/q of each row's cells are unpaired. Therefore the upper bounds are c(q^2+q)/2 for even c, and q^2+(c-1)(q^2+q)/2 for odd c.

The same construction in one ambient coordinate applies to Miniature 1 in odd characteristic: a pair of scalar h-sectors costs q+1 row dimensions, and the remaining unpaired h-sector costs q. It gives r <= q+(q-1)(q+1)/2=(q^2+2q-1)/2, including the upper bound 17 at q=5. This is an upper construction, not a minimum-rank theorem.

## 3. Global rank-18 obstruction for q=3,c=4

Assume rank 18=D/2. Equality in the baseline forces all row Grams to be twice projections. Grouping rows by x in F_3 gives A_x, and U_x=A_x-I satisfy U_x*=U_x, U_x^2=I, and U_0+U_1+U_2=0.

The column is uniquely determined by its three evaluations (y0,y1,y2), with h=-(y0+y1+y2). Double overlaps change exactly one coordinate. Separating those three supports gives

U_0=Y+Z, U_1=X-Z, U_2=-X-Y.

Squares change at most one coordinate; mixed products change two. Separating these support categories in U_x^2=I yields

X^2=Y^2=Z^2=I/2, {X,Y}={X,Z}={Y,Z}=0.

At any input column of cap label h, select one nonzero outgoing edge for each operator, with labels h1,h2,h3. Anticommutation between two operators requires the unique alternative coordinate-square corner, whose cap label is h_a+h_b-h. Therefore this point must belong to C for every pair. Coincident h_a=h_b would force three collinear points in odd characteristic, so h1,h2,h3 are distinct. Since C has four points, h3=h1+h2-h. The next required point h1+h3-h=2h1+h2-2h is none of the four cap points: each possible equality forces coincidence or collinearity (or characteristic two). Contradiction.

Thus rank at least 19 is necessary. This argument couples all row groups and covers arbitrary coherent four-cycle reuse. It does not yet give a numerical noise floor at rank 18; compactness gives a strictly positive one.

## 4. Exact finite-noise lower calibration

This is a conservative finite-model certificate, not an optimal curve or a new asymptotic U3 bound.

Given an actual isometry, clip each allowed cell to norm at most 1/sqrt(d) and zero all forbidden cells. Let V0 be the clipped matrix, G0=V0*V0, and A_i=d V0_i*V0_i. Then the retained average mass u>=1-eta, ||V-V0||_F^2/k<=eta, A_i<=dI, diag(A_i)<=I, and

g=||G0-I||_F/sqrt(k)<=(1+sqrt(d))sqrt(eta).

For a triangle-lock incidence geometry, pairing the two cubic traces on every double block before estimating gives

Y3 <= 3Y2-2+3eta+C(d,D)sqrt(Y2)sqrt(eta),

C(d,D)=3(1+sqrt(d))(d sqrt(D)+d^(3/2)/sqrt(2)).

Details: for partner blocks X,Y, tr(X^3+Y^3)=tr[(X^2-XY+Y^2)(X+Y)]. Their normalized total is bounded by (3/sqrt(2)) d^(3/2) sqrt(Y2) g. Every remaining triangle has a singleton edge. Singleton conservation and ||abs(A_i-diag A_i)||_op<=sqrt(dD) bound the remaining normalized contribution by 3d sqrt(D)sqrt(Y2)g. The diagonal estimate t^3<=3t^2-3t+1 on [0,1] gives the displayed inequality.

Using Y2>=a(1-eta)^2, Y3>=Y2^2, Y2<=d, with a=D/r, yields

(a(1-eta)^2-1)(a(1-eta)^2-2) <=3eta+K sqrt(eta)

whenever a(1-eta)^2>=2, with K=279 for d=3,D=27 and K=316 for d=3,D=36. The unique root t_r of

(a(1-t^2)^2-1)(a(1-t^2)^2-2)-3t^2-Kt=0

in (0,sqrt(1-sqrt(2/a))) gives eta>=t_r^2. The eleven rational root brackets are independently replayed by verify_cycle8_algebra.py.

## 5. Scope of lifting the scalar square-root construction

For the characteristic-two single-label mechanism b+S(h), a pair h,h' must satisfy S(h)-S(h')=t_hh'(h-h') to avoid an unavoidable unique intersection. On a no-three-collinear cap, all these slopes agree, forcing S(h)=t0 h+v. Within one label, choose input constants so all cap members meet at x0. They then all meet at x0+t0. Orthogonality would require more than two mutually orthogonal nonzero vectors in the two-dimensional space of those row amplitudes, impossible. Thus each such cap-label group has size at most two.

This excludes lifting this particular nonlinear-label construction unchanged. It is not an obstruction to unrestricted vector-valued frames. The certified Miniature-2 noisy witnesses demonstrate that non-covariant, non-single-label frames do exist below D/2 at fixed small field size; they supply no asymptotic o(d^-1) family.

## Private replay inventory

- verify_cycle8_algebra.py: exact F_4 unitary, cap, and finite-noise root checks (standard library).
- verify_mini1_q3_rank6.py and mini1_q3_rank6_data.json: exact rational rank-six existence certificate (standard library).
- verify_mini2_exact.py and the two rational NPZ files: exact noisy-isometry, non-covariance and non-collinearity certificates (NumPy for checked integer operations).
- README.md: full rank-six contraction proof.
- README_mini2_certificate.md: full rational-polar proof and scope.
- mini2_verified_report.json: exact certificate values and structural witnesses.

No floating-point residual is promoted to a theorem. No exhaustive global optimization is claimed.
