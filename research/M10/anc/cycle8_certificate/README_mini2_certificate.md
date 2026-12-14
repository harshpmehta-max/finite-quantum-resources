# Miniature-2 exact finite-noise witnesses

## Scope

**[Established in the supplied source]** This bundle certifies two finite-dimensional CPTP
realizations of the prescribed incidence tables with the following bounds:

| q | Cap size c | Output dimension m | Input dimension k | Kraus-rank budget | Maximum-column TV upper bound |
|---|---:|---:|---:|---:|---:|
| 3 | 3 | 27 | 243 | 13 | strictly less than 27/500 |
| 3 | 4 | 27 | 324 | 17 | strictly less than 11/500 |

**[NARROWED SCOPE]** These are feasible finite-model upper bounds. They do not
certify the optimum at either rank, do not assert zero-noise feasibility, and
do not establish an asymptotic family for the full 3D norm cap. A smaller
Kraus rank is not excluded; “rank budget” means rank at most the stated value.

## Exact matrices and reference geometry

Each NPZ contains integer matrices A and B, the integer denominator
N = 2^24, and an integer support mask. Define T = (A + i B)/N.

Rows are ordered i = 9x + 3y0 + y1, with x,y0,y1 in F_3. Columns are ordered
lexicographically by a in F_3^2, then b in F_3^2, then h in the listed cap:

- c=3: [(0,0), (1,0), (0,1)];
- c=4: [(0,0), (1,0), (0,1), (1,1)].

The reference probability is 1/3 exactly when
y = a + bx + hx^2 over F_3, and zero otherwise. The verifier regenerates this
support independently and compares it with the stored mask.

## Algebraic isometry certificate

**[Established in the supplied source]** Put G = T^* T and let delta be the largest row sum of
the absolute real and imaginary components of G-I. This exact rational
number bounds ||G-I||_op. The verifier checks delta <= 1/2. Consequently
G is positive definite and

    U = T G^(-1/2)

is an exact algebraic isometry. Partition each column of U into m blocks of
r coordinates. Those blocks define a CPTP Stinespring realization with
Kraus-rank at most r.

Since the eigenvalues of G lie in [1-delta,1+delta],

    ||U-T||_op <= delta,       ||T||_op <= 3/2.

For every column j, the change of its grouped squared norms obeys

    (1/2) sum_i | ||u_ij||^2 - ||t_ij||^2 | <= (5/4) delta.

Indeed, Cauchy--Schwarz bounds the left side by
(||Ue_j|| + ||Te_j||) ||(U-T)e_j|| / 2.
If eta_T is the exact maximum-column TV expression for the rational matrix
T and the reference table, then

    eta_noise(U) <= eta_T + (5/4) delta.

The final upper bounds are the exact fractions

- c=3, r=13: 182252993152145 / 3377699720527872 < 27/500;
- c=4, r=17: 73760511849929 / 3377699720527872 < 11/500.

All displayed inequalities are checked with integers or rational numbers.
The optimizer that produced the starting matrices is not needed for replay.

## Non-covariance and vector-valued behavior

**[Established in the supplied source]** The verifier also checks witnesses that persist through
the exact polar correction:

1. In the row (x,y)=(0,(0,0)), it compares a row-Gram entry with its translate
   under b -> b+(1,0). Each entry changes by at most (5/2) delta between T
   and U, so a translated difference changes by at most 5 delta. A rational
   component difference strictly larger than this bound certifies failure
   of b-translation covariance for the exact U.
2. It selects two allowed cells sharing exactly two support rows. Their
   rational 2x2 Gram has a Gershgorin lower bound greater than 5 delta, and
   a nonzero off-diagonal real or imaginary component greater than 3 delta.
   The exact U therefore has two linearly independent, nonorthogonal cell
   directions. No rowwise environment-unitary gauge can turn these two
   vectors into either one common line or two orthogonal single labels.

These witnesses and their exact integer margins are recorded in
mini2_verified_report.json. Non-covariance and nonorthogonal independence
are basis-specific to the canonical incidence coordinates above; no claim
about every possible relabeling is made.

## Private replay instructions

Run, with Python and NumPy already available:

    python verify_mini2_exact.py --output mini2_verified_report.json

No solver, optimization, external service, or floating-point certificate
calculation is used. The verifier proves int64 accumulator safety before
matrix products, then uses arbitrary-precision integers for potentially
large sums and fractions for all final comparisons. SHA-256 hashes bind
the exact NPZ data. Any failed assertion invalidates the replay.

## Files

- mini2_q3_c3_r13_rational.npz
- mini2_q3_c4_r17_rational.npz
- verify_mini2_exact.py
- mini2_verified_report.json
- README_mini2_certificate.md
