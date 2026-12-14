# Exact rank-six certificate: Miniature 1 over F_3

## Certified result

There exists an exact CPTP realization of

W[(x,y),(a,b,h)] = (1/3) 1[y = a + bx + hx^2 mod 3]

with Kraus rank at most six. This does not prove rank-six minimality. Together with the triangle-in-one-partner lower bound, the certified bracket is 5 <= r(0) <= 6.

The numerical starting point is not the certificate. The replay uses rational data, exact Gaussian-rational arithmetic, and the explicit contraction argument below. No solver or floating-point certification step is used.

## Exact parametrization

Rows (x,y) and columns (a,b,h) use lexicographic ordering. Each row has nine incident columns. Exactly 81 unordered input-column pairs share two rows. For each such pair introduce a complex variable z_e, place +z_e in the corresponding upper-triangular entry of the first row Gram and -z_e in the second row Gram, and put the conjugates below the diagonal. All diagonals are one; all singleton entries are zero.

This defines nine Hermitian matrices A_i(z) of order nine on 162 real coordinates. For every value of the coordinates the embedded matrices satisfy sum_i A_i = 3 I_27. Thus positivity and rank at most six for all rows produce a Stinespring isometry with environment C^6 after scaling the row factors by 1/sqrt(3).

The data specifies a permutation in each row and the partition

A_i = [[B_i, C_i], [C_i^*, D_i]],

where B_i is 6 by 6 and D_i is 3 by 3. Let F be the 81 real coordinates of the nine Schur complements S_i = D_i - C_i^* B_i^-1 C_i. Each Hermitian 3 by 3 block is encoded by its three real diagonal entries and the real/imaginary parts of entries 01, 02, 12. Freeze 81 coordinates and use the selected 81 as the variable y. If B_i > 0 and F(y)=0, each A_i is PSD of rank exactly six.

## Exact center and preconditioner bounds

The center coordinates have denominator 2^56. The preconditioning matrix R has denominator 2^20. Exact arithmetic verifies

||F(y0)||_infinity < 2^-48,
||R||_infinity < 15,
||I - R J(y0)||_infinity < 1/64.

For all nine row blocks, positive exact Gaussian-elimination pivots verify B_i(y0)>0, and

||B_i(y0)^-1||_infinity < 9.

Each complex entry of C_i(y0) has |Re|+|Im| < 2. Since C_i has 18 entries, its operator norm is < 10.

To verify the inverse residual, the exact Jacobian is rounded to a dyadic matrix Jhat of denominator 2^20. The checker verifies the exact entrywise rounding error and uses

||I-RJ||_infinity <= ||I-R Jhat||_infinity + ||R||_infinity * 81 * max|J-Jhat|.

All integer matrix products use arbitrary-precision Python integers.

## Uniform derivative estimate

Set rho=2^-40, b=9, c=10, and Z=1+bc=91. On the selected-coordinate cube ||y-y0||_infinity <= rho, each complex entry of A_i changes in modulus by at most 2rho, hence its operator-norm change is at most 18rho.

The inequalities 18b rho < 1/2 and 36b rho < 1 ensure every B_i(y) remains positive and its inverse norm is at most 2b. Put X_i=B_i^-1 C_i and Z_i=[-X_i;I_3]. The resolvent identity gives

||Z_i(y)-Z_i(y0)||_2 <= 36 b Z rho,
||Z_i(y0)||_2 <= Z,
||Z_i(y)||_2 <= 2Z.

The differential of a Schur complement is dS_i=Z_i^* (dA_i) Z_i. A single selected real coordinate has a Hermitian row-matrix derivative of operator norm one. Thus each Jacobian entry changes by at most 108 b Z^2 rho. Consequently

||J(y)-J(y0)||_infinity <= L rho,
L = 81 * 108 * 9 * 91^2 = 651979692.

## Contraction theorem

Define T(y)=y-RF(y). On the entire cube,

||DT(y)||_infinity <= 1/64 + 15 L rho < 1/32.

Moreover,

||T(y)-y0||_infinity <= 15*2^-48 + (1/64 + 15 L rho)*rho < rho/8.

Thus T maps the cube into itself and is a strict contraction. It has a fixed point. Since ||I-RJ(y0)||<1, R is invertible, so F vanishes at that fixed point. All B_i remain positive, hence all nine A_i are PSD of rank exactly six. Their exact embedded sum is 3 I_27, proving the channel claim.

## Replay

Run:

python verify_mini1_q3_rank6.py

Keep mini1_q3_rank6_data.json beside the checker. Only Python standard-library modules are needed. The final line explicitly preserves the unresolved rank-five question.
