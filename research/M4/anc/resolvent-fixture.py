import sympy as sp

Q = sp.Rational
I = sp.eye(2)
O = sp.zeros(2)

E1 = sp.diag(Q(1, 4), 0)
E2 = sp.Matrix([[1, 1], [1, 1]]) / 8
E3 = I - E1 - E2

E = [E1, E2, E3]
r = [Q(1, 2), Q(1), Q(2)]

assert sum(E, O) == I
for e in E:
    assert e[0, 0] >= 0
    assert e[1, 1] >= 0
    assert e.det() >= 0

M = sum((ri * ei for ri, ei in zip(r, E)), O)

variance = (
    sum((ri**2 * ei for ri, ei in zip(r, E)), O)
    - M*M
)

assert variance.det() == Q(153, 4096)

expected = [Q(153, 22912), Q(1, 5184), Q(1, 43520)]

for s, determinant in zip(map(Q, [0, 1, 2]), expected):
    A = M + s*I

    defect = (
        sum((ei/(ri+s) for ri, ei in zip(r, E)), O)
        - A.inv()
    )

    variance_s = sum(
        ((M-ri*I)*ei*(M-ri*I)/(ri+s)
         for ri, ei in zip(r, E)),
        O
    )

    reconstructed = A.inv()*variance_s*A.inv()

    assert defect == reconstructed
    assert defect[0, 0] > 0
    assert defect.det() == determinant

    print("s =", s, "determinant =", defect.det())

print("Exact identities and positivity verified.")
