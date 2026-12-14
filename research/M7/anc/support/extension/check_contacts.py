from pathlib import Path
import sys
root = Path(__file__).resolve().parent
sys.path.insert(0, str(root / 'basis' / 'mn'))
from cert import StrikeFace, coeffs, degree, powers, rows, star, acb_mat, arb_mat, arb

for case in ('cyc', 'trans'):
    face = StrikeFace(case)
    face.verify()
    _, _, H, phases = coeffs(case)
    lam = acb_mat([[-H[i+1,j+1] for j in range(4)] for i in range(4)])
    E = acb_mat([[powers(z, degree(word,4)) for z in phases] for word in rows(False)[:9]])
    det = (star(E)*E).det().real
    assert det > (5269 if case == 'cyc' else 0)
    for k, z in enumerate(phases):
        gradient_half = lam * acb_mat([[1-v] for v in z])
        hess = arb_mat([[2*(z[i].conjugate()*(lam[i,j]*z[j] + (gradient_half[i,0] if i==j else 0))).real
                         for j in range(4)] for i in range(4)])
        minors = [arb_mat([[hess[i,j] for j in range(m)] for i in range(m)]).det() for m in range(1,5)]
        assert all(v > 0 for v in minors)
        if case == 'cyc' and k > 0:
            assert minors[-1] > 20
        print(case, 'contact', k, 'positive definite; determinant', minors[-1])
    print(case, len(phases), 'signed-singleton evaluation determinant', det)
