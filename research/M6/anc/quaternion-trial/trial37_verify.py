"""Replay the Trial 37 certificates in exact integer and rational arithmetic.

    python trial37_verify.py verify trial37_certificate.json.gz

NumPy/SciPy are used for candidate generation and model indexing only. The
certificate tests use integer/Fraction arithmetic and integer FLINT products.
"""

import argparse
import gzip
import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from flint import fmpz_mat

from trial37_sdp import A, B, Model, add


def rational_sphere(parameters, sign=1):
    squared = sum(t*t for t in parameters)
    return [sign*(1-squared)/(1+squared)] + [2*t/(1+squared) for t in parameters]


def scalar_certificate():
    from scipy.optimize import least_squares, minimize

    a, b = np.array(A)/10000, np.array(B)/10000

    def unpack(v):
        q, r = v[:4], v[4:8]
        return q, r, np.exp(1j*v[8]), np.exp(1j*v[9])

    def score(q, r, z, w):
        return 2*np.real(np.vdot(z*q, a) + np.vdot(w*r, b) - np.vdot(z*q, w*r))

    def kkt(v):
        q, r, z, w = unpack(v)
        g = (z.conjugate()*(a-w*r)).real
        h = (w.conjugate()*(b-z*q)).real
        return np.r_[g-v[10]*q, h-v[11]*r, q@q-1, r@r-1,
                     np.vdot(z*q, a-w*r).imag, np.vdot(w*r, b-z*q).imag]

    def objective(v):
        q, r, z, w = unpack(v)
        g = (z.conjugate()*(a-w*r)).real
        h = (w.conjugate()*(b-z*q)).real
        return -score(q, r, z, w), -2*np.r_[g, h, np.vdot(z*q, a-w*r).imag,
                                              np.vdot(w*r, b-z*q).imag]

    def spheres(v):
        return [v[:4]@v[:4]-1, v[4:8]@v[4:8]-1]

    def sphere_jac(v):
        jac = np.zeros((2, 10))
        jac[0, :4] = 2*v[:4]
        jac[1, 4:8] = 2*v[4:8]
        return jac

    top = (-np.inf, None)
    for theta in np.arange(4)*np.pi/2:
        for phi in np.arange(4)*np.pi/2:
            z, w = np.exp(1j*theta), np.exp(1j*phi)
            q, r = (z.conjugate()*a).real, (w.conjugate()*b).real
            q, r = q/np.linalg.norm(q), r/np.linalg.norm(r)
            local = minimize(objective, np.r_[q, r, theta, phi], method='SLSQP', jac=True,
                             constraints=[{'type': 'eq', 'fun': spheres, 'jac': sphere_jac}],
                             options={'maxiter': 500, 'ftol': 1e-13}).x
            gradient = objective(local)[1]
            v = least_squares(kkt, np.r_[local, -local[:4]@gradient[:4]/2, -local[4:8]@gradient[4:8]/2],
                              ftol=1e-13, xtol=1e-13, gtol=1e-13).x
            q, r, z, w = unpack(v)
            q, r = q/np.linalg.norm(q), r/np.linalg.norm(r)
            val = score(q, r, z, w)
            if val > top[0]:
                top = val, (q, r, (z.real, z.imag), (w.real, w.imag))

    def encode(v):
        sign = 1 if v[0] >= 0 else -1
        return [sign, *[round(10**12*t/(1+sign*v[0])) for t in v[1:]]]

    return [encode(v) for v in top[1]]


def scalar_lower(certificate):
    q, r, (z_re, z_im), (w_re, w_im) = [
        rational_sphere([Q(t, 10**12) for t in row[1:]], row[0]) for row in certificate
    ]
    assert all(sum(t*t for t in v) == 1 for v in (q, r, (z_re, z_im), (w_re, w_im)))
    return (sum(t*(int(a.real)*z_re + int(a.imag)*z_im) for t, a in zip(q, A))
            + sum(t*(int(b.real)*w_re + int(b.imag)*w_im) for t, b in zip(r, B))) / 5000 \
        - 2*sum(s*t for s, t in zip(q, r))*(z_re*w_re+z_im*w_im)


def upper(model, certificate):
    dim = 2*len(model.rows)
    scale = certificate['scale']
    factor = certificate['factor']
    assert type(scale) is int and scale > 0
    assert len(factor) == dim and len(factor[0]) > 0
    rank = len(factor[0])
    assert all(len(row) == rank and all(type(v) is int for v in row) for row in factor)
    f = fmpz_mat(factor)
    gram = f * f.transpose()
    coefficients = {j: Q(v, 10000) for j, v in model.objective.items()}
    denominator = scale*scale
    shift = Q(certificate.get('shift', 0), denominator)
    assert shift >= 0
    for i, j, row, sign in model.real_entries():
        integer = int(gram[i, j])*sign*(1 if i == j else 2)
        if integer:
            add(coefficients, row, Q(integer, denominator))
        if i == j and shift:
            add(coefficients, row, -shift)
    constant = coefficients.pop(0, Q(0))
    # The full complex trace is 1 + 4 + 16; deleting rows only decreases it.
    residual = sum(abs(v) for v in coefficients.values()) + 42*shift
    return constant, residual


def write_certificate(float_result, target, shifted=False):
    import scipy.linalg as la

    model = Model()
    solution = np.load(float_result)
    n = 2*len(model.rows)
    values = solution['y'][1:]
    i, j = np.triu_indices(n)
    z = np.zeros((n, n))
    z[i, j] = values / np.where(i == j, 1, np.sqrt(2))
    z[j, i] = z[i, j]
    eigen, basis = la.eigh(z, check_finite=False)
    scale = 10**12
    shift = int(np.ceil(max(0., -float(eigen[0])+1e-13)*scale**2)) if shifted else 0
    eigen += shift/scale**2
    keep = eigen > 0
    factor = np.rint(scale*basis[:, keep]*np.sqrt(eigen[keep])).astype(np.int64)
    payload = {'scalar': scalar_certificate(),
               'dual': {'scale': scale, 'factor': factor.tolist(), 'shift': shift}}
    lo = scalar_lower(payload['scalar'])
    const, residual = upper(model, payload['dual'])
    print_bounds(lo, const, residual)
    with gzip.open(target, 'wt', encoding='utf-8') as certificate:
        json.dump(payload, certificate, separators=(',', ':'))


def outward(value, digits=15, up=False):
    integer = (value.numerator*10**digits + (value.denominator-1 if up else 0)) // value.denominator
    return f'{integer//10**digits}.{integer%10**digits:0{digits}d}'


def print_bounds(lo, const, residual):
    print('Primal scalar lower (rounded down):', outward(lo))
    print('Exact dual constant (rounded up):', outward(const, up=True))
    print('Exact dual residual and cone correction (rounded up):', outward(residual, up=True))
    print('Dual upper (rounded up):', outward(const+residual, up=True))
    print('Enclosure width (rounded up):', outward(const+residual-lo, up=True))


def verify(source):
    with gzip.open(source, 'rt', encoding='utf-8') as handle:
        certificate = json.load(handle)
    model = Model()
    lo = scalar_lower(certificate['scalar'])
    const, residual = upper(model, certificate['dual'])
    assert lo <= const+residual
    print_bounds(lo, const, residual)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['verify', 'generate'])
    parser.add_argument('certificate', type=Path)
    parser.add_argument('--solver-output', type=Path)
    parser.add_argument('--shifted', action='store_true')
    args = parser.parse_args()
    if args.action == 'generate':
        write_certificate(args.solver_output, args.certificate, args.shifted)
    else:
        verify(args.certificate)
