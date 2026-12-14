from fractions import Fraction as Q
import numpy as np
from quaternion_model import A,B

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


def outward(value, digits=15, up=False):
    integer = (value.numerator*10**digits + (value.denominator-1 if up else 0)) // value.denominator
    return f'{integer//10**digits}.{integer%10**digits:0{digits}d}'


def entry_start():
    c = np.zeros((9, 9), complex)
    c[0, 1:5], c[0, 5:] = np.asarray(A)/10000, np.asarray(B)/10000
    c[5:, 1:5] = -np.eye(4)
    c += c.conj().T.copy()
    x = np.eye(9, dtype=complex)
    u = np.zeros_like(x)
    for _ in range(15000):
        g = x-u+c
        g[0, 0] = 1
        for sl in (slice(1, 5), slice(5, 9)):
            r = g[sl, sl].real.copy()
            g[sl, sl] = r+(1-np.trace(r))*np.eye(4)/4
        v, b = np.linalg.eigh(g+u)
        x = (b*np.maximum(v, 0))@b.conj().T
        u += g-x
    coeff = c-u
    z = -c.copy()
    z[0, 0] = coeff[0, 0].real
    for sl in (slice(1, 5), slice(5, 9)):
        z[sl, sl] = np.trace(coeff[sl, sl]).real*np.eye(4)/4+1j*coeff[sl, sl].imag
    return x, z


