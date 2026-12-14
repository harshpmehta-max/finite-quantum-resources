import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import splu

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'outputs'))
from trial37_sdp import Model, A, B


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


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--bound', type=float, default=4.703418)
    p.add_argument('--iters', type=int, default=18000)
    p.add_argument('--file', default='work/dual_candidate.npz')
    p.add_argument('--warm')
    args = p.parse_args()
    model = Model()
    data, _ = model.scs_data()
    map_ = -data['A'][1:, :].tocsr()
    adjoint = map_.T.tocsr()
    factor = splu((adjoint@map_).tocsc())
    target = data['c'].copy()
    target[0] += args.bound
    n = len(model.rows)
    i, j = np.triu_indices(2*n)
    scale = np.where(i == j, 1., np.sqrt(2.))

    def pack(z):
        large = np.block([[z.real, -z.imag], [z.imag, z.real]])
        return scale*large[i, j]

    def unpack(v):
        large = np.empty((2*n, 2*n))
        large[i, j] = v/scale
        large[j, i] = large[i, j]
        return 0.5*(large[:n,:n]+large[n:,n:]+1j*(large[n:,:n]-large[:n,n:]))

    def affine(v):
        return v+map_@factor.solve(target-adjoint@v)

    x, z = entry_start()
    print('Entry estimate', np.sum((x*z.T)).real, 'dual diag', z.diagonal(), flush=True)
    small = [model.rows.index(w) for w in ((), *((i,) for i in range(0,16,2)))]
    overlap = np.zeros((n,n), complex)
    overlap[np.ix_(small,small)] = 0.5*z
    if args.warm:
        w = np.load(args.warm)['y'][1:]
    else:
        w = pack(overlap)
    best = -np.inf
    for iteration in range(args.iters):
        q = affine(w)
        eigen, basis = eigh(unpack(2*q-w), check_finite=False, driver='evd')
        pos = eigen > 0
        psd = pack((basis[:,pos]*eigen[pos])@basis[:,pos].conj().T)
        w += 1.6*(psd-q)
        if iteration % 100 == 0 or iteration+1 == args.iters:
            err = eigh(unpack(q), subset_by_index=(0,0), eigvals_only=True, check_finite=False)[0]
            print(iteration, 'affine minimum eigen', err, 'distance', np.linalg.norm(psd-q),
                  'dual upper via shift', args.bound+42*max(0,-err), flush=True)
            if err > best:
                best = err
                np.savez(args.file, y=np.r_[args.bound, q])
            if err > -1e-8:
                break


if __name__ == '__main__':
    main()
