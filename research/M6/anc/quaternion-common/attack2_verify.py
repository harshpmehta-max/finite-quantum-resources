"""Root isolation and an exact degree-four cyclic SOS for the common-base Attack 2.

    python attack2_verify.py verify attack2.json.gz

The last correction is specified by the constructive identity in the report.
Verification uses rational integer arithmetic and outward mpmath intervals.
"""

import argparse
import gzip
import json
from fractions import Fraction as Q

import numpy as np
from flint import fmpz_mat
from mpmath import iv, mp

from quaternion_model import A, B, Model, add, product
from candidate_tools import outward, scalar_certificate


N = 8
ROOT_SCALE = 10**38
PRECONDITION_SCALE = 10**28
RADIUS = Q(1, 10**32)
SIGMA = Q(8, 10**6)
FINAL_MARGIN = Q(79, 10**7)


class Jet:
    """Second derivatives in the eight real stereographic coordinates."""

    def __init__(self, value, gradient=None, hessian=None):
        self.v = value
        self.g = [0]*N if gradient is None else gradient
        self.h = [[0]*N for _ in range(N)] if hessian is None else hessian

    @staticmethod
    def coerce(value):
        return value if isinstance(value, Jet) else Jet(value)

    def __add__(self, other):
        other = self.coerce(other)
        return Jet(self.v+other.v, [a+b for a,b in zip(self.g,other.g)],
                   [[a+b for a,b in zip(x,y)] for x,y in zip(self.h,other.h)])

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, [-a for a in self.g], [[-a for a in row] for row in self.h])

    def __sub__(self, other):
        return self + -self.coerce(other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = self.coerce(other)
        a, b = self, other
        return Jet(a.v*b.v, [a.g[i]*b.v+a.v*b.g[i] for i in range(N)],
                   [[a.h[i][j]*b.v+a.v*b.h[i][j]+a.g[i]*b.g[j]+a.g[j]*b.g[i]
                     for j in range(N)] for i in range(N)])

    __rmul__ = __mul__

    def reciprocal(self):
        y = 1/self.v
        return Jet(y, [-t*y*y for t in self.g],
                   [[2*self.g[i]*self.g[j]*y*y*y-self.h[i][j]*y*y for j in range(N)]
                    for i in range(N)])

    def __truediv__(self, other):
        if isinstance(other, Jet):
            return self * other.reciprocal()
        typed_zero = self.v*0
        return Jet(self.v/other, [(typed_zero+x)/other for x in self.g],
                   [[(typed_zero+x)/other for x in row] for row in self.h])


def sphere(p, sign):
    t = sum(x*x for x in p)
    return [sign*(1-t)/(1+t)] + [2*x/(1+t) for x in p]


def coordinates(p, signs):
    return [sphere(p[a:b], sign) for a,b,sign in zip((0,3,6,7),(3,6,7,8),signs)]


A_NUM = ((-17,8),(0,15),(4,4),(0,0))
B_NUM = ((-25,31),(-15,15),(20,8),(0,0))


def scales(value):
    from math import isqrt
    if isinstance(value, Jet):
        value = value.v
    if isinstance(value, Q):
        denominator = 10**44
        getroot = lambda n: Q(isqrt(n*denominator**2), denominator)
    else:
        getroot = iv.sqrt if hasattr(value, '_mpi_') else mp.sqrt
    return getroot(10)/40, getroot(457)/914


def score(p, signs):
    q,r,(zr,zi),(wr,wi) = coordinates(p,signs)
    sa,sb = scales(p[0])
    a = sum(x*(zr*ar+zi*ai) for x,(ar,ai) in zip(q,A_NUM))*sa
    b = sum(x*(wr*br+wi*bi) for x,(br,bi) in zip(r,B_NUM))*sb
    return 2*(a+b)-2*sum(x*y for x,y in zip(q,r))*(zr*wr+zi*wi)


def derivatives(p, signs):
    return score([Jet(v, [int(i==j) for j in range(N)]) for i,v in enumerate(p)], signs)


def as_iv(q):
    return iv.mpf(q.numerator)/q.denominator


def isolate(payload):
    iv.dps = 75
    signs = payload['signs']
    assert len(signs)==4 and all(s in (-1,1) for s in signs)
    center = [Q(x, ROOT_SCALE) for x in payload['root_center']]
    assert len(center)==N and all(abs(x)+RADIUS<1 for x in center)
    box = [iv.mpf([as_iv(x-RADIUS).a, as_iv(x+RADIUS).b]) for x in center]
    at_center = derivatives([as_iv(x) for x in center],signs)
    in_box = derivatives(box,signs)
    d = [[Q(x,PRECONDITION_SCALE) for x in row] for row in payload['preconditioner']]
    assert len(d)==N and all(len(row)==N for row in d)
    d = [[as_iv(x) for x in row] for row in d]
    displacement = [sum(a*b for a,b in zip(row,at_center.g)) for row in d]
    derivative = [[int(i==j)-sum(d[i][k]*in_box.h[k][j] for k in range(N))
                   for j in range(N)] for i in range(N)]
    assert all(abs(x).b < as_iv(RADIUS/2).a for x in displacement)
    assert all(sum(abs(x) for x in row).b < iv.mpf('0.5').a for row in derivative)
    return center, signs, in_box.v


def exact_gram(payload):
    scale = payload['scale']
    q = list(map(fmpz_mat, (payload['gram_re'],payload['gram_im'])))
    chol = list(map(fmpz_mat, (payload['chol_re'],payload['chol_im'])))
    n = q[0].nrows()
    assert all(m.nrows()==n and m.ncols()==n for m in [*q,*chol])
    qr,qi = q
    assert qr==qr.transpose() and qi==-qi.transpose()
    l,m = chol
    er = qr*scale-l*l.transpose()-m*m.transpose()
    ei = qi*scale-m*l.transpose()+l*m.transpose()
    for i in range(n):
        assert Q(int(er[i,i]),scale*scale)-SIGMA > Q(
            sum(abs(int(er[i,j]))+abs(int(ei[i,j])) for j in range(n) if j!=i),scale*scale)
    return qr,qi,scale


def gaussian_mul(a,b,conjugate_a=False):
    ar,ai = a
    br,bi = b
    ai = -ai if conjugate_a else ai
    return ar*br-ai*bi, ar*bi+ai*br


def rotated_terms(center, signs):
    q,r,z,w = coordinates(center,signs)

    def rotation(v,phase):
        re = [[Q(0)]*4 for _ in range(4)]
        for j in range(4):
            for k in range(4):
                i,s = product(j,k)
                re[i][k] = s*v[j]
        return [[(x*phase[0],x*phase[1]) for x in row] for row in re]

    tl,tr = rotation(q,z),rotation(r,w)
    sa,sb = scales(center[0])
    a,b = [[tuple(sum(column) for column in zip(*(gaussian_mul(T[k][j],(re*s,im*s),True)
              for k,(re,im) in enumerate(nums)))) for j in range(4)]
           for T,nums,s in ((tl,A_NUM,sa),(tr,B_NUM,sb))]
    cross = [[tuple(-sum(t) for t in zip(*(gaussian_mul(tl[k][i],tr[k][j],True)
                  for k in range(4)))) for j in range(4)] for i in range(4)]
    return a,b,cross


def residual(model, center, signs, gram):
    qr,qi,scale = gram
    assert qr.nrows()==len(model.rows)-1
    coefficients = {0: score(center,signs)}
    a,b,cross = rotated_terms(center,signs)
    for off,side in ((0,a),(8,b)):
        for i,(re,im) in enumerate(side):
            model.accumulate(coefficients,{},(off+2*i,),-2*re)
            model.accumulate({},coefficients,(off+2*i,),-2*im)
    for i,row in enumerate(cross):
        for j,(re,im) in enumerate(row):
            model.accumulate(coefficients,{},(2*i+1,8+2*j),-2*re)
            model.accumulate({},coefficients,(2*i+1,8+2*j),2*im)
    # Accumulate integer coefficients before expanding the exact ideal quotient.
    polynomial = {}
    e = [int(all(k in (0,1,8,9) for k in row)) for row in model.rows]
    for i,wi in enumerate(model.rows[1:],1):
        si = tuple(k^1 for k in wi[::-1])
        for j in range(1,i+1):
            wj = model.rows[j]
            real = -int(qr[i-1,j-1])*(1 if i==j else 2)
            imag = -2*int(qi[i-1,j-1])
            for left,right,mult in ((si,wj,1),(si,(),-e[j]),((),wj,-e[i]),((),(),e[i]*e[j])):
                if mult:
                    model.accumulate(polynomial,{},left+right,real*mult)
                    model.accumulate({},polynomial,left+right,imag*mult)
    add(coefficients,polynomial,Q(1,scale))
    reduced = model.expand(coefficients.items())
    # On |p_i|<1, sphere coordinates are 16-Lipschitz in max norm.
    # The exact rotated gap coefficients have total perturbation at most 10^6*r.
    # Their moments have degree <=2; each ideal expansion has l1 norm <=4.
    low_expansions = [sum(abs(v) for v in model.expansion[i].values()) for i,(w,_) in
                      enumerate(model.keys) if len(w)<=2]
    assert max(low_expansions)<=4
    return sum(abs(v) for v in reduced.values()) + 4*10**6*RADIUS + Q(1,10**36)


def verify(payload):
    center, signs, interval = isolate(payload)
    gram = exact_gram(payload)
    eta = residual(Model(),center,signs,gram)
    assert SIGMA-2000*eta >= FINAL_MARGIN
    lo,hi = [Q(x,10**23) for x in payload['score_box']]
    assert hi-lo == Q(1,10**23)
    assert interval.a > as_iv(lo).b and interval.b < as_iv(hi).a
    print('Unique stationary point in the certified stereographic box.')
    print('Exact Gram eigenvalue lower bound:', SIGMA)
    print('Bound on cyclic coefficient residual:', outward(eta,18,up=True))
    print('SOS correction operator norm at most:', outward(2000*eta,18,up=True))
    print('Exact shared optimum lies in (', outward(lo,23), ',',outward(hi,23),')')
    print('Certified corrected SOS margin:', FINAL_MARGIN)


def generate(source):
    from scipy.linalg import cholesky

    mp.dps = 74
    charts = scalar_certificate()
    signs = [row[0] for row in charts]
    start = [mp.mpf(t)/10**12 for row in charts for t in row[1:]]
    root = mp.findroot(lambda *p: derivatives(p,signs).g, start,
                       J=lambda *p: mp.matrix(derivatives(p,signs).h), tol=mp.mpf('1e-66'))
    inverse = mp.inverse(mp.matrix(derivatives(root,signs).h))
    print('Discovery score:',mp.nstr(score(list(root),signs),68),flush=True)
    matrix = 2*np.load(source)['gram']
    scale = 10**15
    chol = cholesky(matrix-float(SIGMA)*np.eye(len(matrix))-1e-8*np.eye(len(matrix)),lower=True)
    result = {'root_center':[int(mp.nint(t*ROOT_SCALE)) for t in root], 'signs':signs,
              'preconditioner':[[int(mp.nint(inverse[i,j]*PRECONDITION_SCALE)) for j in range(N)]
                                 for i in range(N)],'scale':scale}
    for name, data in (('gram',matrix),('chol',chol)):
        result[name+'_re'] = np.rint(data.real*scale).astype(np.int64).tolist()
        result[name+'_im'] = np.rint(data.imag*scale).astype(np.int64).tolist()
    low = int(mp.floor(score(list(root),signs)*10**23))
    result['score_box'] = [low,low+1]
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['verify','generate'])
    p.add_argument('certificate')
    p.add_argument('--solver-output')
    args=p.parse_args()
    if args.action=='generate':
        payload=generate(args.solver_output)
        with gzip.open(args.certificate,'wt',encoding='utf-8') as out:
            json.dump(payload,out,separators=(',',':'))
        verify(payload)
    else:
        with gzip.open(args.certificate,'rt',encoding='utf-8') as inp:
            verify(json.load(inp))


if __name__=='__main__':
    main()
