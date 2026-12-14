"""Exact symbolic 17-word Gram on the entire C=B coexistence wall."""
from c8_verify import *
v=sp.symbols('v',real=True)
path=D/'c8_arc17.json'
def write():
    nodes=[F(1,4),F(1,3),F(1,2),F(2,3)]
    proposal=[]
    for t in nodes:
        nm='c8_sprwall' if t==F(1,2) else f'c8_spr{t.numerator}_{t.denominator}'
        raw=np.load(D/(nm+'.npz'))['Q']*float(t*(1-t))
        proposal.append([[[(str(F(float(x)).limit_denominator(5000))) for x in [a.real,a.imag]] for a in row] for row in raw])
    path.write_text(json.dumps(proposal))
def run():
    raw=json.loads(path.read_text());nodes=list(map(sp.Rational,['1/4','1/3','1/2','2/3']))
    Q=sp.zeros(17)
    for i,t in enumerate(nodes):
        l=sp.prod((v-s)/(t-s) for s in nodes if t!=s)
        Q+=sp.Matrix([[sp.Rational(a)+sp.I*sp.Rational(b) for a,b in row] for row in raw[i]])*l
    Q=Q.applyfunc(sp.expand);assert Q==Q.H
    verify(Q,1-v*v,v*(1-v),v*(1-v),2*v,v)
def verify(Q,a,b,c,d,param):
    w=[t for t in W if all(i in (0,1) for i in ex(t))]
    U=sp.Matrix([[sp.I**(-j*k) for k in range(4)] for j in range(4)])
    H=sp.zeros(5)
    for j in range(1,5):H[0,j]=H[j,0]=a
    H[1:,1:]=-U.H*sp.diag(a+b,0,c,d)*U/4
    for j in range(5):H[j,j]=0
    from collections import defaultdict
    tar=defaultdict(lambda:sp.S.Zero);got=defaultdict(lambda:sp.S.Zero)
    tar[()]=sum(H)
    for i,j in product(range(5),repeat=2):tar[cyc(adj(W[i])+W[j])]-=H[i,j]
    for i,j in product(range(17),repeat=2):got[cyc(adj(w[i])+w[j])]+=Q[i,j].conjugate()
    assert all(sp.expand(got[t]-tar[t])==0 for t in tar.keys()|got.keys())
    fac=sp.factor_list(Q.charpoly().as_expr());print('exact cyclic identity, characteristic factors',fac,flush=True)
    xx=next(k for k in Q.charpoly().as_expr().free_symbols if k!=param)
    nr=0
    for pol,mul in fac[1]:
        if pol==xx:continue
        cfs=sp.Poly(pol,xx).all_coeffs()
        # For Hermitian matrices, nonnegative coefficients of det(xI+Q) imply no negative eigenvalues.
        for j,cf in enumerate(cfs):
            rf=sp.cancel((-1)**j*cf/cfs[0]);p=sp.Poly(rf,param)
            if p.is_zero:continue
            assert p.eval(sp.Rational(1,2))>0
            assert all(a[1]<=0 or a[0]>=1 for a,k in p.intervals(eps=sp.Rational(1,100000))),(j,p)
        nr+=int(mul)*(len(cfs)-1)
    print('symbolic PSD on 0 < parameter < 1, constant rank',nr,flush=True)
if __name__=='__main__':
    import sys
    if '--build' in sys.argv:write()
    run()

