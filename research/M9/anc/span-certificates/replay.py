"""Verify shipped LP witnesses using exact arithmetic and no optimization call."""
from fractions import Fraction as F
from pathlib import Path
import gzip
import json
import sympy as sp
import thermal_lp as lp

root=Path(__file__).resolve().parent
record=json.loads((root/'results.json').read_text(encoding='utf-8-sig'))
prefix=''
def verify(m,obj,cap):
    n=len(m.names)
    blob=gzip.decompress((root/'certificates'/f'{prefix}_{n}.json.gz').read_bytes())
    d=json.loads(blob)
    assert (d['n'],d['equalities'],d['inequalities'],d['obj'])==(n,len(m.eq),len(m.le),obj)
    def vec(name): return {int(i):F(v) for i,v in d[name].items()}
    def dot(row,x): return sum(k*x[i] for i,k in row.items() if i in x)
    if 'primal' in d:
        x=vec('primal')
        assert all(v>=0 for v in x.values())
        assert all(dot(row,x)==b for row,b in m.eq)
        assert all(dot(row,x)<=b for row,b in m.le)
        assert x.get(obj,0)==F(d['val'])
    if 'dual' in d:
        lhs={}; value=F()
        for rows,mult in ((m.eq,vec('y')),(m.le,vec('z'))):
            for i,v in mult.items():
                if rows is m.le: assert v<=0
                row,b=rows[i]; value+=v*b
                for j,k in row.items(): lhs[j]=lhs.get(j,0)+k*v
        assert value==F(d['dual']) and all(v<=int(i==obj) for i,v in lhs.items())
    return d.get('dual'),d.get('val')
lp.Model.solve=verify
nchecked=0
for case in record['lp']:
    t,N,a=case['t'],case['N'],F(case['a'])
    for name,field,fn in [('shell','shell',lp.shell),('physical','slot_inner',lp.slots),
                          ('ground','single_ground_probe_shell',lambda t,N,a:lp.shell(t,N,a,True))]:
        if field not in case: continue
        prefix=f't{t}_n{N}_a{a.numerator}-{a.denominator}_{name}'
        ans=fn(t,N,a)
        assert ans==(case[field]['dual'],case[field]['primal'])
        nchecked+=1

# Independently rebuild the cut rows and the three-round physical synthesis LP.
from cut_test import inequality
from shell_gram import linear
from physical_three import physical
for family in ('cut','gram','transducer'):
    for path in sorted(root.glob(f'{family}_n*.json')):
        case=json.loads(path.read_text(encoding='utf-8-sig'))
        t,N,a=case['t'],case['N'],F(case['a'])
        prefix=case['tag']
        if family=='cut':
            ans=lp.shell(t,N,a,equilibrium=True,facets=[inequality(t,s) for s in case['cuts']])
        elif family=='gram':
            ans=lp.shell(t,N,a,equilibrium=True,facets=[linear(s) for s in case['specs']])
        else:
            ans=physical(N,a)
        assert ans==(case['exact']['dual'],case['exact']['primal'])
        nchecked+=1
assert nchecked==len(list((root/'certificates').glob('*.json.gz')))==51

# Physical qutrit-qutrit gate at span E, followed by tracing the counted heat bath.
d=3;U=sp.eye(d*d);c=sp.Rational(5,13);s=sp.Rational(12,13)
for i in (1,2):
    a,b=i,3*i; U[a,a]=U[b,b]=c; U[a,b]=-s; U[b,a]=s
H=sp.diag(0,1,1)
assert U.T*U==sp.eye(9)
Etot=sp.kronecker_product(H,sp.eye(3))+sp.kronecker_product(sp.eye(3),H)
assert U*Etot==Etot*U
tau=sp.diag(sp.Rational(1,2),sp.Rational(1,4),sp.Rational(1,4))
q=s**2/2
for i in range(3):
    for j in range(3):
        X=sp.zeros(3);X[i,j]=1
        if (i==0)!=(j==0): X*=0 # input band pinching by a flat phase bit
        out=U*sp.kronecker_product(X,tau)*U.T
        actual=sp.Matrix(3,3,lambda a,b:sum(out[3*a+h,3*b+h] for h in range(3)))
        ideal=(1-q)*X+q*sp.diag(X[1,1]+X[2,2],X[0,0]/2,X[0,0]/2)
        assert actual==ideal

# Controlled last-round quartic root and three-round strict test, entirely exact.
w,r,m=sp.symbols('w r m')
Q=sp.Rational(3,2)*w**2+(2*r*(m+r)**2-m**2-2*m*r-3*r**2)*w-r**2*m*(m+2*r)
root2=(2+sp.sqrt(2))/4
assert sp.simplify(Q.subs({m:(1+sp.sqrt(2))/2,r:sp.Rational(1,2),w:root2}))==0
q3=sp.simplify(Q.subs({m:(1+sp.sqrt(3))/2,r:sp.Rational(7,10),w:sp.Rational(179,200)}))
assert q3>0
print(json.dumps(dict(status='PASS',rational_lp_files=nchecked,qutrit_unitary=9,
                      exact_channel_entries=81,three_round_quartic=str(q3),
                      two_round_weight=str(root2)),indent=2))
