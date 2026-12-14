from c6_sat import *
import math
A,J=lattice('full')
def vertical(fidx,sidx):
    E=s.eye(11);f=E[:,fidx];s0=E[:,sidx]+f
    base=[f,s0];rest=[k for k in range(11) if k not in (fidx,sidx)]
    for i in rest:
        e=E[:,i];base.append(e-f*(s0.T*A*e)[0]-s0*(f.T*A*e)[0])
    T=s.Matrix.hstack(*base);assert abs(T.det())==1
    Q=-(T.T*A*T)[2:,2:];L,D=Q.LDLdecomposition()
    bound=[math.isqrt(int(s.floor(8*q))) for q in Q.inv().diagonal()]
    def root(v):
        residue=T.inv()*s.Matrix(v)
        assert all(t%2==0 for t in residue[:2])
        b=[0]*9
        def dfs(k,n):
            if k<0:
                if n==8:return T*s.Matrix([0,0,*b])
                return
            r=sum(L[i,k]*b[i] for i in range(k+1,9))
            for u in range(-bound[k],bound[k]+1):
                if (u-residue[k+2])%2:continue
                w=n+D[k,k]*(u+r)**2
                if w>8:continue
                b[k]=u;ret=dfs(k-1,w)
                if ret is not None:return ret
        return dfs(8,0)
    return root
if __name__=='__main__':
    data=json.loads((D/'c6_sat_full.json').read_text());d=data['denominator']
    R=[vertical(1,6),vertical(0,7)]
    for g in data['groups']:
        if g['index']!=2:continue
        w=[int(2*v/d) for v in g['generators'][0]]
        print('coset',w,'roots',[list(x) if x is not None else None for x in (r(w) for r in R)])

