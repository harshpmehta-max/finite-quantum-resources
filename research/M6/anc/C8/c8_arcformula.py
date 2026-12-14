"""Analytic rank-six Gram on twelve words. No fitted matrix data are used."""
from c8_arc17 import verify,v,W,ex,sp
def run():
    L=1-v*v
    a=sp.Matrix([1,-sp.Rational(1,2),-sp.Rational(1,2)]);b=sp.Matrix([0,1,1])
    blocks={0:L*a*a.T,2:L*b*b.T/4}
    for m,s in [(1,1),(3,-1)]:
        r=-L*(1-sp.I*s)/4;t=r.conjugate()
        M=sp.Matrix([[1+s*v,r,t],[t,L/4,-sp.I*v*L/4],[r,sp.I*v*L/4,L/4]])
        K=M[1:,1:];schur=M[0,0]-(M[0,1:]*K.inv()*M[1:,0])[0]
        assert sp.cancel(schur)==0 and sp.factor(K.det()-L**3/16)==0
        blocks[m]=M
    ws=[w for w in W if all(i in (0,1) for i in ex(w))]
    words=[[(j+1,) if d==0 else (1+j,(j+d)%4+1) for j in range(4)] for d in [0,1,3]]
    Q=sp.zeros(17)
    for r in range(3):
        for t in range(3):
            for j in range(4):
                for k in range(4):
                    Q[ws.index(words[r][j]),ws.index(words[t][k])]=sp.expand(sum(sp.I**(-m*(k-j))*b0[r,t] for m,b0 in blocks.items())/4)
    assert Q==Q.H
    verify(Q,1-v*v,v*(1-v),v*(1-v),2*v,v)
if __name__=='__main__':run()
