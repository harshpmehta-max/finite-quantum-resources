from pathlib import Path
import sympy as S,json
D=Path(__file__).resolve().parent;t=S.Symbol('t')
def fr(p,a):
    tt=json.loads(max(D.glob(f'c6_tr_{p}_{a}_*.json'),key=lambda u:int(u.stem.split('_')[-1])).read_text());b=[S.Rational(v,p**i)-(11 if p%4==1 or i%2==0 else 3) for i,v in enumerate(tt,1)]
    c=[1]
    for j in range(1,len(b)+1):c.append(-sum(c[j-i]*b[i-1] for i in range(1,j+1))/j)
    assert c[5]!=0 and abs(c[6]/c[5])==1
    sig=c[6]/c[5];assert len(c)<8 or c[7]==sig*c[4];full=c[:6]+[sig*q for q in c[:6][::-1]]
    for j in range(1,len(b)+1):
        assert sum(full[i]*b[j-i-1] for i in range(j))+j*full[j]==0
    ch=S.factor(sum(q*t**(11-i) for i,q in enumerate(full)))
    print(p,'residual',ch)
    big=S.expand(ch*(t-1)**(11 if p%4==1 else 7)*(t+1)**(0 if p%4==1 else 4))
    fac=S.factor_list(big,t)[1];n=0;mults=[]
    for g,k in fac:
        cyc=next((i for i in range(1,201) if S.rem(S.cyclotomic_poly(i,t),g,t)==0),0)
        print('factor',g,'mult',k,'cyclotomic',cyc)
        if not cyc:assert S.Poly(g,t).is_irreducible and any(not a.is_Integer for a in S.Poly(g,t).monic().all_coeffs())
        if cyc:n+=S.degree(g,t)*k;mults.append(cyc)
    m=int(S.ilcm(1,*mults))
    eig=S.Poly(big,t).monic()
    qm=S.resultant(eig.as_expr(),S.Symbol('U')-t**m,t);U=S.Symbol('U')
    v=S.cancel(qm/(U-1)**n).subs(U,1)
    d=S.factorint(abs(S.numer(v)*S.denom(v)*p**(m%2)));sq=(-1)**(n-1)*S.prod(q for q,k in d.items() if k%2)
    print('geometric upper',n,'Artin-Tate field extension',m,'signed squareclass',sq)
    return n,sq
if __name__=='__main__':
    [fr(p,a) for p,a in [(11,1),(53,6),(59,7),(73,32),(79,25),(107,16)]]


