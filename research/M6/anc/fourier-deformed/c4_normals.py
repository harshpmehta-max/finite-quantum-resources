from pathlib import Path
import itertools as it
import sympy as sp
O=sp.I;B=sp.Matrix([[1]+[-int(i==j) for j in range(4)] for i in range(4)])
def vec(*x):return sp.Matrix([x])
def sq(x):return x.conjugate().T*x
def coll(t=0,eps=sp.Rational(1,16),mix=sp.Rational(1,128)):
 t=sp.Rational(t);v=sp.cancel((1+O*t)/(1-O*t))
 R=vec(1,v**2,0,0);A=vec(1/v,0,0,0);Y=vec(0,0,1,0);Z=vec(0,0,0,1)
 m=A.conjugate().T*Y
 return (sq(R)+sq(Y)+sq(Z)+eps*(m-m.conjugate().T)/O+mix*sq(R+(1+O)*Y+(2-O)*Z)).applyfunc(sp.simplify)
def curve(M=3,delta=sp.Rational(1,24)):
 R=vec(0,0,-O,1); T=vec(-1,1,-M,0);Y=vec(0,0,1,0)
 return sq(R)+sq(T)-delta*sq(Y)
def audit():
 for nm,L in [('collision',coll()),('split',coll(sp.Rational(1,4))),('curve',curve())]:
  H=B.T*L*B
  assert all(H[i,i].is_positive for i in range(5))
  flux=[sp.im(H[i,j]*H[j,k]*H[k,i]) for i,j,k in it.combinations(range(5),3)]
  cuts=[H.extract(ids,[k for k in range(5) if k not in ids]).rank() for ids in it.combinations(range(5),2)]
  assert any(flux) and (any(L.extract(a,a).det()<0 for k in range(1,5) for a in it.combinations(range(4),k)))
  print(nm,'Hessian rank',L.applyfunc(sp.re).rank(),'positive diagonals',list(H.diagonal()),'triangle',next(x for x in flux if x),'cut ranks',cuts)
 print('curve defect squared constant strictly below 12:',sp.simplify(12*(3*sp.sqrt(2)-2)**2-(3*(1+sp.sqrt(2)))**2-4))
if __name__=='__main__':audit()
