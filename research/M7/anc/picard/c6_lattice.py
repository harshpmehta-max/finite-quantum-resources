import sympy as s
from itertools import combinations,product
from sympy.matrices.normalforms import smith_normal_form,hermite_normal_form
v=('F1','F2','Ea','Eb','ea','eb','X','Y','C','x','y','c');K=s.zeros(12)
def edge(a,b,n):i=v.index(a);j=v.index(b);K[i,j]=K[j,i]=n
edge('F1','F2',2)
for a in v[2:]:edge(a,a,-2)
edge('Ea','Eb',1);edge('ea','eb',1)
for a in ['C','c']:edge(a,'F1',1);edge(a,'F2',1)
for b in ['X','x']:edge('F2',b,1)
for b in ['Y','y']:edge('F1',b,1)
for a,b in [('X','Ea'),('Y','Ea'),('C','eb'),('x','ea'),('y','ea'),('c','Eb'),('C','X'),('C','Y'),('c','x'),('c','y')]:edge(a,b,1)
def gram(keys):I=[v.index(x) for x in keys];return K[I,I]
def report(keys):
    A=gram(keys);print(keys,A.rank(),A.det(),smith_normal_form(A,domain=s.ZZ).diagonal(),A.nullspace())
if __name__=='__main__':
    report(v[:6]+('C','c'));report(v)
    a=s.eye(12)[:,:6].row_join(s.eye(12)[:,6:9]*s.ones(3,1)).row_join(s.eye(12)[:,9:]*s.ones(3,1))
    b=a.T*K*a;print('whole signed divisors',b,b.det(),b.rank(),b.nullspace())

