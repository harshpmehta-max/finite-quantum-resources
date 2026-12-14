#!/usr/bin/env python3
"""Exact rational Banach certificate: Miniature 1, q=3, Kraus rank <=6.
Only Python's standard library is used. No numerical solver is invoked.
"""
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
import json

class G:
    __slots__=('x','y')
    def __init__(self,x=0,y=0): self.x=Q(x);self.y=Q(y)
    def __add__(self,b):
        if not isinstance(b,G):b=G(b)
        return G(self.x+b.x,self.y+b.y)
    __radd__=__add__
    def __neg__(self):return G(-self.x,-self.y)
    def __sub__(self,b):return self+-b
    def __mul__(self,b):
        if not isinstance(b,G):b=G(b)
        return G(self.x*b.x-self.y*b.y,self.x*b.y+self.y*b.x)
    __rmul__=__mul__
    def __truediv__(self,b):
        if not isinstance(b,G):b=G(b)
        d=b.x*b.x+b.y*b.y
        return G((self.x*b.x+self.y*b.y)/d,(self.y*b.x-self.x*b.y)/d)
    def __bool__(self):return bool(self.x or self.y)
Z=G();O=G(1);II=G(0,1)
conj=lambda z:G(z.x,-z.y)
abs1=lambda z:abs(z.x)+abs(z.y)

def mm(A,B):return [[sum((u*v for u,v in zip(row,col)),Z) for col in zip(*B)] for row in A]
def inverse_positive(A):
    n=len(A);T=[row[:]+[O if i==j else Z for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        v=T[j][j]
        assert v.y==0 and v.x>0, 'Exact positive-pivot check failed'
        T[j]=[w/v for w in T[j]]
        for i in range(n):
            if i!=j:
                f=T[i][j]
                if f:T[i]=[u-f*v for u,v in zip(T[i],T[j])]
    return [row[n:] for row in T]
def pack(A):
    assert all(A[i][i].y==0 for i in range(3))
    return [A[i][i].x for i in range(3)]+[A[0][1].x,A[0][1].y,A[0][2].x,A[0][2].y,A[1][2].x,A[1][2].y]
def round_dyadic(v,power):
    num=v.numerator*(1<<power);den=v.denominator
    return (num+den//2)//den if num>=0 else -((-num+den//2)//den)

path=Path(__file__).with_name('mini1_q3_rank6_data.json')
data=json.loads(path.read_text())
assert data['x_power']==56 and data['R_power']==20 and data['rho_power']==40
x=[Q(v,1<<56) for v in data['x_int']]
piv=data['piv'];edges=data['edges'];perms=data['perms'];Ri=data['R_int'];n=81
assert len(x)==162 and len(piv)==81 and len(set(piv))==81 and all(0<=j<162 for j in piv)
assert len(perms)==9 and all(sorted(p)==list(range(9)) for p in perms)
assert len(Ri)==81 and all(len(row)==81 for row in Ri)
cols=list(product(range(3),repeat=3));rows=list(product(range(3),repeat=2))
supports=[[j for j,(a,b,h) in enumerate(cols) if (y-a-b*xx-h*xx*xx)%3==0] for xx,y in rows]
assert all(len(s)==9 for s in supports)
expected=[]
for j in range(27):
    for l in range(j+1,27):
        common=[i for i,s in enumerate(supports) if j in s and l in s]
        assert len(common)<=2
        if len(common)==2:
            i,h=common
            expected.append([i,supports[i].index(j),supports[i].index(l),h,supports[h].index(j),supports[h].index(l)])
assert edges==expected and len(edges)==81
A=[[[O if j==l else Z for l in range(9)] for j in range(9)] for i in range(9)]
for e,(i,u,v,h,u2,v2) in enumerate(edges):
    w=G(x[2*e],x[2*e+1]);A[i][u][v]=w;A[i][v][u]=conj(w);A[h][u2][v2]=-w;A[h][v2][u2]=-conj(w)
Fs=[];Zs=[]
for i,p in enumerate(perms):
    ap=[[A[i][u][v] for v in p] for u in p]
    B=[row[:6] for row in ap[:6]];C=[row[6:] for row in ap[:6]];D=[row[6:] for row in ap[6:]]
    BI=inverse_positive(B)
    assert max(sum(abs1(w) for w in row) for row in BI)<9
    assert max(abs1(w) for row in C for w in row)<2
    BC=mm(BI,C)
    S=mm([[conj(C[j][i]) for j in range(6)] for i in range(3)],BC)
    S=[[D[u][v]-S[u][v] for v in range(3)] for u in range(3)]
    Fs+=pack(S)
    z=[[Z]*3 for _ in range(9)]
    for j,u in enumerate(p):z[u]=[-w for w in BC[j]] if j<6 else [O if j-6==t else Z for t in range(3)]
    Zs.append(z)
assert max(abs(f) for f in Fs)<Q(1,1<<48)
J=[[Q(0) for j in range(n)] for i in range(n)]
for j,var in enumerate(piv):
    e,varimag=divmod(var,2);i,u,v,h,u2,v2=edges[e]
    for row,sign,uu,vv in [(i,1,u,v),(h,-1,u2,v2)]:
        z=Zs[row];C=[[conj(z[uu][a])*z[vv][b] for b in range(3)] for a in range(3)]
        d=[[II*(C[a][b]-conj(C[b][a])) if varimag else C[a][b]+conj(C[b][a]) for b in range(3)] for a in range(3)]
        pp=pack(d)
        for t in range(9):J[9*row+t][j]=sign*pp[t]
Ji=[[round_dyadic(v,20) for v in row] for row in J]
errJ=max(abs(J[i][j]-Q(Ji[i][j],1<<20)) for i in range(n) for j in range(n))
Rnorm=Q(max(sum(abs(v) for v in row) for row in Ri),1<<20)
assert Rnorm<15
RJ=[[sum(Ri[i][a]*Ji[a][j] for a in range(n)) for j in range(n)] for i in range(n)]
res=Q(max(sum(abs(((1<<40) if i==j else 0)-RJ[i][j]) for j in range(n)) for i in range(n)),1<<40)
eps=res+Rnorm*n*errJ
assert eps<Q(1,64)

# Uniform exact Banach bounds on the selected-variable cube.
rho=Q(1,1<<40);b=9;c=10
L=n*108*b*(1+b*c)**2
assert L==651979692
contraction=Q(1,64)+15*L*rho
selfmap=15*Q(1,1<<48)+contraction*rho
assert 18*b*rho<Q(1,2) and 36*b*rho<1
assert contraction<Q(1,32)
assert selfmap<rho/8
print('PASS: exact rational center residual < 2^-48')
print('PASS: exact rational inverse residual < 1/64; ||R||_infinity < 15')
print('PASS: all nine 6x6 pivots positive; ||B^-1||_infinity < 9')
print('PASS: radius 2^-40; contraction < 1/32; self-map radius < rho/8')
print('CERTIFIED: a zero-noise CPTP realization exists with Kraus rank at most 6.')
print('NOT CERTIFIED: minimality of rank 6; rank 5 remains unresolved.')
