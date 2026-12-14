"""Exact signed mask audit of Theorem 5.4 using the irrational Weyl group."""
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import product

K=5
CHAIN=(1,2,4,5)
PARENTS=((1,1),(2,2),(1,4))
N_DIR=2*K
ZERO=(0,)*N_DIR

def shift(v,a):
    for _ in range(a%(4*K)):
        v=(-v[-1],)+v[:-1]
    return v

def symplectic(v,w):
    return sum(v[i]*w[i+K]-v[i+K]*w[i] for i in range(K))

@dataclass(frozen=True)
class Word:
    vector: tuple = ZERO
    shift_power: int = 0
    half_phase: int = 0
    sign: int = 1

    def __mul__(self,other):
        w=shift(other.vector,self.shift_power)
        return Word(tuple(a+b for a,b in zip(self.vector,w)),
                    (self.shift_power+other.shift_power)%(4*K),
                    self.half_phase+other.half_phase+symplectic(self.vector,w),
                    self.sign*other.sign)
    def adjoint(self):
        return Word(shift(tuple(-a for a in self.vector),-self.shift_power),
                    -self.shift_power%(4*K),-self.half_phase,self.sign)
    def __neg__(self):
        return Word(self.vector,self.shift_power,self.half_phase,-self.sign)

units={'1':Word()}
for d in CHAIN:
    units[f't{d}']=Word(shift_power=d)
for i in range(K+1):
    units[f'g{i}']=Word(vector=tuple(int(j==i) for j in range(N_DIR)))
inverse_tests=['t1',f't{K}']+[f'g{i}' for i in range(K+1)]
for label in inverse_tests:
    units[label+'*']=units[label].adjoint()
assert len({(w.vector,w.shift_power) for w in units.values()})==len(units)==19

def entry(label,sign=1,power=0): return (label,sign,power)
blocks=[]
for a in inverse_tests:
    blocks.append([entry(a),entry('1'),entry('1',-1),entry(a+'*')])
for i in range(K):
    blocks.append([entry('t1'),entry(f'g{i+1}'),entry(f'g{i}*',-1),entry('t1*')])
blocks.append([entry(f't{K}'),entry('g0*'),entry(f'g{K}*',-1),entry(f't{K}*')])
for d in range(1,K+1):
    blocks.append([entry('g0'),entry(f'g{d}'),entry(f'g{d}*',-1),entry('g0*',power=-2*int(d==K))])
for j,(a,b) in enumerate(PARENTS,1):
    assert a+b==CHAIN[j] and a in CHAIN[:j] and b in CHAIN[:j]
    blocks.append([entry('1'),entry(f't{b}'),entry(f't{a}'),entry(f't{a+b}',-1)])

rows=Counter({0:Fraction(1)}); cols=Counter({0:Fraction(1)})
masks=defaultdict(list);masks['1'].append((0,0))
for i,block in enumerate(blocks):
    ops=[]
    for (r,c),(label,sign,power) in zip(product(range(2),repeat=2),block):
        row=1+2*i+r; col=1+2*i+c
        masks[label].append((row,col))
        rows[row]+=Fraction(1,2);cols[col]+=Fraction(1,2)
        ops.append(Word(half_phase=power,sign=sign)*units[label])
    a,b,c,d=ops
    assert all(w*w.adjoint()==Word() and w.adjoint()*w==Word() for w in ops)
    assert a*c.adjoint()==-(b*d.adjoint())
    assert a.adjoint()*b==-(c.adjoint()*d)
for cells in masks.values():
    assert len(set(r for r,_ in cells))==len(set(c for _,c in cells))==len(cells)
n=1+2*len(blocks)
slots=[p for cells in masks.values() for p in cells]
assert len(set(slots))==len(slots)==89
assert len(masks)==19 and n==45 and len(blocks)==22
assert set(rows)==set(cols)==set(range(n))
assert all(rows[i]==cols[i]==1 for i in range(n))
print("M45: 22 two-by-two blocks, 89 occupied entries, 19 nonempty disjoint masks")
print("45 row and 45 column masses equal one; all row and column inner products cancel exactly")

