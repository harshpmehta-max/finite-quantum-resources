"""Finite exact certificates for translation-invariant vector labels on a quartic cone."""
from fractions import Fraction
from collections import Counter, defaultdict, deque
import json

MODULI = {4:7,8:11,16:19,64:67,256:285}

def multiply(a,b,q):
    value=0
    while b:
        if b&1:
            value ^= a
        a <<= 1
        if a&q:
            a ^= MODULI[q]
        b >>= 1
    return value

def verify(q):
    values=[]
    for z in range(q):
        zz=multiply(z,z,q)
        values.append(multiply(zz,z^zz,q))
    paired=[(values[z],values[z^1]) for z in range(0,q,2)]
    nodes=defaultdict(set)
    for i,(x,y) in enumerate(paired[1:],1):
        assert x!=y
        nodes[x].add(i)
        nodes[y].add(i)
    queue=deque(v for v,incident in nodes.items() if len(incident)==1)
    while queue:
        v=queue.popleft()
        if not nodes[v]:
            continue
        i=nodes[v].pop()
        x,y=paired[i]
        w=x^y^v
        nodes[w].remove(i)
        if len(nodes[w])==1:
            queue.append(w)
    active=[v for v in nodes if nodes[v]]
    assert all(len(nodes[v])==2 for v in active)
    base=[1,-1]+[0]*(q-2)
    directions=[]
    for v in active:
        if not nodes[v]:
            continue
        direction=[0]*q
        cur=v
        while nodes[cur]:
            i=nodes[cur].pop()
            x,y=paired[i]
            next_node=cur^x^y
            nodes[next_node].remove(i)
            sign=1 if cur==x else -1
            direction[2*i]=sign
            direction[2*i+1]=-sign
            cur=next_node
        assert cur==v
        assert all(sum(direction[z] for z in range(q) if values[z]==T)==0 for T in set(values))
        directions.append(direction)
    assert len(directions)<=1
    if len(directions)==0:
        return dict(q=q,cycle_lengths=[],min_equivariant_rank=q//2)
    direction=directions[0]
    allowed=[w for w in range(q) if w%2]
    coeff=[sum((-1)**((w&z).bit_count()%2)*direction[z] for z in range(q)) for w in allowed]
    lo,hi=min(coeff),max(coeff)
    assert lo<0<hi
    endpoints=[-Fraction(2,hi),-Fraction(2,lo)]
    counts=[]
    for value in endpoints:
        masses=[(2+value*c)/q for c in coeff]
        assert all(p>=0 for p in masses) and sum(masses)==1
        counts.append(sum(p>0 for p in masses))
    return dict(q=q,cycle_lengths=[sum(d!=0 for d in direction)//2],
                min_equivariant_rank=min(counts),endpoint_ranks=counts,
                coefficient_histogram=dict(sorted(Counter(coeff).items())),
                cycle_orientation={z:val for z,val in enumerate(direction) if val})
if __name__=='__main__':
    print(json.dumps([verify(q) for q in MODULI],indent=2))
