"""Deterministic finite checks for the critical-density spectrum and singleton obstruction."""
import collections
import itertools
import json
import math
import random


def critical_control(q):
    poly = {4:7, 8:11, 16:19}[q]
    def mul(a,b):
        result = 0
        while b:
            if b & 1:
                result ^= a
            a <<= 1
            if a & q:
                a ^= poly
            b >>= 1
        return result
    def tr(a):
        x = tot = a
        for _ in range(q.bit_length()-2):
            x = mul(x,x)
            tot ^= x
        return tot
    lam = next(x for x in range(q) if tr(x)==1)
    values = range(q)
    squares = [mul(x,x) for x in values]
    packets = []
    base = list(itertools.product(values,repeat=3))
    for s in (1<<j for j in range(q.bit_length())):
        cols_by_label = collections.defaultdict(list)
        row_labels = [collections.Counter() for _ in range(q*q)]
        signed_overlap = collections.Counter()
        for a,b,c in base:
            label = (c ^ squares[b], b//s)
            trajectory = {}
            for x in values:
                y = a ^ mul(b,x) ^ mul(c,squares[x])
                h = x*q+y
                sign = 1-2*tr(mul(lam,mul(squares[x],c)))
                trajectory[h] = sign
                row_labels[h][label] += 1
            for (i,v),(j,w) in itertools.combinations(trajectory.items(),2):
                signed_overlap[i,j] += v*w
            cols_by_label[label].append(trajectory)
        assert all(v==0 for v in signed_overlap.values())
        checked=0
        for group in cols_by_label.values():
            assert len(group)==q*s
            for v,w in itertools.combinations(group,2):
                assert sum(c*w.get(i,0) for i,c in v.items())==0
                checked+=1
        assert all(len(row)==q*q//s and set(row.values())=={s} for row in row_labels)
        packets.append(dict(s=s,checked_pairs=checked,full_row_rank=q**3//s,full_env_rank=q**3//s))
    return dict(q=q,field_modulus=poly,trace_one=lam,profiles=packets)


def capacity_clique(q, seed):
    m=q*q
    rng=random.Random(seed)
    supports=[]
    for _ in range(q**3):
        slots=list(range(m))
        rng.shuffle(slots)
        for i in range(q):
            supports.append(tuple(sorted(slots[i*q:(i+1)*q])))
    k=len(supports)
    masks=[sum(1<<i for i in support) for support in supports]
    allowed=[0]*k
    for i,j in itertools.combinations(range(k),2):
        if (masks[i]&masks[j]).bit_count()!=1:
            allowed[i]|=1<<j
            allowed[j]|=1<<i
    best=list(range(q))
    nodes=0
    def expand(front,chosen,loads):
        nonlocal best,nodes
        nodes+=1
        available=front
        order=[]
        colors=[]
        color=0
        while available:
            color+=1
            independent=available
            while independent:
                bit=independent & -independent
                u=bit.bit_length()-1
                available^=bit
                independent&=~(bit|allowed[u])
                order.append(u)
                colors.append(color)
        for u,c in zip(reversed(order),reversed(colors)):
            if c+len(chosen)<=len(best):
                return
            if all(loads[i]<q for i in supports[u]):
                updated=list(loads)
                for i in supports[u]:
                    updated[i]+=1
                branch=chosen+[u]
                if len(branch)>len(best):
                    best=branch
                expand(front&allowed[u],branch,updated)
            front^=1<<u
    expand((1<<k)-1,[],[0]*m)
    assert all((masks[i]&masks[j]).bit_count()!=1 for i,j in itertools.combinations(best,2))
    assert max(sum(i in supports[j] for j in best) for i in range(m))<=q
    return dict(q=q,seed=seed,nodes=nodes,maximum_relaxed_group=len(best),witness=best)


if __name__=='__main__':
    print(json.dumps(dict(controls=[critical_control(q) for q in (4,8,16)],
                          iid_equipartitions=[capacity_clique(q,seed) for q in (2,3,4) for seed in (463,771)]),indent=2))
