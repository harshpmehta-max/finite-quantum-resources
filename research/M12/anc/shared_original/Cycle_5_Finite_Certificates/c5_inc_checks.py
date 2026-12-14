"""Exact combinatorial checks for critical-degree cubic and independent random supports."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
import json
from math import factorial
import random

def cubic(q):
    support = []
    for a,b,c,d in product(range(q), repeat=4):
        support.append([x*q+((a+x*(b+x*(c+d*x)))%q) for x in range(q)])
    return support

def equipartition(q,seed):
    gen = random.Random(seed)
    support = []
    for packet in range(q**3):
        row = list(range(q*q))
        gen.shuffle(row)
        support.extend(row[i:i+q] for i in range(0,q*q,q))
    return support

def check(q,support,kind):
    rows = [0]*(q*q)
    for j,S in enumerate(support):
        for i in S:
            rows[i] |= 1<<j
    D=q**3
    assert set(r.bit_count() for r in rows)=={D}
    residual=rows.copy()
    cubes=0
    for i,h,s in combinations(range(q*q),3):
        common=residual[i]&residual[h]&residual[s]
        while common.bit_count()>=3:
            taken=0
            for _ in range(3):
                bit=common&-common
                common^=bit
                taken|=bit
            residual[i]^=taken
            residual[h]^=taken
            residual[s]^=taken
            cubes+=1
    assert all((residual[i]&residual[h]&residual[s]).bit_count()<=2
               for i,h,s in combinations(range(q*q),3))
    left=sum(x.bit_count() for x in residual)
    assert left+9*cubes==q**5
    max4=0
    if q<=7:
        for i,h,s,t in combinations(range(q*q),4):
            max4=max(max4,(rows[i]&rows[h]&rows[s]&rows[t]).bit_count())
    if kind=='cubic': assert max4==1
    return dict(q=q,kind=kind,packed_copies=cubes,covered_trace=str(Fraction(9*cubes,q**5)),residual_cells=left,
                max_four_row_codegree=max4, row_residual_degree_histogram=dict(sorted(Counter(x.bit_count() for x in residual).items())))

def binary_critical_audit():
    perfect = (((0,1),(2,3)), ((0,2),(1,3)), ((0,3),(1,2)))
    counts = Counter()
    probabilities = Counter()
    for a in range(9):
        for b in range(9-a):
            weights = (a,b,8-a-b)
            columns = []
            teams = [0]*4
            odd = {}
            for edges,weight in zip(perfect, weights):
                for i,h in edges:
                    for pair in range(weight//2):
                        columns.append({i:(teams[i],1), h:(teams[h],1)})
                        columns.append({i:(teams[i],1), h:(teams[h],-1)})
                        teams[i]+=1
                        teams[h]+=1
                    if weight%2:
                        odd[i,h]=len(columns)
                        columns.append({})
            assert len(columns)==16 and len(set(teams))==1
            if odd:
                unseen=set(odd)
                vertex=0
                while unseen:
                    edge=next(e for e in sorted(unseen) if vertex in e)
                    neighbor=next(h for h in edge if h!=vertex)
                    columns[odd[edge]]={vertex:(teams[0],1),neighbor:(teams[0]+1,1)}
                    unseen.remove(edge)
                    vertex=neighbor
                assert vertex==0
            for f,g in combinations(columns,2):
                assert sum(f[i][1]*g[i][1] for i in f.keys()&g.keys() if f[i][0]==g[i][0])==0
            for i,h in combinations(range(4),2):
                assert sum(f[i][1]*f[h][1] for f in columns if i in f and h in f and f[i][0]==f[h][0])==0
            occ=Counter(label for col in columns for label,sign in col.values())
            spectrum=tuple(sorted((Fraction(t,32) for t in occ.values()),reverse=True))
            assert spectrum in ((Fraction(1,4),)*4, (Fraction(1,4),)*3+(Fraction(1,8),)*2)
            counts[spectrum]+=1
            probabilities[spectrum]+=factorial(8)//(factorial(a)*factorial(b)*factorial(8-a-b))
    assert sorted(counts.values())==[15,30]
    assert sorted(probabilities.values())==[1641,4920]
    return [dict(spectrum=list(map(str,sp)),purity=str(sum(x*x for x in sp)),rank=len(sp),
                 tail_area=str(Fraction(1) if len(sp)==4 else Fraction(3,4)),
                 count_among_45_parameter_triples=count,count_among_6561_ordered_draws=probabilities[sp])
            for sp,count in counts.items()]

if __name__=='__main__':
    cases=[check(q,gen(q),name) for q in (5,7) for gen,name in ((cubic,'cubic'),(lambda n:equipartition(n,809),'equipartition_seed_809'))]
    print(json.dumps({'binary_exact':binary_critical_audit(),'greedy_packing':cases},indent=2))
