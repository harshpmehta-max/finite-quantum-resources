"""Exact group-algebra verification of the nonzero singular-value floors of pair diagrams."""
from itertools import permutations
from math import prod
from pathlib import Path
import json
def typ(p):
    seen=set();ls=[]
    for a in range(len(p)):
        if a in seen:continue
        k=0
        while a not in seen:seen.add(a);k+=1;a=p[a]
        ls.append(k)
    return tuple(sorted(ls))
def parts(n,end):
    if n==0:yield ();return
    for j in range(1,min(n,end)+1):
        for a in parts(n-j,j):yield (j,)+a
def main():
    result={}
    for n in (2,4,6):
        group=list(permutations(range(n)));ts={a:typ(a) for a in group}
        reps={v:k for k,v in ts.items()};cs=sorted(reps);i0=tuple([1]*n)
        inv={a:tuple(a.index(j) for j in range(n)) for a in group}
        # On central functions: convolution by the exact diagram Gram element.
        M={(i,j):0 for i in cs for j in cs}
        for i,p in reps.items():
            for a in group:
                b=tuple(inv[a][k] for k in p)
                M[i,ts[b]]+=3**len(ts[a])
        # Proposed roots, then direct verification of annihilation in the group algebra.
        roots=sorted(set(prod(3+j-i for i,s in enumerate(part) for j in range(s)) for part in parts(n,n)))
        old={i:int(i==i0) for i in cs}
        for r in roots:old={i:sum(M[i,j]*old[j] for j in cs)-r*old[i] for i in cs}
        assert not any(old.values()) and min(x for x in roots if x>0)=={2:6,4:24,6:144}[n]
        result[n]=roots
    print("verified diagram Gram annihilators",result)
    Path(__file__).with_name("permutation_floor.json").write_text(json.dumps(result,indent=2))
if __name__=="__main__":main()
