"""Exact highest weight sizes, normal-form Gram space, two qutrit rounds."""
from collections import Counter
from itertools import product, combinations
import csv
from pathlib import Path
def grade(seq):
    g=[]
    for t,s in seq:
        a=(t+1)*s
        if g and g[-1]==-a:g.pop()
        else:g.append(a)
    return tuple(g)
def pieri(signs):
    a=Counter({(0,0,0):1})
    for sign in signs:
        b=Counter()
        for h,v in a.items():
            for j in range(3):
                k=list(h);k[j]+=sign
                if k[0]>=k[1]>=k[2]:b[tuple(k)]+=v
        a=b
    return a
def contraction_pairs(seq):
    # two legs in order (out,in). Unstarred has sign -.
    out=[]
    for j,((t,s),(t2,s2)) in enumerate(zip(seq,seq[1:])):
        if t==t2 and s==-s2:
            leg=1 if s==-1 else 0
            out.append((2*j+leg,2*j+2+leg))
    return out
def dim(h):
    a,b,c=h
    return (a-b+1)*(b-c+1)*(a-c+2)//2
def calc(free=True):
    normal,raw=Counter(),Counter()
    for l in range(4):
        for seq in product(list(product((0,1),(-1,1))),repeat=l):
            signs=[s for _,s in seq for k in range(2)]
            charge=grade(seq) if free else tuple(sum(s for tm,s in seq if tm==j) for j in (0,1))
            def add(a,terms,coeff):
                for h,v in terms.items():a[(charge,h)]+=coeff*v
            add(raw,pieri(signs),1)
            pairs=contraction_pairs(seq)
            for r in range(len(pairs)+1):
                for J in combinations(pairs,r):
                    used={i for p in J for i in p}
                    add(normal,pieri([v for i,v in enumerate(signs) if i not in used]),(-1)**r)
    normal=+normal
    assert sum(dim(h)*v for (q,h),v in raw.items())==47989
    assert sum(dim(h)*v for (q,h),v in normal.items())==45397
    return raw,normal
if __name__=="__main__":
    raw,normal=calc()
    with Path(__file__).with_name("degree6_blocks.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["free_grade","weight1","weight2","weight3","irrep_dim","raw_mult","normal_mult"])
        for q,h in sorted(raw):w.writerow([" ".join(map(str,q)),*h,dim(h),raw[q,h],normal[q,h]])
    merged=Counter()
    for (q,h),v in normal.items():merged[h]+=v
    print("U3 only",len(merged),max(merged.values()))
    for tag,blocks in (("two phases",calc(False)[1]),("free grade",normal)):
        print("U3 and",tag,len(blocks),max(blocks.values()),"sum square",sum(v*v for v in blocks.values()))
    print("word dimensions",sum(dim(h)*v for (q,h),v in raw.items()),sum(dim(h)*v for (q,h),v in normal.items()))
