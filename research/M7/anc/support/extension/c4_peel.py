from push_face import *
from push_kernel import cyc,adj
from itertools import combinations
from collections import Counter
from flint import acb_mat
def minor_rank(V, ids,rows_needed):
    for rr in combinations(range(V.ncols()),rows_needed):
        for cc in combinations(ids,rows_needed):
            if not acb_mat([[V[j,k] for k in rr] for j in cc]).det().contains(0):return True
    return False
def study(case,small,extra):
    face=StrikeFace(case);m=len(face.pts)
    verts=acb_mat([[powers(point,degree(q,4)) for point in face.pts] for q in face.w])
    base=set(small);remain=set(base)|set(extra)
    while True:
        counts=Counter(cyc(adj(w[i])+w[j]) for i in remain for j in remain)
        removed=False
        for k in sorted(remain-base):
            allow=[j for j in remain if j!=k and counts[cyc(adj(w[k])+w[j])]>1]
            if len(allow)>=m:continue
            if minor_rank(verts,[k]+allow,len(allow)+1):
                remain.remove(k);removed=True;break
        if not removed:return len(remain-base)
def main():
    from push_mod import data,nmat,ex
    from push_kernel import exp
    trans=[0,1,2,3,4,37,38,39];cy=json.loads((D0/'push_free10.json').read_text())[0];log={}
    for case,b in [('trans',trans),('cyc',cy)]:
        cand=set(range(65))-set(b);items=[(j,) for j in sorted(cand)] if case=='trans' else []
        if case=='cyc':
            sources=[set(v) for v in json.loads((D0/'push_free10.json').read_text())]
            cand=set(range(65))-set(b)
            for q in combinations(sorted(cand),2):
                ids=sorted(set(b)|set(q))
                if sum(s<=set(ids) for s in sources)>1:continue
                ww=[w[j] for j in ids];M=data([ex.index(exp(x)) for x in ww],ww)
                if nmat(M[:,:-1]).rank()<49:items.append(q)
        if case=='cyc':assert set(items)=={(5,7),(6,8),(13,28),(15,29),(37,39),(47,63),(49,61),(49,63),(52,53)}
        sizes=Counter()
        for q in items:
            n=study(case,b,q);sizes[n]+=1
            if n and case=='cyc':print('unpeeled',q,n)
        assert dict(sizes)==({0:22,1:35} if case=='trans' else {2:9})
        print(case,'surviving extra rows/count',sorted(sizes.items()),flush=True)
if __name__=='__main__':
    from cert import acb_mat,powers,degree
    main()
