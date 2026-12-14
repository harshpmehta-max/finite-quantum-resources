from c7_laurent import *
from itertools import combinations
from collections import Counter
def run():
    cert.moment=key;ch.moment=key
    ex={degree(w[k],4):k for k in parent}
    for k in range(65):ex.setdefault(degree(w[k],4),k)
    sets=set()
    for j in set(ex.values())-set(parent):
        pool=parent+[j]
        for l in range(1,9):sets.update(tuple(sorted(i)) for i in combinations(pool,l))
    need={key(cert.adj(w[i])+w[j])[0] for i,j in combinations(range(5),2)};counts=Counter();pending=[]
    for ix in sorted(sets):
        qs={key(cert.adj(w[i])+w[j])[0] for i,j in combinations(ix,2)};n=len(ix)
        if not need<=qs:counts['missing frequency']+=1;continue
        adj,opt,_,_=ch.prepare(ix);_,masks=ch.certify(ix,3)
        if not masks:counts['graph']+=1;continue
        f=StrikeFace('trans',ix);out,b=mat(f)
        for mask in masks:
            active={tuple(sorted((i,k))) for i in range(n) for k in range(n) if adj[i]>>k&1}|{t for h,t in enumerate(opt) if mask>>h&1}
            M=arb_mat(list(map(list,zip(*[a for edge,a in out if edge in active]))))
            if not sep(M,b,None):pending.append([ix,mask])
        counts['farkas tested']+=1
    print('distinct proper nonempty subsets',len(sets),counts,'unexcluded masks',len(pending),flush=True)
    (D/'c7_laurent_sub.json').write_text(json.dumps(dict(counts=counts,pending=pending)))
if __name__=='__main__':run()

