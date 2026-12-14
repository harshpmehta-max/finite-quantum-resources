from push_mod import data,nmat,ex,D
from push_kernel import rows,exp
import json,itertools as it
from collections import Counter
def main():
    source=[frozenset(x) for x in json.loads((D/'push_free10.json').read_text())]
    W=rows(False)
    tests={tuple(sorted(s|{j})) for s in source for j in range(65) if j not in s}
    s=source[0];tests.update(tuple(sorted(s|set(q))) for q in it.combinations(set(range(65))-s,2))
    counts=Counter()
    for ids in sorted(tests,key=lambda a:(len(a),a)):
        ww=[W[i] for i in ids];A=data([ex.index(exp(w)) for w in ww],ww)
        assert not isinstance(A,str) and A is not None
        dim=(len(ww)-5)**2
        null=dim-nmat(A[:,:-1]).rank()
        contained=[s for s in source if s<=set(ids)]
        exc=all(s-set().union(*(t for t in contained if s!=t)) for s in contained)
        hull=exc and len(contained)==null+1
        counts[len(ww),null,len(contained),hull]+=1
    assert dict(counts)=={(11,0,1,True):832,(11,1,2,True):24,(12,0,1,True):1317,(12,1,1,False):9,(12,1,2,True):156,(12,2,3,True):3}
    print('rows / affine nullity bound / contained minimal supports / hull verified : count')
    for category,n in sorted(counts.items()):print(*category,n)
if __name__=='__main__':main()
