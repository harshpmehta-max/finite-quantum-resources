from itertools import product,combinations
from collections import Counter,defaultdict
from time import perf_counter
zero=(0,)*4
e=[tuple(int(i==j) for j in range(4)) for i in range(4)]
ex=sorted(t for t in product(range(-2,3),repeat=4) if sum(map(abs,t))<=2)
def minus(v,w):return tuple(a-b for a,b in zip(v,w))
def canon(s):
    result=[]
    for sg in (1,-1):
        a=sorted(tuple(sg*v for v in t) for t in s);result.append(tuple(minus(t,a[0]) for t in a))
    return min(result)
def key(k):return max(k,tuple(-v for v in k))
def data(case,k):
    spokes=[[(j,i) for j,x in enumerate(ex) for i,y in enumerate(ex) if minus(y,x)==e[h]] for h in range(4)]
    tkeys={key(ei) for ei in e}|{key(minus(e[i],e[j])) for i,j in combinations(range(4),2) if case=='trans' or (j-i)%2==1}
    adj={(i,j):key(minus(ex[j],ex[i])) for i,j in combinations(range(len(ex)),2)}
    partial=set()
    for choices in product(*spokes):
        us=frozenset(j for pair in choices for j in pair)
        if len(us)<=k:partial.add(us)
    allids=set(range(len(ex)));seen=set();survive=set()
    for us in partial:
        for more in combinations(allids-us,k-len(us)):
            ids=tuple(sorted(us|set(more)))
            if ids in seen:continue
            seen.add(ids)
            if tkeys<={adj[i,j] for i,j in combinations(ids,2)}:
                survive.add(canon(tuple(ex[i] for i in ids)))
    return sorted(survive),tkeys
if __name__=='__main__':
 for cas in ('trans','cyc'):
    for k in (5,6):
        sets,ts=data(cas,k);print(cas,k,len(sets),flush=True)

