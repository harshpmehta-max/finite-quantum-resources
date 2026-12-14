from pathlib import Path
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from verify32 import verify
def check():
    # Use the same cell-level checker, permitting exactly the two independently specified donors.
    import inspect
    src=inspect.getsource(verify)
    lo=src.index('        if fields[0]')
    hi=src.index('        recs,enc=',lo)
    src=src[:lo]+"""        listed=[tuple(map(int,q)) for q in fields[:2]]; found=set()
"""+src[hi:]
    src=src.replace("if selected==pick:used=True\n            else:assert len(sides[a][e])==3","assert (e,min(i,j),max(i,j))==listed[a];found.add(a)")
    src=src.replace('assert rs==hubs and (selected is None or used)','assert rs==hubs and found=={0,1}')
    src=src[:src.index('    if triple:')]+'    return True'
    ns=dict(verify.__globals__);exec(src,ns);return ns['verify']
checker=check();out=[]
for raw in Path('pair32.txt').read_text().split('R ')[1:]:
    head,*lines=raw.splitlines();m=list(map(int,head.split()))
    rows=[tuple(j for j in range(7) if k>>j&1) for k in m];cols=[tuple(i for i,r in enumerate(rows) if j in r) for j in range(7)]
    groups=[[[''.join(map(str,(i,j,k))) for j,k in combinations(r,2)] for i,r in enumerate(side) if len(r)<7] for side in (rows,cols)]
    good={tuple(l.split()[:2]) for l in lines}
    assert checker(rows,lines)
    @lru_cache(None)
    def escape(i, alive):
        if i==len(groups[0]):return True
        for r in groups[0][i]:
            fresh=tuple(c for c in alive if (r,c) not in good)
            if all(any(c in fresh for c in g) for g in groups[1]) and escape(i+1,fresh):return True
        return False
    e=escape(0,tuple(c for g in groups[1] for c in g));out.append(dict(support=m,covered=not e,choices=len(good)))
print(Counter(o['covered'] for o in out));print([o for o in out if not o['covered']])
Path('pair_verdict.json').write_text(json.dumps(out,indent=2))
