"""Verify singleton fibres for all normalized fixed-c slope differences."""
import json
from collections import Counter
from quartic_moments import ff

records=[]
for q in [4,8,16,32,64]:
    field=ff(q)
    square=[field[x][x] for x in range(q)]
    cube=[field[x][square[x]] for x in range(q)]
    fourth=[square[square[x]] for x in range(q)]
    minimum=q
    for c in range(q):
        for cubic in range(1,q):
            multiplicities=Counter(field[c][fourth[x]] ^ field[cubic][cube[x]] ^ x for x in range(q))
            single=sum(v==1 for v in multiplicities.values())
            assert single > 0
            minimum=min(minimum,single)
    records.append(dict(q=q, checked=q*(q-1),min_singleton_values=minimum))
print(json.dumps(records,indent=2))

