"""Check the secondary-row relaxation and its missed global constraint."""
import json
from collections import defaultdict
from math import log
from c5_inc_checks import cubic, equipartition

def audit(q, columns, b):
    rows=[defaultdict(list) for _ in range(q*q)]
    for j,col in enumerate(columns):
        for i in col:
            secondary=next(r for r in col if r//b!=i//b)
            rows[i][secondary].append(j)
    size=q//b
    eigenvalues=[[] for _ in rows]
    for i,lists in enumerate(rows):
        for target,items in lists.items():
            assert target//b!=i//b
            for lo in range(0,len(items),size):
                piece=items[lo:lo+size]
                assert all(i in columns[j] and target in columns[j] for j in piece)
                eigenvalues[i].append(len(piece))
        assert sum(eigenvalues[i])==q**3 and len(eigenvalues[i])<=q**3/size+q*q-1
    rayleigh=sum(x*x for row in eigenvalues for x in row)/q**4
    area=sum(x*log(x,q) for row in eigenvalues for x in row)/q**5
    bound=log(q**3/(q**3/size+q*q-1),q)
    assert area>=bound-1e-12 and rayleigh>q
    return dict(q=q, batch=b, area=round(area,8), guaranteed=round(bound,8),
                global_all_ones_rayleigh=round(rayleigh,8),exact_feasibility_target=q)
if __name__=='__main__':
    print(json.dumps([dict(ensemble=name,**audit(q,support,b)) for q in [5,7]
                      for name,support in [('cubic',list(cubic(q))),('equipartition',list(equipartition(q,809)))]
                      for b in [1,2]],indent=2))
