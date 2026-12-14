"""Finite scalar Fourier loss certificates over prime fields. No optimality assumption."""
import json
from fractions import Fraction
from itertools import product
from math import isqrt
from random import Random

def memberships(q):
    return [[(0,x)] + [(a+1,(y-a*x)%q) for a in range(q)]
            for x,y in product(range(q),repeat=2)]

def search(q,K):
    incidence=memberships(q)
    rng=Random(100*q+K)
    best=[]
    for _ in range(180):
        base=list(best)
        if not base or rng.random()<0.25:
            base=[]
        elif len(base)>4:
            base=rng.sample(base,len(base)-rng.randint(2,max(3,len(base)//3)))
        degrees={line:0 for through in incidence for line in through}
        for point in base:
            for line in incidence[point]:
                degrees[line]+=1
        candidates=[p for p in range(q*q) if p not in base]
        rng.shuffle(candidates)
        for point in candidates:
            if max(degrees[line] for line in incidence[point])<K:
                base.append(point)
                for line in incidence[point]:
                    degrees[line]+=1
        if len(base)>len(best):
            best=sorted(base)
    actual=max(sum(line in incidence[i] for i in best) for line in {line for through in incidence for line in through})
    assert actual==K
    N=len(best)
    gamma=Fraction(q,(q+1)*K-N)
    delta=gamma*Fraction(N,q*q)
    n=q*q+q+1
    a=delta+(1-delta)/(q+1)
    assert 0<gamma<=1 and gamma*Fraction(K,q)==a
    rank=N+q+1
    defect=N*gamma*(1-gamma)+(q+1)*delta*(1-delta)
    return dict(q=q,K=K,N=N,points=[list(divmod(i,q)) for i in best],
                affine_weight=str(gamma),loss=str(delta),rank=rank,
                rank_over_trace=str(rank/(n*delta)),defect_over_trace=str(defect/(n*delta)))

if __name__=='__main__':
    print(json.dumps([search(q,isqrt(q)+1) for q in [5,7,11,13,17,19]],indent=2))
