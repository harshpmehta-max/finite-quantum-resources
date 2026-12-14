"""Seeded numeric whole-line versus pair tests. Run with OPENBLAS_NUM_THREADS=1."""
import json
import numpy as np
from math import ceil

def prime_factors(n):
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:out.append(n)
    return out

def difference_set(q):
    n=q*q+q+1
    # Irreducible monic x^3 + ax + b with no roots over prime q.
    a,b=next((a,b) for a in range(q) for b in range(1,q) if all((x**3+a*x+b)%q for x in range(q)))
    def mul(v,w):
        c=[0]*5
        for i,x in enumerate(v):
            for j,y in enumerate(w):c[i+j]+=x*y
        for i in (4,3):
            c[i-2]-=a*c[i];c[i-3]-=b*c[i]
        return tuple(z%q for z in c[:3])
    def pw(v,k):
        s=(1,0,0)
        while k:
            if k&1:s=mul(s,v)
            v=mul(v,v);k>>=1
        return s
    def scalar(v):return v[1:]==(0,0)
    primes=prime_factors(n)
    g=next((x,y,z) for z in range(q) for y in range(q) for x in range(q) if (x or y or z) and all(not scalar(pw((x,y,z),n//p)) for p in primes))
    assert scalar(pw(g,n))
    u=(1,0,0);D=[]
    for i in range(n):
        if not u[2]:D.append(i)
        u=mul(u,g)
    assert scalar(u) and len(D)==q+1
    counts=[0]*n
    for x in D:
        for y in D:counts[(x-y)%n]+=1
    assert counts==[q+1]+[1]*(n-1)
    return D,a,b,g

def run(q):
    n = q*q + q + 1
    d = q + 1
    delta = n**(-1/3)
    c = n*delta
    rank = ceil(1.01*c)
    cap = delta + (1-delta)/d
    indices, _, _, _ = difference_set(q)
    differences = np.subtract.outer(indices, indices) % n
    draws = 32
    rng = np.random.Generator(np.random.PCG64(73471+q))
    pair_ratios = []
    line_ratios = []
    for _ in range(draws):
        weights = np.zeros(n)
        weights[rng.choice(n, size=rank, replace=False)] = c/rank
        kernel = np.fft.ifft(weights)
        pair_ratios.append(float(np.max(abs(kernel[1:])) / ((1-delta)/d)))
        line_ratios.append(float(np.linalg.eigvalsh(kernel[differences])[-1] / cap))
    return dict(q=q, n=n, rank=rank, delta=delta, draws=draws,
                seed=73471+q, pair_pass=sum(x <= 1 for x in pair_ratios),
                line_pass=sum(x <= 1 for x in line_ratios),
                pair_ratio_range=[min(pair_ratios),max(pair_ratios)],
                line_ratio_range=[min(line_ratios),max(line_ratios)])

if __name__ == "__main__":
    print(json.dumps([run(q) for q in [13,31,61,127]],indent=2))
