from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt


def sqrt_up(x, scale=10**14):
    """A strict upper bound obtained using integer arithmetic."""
    return Q(isqrt((x.numerator*scale**2)//x.denominator)+1, scale)


def fano_lower():
    h, ell = Q(58,175), Q(1,700)
    m, b = Q(454885,10**6), Q(282875,10**6)
    q = Q(6178,10**5)
    assert 3*h+4*ell == 1
    for j,k in combinations(range(7),2):
        counts = [sum((i-c)%7 in (0,1,3) for c in (j,k)) for i in range(7)]
        assert counts.count(2)==1 and counts.count(1)==4 and counts.count(0)==2
    assert m > h+4*ell
    assert (m-h-4*ell)**2 > Q(64,3)*ell*m
    assert sqrt_up(112*ell*m)+sqrt_up(Q(84))*ell < b
    assert q>4*ell/(m+4*ell)
    # Positive derivative of h(1-q)+2b*sqrt(133q/4)/7 up to q0.
    assert (b/7)**2*Q(133,4)>h*h*q
    first = (sqrt_up(m*(1-q))+2*sqrt_up(ell*q))**2
    second = (sqrt_up(h*(1-q)+2*b*sqrt_up(Q(133,4)*q)/7)
              +2*sqrt_up(ell*q))**2
    assert max(first,second)<Q(4517,10**4)
    print('Noisy Fano: both rational fidelity enclosures are below 0.4517')


def fano_upper():
    n=7
    column=[(0,14764),(33385,15856),(-15300,-29178),(-35397,5939),
            (35397,5939),(15300,-29178),(-33385,15856)]
    for k in range(n):
        a,b=column[k]
        assert column[-k % n]==(-a,b)
    # Real embedding of 10^6*(I-K), with one RHS selecting the first column.
    matrix=[]
    for i in range(2*n):
        row=[]
        for j in range(2*n):
            a,b=column[(i-j)%n]
            value=-a if i//n==j//n else (b if i<n else -b)
            row.append(Q(value+10**6*(i==j)))
        matrix.append(row+[Q(10**6*(i==0))])
    for j in range(2*n):
        pivot=next(i for i in range(j,2*n) if matrix[i][j])
        matrix[j],matrix[pivot]=matrix[pivot],matrix[j]
        divisor=matrix[j][j]
        matrix[j]=[v/divisor for v in matrix[j]]
        for i in range(2*n):
            if i!=j and matrix[i][j]:
                factor=matrix[i][j]
                matrix[i]=[x-factor*y for x,y in zip(matrix[i],matrix[j])]
    # V=2*(I-K)^(-1)-I.
    mass=[(2*matrix[j][-1]-(j==0))**2+(2*matrix[j+n][-1])**2 for j in range(n)]
    assert sum(mass)==1
    target=[Q(58,175) if j in (0,1,3) else Q(1,700) for j in range(n)]
    share=min(w/z for w,z in zip(target,mass) if z)
    remainder=[w-share*z for w,z in zip(target,mass)]
    assert all(r>=0 for r in remainder) and share+sum(remainder)==1
    upper=1-share
    assert upper<Q(658718769499,10**12)
    with localcontext() as ctx:
        ctx.prec=25
        print('Noisy Fano: rational mixture gives',Decimal(upper.numerator)/Decimal(upper.denominator))


def small_flow():
    w=((3,0,0,3,0),(2,4,0,0,0),(0,2,2,2,0),(0,0,0,1,5),(1,0,4,0,1))
    assert all(sum(row)==6 for row in w) and all(sum(col)==6 for col in zip(*w))
    assert all(sum(x*y>0 for x,y in zip(a,b))<=1 for a,b in combinations(w,2))
    edges=[(i,j,v) for i,row in enumerate(w) for j,v in enumerate(row) if v]
    marked=(2,3,2)
    best={k:[0,0,0] for k in (1,2)}
    for mask in range(1<<len(edges)):
        subset=[e for i,e in enumerate(edges) if (mask>>i)&1]
        degree=max(sum(edge[side]==vertex for edge in subset)
                   for side in (0,1) for vertex in range(5))
        score=sum(e[2] for e in subset)
        for k in (1,2):
            if degree<=k:
                j=1 if marked in subset else 2
                best[k][0]=max(best[k][0],score)
                best[k][j]=max(best[k][j],score)
    assert best=={1:[18,18,16],2:[27,26,27]}
    choices=[((2,1,1,2,1,0,2,0,2,0,2,1),(18,8,4)),
             ((2,1,1,2,1,2,0,2,1,0,1,2),(16,11,3))]
    for colors, spectrum in choices:
        parts=[[e for e,c in zip(edges,colors) if c==i] for i in range(3)]
        for part in parts:
            assert len({i for i,_,_ in part})==len(part)==len({j for _,j,_ in part})
        assert tuple(sorted((sum(e[2] for e in part) for part in parts),reverse=True))==spectrum
    assert 18**18*8**8*4**4 > 16**16*11**11*3**3
    print('Five-port flow: all 4096 subsets and both spectra verified')


def order22():
    a,b,lam=Q(9,20),Q(1,10),Q(9,80)
    assert b<lam<a and lam<2*b
    assert 2*b*(a-lam)**2==a*a*lam
    print('Order 22: exact Hall upper equation verified')


if __name__=='__main__':
    fano_lower()
    fano_upper()
    small_flow()
    order22()

