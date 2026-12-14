"""Free reduction and cyclic/adjoint canonicalization; integer operations only."""

def adj(w):return tuple(-v for v in reversed(w))

def red(w):
    r=[]
    for v in w:
        if r and r[-1]==-v:r.pop()
        else:r.append(v)
    return tuple(r)

def cyc(w):
    w=red(w)
    while len(w)>1 and w[0]==-w[-1]:w=w[1:-1]
    return min((w[k:]+w[:k] for k in range(len(w))),default=())

def moment(w):
    a,b=cyc(w),cyc(adj(w))
    return (a,1) if a<=b else (b,-1)
