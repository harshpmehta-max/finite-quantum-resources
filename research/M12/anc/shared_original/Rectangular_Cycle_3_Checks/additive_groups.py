"""Verify additive-character lifts of the restricted quartic, checking all input offsets."""
import argparse
import json

MODULI = {4:7, 8:11, 16:19, 32:37, 64:67, 128:131}

def make_field(q):
    def multiply(a, b):
        result = 0
        while b:
            if b & 1:
                result ^= a
            b >>= 1
            a <<= 1
            if a >= q:
                a ^= MODULI[q]
        return result

    mul = [[multiply(x,y) for y in range(q)] for x in range(q)]
    inv = [0] + [mul[x].index(1) for x in range(1,q)]
    trace = []
    for x in range(q):
        t, y = 0, x
        for _ in range(q.bit_length()-1):
            t ^= y
            y = mul[y][y]
        assert t in (0,1)
        trace.append(t)
    return mul, inv, trace

def group_slopes(q):
    groups = []
    left = list(range(1,q))
    while left:
        pivots, group, remainder = {}, [], []
        for b in left:
            x = b
            while x and x.bit_length() in pivots:
                x ^= pivots[x.bit_length()]
            if x:
                pivots[x.bit_length()] = x
                group.append(b)
            else:
                remainder.append(b)
        assert group
        groups.append(group)
        left = remainder
    return groups

def verify(q):
    mul, inv, trace = make_field(q)
    groups = group_slopes(q)
    checks = 0
    for group in groups:
        vectors = []
        for i, b in enumerate(group):
            v = next(a for a in range(q)
                      if all(trace[mul[a][c]] == (j < i) for j,c in enumerate(group)))
            vectors.append(v)
        for s in range(1,q):
            phases = [mul[mul[s][v]][inv[b]] for b,v in zip(group,vectors)]
            for i, b in enumerate(group):
                for j, c in enumerate(group[:i]):
                    diff = b ^ c
                    square_diff = mul[s][inv[b] ^ inv[c]]
                    signs = [0]*q
                    for x in range(q):
                        y = mul[diff][x] ^ mul[square_diff][mul[x][x]]
                        character = trace[mul[phases[i]^phases[j]][x]]
                        signs[y] += -1 if character else 1
                    assert not any(signs)
                    checks += 1
    rank = q*((q-1)*len(groups)+2*q-1)
    return dict(q=q,m=q*q,k=q**4,row_degree=q**3,
                group_sizes=list(map(len,groups)),offset_histograms_verified=checks,
                unrestricted_rank_upper=rank,two_marginal_rank_upper=rank+q*q-1)

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('q',nargs='*',type=int,default=[4,8,16,32,64])
    args=parser.parse_args()
    print(json.dumps([verify(q) for q in args.q],indent=2))

