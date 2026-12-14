"""Construct the two-marginal lift at q=8 and verify both marginals with integer matrices."""
import json
import numpy as np

Q = 8
MODULUS = 11

def multiply(a, b):
    product = 0
    while b:
        if b & 1:
            product ^= a
        a <<= 1
        if a & Q:
            a ^= MODULUS
        b >>= 1
    return product

def trace(a):
    square = multiply(a, a)
    return a ^ square ^ multiply(square, square)

def ordinate(a, b, c, e, x):
    x2 = multiply(x, x)
    x3 = multiply(x2, x)
    x4 = multiply(x2, x2)
    return a ^ multiply(b,x) ^ multiply(c,x2) ^ multiply(e,x3) ^ multiply(multiply(b,c),x4)

def verify():
    q = Q
    m = q*q
    accumulation = np.zeros((m,m),dtype=np.int64)
    triples = set()
    principal_labels = 0
    for u in range(1,q):
        inv_u = next(y for y in range(1,q) if multiply(u,y)==1)
        for v in range(q):
            tags = [(b,multiply(b,u),v ^ multiply(multiply(u,u),b)) for b in range(1,q)]
            assert triples.isdisjoint(tags)
            triples.update(tags)
            block = np.zeros((m,q*(q-1)),dtype=np.int64)
            for slot,(b,c,e) in enumerate(tags):
                for a in range(q):
                    for x in range(q):
                        H = x ^ inv_u
                        sign = (-1)**trace(multiply(multiply(b,H),inv_u))
                        block[q*x + ordinate(a,b,c,e,x),q*slot+a] = sign
            assert np.array_equal(block.T @ block, q*np.eye(q*(q-1),dtype=np.int64))
            for w,weight in [(u,q-1),(0,1)]:
                phase = np.repeat([(-1)**trace(multiply(w,x)) for x in range(q)],q)
                signed_block = phase[:,None] * block
                accumulation += weight * (signed_block @ signed_block.T)
                principal_labels += 1

    exceptions = [(b,c,e) for b in range(q) for c in range(q) for e in range(q) if not b*c]
    assert triples.isdisjoint(exceptions) and len(triples)+len(exceptions)==q**3
    label_count = len(exceptions)
    for label in range(label_count):
        # The matching for this label has at most one incidence per row and per input.
        used_rows = set()
        used_cols = set()
        for t,(b,c,e) in enumerate(exceptions):
            x = (label-t)%label_count
            if x>=q:
                continue
            for a in range(q):
                row = q*x + ordinate(a,b,c,e,x)
                col = q*t+a
                assert row not in used_rows and col not in used_cols
                used_rows.add(row)
                used_cols.add(col)
                accumulation[row,row] += q
    expected = q**4
    assert np.array_equal(accumulation,expected*np.eye(m,dtype=np.int64))
    return dict(q=q,inputs=q**4,outputs=m,principal_groups=q*(q-1),
                principal_labels=principal_labels,exception_matching_labels=label_count,
                full_output_multiple_after_integer_scaling=expected,
                off_diagonal_input_residual=0,off_diagonal_output_residual=0)
if __name__=='__main__':
    print(json.dumps(verify(),indent=2))
