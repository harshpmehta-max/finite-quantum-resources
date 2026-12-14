"""Finite exact checks for the two locality constructions; Python standard library."""
from fractions import Fraction as F
from itertools import product
import json


def phase_block(n):
    # Accumulate signed permutations as integer columns before division by 16.
    cols = []
    for j in range(n):
        col = {}
        for selector in range(16):
            out, sign = j, 1
            if selector < 4:
                out = j ^ 1
            elif selector < 8:
                out = j if j in (0, n-1) else j + (1 if j % 2 else -1)
                # Independent prefix-carry realization for B. Involution
                # allows evaluation into blanks, register swap, and cleanup.
                bits = [(j>>i)&1 for i in range(n.bit_length()-1)]
                if all(bits) or not any(bits):
                    prefix_image = j
                else:
                    predicate = all if bits[0] else lambda xs:not any(xs)
                    prefix_image = sum((v ^ predicate(bits[:i]))<<i
                                       for i,v in enumerate(bits))
                assert prefix_image == out
            elif selector >= 11:
                sign = 1 if j == 0 and selector >= 13 else -1
            col[out] = col.get(out, 0) + sign
        cols.append(col)
    residual = [-F(3,5)*F(2,5)**i for i in range(n)]
    for j, col in enumerate(cols):
        assert col[j] == (8 if j==0 else 2 if j == n-1 else -2)
        for i, w in col.items():
            if i != j:
                assert abs(i-j)==1 and w==4
            residual[i] += F(w,16)*F(2,5)**j
    assert residual[:-1] == [F(0)]*(n-1)
    assert residual[-1] == F(3,20)*F(2,5)**(n-1)
    return {"N":n,"last_residual":str(residual[-1]),"other_residuals":"0"}


def bval(i,j):
    if j==(i+1)%9: return 1
    if i==(j+1)%9: return -1
    return 0


def apply(label, xy, finite, n=16):
    # Symbolic scalar omega^(e/2). The canonical T, w_i and their inverses.
    x,h = xy[:9], xy[9]
    scalar = 0
    kind, direction = label
    wrap = (lambda j: j%n) if finite else (lambda j:j)
    if kind=='T':
        if direction==1:
            scalar = 2*x[8]
            x = x[8:]+x[:8]
        else:
            x = x[1:]+x[:1]
            scalar = -2*x[8]
        h = wrap(h+direction)
    elif kind!='I':
        i=int(kind)
        scalar = direction*sum(bval(i,j)*x[j] for j in range(9))
        x = tuple(wrap(v+direction) if i==j else v for j,v in enumerate(x))
    return x+(h,),scalar


def word(labels, point, finite):
    # Products given left to right, act rightmost first.
    e=0
    for lab in reversed(labels):
        point, delta = apply(lab,point,finite)
        e += delta
    return point,e


def weyl():
    pts = [tuple(11 if b else 4 for b in wordbits) for wordbits in product((0,1),repeat=10)]
    pts += [tuple(4+((7*i+j)*3 % 8) for i in range(10)) for j in range(8)]
    labels = [('I',1),('T',1),('T',-1)]+[(str(i),-1 if i%2==0 else 1) for i in range(9)]
    labels += [(str(i),1 if i%2==0 else -1) for i in (0,1,3,4)]
    assert len(labels)==len(set(labels))==16
    relation_tests = 0
    for pt in pts:
        assert len({word([g],pt,True)[0] for g in labels})==16
        for i in range(9):
            wi=(str(i),1)
            for j in range(9):
                wj=(str(j),1)
                a,e=word([wi,wj],pt,True)
                b,f=word([wj,wi],pt,True)
                assert a==b and e-f==2*bval(i,j)
                relation_tests+=1
            cov=[('T',1),wi,('T',-1)]
            a,e=word(cov,pt,True)
            assert (a,e)==word(cov,pt,False)
            b,f=word([(str((i+1)%9),1)],pt,True)
            assert a==b and e-f==(2 if i==8 else 0)
            relation_tests+=1
    k=32
    n=32
    s=(n-8)**10
    P=1<<((s**k).bit_length()-1)
    Q=n**(10*k)
    assert P<=s**k<2*P and Q%P==0
    return {"N_finite":16,"corner_and_interior_inputs":len(pts),"formal_label_count":len(labels),
            "exact_tests":relation_tests,"largest_primitive_word_length":3,
            "phase_arithmetic":"integer exponents in omega^(1/2)",
            "dyadic_block_sample":{"N":n,"k":k,"log2_P":P.bit_length()-1,"log2_Q":Q.bit_length()-1}}


if __name__=='__main__':
    print(json.dumps({"walk":[phase_block(n) for n in (4,8,16,32)],
                      "weyl":weyl()},indent=2))

