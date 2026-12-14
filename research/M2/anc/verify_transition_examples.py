"""Exact transition examples in the updated Paper 2."""
from fractions import Fraction as F
from itertools import combinations, permutations
import json

from sympy import Matrix, Rational, eye, simplify, sqrt


def fills(p, t, size):
    """Return the extremal pair in Theorem 7.1, or None if zero capacity fails."""
    mass = size * p[2]
    ones = int(mass)
    fraction = mass - ones
    residual = size - ones - int(fraction > 0) - size * p[1]
    if residual < 0:
        return None

    groups = [(F(0), residual), (fraction, int(fraction > 0)), (F(1), ones)]

    def fill(ordered):
        unplaced = size * (p[0] + t)
        value = F(0)
        for weight, capacity in ordered:
            placed = min(unplaced, capacity)
            value += weight * placed
            unplaced -= placed
        assert unplaced == 0
        return value

    return fill(groups), fill(reversed(groups))


def attains(p, t, size):
    limits = fills(p, t, size)
    return limits is not None and limits[0] <= size*t <= limits[1]


def four_port():
    uniform = [F(1,4)]*4
    assert not attains(uniform, F(1,100), 1)
    assert attains(uniform, F(1,100), 2)
    assert uniform[2] - F(1,100) == F(6,25)
    hostile = [F(1,16), F(1,16), F(1,8), F(3,4)]
    bounds = fills(hostile, F(1,16), 2)
    assert bounds[1] == F(1,16) and not attains(hostile, F(1,16), 2)
    for n in range(2,68):
        high = F(1,n)
        low = F(1,n-1)
        p = [F(1,4*n*(n-1)), 1-(high+low)/2, high, F(1,4*n*(n-1))]
        t = F(2*n-1,4*n*(n-1))
        assert attains(p,t,n)
        assert all(not attains(p,t,s) for s in range(1,n))
        for s in range(1,n):
            assert F(1,n)*(1-s*(1-p[1])) >= F(1,2*n*n)
        # Squared entries of the last rotated sector. The other n-2 first
        # rows are e2, and their second and third rows are e3 and e4.
        s = n-1
        lam = 1-F(1,2*n)
        sine_squared = F(1,2*n-1)
        numerator = [(1-lam)/2, n-2+lam*sine_squared,
                     lam*(1-sine_squared), (1-lam)/2]
        assert [x/s for x in numerator] == p
        assert (1-lam)/(2*s) == F(1,4*n*(n-1))
        # Row two has coefficient -sqrt(lam)/sqrt(2) in column one.
        assert lam/(2*s) == t
        w33 = sine_squared/s
        w22 = (1-lam)*sine_squared/s
        assert w22 == w33/(2*n)
        assert w33 == F(1,(n-1)*(2*n-1))
    return {"original_threshold": 2, "original_score": "6/25",
            "weighted_constraint_example": [str(x) for x in bounds],
            "explicit_threshold_family_tested_through": 67}


def five_port():
    allowed = [{1,2,4}, {1,2,3}, {2,5}, {3,4}, {1,5}]
    mark_squares = []
    for r,j in combinations(range(1,6),2):
        if r != 1:
            continue
        for c,k in combinations(range(1,6),2):
            if c == 1 and {c,k} <= allowed[r-1] and {c,k} <= allowed[j-1]:
                mark_squares.append((r,j,c,k))
    assert mark_squares == [(1,2,1,2)]
    assert not any(all(col in allowed[row-1] for row,col in zip((3,4,5),cols))
                   for cols in permutations((3,4,5)))
    col_order = [1,3,2,4,5]
    assert all(col_order[i] in allowed[i] for i in range(5))
    a = 1/sqrt(2)
    w = Matrix([sqrt(1-a),sqrt(2*a-1),sqrt(2-a)])/sqrt(2)
    assert simplify(w.dot(w)-1) == 0
    q = (eye(3)-2*w*w.T)[:, [0,2,1]].T
    assert (q.T*q-eye(3)).applyfunc(simplify).is_zero_matrix
    assert simplify(q[0,0]**2-Rational(1,2)) == 0
    loss = simplify(sum(q[i,j]**2 for i,j in ((0,1),(1,2),(2,0))))
    assert simplify(loss - (2*sqrt(2)-Rational(5,2))) == 0
    lower = (3-sqrt(5))/8
    f = sqrt(2*lower)
    assert simplify((f*f+f/sqrt(2)-Rational(1,2)).radsimp()) == 0
    return {"nonconformal_squares_at_mark": 1, "minimum_lower_bound": str(lower),
            "constructed_upper_bound": str(loss/2)}


if __name__ == "__main__":
    print(json.dumps({"four_port":four_port(),"five_port":five_port()},indent=2))

