"""Exact checks for the bridge formulas in Paper 1. Requires SymPy."""

import argparse
from fractions import Fraction
from itertools import permutations
from pathlib import Path
import re

from sympy import Matrix, Rational, eye, factor, ones, simplify, symbols, zeros


def potts():
    x = symbols("x", nonnegative=True)
    p, q = x**2, (1 - x**2) / 2
    leading = (1 + 2*x + 3*x**2) / 2
    tail = (1 - 3*x) * (1 + x) / 2
    first = x * eye(3) - (1 + x) * (ones(3) - eye(3)) / 2
    cycle = Matrix([[0, 1, -1], [-1, 0, 1], [1, -1, 0]])
    second_scale = tail / 2
    for marginal in (
        first.T * first + second_scale * cycle.T * cycle,
        first * first.T + second_scale * cycle * cycle.T,
    ):
        assert (marginal - eye(3)).applyfunc(simplify) == zeros(3)
    table = first.multiply_elementwise(first) + second_scale * cycle.multiply_elementwise(cycle)
    assert (table - p*eye(3) - q*(ones(3) - eye(3))).applyfunc(simplify) == zeros(3)
    assert (first.T * cycle).trace() == 0
    assert simplify((first.T * first).trace() / 3 - leading) == 0
    assert simplify(second_scale * (cycle.T * cycle).trace() / 3 - tail) == 0
    assert simplify(2*p*(q + p + x) - (p + x)**2) == 0
    assert leading.subs(x, Rational(1, 3)) == 1 and tail.subs(x, Rational(1, 3)) == 0
    assert leading.subs(x, 0) == tail.subs(x, 0) == Rational(1, 2)
    assert 3*Rational(1, 4) + 2*Rational(1, 8) == 1


def skew(v):
    a, b, c = v
    return Matrix([[0, -c, b], [c, 0, -a], [-b, a, 0]])


def outward_generator():
    first = Matrix(1, 3, symbols("f:3"))
    second = Matrix(1, 3, symbols("s:3"))
    a = Matrix(symbols("a:3"))
    third = first.cross(second)
    first_dot, second_dot = first * skew(a), second * skew(a)
    w = Matrix([second[j]*first_dot[j] - first[j]*second_dot[j] for j in range(3)])
    cofactor_map = Matrix(3, 3, lambda j, k: -third[k] if j != k else 0)
    assert (w - cofactor_map*a).applyfunc(simplify) == zeros(3, 1)
    assert factor(cofactor_map.det() + 2*third[0]*third[1]*third[2]) == 0

    # Generic square-root second derivative after symmetrizing the chord.
    x, y, dx, dy, ddx, ddy = symbols("x y dx dy ddx ddy", nonzero=True)
    midpoint_second = y*(dx**2/x + ddx) + x*(dy**2/y + ddy)
    product_second = ddx*y + 2*dx*dy + x*ddy
    assert simplify(midpoint_second - product_second - (y*dx - x*dy)**2/(x*y)) == 0

    # Three nonzero rational rotations, one for each minority column.
    v = Matrix([Rational(1, 4), Rational(1, 2), Rational(3, 4)])
    rotation = (eye(3) + skew(v)) * (eye(3) - skew(v)).inv()
    observed = set()
    for shift in range(3):
        o = rotation[:, [(i + shift) % 3 for i in range(3)]]
        assert o.T * o == eye(3) and o.det() == 1 and all(o)
        u = [o[0, j]*o[1, j] for j in range(3)]
        if sum(1 for value in u if value < 0) == 2:
            o = Matrix.diag(-1, 1, -1) * o
            u = [-value for value in u]
        m, = [j for j, value in enumerate(u) if value < 0]
        observed.add(m)
        direction = skew([(1 - 2*(j == m))/o[2, j] for j in range(3)])
        dot, ddot = o * direction, o * direction**2
        w = [o[1, j]*dot[0, j] - o[0, j]*dot[1, j] for j in range(3)]
        assert w == [-2*(j == m) for j in range(3)]
        curvature = sum(
            o[1, j]*(dot[0, j]**2/o[0, j] + ddot[0, j])
            + o[0, j]*(dot[1, j]**2/o[1, j] + ddot[1, j])
            for j in range(3)
        )
        assert curvature == 4/u[m] < 0
    assert observed == {0, 1, 2}


def convolution():
    n = symbols("n", positive=True)
    radius = 1 / (8*n**2*(n - 1))
    threshold = 1 / (64*n**5*(n - 1)**2)
    assert simplify(n*threshold - radius**2) == 0

    # Nonabelian convolution: W(y,x)=p(y x^{-1}).
    group = list(permutations(range(3)))
    inverse = {g: tuple(g.index(i) for i in range(3)) for g in group}
    p = {g: Fraction(i + 1, 21) for i, g in enumerate(group)}
    table = [[p[tuple(y[j] for j in inverse[x])] for x in group] for y in group]
    assert all(sum(row) == 1 for row in table)
    assert all(sum(col) == 1 for col in zip(*table))
    flat = Fraction(1, len(group))
    norm_squared = sum((value - flat)**2 for value in p.values())
    tv = sum(abs(value - flat) for value in p.values()) / 2
    assert norm_squared <= 2*tv**2
    assert sum((v - flat)**2 for row in table for v in row) == len(group)*norm_squared


def appendix_table(tex_path):
    tex = tex_path.read_text(encoding="utf-8")
    theorem = tex.split(r"\label{thm:small-flow}", 1)[1]
    matrix = re.search(r"W=\\frac16\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}", theorem, re.S)
    rows = [[int(v) for v in line.split("&")] for line in matrix[1].strip().split(r"\\")]
    assert rows == [
        [3, 0, 0, 3, 0], [2, 4, 0, 0, 0], [0, 2, 2, 2, 0],
        [0, 0, 0, 1, 5], [1, 0, 4, 0, 1],
    ]
    assert [sum(row) for row in rows] == [6]*5
    assert [sum(col) for col in zip(*rows)] == [6]*5


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tex", type=Path, help="also check the Appendix B matrix in this source")
    args = parser.parse_args()
    potts()
    outward_generator()
    convolution()
    print("Potts spectrum, adaptive collar generator, and convolution threshold passed.")
    if args.tex:
        appendix_table(args.tex)
        print("Appendix B matrix matches the certificate: five rows and columns, all margins six.")
