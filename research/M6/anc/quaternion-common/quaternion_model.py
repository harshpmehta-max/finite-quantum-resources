"""Full exact word quotient. A and B are scaled floating inputs for candidate generation only."""
import itertools
from fractions import Fraction

import numpy as np
import scipy.sparse as sparse


A = 10000*np.sqrt(10)*np.array([(-17+8j)/40,3j/8,(1+1j)/10,0])
B = 10000*np.sqrt(457)/914*np.array([-25+31j,-15+15j,20+8j,0])
LETTERS = tuple(range(16))
ROWS = tuple(itertools.chain.from_iterable(itertools.product(LETTERS, repeat=d) for d in range(3)))


def star(word):
    return tuple(i ^ 1 for i in reversed(word))


def cyclic(word):
    return min(word[i:] + word[:i] for i in range(len(word))) if word else ()


def product(j, k):
    """E_j E_k in (I, i sigma_x, i sigma_y, i sigma_z)."""
    if j == 0 or k == 0:
        return j+k, 1
    if j == k:
        return 0, -1
    return 6-j-k, -1 if (j, k) in ((1, 2), (2, 3), (3, 1)) else 1


def operator_relations():
    out = []
    for off in (0, 8):
        for side in (0, 1):
            rel = [{(): -1}, {}, {}, {}]
            for j, k in itertools.product(range(4), repeat=2):
                component, sign = product(j, k)
                conjugated = j if side == 0 else k
                word = (off+2*j+(1-side), off+2*k+side)
                rel[component][word] = sign * (-1 if conjugated else 1)
            out.extend(rel)
    return out


def add(target, source, factor=1):
    for key, value in source.items():
        result = target.get(key, 0) + factor * value
        if result:
            target[key] = result
        elif key in target:
            del target[key]


class Model:
    def __init__(self):
        self.keys = []
        seen = set()
        for degree in range(5):
            for word in itertools.product(LETTERS, repeat=degree):
                necklace = min(cyclic(word), cyclic(star(word)))
                if necklace in seen:
                    continue
                seen.add(necklace)
                self.keys.append((necklace, 0))
                if cyclic(star(necklace)) != necklace:
                    self.keys.append((necklace, 1))
        index = {key: i for i, key in enumerate(self.keys)}
        self.components = {}
        for word, imaginary in self.keys:
            if imaginary:
                continue
            mate = cyclic(star(word))
            re = index[word, 0]
            im = index.get((word, 1))
            self.components[word] = (re, im, 1)
            self.components[mate] = (re, im, -1)

        relations = operator_relations()
        self.pivots = {}
        for relation in relations:
            pivot = max(relation)
            self.pivots[pivot] = {w: -v*relation[pivot] for w, v in relation.items() if w != pivot}
        self.rows = [word for word in ROWS if word not in self.pivots]

        # Every cyclic localization a*r*b equals r*(b*a), including null squares.
        equations = []
        for relation in relations:
            for tail in ROWS:
                real, imag = {}, {}
                for word, factor in relation.items():
                    self.accumulate(real, imag, word+tail, factor)
                equations.extend(row for row in (real, imag) if row)
        self.raw_equations = equations
        self.elimination = {}
        for equation in equations:
            row = equation.copy()
            while row:
                pivot = max(row)
                if pivot not in self.elimination:
                    self.elimination[pivot] = {
                        j: Fraction(-v, row[pivot]) for j, v in row.items() if j != pivot
                    }
                    break
                add(row, self.elimination[pivot], row.pop(pivot))

        self.free = [i for i in range(len(index)) if i not in self.elimination]
        self.expansion = [{} for _ in index]
        for j, i in enumerate(self.free):
            self.expansion[i] = {j: Fraction(1)}
        for i in sorted(self.elimination):
            for j, coefficient in self.elimination[i].items():
                add(self.expansion[i], self.expansion[j], coefficient)
        assert self.expansion[0] == {0: 1}

    def accumulate(self, real, imag, word, coefficient):
        re, im, sign = self.components[cyclic(word)]
        add(real, {re: coefficient})
        if im is not None:
            add(imag, {im: sign*coefficient})

    def expand(self, terms):
        out = {}
        for i, coefficient in terms:
            add(out, self.expansion[i], coefficient)
        return out

    def entry(self, i, j):
        word = cyclic(star(self.rows[i]) + self.rows[j])
        re, im, sign = self.components[word]
        return self.expansion[re], self.expansion[im] if im is not None else {}, sign

    def real_entries(self):
        """Lower triangular entries of [[Re G, -Im G], [Im G, Re G]]."""
        n = len(self.rows)
        for j in range(2*n):
            for i in range(j, 2*n):
                re, im, sign = self.entry(i % n, j % n)
                if j < n <= i:
                    yield i, j, im, sign
                else:
                    yield i, j, re, 1

