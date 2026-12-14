"""Exact finite-shot certificate, Python 3.8+ standard library. Run as a script."""
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt
import json


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    def __post_init__(self):
        if self.lo > self.hi:
            raise ValueError("reversed interval")

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return Interval(self.lo - other.hi, self.hi - other.lo)

    def scale(self, weight):
        assert weight >= 0
        return Interval(self.lo * weight, self.hi * weight)

    def times(self, other):
        assert self.lo >= 0 and other.lo >= 0
        return Interval(self.lo * other.lo, self.hi * other.hi)

    def over(self, other):
        assert self.lo >= 0 and other.lo > 0
        return Interval(self.lo / other.hi, self.hi / other.lo)

    def outward(self, digits=16):
        scale = 10**digits
        def render(k):
            return f"{k // scale}.{k % scale:0{digits}d}"
        return [render(int(self.lo * scale // 1)), render(int(-(-self.hi * scale // 1)))]


def point(x):
    return Interval(F(x), F(x))


def ceildiv(num, den):
    return -(-num // den)


class Binomial:
    """All masses share an unknown normalizer. Round every recurrence outwards."""
    def __init__(self, n, odds, precision, radius):
        self.n = n
        a, b = odds.lo, odds.hi
        mode = int((n + 1) * a // (1 + a))
        assert mode == int((n + 1) * b // (1 + b))
        self.first = max(0, mode - radius)
        self.last = min(n, mode + radius)
        self.masses = [(0, 0)] * (self.last - self.first + 1)
        unit = 10**precision
        self.masses[mode-self.first] = (unit, unit)
        lo = hi = unit
        for k in range(mode, self.last):
            lo = (lo * (n-k) * a.numerator) // ((k+1) * a.denominator)
            hi = ceildiv(hi * (n-k) * b.numerator, (k+1) * b.denominator)
            self.masses[k+1-self.first] = (lo, hi)
        lo = hi = unit
        for k in range(mode, self.first, -1):
            lo = (lo * k * b.denominator) // ((n-k+1) * b.numerator)
            hi = ceildiv(hi * k * a.denominator, (n-k+1) * a.numerator)
            self.masses[k-1-self.first] = (lo, hi)
        self.total = self.raw(0, n)

    def raw(self, left, right):
        first = max(left, self.first)
        last = min(right, self.last)
        part = self.masses[first-self.first:last-self.first+1] if first <= last else []
        lo = sum(w[0] for w in part)
        hi = sum(w[1] for w in part)
        # Counts on either omitted tail have at most its edge mass by unimodality.
        hi += max(0, min(right, self.first-1)-left+1) * self.masses[0][1]
        hi += max(0, right-max(left, self.last+1)+1) * self.masses[-1][1]
        return Interval(F(lo), F(hi))

    def prob(self, left, right):
        assert 0 <= left <= right <= self.n
        return self.raw(left, right).over(self.total)


N, L, U = 364448, 224759, 227298
ALPHA = F(1, 20)
RHO = F(7789, 10000)
LEFT, RIGHT = F(8, 13), F(5, 8)


def ordered_tie_probability():
    """P(first 11 binary labels, as an integer, < 1825 | total stays = L)."""
    prob = F(1)
    less = F(0)
    left_stays, left_total = L, N
    for bit in f"{1825:011b}":
        forward = prob * (left_total - left_stays) / left_total
        if bit == "1":
            less += forward
            prob -= forward
            left_stays -= 1
        else:
            prob = forward
        left_total -= 1
    return less


def certify(precision, radius):
    # The target odds p/(1-p) are phi = (1+sqrt(5))/2.
    d = 10**precision
    root = isqrt(5*d*d)
    assert root**2 < 5*d*d < (root+1)**2
    golden = Interval(F(d+root, 2*d), F(d+root+1, 2*d))
    odds_a, odds_b = point(LEFT/(1-LEFT)), point(RIGHT/(1-RIGHT))
    grid = {F(i,j) for j in range(1,14) for i in range(j+1)}
    p_lo, p_hi = golden.lo/(1+golden.lo), golden.hi/(1+golden.hi)
    assert LEFT < p_lo <= p_hi < RIGHT
    assert grid.intersection({LEFT, RIGHT}) == {LEFT, RIGHT}
    assert not any(LEFT < q < RIGHT for q in grid)
    assert LEFT <= F(L,N) <= F(U,N) <= RIGHT
    assert 12*(RIGHT-LEFT) <= min(q*(1-q) for q in (LEFT,RIGHT))
    target, a, b = [Binomial(N, odds, precision, radius) for odds in (golden,odds_a,odds_b)]

    def performance(rho):
        miss = target.prob(0,L-1) + target.prob(L,L).scale(1-rho) + target.prob(U+1,N)
        def accept(coin):
            return coin.prob(L,L).scale(rho) + coin.prob(L+1,U)
        lower, upper = accept(a), accept(b)
        assert upper.hi < lower.lo and max(miss.hi, lower.hi) < ALPHA
        return dict(target_miss=miss.outward(), false_at_8_over_13=lower.outward(),
                    false_at_5_over_8=upper.outward())

    n, cut = N-1, 224758
    t0, a0 = [Binomial(n, odds, precision, radius) for odds in (golden, odds_a)]
    # Neyman-Pearson dual for ANY count test of size <= 1/20 at 8/13.
    slack = point(ALPHA) - a0.prob(cut+1,n)
    ratio = t0.prob(cut,cut).over(a0.prob(cut,cut))
    tie = slack.over(a0.prob(cut,cut))
    assert 0 < tie.lo <= tie.hi < 1
    miss_lower = t0.prob(0,cut) - ratio.times(slack)
    assert miss_lower.lo > ALPHA
    ordered = ordered_tie_probability()
    return dict(precision_decimal_digits=precision, radius=radius,
                minimum_shots=N, guards=[str(LEFT), str(RIGHT)],
                accepted_in_full=[L+1,U], randomized_count=L, tie_accept=str(RHO),
                randomized=performance(RHO), ordered_tie_accept=point(ordered).outward(),
                ordered=performance(ordered), lower_bound_shots=n, lower_dual_cut=cut,
                optimum_single_guard_tie=tie.outward(),
                optimum_single_guard_miss=miss_lower.outward())


if __name__ == "__main__":
    first = certify(38, 4600)
    second = certify(54, 5500)
    keys = ("randomized", "ordered", "optimum_single_guard_miss")
    for key in keys:
        assert first[key] == second[key]
    print(json.dumps({"certificate": second, "repeat": {"digits":38,"radius":4600},
                      "agreement_at_16_decimal_places": True}, indent=2))
