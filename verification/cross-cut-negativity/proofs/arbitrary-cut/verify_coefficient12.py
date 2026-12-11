"""Verify the first-branch spectral polynomials with integer arithmetic."""

from collections import defaultdict


class Polynomial:
    def __init__(self, terms):
        self.terms = {key: value for key, value in terms.items() if value}

    def __add__(self, other):
        result = defaultdict(int, self.terms)
        for key, value in other.terms.items():
            result[key] += value
        return Polynomial(result)

    def __sub__(self, other):
        return self + (-1)*other

    def __mul__(self, other):
        if isinstance(other, int):
            return Polynomial({key: value*other for key, value in self.terms.items()})
        result = defaultdict(int)
        for left, first in self.terms.items():
            for right, second in other.terms.items():
                result[tuple(i+j for i, j in zip(left, right))] += first*second
        return Polynomial(result)

    __rmul__ = __mul__


def spectral_polynomial(a, b, c, d):
    p = a*a + b*b
    t = p + d
    twice_s = 2*a*b + 2*(a+b)*c + c*c - d
    return p*twice_s*twice_s - 4*a*a*b*b*t - 12*d*p*t


base = Polynomial({(1, 0, 0): 1})
x = Polynomial({(0, 1, 0): 1})
y = Polynomial({(0, 0, 1): 1})
for count, b, c, d in (
    (19, base+y, base, base*base),
    (24, base, base+y, base*(base+y)),
):
    result = spectral_polynomial(b+c+x, b, c, d)
    assert len(result.terms) == count
    assert all(coefficient > 0 for coefficient in result.terms.values())
    print(f"PASS: {count} positive monomials.")
