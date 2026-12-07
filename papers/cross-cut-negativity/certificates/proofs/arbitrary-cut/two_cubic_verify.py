"""Exact scalar checks for the cubic entropy budget and normalized low branch."""

from fractions import Fraction as Q
from itertools import zip_longest


def add(first, second):
    return [a + b for a, b in zip_longest(first, second, fillvalue=0)]


def scale(poly, factor):
    return [factor * value for value in poly]


def multiply(first, second):
    result = [0] * (len(first) + len(second) - 1)
    for i, a in enumerate(first):
        for j, b in enumerate(second):
            result[i + j] += a * b
    return result


def square(poly):
    return multiply(poly, poly)


w = [1, 1]
w_squared = square(w)
h = add(w_squared, [1])
denominator_factor = add(add(w_squared, scale(w, 2)), [-1])
a = multiply(w_squared, square(denominator_factor))
b = add(a, scale(square(h), -1))
entropy_lower = add(add(scale(square(a), 8), scale(multiply(a, b), 2)), square(b))
certificate = add(
    multiply(multiply(square(h), h), entropy_lower),
    scale(multiply(square(w_squared), square(a)), -64),
)
assert certificate == [
    0, 0, 512, 3328, 18176, 97792, 378432, 989056, 1803872, 2377152,
    2316224, 1688656, 923320, 376072, 112160, 23728, 3364, 286, 11,
]
assert all(value >= 0 for value in certificate)

universal_cost = Q(32, 27)
small = Q("0.42")
large = Q("0.54")
second = Q("0.30")
assert universal_cost * max(2 * small, small + Q(1, 3)) < 1
assert large**2 / (1 + large) > universal_cost - 1
assert 3 * large < 2 * universal_cost
assert (
    small**2 * (universal_cost - small) + second**2 * (universal_cost - second)
    > universal_cost - 1
)
assert large**3 + universal_cost * (1 - small**2) * (Q(1, 2) + second) < 1
print("Verified cubic entropy comparison and all normalized low-branch splits.")
