"""Dyadic interval operations used by the arbitrary-cut certificate.

Endpoints are integers in units of 2^-40.  Integer division rounds toward
minus infinity.  Each upper endpoint uses the opposite rounding direction.
"""
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache


SCALE = 1 << 40


def ceiling(n, d):
    return -(-n // d)


@dataclass(frozen=True, slots=True)
class Interval:
    lo: int
    hi: int

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        other = interval(other)
        corners = (self.lo*other.lo, self.lo*other.hi,
                   self.hi*other.lo, self.hi*other.hi)
        return Interval(min(corners)//SCALE, ceiling(max(corners), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        if other.lo <= 0:
            raise ArithmeticError("division requires a strictly positive interval")
        return self * Interval(SCALE**2//other.hi, ceiling(SCALE**2, other.lo))

    def __pow__(self, exponent):
        if self.lo < 0 or not isinstance(exponent, int) or exponent < 1:
            raise ArithmeticError("expected nonnegative base and positive integer power")
        den = SCALE**(exponent-1)
        return Interval(self.lo**exponent//den, ceiling(self.hi**exponent, den))

    def nonnegative(self):
        if self.hi < 0:
            raise ArithmeticError("empty intersection with nonnegative numbers")
        return Interval(max(0, self.lo), self.hi)


@lru_cache(maxsize=None)
def const(value):
    value = Fraction(value)*SCALE
    return Interval(value.numerator//value.denominator,
                    ceiling(value.numerator, value.denominator))


def interval(value):
    return value if isinstance(value, Interval) else const(value)


def minimum(*values):
    return Interval(min(item.lo for item in values), min(item.hi for item in values))


def maximum(*values):
    return Interval(max(item.lo for item in values), max(item.hi for item in values))


ZERO = const(0)
ONE = const(1)


def log_series(t, length):
    """Enclose -ln(1-t)/t on [0,1), including the limit at zero."""
    if not 0 <= t.lo <= t.hi < SCALE:
        raise ArithmeticError("logarithm series argument outside [0,1)")
    value = ZERO
    for degree in reversed(range(length)):
        value = const(Fraction(1, degree+1)) + t*value
    tail = t**length / ((length+1)*(ONE-t))
    return Interval(value.lo, value.hi + tail.hi)
