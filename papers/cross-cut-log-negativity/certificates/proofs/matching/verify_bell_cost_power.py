"""Integer certificate for the two-qubit matching cost in bell_cost_power_20261205.txt."""

from functools import lru_cache
from fractions import Fraction
from math import isqrt


S = 1 << 64
BITS = 26
P_UP = 169121427
P_LO = 169121425


def ceil_div(a, b):
    return -((-a) // b)


def sqrt_up(n):
    v = isqrt(n)
    return v + (v * v < n)


def mul_up(a, b):
    return ceil_div(a * b, S)


@lru_cache(maxsize=20000)
def log1p(y):
    """Bounds on S log(1+y/S), 0<=y<=S, via 16 positive atanh terms."""
    zl, zu = S * y // (2 * S + y), ceil_div(S * y, 2 * S + y)
    sl, su = zl, zu
    step_l, step_u = zl * zl // S, mul_up(zu, zu)
    lo = hi = 0
    for j in range(1, 32, 2):
        lo += sl // j
        hi += ceil_div(su, j)
        sl = sl * step_l // S
        su = mul_up(su, step_u)
    remainder = ceil_div(su * S, 33 * (S - step_u))
    return 2 * lo, 2 * (hi + remainder)


@lru_cache(maxsize=20000)
def negative_log(y):
    """Bounds on -S log(y/S) by reduction of 2^k*y/S to [1,2)."""
    k = max(0, S.bit_length() - y.bit_length())
    if (y << k) < S:
        k += 1
    shifted = (y << k) - S
    ml, mu = log1p(shifted)
    dl, du = log1p(S)
    return max(0, k * dl - mu), k * du - ml


def entropy(q):
    if not q:
        return 0, 0
    al, au = negative_log(q)
    bl, bu = negative_log(S - q)
    dl, du = log1p(S)
    return (q * al + (S - q) * bl) // du, ceil_div(q * au + (S - q) * bu, dl)


@lru_cache(maxsize=20000)
def cost(n):
    radicand = 2 * n * (S + n)
    bl = max(0, 2 * isqrt(radicand) - 2 * n - S)
    bu = min(S, max(0, 2 * sqrt_up(radicand) - 2 * n - S))
    ql = (S - sqrt_up(S * S - bl * bl)) // 2
    qu = ceil_div(S - isqrt(S * S - bu * bu), 2)
    return max(n * n // S, entropy(ql)[0]), max(mul_up(n, n), entropy(qu)[1])


def dyadic_power(x, numerator, upward):
    """x^(numerator/2^BITS), with every square root and product directed."""
    unit = 1 << BITS
    integer, frac = divmod(numerator, unit)
    num = x ** integer
    den = S ** (integer - 1)
    value = ceil_div(num, den) if upward else num // den
    root = x
    for bit in range(BITS - 1, -1, -1):
        root = sqrt_up(root * S) if upward else isqrt(root * S)
        if frac & (1 << bit):
            value = mul_up(value, root) if upward else value * root // S
    return value


@lru_cache(maxsize=20000)
def objective(n, numerator, upward):
    lo, hi = log1p(n)
    dl, du = log1p(S)
    x = ceil_div(S * hi, dl) if upward else S * lo // du
    return dyadic_power(x, numerator, upward)


def verify():
    near_bell = Fraction(15, 16)
    assert 3 * log1p(S)[0] > 2 * S
    assert Fraction(1, 8) < Fraction(2, 3) ** 5
    assert 8 + 2 / (near_bell * (1 + near_bell)) < (2 + Fraction(17, 16)) ** 2
    assert Fraction(5, 4) * near_bell ** 2 > Fraction(17, 16)
    # n is a single exact dyadic test point, close to the cost crossover.
    n = 371241587 * S // 10**9
    assert cost(n)[1] < objective(n, P_LO, False)
    assert 5 * (1 << BITS) < 2 * P_LO <= 2 * P_UP < 6 * (1 << BITS)
    assert 512 * P_UP < 1291 * (1 << BITS)
    queue = [(S // 8, 15 * S // 16)]
    nodes = 0
    while queue:
        a, b = queue.pop()
        nodes += 1
        if cost(a)[0] >= objective(b, P_UP, True):
            continue
        middle = (a + b) // 2
        if a == middle:
            raise ValueError((a, b))
        queue.extend(((a, middle), (middle, b)))
    print(f"PASS: cost bracket ({P_LO}/2^{BITS}, {P_UP}/2^{BITS}], {nodes} rational intervals")


if __name__ == "__main__":
    verify()
