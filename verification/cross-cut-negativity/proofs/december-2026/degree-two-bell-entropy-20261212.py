"""Integer lower bounds for the two-partner transverse entropy estimate.

Run with Python 3.8+ and assertions enabled. No external dependencies.
All closed cell endpoints are multiples of 1/D. No floating-point operations.
"""
from math import isqrt


D = 1 << 26


def passes(cell):
    (s0, s1), (a0, a1), (b0, b1) = cell
    if a0 + b0 >= D:
        return True  # the analytic large-parameter bound

    # Upper denominators for 1+(a-b)s and 1+(b-a)s in units of D^-2.
    R = D**2 + max((a1 - b0) * s0, (a1 - b0) * s1)
    S = D**2 + max((b1 - a0) * s0, (b1 - a0) * s1)
    assert R > 0 and S > 0
    d = max(0, D**2 - (3*a1+b1)*s1, (3*a0+b0)*s0 - D**2)
    q = s0 * (D + a0 + b0)
    # Lower bounds for X and Y, scaled by D.
    X = D * d**2 // R**2
    Y = D * (d**2 + q**2) // R**2
    total, power, h = 0, D, 0
    for j in range(1, 7):
        h = h * Y // D + power
        total += h // (j * (2*j-1))
        power = power * X // D
    U = 36 * (D+a0+b0)**2 * total // (100*R)
    V = min(57*D // 100, 36*D**3 // (100*S))
    z = max(0, 3*D // 5 - 2 * (1 + isqrt(a1*b1)))
    return (100 * U > 57*D and
            10000 * (U * D**2 + V * z**2) > 6912 * D**3)


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    assert 5**25 > 2**58
    # ln(2) = 2 atanh(1/3). Bound the tail after the first two terms.
    from fractions import Fraction as Q
    u = Q(1, 3)
    assert Q(2, 3) < 2*(u + u**3/3 + u**5/(5*(1-u**2))) < Q(25, 36)
    stack = [(((0, D),) * 3, 0)]
    leaves = depth = 0
    while stack:
        cell, level = stack.pop()
        depth = max(depth, level)
        if passes(cell):
            leaves += 1
            continue
        # Relative priorities for the three coordinates s,a,b.
        j = max(range(3), key=lambda i: (cell[i][1]-cell[i][0]) * (1, 3, 3)[i])
        left, right = cell[j]
        m = (left+right)//2
        if not left < m < right:
            raise ArithmeticError(cell)
        for part in ((left, m), (m, right)):
            stack.append((cell[:j] + (part,) + cell[j+1:], level + 1))
    print("PASS: %d closed cells, maximum depth %d" % (leaves, depth))


if __name__ == "__main__":
    verify()
