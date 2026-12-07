"""Uniform graph comparison for every real alpha >= 2 on low purities.

Check each spectral box at a rational power where BOTH optimizing families
bound the graph moment; interpolation and weak majorization cover all powers.
Python 3.9+. The arithmetic in all sign tests is integer, rounded outward.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import isqrt

SCALE = 1 << 50
PIVOTS = [(4, 3), (11, 8), (7, 5), (21, 16), (27, 20)]
HIGH_EDGE = 19 * SCALE // 20


def ceil_div(n, d):
    return -((-n) // d)


def floor_scaled(r):
    return (r.numerator * SCALE) // r.denominator


def ceil_scaled(r):
    return ceil_div(r.numerator * SCALE, r.denominator)


def integer_root(a, d):
    if a == 0:
        return 0
    while not d % 2:
        a = isqrt(a)
        d //= 2
    if d == 1:
        return a
    x = 1 << ceil_div(a.bit_length(), d)
    while True:
        y = ((d - 1)*x + a // x**(d - 1)) // d
        if y >= x:
            return x
        x = y


@lru_cache(maxsize=30000)
def power(x, pivot):
    n, d = pivot
    return integer_root(x**n // SCALE**(n-d), d)


@lru_cache(None)
def family(g):
    g = Fraction(g, SCALE)
    a = g*(2+g)**2/(2+g*g)**2
    d = Fraction(3, 2) - (1-g)*(6-2*g-g*g)/(2+g*g)**2
    return floor_scaled(d), ceil_scaled(d), floor_scaled(a)


def comp(gl, gh, wl, wh):
    dlo, _, a = family(gl)
    _, dhi, _ = family(gh)
    if dhi < SCALE:
        return "outside"
    dlo = max(SCALE, dlo)
    amin = dlo//4 - wh + 3*wh**2//(4*SCALE)
    amax = ceil_div(dhi, 4) - wl + ceil_div(3*wl**2, 4*SCALE)
    if amax < wl**2//(4*SCALE) or amin > ceil_div((SCALE-wl)**2, 4*SCALE):
        return "infeasible"
    root = isqrt(amax*SCALE)+1
    max_edge = min(SCALE, ceil_div(4*(root+ceil_div(wh, 2))**2, SCALE))
    total = min(dhi + ceil_div(9*dhi**2, 50*SCALE),
                dhi + ceil_div(3*wh*root, SCALE))
    cap = min(HIGH_EDGE, max_edge)
    count, residual = divmod(total, cap)
    for q in PIVOTS:
        sym = 2*power(a, q)
        bell = SCALE + power(2*(dlo-SCALE), q)
        target = min(sym, bell)
        packed = count*(power(cap, q)+1) + power(residual, q)+1
        if packed >= target:
            continue
        if max_edge > HIGH_EDGE:
            # For E >= HIGH_EDGE use convexity of f(E) on [HIGH_EDGE,1].
            endpoint1 = power(HIGH_EDGE, q)+power(ceil_div(7*(dhi-HIGH_EDGE), 4), q)+2
            endpoint2 = SCALE+power(ceil_div(7*(dhi-SCALE), 4), q)+1
            # f(1) <= B_q holds identically because 7/4 <= 2.
            if endpoint1 >= target or endpoint2 >= sym:
                continue
        return q
    return None


def main():
    stack = [(0, SCALE, 0, SCALE//2, 0)]
    counts = Counter()
    depth = 0
    while stack:
        gl, gh, wl, wh, level = stack.pop()
        depth = max(depth, level)
        match = comp(gl, gh, wl, wh)
        if match is not None:
            counts[match] += 1
        elif level >= 48:
            raise ArithmeticError(("unresolved", gl/SCALE, gh/SCALE, wl/SCALE, wh/SCALE))
        elif gh-gl >= 2*(wh-wl):
            mid = (gl+gh)//2
            stack.extend([(gl, mid, wl, wh, level+1), (mid, gh, wl, wh, level+1)])
        else:
            mid = (wl+wh)//2
            stack.extend([(gl, gh, wl, mid, level+1), (gl, gh, mid, wh, level+1)])
    print("PASS", sum(counts.values()), "terminal boxes, maximum depth", depth)
    print(dict(counts))


if __name__ == "__main__":
    main()
