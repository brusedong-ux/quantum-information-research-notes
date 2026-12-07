"""Closed interval check of the two-variable step in all-qubit square monogamy.

Uses Python integers only. Inputs to the compact check are the local covariance
bound, the weakest-edge Gram tests, and the analytic endpoints in the note.
Run directly under Python 3. No external packages or input tables are needed.
"""
from functools import lru_cache
from math import isqrt

U = 1 << 46


def ceil_div(n, d):
    return (n+d-1)//d


def root_hi(n):
    q = isqrt(n)
    return q + (q*q < n)


@lru_cache(maxsize=200_000)
def log1p(n, d, high):
    """Enclose U log(1+n/d), using 0 <= n/d <= 1."""
    if not 0 <= n <= d:
        raise ValueError("logarithm argument out of range")
    divide = ceil_div if high else int.__floordiv__
    z = divide(n*U,2*d+n)
    z2 = divide(z*z,U)
    term = z
    total = 0
    for k in range(1,34,2):
        total += divide(2*term,k)
        term = divide(term*z2,U)
    return total+int(high)  # true series tail < 1/U for z <= 1/3


def ratio_hi(w, x):
    den = U*U+w*w
    return min(U,ceil_div(U*log1p(2*w*x,den,True),log1p(2*w*U,den,False)))


def covariance_rhs_hi(tlo, z):
    """Upper bound 2*x for a proposed j/T=z/U and true T>=tlo/U."""
    if z == 0:
        return 0
    one_minus_z2 = (U*U-z*z)//U
    d = tlo*one_minus_z2//U
    # Q/T = T(1-z^2)/(1+sqrt(1-T^2(1-z^2))). Lower bound it.
    radical = root_hi(U*U-tlo*d)
    qlo = d*U//(U+radical)
    u = qlo*U//z
    radius = isqrt(3*U*U+u*u)
    # Rationalize 2-u+u^2/(2+sqrt(3+u^2)).
    # Both terms are positive and decreasing for u >= 0.
    return ceil_div(3*z*U,radius+u)+ceil_div(z*U,2*U+radius)


def z_lower(wlo, xlo):
    # The normalized covariance RHS increases in z, because Q/T decreases
    # in z and both terms of the rationalized expression increase.
    tlo = 2*wlo*U*U//(U*U+wlo*wlo)
    lo,hi = xlo,U  # covariance also implies j>=n
    for _ in range(28):
        mid = (lo+hi)//2
        if covariance_rhs_hi(tlo,mid) < 2*xlo:
            lo = mid
        else:
            hi = mid
    return lo


def classify(wl, wh, xl, xh):
    if 5*xl*xl > U*U:
        return "CKW"
    # 2x h(x)>=1. The left hand side increases with x and decreases with w.
    if 2*xl*xl*(U*U-wh*wh) >= U*wh*(U*U+wh*xl):
        return "all_edges"
    # Five equal test weights, common filter s=1/2. t increases in both
    # w and x; (x/k) increases in x and decreases in w.
    tl = xl*(xl+wl)*U//(U*U+xl*wl)
    u2 = xl*(U*U+wh*xl)//(U*(xl+wh))
    first = 2*U+isqrt(U*tl)
    second = U+2*isqrt(U*u2)
    if min(first,second)**2 > 6*U*U:
        return "five_weights"
    zl = z_lower(wl,xl)
    remaining = root_hi(U*U-zl*zl)
    if ratio_hi(wh,xh)**2+ratio_hi(wh,remaining)**2 <= U*U:
        return "measurement"
    return None


def verify():
    assert 2*U*9 < 35*8*3**33  # bounds the remainder after degree 33
    # x<=1/10 and w<=1/64 are treated analytically. Round outwards.
    stack = [(U//64,U,U//10,ceil_div(45*U,100))]
    counts = {}
    while stack:
        wl,wh,xl,xh = stack.pop()
        reason = classify(wl,wh,xl,xh)
        if reason:
            counts[reason] = counts.get(reason,0)+1
            continue
        if max(wh-wl,xh-xl) <= 1:
            raise ArithmeticError(("unresolved",wl,wh,xl,xh,U))
        if wh-wl >= 2*(xh-xl):
            mid = (wl+wh)//2
            stack.extend([(wl,mid,xl,xh),(mid,wh,xl,xh)])
        else:
            mid = (xl+xh)//2
            stack.extend([(wl,wh,xl,mid),(wl,wh,mid,xh)])
    print("PASS universal square",counts,"total",sum(counts.values()))


if __name__ == "__main__":
    verify()
