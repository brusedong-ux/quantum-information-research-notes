"""Outward-rounded integer certificate for the weak-Bell cubic cost."""

from functools import lru_cache
from math import isqrt


S = 1 << 40
ORDER = 17


def ceil_div(a, b):
    return -(-a // b)


def sqrt_up(a):
    f = isqrt(a)
    return f if f*f == a else f+1


def reduced_log_bounds(n, d):
    """Bounds on S*log(n/d) for d<=n<=2d, via 2 atanh((n-d)/(n+d))."""
    z0 = (n-d)*S//(n+d)
    z1 = ceil_div((n-d)*S, n+d)
    term0 = z0
    term1 = z1
    total0 = 0
    total1 = 0
    for i in range(ORDER):
        total0 += term0//(2*i+1)
        total1 += ceil_div(term1, 2*i+1)
        term0 = term0*z0*z0//(S*S)
        term1 = ceil_div(term1*z1*z1, S*S)
    # z<=1/3; sum of the omitted powers is <=(9/8)*z^(2*ORDER+1).
    return 2*total0, 2*(total1+ceil_div(9*term1, 8))


LN2_LO, LN2_HI = reduced_log_bounds(2, 1)


def log_down(n, d):
    assert n >= d > 0
    shift = max(0, n.bit_length()-d.bit_length())
    if (d << shift) > n:
        shift -= 1
    lo, _ = reduced_log_bounds(n, d << shift)
    return shift*LN2_LO + lo


@lru_cache(maxsize=None)
def eof_down(c):
    """Lower endpoint of S times the two-qubit Wootters function at c/S."""
    if c == 0:
        return 0
    v = (S-sqrt_up(S*S-c*c))//2
    if v == 0:
        return 0
    return (v*log_down(S, v)+(S-v)*log_down(S, S-v))//LN2_HI


def verify_weak_bell():
    # For n<=1/64 use W(n)/n²>=log2(2/n²)/4>=13/4 and w>=n/2.
    stack = [(S//64, S, 0, S//2)]
    boxes = 0
    while stack:
        l, h, b0, b1 = stack.pop()
        disc = (S+b1)**2-4*l*(l+S-b1)
        if disc < 0:
            boxes += 1
            continue
        c = max(l, (S+b1-sqrt_up(disc))//2)
        weight = max(b0, l//2)
        if 500*S*weight*eof_down(c) >= 707*h**3:
            boxes += 1
            continue
        if h-l >= b1-b0:
            m = (h+l)//2
            assert l < m < h
            stack.extend(((l,m,b0,b1), (m,h,b0,b1)))
        else:
            m = (b0+b1)//2
            assert b0 < m < b1
            stack.extend(((l,h,b0,m), (l,h,m,b1)))
    return boxes


def verify_extraction():
    for i in range(2048):
        _, upper = reduced_log_bounds(2049+i, 2048)
        # (1+log2(1+q))/(1+q³) <=707/500 for i/2048<=q<=(i+1)/2048.
        assert 500*(LN2_LO+upper)*2048**3 < 707*LN2_LO*(2048**3+i**3)


if __name__ == "__main__":
    print("Weak-Bell cubic cost certified on", verify_weak_bell(), "boxes")
    verify_extraction()
    print("Strong-head extraction certified on all 2048 resource intervals")
