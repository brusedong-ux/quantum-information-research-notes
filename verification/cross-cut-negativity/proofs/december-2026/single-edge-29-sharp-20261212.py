"""One-variable certificate for the sharp linear penalty at power 2.9.

The middle interval uses integer lower bounds and exact tenth powers.
Only the standard library is required.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt


S = 20 * (1 << 52)
LO = S // 32
HI = 19 * S // 20
GLO = 144269 * S // 100000
GHI = (144270 * S + 99999) // 100000


def log_small(x, y):
    """Floor terms separately in the positive series for S*ln(x/y)."""
    assert y <= x <= 2*y
    a = (x-y)*S // (x+y)
    r = a*a // S
    val = 0
    for j in range(18):
        val += a // (2*j+1)
        a = a*r // S
    return 2*val


LNLOW = log_small(2, 1)


def log_down(x, y):
    assert x >= y > 0
    k = x.bit_length()-y.bit_length()
    if (y << k) > x:
        k -= 1
    return k*LNLOW + log_small(x, y << k)


@lru_cache(None)
def entropy_down(a):
    p = (S-isqrt(S*S-a*a)-1)//2
    assert 0 < 2*p <= S
    nat = p*log_down(S, p) + (S-p)*log_down(S, S-p)
    return nat*GLO // (S*S)


def denominator_down(a):
    root = isqrt(GLO*GLO + 2*a*S*S//(S+a))
    return (S+a)*(GLO+root)//S


def middle(a, b):
    # (b/S)^(19/10)*(1+(S-a)/d) <= W_lo(a)*(1-.301*(1-a/S)).
    d = denominator_down(a)
    w = entropy_down(a)
    h = 699*S+301*a
    return b**19 * (1000*(d+S-a))**10 * S < (d*w*h)**10


def endpoint_checks():
    t = Q(1, 3)
    lower = 2*sum(t**(2*j+1)/(2*j+1) for j in range(9))
    upper = lower+2*t**19/(19*(1-t*t))
    assert Q(GLO, S) <= Q("1.44269") < 1/upper < 1/lower < Q("1.44270") <= Q(GHI,S)
    # D(1)=2*(G+sqrt(G^2+1)); beta=1.9-D(1)/4.
    g, G = Q("1.44269"), Q("1.44270")
    assert (Q("6.3960")/2-g)**2 < g*g+1
    assert (Q("6.3963")/2-G)**2 > G*G+1
    assert Q("1.9")-Q("6.3963")/4 > Q(".3009")
    assert Q("1.9")-Q("6.3960")/4 == Q(".301")
    # Low endpoint, x = n^(-1/10) in [sqrt(2),8].
    assert 2*31**2 < (3*16)**2
    assert Q(16,31)*(1+1/(2*g)) < Q(".699")
    # Taylor coefficients for the high endpoint d=1-n <= 1/20.
    assert g/6 > Q(".24")
    assert Q(171,200)**10 < Q(".86")**10 * Q(19,20)
    assert G+Q("1.756")+1/g < 4
    assert Q("1.756")**2 > G**2+1
    h, H = Q("6.3960"), Q("6.3963")
    qlo = g*Q(".3009")+Q(".24")-Q(".86")
    qhi = G*Q(".301")+Q(".24")-Q(".86")
    rlo = -Q(".24")*Q(".301")
    assert qhi < 0
    assert qlo*H-4/h+Q("1.9") > Q(".08")
    assert rlo*H-4*qhi-Q(".86") > -Q(".60")
    assert Q(".08")-Q(".60")/20 > 0


def verify():
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    endpoint_checks()
    stack = [(LO,HI,0)]
    leaves = depth = 0
    while stack:
        a,b,level = stack.pop()
        if middle(a,b):
            leaves += 1
            depth = max(depth,level)
            continue
        mid = (a+b)//2
        if not a < mid < b:
            raise ArithmeticError((a,b))
        stack.extend([(a,mid,level+1),(mid,b,level+1)])
    print("PASS sharp 2.9 single edge, intervals", leaves, "depth", depth)


if __name__ == "__main__":
    verify()
