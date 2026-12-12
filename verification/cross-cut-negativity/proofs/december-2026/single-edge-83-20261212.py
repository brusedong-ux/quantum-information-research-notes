"""Exact outward-rounded cover of the 8/3 failure-witness inequality.

Only Python's integers, fractions and integer square roots are used. Run with
assertions enabled. Each cell is closed and common endpoints are retained.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

S = 10**6 * 2**44
TINY = 300 * S // 10**6
CUT = 107 * S // 1000
STRONG = 27 * S // 100
HIGH = 9 * S // 10
# Lower g, upper delta, upper (1+s)delta, upper (1-s^2)delta,
# upper (1+s) sqrt(1-s^2) delta, each in units of 10^-6.
# Row zero uses g = .95+.05n. Subsequent rows assume g >= that line.
TABLE = (
    (0,       15400, 21030, 13790, 19500),
    (962500,  14510, 19830, 13000, 18380),
    (985000,  12950, 17730, 11590, 16410),
    (1000000, 12070, 16540, 10800, 15300),
)


def ceildiv(a, b):
    return -(-a // b)


def log_small(x, y):
    assert y <= x <= 2*y
    u = (x-y)*S // (x+y)
    r = u*u // S
    val = 0
    for j in range(20):
        val += u // (2*j+1)
        u = u*r // S
    return 2*val


LNLOW = log_small(2, 1)


def log_down(x, y):
    assert x >= y > 0
    k = x.bit_length() - y.bit_length()
    if y << k > x:
        k -= 1
    return k*LNLOW + log_small(x, y << k)


@lru_cache(4096)
def entropy_down(x):
    p = (S-isqrt(S*S-x*x)-1)//2
    assert 0 < 2*p <= S
    nat = p*log_down(S, p)+(S-p)*log_down(S, S-p)
    return 1442695*nat // (10**6*S)


def root_up(a, b):
    return 1 + isqrt(a*S*S // b)


@lru_cache(4096)
def pow23_up(b):
    x = b*b*S
    u = 1 << ((x.bit_length()+2)//3)
    while True:
        v = (2*u+x//(u*u))//3
        if v >= u:
            assert u**3 <= x < (u+1)**3
            return u+1
        u = v


def certify_box(a, b, l, h, slope):
    # x=C_min, u=(x-n)/(x+n), t^2=u(1-x)/(1+n).
    if l == S or a*(S+l) > S*(S-l):
        return True
    xlo = a*(S+l)//(S-l)
    xhi = S if h == S else min(S, ceildiv(b*(S+h), S-h))
    tlo = isqrt(l*(S-xhi)*S // (S+b))
    thi = min(S, root_up(h*(S-xlo), S*(S+a)))
    slo = 2*tlo*S*S // (S*S+tlo*tlo)
    shi = ceildiv(2*thi*S*S, S*S+thi*thi)
    # W(x)/n >= W(xlo/S)/(a/S) by convexity and W(0)=0.
    cost = entropy_down(xlo)*S // a
    power = pow23_up(b)
    if slope == 5:
        g = S - ceildiv(slope * (S-a), 100)
        return power*(S+shi) <= cost*g
    if slope == 1 and power*(S+shi) > cost*S:
        return False
    for floor_g, delta, eps_a, eps_f, eps_adj in TABLE:
        g = floor_g*S//10**6 if floor_g else S-ceildiv(5*(S-a),100)
        gap = power*(S+shi)-cost*g
        if gap <= 0:
            continue
        if gap*10**6 > delta*S*(S+shi):
            return False
        if gap*10**6 > eps_a*S*S:
            return False
        if gap*(S-slo)*10**6 > eps_f*S**3:
            return False
        if gap**2*(S*S-slo*slo)*10**12 > eps_adj**2*S**6:
            return False
    return True


def cover(a, b, slope):
    stack = [(a, b, 0, S, 0)]
    leaves = depth = 0
    while stack:
        a, b, l, h, level = stack.pop()
        if certify_box(a, b, l, h, slope):
            depth = max(depth, level)
            leaves += 1
            continue
        if (b-a)*S > 4*a*(h-l):
            m = (a+b)//2
            if not a < m < b:
                raise ArithmeticError((a,b,l,h))
            stack.extend(((a,m,l,h,level+1), (m,b,l,h,level+1)))
        else:
            m = (l+h)//2
            if not l < m < h:
                raise ArithmeticError((a,b,l,h))
            stack.extend(((a,b,l,m,level+1), (a,b,m,h,level+1)))
    print("PASS slope", slope, "boxes", leaves, "depth", depth, flush=True)


def endpoints():
    t = Q(1,3)
    low = 2*sum(t**(2*j+1)/(2*j+1) for j in range(12))
    high = low + 2*t**25/(25*(1-t*t))
    assert Q("1.442695") < 1/high < 1/low < Q("1.443")
    g = Q("1.442695")
    assert (Q(6)/Q("1.9")-g)**2 < g*g+Q(18,19)
    assert (Q(5,9)/Q(".576"))**3 < Q(".9")
    assert g/6 > Q(".24")
    gap1 = Q(5,3)-Q("1.443")-Q(".05")-Q(1,6)
    gap2 = Q(".24")+Q(".05")*Q("1.443")+Q(5,3)/6-Q(".576")
    gap3 = -Q(".05")*Q(".24")-Q(".576")/6
    assert gap1 > 0 and gap2 + gap3/10 > 0
    tiny = pow23_up(TINY)
    for _, d, a, f, adj in TABLE:
        assert 10**6 * tiny <= min(d, f)*S and 2*10**6 * tiny <= min(a,adj)*S


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    endpoints()
    cover(TINY, CUT, 0)
    cover(CUT, STRONG, 1)
    cover(STRONG, HIGH, 5)


if __name__ == "__main__":
    verify()
