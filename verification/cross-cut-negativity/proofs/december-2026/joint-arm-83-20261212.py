"""Integer and rational certificate for the two-sided arm loss at p=8/3.

Only the Python standard library is used. See joint-arm-83-20261212.md.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt


S = 1 << 42
STEP = F(1, S)
P = F(8, 3)
GAMMA = F("1.09384")
K_N, K_B = F("3.412"), F("3.231")
SMALL, LARGE = F(".01"), F(".40")


def root_lo(x):
    assert x >= 0
    return F(isqrt(x.numerator*S*S//x.denominator), S)


def icbrt(a):
    assert a >= 0
    if a == 0:
        return 0
    r = 1 << ((a.bit_length()+2)//3)
    while True:
        nxt = (2*r+a//(r*r))//3
        if nxt >= r:
            assert r**3 <= a < (r+1)**3
            return r
        r = nxt


def power_lo(x, k):
    """Lower dyadic bound for x^(k/3)."""
    assert x >= 0 and k > 0
    return F(icbrt(x.numerator**k*S**3//x.denominator**k), S)


def power_hi(x, k=8):
    return power_lo(x, k)+STEP


def weight_lo(n):
    """Optimal guaranteed filtered Bell score, rounded down."""
    u = max(F(0), (root_lo(2*n*(1+n))-n)/2)
    if 3*u <= 1:
        return u*u/(1-2*u)
    return 4*u-1


def inverse_hi(w):
    """Upper bound for the inverse optimal weight, with zero extension."""
    if w <= 0:
        return F(0)
    assert w <= LARGE
    if 3*w <= 1:
        u = root_lo(w*(1+w))+STEP-w
    else:
        u = (1+w)/4
    assert 0 <= u <= F(1,2)
    return root_lo((1-2*u)**2+4*u*u)+STEP-(1-2*u)


@lru_cache(None)
def arm(d, ratio):
    c = d*ratio
    return power_hi(c)+power_hi(inverse_hi(d-weight_lo(c)))


def n_lo(d):
    return (root_lo(2+2*(1-d)**2)-d)/2


@lru_cache(None)
def head(lo, hi):
    b = 1-lo
    bell = (power_hi(b)-1+P*lo)/(lo*lo)
    extra = P*(power_hi(n_lo(lo)+STEP, 5)+power_hi(b, 5))/(8*(1+n_lo(hi)))
    factor = power_hi(hi, 2)/power_lo(lo, 8)
    return bell, extra, factor


def cover():
    stack = [(SMALL, LARGE, F(1), GAMMA, 0)]
    leaves = depth = 0
    while stack:
        lo, hi, r, t, level = stack.pop()
        bell, extra, factor = head(lo, hi)
        cost = bell + (arm(lo, t)+arm(lo, 2-r))*factor
        if cost <= K_B and cost+extra <= K_N:
            leaves += 1
            depth = max(depth, level)
            continue
        if level >= 48:
            raise ValueError((lo, hi, r, t, cost, cost+extra))
        if hi-lo >= lo*(t-r):
            mid = (lo+hi)/2
            stack.extend(((lo,mid,r,t,level+1),(mid,hi,r,t,level+1)))
        else:
            mid = (r+t)/2
            stack.extend(((lo,hi,r,mid,level+1),(lo,hi,mid,t,level+1)))
    return leaves, depth


def check_convexity():
    # Ascending coefficients of products appearing in the log derivative.
    def mul(*polys):
        out = [1]
        for p in polys:
            tmp = [0]*(len(out)+len(p)-1)
            for i,c in enumerate(out):
                for j,x in enumerate(p):
                    tmp[i+j] += c*x
            out = tmp
        return out

    Q, H, J = [1,2,-1], [1,1], [1,0,-1]
    A, B = [1,1,0,1,-1], [1,0,3,-4]
    parts = [
        mul([10],H,H,J,A), mul([0,3],Q,J,A),
        mul([0,0,-12],Q,H,A), mul([0,-3],Q,H,J,B),
    ]
    coeff = [sum(p[j] for p in parts if j < len(p)) for j in range(10)]
    assert coeff == [10,30,8,-67,-80,-3,-8,-5,22,-3]
    z = F(5,8)
    assert z*z+z > 1
    assert sum(c*z**j for j,c in enumerate(coeff) if j != 8) > 0


def check_entropy():
    b = 1-LARGE
    assert 2*b > (P-1)*(1-b*b)
    t = F(1,3)
    ln2_hi = 2*sum(t**(2*j+1)/(2*j+1) for j in range(12))
    ln2_hi += 2*t**25/(25*(1-t*t))
    slope = b*sum((1-b*b)**j/(2*j+1) for j in range(25))/ln2_hi
    assert slope*(1+b) > F("4.177")*P*(1-b)*power_hi(b,5)
    assert 4*slope > P*P*F(".668")


def run():
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    check_convexity()
    check_entropy()
    assert 7*GAMMA > 2 and (7*GAMMA-2)**2 > 32
    near = P*(P-1)/2 + 2*(power_hi(GAMMA)+power_hi(2-GAMMA))*power_hi(SMALL,2)
    assert near <= K_B
    assert near+P/(4*(2-SMALL)) <= K_N
    boxes, depth = cover()
    print("PASS joint arm p=8/3, d <=",LARGE,"K_N",K_N,"K_B",K_B,
          "boxes",boxes,"depth",depth)


if __name__ == "__main__":
    run()
