"""Rationally enclose the S--B crossing purities for selected real powers."""
from fractions import Fraction as F


def purity(g):
    return F(1, 4)+(1-g)*(6-2*g-g*g)/(2*(2+g*g)**2)


def base(g):
    return g*(2+g)**2/(2+g*g)**2


def floor_root(n, power):
    """Integer floor of n**(1/power)."""
    if power == 1 or n < 2:
        return n
    lo, hi = 0, 1 << ((n.bit_length()+power-1)//power)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**power <= n:
            lo=mid
        else:
            hi=mid
    return lo


def sign_at(g, q):
    # Upper and lower bounds for F=2 A^q-1-t^q on a lattice.
    # Root input is floored only after taking the exact rational m-th power.
    a, t = base(g), 2-4*purity(g)
    assert 0 < a < 1 and 0 < t < 1
    for digits in (48, 90, 150):
        b = 10**digits
        m, n = q.numerator, q.denominator
        bounds = [floor_root((u.numerator**m * b**n)//u.denominator**m,n)
                  for u in (a,t)]
        aa, tt = bounds
        if 2*aa-b-(tt+1)>0:
            return 1
        if 2*(aa+1)-b-tt<0:
            return -1
    raise ArithmeticError("Unresolved power comparison")


def isolate(alpha):
    q=alpha/2
    lo,hi=F(48161,10**5),F(9999,10**4)
    assert sign_at(lo,q)<0<sign_at(hi,q)
    for _ in range(90):
        mid=(lo+hi)/2
        if sign_at(mid,q)>0:
            hi=mid
        else:
            lo=mid
    return purity(hi),purity(lo)


def bracket(x, digits):
    scaled=x*(10**digits)
    return scaled.numerator//scaled.denominator


if __name__ == "__main__":
    for p in ('2.7','2.75','2.8','3','3.5','4','4.5','5','5.5','5.9'):
        lower,upper=isolate(F(p))
        assert upper-lower<F(1,10**26)
        n=bracket(lower,15)
        assert bracket(upper,15)==n
        print(f"{p:>5}: 0.{n:015d} < P < 0.{n+1:015d}")
