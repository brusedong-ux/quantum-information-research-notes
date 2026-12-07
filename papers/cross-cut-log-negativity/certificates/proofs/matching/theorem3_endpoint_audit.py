"""Independent fast endpoint arithmetic for the unchanged 399/100 physical test."""
import argparse
import importlib.util
from decimal import Decimal as D, getcontext
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
import sys


proof_dir = Path(__file__).resolve().parent
sys.path.insert(0, str(proof_dir))
spec = importlib.util.spec_from_file_location(
    "projection_host", proof_dir / "theorem3-projection-20261206.py")
host = importlib.util.module_from_spec(spec)
spec.loader.exec_module(host)
getcontext().prec = 72
host.exponent = Fraction(399, 100)
host.p = host.C(host.exponent)
S = host.S
I = host.I


@lru_cache(maxsize=250000)
def endpoint_power(k, a, b):
    """Floor of S*(k/S)^(a/b), certified by exact integer comparisons."""
    if k == 0:
        return 0
    if k == S:
        return S
    target = k**a
    if a >= b:
        target >>= 40*(a-b)
    else:
        target <<= 40*(b-a)
    # Floating point is only a guess. The final floor is certified below.
    guess = max(0, int((k/S)**(a/b)*S))
    if guess**b <= target < (guess+1)**b:
        return guess
    if guess**b > target:
        hi = guess
        step = 1
        while (max(0,hi-step))**b > target:
            step *= 2
        lo = max(0,hi-step)
    else:
        lo = guess
        step = 1
        while (lo+step)**b <= target:
            step *= 2
        hi = lo+step
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**b <= target:
            lo=mid
        else:
            hi=mid
    assert lo**b <= target < (lo+1)**b
    return lo


def fast_power(v, exponent):
    r = Fraction(exponent)
    assert S==1<<40 and v.lo>=0 and r>=0
    if r.denominator<=2:
        return host.hp(v,int(2*r))
    lo = endpoint_power(v.lo,r.numerator,r.denominator)
    hi = endpoint_power(v.hi,r.numerator,r.denominator)
    return I(lo, hi+int(v.hi not in (0,S)))


@lru_cache(maxsize=100000)
def secant_at(k):
    if k==0:
        return host.ONE
    if k==S:
        return host.p*host.ci/2
    t = I(k,k)
    if S-k<=S//(1<<18):
        # Q(t)=F'(1)-(1-t) times an average of F''/2 on [t,1].
        return host.p*host.ci/2-(host.ONE-t)*host.secder_bounds(t,host.ONE)/2
    x = D(k)/S  # exact dyadic decimal
    log = (1+x).ln()
    lo = (log.next_minus()/host.ln2.next_plus()).next_minus()
    hi = (log.next_plus()/host.ln2.next_minus()).next_plus()
    p = D("3.99")
    fl = (lo.ln().next_minus()*p).next_minus().exp().next_minus()
    fu = (hi.ln().next_plus()*p).next_plus().exp().next_plus()
    den = 1-x
    ql = ((1-fu).next_minus()/den).next_minus()
    qu = ((1-fl).next_plus()/den).next_plus()
    return host.frac(ql,qu)


def fast_Q(t):
    # Secant ending at 1 increases because F is convex on [0,1].
    return I(secant_at(t.lo).lo,secant_at(t.hi).hi)


host.pw = fast_power
host.Q = fast_Q
host.net_gamma, host.net_passes = host.make_net_cost(
    host.val, host.mono, host.lam_bound, host.Q, host.ci, host.exponent)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--band",nargs=2,type=int,default=(0,256))
    args=ap.parse_args()
    host.verify(*args.band)
