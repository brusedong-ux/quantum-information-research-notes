"""Replay the interval certificates for the four-qubit bound at alpha_W.

Run python verify.py with optimal_focal_exponent.py in the same directory.
Accepted inequalities use outward rational or integer bounds. Floating
point chooses trial spectral splits and formats diagnostic margins only.
"""

from fractions import Fraction as R
from functools import lru_cache
from math import ceil, isqrt, log2, sqrt

if not __debug__:
    raise SystemExit("Run with Python assertions enabled (omit -O and -OO).")

from optimal_focal_exponent import verify_focal


GRID = 10**22
TERMS = 23


def down(x):
    return R((x*GRID).__floor__(), GRID)


def up(x):
    return -down(-x)


def sqrt_interval(x):
    k = isqrt(x.numerator * GRID**2 // x.denominator)
    return R(k, GRID), R(k+1, GRID)


@lru_cache(None)
def log_mantissa(x):
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    series = sum((2*z**(2*j+1)/(2*j+1) for j in range(TERMS)), R(0))
    remainder = 2*z**(2*TERMS+1)/((2*TERMS+1)*(1-z*z))
    return down(series), up(series+remainder)


LOG2 = log_mantissa(R(2))


@lru_cache(None)
def log_interval(x):
    assert x > 0
    k = x.numerator.bit_length() - x.denominator.bit_length()
    y = x / R(2)**k
    if y < 1:
        y *= 2
        k -= 1
    l, h = log_mantissa(y)
    return l + min(k*LOG2[0], k*LOG2[1]), h + max(k*LOG2[0], k*LOG2[1])


def entropy_interval(v, n):
    # Entropy of n-1 equal large masses and one small mass.
    assert 0 <= v <= R(1, n)
    if v == 0:
        l,h = log_interval(R(n-1))
    else:
        lv,hv = log_interval(v)
        lw,hw = log_interval(1-v)
        lk,hk = log_interval(R(n-1))
        l = -v*hv+(1-v)*(lk-hw)
        h = -v*lv+(1-v)*(hk-lw)
    return down(l/LOG2[1]), up(h/LOG2[0])


def f_interval(t):
    l,h = sqrt_interval(1-t)
    return (entropy_interval(max(R(0), (1-h)/2), 2)[0],
            entropy_interval((1-l)/2, 2)[1])


def minimum_entropy_lower(s):
    purity = 1-s/2
    n = (1/purity).__ceil__()
    _,h = sqrt_interval((n-1)*(n*purity-1))
    return entropy_interval(max(R(0), (1-h)/n), n)[0]


log2_bounds = LOG2
C = R(277, 50)
K = R(251, 250)
P_LO = R(34, 25)
P_HI = R(1361, 1000)


def certify_cover(test, start, end):
    """Bisect until the monotone endpoint test covers every point."""
    todo = [(start, end, 0)]
    margins = []
    while todo:
        a, b, depth = todo.pop()
        margin = test(a, b)
        if margin > 0:
            margins.append(margin)
        else:
            assert depth < 45, (a, b)
            mid = (a + b) / 2
            todo += [(a, mid, depth + 1), (mid, b, depth + 1)]
    return len(margins), float(min(margins))


def ratio_margin(a, b):
    f_hi = min(R(1), f_interval(b)[1])
    return log_interval(K*a)[0] - P_LO*log_interval(f_hi)[1]


def binary_entropy(x):
    if x <= 0 or x >= 1:
        return 0
    return -x*log2(x) - (1-x)*log2(1-x)


def choose_split(a):
    """Floating-point proposal only. Only the rational test below is trusted."""
    lower = 1.
    upper = min(float(a), 1.5)
    for _ in range(40):
        s = (lower + upper) / 2
        purity = 1-s/2
        n = ceil(1/purity)
        v = (1 - sqrt(max(0., (n-1)*(n*purity-1)))) / n
        h = binary_entropy(v) + (1-v)*log2(n-1)
        u = (8*float(a) - (8-float(C))*s) / float(C)
        t = min(1., max(0., u-1))
        if h < 1 + binary_entropy((1-sqrt(1-t))/2):
            lower = s
        else:
            upper = s
    return R(round(10**9 * upper), 10**9)


def spectrum_margin(a, b):
    s = choose_split(a)
    u = (8*a-(8-C)*s)/C
    assert 1 < s < R(3, 2) and 1 < u < 2
    e = min(minimum_entropy_lower(s), 1+f_interval(u-1)[0])
    assert 1 < e < 2
    return P_HI*log_interval(e-1)[0] - log_interval(K*b-1)[1]


def deficit_margin(a, b, deficit):
    if a <= deficit:
        return R(-1)
    f_hi = min(R(1), f_interval(b)[1])
    return log_interval(a-deficit)[0] - P_LO*log_interval(f_hi)[1]


def low_slope_margin(a, b):
    # F'(t) / F'(1) = f(t)^(p-1) artanh(sqrt(1-t))/sqrt(1-t).
    s = sqrt_interval(1-a)[1]
    slope = log_interval((1+s)/(1-s))[1]/(2*s)
    log_f = log_interval(f_interval(b)[1])[1]
    return -(P_LO-1)*log_f-log_interval(slope)[1]


def low_spectrum_margin(a, b):
    s = choose_split(a)
    u = (8*a-(8-C)*s)/C
    assert 1 < s < R(3,2) and 1 < u < 2
    e = min(minimum_entropy_lower(s), 1+f_interval(u-1)[0])
    return P_HI*log_interval(e-1)[0]-log_interval(b-1-R(3,1000))[1]


def disjoint_margin(a, b):
    # Two largest tangles are disjoint, both >=.26, with sum >=Q-.05.
    e = f_interval(R(26,100))[0] + f_interval(a-R(31,100))[0]
    assert 1 < e < 2
    return P_HI*log_interval(e-1)[0]-log_interval(K*b-1)[1]


def verify_four_qubit():
    leaves_per_cover = []

    def count_cover(test, start, end):
        result = certify_cover(test, start, end)
        leaves_per_cover.append(result[0])
        return result

    lo, hi = f_interval(R(1,2))
    assert log2_bounds[0] + P_LO*log_interval(lo)[0] > 0
    assert log2_bounds[1] + P_HI*log_interval(hi)[1] < 0
    # Start of the concavity region. With z=sqrt(1-t) and L=atanh(z),
    # -f f''/(f')^2 = (f ln 2)*(z/t-L)/(z L^2) for base-two f.
    t = R(3,8)
    zl, zh = sqrt_interval(1-t)
    lh = log_interval((1+zh)/(1-zh))[1]/2
    assert zl/t > lh
    natural_f_lower = f_interval(t)[0]*log2_bounds[0]
    assert natural_f_lower*(zl/t-lh)/(zh*lh**2) > R(3,8)
    # For 0<t<=2^-24, f(t) <= t(1+ln(2/t)), and f(t)^pW <= t/2
    # by the tiny-t endpoint argument of the focal p_W proof.
    assert 25*log2_bounds[1] < 18 and 19**4 < 128**3
    print("F_p(t) <= (251/250)t:", count_cover(ratio_margin, R(1, 2**24), R(1)))
    print("large V spectrum strictness:", count_cover(spectrum_margin, R(11,10), R(1477,800)))
    # D>=0 between 3/8 and 1/2 follows from the concavity on [3/8,1]
    # and the points F(1/2)=1/2 and F(1)=1 on the same line.
    for a,b,deficit in [
            (R(1,2**24), R(3,8), R(0)),
            (R(1,2), R(1), R(-25,10000)),
            (R(1,40), R(26,100), R(55,10000)),
            (R(26,100), R(34,100), R(33,10000)),
            (R(26,100), R(11,30), R(26,10000)),
            (R(26,100), R(42,100), R(13,10000))]:
        print("deficit:", a,b,deficit,
              count_cover(lambda l,r: deficit_margin(l,r,deficit), a,b))
    print("small slopes:", count_cover(low_slope_margin, R(1,2**24), R(3,40)))
    print("small V spectral strictness:",
          count_cover(low_spectrum_margin, 1+R(3,1000),R(11,10)))
    print("two disjoint large:",count_cover(disjoint_margin, R(1),R(11,10)))
    e = 2*f_interval(R(1,2))[0]
    assert P_HI*log_interval(e-1)[0]>log_interval(K*R(11,10)-1)[1]
    return sum(leaves_per_cover), len(leaves_per_cover)


def main():
    leaves, depth = verify_focal()
    print(f"Single-focal certificate: {leaves} leaves, maximum depth {depth}.")
    total, groups = verify_four_qubit()
    print(f"Four-qubit certificate: {total} leaves across {groups} covers.")


if __name__ == "__main__":
    main()
