"""Independent exact-rational replay. Only the interval endpoints are shared."""

from functools import lru_cache
from fractions import Fraction as R
from math import isqrt
from pathlib import Path
import json


HERE = Path(__file__).resolve().parent
GRID = 10**22
TERMS = 23
C = R(277, 50)
DELTA = R(1, 200)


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


def log_gap(name, args):
    l,r = args[:2]
    if name in ("derivative", "deficit"):
        fmax = f_interval(r)[1]
        assert 0 < fmax < 1
        lnf = log_interval(fmax)[1]
        if name == "deficit":
            return log_interval(l-DELTA)[0] - 2*LOG2[0]*lnf
        _,s = sqrt_interval(1-l)
        assert s < 1
        slope = log_interval((1+s)/(1-s))[1]/(2*s)
        return -(2*LOG2[0]-1)*lnf - log_interval(slope)[1]
    split = args[2]
    u = (8*l-(8-C)*split)/C
    assert 1 < split < R(3,2) and 1 < u < 2
    emin = min(minimum_entropy_lower(split), 1+f_interval(u-1)[0])
    assert 1 < emin < 2
    delta = DELTA if name == "low_spectrum" else R(0)
    assert 1 < r-delta < 2
    return 2*LOG2[1]*log_interval(emin-1)[0]-log_interval(r-1-delta)[1]


def main():
    assert LOG2[0] > R(2,3) and log_interval(R(400))[0] > 4 and log_interval(R(400))[1] < 6
    assert R(99,100)**2 < R(99,100) and R(8,25)**4 > R(1,100)
    assert R(8,25)*6/(2*R(99,100)) < 1
    cells = json.loads((HERE / "cells.json").read_text(encoding="utf-8"))
    ranges = {
        "derivative": (R(1,100), R(1,10)),
        "deficit": (R(1,10), R(11,20)),
        "low_spectrum": (1+DELTA, R(11,10)),
        "high_spectrum": (R(11,10), R(3,2)+C/16),
    }
    for name, (start,end) in ranges.items():
        last = start
        margins = []
        for cell in cells[name]:
            args = list(map(R, cell))
            assert args[0] == last and args[0] < args[1]
            last = args[1]
            margins.append(log_gap(name, args))
        assert last == end and min(margins)>0
        print(f"{name}: PASS ({len(margins)} cells, lower margin {down(min(margins))})")


if __name__ == "__main__":
    main()
