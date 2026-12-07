"""Exact logarithmic transfers for a cubic budget and a uniform pair-sum bound."""
from fractions import Fraction as Q
from functools import lru_cache


@lru_cache(maxsize=None)
def log_bounds(x):
    z = (x-1)/(x+1)
    assert 0 <= z <= Q(9, 25)
    terms = 12
    lower = 2*sum(z**j/j for j in range(1, 2*terms, 2))
    upper = lower + 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return lower, upper


def score_bound(x, p, upper):
    """An outward rational endpoint of log2(1+x)^p on [0,1.1]."""
    ln_val, ln_two = log_bounds(1+x), log_bounds(Q(2))
    ratio = ln_val[1]/ln_two[0] if upper else ln_val[0]/ln_two[1]
    den = 10**8
    a, b = p.numerator, p.denominator
    num_floor = ratio.numerator**a*den**b//ratio.denominator**a
    left, right = 0, 2*den
    while right-left > 1:
        mid = (left+right)//2
        if mid**b <= num_floor:
            left = mid
        else:
            right = mid
    assert left**b <= num_floor < right**b
    return Q(right if upper else left, den)


def verify(p, c, tmax):
    cut = c/2
    top = Q(13, 20) if tmax == 1 else Q(1)
    target = Q(1) if tmax == 1 else score_bound(tmax, p, False)
    def upper(x):
        return score_bound(x, p, True)

    # R(x)=f(x)/x^3 increases from zero to cut.
    assert p*cut > 3*(1+cut)*log_bounds(1+cut)[1]
    assert tmax**3*upper(cut)/cut**3 < target
    if top < 1:
        # From top^3 to 1 the chord of f(cuberoot(t)) has slope >=h'(1).
        assert (3+2/top)*log_bounds(1+top)[0] > p-1
        assert upper(c-top)/(c-top)**3 < p/(6*log_bounds(Q(2))[1])
    pending = [(cut, top)]
    accepted = 0
    while pending:
        x0, x1 = pending.pop()
        tail_cap = c-x0
        total = upper(x1)+(tmax**3-x0**3)*upper(tail_cap)/tail_cap**3
        if total < target:
            accepted += 1
            continue
        if x1-x0 < Q(1, 10**6):
            raise ArithmeticError((x0, x1))
        mid = (x0+x1)/2
        pending.extend(((x0, mid), (mid, x1)))
    print(f"PASS p={p}, pair cap={c}, budget up to {tmax}, {accepted} interval leaves")


if __name__ == "__main__":
    verify(Q(39, 10), Q(209, 200), Q(1))
    verify(Q(79, 20), Q(21, 20), Q(11, 10))
