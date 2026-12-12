"""Rational certificate for the one-endpoint Holevo bound on 0 <= N <= 0.78."""
from fractions import Fraction as Q


def ratio(u, w):
    return 2 * (u + 1 - w) / (2 * u + 1 - w)


def mean_series(x, y, last):
    # Average of sum_{j=0}^last z^j/(2j+1) on [x,y], including x=y.
    return sum(
        sum(x**l * y**(j-l) for l in range(j+1)) / ((j+1) * (2*j+1))
        for j in range(last+1)
    )


def run():
    s = Q(1, 3)
    log_upper = 2 * (s + s**3 / 3 + s**5 / (5 * (1-s*s)))
    assert log_upper < Q(694, 1000)
    cutoff, boxes, last = Q(39, 50), 500, 6
    floor = Q(1003, 1000)
    best = None
    for i in range(boxes):
        a, b = Q(i, boxes), Q(i+1, boxes)
        x = max(Q(0), a*a - (cutoff*ratio(cutoff, a))**2)
        y = a*a
        val = ratio(cutoff, b)**2 * mean_series(x, y, last) / Q(1388, 1000)
        assert val > floor, (i, val)
        if best is None or val < best[0]:
            best = (val, i)
    print("PASS leaf Holevo", boxes, "intervals, cutoff", cutoff,
          "minimum lower bound >", floor, "at index", best[1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Python assertions must be enabled")
    run()
