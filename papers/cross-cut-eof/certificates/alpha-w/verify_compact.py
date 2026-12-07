"""Optional short certificate for the dense four-qubit branch at alpha_W.

This replay uses the monotonicity of t f'/f and -f f''/(f')², proved in
the sharp focal-exponent argument. Run verify.py for the independent
interval replay of the scalar bounds and the focal endpoint certificate.
"""

from fractions import Fraction as Rat
from functools import lru_cache
from math import floor

import verify as base


P_LO = Rat(1360802, 10**6)
P_HI = Rat(1360803, 10**6)


@lru_cache(None)
def point(t):
    """Enclose F(t), F'(t), and -f f''/(f')² by rational comparisons."""
    f_lo, f_hi = base.f_interval(t)
    z_lo, z_hi = base.sqrt_interval(1 - t)
    atanh_lo = base.log_interval((1 + z_lo) / (1 - z_lo))[0] / 2
    atanh_hi = base.log_interval((1 + z_hi) / (1 - z_hi))[1] / 2
    fp_lo = atanh_lo / (2 * z_hi * base.LOG2[1])
    fp_hi = atanh_hi / (2 * z_lo * base.LOG2[0])
    assert z_lo / t > atanh_hi
    curvature_lo = f_lo * base.LOG2[0] * (z_lo / t - atanh_hi) / (z_hi * atanh_hi**2)
    curvature_hi = f_hi * base.LOG2[1] * (z_hi / t - atanh_lo) / (z_lo * atanh_lo**2)

    # A float proposes two rationals. Only the log comparisons accept them.
    guess = float((f_lo + f_hi) / 2) ** float((P_LO + P_HI) / 2)
    k = floor(guess * 10**6)
    power_lo = Rat(k - 2, 10**6)
    power_hi = Rat(k + 3, 10**6)
    assert base.log_interval(power_lo)[1] < P_HI * base.log_interval(f_lo)[0]
    assert base.log_interval(power_hi)[0] > P_LO * base.log_interval(f_hi)[1]
    slope_lo = P_LO * power_lo * fp_lo / f_hi
    slope_hi = P_HI * power_hi * fp_hi / f_lo
    return power_lo, power_hi, slope_lo, slope_hi, curvature_lo, curvature_hi


def tangent_upper(x, t):
    _, value_hi, slope_lo, slope_hi, _, _ = point(x)
    return value_hi + max(slope_lo * (t - x), slope_hi * (t - x))


def verify_scalar_points():
    f_lo, f_hi = base.f_interval(Rat(1, 2))
    assert base.LOG2[0] + P_LO * base.log_interval(f_lo)[0] > 0
    assert base.LOG2[1] + P_HI * base.log_interval(f_hi)[1] < 0

    # Elasticity t f'/f decreases. At 1/2, p times this elasticity is
    # F'(1/2), so F(t)/t increases to its exact value 1 at 1/2.
    assert point(Rat(1, 2))[2] > 1

    # The curvature ratio -f f''/(f')² increases. F'' has the sign of
    # p-1 minus that ratio. Thus F' is unimodal and F is concave on [3/8,1].
    assert point(Rat(3, 8))[4] > P_HI - 1
    for t in (Rat(1, 2), Rat(1)):
        assert tangent_upper(Rat(7, 10), t) < base.K * t
        assert tangent_upper(Rat(3, 4), t) < t + Rat(25, 10000)

    # The slope comparisons and unimodality imply that the minimum
    # of t-F(t) is at an endpoint of [.025,.26] and it decreases on [.26,.42].
    assert point(Rat(26, 100))[2] > 1
    assert point(Rat(42, 100))[2] > 1
    deficit_tests = (
        (Rat(1, 40), Rat(55, 10000)), (Rat(26, 100), Rat(55, 10000)),
        (Rat(34, 100), Rat(33, 10000)), (Rat(11, 30), Rat(26, 10000)),
        (Rat(42, 100), Rat(13, 10000)),
    )
    for t, deficit in deficit_tests:
        assert t - point(t)[1] > deficit

    # F' increases up to 3/40, and F'(1) = p/(2 ln 2).
    assert point(Rat(3, 40))[5] < P_LO - 1
    assert point(Rat(3, 40))[3] < P_LO / (2 * base.LOG2[1])


def main():
    verify_scalar_points()
    print("Scalar bounds verified at", point.cache_info().currsize, "distinct interior points")
    print("Large V:", base.certify_cover(base.spectrum_margin, Rat(11, 10), Rat(1477, 800)))
    print("Small V:", base.certify_cover(base.low_spectrum_margin, 1 + Rat(3, 1000), Rat(11, 10)))
    print("Disjoint:", base.certify_cover(base.disjoint_margin, Rat(1), Rat(11, 10)))
    e_lo = 2 * base.f_interval(Rat(1, 2))[0]
    assert P_HI * base.log_interval(e_lo - 1)[0] > base.log_interval(base.K * Rat(11, 10) - 1)[1]


if __name__ == "__main__":
    main()
