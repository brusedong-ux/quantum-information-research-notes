"""Additional sufficient tests for the ordinary-to-log negativity projection verifier.

The host provides its own directed evaluations at the selected exponent. The all-edge
test charges zeta >= n W(n) to each selected edge. The matching test instead charges
the full W(n) and pays for the incident edges separately.
"""

from fractions import Fraction
from functools import lru_cache
from math import isqrt

from theorem3_intervals import Interval as I, SCALE as S, const as C, ZERO, ONE, minimum, maximum, log_series


def make_net_cost(val, mono, lam_bound, Q, ci, exponent, cells=128):
    """Return gamma(t), passes(q,s,a,D,h). All arguments and bounds are host intervals."""
    if not Fraction(39, 10) <= Fraction(exponent) <= 5:
        raise ValueError("this module uses 3.9 <= p <= 5")
    if S % cells:
        raise ValueError("cells must divide the dyadic interval scale")
    mesh = S // cells
    kappa, adjacent_sum = C("2.19"), C("1.045")
    third_up = (S + 2) // 3
    # 1-W(n) = sum_{j>=1} a_j (1-n^2)^j, where sum a_j=1.
    coeff = tuple(ci / (2 * j * (2 * j - 1)) for j in range(1, 33))
    tail = ONE - sum(coeff, ZERO)
    split = C(".71")
    v = split / (ONE + split)
    assert (3 * (ONE + split) * v * log_series(v, 18) / split).hi < C("3.9").lo
    assert (2 * (ONE / ci) + C(2) / (split * (ONE + (ONE - split ** 2) / 4))).hi < C("3.9").lo
    one_third = I(third_up, third_up)
    assert (C(".708") * val(third_up, "f") / (one_third ** 3)).hi < S

    @lru_cache(maxsize=65536)
    def entropy_slope(k):
        """Upper bound on (1-W(t))/(1-t) at a single dyadic point; includes t=1."""
        t = I(k, k)
        v = ONE - t ** 2
        bound = tail
        for value in reversed(coeff):
            bound = value + v * bound
        return minimum(ci, (ONE + t) * bound)

    @lru_cache(maxsize=65536)
    def cubic_rate(m, weight):
        y = I(m, m)
        sy = isqrt(m * S)
        weak = weight * ci ** 5 * I(sy, sy + (sy * sy < m * S))
        cube = y ** 3
        if cube.lo:
            weak = minimum(weak, weight * val(m, "f") / cube)
        return weak

    @lru_cache(maxsize=65536)
    def gamma_top(k):
        if not k:
            return ZERO
        weak = cubic_rate(min(k, S // 4), C(".708"))
        if 4 * k > S:
            # theorem3_middle_edge_cost.py proves zeta >= (42/25) n^3.
            weak = maximum(weak, cubic_rate(min(k, third_up), C(Fraction(25, 42))))
        if k < third_up:
            return weak
        t = I(k, k)
        wl = ONE - (ONE - t) * entropy_slope(k)
        strong = val(k, "f") / (t * wl)
        result = minimum(ONE, maximum(weak, strong))
        if 2 * k <= S and (t ** 3).lo:
            result = minimum(result, C(".708") * val(k, "f") / (t ** 3))
        return result

    def gamma(t):
        if t.lo < 0 or t.hi > S:
            raise ValueError("gamma takes physical edge negativities in [0,1]")
        # The returned interval encloses the ratio for every edge n <= t.
        return I(0, gamma_top(t.hi).hi)

    def adjacent_cap(d):
        t = ONE - d
        # The last two supports have discrete certificates in theorem3_adjacent_cost.py.
        return minimum(ONE, kappa * lam_bound(d) * d, adjacent_sum - t,
                       C("1.093") - C("1.08") * t, C("1.121") - C("1.12") * t)

    @lru_cache(maxsize=65536)
    def incident_rate(k):
        d = ONE - I(k, k)
        lam = lam_bound(d)
        cap = adjacent_cap(d)
        return 4 * lam * mono(cap, "star")

    @lru_cache(maxsize=65536)
    def local_recovery(k):
        t = I(k, k)
        d = ONE - t
        cap = adjacent_cap(d)
        return gamma(cap).hi, max(0, (ONE - d * entropy_slope(k)).lo)

    @lru_cache(maxsize=65536)
    def head_terms(left, right):
        # Q, the EOF secant and t*(EOF secant) are increasing in t.
        l, r = I(left, left), I(right, right)
        w_slope = entropy_slope(right)
        return Q(l).lo, (ONE + r * w_slope).hi, w_slope.hi, incident_rate(left).hi

    strong_cut = C(".523").hi

    @lru_cache(maxsize=1)
    def convex_net():
        """Prove F'' >= (tW)'' on the whole strong-head interval, once."""
        todo = [(strong_cut, S, 0)]
        while todo:
            lo, hi, depth = todo.pop()
            r = I(hi, hi)
            z = r / (ONE + r)
            log_hi = z * log_series(z, 18)
            # F' increases on [0,1], and all factors below are nonnegative.
            lower = val(lo, "fp") * ((C(exponent - 1) / log_hi - ONE) / (ONE + r))
            if lower.lo >= (C(Fraction(7, 3)) * ci).hi:
                continue
            l = I(lo, lo)
            v = ONE - l ** 2
            def coeff_at(j):
                return C(Fraction(2, 2 * j + 1) + Fraction(1, 2 * j + 3))
            series = coeff_at(8) / (ONE - v)
            for j in reversed(range(8)):
                series = coeff_at(j) + v * series
            if lower.lo >= (r * ci * series).hi:
                continue
            if depth == 12:
                return False
            mid = (lo + hi) // 2
            todo.extend(((lo, mid, depth + 1), (mid, hi, depth + 1)))
        return True

    def margins(q, s, a, D, h):
        if h.lo < 0 or h.hi > S or D.lo < 0 or a.lo < 0 or a.hi > S:
            return None
        left = S - h.hi
        if left < third_up:
            return None
        incident_cap = adjacent_cap(h)
        da = ONE - a
        around_a = adjacent_cap(da)
        after_a = maximum(ZERO, minimum(ONE, D + (ONE + q) / 2 - a))
        # Convexity makes both exact net secants increasing in the head edge.
        # Full proof in theorem3_net_cost.txt. Otherwise use directed grid secants.
        at_endpoint = left >= strong_cut and convex_net()
        def coefficients(cap, split):
            top = gamma(cap).hi
            if not split:
                return top, top
            weak = min(top, gamma(minimum(cap, I(strong_cut, strong_cut))).hi)
            # Extra strong edges are mutually disjoint, w_e <= n_e <= cap.
            # Since F<=zeta<=W(C), their excess also never exceeds (1-weak)W(C).
            strong = min(S - weak, ((top - weak) * cap.hi + S - 1) // S)
            return weak + strong, weak

        def margin(cap, matched, budget, extra, recover=False, split=False):
            g, first = coefficients(cap, split)
            start = left
            best = None
            while True:
                end = start if at_endpoint else min(S, (start // mesh + 1) * mesh)
                low, zw, w, inc = head_terms(start, end)
                rate = low - ((g * (w if matched else zw) + S - 1) // S)
                if matched:
                    rate -= inc
                if recover:
                    local_g, local_w = local_recovery(start)
                    rate += (g - min(first, local_g)) * local_w // S
                best = rate if best is None else min(best, rate)
                if at_endpoint or end == S:
                    break
                start = end
            return mono(q, "f") - extra - I(g, g) * budget + D * I(best, best)

        a_low = I(a.lo, a.lo)
        wa = maximum(ZERO, ONE - (ONE - a_low) * entropy_slope(a.lo))
        za = a_low ** 3
        if 2 * a.hi <= S:
            za = maximum(za, (a_low ** 3) / C(".708"))
        if 4 * a.lo >= S and 3 * a.hi <= S:
            za = maximum(za, C(Fraction(42, 25)) * (a_low ** 3))
        if a.lo >= third_up:
            za = maximum(za, a_low * wa)
        fa = mono(a, "f")
        ia = da * incident_rate(a.lo)
        disjoint = minimum(a, after_a)
        local = minimum(a, maximum(around_a, after_a))
        initial_cap = maximum(a, incident_cap)
        all_cap = maximum(incident_cap, local)
        g = gamma(all_cap).hi
        j = min(g, gamma(minimum(ONE, around_a)).hi)
        # The coefficient g is already included in this extra head's expense.
        a_payment = I(g - j, g - j) * wa + I(j, j) * za
        bounds = (margin(initial_cap, False, s, ZERO),
                margin(a, True, s, ZERO),
                margin(all_cap, False, s - za, fa),
                margin(maximum(incident_cap, disjoint), False, s - wa, fa + ia),
                margin(local, True, s - za, fa),
                margin(disjoint, True, s - wa, fa + ia),
                margin(initial_cap, False, s, ZERO, recover=True),
                margin(all_cap, False, s, fa - a_payment, recover=True))
        if left >= strong_cut:
            bounds += (margin(initial_cap, False, s, ZERO, recover=True, split=True),)
            if a.lo >= strong_cut:
                total, first = coefficients(all_cap, True)
                ja = min(first, gamma(minimum(ONE, around_a)).hi)
                payment = I(total - ja, total - ja) * wa + I(ja, ja) * za
                bounds += (margin(all_cap, False, s, fa - payment, recover=True, split=True),)
        return bounds

    def passes(q, s, a, D, h):
        bounds = margins(q, s, a, D, h)
        return bool(bounds and max(bound.lo for bound in bounds) > 0)

    passes.margins = margins
    passes.entropy_slope = entropy_slope
    passes.convex_net = convex_net
    return gamma, passes
