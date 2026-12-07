"""Certified fixed-point CKW bounds for the uniform EOF exponent verifier.

The caller supplies outward-rounded powers and the integer scale 10**18.
In this module f(x) is Wootters' EOF at squared concurrence x. The scalar
proof uses concavity of f, convexity of f(x)**(p-1) and f(x)**p, and
convexity of e**p / f^{-1}(e) (extended by zero). See the analytic
curvature estimates in the accompanying proof. Chords of those functions
are used only for certified evaluations, never differentiated.
"""

from bisect import bisect_left, bisect_right
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from math import isqrt


def ceildiv(n, d):
    return -(-n // d)


class CKWCaps:
    def __init__(self, p, N, hi_power, lo_power):
        if N != 10**18 or not Fraction(111, 40) <= p <= 3:
            raise ValueError("CKWCaps requires scale 10**18 and 111/40 <= p <= 3")
        self.N = N
        self.p = p
        self.bins = 16384
        self.dx = N // self.bins
        near = Context(prec=40)
        up = Context(prec=40, rounding=ROUND_CEILING)
        down = Context(prec=40, rounding=ROUND_FLOOR)
        ln2 = near.ln(Decimal(2))
        ln2_lo, ln2_hi = near.next_minus(ln2), near.next_plus(ln2)

        def entropy_at(z, upper):
            ctx = up if upper else down
            adjacent = near.next_minus if upper else near.next_plus
            terms = []
            for mass in (z, N-z):
                if mass == 0 or mass == N:
                    terms.append(Decimal(0))
                    continue
                # Exact for this scale and all integer masses at default or
                # lower external Decimal precision: use our own context.
                u = near.scaleb(Decimal(mass), -18)
                neglog = adjacent(near.ln(u)).copy_negate()
                terms.append(ctx.multiply(Decimal(mass), neglog))
            out = ctx.divide(ctx.add(*terms), ln2_lo if upper else ln2_hi)
            return int(out.to_integral_value(rounding=ctx.rounding))

        def f_interval(x):
            if x in (0, N):
                return x, x
            rad = (N-x)*N
            floor_root = isqrt(rad)
            ceil_root = floor_root + int(floor_root*floor_root != rad)
            lo = (N-ceil_root)//2
            hi = min(N//2, ceildiv(N-floor_root, 2))
            return max(0, entropy_at(lo, False)), min(N, entropy_at(hi, True))

        # A uniform concurrence grid gives tighter inverses near zero than
        # a uniform squared-concurrence grid.
        self.xs = [i*i*N // (self.bins*self.bins) for i in range(self.bins+1)]
        ranges = [f_interval(x) for x in self.xs]
        self.fs_lo = [v[0] for v in ranges]
        self.fs_hi = [v[1] for v in ranges]
        assert self.fs_lo == sorted(self.fs_lo) and self.fs_hi == sorted(self.fs_hi)
        values = [f_interval(i*self.dx)[1] for i in range(self.bins+1)]
        self.row_values = [hi_power(v, p-1) for v in values]
        self.edge_values = [hi_power(v, p) for v in values]
        self.reverse_values = [0]
        for i in range(1, self.bins+1):
            e = i*self.dx
            xlo = self.squared_lo(e)
            if xlo <= 0:
                raise ArithmeticError("insufficient inverse resolution")
            self.reverse_values.append(ceildiv(hi_power(e, p)*N, xlo))

    def squared_lo(self, e):
        if e <= 0 or e >= self.N:
            return max(0, min(e, self.N))
        i = bisect_right(self.fs_hi, e)-1
        if i == 0:
            return 0
        # For concave f, its preceding secant bounds the slope to the right.
        slope_num = self.fs_hi[i]-self.fs_lo[i-1]
        delta = (e-self.fs_hi[i])*(self.xs[i]-self.xs[i-1]) // slope_num
        return self.xs[i]+delta

    def squared_hi(self, e):
        if e <= 0 or e >= self.N:
            return max(0, min(e, self.N))
        i = bisect_left(self.fs_lo, e)
        delta = ceildiv((e-self.fs_lo[i-1])*(self.xs[i]-self.xs[i-1]),
                        self.fs_lo[i]-self.fs_lo[i-1])
        return self.xs[i-1]+delta

    def _f_lo(self, x):
        i = bisect_right(self.xs, x)-1
        if x == self.xs[i]:
            return self.fs_lo[i]
        delta = ((x-self.xs[i])*(self.fs_lo[i+1]-self.fs_lo[i])
                 // (self.xs[i+1]-self.xs[i]))
        return self.fs_lo[i]+delta

    def _f_hi(self, x):
        i = bisect_right(self.xs, x)-1
        if x == self.xs[i]:
            return self.fs_hi[i]
        if i == 0:
            return self.fs_hi[1]
        delta = ceildiv((x-self.xs[i])*(self.fs_hi[i]-self.fs_lo[i-1]),
                        self.xs[i]-self.xs[i-1])
        return min(self.fs_hi[i+1], self.fs_hi[i]+delta)

    def _chord(self, table, x):
        i, r = divmod(x, self.dx)
        if r == 0:
            return table[i]
        return ceildiv((self.dx-r)*table[i]+r*table[i+1], self.dx)

    def _pack(self, table, budget, cap):
        if cap <= 0 or budget <= 0:
            return 0
        cap = min(cap, budget)
        count, rem = divmod(budget, cap)
        return count*self._chord(table, cap)+self._chord(table, rem)

    def direct(self, v, t):
        """Upper row (p-1)-mass under focal EOF v and edge cap t."""
        return self._pack(self.row_values, self.squared_hi(v), self.squared_hi(t))

    def reverse(self, v, s, t):
        """Reverse matching sum with weights C(e)^2 / C(v)^2."""
        value = self._pack(self.reverse_values, s, min(t, self.N))
        return ceildiv(self.squared_hi(v)*value, self.N)

    def incident(self, v, a0, a1, S):
        """Bound the two adjacent edge groups. The maximum edge is in [a0,a1].

        Each group has squared-concurrence budget X. Let u=min(a1,S,f(X)).
        When the two maxima have sum <= S, their contributions are bounded
        by using caps (u, min(u,max(f(X/2),S-u))). Indeed above f(X/2)
        the packed cost as a function of y is H(z)+H(X-z), z=f^-1(y),
        H(z)=f(z)^p. It is convex by composition of a convex nondecreasing
        function on [X/2,X] with convex z(y). Below that threshold one can
        raise the smaller cap to f(X/2); the convex maximum with fixed sum
        on the remaining interval is at the most unequal allowed caps.
        """
        X = max(0, self.squared_hi(v)-self.squared_lo(a0))
        if not X or not a1 or S <= 0:
            return 0
        ulo = min(a1, S, self._f_lo(X))
        uhi = min(a1, S, self._f_hi(X))
        second = min(uhi, max(self._f_hi(ceildiv(X, 2)), S-ulo))
        return (self._pack(self.edge_values, X, self.squared_hi(uhi)) +
                self._pack(self.edge_values, X, self.squared_hi(second)))
