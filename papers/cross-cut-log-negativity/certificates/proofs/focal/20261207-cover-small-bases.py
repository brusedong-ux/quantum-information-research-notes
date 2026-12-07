"""Two-variable weakest-edge deletion certificate for m=3,4 and m>=5.

Reuses only the integer leaf primitives for covariance and logarithms from
the independent universal square verifier. Does not use its decision tree.
"""
import importlib.util
from math import isqrt
from pathlib import Path

source = Path(__file__).with_name("20261207-square-independent.py")
spec = importlib.util.spec_from_file_location("focal_deletion_primitives", source)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
U = base.U


def classify(m, wl, wh, xl, xh):
    # m=5 denotes *any* m>=5. Then CKW still gives m_actual<=1/x^2.
    if m * xl * xl > U * U:
        return "CKW"
    kl = (wl + xl) * U * U // (U * U + wl * xl)
    t = xl * kl // U
    v = isqrt(t * U)
    u = isqrt(xl * (U * U + wh * xl) // (xl + wh))
    # theta=w(1+v)/(k+v); (1+v)/(k+v) decreases with each of k,v.
    # Under a strict violation s=sum(t)/sum(v)>1/sqrt(m_actual).
    lhs, rhs = wh * (U + v), U * (kl + v)
    direct = m * lhs * lhs <= rhs * rhs if m < 5 else U * lhs <= xl * rhs
    if direct:
        return "first_branch"
    # Nonnegative equal weights on m sites. Optimize the two lower affine
    # branches after division by sqrt(1+s^2). The ascending branch ends at
    # their crossing; the other peaks at s=v/U.
    sn, sd = U-u, U-v
    if sn*U <= v*sd:
        sn, sd = v, U
    lower_numerator = min(sd*U + sn*v, sn*U + sd*u)
    if m * lower_numerator**2 > (m+1) * (sd*sd+sn*sn) * U*U:
        return "equal_weights"
    zl = base.z_lower(wl, xl)
    remaining = base.root_hi(U * U - zl * zl)
    # A strict certificate also excludes equality for a multi-active star.
    if base.ratio_hi(wh, xh)**2 + base.ratio_hi(wh, remaining)**2 < U * U:
        return "measurement"
    return None


def verify(m):
    xmax = base.root_hi(base.ceil_div(U * U, m))
    stack = [(U // 64, U, U // 10, xmax)]
    counts = {}
    while stack:
        wl, wh, xl, xh = stack.pop()
        result = classify(m, wl, wh, xl, xh)
        if result:
            counts[result] = counts.get(result, 0) + 1
            continue
        if max(wh-wl, xh-xl) <= 1:
            raise ArithmeticError((m,wl/U,wh/U,xl/U,xh/U))
        if wh-wl >= 2*(xh-xl):
            mid = (wl+wh)//2
            stack.extend(((wl,mid,xl,xh),(mid,wh,xl,xh)))
        else:
            mid = (xl+xh)//2
            stack.extend(((wl,wh,xl,mid),(wl,wh,mid,xh)))
        if sum(counts.values()) > 500000:
            raise RuntimeError("certification cap")
    print(m, counts, "leaves", sum(counts.values()))


if __name__ == "__main__":
    for count in (3,4,5):
        verify(count)
