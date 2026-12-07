"""Integer enclosure of zeta >= (42/25) n^3 on 1/4 <= n <= 1/3.

The ordinary manuscript's local-witness estimates give w>=max(b,n/2),
C>=n, and C >= [(1+b)-sqrt((1+b)^2-4n(n+1-b))]/2.  Here b is the actual
nonnegative Bell score, C the concurrence and zeta=w W(C).  We use the
equivalent rationalized quadratic root; it increases with n and decreases
with b on the physically admissible domain. No filter-imbalance bound is needed.
"""

from verify_bell_cost_power import S, ceil_div, sqrt_up, entropy


def verify():
    third = ceil_div(S, 3)
    todo = [(S // 4, third, 0, third)]
    leaves = 0
    while todo:
        nl, nh, bl, bh = todo.pop()
        b = min(bh, nh)  # b<=n
        if b < bl:
            leaves += 1
            continue
        numerator = 2 * nl * (nl + S - b)
        discriminant = (S + b)**2 - 2 * numerator
        if discriminant < 0:
            leaves += 1
            continue
        c = max(nl, numerator // (S + b + sqrt_up(discriminant)))
        w2 = max(2 * bl, nl)
        # q(c)=(1-sqrt(1-c^2))/2, and h_2(q) increases up to 1/2.
        q = (S - sqrt_up(S*S - c*c)) // 2
        W = entropy(q)[0]
        if 25 * w2 * W * S >= 84 * nh**3:
            leaves += 1
            continue
        if max(nh - nl, bh - bl) <= 1:
            raise ArithmeticError((nl, nh, bl, bh))
        if nh - nl >= bh - bl:
            m = (nh + nl) // 2
            todo.extend(((nl, m, bl, bh), (m, nh, bl, bh)))
        else:
            m = (bh + bl) // 2
            todo.extend(((nl, nh, bl, m), (nl, nh, m, bh)))
    print(f"PASS: zeta >= (42/25) n^3 on [1/4,1/3], {leaves} exact leaves")


if __name__ == "__main__":
    verify()
