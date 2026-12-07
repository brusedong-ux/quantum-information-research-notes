"""Integer certificate of two supporting bounds on adjacent ordinary negativities.

Allen and Meyer, arXiv:1502.04807, Eqs. (9)--(12), reduce an increasing
objective of two adjacent negativities of a pure three-qubit state, at fixed
T, to n(q,z), n(q,1-z) on the single-excitation boundary. Here
  T^2=4q(1-q), n(q,z)=sqrt(q^2(1-z)^2+T^2 z)-q(1-z).
Of the two q giving the same T one uses q<=1/2: increasing q at fixed T,z
decreases n. Convexity of each ordinary negativity extends a positive linear
bound to every mixed three-qubit marginal and hence to any larger system.
Normalization is ||rho^Gamma||_1-1.
"""
from math import isqrt


GRID = 1 << 24
UNIT = GRID * GRID


def edge_upper(qlo, qhi, zhi):
    """Upper enclosure of UNIT*n on a rectangle, in directed integers."""
    offset = qlo * (GRID - zhi)
    radicand = offset * offset + 4 * qhi * (GRID - qhi) * zhi * GRID
    root = isqrt(radicand)
    return root + (root * root < radicand) - offset


def certify(weight, bound):
    """Inputs and the final inequality use units of 1/1000."""
    todo = [(0, GRID // 2, 0, GRID, 0)]
    leaves = depth = 0
    max_score = 0
    while todo:
        ql, qh, zl, zh, d = todo.pop()
        # sqrt(t^2+y)-t decreases in t>=0, increases in y>=0; 4q(1-q)
        # increases on this half interval. Both complementary z values
        # have their own correct upper endpoint.
        n = edge_upper(ql, qh, zh)
        m = edge_upper(ql, qh, GRID-zl)
        score = weight*n + 1000*m
        if score < bound*UNIT:
            leaves += 1
            depth = max(d, depth)
            max_score = max(max_score, score)
            continue
        if qh-ql >= zh-zl and qh-ql > 1:
            mid = (ql+qh)//2
            todo.extend(((ql,mid,zl,zh,d+1),(mid,qh,zl,zh,d+1)))
        elif zh-zl > 1:
            mid = (zl+zh)//2
            todo.extend(((ql,qh,zl,mid,d+1),(ql,qh,mid,zh,d+1)))
        else:
            raise ArithmeticError((weight, bound, ql, qh, zl, zh))
    print(f"PASS: weight {weight}/1000, strict bound {bound}/1000, "
          f"{leaves} leaves, maximum depth {depth}, "
          f"largest upper {max_score}/{1000*UNIT}")


if __name__ == "__main__":
    certify(1080,1093)
    certify(1120,1121)
