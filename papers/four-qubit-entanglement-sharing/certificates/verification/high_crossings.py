"""Enclose high-purity switching purities using exact rational arithmetic."""
from fractions import Fraction as F


def purity(g):
    return F(1, 4) + (1-g)*(6-2*g-g*g)/(2*(2+g*g)**2)


def ratio(g):
    return 4*(2+g)**2/(16+10*g-2*g*g+3*g**3)


def enclose(alpha):
    q = alpha/2
    m, n = q.numerator, q.denominator
    target = 2**(m-n)
    lo, hi = F(0), F(1, 2)
    assert q > 1 and ratio(lo)**m < target < ratio(hi)**m
    for _ in range(100):
        mid = (lo+hi)/2
        if ratio(mid)**m < target:
            lo = mid
        else:
            hi = mid
    low, high = purity(hi), purity(lo)
    assert F(1,2) < low < high < 1 and high-low < F(1,10**28)
    return low, high


def main():
    for value in ("2.01","2.05","2.10","2.20","2.25","2.30","2.40","2.49","2.50","2.60"):
        lo, hi = enclose(F(value))
        scale = 10**12
        left = lo.numerator*scale//lo.denominator
        assert hi.numerator*scale//hi.denominator == left
        print(f"{value}:  0.{left:012d} < P_c < 0.{left+1:012d}")


if __name__ == "__main__":
    main()
