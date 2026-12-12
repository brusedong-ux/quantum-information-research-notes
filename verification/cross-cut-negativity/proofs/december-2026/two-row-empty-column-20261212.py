"""Rational one-variable check for the zero-Bell tail of two rows."""
from fractions import Fraction as F
from math import isqrt

S = 1 << 36
GAMMA = F("1.094")


def root_lo(x):
    return F(isqrt(x.numerator*S*S // x.denominator), S)


def n_up(b):
    return (root_lo(2+2*b*b) + F(1,S) + b-1)/2


def cover():
    count = depth = 0
    todo = [(F(".44"),F(1),0)]
    while todo:
        a,b,level = todo.pop()
        t = a*(1-a)/(1+a*a)
        z = (root_lo(2*t*(1+t))+t)/(2+t)
        if 2*t*(1-z*z)*max(0,1-F(1,5)/(b*b)) <= F(3,20):
            count += 1
            depth = max(depth,level)
            continue
        if level >= 24:
            raise ValueError((a,b))
        mid = (a+b)/2
        todo.extend(((a,mid,level+1),(mid,b,level+1)))
    print("PASS weak edge:",count,"boxes, depth",depth)


def run():
    assert F(".44")**2 < F(1,5)
    assert 1+F(".44")**2 > 0 and 1-2*F(".44")-F(".44")**2 < 0
    assert (7*GAMMA-2)**2 > 32
    cover()
    for b in (F(".50"),F(".57")):
        q = F(4,5)*(n_up(b)**2/b+n_up(1-b)**2)+F(3,20)*b+F(9,41)
        assert q < F(".997")
    v = F(".43")
    assert GAMMA*v < (root_lo(2+2*v*v)+v-1)/2
    assert n_up(v)**2/v < F(".55")
    for d in (F(".20"),F(".43")):
        q = (n_up(1-d)**2+F(".55")*d+(GAMMA*d)**2
             -F(".075")*GAMMA*d+F(".15")+d*d/4)
        assert q < F(".98")
    assert F(1,3)+2*GAMMA+GAMMA**2+F(5,6) < 5
    print("PASS four endpoints and near-Bell constants")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
