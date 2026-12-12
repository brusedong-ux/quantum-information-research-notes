"""Outward integer certificate for one-endpoint entropy loss with concurrence."""
from fractions import Fraction as Q

S = 1 << 42


def target_hi(a, b):
    # Upper bound for .46 + .38/(.2+n) + (.02+.33*n)*(1-n)^3.
    return ((46*S+99)//100 + (19*S*S)//(10*S+50*a) + 1
            + (2*S+33*b)*(S-a)**3//(100*S**3) + 1)


def passes(n, w):
    a, b = n
    x, y = w
    if a > y or b == 0:
        return True
    # k0 increases in n and decreases in w, and psi decreases in both.
    assert b > 0
    psi = 2*S*(b+S-y)//(2*b+S-y)
    k_hi = 1+2*b*(b+S-x)//(2*b+S-x)
    left = max(0, (x*x-k_hi*k_hi)//S)
    right = x*x//S
    rhs = target_hi(a, b)
    total, power, h = 0, S, 0
    for j in range(257):
        h = h*right//S + power
        total += h//((j+1)*(2*j+1))
        power = power*left//S
        if j in (2, 5, 10, 20, 40, 80, 160, 256):
            # psi^2 * [mean(G)/1.3863 - 1/8] >= target.
            if psi**2*(80000*total-13863*S) >= 8*13863*rhs*S**2:
                return True
    return False


def verify():
    if not __debug__:
        raise RuntimeError("Python assertions must be enabled")
    t = Q(1,3)
    assert 2*(sum(t**(2*j+1)/(2*j+1) for j in range(8))
              + t**17/(17*(1-t*t))) < Q(13863,20000)
    assert Q(".92") - Q(".24")*Q(4,27) - Q("5.94")/16 > 0
    stack = [(((0,S),(0,S)),0)]
    count = depth = 0
    while stack:
        box, level = stack.pop()
        if passes(*box):
            count += 1
            depth = max(depth,level)
            continue
        axis = max(range(2), key=lambda i: box[i][1]-box[i][0])
        lo, hi = box[axis]
        mid = (lo+hi)//2
        if not lo < mid < hi:
            raise ArithmeticError(box)
        for part in ((lo,mid),(mid,hi)):
            stack.append((box[:axis]+(part,)+box[axis+1:],level+1))
    print("PASS leaf Holevo with concurrence, closed boxes",count,"depth",depth)


if __name__ == "__main__":
    verify()
