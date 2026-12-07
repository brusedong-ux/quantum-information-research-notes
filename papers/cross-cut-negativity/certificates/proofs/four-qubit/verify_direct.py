"""Independent integer enclosure using the two actual adjacent Bell parameters.

Run with Python 3. This covers the compact interval 0.44 <= b <= 0.94.
Appendix A of MS7-Negativity.tex proves the physical inputs and treats
the analytic regions outside this interval.
"""
from math import isqrt


S = 1 << 40


def ceildiv(a, b):
    return -(-a // b)


def hi(a, b):
    return ceildiv(a*b, S)


def lo(a, b):
    return a*b // S


def sqrt_lo(a):
    return isqrt(max(a, 0)*S)


def sqrt_hi(a):
    return sqrt_lo(a)+1


def local_u(x):
    return ceildiv(sqrt_hi(2*S+2*hi(x,x))+x-S, 2)


def local_v(x, e):
    return ceildiv(x+e+sqrt_hi(hi(x-e,x-e)+4*hi(e,e)),2)


def gap(box, four):
    (b,B),(d,D),(e,E),(x,X),(y,Y) = box
    # Upper-case variables enclose maxima, lower-case variables minima.
    E = min(E, ceildiv(S-b,2))
    B = min(B,S-2*e)
    D = min(B,D)
    # x and y are adjacent to the largest edge; order x >= y.
    ellipse = ceildiv(sqrt_hi(3*S-3*lo(b,b))-b,2)
    X = min(X,B,max(0,ellipse))
    Y = min(Y,X)
    if b>B or d>D or e>E or x>X or y>Y or y>X:
        return None
    mu = lo(b,d)*S // (2*hi(S-2*e,S-2*e))
    if mu > S//2:
        return None
    tail = max(0, 2*sqrt_hi(hi(hi(E,S-E),S-lo(mu,mu)))-lo(S-2*E,mu))
    gamma = ceildiv(2*S+4*sqrt_hi(2*S),7)
    tail = min(tail,hi(gamma,S-b))
    edge_caps = (min(local_u(B),local_v(B,E)),min(local_u(D),local_v(D,E)),
                 min(tail,local_u(X)),min(tail,local_u(Y)))
    total = sum(hi(c,c) for c in edge_caps)

    a = min(S,b*S//(S-2*e))
    h = min(S,d*S//(S-2*e))
    z = max(0,sqrt_lo(lo(S-E,lo(S+a,S+h)))-sqrt_hi(hi(E,hi(S-a,S-h))))
    T = max(S, 2*(b+d)-S, lo(z,z)-S)
    if four and 5*(b+d+x+y)>=8*S:
        T = max(T,3*(b+d+x+y)//2-S)
    q = (T-S)//2
    return total-S-lo(q,q)


def certify(four):
    b_hi = ceildiv(94*S,100)
    start = ((44*S//100,b_hi),(0,b_hi),(0,ceildiv(28*S,100)),
             (0,S//2),(0,S//2 if four else 0))
    stack = [(start,0)]
    leaves = excluded = depth_max = 0
    worst = -10*S
    while stack:
        box,depth = stack.pop()
        g = gap(box,four)
        if g is None or g<0:
            leaves += 1
            depth_max = max(depth_max,depth)
            if g is None:
                excluded += 1
            else:
                worst = max(worst,g)
            continue
        if depth >= 120:
            raise ArithmeticError((box,g))
        widths = [(r-l)*w for (l,r),w in zip(box,(2,2,4,1,1))]
        j = widths.index(max(widths))
        l,r = box[j]
        m = (l+r)//2
        if not l<m<r:
            raise ArithmeticError('no progress')
        for interval in ((l,m),(m,r)):
            stack.append((box[:j]+(interval,)+box[j+1:],depth+1))
    print(f'four={four}, leaves={leaves}, excluded={excluded}, depth={depth_max}, '
          f'maximum retained gap upper bound={worst}/{S}',flush=True)


if __name__ == '__main__':
    certify(False)
    certify(True)
