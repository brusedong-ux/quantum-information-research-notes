"""Independent exact integer replay of the four-qubit pure-state cone.

Uses a different grid and split priorities from check_pure_lift.mjs.
Box coordinates are clipped Bell scores B,D, the complementary error e,
and the two remaining clipped Bell scores P,R in descending order.
"""
from math import isqrt

S = 1 << 24


def divup(a, b):
    return -(-a // b)


def mullo(a, b):
    return a*b // S


def mulhi(a, b):
    return divup(a*b, S)


def rootlo(v):
    return isqrt(S*v)


def roothi(v):
    return rootlo(v) + 1


def cap_u(b):
    return divup(roothi(2*S + 2*mulhi(b, b))+b-S, 2)


def cap_v(b, e):
    return divup(b + e + roothi(mulhi(b-e, b-e)+4*mulhi(e,e)), 2)


GAMMA = divup(2*S + 4*roothi(2*S), 7)


def cone_gap(first, second, cross1, cross2, cost):
    extra = max(0, ((cost+S)//2 - first-second)//4)
    assert min(first,second,cross1,cross2)>=0 and max(first,second)<=S
    return (cross1**2 + cross2**2
            - 2*(S-first+extra)*(S-second+extra))


def check_box(box):
    (b,B),(d,D),(e,E),(p,P),(r,R) = box
    E = min(E, divup(S-b,2))
    B = min(B, S-2*e)
    D = min(D,B)
    ellipse = max(0, divup(roothi(3*S-3*mullo(b,b))-b,2))
    P = min(P,B,ellipse)
    R = min(R,P)
    p = max(p,r)
    tightened = ((b,B),(d,D),(e,E),(p,P),(r,R))
    if any(lo>hi for lo,hi in tightened):
        return None, None

    l1,l2 = (b*S//(S-2*e),d*S//(S-2*e))
    assert max(l1,l2)<=S
    mu = mullo(l1,l2)//2
    k = max(0,2*roothi(mulhi(mulhi(E,S-E), S-mullo(mu,mu)))-mullo(S-2*E,mu))
    cap = min(k, mulhi(GAMMA,S-b))
    n = (min(cap_u(B),cap_v(B,E)),min(cap_u(D),cap_v(D,E)),
         min(cap,cap_u(P)),min(cap,cap_u(R)))
    first = rootlo(mullo(mullo(S-E,S+l1),S+l2))
    second = roothi(mulhi(mulhi(E,S-l1),S-l2))
    zz = max(0,first-second)
    cost = max(b,2*(b+d)-S,mullo(zz,zz)-S)
    # A zero lower score gives only F >= 1/4, including boxes crossing zero.
    f2lo = sum(S+v if v>0 else S//2 for v in (b,d,p,r))
    if 5*f2lo >= 28*S:
        cost = max(cost,3*f2lo//2-7*S)
    gap1 = cone_gap(n[0],n[1],n[2],n[3],cost)
    gap2 = cone_gap(n[2],n[3],n[0],n[1],cost)
    return tightened,max(gap1,gap2)


def main():
    stack = [(((11*S//25,divup(19*S,20)),(0,divup(19*S,20)),
              (0,divup(7*S,25)),(0,S//2),(0,S//2)),0)]
    leaves = excluded = deepest = 0
    while stack:
        box, depth = stack.pop()
        box,gap = check_box(box)
        if box is None:
            excluded += 1
        elif gap <= 0:
            leaves += 1
            deepest = max(deepest,depth)
        else:
            widths = [(hi-lo)*w for (lo,hi),w in zip(box,(5,4,7,2,2))]
            j = widths.index(max(widths))
            lo,hi = box[j]
            mid = (lo+hi)//2
            assert lo<mid<hi and depth<110, (box, gap)
            for half in ((lo,mid),(mid,hi)):
                stack.append((box[:j]+(half,)+box[j+1:],depth+1))
    print(f"integer replay: Q={S}, accepted={leaves}, excluded={excluded}, max depth={deepest}")


if __name__ == "__main__":
    main()
