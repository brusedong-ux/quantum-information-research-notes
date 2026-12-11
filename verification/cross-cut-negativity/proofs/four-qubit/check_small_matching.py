"""Exact four-qubit middle-branch check when both matching sums are <=6/5.

Ordered edges (a,b,x,z): a is the largest, b its opposite, x>=z adjacent.
The proof note treats a <= 1/2 and a >= 7/10 analytically.
"""
from math import isqrt


S = 1 << 40


def ceildiv(x, y):
    return -(-x // y)


def ceil_sqrt(x):
    return isqrt(x) + 1


def f_lower(n):
    return max(S // 4, isqrt(2*n*(S+n)) - n)


def bell_lower(n):
    return max(0, 2*f_lower(n) - S)


def adjacent_cap(n):
    beta = bell_lower(n)
    gamma = ceildiv(2*S + 4*ceil_sqrt(2*S*S), 7)
    linear = ceildiv(gamma*(S-beta), S)
    if beta == 0:
        return linear
    other = max(0, ceildiv(ceil_sqrt(3*(S*S-beta*beta))-beta, 2))
    return min(linear, ceildiv(ceil_sqrt(2*(S*S+other*other))+other-S, 2))


def tighten(box):
    (a,A),(b,B),(x,X),(z,Z) = box
    budget = ceildiv(6*S,5)
    B = min(B, A, budget-a)
    X = min(X, A, budget-z, adjacent_cap(a))
    Z = min(Z, X, budget-x)
    a = max(a,b,x,z)
    x = max(x,z)
    new = ((a,A),(b,B),(x,X),(z,Z))
    return new if all(lo<=hi for lo,hi in new) else None


def excess(box):
    low = [v[0] for v in box]
    high = [v[1] for v in box]
    s = max(low[0]+low[1], low[2]+low[3])
    q = max(0, s-S)
    f = sum(map(f_lower, low))
    if 5*f >= 14*S:
        q = max(q, (3*f-8*S)//2)
    return sum(v*v for v in high) - S*S - q*q


def certify():
    cap = ceildiv(7*S,10)
    stack = [(((S//2,cap),(0,cap),(0,cap),(0,cap)),0)]
    accepted = excluded = top_depth = 0
    while stack:
        box,depth = stack.pop()
        box = tighten(box)
        if box is None:
            excluded += 1
            continue
        top_depth = max(depth,top_depth)
        if excess(box) <= 0:
            accepted += 1
            continue
        if depth>=120:
            raise AssertionError(("unresolved", [(a/S,b/S) for a,b in box],excess(box)/S**2))
        j=max(range(4),key=lambda i:box[i][1]-box[i][0])
        l,r=box[j]
        mid=(l+r)//2
        assert l<mid<r
        for interval in ((l,mid),(mid,r)):
            stack.append((box[:j]+(interval,)+box[j+1:],depth+1))
    print(f"certified {accepted} leaves, {excluded} infeasible boxes, maximum depth {top_depth}")


if __name__=="__main__":
    certify()
