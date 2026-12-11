"""Full-domain scalar cover for the joint projection estimate at p=7/2."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from lower4_verify import (Interval, SCALE, const, ONE, ZERO, minimum, maximum,
                           log_series, INV_LOG_2, ADJACENT, ENTROPY_SLOPE)
from two_strong_heads_verify import eof_down

p = const(F(7, 2))
c2 = const(F(35, 8))
half = const(F(1, 2))
c = ENTROPY_SLOPE
weak = const("0.708")


def root(x):
    assert x.lo >= 0
    a, b = isqrt(SCALE*x.lo), isqrt(SCALE*x.hi)
    return Interval(a, b + int(b*b < SCALE*x.hi))


def divided(x, degree):
    """(1-x^(degree/2))/(1-x) with the continuous value at x=1."""
    v = root(x)
    total = ONE
    for _ in range(degree-1):
        total = ONE + v*total
    return total/(1+v)


@lru_cache(None)
def branch(q):
    u = 1-q
    beta = INV_LOG_2 * half * log_series(half*u, 24)
    ell = (1-u*beta).nonnegative()
    Q = divided(q, 7)
    theta = (1+q**3*root(q))/(1+ell)
    z0 = ((Q-beta)/(1+ell)).nonnegative()
    h0 = (1-minimum(theta, ONE)).nonnegative()
    k0 = ADJACENT*half*(1+h0/(8-7*h0))
    gap = divided(theta,7)-3*(k0*h0)**2-c
    assert (theta-k0*h0).lo>0 and (theta-weak**2).lo>0 and gap.lo>0
    xmax = minimum(2*(Q-beta)/theta**3,(Q-beta)/gap)
    return u,beta,ell,Q,z0,xmax


def safe(q,x,y):
    u,beta,ell,Q,z0,xmax=branch(q)
    if x.lo>xmax.hi:
        return True
    a=1-u*y
    w=x+y-1
    if a.hi<0 or w.hi<0:
        return True
    a=a.nonnegative()
    w=w.nonnegative()
    z=minimum(z0,x,y)
    h=u*z
    if h.hi>=SCALE:
        return False
    m1=z/(8-7*h)
    m=1+u*m1
    K=ADJACENT*m*half
    loss=divided(1-h,7)-3*(K*h)**2
    D=u*x
    B=ell+c*D
    e=m*D*half
    # Directional scores in the failed state are charged to actual residual EOF.
    qe=q+e
    if (loss-p*m*half*(qe**2*root(qe)+root(a)*B)).lo>0:
        return True
    # gamma(a)=max(a,0.708 sqrt(a)), B=1+u(cx-beta).
    # When a>=0.708² the resource-normalized version avoids subtracting ones.
    if a.lo>= (weak**2).hi:
        if (loss*x-Q+y-(c*x-beta)*a).lo>0:
            return True
    else:
        gamma=maximum(a,weak*root(a))
        if (q**3*root(q)+loss*D-gamma*B).lo>0:
            return True
    Ba=c*(x+y)-beta
    if Ba.hi<0:
        return True
    Ba=Ba.nonnegative()
    Ka=ADJACENT*half*(1+u*y/(1+7*a))
    rr=w+half
    qmd=q+m*D
    # Keep the largest residual edge separate before applying the score estimate.
    sep=(-c2*z-3*K**2*u*z**2 + p*divided(q,5)
         -p*m1*q**2*root(q)-c2*m**2*x*qmd*root(qmd)
         -p*m*half*(3*Ka*u*y**2+root(u*rr)*Ba))
    if sep.lo>0:
        return True
    # Taylor on the selected matching; all omitted edges in RR are <=u*rr.
    wu=Interval(w.lo*SCALE//u.hi,w.lo*SCALE//u.hi)
    amin=minimum(a,q)
    margin=(p*a**2*root(a)*wu+c2*(a*root(a)*x*y+
            amin*root(amin)*(y-1)*(y-1))-3*K**2*u*x*z**2)
    # At a the incident 7/2 moment costs <=3 Ka² (1-a)^3.
    if (margin-3*Ka**2*u*y**3-30*root(u)*rr*root(rr)*Ba).lo>0:
        return True
    # Same entropy cap as for R, with gamma bounded by max(b,0.708 sqrt b).
    if u.lo>0:
        b=minimum(a,u*rr)
        gamma=maximum(b,weak*root(b))
        if (margin-3*Ka**2*u*y**3-gamma*Ba/u).lo>0:
            return True
        ball=minimum(a,maximum(Ka*u*y,u*rr))
        gamma_all=maximum(ball,weak*root(ball))
        tail3=c*x-beta+y*(1+a+a**2)
        if tail3.hi<0 or (margin-gamma_all*tail3/u).lo>0:
            return True
    return False


def verify():
    # W(n)>=n^(3/2) for n>=1/2. The last percent is handled analytically.
    pending=[(SCALE//2,(99*SCALE+99)//100)]
    local=0
    while pending:
        left,right=pending.pop()
        if (eof_down(left)**2)*SCALE >= right**3:
            local+=1
            continue
        mid=(left+right)//2
        assert left<mid<right
        pending.extend(((left,mid),(mid,right)))
    assert INV_LOG_2.hi*1000 < 1446*SCALE
    assert 2*99**2>100**2 and F(7,8)**7>F(708,1000)**4
    completed=visits=maxdepth=0
    for i in range(256):
        q=Interval(i*SCALE//256,(i+1)*SCALE//256)
        xmax=branch(q)[-1].hi
        todo=[((q,Interval(0,xmax),Interval(0,8*SCALE)),0)]
        while todo:
            box,d=todo.pop()
            visits+=1
            if safe(*box):
                completed+=1
                maxdepth=max(maxdepth,d)
                continue
            if d>=75:
                raise ArithmeticError(tuple((v.lo/SCALE,v.hi/SCALE) for v in box))
            coord=max(range(3),key=lambda j:(box[j].hi-box[j].lo)*(6 if j==0 else 1))
            b=box[coord]
            mid=(b.lo+b.hi)//2
            for piece in (Interval(b.lo,mid),Interval(mid,b.hi)):
                updated=list(box)
                updated[coord]=piece
                todo.append((tuple(updated),d+1))
    print(f"PASS: {local} local entropy intervals, {completed} branch leaves, {visits} visits, maximum depth {maxdepth}.")


if __name__=="__main__":
    verify()
