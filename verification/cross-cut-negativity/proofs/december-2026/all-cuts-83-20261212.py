"""Outward integer intervals for the 8/3-power envelope. Python 3.10+."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from lower4_verify import (SCALE as S, Interval as I, const as C,
                           log_series, INV_LOG_2, minimum, maximum)

P = C(F(8,3))
C0 = C("1.443")
CAP = C(".34")
HALF = C(".5")
KN = C("3.412")
KB = C("3.231")
RATE = C(".728")
EA = C(".0166")
EF = C(".045")
EN = C(".0484")
RATES = [(C(".30"), C(".76")), (C(".25"), C(".81")), (C(".20"), C(".86"))]

def cube_root(t):
    assert t >= 0
    if t == 0:
        return 0
    x = 1 << ((t.bit_length()+2)//3)
    while x**3 > t:
        x = (2*x+t//(x*x))//3
    assert x**3 <= t < (x+1)**3
    return x

@lru_cache(100000)
def two_thirds(x):
    assert x.lo >= 0
    return I(cube_root(x.lo**2*S),cube_root(x.hi**2*S)+1)

@lru_cache(None)
def resource(q):
    u = 1-q
    beta = INV_LOG_2*HALF*log_series(u*HALF,32)
    ell = (1-u*beta).nonnegative()
    power = I(cube_root(q.lo**8//S**5),cube_root(q.hi**8//S**5)+1)
    return u,beta,ell,power

def holder(R,A,E):
    assert A.lo >= 0 and E.hi >= 0
    t = R.lo-E.hi
    return t > 0 and t**8*S**5 > A.hi**8*R.lo**5

def discrete(R,A,E,v,D):
    """The largest Bell score need not be the largest negativity."""
    if R.lo <= E.hi:
        return False
    a = 1-v
    m = a+v**2/(8-4*v)
    cap = minimum(m,maximum(a,C(".2")))
    cap2 = minimum(cap,maximum(C("1.094")*v,A+D-a))
    y = I(R.lo,R.lo)
    z,f = two_thirds(cap2),two_thirds(cap)
    bound = z*y+(f-z)*two_thirds(m)*m**2
    return ((y-E)**2-A**2*bound).lo > 0

def entropy_rate(v,strong):
    if not strong:
        return RATE
    H = 1-C(".38")*v
    for cutoff,rate in RATES:
        if v.lo >= cutoff.hi:
            H = minimum(H,rate)
            break
    return H

def check(q,r,t,strong,normal):
    u,beta,ell,Q = resource(q)
    if normal:
        x,y = r,t
        D,v = x*u,y*u
        if (x+y).hi < S or v.lo > CAP.hi or D.lo > 5*S:
            return "domain"
        v = minimum(v,CAP)
    else:
        D,v = r,t
        if (D+v).hi < u.lo:
            return "domain"
        x,y = D/u,v/u
    h = minimum(D,v,CAP)
    # sum d_i^2 <= min{hD, .34^2 + (D-.34)^2}
    prod = h*D
    if D.hi > CAP.lo:
        diff = D-CAP
        prod = minimum(prod,CAP**2+diff*diff)
    H = entropy_rate(v,strong)
    B = ell+C0*D-C(".24")*prod
    Rb = Q+P*D-KB*prod
    gap = Q-H*ell+(P-H*C0)*D-(KB-H*C(".24"))*prod
    if gap.lo > 0:
        return "entropy"
    bc = C0-C(".24")*h
    deficit = (C(".38") if strong else C(".272"))*y
    if (deficit*ell+beta-(1+q+q**2)+(P-KB*h-H*bc)*x).lo > 0:
        return "normalized entropy"
    A = q+HALF*D
    X = D+v
    w = (x+y-1).nonnegative()
    if strong:
        excess_u = EN*y+EA*w+EF*(C0*(x+y)-beta)
        excess = EN*v+EA*(X-u)+EF*(ell-1+C0*X)
    else:
        excess = EA*A+EF*(ell+C0*D)
        excess_u = excess/u
    if normal:
        z = minimum(x,y)
        if u.lo > 0:
            z = minimum(z,CAP/u)
    else:
        z = h/u
    if (P*HALF*(1+C(F(2,3))*q+beta-bc*x-excess_u)
            -KN*z-C(F(5,9))*x*(C(F(1,3))+C(F(2,3))*A)).lo > 0:
        return "linear"
    E = HALF*D*(B+excess)
    R = Q+P*D-KN*prod
    if holder(R,A,E):
        return "k"
    delta = I(0,(-gap/(4*H-1)).hi)
    Rsharp = maximum(R,Rb-delta)
    if holder(Rsharp,A,E):
        return "k refined"
    if discrete(Rsharp,A,E,v,D):
        return "discrete"
    if not strong:
        return None
    A0 = HALF*(X-u).nonnegative()
    B0 = B-1+(C0-C(".24")*v)*v
    E0 = HALF*X*(B0+EA*A0+EF*(ell-1+C0*X))
    Rb0 = Rb-1+(P-KB*v)*v
    # Once X>=1/2, all of the Bell correction is paid for inside E0.
    if X.lo >= S//2 and holder(Rb0,A0,E0):
        return "k+1 joint"
    R0 = R-1+(P-KN*v)*v
    if holder(R0,A0,E0):
        return "k+1"
    b = bc*x+(C0-C(".24")*v)*y-beta
    if b.hi < 0:
        return "domain"
    wu = I(w.lo*S//u.hi,w.lo*S//u.hi)
    rr = P*wu+C(F(20,9))-C(F(5,9))*u-KN*(z*x+y**2)
    eb = HALF*(x+y)*(b.nonnegative()+EA*HALF*w+EF*(C0*(x+y)-beta))
    val = rr.lo-eb.hi
    if val > 0 and val**8*S**7 > (w*HALF).hi**8*rr.lo**5*u.hi**2:
        return "k+1 normalized"
    return None

def run(start=0,end=128):
    assert 0 <= start < end <= 128
    assert (P-KB*CAP-(C0-C(".24")*CAP)).lo > C(".206").hi
    assert (P-C0-C(".38")-(KB-C(".24")-C(".38")*C0)*CAP
            -C(".38")*C(".24")*CAP**2).lo > 0
    assert (C("4.16")*C(".0108")).hi <= EF.lo
    for j in range(4096):
        q = I(j*S//4096,(j+1)*S//4096)
        u,beta,ell,Q = resource(q)
        assert (1+Q-RATE*(1+ell)).lo > 0
    assert resource(C(".8984375"))[-1].lo > RATE.hi
    counts,depth = Counter(),0
    for j in range(start,end):
        q = I(j*S//128,(j+1)*S//128)
        normal = j >= 115
        if normal:
            stack = [(q,I(0,12*S),I(0,11*S),True,0)]
        else:
            stack = [(q,I(0,5*S),I(0,CAP.hi),True,0),
                     (q,I(0,5*S),I(CAP.lo,S),False,0)]
        while stack:
            q,r,t,strong,k = stack.pop()
            label = check(q,r,t,strong,normal)
            if label:
                depth = max(k,depth)
                counts[label] += 1
                continue
            box = [q,r,t]
            if k > 66:
                raise ArithmeticError((j,strong,[(a.lo/S,a.hi/S) for a in box]))
            l = max(range(3),key=lambda i:(box[i].hi-box[i].lo)*(3 if i==0 else 1))
            a,b = box[l].lo,box[l].hi
            mid = (a+b)//2
            assert a < mid < b
            for half in (I(a,mid),I(mid,b)):
                box[l] = half
                stack.append((*box,strong,k+1))
    print("PASS all cuts 8/3",start,end,sum(counts.values()),"depth",depth,counts)

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    import sys
    run(*map(int,sys.argv[1:]))
