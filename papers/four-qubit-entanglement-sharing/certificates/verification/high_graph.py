"""Uniform, exponent-free three/four-edge test on the high-purity spectral cube.

All numbers within the main bound are scaled integers with outward rounding.
The box parameters are purity gamma and the ratios p=lambda2/(1-lambda1),
j=lambda4/(lambda3+lambda4). The vanishing factors D and 1-p are cancelled
symbolically before interval evaluation.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import isqrt

S = 1 << 44


def ceil_div(n, d):
    return -((-n)//d)


def down(a, b):
    return a*b//S


def up(a, b):
    return ceil_div(a*b, S)


def lo_div(a, b):
    return a*S//b


def hi_div(a, b):
    return ceil_div(a*S, b)


def sqrt_lo(x):
    return isqrt(x*S)


def sqrt_hi(x):
    return isqrt(x*S)+1


@lru_cache(None)
def purity_data(gamma):
    z = Fraction(gamma, S)
    n = 16+10*z-2*z*z+3*z**3
    d = z*n/(2*(2+z*z)**2)
    # (1-1/R^2)/D after cancelling gamma. R=U/D.
    m = 3*(2+z*z)**2*(2+2*z-z*z)*(32+26*z+2*z*z+3*z**3)/(8*(2+z)**4*n)
    return d.numerator*S//d.denominator, ceil_div(d.numerator*S,d.denominator), m.numerator*S//m.denominator


def check_box(box):
    (gl,gh),(pl,ph),(jl,jh) = box
    dl,_,_ = purity_data(gl)
    _,dh,m = purity_data(gh)
    if dl>S:
        return "outside"
    dh=min(S,dh)
    wl,wh=S-ph,S-pl
    if ph<down(wl,S-jh):
        return "unordered"
    jlprod=down(jl,S-jl)
    jhprod=up(jh,S-jh)
    a_lo=max(4*S//3,S+down(pl,pl)+down(down(wl,wl),S-2*jhprod))
    a_hi=min(2*S,S+up(ph,ph)+up(up(wh,wh),S-2*jlprod))
    v_lo=2*S+sqrt_lo(max(0,4*S-2*up(a_hi,dh)))
    v_hi=2*S+sqrt_hi(4*S-2*down(a_lo,dl))
    tl=lo_div(dl,v_hi)
    th=min(S//2,hi_div(dh,v_lo))
    # tau(1-tau) increases up to 1/2.
    sqrt_upper=sqrt_hi(up(up(up(th,S-th),ph),jhprod))
    sqrt_lower=sqrt_lo(down(down(down(tl,S-tl),pl),jlprod))
    h_lo=max(0,lo_div(4*(S-up(th,wh)-2*sqrt_upper),v_hi))
    h_hi=hi_div(4*(S-down(tl,wl)-2*sqrt_lower),v_lo)
    if S-down(wl,h_lo)<=S//2:
        return "small largest edge"
    e_lo=max(S//2,S-up(wh,h_hi))
    # Use the rational upper bound 1151/100 for 60-28*sqrt(3).
    b=hi_div(ceil_div(1151*up(ph,S-jl),100),down(v_lo,v_lo))
    if wl>0:
        b=min(b,ceil_div(9*S*S,50*wl))
    if tl>0:
        num=6*sqrt_hi(up(up(S-tl,ph),jhprod))
        b=min(b,hi_div(num,down(down(v_lo,v_lo),sqrt_lo(tl))))

    lhs=4*down(down(m,e_lo),h_lo+down(dl,b))
    rhs=up(b,2*S+up(up(dh,wh),b))
    if lhs>rhs:
        return "strict comparison"
    return None


def main():
    k_bound=Fraction(1151,100)
    assert 0<60-k_bound and (60-k_bound)**2 < 28**2*3
    todo=[(((0,S//2),(S//3,S),(0,S//2)),0)]
    counts=Counter()
    deepest=0
    while todo:
        box,depth=todo.pop()
        reason=check_box(box)
        deepest=max(depth,deepest)
        if reason:
            counts[reason]+=1
            continue
        if depth>=45:
            raise ArithmeticError(("unresolved",[(x/S,y/S) for x,y in box]))
        axis=max(range(3), key=lambda i:(box[i][1]-box[i][0]) * (2 if i!=1 else 1))
        a,b=box[axis]; mid=(a+b)//2
        for part in ((a,mid),(mid,b)):
            todo.append((box[:axis]+(part,)+box[axis+1:],depth+1))
    print("PASS",dict(counts),"terminal boxes",sum(counts.values()),"depth",deepest)


if __name__=="__main__":
    main()
