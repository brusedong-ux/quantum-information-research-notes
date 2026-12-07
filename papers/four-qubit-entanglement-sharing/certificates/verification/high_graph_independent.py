"""Exact fourth-degree test at the moving real-power crossing, high purity.

Run with Python 3.9+; the only numeric operations used in the tests are
integer or rational; square roots are enclosed by floor/ceil integer roots.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from math import isqrt

A = 2**40
K = F(1151, 100)


def lo(x):
    return x.numerator*A//x.denominator


def hi(x):
    return -((-x.numerator*A)//x.denominator)


def updiv(x, y):
    return -((-x)//y)


def root_up(x):
    y = isqrt(x)
    return y+(y*y < x)


@lru_cache(None)
def gamma_bounds(gl, gu):
    left,right=F(gl,A),F(gu,A)
    def pol(g):
        return 16+10*g-2*g*g+3*g**3
    def first(g):
        return 4*(2+g)**2
    def D(g):
        return g*pol(g)/(2*(2+g*g)**2)
    # R = first / pol and both R,D increase. The four factors in the
    # desingularized L = (1 - R^-2)/D increase on 0 <= gamma <= 1/2.
    L=(6*(2+2*left-left**2)*(first(left)+pol(left))*(2+left**2)**2/
       (first(right)**2*pol(right)))
    return lo(D(left)), min(A,hi(D(right))), lo(first(left)/pol(left)), lo(L)


def check(gl,gu,pl,pu,zl,zu):
    dl,du,R,L=gamma_bounds(gl,gu)
    if dl>A or pu*A < (A-pu)*zl:
        return "outside"
    # f=(1+p^2+(1-p)^2(z^2+(1-z)^2))/2.
    # z=lambda3/(lambda3+lambda4) lies between 1/2 and 1.
    flo=(A*A+pl*pl+(A-pu)**2*(zl**2+(A-zl)**2)//(A*A))//(2*A)
    fhi=updiv(A*A+pu*pu+updiv((A-pl)**2*(zu**2+(A-zu)**2),A*A),2*A)
    hl=(A+isqrt(max(0,A*A-du*fhi)))//2
    hu=updiv(A+root_up(A*A-dl*flo),2)
    tl=(A*dl)//(4*hu)
    tu=min(A//2,updiv(A*du,4*hl))
    # j=z(1-z) decreases throughout this chart.
    jl=zu*(A-zu)
    ju=zl*(A-zl)
    rad_lo=isqrt((A-tu)*tl*pl*jl//A**3)
    rad_hi=root_up(updiv((A-tl)*tu*pu*ju,A**3))
    wl=max(0,(A*A-tu*(A-pl)-2*rad_hi*A)//hu)
    wu=updiv(A*A-tl*(A-pu)-2*rad_lo*A,hl)
    ml=max(0,A-updiv((A-pl)*wu,A)); mu=A-(A-pu)*wl//A
    if 2*mu<=R:
        return "balanced cap"
    if wl==0 or ml==0:
        return None
    # J bounds (T_abs/D - 1)/[D(1-p)].
    js=updiv(K.numerator*pu*zu*A,K.denominator*16*hl**2)
    if tl>0:
        amp=root_up(updiv((A-tl)*pu*ju,tl*A))
        js=min(js,updiv(6*amp*A*A,16*hl**2))
    if pu<A:
        js=min(js,updiv(9*A*A,50*(A-pu)))
    x=updiv((A-pl)*du*js,A*A)
    if js*(2*A+x)*A <= 4*L*ml*(wl+dl*js//A):
        return "quadratic"
    return None


def main():
    assert F(60)-K>0 and (60-K)**2<28**2*3
    stack=[((0,A//2,A//3,A,A//2,A),0)]
    counts=Counter()
    deepest=0
    while stack:
        box,dep=stack.pop()
        outcome=check(*box)
        deepest=max(deepest,dep)
        if outcome:
            counts[outcome]+=1
            continue
        if dep>=63:
            raise ValueError("unresolved box",box)
        widths=[2*(box[1]-box[0]),box[3]-box[2],box[5]-box[4]]
        i=2*max(range(3),key=widths.__getitem__)
        left=list(box);right=list(box)
        left[i+1]=right[i]=(box[i]+box[i+1])//2
        stack.extend(((tuple(left),dep+1),(tuple(right),dep+1)))
    print("PASS:",dict(counts),"; maximum depth",deepest)


if __name__=="__main__":
    main()
