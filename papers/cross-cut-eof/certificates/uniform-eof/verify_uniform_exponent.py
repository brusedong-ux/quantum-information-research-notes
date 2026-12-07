"""Verify the bounded scalar part of the single-edge EOF induction.

All bounds are integer multiples of 10^-18. Python's Decimal ln and exp
are correctly rounded to nearest; the adjacent Decimal numbers enclose
the exact value. Remaining arithmetic uses directed or integer rounding.
No external packages. Run with --help for the trial exponent and depth.
"""
import argparse
from bisect import bisect_right
from collections import Counter
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from functools import lru_cache
from math import isqrt, sqrt

N = 10**18
DN = Decimal(N)
near = Context(prec=48)
down = Context(prec=48, rounding=ROUND_FLOOR)
up = Context(prec=48, rounding=ROUND_CEILING)
q = Fraction(132, 97)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--power', type=Fraction, default=Fraction(139051, 50000))
parser.add_argument('--depth', type=int, default=2)
parser.add_argument('--ckw', action=argparse.BooleanOptionalAction, default=True,
                    help='include the concurrence packing bounds (default: on)')
parser.add_argument('--precision', type=int, default=9,
                    help='fail on unresolved outer boxes narrower than 10^-precision')
args = parser.parse_args()
p = args.power
if not Fraction(111,40) <= p <= Fraction(283,100) or not 1 <= args.depth <= 4:
    raise ValueError("outside the ranges covered by the analytic proof")
stats = Counter()

def ceildiv(a, b):
    return -(-a // b)

def prod_up(a, b):
    return ceildiv(a*b, N)

@lru_cache(maxsize=None)
def power_vertex(x, e):
    """Enclose (x/N)^e. The exponent is a positive exact Fraction."""
    if x == 0 or x == N or e == 1:
        return x, x
    if x < 0 or e <= 0:
        raise ValueError((x, e))
    y = near.ln(Decimal(x).scaleb(-18))
    n, d = Decimal(e.numerator), Decimal(e.denominator)
    lo = down.divide(down.multiply(near.next_minus(y), n), d)
    hi = up.divide(up.multiply(near.next_plus(y), n), d)
    left = down.multiply(near.next_minus(near.exp(lo)), DN)
    right = up.multiply(near.next_plus(near.exp(hi)), DN)
    return int(left.to_integral_value(rounding=ROUND_FLOOR)), int(right.to_integral_value(rounding=ROUND_CEILING))

@lru_cache(maxsize=300000)
def power(x,e):
    if x<=1 or x==N or e==1:
        return power_vertex(x,e)
    step=1<<max(0,x.bit_length()-12)
    l=x//step*step
    if x==l:
        return power_vertex(x,e)
    off=x-l
    fl,fu=power_vertex(l,e)
    gl,gu=power_vertex(l+step,e)
    den=e.denominator*l
    num=den+e.numerator*off
    if e>=1:
        return fl*num//den, ceildiv((step-off)*fu+off*gu,step)
    return ((step-off)*fl+off*gl)//step, ceildiv(fu*num,den)

def hi(x,e):
    return power(x,e)[1]

def lo(x,e):
    return power(x,e)[0]

def pack(total, cap, exponent):
    """Upper sum of convex powers at fixed total and individual cap."""
    if cap == 0 or total == 0:
        return 0
    n, r = divmod(total, cap)
    return n*hi(cap,exponent)+hi(r,exponent)

def log2_up(value):
    """Upper log2 for a Decimal in [1,infinity)."""
    return up.divide(near.next_plus(near.ln(value)),near.next_minus(near.ln(Decimal(2))))

def ent_term(x):
    if not x:
        return Decimal(0)
    x = Decimal(x).scaleb(-18)
    return up.multiply(x,log2_up(up.divide(Decimal(1),x)))

def wootters_hi(c):
    root = lo(N-prod_up(c,c), Fraction(1,2))
    t = min(N//2,ceildiv(N-root,2))
    return int(up.multiply(up.add(ent_term(t),ent_term(N-t)),DN).to_integral_value(rounding=ROUND_CEILING))

def make_entropy_table():
    # For each tabulated concurrence lower bound optimize the Gibbs trial
    # over a finite list. A single trial suffices for a valid entropy bound.
    count=16384
    @lru_cache(maxsize=None)
    def trial(j):
        z=near.divide(Decimal(j),Decimal(32768))
        Z=up.add(up.add(Decimal(1),z),up.multiply(z,z))
        A=int(up.multiply(log2_up(Z),DN).to_integral_value(rounding=ROUND_CEILING))
        B=int(up.multiply(log2_up(up.divide(Decimal(1),z)),DN).to_integral_value(rounding=ROUND_CEILING))
        return A,B
    ws, choices = [], []
    for k in range(count+1):
        c=k*N//count
        ws.append(wootters_hi(c))
        # Floating point only selects an admissible trial; every such Gibbs
        # temperature gives a proved upper bound, including at the clamps.
        m=1-k/count
        z=2*m/(1-m+sqrt((1-m)**2+4*m*(2-m)))
        choices.append(trial(max(1,min(11468,round(z*32768)))))
    assert ws == sorted(ws)
    return ws, choices

ws,temperatures=make_entropy_table()
ckw=None
if args.ckw:
    from eof_ckw_caps import CKWCaps
    ckw=CKWCaps(p,N,hi,lo)

@lru_cache(maxsize=200000)
def row_cap(a):
    return pack(N,hi(a,q),(p-1)/q)

@lru_cache(maxsize=400000)
def bound(a,s):
    """Upper Y for max edge <=a and EOF <=s by two fractional matchings."""
    if s<=0 or a<=0:
        return 0
    vq=hi(min(s,N),q)
    a=min(a,s)
    result=min(prod_up(s,pack(vq,hi(a,q),(p-1)/q)),prod_up(vq,pack(s,a,p-q)))
    if ckw is not None:
        result=min(result,prod_up(s,ckw.direct(min(s,N),a)),ckw.reverse(min(s,N),s,a))
    return result

def envelope(s,upper):
    k,r=divmod(s,N)
    return k*N+(hi(r,p) if upper else lo(r,p))

@lru_cache(maxsize=300000)
def incident(a0,a1,s):
    vq=hi(min(s,N),q)
    rem=max(0,vq-lo(a0,q))
    if rem==0:
        return 0
    # Relative to this fixed upper u each endpoint has normalized q-mass <=1.
    u=hi(rem,1/q)
    i=max(0,bisect_right(ws,a0)-1)
    A,B=temperatures[i]
    clow=i*N//(len(ws)-1)
    if ckw is not None:
        clow=max(clow,isqrt(ckw.squared_lo(a0)*N))
    S=min(s,2*N,A+prod_up(B,N-clow))
    d=min(N,max(hi(N//2,1/q),ceildiv(N*S,u)-N))
    J=hi(d,p)+hi(max(0,N-lo(d,q)),p/q)
    result=min(2*pack(rem,hi(a1,q),p/q),prod_up(hi(u,p),min(2*N,N+J)))
    if ckw is not None:
        result=min(result,ckw.incident(min(s,N),a0,a1,S))
    return result

def child(s,a,target,depth):
    """Prove bound for all possible next maximum edges, at a fixed budget."""
    if target<0:
        return False
    if min(bound(a,s),envelope(s,True))<=target:
        return True
    if depth==0:
        return False
    right=min(s,a)
    left=0
    first=right
    for _ in range(18):
        middle=(left+first)//2
        if bound(middle,s)<=target:
            left=middle
        else:
            first=middle
    # A failed probe merely asks the outer stage to subdivide its box.
    pivot=first
    if not child(s-pivot,pivot,target-hi(pivot,p)-incident(pivot,pivot,s),depth-1):
        return False
    stack=[(left,right)]
    while stack:
        l,h=stack.pop()
        if bound(h,s)<=target:
            continue
        loss=hi(h,p)+incident(l,h,s)
        if child(s-l,h,target-loss,depth-1):
            continue
        if h-l <= N//10**7:
            return False
        mid=(l+h)//2
        stack.extend([(l,mid),(mid,h)])
    return True

def passes(al,ah,rl,rh,k):
    low,high=k*N+rl,k*N+rh
    target=envelope(low,False)
    if k==2:
        # Both linear alternatives grow by at most one per extra ebit.
        direct=prod_up(row_cap(ah),high)
        if direct<=target:
            return True
        tail=high-al
        cost=hi(ah,p)+incident(al,ah,3*N)
        return cost+min(prod_up(row_cap(ah),tail),envelope(tail,True))<=target
    if bound(ah,high)<=target:
        return True
    cost=hi(ah,p)+incident(al,ah,high)
    budget=high-al
    if child(budget,ah,target-cost,0):
        return True
    # Delay costlier lookahead until an outer box is reasonably narrow.
    if args.depth>1 and max(ah-al,rh-rl)<=N//512:
        return child(budget,ah,target-cost,args.depth-1)
    return False

def verify(k):
    stack=[(0,99*N//100,0,N)]
    while stack:
        al,ah,rl,rh=stack.pop()
        stats['boxes']+=1
        if passes(al,ah,rl,rh,k):
            continue
        if max(ah-al,rh-rl)<=N//10**args.precision:
            raise ArithmeticError(('unresolved',k,al/N,ah/N,rl/N,rh/N))
        if ah-al>=rh-rl:
            m=(al+ah)//2
            stack.extend([(al,m,rl,rh),(m,ah,rl,rh)])
        else:
            m=(rl+rh)//2
            stack.extend([(al,ah,rl,m),(al,ah,m,rh)])
    print('certified strip',k,'cumulative outer boxes',stats['boxes'],flush=True)

if __name__=='__main__':
    print('power',p,'focal',q,'maximum peel depth',args.depth,'CKW',bool(ckw),flush=True)
    verify(2)
    verify(1)
