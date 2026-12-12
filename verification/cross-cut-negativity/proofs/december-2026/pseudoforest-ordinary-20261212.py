"""Rigorous interval estimates for degree-two ordinary-negativity graphs."""
from functools import lru_cache
from math import isqrt
from fractions import Fraction as F
from collections import Counter
S=1<<36

def split(test,initial):
    stack=[(initial,0)]
    count=level=0
    while stack:
        box,d=stack.pop()
        if test(*box):
            level=max(level,d)
            count+=1
            continue
        j=max(range(len(box)),key=lambda j:(box[j][1]-box[j][0]))
        a,b=box[j]
        m=(a+b)//2
        if m<=a or m>=b or d>=65:
            raise ValueError([(x/S,y/S) for x,y in box])
        for part in ((a,m),(m,b)):
            stack.append((box[:j]+(part,)+box[j+1:],d+1))
    print("PASS",test.__name__,count,"closed boxes, depth",level)

def leaf(n,w):
    a,b=n
    x,y=w
    if a>y: return True
    if b==0: return True
    # Lower ratio at (b,y), lower endpoint of the G integral at (b,x).
    z=2*S*(b+S-y)//(2*b+S-y)
    k=1+2*b*(b+S-x)//(2*b+S-x)
    u=max(0,(x*x-k*k)//S)
    v=x*x//S
    power=S
    H=0
    avg=0
    for j in range(41):
        H=H*v//S+power
        avg+=H//((j+1)*(2*j+1))
        power=power*u//S
        if j in (6,15) and 1000000*z*z*avg >= 13863*(176*S*S-138*a*S+52*a*a)*S: return True
    return 1000000*z*z*avg >= 13863*(176*S*S-138*a*S+52*a*a)*S

def verify_leaf():
    t=F(1,3)
    assert 2*(sum(t**(2*j+1)/(2*j+1) for j in range(7))+t**15/(15*(1-t*t))) < F(13863,20000)
    split(leaf,((0,S),(0,S)))

@lru_cache(None)
def entropy(x):
    # W(x) and 2x W'(x)/(1-x) rounded down.
    if x==0: return 0,0
    z=S-x*x//S
    if z>=S: return 0,0
    u=S
    v=0
    g=0
    for j in range(1,65):
        g+=max(0,u-2*j)//(2*j-1)
        u=(u*z+S-1)//S
        v+=(u+2*j*(2*j-1)-1)//(2*j*(2*j-1))
    v+=1+u*z//(130*129*(S-z))
    return S-(1443*v+999)//1000, 40000*x*x*g//(13863*S*(S-x))

def low_pair(n,m,P):
    a,b=n
    h,k=m
    if h>b: return True
    if P[0]*S>=k*k: return True
    def lower(x,y):
        H,K=entropy(x)
        d=P[1]*S+y*y-S*H
        if d<0: return S+1
        if K==0: return 0
        return max(0,x-1-d//K)
    v=lower(a,b)+lower(h,k)
    if v>S: return True
    return 57*v*v+100*P[0]*S>=100*(b*b+k*k)

def verify_low():
    assert entropy(S//5)[0]*25>=2*S
    hi=(77*S+99)//100
    split(low_pair,((S//5,hi),(0,hi),(0,hi*hi//S+1)))

def excess(z): # L(z)-z^2, numerator scaled by 100*S^4
    return z*z*(76*S*S-138*z*S+52*z*z)

def high(n):
    a,b=n
    s=isqrt(2*a*S*S//(S+a))
    y=(2188*S*(S-a))//(1000*(S+s))+1
    if 1000*y>261*S: return False
    bonus=entropy(a)[0]*S-b*b
    loss=max(0,-excess(b))
    if 1000*bonus<72*S*S: return False
    if 100*y*y*S*S+loss>=7*S**4: return False
    if bonus<=y*y: return False
    m=min(y,isqrt(bonus-y*y))
    return excess(m)>=loss

def verify_high():
    mid=77*S//100
    upper=83*S//100
    assert excess((77*S+99)//100)>0
    assert 2188*S<=1122*(S+isqrt(2*upper*S*S//(S+upper)))
    assert 10**6*(entropy(upper)[0]*S-upper**2)>2*1122**2*(S-upper)**2
    assert 261**2<70000
    split(high,((mid,upper+1),))

if __name__=='__main__':
    if not __debug__: raise SystemExit("Python assertions must be enabled")
    verify_leaf()
    assert 1443*2*sum(F(1,3)**(2*j+1)/(2*j+1) for j in range(6))>1000
    verify_low()
    verify_high()
