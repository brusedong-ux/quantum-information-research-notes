"""Integer enclosure for a random directed subgraph at power 8/3."""
from math import isqrt
from functools import lru_cache
from fractions import Fraction as F
from collections import Counter
S=1<<40
def up(n,d):
    return (n+d-1)//d

@lru_cache(100000)
def Wlow(x):
    if x>=S: return S
    a=(S-isqrt(S*S-x*x)-1)//2
    if a<=0: return 0
    k=S.bit_length()-a.bit_length()
    if a<<k>S: k-=1
    y=a<<k
    t=(S-y)*S//(S+y)
    z=t*t//S
    t2=t
    v=0
    for i in range(10):
        v+=2*t2//(2*i+1)
        t2=t2*z//S
    pow=a
    u=0
    for i in range(1,25):
        u+=pow//i
        pow=pow*a//S
    return k*a+(a*v+(S-a)*u)*14426//(10000*S)


@lru_cache(32768)
def power(b):
    x=b*b*S
    y=1<<((x.bit_length()+2)//3)
    while True:
        v=(2*y+x//(y*y))//3
        if v>=y: break
        y=v
    assert y**3<=x<(y+1)**3
    return y+1

@lru_cache(100000)
def excess(w):
    # F(w)-1, rounded upwards. Uses -log(y) with y=w(2-w).
    x=w*(2*S-w)//S
    assert x>0 and w<S
    k=S.bit_length()-x.bit_length()
    if x<<k>S: k-=1
    y=x<<k
    t=up((S-y)*S,S+y)
    t2=up(t*t,S)
    term=t
    v=up(k*69314718056*S,10**11)
    for i in range(12):
        v+=up(2*term,2*i+1)
        term=up(term*t2,S)
    v+=up(2*term*S,25*(S-t2))
    return up(v*S*S,(S-w)**2)-S

def weight(n,t):
    # w(n,t), rounded down
    if (S+n)*t*(S+t)<=n*S*S:
        return (n*S*S-(S+n)*t*t)//(S*S)
    return n*(S**3+(S+n)*t*t)//((S+n)*(S+t)**2-2*n*S*S)

def test(n,t,lo,hi,rate,kind):
    a,b=n
    l,h=t
    if 100*b<lo*S: return 'domain'
    a=max(a,lo*S//100)
    if (S+a)*(S-l)**2 < 2*a*S*S: return 'domain'
    p=max(lo*S//100,weight(a,h))
    q=min(up(hi*S,100),weight(b,l)+1)
    if p>q: return 'domain'
    r=(S+a)*l*l//(S*S)
    v=S-a-r
    disc=v*v-8*a*r
    if v<=0 or disc<0: return 'domain'
    x=S+4*r*S//(v+isqrt(disc)+1)
    if x*a>S*S: return 'domain'
    L0=176*S//100-up(138*b,100)+52*b*b//(100*S)
    L1=46*S//100+38*S*S//(20*S+100*b)+(2*S+33*a)*(S-b)**3//(100*S**3)+x*x//(8*S)
    L=max(L0,L1)
    W=Wlow(b*x//S)*S*S//(b*b)
    # Cap the single-end contribution, so every neighbor gives a loss bound.
    if hi<=45:
        cap=15 if hi<=38 else 21
        L=min(L,(W+cap*S**3//(100*b*b))//2)
    phi=max(0,2*L-W)
    if hi<=55:
        cyc=max(phi,up(17*L,100))
        mutual=up(q*q,S)
        loop=up(q*q*excess(p),S*S)
    else:
        mu,loss=(40,21) if hi<=62 else (100,15)
        cyc=up(loss*S**3,100*a*a)
        mutual=up(100*q*q-mu*(S-q)**2,100*S)
        d=100*q+mu*(S-q)
        z=up((S-p)*(100*p+mu*(S-p)),100*p)
        assert 0<z<S
        loop=up(d*d*excess(S-z),10000*S*S)
    val=(2*p*L-mutual*phi-loop*cyc)//S
    if val<0: return None
    # cost divided by n^2, scaled by S
    c=power(b)-(10*rate-1137)*val//10000
    if kind==0:
        if 1000*c*S>41*x*x: return None
    else:
        fee=240 if hi<=45 or lo>=55 else (290 if hi<=48 or lo>=52 else 336)
        if (1137*L-10000*c)*a*a<fee*(S-p)*S*S: return None
    if kind<=1:
        fee=240 if hi<=45 else (290 if hi<=48 else 336)
        if 10000*c*b*b>fee*p*S*S: return None
    return ['low','middle','paired'][kind]

def run():
    if not __debug__: raise SystemExit("Python assertions required")
    ln=2*(sum(F(1,3)**(2*j+1)/(2*j+1) for j in range(12))+F(1,3)**25/(25*(1-F(1,9))))
    assert ln<F(69314718056,10**11)
    assert F(14426,10000)*ln<1 and 4*41*ln*10<1137
    assert F(17,100)*F(183,100)**3>1
    assert F(8,1000)**2==F(4,100)**3
    assert 2*F(8,1000)*F(4,100)<F(24,1000)
    assert F(92,100)**2+F(10,100)*F(92,100)>(1+F(90,100))**2/4
    total=Counter()
    depth=0
    stages=[(0,38,728,0),(38,40,728,0),(40,45,728,1),(45,48,728,1),(48,50,728,1),
            (50,52,728,2),(52,55,728,2),(55,62,728,2),(62,66,728,2),(66,70,760,2),
            (70,72,780,2),(72,75,810,2),(75,80,860,2),
            (80,85,900,2),(85,90,940,2)]
    for lo,hi,rate,kind in stages:
        start=sum(total.values())
        stack=[(((S//125,up(92*S,100)),(0,S)),0)]
        while stack:
            box,d=stack.pop()
            lab=test(*box,lo,hi,rate,kind)
            if lab:
                total[lab]+=1
                depth=max(depth,d)
                continue
            k=max(range(2),key=lambda j:(box[j][1]-box[j][0]))
            a,b=box[k];m=(a+b)//2
            if d>60 or not a<m<b: raise ValueError((lo,hi,[(i/S,j/S) for i,j in box]))
            for part in ((a,m),(m,b)):
                stack.append((box[:k]+(part,)+box[k+1:],d+1))
        print(lo,hi,rate,sum(total.values())-start,depth,flush=True)
    print('PASS random directed subgraph 8/3',sum(total.values()),'depth',depth,total)
if __name__=='__main__':
    run()
