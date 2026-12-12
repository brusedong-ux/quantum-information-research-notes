"""Exact interval test for two vertex-disjoint stars."""
from math import isqrt
from functools import lru_cache
from collections import Counter

S=1<<26
def ceildiv(z,d):
    return (z+d-1)//d

def floor_g(x):
    u=(isqrt(2*x*(S+x))+x)*S//(2*S+x)
    return x*(S*S+u*u)//(2*S*S)

def mu25(x):
    return max(272*S,112*S+520*x,51*S+660*x)

def mu15(x):
    return max(350*S,190*S+520*x,130*S+640*x)

def check_edges():
    # n <= 1/8 is immediate from w >= n/2.
    todo=[(S//8,S,S//8,S,0)]
    count=depth=0
    while todo:
        n,N,x,X,k=todo.pop()
        depth=max(k,depth)
        x=max(n,x)
        N=min(N,X)
        if n>N:
            count+=1
            continue
        # p >= (n^2+x^2+n-x)/(n+x) at actual n,x.
        y=max(x,min(X,S//2))
        b=max(0,(n*n+y*y+S*(n-y))//(N+X))
        w=max(b,floor_g(n))
        if (2*b>S or (1000*N*N<=250*x*x+mu25(b)*w and
                      1000*N*N<=150*x*x+mu15(b)*w)):
            count+=1
            continue
        if k>=48: raise ArithmeticError([v/S for v in (n,N,x,X)])
        if N-n>=X-x:
            t=(N+n)//2
            todo.extend([(n,t,x,X,k+1),(t,N,x,X,k+1)])
        else:
            t=(X+x)//2
            todo.extend([(n,N,x,t,k+1),(n,N,t,X,k+1)])
    print('PASS single edge:',count,'boxes, max depth',depth)

def nmax(b,x):
    if x<=b: return x
    v=min(2*x,S+b)
    return min(x,(isqrt((S-b)**2+v*(2*S+2*b-v))+1-S+b+1)//2)

@lru_cache(None)
def geometry(d,D):
    b=S-d
    n=nmax(b,S)
    m=min(n,ceildiv(1094*D,1000))
    arm=min(2*D*m,D*(isqrt(m*S)+1),m*m+4*max(0,D-floor_g(m))**2)
    return min(S*S,n*n+arm)

@lru_cache(None)
def radius(d,D,C):
    b=S-d
    B=S-D
    g=max(B,(2*(S+2*B)-isqrt((S+2*B)**2+3*(S*S-C*C))-1)//3)
    if B==0: g=0  # signed Bell score might be negative
    if C<B or g>C: return -1
    h=max(g,min(b,C))
    raw=C*C-h*h+nmax(b,h)**2
    geo=geometry(d,D)
    def cone(l,mu):
        n=nmax(b,S)
        k=ceildiv(2000*n,2*n+d)
        y=max(0,k*d-2*l*b)
        m=min(b,D,S//2)
        if 2*b<=S: return ceildiv(l*C*C+S*mu(b),1000)
        return ceildiv(l*C*C+(1000-l)*b*b+ceildiv(y*y,4*(k+l))+mu(m)*D,1000)
    return min(geo,raw,cone(250,mu25),cone(150,mu15))

def check(box):
    (d,D),(f,F),(q,Q)=box
    if d>F: return 'order'
    f=max(d,f)
    D=min(D,F)
    q=max(q,S-D-F)
    if q>Q: return 'domain'
    if geometry(d,D)+geometry(f,F)<=S*S+q*q: return 'geometry'
    c1=min(S,Q+F);c2=min(S,Q+D)
    r1=radius(d,D,c1);r2=radius(f,F,c2)
    if r1+r2<=S*S+q*q: return 'joint'
    return None

def run():
    todo=[(((S//25,S),(S//25,S),(0,S)),0)]
    counts=Counter()
    deepest=0
    while todo:
        box,depth=todo.pop()
        label=check(box)
        if label:
            counts[label]+=1
            deepest=max(deepest,depth)
            continue
        if depth>=58:
            raise ValueError(tuple(tuple(x/S for x in pair) for pair in box))
        k=max(range(3),key=lambda j:box[j][1]-box[j][0])
        a,b=box[k]
        mid=(a+b)//2
        for half in ((a,mid),(mid,b)):
            todo.append((box[:k]+(half,)+box[k+1:],depth+1))
    print('PASS two stars:',sum(counts.values()),'boxes, max depth',deepest,dict(counts))

if __name__=='__main__':
    if not __debug__: raise SystemExit('Python assertions must be enabled')
    check_edges()
    run()
