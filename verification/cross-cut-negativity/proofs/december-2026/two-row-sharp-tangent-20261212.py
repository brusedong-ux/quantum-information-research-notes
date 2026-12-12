"""Exact homogeneous polynomial certificate on four decreasing Schmidt amplitudes."""
from collections import Counter
from itertools import combinations

class Poly(dict):
    def __add__(self,v):
        if v==0: return self
        p=Poly(self)
        for k,a in v.items(): p[k]=p.get(k,0)+a
        return p
    __radd__=__add__
    def __sub__(self,v): return self+(-1)*v
    def __rmul__(self,r):
        return Poly({k:r*a for k,a in self.items()})
    def __mul__(self,v):
        p=Poly()
        for a,x in self.items():
            for b,y in v.items():
                k=tuple(i+j for i,j in zip(a,b))
                p[k]=p.get(k,0)+x*y
        return p
    def __pow__(self,n):
        if n==1: return self
        assert n>0 and n%2==0
        z=self**(n//2)
        return z*z
    def ok(self): return min(self.values())>=0

def check(cols):
    r=[Poly({tuple(int(k==j) for k in range(4)):cols[j][i] for j in range(4)}) for i in range(4)]
    v=[x**2 for x in r]
    m=sum(v)
    norm=m**2
    p=sum(x**2 for x in v)
    left=(sum(r)**2+m)**2
    if (left-24*(norm-p)).ok(): return 'covariance'
    h=v[0]**2+v[1]**2
    t=(v[2]+v[3])**2
    if not (h-t).ok(): return None
    a=left-18*norm+18*(h+t)
    if (a-(36*v[0]+15*v[1])*(v[2]+v[3])).ok(): return 'rank'
    return None
def run():
    base=[tuple(int(i<=j) for i in range(4)) for j in range(4)]
    stack=[(base,0)]
    counts=Counter()
    depth=0
    while stack:
        cols,k=stack.pop()
        tag=check(cols)
        if tag:
            print(tag,cols)
            counts[tag]+=1
            depth=max(depth,k)
            continue
        assert k<3,cols
        i,j=max(combinations(range(4),2),key=lambda ij:sum((x-y)**2 for x,y in zip(cols[ij[0]],cols[ij[1]])))
        v=tuple(x+y for x,y in zip(cols[i],cols[j]))
        for l in (i,j):
            child=[tuple(2*x for x in c) for c in cols]
            child[l]=v
            stack.append((child,k+1))
    print("PASS two rows",sum(counts.values()),"cones, depth",depth,counts)
if __name__=="__main__":
    if not __debug__: raise SystemExit("Python assertions required")
    run()
