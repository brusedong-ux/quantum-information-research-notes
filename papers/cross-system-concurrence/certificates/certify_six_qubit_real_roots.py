"""Exact rational Sturm isolation and sign tests for the projection cells.
Polynomial lists use ascending coefficients. No SymPy/SciPy dependency.
"""
from fractions import Fraction as F
from functools import reduce
from math import gcd, lcm
from pathlib import Path
import re,json

def trim(a):
    a=list(a)
    while len(a)>1 and a[-1]==0:a.pop()
    return a
def primitive(a):
    a=trim([F(x) for x in a]);m=reduce(lcm,(x.denominator for x in a),1)
    b=[int(x*m) for x in a];g=reduce(gcd,b)
    return [x//abs(g) for x in b] if g else [0]
def derivative(a):return trim([i*a[i] for i in range(1,len(a))] or [0])
def remainder(a,b):
    a=list(map(F,a));b=list(map(F,b))
    while len(a)>=len(b) and a!=[0]:
        t=a[-1]/b[-1];n=len(a)-len(b)
        for j in range(len(b)):a[n+j]-=t*b[j]
        a=trim(a)
    return a
def sturm(a):
    seq=[primitive(a),primitive(derivative(a))]
    while seq[-1]!=[0]:
        r=primitive([-x for x in remainder(seq[-2],seq[-1])])
        if r==[0]:break
        seq.append(r)
    return seq
def value(a,x):
    y=F(0)
    for c in a[::-1]:y=y*x+c
    return y
def variation(seq,x):
    signs=[]
    for a in seq:
        y=a[-1] if x is None else value(a,x)
        if y:signs.append(1 if y>0 else -1)
    return sum(a!=b for a,b in zip(signs,signs[1:]))
def isolate(a,lo=None,hi=None,width=F(1,10**12)):
    a=primitive(a);seq=sturm(a)
    bound=2+max(abs(F(c,a[-1])) for c in a[:-1]);bound=F(int(bound)+1)
    if lo is None:lo=-bound
    if hi is None:hi=bound
    while value(a,lo)==0:lo-=F(1,10**6)
    while value(a,hi)==0:hi+=F(1,10**6)
    stack=[(lo,hi,variation(seq,lo)-variation(seq,hi))];out=[]
    while stack:
        l,r,n=stack.pop()
        if not n:continue
        if n==1 and r-l<width:out.append((l,r));continue
        mid=(l+r)/2
        # Avoid roots exactly on subdivision endpoints.
        if value(a,mid)==0:mid=l+(r-l)*F(3,7)
        if value(a,mid)==0:mid=l+(r-l)*F(4,9)
        nl=variation(seq,l)-variation(seq,mid)
        stack.extend([(l,mid,nl),(mid,r,n-nl)])
    return sorted(out)
def parse(s):
    s=s.replace(' ','');terms=s.replace('-','+-').split('+');d={}
    for term in terms:
        if not term:continue
        if 'k' not in term:power=0;c=int(term)
        else:
            left,right=term.split('k');left=left.rstrip('*')
            c=-1 if left=='-' else 1 if left=='' else int(left)
            power=int(right[1:]) if right else 1
        d[power]=d.get(power,0)+c
    return [d.get(i,0) for i in range(max(d)+1)]
def interval(a,l,r):
    low=high=F(0)
    for c in a[::-1]:
        vals=[low*l,low*r,high*l,high*r]
        low=min(vals)+c;high=max(vals)+c
    return low,high
def sign_interval(a,l,r):
    lo,hi=interval(a,l,r)
    if lo>0:return 1
    if hi<0:return -1
    return 0
def plus(a,b):
    return trim([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return trim(c)
def scale(a,x):return [v*x for v in a]
def at_k(k):
    q=[-k**3+4*k,3*k**4+8*k**3+3*k*k-16*k-4,-9*k**3-3*k,
       -12*k**4+9*k*k+8*k+1,12*k**3-3*k]
    c=[4*k-9*k*k+3*k**4+2,3*k-3*k**3]
    b=[-3*k*k-4*k-2,9*k,9*k*k,-9*k]
    return q,c,b
def physical_roots(k):
    q,c,b=at_k(k);q=trim(q)
    tests=[c,b,plus(c,b),plus(scale(b,k*k),[0,0]+c)]
    roots=isolate(q,width=F(1,10**16));physical=[]
    for l,r in roots:
        signs=[sign_interval(t,l,r) for t in tests]
        if not all(signs):
            # Refine this isolating interval further, retaining exact signs.
            l,r=isolate(q,l,r,width=F(1,10**28))[0]
            signs=[sign_interval(t,l,r) for t in tests]
        assert all(signs),(float(k),float(l),signs)
        sc,sb,s1,si=signs
        if sc*sb<0 and s1*sb>0 and si*sb>0:
            physical.append(dict(h=float((l+r)/2),sign=-1 if r<0 else 1))
    return len(roots),physical

def main():
    folder=Path(__file__).parent
    polynomials={
        'discriminant22':[1,38,351,838,-367,35610,358119,1244376,1649751,-336284,-2834245,-1832346,972882,1714140,668466,-278748,-431730,-188730,5940,46872,26487,7290,729],
        'A6':[1,6,3,-18,-9,6,3],
        'B6':[1,8,17,-6,-27,6,9],
        'C6':[-1,-24,-21,-98,-45,-54,27],
        'inner4':[1,8,20,16,9],
    }
    roots=[];report={}
    for name,p in polynomials.items():
        rr=isolate(p,lo=F(0));report[name]=[float((l+r)/2) for l,r in rr]
        roots.extend((l,r,name) for l,r in rr)
        print(name,report[name],flush=True)
    roots.extend((v,v,str(v)) for v in [F(1,2),F(1),F(2)])
    roots.sort();cells=[];last=F(0)
    for l,r,name in roots+[(roots[-1][1]+2,roots[-1][1]+2,'tail')]:
        sample=(last+l)/2;total,phys=physical_roots(sample)
        cell=dict(left=float(last),right=float(l) if name!='tail' else 'infinity',
                  sample=str(sample),real_roots=total,physical=phys)
        cells.append(cell);print('cell',cell,flush=True);last=r
    report['cells']=cells
    for name in ['P_equal_one_third','Y_equal_seven_fourths']:
        factors=[parse(s) for s in (folder/(name+'_factors.txt')).read_text().splitlines() if 'k' in s]
        big=max(factors,key=len)
        rr=isolate(big,lo=F(1));report[name+'_roots_above_1']=[float((l+r)/2) for l,r in rr]
        print(name,report[name+'_roots_above_1'],flush=True)
    (folder/'six_qubit_quartic_results'/'exact_sturm_report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')

if __name__=='__main__':main()
