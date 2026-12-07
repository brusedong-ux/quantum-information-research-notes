"""Exact feasibility of one scalar tuple for the 157/64 high-branch relaxation."""
from fractions import Fraction as F
from math import isqrt

S = 10**20

def root(x, upper=False):
    q = isqrt(x.numerator*S*S // x.denominator)
    assert F(q*q,S*S)<=x<F((q+1)**2,S*S)
    return F(q+(upper and F(q*q,S*S)<x),S)

def outward(x, upper):
    n,d=x.numerator*S,x.denominator
    return F(-(-n//d) if upper else n//d,S)

def log1p(x,upper):
    z=x/(2+x)
    value=2*sum((z**j)/j for j in range(1,42,2))
    if upper:
        value+=2*z**43/(43*(1-z*z))
    return outward(value,upper)

def power(x,upper):
    a=outward(log1p(x,upper)/log1p(F(1),not upper),upper)
    g=outward(a*a,upper)
    for bit in (32,16,8,4,2,1):
        a=root(a,upper)
        if (157-2*64)&bit:
            g=outward(g*a,upper)
    return g

def verify():
    b,d,x,y=map(F,(".62439",".51958",".31125",".31122"))
    e,t=F(".15883"),F(".32490")
    bells=[b,d,x,y]
    ns=list(map(F,(".64580",".55596",".39615",".39615")))
    tau=list(map(F,(".97430",".95429",".88527",".88527")))
    assert 0<y<=x<=b<=1-2*e and 0<d<=b
    assert b*b+b*x+x*x<=F(3,4)
    aa,dd=b/(1-2*e),d/(1-2*e)
    mu=aa*dd/2
    K=2*root(e*(1-e)*(1-mu*mu))-(1-2*e)*mu
    gamma=(2+4*root(F(2)))/7
    for i,(B,n,u) in enumerate(zip(bells,ns,tau)):
        assert 0<B<=n<=u<=1 and u*(2*n+1-B)<=1+B
        assert (2*n+1-B)**2<=2+2*B*B
        if i<2:
            a=B/(1-2*e)
            gap=(1-e)*(1-root(1-a*a))-e
            assert (n-B)*(n+gap)<=e*e
        else:
            assert n<=gamma*(1-b) and n<=u*K
    Z=root((1-e)*(1+aa)*(1+dd),True)-root(e*(1-aa)*(1-dd))
    assert 2*(1+t)>=Z*Z and t>=b+d-1
    assert b+d+x+y>=F(8,5) and t>=3*(b+d+x+y)/4-1
    for i,j in [(0,1),(2,3)]:
        assert (1+ns[i])*(1+ns[j])-(tau[i]-ns[i])*(tau[j]-ns[j])<=2*(1+t)
    curvature=(8*root(F(2))-11)/7
    for i in (0,1):
        for j in (2,3):
            assert ns[i]+ns[j]<=1+curvature*(1-(ns[i]-ns[j])**2)
    assert sum(n*n for n in ns)<=1+t*t
    gap=sum(power(n,False) for n in ns)-1-power(t,True)
    assert gap>F(6,100000)
    print("PASS scalar tuple, 157/64 excess > 0.000060")

if __name__=="__main__":
    verify()
