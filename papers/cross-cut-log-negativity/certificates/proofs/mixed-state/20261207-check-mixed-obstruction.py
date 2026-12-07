"""Exact sign tests for the four-rational-edge obstruction in the companion note."""
from fractions import Fraction as F


def logs(x):
    z=x/(2+x)
    low=2*sum(z**(2*j+1)/(2*j+1) for j in range(16))
    high=low+2*z**33/(33*(1-z*z))
    den=10**14
    return F(low*den//1,den), F(-((-high*den)//1),den)


def verify():
    n=[F(v,100) for v in [70,34,18,40]]
    for x,low,high in zip(n,[8427,6145,4717],[8430,6150,4720]):
        assert (x+F(low,10000))**2 < 2*x*(1+x) < (x+F(high,10000))**2
    assert (F(104,100)*7+4)**2 < 128
    ca,ct=F(686,1000),F(230,1000)
    assert ca*ca+ca*ct+ct*ct<F(3,4)
    assert F(109,100)*(1-ca)>n[1] and F(109,100)*(1-ct)>n[0]
    a,x,z,q=n; b=a
    assert a*a+b*b+x*x+z*z<1+q*q
    for h1,h2,t1,t2 in [(a,b,x,z),(x,z,a,b)]:
        delta=1+q-h1-h2
        assert delta>=0
        assert t1*t1+t2*t2<=2*(1-h1+delta/4)*(1-h2+delta/4)
        assert t1+t2<=F(7,8)*(2-h1-h2)+delta
    l1,h1=logs(F(1))
    for p,q0,values in [(5,2,[5127,1158,278,1642]),(1257,512,[5189,1204,297,1696])]:
        threshold=[F(v,10000) for v in values]
        for i,(x,c) in enumerate(zip(n,threshold)):
            l,h=logs(x)
            if i<3: assert l**p>c**q0*h1**p
            else: assert h**p<c**q0*l1**p
        assert 2*threshold[0]+threshold[1]+threshold[2]>1+threshold[3]
    print('PASS: rational scalar point, both exact score signs')


if __name__=='__main__':
    verify()
