"""Arbitrary-cut logarithmic upper bound using the common Bell projection."""
from decimal import Decimal as Dec, getcontext
from fractions import Fraction
from functools import lru_cache
from math import isqrt
import sys

from theorem3_intervals import Interval as I, SCALE as S, const as C, ZERO, ONE, minimum, maximum, log_series
from theorem3_net_cost import make_net_cost

getcontext().prec=72
ln2=Dec(2).ln()
def frac(lo,hi):
    return I(int((lo*S).next_minus().to_integral_value(rounding="ROUND_FLOOR")),
             int((hi*S).next_plus().to_integral_value(rounding="ROUND_CEILING")))
ci=frac((1/ln2.next_plus()).next_minus(),(1/ln2.next_minus()).next_plus())
exponent=Fraction(sys.argv[1]) if __name__=='__main__' and len(sys.argv)>1 else Fraction(399,100)
p=C(exponent)
assert Fraction(79,20)<=exponent<=Fraction(9,2)
Taylor_limit=C('1.1')
half=C('.5')
c=C('1.443')
Kadj=C('2.19')
weak=C('.708')
ln=C(1)/ci


def root(v):
    assert v.lo>=0
    a,b=isqrt(v.lo*S),isqrt(v.hi*S)
    return I(a,b+(b*b<v.hi*S))


def pos(v):
    return I(max(0,v.lo),max(0,v.hi))


def hp(v,num):
    if num==0:
        return ONE
    if num==1:
        return root(v)
    t=v**(num//2)
    return t*root(v) if num%2 else t


@lru_cache(maxsize=150000)
def iroot(n,k):
    if k==1 or n<=1: return n
    if k==2:return isqrt(n)
    a=1<<((n.bit_length()+k-1)//k)
    while True:
        b=((k-1)*a+n//a**(k-1))//k
        if b>=a:return a
        a=b


def pw(v,r):
    r=Fraction(r)
    assert v.lo>=0 and r>=0
    if r.denominator<=2:return hp(v,int(2*r))
    a,b=r.numerator,r.denominator
    def fin(k):
        return iroot(k**a*S**(b-a) if a<=b else k**a//S**(a-b),b)
    return I(fin(v.lo),fin(v.hi)+1)


@lru_cache(maxsize=120000)
def point(k):
    if k==0:
        return ZERO,ci
    x=Dec(k)/S
    z=(1+x).ln()
    lo=(z.next_minus()/ln2.next_plus()).next_minus()
    hi=(z.next_plus()/ln2.next_minus()).next_plus()
    return frac(lo,hi),frac((lo/x).next_minus(),(hi/x).next_plus())


@lru_cache(maxsize=150000)
def val(k,kind):
    x=I(k,k)
    l,r=point(k)
    if kind=='f': return pw(l,exponent)
    if kind=='fp': return p*ci*pw(l,exponent-1)/(1+x)
    if kind=='g': return p*ci*pw(r,exponent-1)*pw(x,exponent-3)/(1+x)
    if kind=='star': return pw(r,exponent)*pw(x,exponent-Fraction(3,2))
    if kind=='gamma':
        y=minimum(x,half)
        return maximum(pw(r,exponent)*pw(x,exponent-Fraction(5,2)),
                       weak*pw(point(y.hi)[1],exponent)*pw(y,exponent-3))
    if kind=='r2': return pw(r,exponent)*pw(x,exponent-2)
    raise ValueError(kind)


@lru_cache(1)
def peak_g():
    lo,hi=0,S
    def crit(k):return (3*I(k,k)+2)*point(k)[1]*ln
    if crit(S).hi<=(p-1).lo:return S,val(S,'g')
    while hi-lo>512:
        mid=(lo+hi)//2
        if crit(mid).hi<(p-1).lo:lo=mid
        elif crit(mid).lo>(p-1).hi:hi=mid
        else:break
    top=p*ci*pw(point(lo)[1],exponent-1)*pw(I(hi,hi),exponent-3)/(1+I(lo,lo))
    return lo,top


def mono(t,kind):
    if kind=='star':
        i=(t.hi*1024+S-1)//S
        if i<=1024:
            j=(t.lo*1024+S-1)//S
            return I(min(val(t.lo,'star').lo,star_envelope()[j]),
                     min(val(t.hi,'star').hi,star_envelope()[i]))
    if kind=='g' and t.hi>peak_g()[0]:
        v=peak_g()[1].hi
        return I(0,v)
    return I(val(t.lo,kind).lo,val(t.hi,kind).hi)


@lru_cache(1)
def star_envelope():
    result=[0]
    for i in range(1024):
        n=I(i*S//1024,i*S//1024)
        j=(i+1)*S//1024
        top=val(j,'star').hi
        if i:
            witness_l=root(2+C(2)/n)-1
            local_factor=C(2)/(1+ONE/witness_l**2)
            # F(n)/n is increasing; (1+s_max) decreases with n.
            jx=I(j,j)
            top=min(top,(local_factor*val(j,'f')/jx).hi)
            bell=2*root(2*n*(1+n))-2*n-1
            if bell.lo>0:top=min(top,(val(j,'f')/bell).hi)
        result.append(max(result[-1],top))
    return result


def lam_bound(d):
    # Direct inversion of the Bell-fidelity upper bound.
    return minimum(half*(1+d/(8-7*d)),ONE/(1+root(pos(2*(1-d)/(2-d)))))


def ell(t):
    return I(point(t.lo)[0].lo,point(t.hi)[0].hi)


def divided(t,n):
    r=root(t)
    s=ONE
    for _ in range(n-1): s=1+r*s
    return s/(1+r)


@lru_cache(maxsize=50000)
def Q(t):
    u=pos(1-t)
    beta=ci*half*log_series(half*u,16)
    ee=ell(t)
    if exponent.denominator==2:
        return beta*divided(ee,exponent.numerator)
    # 1-z^p divided by 1-z is increasing. Near z=1, use the
    # geometric representation in z^(1/denominator) without cancellation.
    def dp(x):
        z=pw(I(x,x),Fraction(1,exponent.denominator))
        b=ONE
        for j in range(1,exponent.denominator): b=ONE+z*b
        a=b
        for j in range(exponent.denominator,exponent.numerator):a=ONE+z*a
        return a/b
    return beta*I(dp(ee.lo).lo,dp(ee.hi).hi)


def secder_bounds(low,high):
    # Only called with high<=1.1, thus F'' is positive.
    return p*ci*ci*pw(ell(I(low.lo,high.hi)),exponent-2)*(p-1-ell(I(low.lo,high.hi))*ln)/(1+I(low.lo,high.hi))**2


net_gamma,net_passes=make_net_cost(val,mono,lam_bound,Q,ci,exponent)

@lru_cache(70000)
def strong_all_edge(left,right,g):
    """Bound the full EOF multiplier still required on [left,right]."""
    l,r=I(left,left),I(right,right)
    w=ONE-(ONE-r)*net_passes.entropy_slope(right)
    d=ONE-l
    adjacent=minimum(Kadj*lam_bound(d)*d,C('1.045')-l)
    local=min(g,net_gamma(minimum(ONE,adjacent)).hi)
    return max(0,(val(right,'f')/w-I(g,g)+d*I(local,local)).hi)


@lru_cache(3)
def strong_all_table(threshold):
    size=1024
    g=net_gamma(I(threshold,threshold)).hi
    out=[0]*(size+1)
    left=threshold
    for j in range(threshold*size//S+1,size+1):
        right=j*S//size
        out[j]=max(out[j-1],strong_all_edge(left,right,g))
        left=right
    return out


def strong_net(q,s,a,D,h):
    """Spend the additional cost above a weak cutoff on one full matching."""
    if not hasattr(net_passes,'convex_net') or not net_passes.convex_net():
        return None
    left=S-h.hi
    cut=C('.523').hi
    if left<cut:return None
    t=I(left,left)
    Wsec=net_passes.entropy_slope(left)
    wt=maximum(ZERO,ONE-(ONE-t)*Wsec)
    inc=minimum(Kadj*lam_bound(h)*h,C('1.045')-(1-h))
    cap=minimum(ONE,maximum(a,inc))
    if cap.hi<=cut:return None
    gv=net_gamma(cap).hi
    results=[]
    for threshold in (cut,C('.55').hi,C('.60').hi):
        if threshold>left or threshold>=cap.hi:continue
        g=net_gamma(I(threshold,threshold)).hi
        m=min(S-g, -(-(max(0,gv-g)*cap.hi)//S))
        j=cap.hi*1024//S
        start=max(threshold,j*S//1024)
        m=min(m,max(strong_all_table(threshold)[j],strong_all_edge(start,cap.hi,g)))
        cost=I(g,g)
        extra=I(m,m)
        local=min(g,net_gamma(minimum(ONE,inc)).hi)
        rate=Q(t)-cost*(1+t*Wsec)-extra*Wsec+I(g-local,g-local)*wt
        surplus=ZERO
        if a.lo>threshold:
            al=I(a.lo,a.lo)
            wa=maximum(ZERO,ONE-(ONE-al)*net_passes.entropy_slope(a.lo))
            around=minimum(Kadj*lam_bound(1-a)*(1-a),C('1.045')-a)
            ja=min(g,net_gamma(minimum(ONE,around)).hi)
            surplus=pos((I(g-ja+m,g-ja+m)+I(ja,ja)*al)*wa-mono(a,'f'))
        results.append(mono(q,'f')-(cost+extra)*s+D*rate+surplus)
    return maximum(*results) if results else None


@lru_cache(maxsize=10000)
def resources(q):
    u=1-q
    be=ci*half*log_series(half*u,16)
    s=ell(q)
    Qq=Q(q)
    theta=(1+mono(q,'f'))/(1+s)
    lo,hi=0,S
    for _ in range(20):
        m=(lo+hi)//2
        if min(val(m,'gamma').hi,net_gamma(I(m,m)).hi)<=theta.lo: lo=m
        else: hi=m
    tau=I(lo,lo)
    assert tau.lo>C('.523').hi
    h0=1-tau
    lam0=lam_bound(h0)
    loss0=Q(tau)-4*lam0*mono(Kadj*lam0*h0,'star')
    # For n>=tau, n^(5/2)-F(n) >= (p/(2ln2)-5/2)tau^(7/2)(1-n).
    xmax=(Qq-be)/((p*half*ci-C('2.5'))*hp(tau,7))
    if loss0.lo>c.hi:xmax=minimum(xmax,(Qq-be)/(loss0-c))
    elif q.hi>C('.95').lo:return None
    return u,be,s,Qq,h0,xmax


def passes(q,x,y,diagnostics=None):
    data=resources(q)
    if not data:return False
    u,be,s,Qq,h0,xmax=data
    if x.lo>xmax.hi:return True
    a=1-u*y
    w=x+y-1
    if a.hi<0 or w.hi<0:return True
    a,w=pos(a),pos(w)
    D=u*x
    z=minimum(x,y)
    h=minimum(h0,u*z)
    m1=z/(8-7*h)
    lam=lam_bound(h)
    K=Kadj*lam
    Fstar=mono(K*h,'star')
    loss=Q(1-h)-4*lam*Fstar
    B=s+c*D
    e=lam*D
    qe=q+e
    suc_der=mono(qe,'fp')
    if qe.hi>Taylor_limit.lo and (lam*x).hi>S:
        above=3*qe**2 if exponent>=Fraction(104,25) else p*pw(qe,exponent-1)
        suc_der=maximum(suc_der,above)
    if (loss-lam*(suc_der+mono(a,'g')*B)).lo>0:return True
    ga=mono(a,'gamma')
    if a.lo>=weak.hi**2//S+1:
        gap=(Q(a)-divided(a,5))/hp(a,5)
        if (loss*x-Qq+y*gap-ga*(c*x-be)).lo>0:return True
    elif (mono(q,'f')+loss*D-ga*B).lo>0:return True

    Ba=c*(x+y)-be
    if Ba.hi<0:return True
    Ba=pos(Ba)
    rr=w+half
    b0=minimum(ONE,u*rr)
    Ka=Kadj*lam_bound(1-a)
    out=minimum(ONE,Ka*(1-a))
    Fa=mono(a,'f')
    T=mono(q,'f')+loss*D
    if (T-net_gamma(a)*B).lo>0:return True
    inc=4*(Ka/Kadj)*(1-a)*mono(out,'star')
    if (T-Fa-inc-minimum(mono(b0,'gamma'),30*mono(b0,'r2'))*u*Ba).lo>0:return True
    allcap=minimum(a,maximum(out,b0))
    pay=B-a**3
    if pay.hi<0 or (T-Fa-mono(allcap,'gamma')*pos(pay)).lo>0:return True

    # Largest residual edge treated separately. The raw comparison is
    # valid up to q+2e=1.1, since F(t)/t^3 increases through 1.1.
    q2=q+2*e
    taylor_ok=q2.hi<=Taylor_limit.lo or (2*lam*x).hi<=S
    if taylor_ok:
        bg=mono(b0,'g')
        adj=4*mono(out,'fp')
        if (loss-lam*(2*mono(q2,'fp')+adj+bg*u*Ba)).lo>0:return True
        M=secder_bounds(q,q2)
        M0=secder_bounds(1-h,ONE)
        m=secder_bounds(q,ONE)
        # F'(1)-F'(q) >= m(1-q); z bounds h/u.
        star_u=pw(ci,exponent)*pw(K*z,exponent-Fraction(3,2))*pw(u,exponent-Fraction(5,2))
        adj_u=4*p*pw(ci,exponent)*pw(Ka*y,exponent-1)*pw(u,exponent-2)
        normalized=(m-M0*z*half-4*lam*star_u-m1*mono(q,'fp')
                    -2*M*lam*lam*x-lam*(adj_u+bg*Ba))
        if normalized.lo>0:return True

    # Keep the largest residual edge with the heads. Normalize by u^2.
    m=secder_bounds(minimum(a,q),ONE)
    wu=I(w.lo*S//u.hi,w.lo*S//u.hi)
    yy=y-1
    sq=ZERO if yy.lo<=0<=yy.hi else I(min(yy.lo**2,yy.hi**2)//S,max(yy.lo**2,yy.hi**2)//S+1)
    J=mono(a,'fp')*wu+half*m*(x*y+sq)
    Cu=pw(ci,exponent)*pw(u,exponent-Fraction(5,2))
    H=4*lam*x*Cu*pw(K*z,exponent-Fraction(3,2))
    A=4*(Ka/Kadj)*Cu*pw(Ka*y,exponent-Fraction(3,2))*y
    E=30*pw(ci,exponent)*pw(rr,exponent-2)*pw(u,exponent-3)*Ba
    if (J-H-A-E).lo>0:return True
    if net_passes(q,s,a,D,h):return True
    extra=strong_net(q,s,a,D,h)
    if extra is not None and extra.lo>0:return True
    if diagnostics is not None:
        diagnostics.update({
            'ordinary residual entropy':T-ga*B,
            'aggregate failure score (per D)':loss-lam*(suc_der+mono(a,'g')*B),
            'residual head plus its neighbors':T-Fa-inc-minimum(mono(b0,'gamma'),30*mono(b0,'r2'))*u*Ba,
            'all extras via intrinsic charge':T-Fa-mono(allcap,'gamma')*pos(pay),
            'matched curvature (per u^2)':J-H-A-E,
            'D':D,'a':a,'allowed D/u':xmax})
        nm=net_passes.margins(q,s,a,D,h)
        if nm is not None:
            diagnostics.update((f'net comparison {j}',n) for j,n in enumerate(nm,1))
        if extra is not None:diagnostics['strong matching excess']=extra
        if taylor_ok:
            diagnostics.update({
                'separate failure score (per D)':loss-lam*(2*mono(q2,'fp')+adj+bg*u*Ba),
                'separate curvature (per Du)':normalized})
    return False


def verify(start=0,stop=256):
    assert 0<=start<stop<=256
    count=depth=0
    for j in range(start,stop):
        q=I(j*S//256,(j+1)*S//256)
        d=resources(q)
        if d is None:
            raise AssertionError(('loss',j))
        todo=[((q,I(0,d[-1].hi),I(0,20*S)),0)]
        while todo:
            b,dep=todo.pop()
            if passes(*b):
                count+=1;depth=max(depth,dep)
                continue
            axes=[j for j in range(3) if b[j].hi-b[j].lo>=2]
            if not axes or dep>=128:raise RuntimeError(tuple((r.lo/S,r.hi/S) for r in b))
            i=max(axes,key=lambda j:(b[j].hi-b[j].lo)*(8 if j==0 else 1))
            r=b[i];mid=(r.lo+r.hi)//2
            assert r.lo<mid<r.hi
            for z in (I(r.lo,mid),I(mid,r.hi)):
                todo.append((b[:i]+(z,)+b[i+1:],dep+1))
    print(f'PASS p={exponent}, q_slabs={start}:{stop}, boxes={count}, maximum_depth={depth}')


if __name__=='__main__':
    if len(sys.argv)==6 and sys.argv[2]=='--point':
        data={}
        result=passes(*(C(Fraction(z)) for z in sys.argv[3:]),diagnostics=data)
        print('point accepted' if result else 'point unresolved')
        for key,item in data.items():print(key, item.lo/S,item.hi/S)
    elif len(sys.argv)==5 and sys.argv[2]=='--band':
        verify(int(sys.argv[3]),int(sys.argv[4]))
    else:
        verify()
