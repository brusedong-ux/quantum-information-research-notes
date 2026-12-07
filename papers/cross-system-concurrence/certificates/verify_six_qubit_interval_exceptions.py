"""Exact rational interval checks at all positive projection exceptions.
Uses rational isolating intervals from the Sturm implementation.
"""
from certify_six_qubit_real_roots import *

class I:
    def __init__(self,a,b=None):self.a=F(a);self.b=F(a if b is None else b)
    def __add__(self,o):
        o=asI(o);return I(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,o):return self+-asI(o)
    def __rsub__(self,o):return asI(o)+-self
    def __mul__(self,o):
        o=asI(o);v=[self.a*o.a,self.a*o.b,self.b*o.a,self.b*o.b];return I(min(v),max(v))
    __rmul__=__mul__
    def __pow__(self,n):
        if n==0:return I(1)
        if n%2==0:
            v=[self.a**n,self.b**n];return I(0 if self.a<=0<=self.b else min(v),max(v))
        return I(self.a**n,self.b**n)
    def sign(self):return 1 if self.a>0 else -1 if self.b<0 else 0
def asI(o):return o if isinstance(o,I) else I(o)
class J:
    def __init__(self,v,k=0,h=0):self.v=asI(v);self.k=asI(k);self.h=asI(h)
    def __add__(self,o):o=asJ(o);return J(self.v+o.v,self.k+o.k,self.h+o.h)
    __radd__=__add__
    def __neg__(self):return J(-self.v,-self.k,-self.h)
    def __sub__(self,o):return self+-asJ(o)
    def __rsub__(self,o):return asJ(o)+-self
    def __mul__(self,o):
        o=asJ(o);return J(self.v*o.v,self.k*o.v+self.v*o.k,self.h*o.v+self.v*o.h)
    __rmul__=__mul__
    def __pow__(self,n):
        if n==0:return J(1)
        return J(self.v**n,n*self.v**(n-1)*self.k,n*self.v**(n-1)*self.h)
def asJ(o):return o if isinstance(o,J) else J(o)
def expressions(k,h):
    Q=(12*k**3-3*k)*h**4+(-12*k**4+9*k*k+8*k+1)*h**3-(9*k**3+3*k)*h*h+(3*k**4+8*k**3+3*k*k-16*k-4)*h-k**3+4*k
    c=4*k+3*h*k-3*h*k**3-9*k*k+3*k**4+2
    b=-9*h**3*k+9*h*h*k*k+9*h*k-3*k*k-4*k-2
    c2=-9*h*h*k*k+3*h*h+9*h*k**3-9*h*k-4*h+2
    b2=4*h-3*h*k+3*h**3*k+9*h*h-3*h**4-2
    R=(1+3*k*k)*b-(1+3*h*h)*c
    S=(k+k*k)*b-(h-h*h)*c
    Pnum=(1+3*k**4)*b*b-6*c*b*(1+3*k*k*h*h)+c*c*(1+3*h**4)
    return Q,c,b,c2,b2,R,S,Pnum
def check_box(l,r,purpose):
    # Four distinct real roots persist across these parameter intervals.
    k=(l+r)/2;q,_,_=at_k(k);rr=isolate(q,width=F(1,10**18))
    answer=[]
    assert len(rr)==(3 if k==F(1,2) else 4)
    assert all(rr[i][1]+F(2,10**7)<rr[i+1][0] for i in range(len(rr)-1))
    for hl,hr in rr:
        if k==2 and hl<0<hr:
            # h=0 gives z=1: a3=0, not an interior state.
            continue
        # Expand root interval to enclose parameter uncertainty as well.
        hl-=F(1,10**7);hr+=F(1,10**7)
        K=I(l,r);H=I(hl,hr)
        left=expressions(K,I(hl))[0];right=expressions(K,I(hr))[0]
        assert left.sign()*right.sign()==-1,'Root not uniformly bracketed'
        Q,c,b,c2,b2,R,S,Pnum=expressions(K,H)
        # Reject roots whose linear equations cannot vanish for 0<=z<=1.
        if (c+b*I(0,1)).sign() or (c2+b2*I(0,1)).sign():continue
        accepted=False
        for C,B in [(c,b),(c2,b2)]:
            signs=[C.sign(),B.sign(),(C+B).sign(),(K*K*B+H*H*C).sign()]
            if all(signs):
                a,s,t,v=signs
                if a*s<0 and t*s>0 and v*s>0:accepted=True
                break
        else:raise AssertionError('Undecided physicality')
        if not accepted:continue
        row={'h':float((hl+hr)/2),'physical':True}
        if purpose in ['Y_bound','bounds'] and H.sign()>0:
            target=48*S*S-7*R*R
            assert target.sign()==-1
            row['Y_less_7_over_4']=True
            if purpose=='bounds':
                assert (3*Pnum-2*R*R).sign()==-1
                row['P_less_1_over_3']=True
        if purpose in ['derivative','fold']:
            Qj,_,_,_,_,Rj,_,Pj=expressions(J(K,1,0),J(H,0,1))
            N=(Pj.k*Rj.v-2*Pj.v*Rj.k)*Qj.h-(Pj.h*Rj.v-2*Pj.v*Rj.h)*Qj.k
            if purpose=='derivative' and H.sign()>0:
                assert N.sign()*Rj.v.sign()*Qj.h.sign()==-1
                row['purity_derivative_negative']=True
            if purpose=='fold':row['possible_fold']=N.sign()==0
        answer.append(row)
    return answer
def bigfactor(name):return max([parse(s) for s in Path(name).read_text().splitlines() if 'k' in s],key=len)
def main():
    report={}
    A=[1,6,3,-18,-9,6,3];C=[-1,-24,-21,-98,-45,-54,27]
    for name,p in [('A6',A),('C6',C)]:
        report[name]=[]
        for l,r in isolate(p,lo=F(0),width=F(1,10**18)):
            row={'k':float((l+r)/2),'solutions':check_box(l,r,'physical')};report[name].append(row);print(name,row,flush=True)
    report['Y_bound']=[]
    for l,r in isolate(bigfactor('Y_equal_seven_fourths_factors.txt'),lo=F(1),width=F(1,10**18)):
        row={'k':float((l+r)/2),'solutions':check_box(l,r,'Y_bound')};report['Y_bound'].append(row);print('Y_bound',row,flush=True)
    report['derivative']=[]
    for l,r in isolate(bigfactor('purity_derivative_factors.txt'),lo=F(0),hi=F(1),width=F(1,10**18)):
        row={'k':float((l+r)/2),'solutions':check_box(l,r,'derivative')};report['derivative'].append(row);print('derivative',row,flush=True)
    report['derivative_special']=[{'k':.5,'solutions':check_box(F(1,2),F(1,2),'derivative')}]
    for l,r in isolate(A,lo=F(0),hi=F(1),width=F(1,10**18)):
        report['derivative_special'].append({'k':float((l+r)/2),'solutions':check_box(l,r,'derivative')})
    report['fold_candidates']=[]
    for l,r in isolate(bigfactor('purity_derivative_factors.txt'),lo=F(1),width=F(1,10**18)):
        row={'k':float((l+r)/2),'solutions':check_box(l,r,'fold')};report['fold_candidates'].append(row);print('fold',row,flush=True)
    report['bounds_special']=[{'k':2,'solutions':check_box(F(2),F(2),'bounds')}]
    for poly in [A,C]:
        for l,r in isolate(poly,lo=F(1),width=F(1,10**18)):
            report['bounds_special'].append({'k':float((l+r)/2),'solutions':check_box(l,r,'bounds')})
    Path('six_qubit_quartic_results/interval_exception_report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
if __name__=='__main__':main()
