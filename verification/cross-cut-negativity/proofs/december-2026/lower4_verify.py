"""Outward-rounded integer interval certificate for the fourth-power envelope."""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache


SCALE = 1 << 40


@dataclass(frozen=True, slots=True)
class Interval:
    lo: int
    hi: int

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) + (-self)

    def __mul__(self, other):
        other = interval(other)
        corners = (self.lo*other.lo, self.lo*other.hi,
                   self.hi*other.lo, self.hi*other.hi)
        return Interval(min(corners)//SCALE, -(-max(corners)//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.lo > 0
        return self * Interval(SCALE*SCALE//other.hi, -( -SCALE*SCALE//other.lo))

    def __pow__(self, exponent):
        assert self.lo >= 0 and exponent >= 1
        denominator = SCALE ** (exponent-1)
        return Interval(self.lo**exponent//denominator,
                        -(-self.hi**exponent//denominator))

    def nonnegative(self):
        assert self.hi >= 0
        return Interval(max(0,self.lo), self.hi)


@lru_cache(None)
def const(value):
    value = Fraction(value) * SCALE
    return Interval(value.numerator//value.denominator,
                    -(-value.numerator//value.denominator))


def interval(value):
    return value if isinstance(value, Interval) else const(value)


def minimum(*values):
    return Interval(min(x.lo for x in values), min(x.hi for x in values))


def maximum(*values):
    return Interval(max(x.lo for x in values), max(x.hi for x in values))


ONE = const(1)
ZERO = const(0)
ENTROPY_SLOPE = const('1.443')
ADJACENT = const('2.19')


def log_series(t, length):
    """Enclose sum t^j/(j+1) by a geometric bound on the tail."""
    value = ZERO
    for j in reversed(range(length)):
        value = const(Fraction(1, j+1)) + t*value
    tail = t**length / ((length+1)*(ONE-t))
    return Interval(value.lo, value.hi + tail.hi)


# ln(2)=sum_{j>=1} (1/2)^j/j.
INV_LOG_2 = ONE / (const('0.5')*log_series(const('0.5'), 40))
assert INV_LOG_2.hi <= ENTROPY_SLOPE.lo


@lru_cache(None)
def resource(q):
    u = 1-q
    beta = INV_LOG_2 * const('0.5') * log_series(const('0.5')*u, 25)
    ell = (1-u*beta).nonnegative()
    Q = 1+q+q**2+q**3
    theta = (1+q**4)/(1+ell)
    ztheta = ((Q-beta)/(1+ell)).nonnegative()
    h = (1-minimum(theta,ONE)).nonnegative()
    lam = (1+h/(8-7*h))*const('0.5')
    star_cost = 4*(ADJACENT*lam*h)**2
    H = 1+theta+theta**2+theta**3
    slope_gap = H-star_cost-ENTROPY_SLOPE
    assert slope_gap.lo>0 and (theta-ADJACENT*lam*h).lo>0
    xmax = minimum((1+ell)*ztheta/theta**3,(Q-beta)/slope_gap)
    return u,beta,ell,Q,ztheta,xmax


def certifies(q,x,y):
    u,beta,ell,Q,ztheta,xmax=resource(q)
    if x.lo>xmax.hi:
        return True
    a=1-u*y
    w=x+y-1
    if a.hi<0 or w.hi<0:
        return True
    a=a.nonnegative()
    w=w.nonnegative()
    z=minimum(ztheta,x,y)
    h=u*z
    if h.hi>=SCALE:
        return False
    m1=z/(8-7*h)
    m=1+u*m1
    K=ADJACENT*m*const('0.5')
    t=1-h
    H=1+t+t**2+t**3
    loss=H-4*(K*h)**2
    D=u*x
    B=ell+ENTROPY_SLOPE*D
    # All residual edges together, by perturbation of the Bell-success state.
    if (loss-2*m*((q+m*D*const('0.5'))**3+B)).lo>0:
        return True
    # Sum of cubes of residual edges times their maximum a.
    if (loss*x-Q+y-(ENTROPY_SLOPE*x-beta)*a).lo>0:
        return True
    tail=ENTROPY_SLOPE*x-beta+y*(1+a+a**2)
    if tail.hi<0:
        return True
    tail=tail.nonnegative()
    # Separate the strongest residual edge in the perturbation estimate.
    head_second=-6*z+4*u*z**2-u**2*z**3-4*K**2*u*z**2
    perturb=(head_second+4*(1+q+q**2)-4*m1*q**3
             -6*m**2*q**2*x-4*m**3*q*u*x**2-m**4*u**2*x**3
             -2*m*tail)
    if perturb.lo>0:
        return True
    # Matching the strongest residual edge, or bounding its incident partners.
    Ka=ADJACENT*(1+(u*y)/(1+7*a))*const('0.5')
    b=maximum(Ka*y,w+const('0.5'))
    assert u.hi>0
    first_order=Interval(4*w.lo*SCALE//u.hi,4*w.lo*SCALE//u.hi)
    separated=(first_order+6*(1-y**2)-4*u*(1-y**3)+u**2*(1-y**4)
               +x*head_second-tail*b)
    return separated.lo>0


def verify():
    # Coordinates are q, x=D/(1-q), and y=(1-a)/(1-q).
    # For y>=4 the cube-budget check holds directly, from slope_gap>0.
    nodes=leaves=max_depth=0
    for j in range(64):
        q=Interval(j*SCALE//64,(j+1)*SCALE//64)
        xmax=resource(q)[-1].hi
        pending=[((q,Interval(0,xmax),Interval(0,4*SCALE)),0)]
        while pending:
            box,depth=pending.pop()
            nodes+=1
            if certifies(*box):
                leaves+=1
                max_depth=max(max_depth,depth)
                continue
            if depth>=70:
                raise ArithmeticError(("uncovered box",box))
            coordinate=max(range(3),key=lambda i:(box[i].hi-box[i].lo)*(4 if i==0 else 1))
            old=box[coordinate]
            mid=(old.lo+old.hi)//2
            for piece in (Interval(old.lo,mid),Interval(mid,old.hi)):
                part=list(box)
                part[coordinate]=piece
                pending.append((tuple(part),depth+1))
    print(f"PASS: {leaves} terminal boxes, {nodes} visits, maximum depth {max_depth}")


if __name__ == '__main__':
    verify()
