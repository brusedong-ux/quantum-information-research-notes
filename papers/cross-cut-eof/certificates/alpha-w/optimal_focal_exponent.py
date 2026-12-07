"""Fixed-point interval certificate for the single-focal qubit exponent."""


from functools import lru_cache
from math import isqrt


if not __debug__:
    raise SystemExit("Run with Python assertions enabled (omit -O and -OO).")


BITS = 96


U = 1 << BITS


HALF = U // 2


TERMS = 36


def ceildiv(a, b):
    return -(-a//b)


def mulhi(a, b):
    return ceildiv(a*b, U)


def divhi(a, b):
    return ceildiv(a*U, b)


def sqrthi(x):
    y = isqrt(x*U)
    return y + (y*y < x*U)


def log_reduced(x):
    """ln(x/U), for 1 <= x/U <= 2; units of 1/U."""
    assert U <= x <= 2*U
    lo_term = (x-U)*U//(x+U)
    hi_term = divhi(x-U, x+U)
    lo_step, hi_step = lo_term**2//U, mulhi(hi_term, hi_term)
    lo = hi = 0
    for j in range(TERMS):
        lo += lo_term//(2*j+1)
        hi += ceildiv(hi_term, 2*j+1)
        lo_term = lo_term*lo_step//U
        hi_term = mulhi(hi_term, hi_step)
    order = 2*TERMS+1
    return 2*lo, 2*hi+ceildiv(9*U, 4*order*3**order)


L2, H2 = log_reduced(2*U)


def neglog(x):
    assert 0 < x <= U
    k = U.bit_length() - x.bit_length()
    lo, hi = log_reduced(x << k)
    return k*L2-hi, k*H2-lo


@lru_cache(maxsize=100_000)
def entropy_term(x):
    if x == 0:
        return 0, 0
    lo, hi = neglog(x)
    return x*lo//U, mulhi(x, hi)


@lru_cache(maxsize=100_000)
def entropy(x):
    lo, hi = entropy_term(x)
    lo2, hi2 = entropy_term(U-x)
    return lo+lo2, hi+hi2


def root_down(x, n):
    if not x:
        return 0
    y = 1 << ceildiv(x.bit_length(),n)
    while True:
        new = ((n-1)*y+x//y**(n-1))//n
        if new >= y:
            return y
        y = new


@lru_cache(maxsize=100_000)
def power(x, num, den, upper=True):
    target = x << (BITS*(den-1))
    y = root_down(target,den)
    if upper:
        y += (y**den != target)
        return ceildiv(y**num,U**(num-1))
    return y**num//U**(num-1)


def split(lo, hi):
    mid = (lo+hi)//2
    assert lo < mid < hi
    return ((lo,mid),(mid,hi))


def cover(test, lo, hi, depth=0):
    if test(lo,hi):
        return 1, depth
    if depth >= 32:
        raise ArithmeticError(('interval',lo,hi))
    results = [cover(test,*part,depth+1) for part in split(lo,hi)]
    return sum(x[0] for x in results), max(x[1] for x in results)


@lru_cache(maxsize=50_000)
def qubit_f(s):
    """f(s)=h((1-sqrt(1-s))/2). Use monotonicity on [0,1/2]."""
    zlo, zhi = isqrt((U-s)*U), sqrthi(U-s)
    lo, hi = (U-zhi)//2, ceildiv(U-zlo,2)
    return entropy(lo)[0], entropy(hi)[1]


def qubit_endpoint_checks():
    flo,fhi = qubit_f(HALF)
    assert 2*power(flo*U//H2,34,25,False) > U
    assert 2*power(divhi(fhi,L2),11,8) < U
    s = 3*U//8
    zlo, zhi = isqrt((U-s)*U), sqrthi(U-s)
    lhi = ceildiv(log_reduced(U+zhi)[1]+neglog(U-zhi)[1],2)
    num = qubit_f(s)[0]*(zlo*U//s-lhi)//U
    den = mulhi(zhi,mulhi(lhi,lhi))
    assert 8*num > 3*den
    assert 10*H2 < 7*U and 25*H2 < 18*U
    assert 9**5 < 2**17 and 19**4 < 128**3


def check_three_qubits(a,b):
    hi1 = divhi(qubit_f(b)[1],L2)
    hi2 = divhi(qubit_f(U-a)[1],L2)
    return power(hi1,34,25)+power(hi2,34,25) <= U


def verify_focal():
    """Verify endpoints and every middle interval. Return leaf count and depth."""
    qubit_endpoint_checks()
    result = cover(check_three_qubits, U >> 24, 3 * U // 8)
    if result != (199, 19):
        raise ArithmeticError(f"Unexpected focal certificate shape: {result}")
    return result


if __name__ == "__main__":
    leaves, depth = verify_focal()
    print(f"Single-focal certificate: {leaves} leaves, maximum depth {depth}.")
