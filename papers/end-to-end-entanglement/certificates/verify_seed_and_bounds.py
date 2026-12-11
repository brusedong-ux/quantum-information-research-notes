"""Exact arithmetic audit of the printed dual witness and the improved constants.

Run with standard Python alongside verify_seed.py. Its integer matrices
match the three witness matrices in Appendix A of the released PDF.
"""

from fractions import Fraction as F
from itertools import product
from math import isqrt
from verify_seed import H_AB, H_BC, Q_AC


def leading_minors(matrix):
    a = [list(map(F, row)) for row in matrix]
    assert all(a[i][j] == a[j][i] for i in range(len(a)) for j in range(len(a)))
    determinant = F(1)
    minors = []
    while a:
        pivot = a[0][0]
        assert pivot > 0
        determinant *= pivot
        minors.append(determinant)
        a = [[a[i][j] - a[i][0]*a[0][j]/pivot for j in range(1,len(a))]
             for i in range(1,len(a))]
    return minors


def root_interval(n):
    den = 10**12
    low = isqrt(n*den**2)
    return F(low, den), F(low+1, den)


def main():
    hab, hbc, q = H_AB, H_BC, Q_AC
    bits = list(product(range(2), repeat=3))
    h = [[(k == z)*hab[2*i+j][2*x+y] + (i == x)*hbc[2*j+k][2*y+z]
          for x,y,z in bits] for i,j,k in bits]
    diff = [[h[u][v] - (j == y)*q[2*i+z][2*x+k]
             for v,(x,y,z) in enumerate(bits)] for u,(i,j,k) in enumerate(bits)]
    assert leading_minors(q) == [83,797,1324,808]
    minors = leading_minors(diff)
    pivots = [a/b for a,b in zip(minors,[1]+minors[:-1])]
    assert min(pivots) > 28
    assert sum(q[i][i] for i in range(4)) == 1004
    row_bound = sum(max(sum(map(abs,row)) for row in a) for a in (hab,hbc))
    assert row_bound < 3_000_000

    # Evaluate each expectation <v|H|v> as a+b sqrt(7) (or sqrt(5)).
    # Each unnormalized ket is x + sqrt(n) y for integer vectors x,y.
    def polynomial(n, x, y):
        bilinear = lambda u,v: sum(a*b*h[i][j] for i,a in enumerate(u)
                                   for j,b in enumerate(v))
        return bilinear(x,x)+n*bilinear(y,y), 2*bilinear(x,y)
    v0,v7 = polynomial(7,[4,1,0,0,0,-4,-9,4],[0,0,-1,0,1,0,0,0])
    w0,w5 = polynomial(5,[-12,0,4,3,-8,-18,0,3],[0,1,0,0,0,0,1,0])
    c0 = F(v0,4*12**2) + F(3*w0,4*24**2)
    c7,c5 = F(v7,4*12**2),F(3*w5,4*24**2)
    assert (c0,c7,c5) == (F(18058061,1152),-F(652393,144),-F(111037,64))
    assert c0 + c7*root_interval(7)[0] + c5*root_interval(5)[0] < -190

    # The endpoint of the interval for s is 1/2. There 1/(ab) equals
    # x^3+x+1/x+1/x^3, x=2^(1/4). Use an exact fourth-root bracket.
    lo, hi = F(11892,10000), F(11893,10000)
    assert lo**4 < 2 < hi**4
    assert hi**3+hi+1/lo+1/lo**3 < F(431,100)
    eps = F(3,10**12)
    root_w = F(1733,10**9)
    assert root_w**2 > eps
    penalty = 2*3_000_000*8*(eps+root_w) + 2*1004*root_w
    assert penalty < 84 and -190 + penalty < -F(1004,10)
    print("PASS: dual witness with the published matrices; all eight pivots > 28.")
    print("PASS: exact radical expectation; readout K < 8 and witness penalty < 84.")


if __name__ == "__main__":
    main()
