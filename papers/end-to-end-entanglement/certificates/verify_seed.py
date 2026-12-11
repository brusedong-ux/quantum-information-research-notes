"""Rational certificate for Tabia et al., Eq. (6). Standard Python only."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


# Computational basis order is A,B,C, with the left bit most significant.
H_AB = [[386, 20843, 14613, 10167],
        [20843, 82818, 59229, -4321],
        [14613, 59229, -386, -20843],
        [10167, -4321, -20843, -82818]]
H_BC = [[167560, 16111, 218479, 374947],
        [16111, 16662, 23681, 75595],
        [218479, 23681, 362046, 507413],
        [374947, 75595, 507413, 1029220]]
Q_AC = [[83, 211, -169, 44],
        [211, 546, -436, 114],
        [-169, -436, 350, -92],
        [44, 114, -92, 25]]


def partial_transpose(matrix):
    return [[matrix[2*(i//2)+j%2][2*(j//2)+i%2] for j in range(4)]
            for i in range(4)]


def positive_definite(matrix):
    """Exact symmetric elimination: positivity of all successive pivots."""
    a = [[F(entry) for entry in row] for row in matrix]
    while a:
        pivot = a[0][0]
        if pivot <= 0:
            return False
        a = [[a[i][j] - a[i][0]*a[0][j]/pivot for j in range(1, len(a))]
             for i in range(1, len(a))]
    return True


def main():
    W = partial_transpose(Q_AC)
    bits = list(product(range(2), repeat=3))
    H = [[(c == w)*H_AB[2*a+b][2*u+v] + (a == u)*H_BC[2*b+c][2*v+w]
          for u, v, w in bits] for a, b, c in bits]
    difference = [[H[i][j] - (b == v)*W[2*a+c][2*u+w]
                   for j, (u, v, w) in enumerate(bits)]
                  for i, (a, b, c) in enumerate(bits)]
    assert positive_definite(Q_AC) and positive_definite(difference)
    assert sum(Q_AC[i][i] for i in range(4)) == 1004
    norm_bound = sum(max(sum(map(abs, row)) for row in op) for op in (H_AB, H_BC))
    assert norm_bound < 3_000_000

    den = 10**9
    def root_lower(n):
        return F(isqrt(n*den**2), den)

    a7, a5 = root_lower(7), root_lower(5)
    v = [F(x)/12 for x in (4, 1, -a7, 0, a7, -4, -9, 4)]
    w = [F(x)/24 for x in (-12, a5, 4, 3, -8, -18, a5, 3)]
    rho = [[(v[i]*v[j] + 3*w[i]*w[j])/4 for j in range(8)] for i in range(8)]
    # The exact kets are unit vectors. Each truncated ket differs in two
    # entries by at most 1/(12*den), hence the trace-norm error is <3/den.
    err = F(3, den)
    mean = sum(H[i][j]*rho[j][i] for i in range(8) for j in range(8))
    assert mean + norm_bound*err < -190
    ab = [[sum(rho[2*i+c][2*j+c] for c in range(2)) for j in range(4)]
          for i in range(4)]
    bc = [[sum(rho[4*a+i][4*a+j] for a in range(2)) for j in range(4)]
          for i in range(4)]
    for marginal in (ab, bc):
        pt = partial_transpose(marginal)
        for i in range(4):
            pt[i][i] -= F(1,100)
        assert positive_definite(pt)
    assert err < F(1,100)
    b = [[sum(ab[2*a+i][2*a+j] for a in range(2)) for j in range(2)] for i in range(2)]
    diameter_sq = (b[0][0]-b[1][1])**2 + 4*b[0][1]**2
    assert F(51,100)**2 < diameter_sq < F(74,100)**2
    assert 2*err < F(1,100)
    print("PASS: seed AB and BC are PPT; 1/2 < spectral diameter of B < 3/4.")
    print("PASS: Q>0, H-W>0, tr Q=1004, tr(H chi)<-190 by rational bounds.")
    print("Every compatible AC has minimum partial-transpose eigenvalue < -190/1004.")


if __name__ == "__main__":
    main()
