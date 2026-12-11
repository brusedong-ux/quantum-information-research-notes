"""Exact four-site test of the two-register alternative, using integer spin amplitudes.

The endpoints are classical orthogonal flags. Each flag selects one of two
complex pure code states (U+ + i k U-)/sqrt(2), with k = +/- 1. The opposite
flags produce different physical Y coherences at both outer edges. All 16
Pauli coefficients on each retained bond and all one-site Pauli coefficients
conditioned on each boundary flag are checked. No external packages are required.
"""
from fractions import Fraction as F
from itertools import product
from math import prod

sites = [(4, 3, 5), (12, 5, 13), (15, 8, 17), (24, 7, 25)]
angles = [(1, 0, 1), (12, 5, 13), (3, 4, 5), (0, 1, 1)]
m = len(sites)
D = prod(u[2] for u in sites)
single_dim = 1 << m
dimension = single_dim**2
edge_norm = 16 * D**4 * prod(a[2] for a in angles)**2
rs = [F(p*p-q*q, h*h) for p, q, h in sites]
xs = [F(2*p*q, h*h) for p, q, h in sites]
paulis = "IXYZ"


def mask(site):
    return 1 << (2*m-1-site)


def codes():
    """Unnormalized real product strings with the common denominator D omitted."""
    plus = [prod((q if v & (1 << (m-1-i)) else p) for i, (p,q,h) in enumerate(sites))
            for v in range(single_dim)]
    minus = [(-1)**v.bit_count() * a for v, a in enumerate(plus)]
    return plus, minus


def rotated_amplitudes(flag_l, flag_r, t, corrected):
    p, q = codes()
    real, imag = [0]*dimension, [0]*dimension
    for l, r in product(range(single_dim), repeat=2):
        sgn = -1 if corrected and t and r.bit_count() % 2 else 1
        ix = l*single_dim+r
        real[ix] = sgn*(p[l]*p[r]-flag_l*flag_r*q[l]*q[r])
        imag[ix] = sgn*(flag_r*p[l]*q[r]+flag_l*q[l]*p[r])
    # In the singly occupied pair (10,01), the sine entries pick up a sign
    # for every occupied spin strictly between the two sites in physical order.
    for j, (a,b,h) in enumerate(angles):
        left, right = mask(j), mask(m+j)
        middle = (left-1) ^ (2*right-1)
        for v in range(dimension):
            if bool(v & left) == bool(v & right):
                real[v] *= h
                imag[v] *= h
            elif v & left:
                alt = v ^ left ^ right
                g = b*(-1)**((middle & v).bit_count())
                for w in (real, imag):
                    x,y = w[v],w[alt]
                    w[v],w[alt] = a*x+g*y, -g*x+a*y
    for v in range(dimension):
        if (v % single_dim).bit_count() % 2 != t:
            real[v]=imag[v]=0
    return real,imag


def expectation(v, physical_ops):
    """Real numerator of a Pauli-string mean on an unnormalized complex ket."""
    re, im = v
    xmask = sum(mask(j) for j,P in physical_ops if P in 'XY')
    zmask = sum(mask(j) for j,P in physical_ops if P in 'YZ')
    ycount = sum(P=='Y' for j,P in physical_ops)
    out = 0
    for i in range(dimension):
        k = i ^ xmask
        phase = (ycount+2*(i & zmask).bit_count()) % 4
        a = re[k]*re[i] + im[k]*im[i]
        b = re[k]*im[i] - im[k]*re[i]
        out += (a,-b,-a,b)[phase]
    return out


def main():
    def all_branches(corrected):
        return [(a,b,rotated_amplitudes(a,b,t,corrected))
                for a,b,t in product((1,-1),(1,-1),(0,1))]

    branches = all_branches(True)
    def mean(ops, branch_list=branches):
        return F(sum(expectation(v,ops) for a,b,v in branch_list),edge_norm)
    assert mean(()) == 1
    for j, col in ((0,0),(m-1,1)):
        for flag in (1,-1):
            selected=[entry for entry in branches if entry[col] == flag]
            target_y=-flag*xs[j]*prod(rs[i] for i in range(m) if i!=j)
            for P,target in zip(paulis, (1,0,target_y,rs[j])):
                assert 2*mean([(j,P)],selected) == target
    for j in range(m-1):
        a,b,h=angles[j]
        c,d,g=angles[j+1]
        cosine=F(a*c+b*d,h*g)
        axial = {'I':1,'Z':rs[j]}
        axial_next = {'I':1,'Z':rs[j+1]}
        for P,Q in product(paulis, repeat=2):
            target = axial.get(P,0)*axial_next.get(Q,0)
            if (P,Q)==('X','X'):
                target=xs[j]*xs[j+1]*cosine
            assert mean([(j,P),(j+1,Q)]) == target
    bad=all_branches(False)
    def yz(branch_list):
        return F(sum(b*expectation(v,[(m-1,'Y')]) for a,b,v in branch_list),edge_norm)
    assert yz(branches)==-xs[-1]*prod(rs[:-1]) and yz(bad)!=yz(branches)
    print("Exact: 48 inner Pauli coefficients and 16 flag-conditioned outer spin means.")
    print("Right <Y Z_C>: corrected =", yz(branches), "; uncorrected =", yz(bad))


if __name__ == '__main__':
    main()
