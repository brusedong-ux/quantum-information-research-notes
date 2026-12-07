# Independent all-purity graph test on the high side

Fix \(1/2\le P<1\), \(D=2(1-P)\), \(R=\mathcal U(P)/D\), and
\(q_c=\log 2/\log(2/R)\). Thus \(1<q_c<2\) and
\(2^{1-q_c}=R^{-q_c}\). For a state with three or four positive cross
edges set \(x_i=C_i^2/D,\ T=\sum_i x_i\). If \(T\le1\), its moment at
\(q_c\) is at most one. Otherwise \(1<T\le R\). Let \(E=\max_i x_i\)
and let \(m\le1\) be a spectral cap on \(E\).

If \(E\le R/2\) then \(\sum x_i^{q_c}\le(R/2)^{q_c-1}R=1\).
Otherwise \(E>T/2\). For \(1<q<2\) and \(0\le a\le1\),
\[
1-a^q-(1-a)^q\ge4(1-2^{1-q})a(1-a).
\]
Indeed putting \(a=(1+v)/2\) gives an even-power expansion of
\(a^q+(1-a)^q\) with nonnegative coefficients in \(v^2\); its chord
between zero and one is an upper bound. Continuity handles the endpoints.
Pack all entries except \(E\) into one. Since
\(E(T-E)\ge m(T-m)\) and \(T\le R\), it suffices to have
\[
\frac{T^2-1}{4m(T-m)}\le1-R^{-2}.
\]
Here the ratio \((1-T^{-q})/(1-R^{-q})\) is increasing in \(q\):
its logarithmic derivative is \(a/(e^{qa}-1)-b/(e^{qb}-1)\)
with \(a=\log T\le b=\log R\). At fixed \(0<m<1\),
\((T^2-1)/(T-m)\) increases with \(T\); its derivative has
numerator \((T-m)^2+1-m^2\).

Use the ordered Schmidt probabilities \(\lambda_1\ge\cdots\ge\lambda_4\).
Write \(t=1-\lambda_1,\ p=\lambda_2/t,\ z=\lambda_3/(\lambda_3+\lambda_4)\)
and \(f=[1+p^2+(1-p)^2(z^2+(1-z)^2)]/2\).
Then \(D=4th,\ h=1-tf=(1+\sqrt{1-D f})/2\).
The smaller root \(t\le1/2\) applies since \(\lambda_1\ge P\).
The manuscript's bound on an individual edge gives the exact cap
\[
m=\frac{4(\sqrt{\lambda_1\lambda_2}+\sqrt{\lambda_3\lambda_4})^2}{D}
 =1-(1-p)w,\qquad
w=\frac{1-t(1-p)-2\sqrt{(1-t)t p z(1-z)}}h.
\]
In particular \(D-Dm\ge4\lambda_1\lambda_3\); the difference is
\(4[(\sqrt{\lambda_1\lambda_4}-\sqrt{\lambda_2\lambda_3})^2+
\lambda_2\lambda_4]\), proving \(w>0\) if \(p<1\).

The residual estimates are \(D(T-1)\le\min\{(1151/100)\lambda_2\lambda_3,
6\sqrt{\prod\lambda_i},9D^2/50\}\). The spectral coefficient in the
first bound is justified as follows. For positive determinant and positive
excess use the notation \(g,r\) from Appendix A of the source manuscript;
\(gr=(\sum C_i^2-D)/(\lambda_2\lambda_3)\). For \(r\le\sqrt3\),
\(gr\le6\sqrt3\). For \(r\ge\sqrt3\), once \(gr>23/2\) the subsequent
root estimates in Appendix A use only this condition, and give
\(g\le12-4\sqrt3-(r+r^{-1}-2)\), hence \(gr\le60-28\sqrt3<1151/100\).
The case \(gr\le23/2\) is already below this constant. Continuity covers
zero Schmidt determinant. The case \(p=1\) forces \(T\le1\).

Consequently \(T\le1+(1-p)D J\), where one may use the smallest of
\[
\frac{(1151/100)pz}{16h^2},\quad
\frac{6}{16h^2}\sqrt{\frac{(1-t)pz(1-z)}{t}},\quad
\frac9{50(1-p)} .
\]
Taking this upper bound for \(T\) in the test above, then cancelling
the common \(D(1-p)>0\), gives the regular inequality
\[
 J\,[2+D(1-p)J]\ \le\
 4 M m(w+D J),\qquad M=(1-R^{-2})/D.
\]
Its left-hand side divided by \(w+DJ\) increases with \(J\), so it
is sufficient to insert the upper bound for \(J\) on both sides.
In the manuscript's purity parameter \(\gamma\), put \(G=16+10\gamma-2\gamma^2+
3\gamma^3\), \(F=4(2+\gamma)^2\). Then \(R=F/G,\ D=\gamma G/[2(2+\gamma^2)^2]\),
and the regularized \(M=6(2+2\gamma-\gamma^2)(F+G)(2+\gamma^2)^2/(F^2G)\).
The numerator and denominator factors are individually increasing on
\([0,1/2]\). No monotonicity of \(M\) is assumed in the independent code.

The companion independent.py covers \((\gamma,p,z)\in[0,1/2]\times
[1/3,1]\times[1/2,1]\) by dyadic interval subdivisions; physical high
purity gives \(\gamma<1/2\). It discards out-of-band spectra and boxes
with \(m\le R/2\), and checks the regular inequality on the rest.
Every enclosure is rounded outwards at integer scale \(2^{40}\).
Run with a standard Python interpreter: 18,990 terminal boxes, depth 21.
This proves the critical-power estimate on the entire high interval,
including the simultaneous \(D\to0,\ p\to1\) limit.
