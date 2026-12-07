# Refinement of the three/four-edge graph bound

**Statement.** Let \(\lambda_1\ge\cdots\ge\lambda_4\) be the Schmidt
probabilities of a pure four-qubit state on the \(2|2\) cut, let
\(D=2(1-\sum\lambda_i^2)\), and suppose at least three cross-system
two-qubit concurrences are strictly positive. Then
\[
 Y_2-D\le(60-28\sqrt3)\lambda_2\lambda_3,\qquad Y_2=\sum_i C_i^2 .
\]
This statement retains spectral anisotropy: in particular, the fourth-order
excess vanishes with the product of the second and third Schmidt probabilities.

**Inputs.** Use Appendix A of the companion concurrence manuscript, namely
the trace, centered spin-flip, determinant and root estimates used to prove
\(Y_2-D\le(15-7\sqrt3)D^2/16\). The following traces the part of that
argument needed here and identifies exactly where the refined spectral
conclusion emerges.

First suppose \(Y_2>D\) and all Schmidt probabilities are positive. In the
appendix notation put
\[
 \ell=\sqrt{\prod_i\lambda_i},\quad
 g=(Y_2-D)/\ell,\quad r=\sqrt{\lambda_1\lambda_4/(\lambda_2\lambda_3)},
 \quad J_0=23/2,\quad K=60-28\sqrt3.
\]
Then \(gr=(Y_2-D)/(\lambda_2\lambda_3)\). The trace estimate
\(x\le6-g\) and \(x\ge0\) imply \(g\le6\). For \(r\le\sqrt3\) it follows
that \(gr\le6\sqrt3<K\). For \(r\ge\sqrt3\) and \(gr\le J_0\),
we already have \(gr\le J_0<K\).

It remains to consider \(r\ge\sqrt3\) and \(gr>J_0\).
Retain the orientation of the two perfect edge matchings \(X,Z\) in that
appendix; \(X\) has both edges positive and \(Z_q\) is the normalized
squared sum over the other matching. The invariant estimates there give
\[
 q_i\ge8(r+r^{-1})-8+g-Z_q,\quad i\in X,\qquad q_i=C_i^2/\ell.
\]
For three positive edges \(Z_q\le4(6-g)^2/(3g)\); for four positive edges
\(Z_q<9/2\). Substitution of \(gr>J_0\) yields, respectively,
\[
 q_i>(8-48/J_0)r+(8-J_0/3)/r+8,\qquad
 q_i>8r+8/r-25/2+g .
\]
For the first bound use \(6\ge g>J_0/r\) and the monotonicity of
\(-g/3-48/g\) on this interval. Put \(k_*=4\sqrt3,\ c_*=12-k_*\).
The displayed estimates imply both
\(q_i\ge5(6-g)\) and \(q_i\ge9(c_*-g)\). For three edges, set
\(A=8-48/J_0,\ B=8-J_0/3\); then
\(4A(B+5J_0)>22^2,\ 4A(B+9J_0)>38^2\). For four edges use
\(32(8+6J_0)>(85/2)^2,\ 32(8+10J_0)>(25/2+9\cdot5.1)^2\) and
\(c_*<5.1\).

In the loss variables of Appendix A, \(x\le6-g\) now gives \(q_i\ge5x\).
Applying its pointwise root/determinant estimate at that argument gives
\(D_i\ge(3x+k_*a)/2\) on each \(i\in X\). Inserting their sum into the
trace estimate gives \(g\le12-x-k_*(a+b)\le c_*-x\), since \(a+b\ge1\).
Now \(q_i\ge9(c_*-g)\ge9x\); the sharpened pointwise loss estimate
at that argument gives \(D_i\ge3x/2+(3+k_*/2)a\). These two pointwise
implications depend only on \(x,a,q_i\), not on the purity or on the
graph-gap threshold. Finally the determinant estimate and the invariant
bound \(H\le16+4x+8a\) give, with \(j=r+r^{-1}-2\),
\[
 g\le3H/4-j-D_X-k_* b\le12-k_*(a+b)-j\le c_*-j .
\]
Multiplying by \(r\) and completing the square yields
\[
 gr\le(14-4\sqrt3)r-r^2-1\le(7-2\sqrt3)^2-1=K .
\]
The assumption \(Y_2-D>(15-7\sqrt3)D^2/16\) in the old proof was used
to infer \(gr>J_0\) before this sequence of inequalities. The sequence
therefore proves the above spectral claim under its weaker hypothesis
\(gr>J_0\).

If \(Y_2\le D\), the conclusion is immediate. For rank-deficient states,
normalized invertible Schmidt matrices approximate the pure state while
preserving at least three strictly positive cross edges in a neighborhood,
by continuity of concurrence. Taking the limit establishes the same bound.
