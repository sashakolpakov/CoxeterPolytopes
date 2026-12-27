# Two opposite walls at the same vertex

## The common part of two residuals

Use the [edge normalization](compact_edge_squares.md) at the same
vertex with the same height functional as in the [common
LP](compact_wall_flow.md#which-chambers-enter). In this comparison
the centre drops out. Let \(i,j\) be two different edges. Define
\[
 K=U_i\cdot U_j,\qquad
 B=R_i\cdot U_j,\qquad B'=R_j\cdot U_i,\qquad C_*=R_i\cdot R_j,
 \qquad \alpha=K/(1-K^2).
\]
Each scaled closing wall has the form
\(\ell_i c_i=t_i p-U_i-R_i\) with \(R_i\perp U_i\).
For \(k\ne i\), \(R_i\cdot n_k=-\ell_i c_i\cdot n_k\ge0\).
Project \(R_i,R_j\) off the span of the two unit duals.
The remainders \(Y_i,Y_j\) lie in the span of all other incident
normals. They have nonnegative products with those normals. The
inverse Gram of the other normals has nonnegative entries, so
\(Y_i\cdot Y_j\ge0\). Hence
\[
 R_i=\frac{B}{1-K^2}(U_j-KU_i)+Y_i,\qquad
 C_*=-\alpha BB'+Y_i\cdot Y_j\ge-\alpha BB'.
\]
The terms \(B,B'\) are nonnegative by the same inverse positivity
on deleting just one incident normal. The decomposition also gives
\[
 b=R_i\cdot n_j\ge0,\quad
 D=d_j^2(1-K^2),\quad V=B-d_j(1-K^2)b\ge0 .
\]
Indeed \(Y_i\) is a nonnegative linear combination of the other old
normals and thus \(Y_i\cdot n_j\le0\). Reverse the indices for
\(b',D',V'\). The scaled contact \(b\) is a linear form in the
existing transverse coordinates,
\[
           b=\sum_{k\ne i} G_{jk}d_k B_{ik}.
\]
Here \(G\) is the original incident Gram.

For distinct closing walls put \(s=t_i t_j\). Acuteness gives
\(s\ge K+B+B'+C_*\). In particular
\(B,B'\le s-K\le1-K\). To see the first two bounds directly, take
the product of \(U_i+R_i\) with \(U_j+R_j\). Omitting either residual
can only decrease it because each residual is a nonnegative
combination of incident normals and both full spatial vectors have
nonnegative products with them. For a common closing wall
\((K+B)(K+B')=1\) by the two normalizations of its spatial vector.
Thus \(BB'\le(1-K)^2\) in either case, by AM–GM for the common wall.
Consequently
\[
   C_*\ge-\frac{K(1-K)}{1+K},\qquad
   C_*\ge-\frac{K}{2(1+K)}(B+B').
\]
These two inequalities remain bounded as \(K\) tends to one.

## Paying for a negative product by the edge lengths

Assume the two opposites are distinct. If \(b=0\) or \(b'=0\)
then \(BB'\le(1-K)(V+V')\). Suppose both contacts are positive.
Each retained contact is at least \(1/2\) in unit normals. Thus
\(b\ge\ell_i/2\). The decomposition gives
\[
  |R_i|^2\ge B^2/(1-K^2)\ge Db^2,\qquad
  (4-D)b^2\ge\ell_i^2-|R_i|^2=1-t_i^2>0.
\]
In particular \(D\ge4\) excludes this alternative. Otherwise
\[
       B\ge\frac{d_j(1-K^2)}{\sqrt{4-D}}\sqrt{1-t_i^2}.
\]
Let \(\gamma\) be a lower bound for the smaller of this coefficient
and the reversed one. To bound \(z=B+B'\) above, use
\[
 z-\alpha z^2/4\le s-K,\quad z\le2(1-K).
\]
The left side increases on that interval, whence
\[
    z\le\frac{2(s-K)}{1+\sqrt{1-\alpha(s-K)}}
       \le H(s-K),\qquad H=\frac{2}{1+1/\sqrt{1+K}} .
\]

Choose any \(0<c<h<1\) satisfying
\[
   \big(c+\sqrt2(h-c)\big)^3\le c,\qquad
   2\gamma\sqrt{1-h^2}>H(h^2-K),\qquad c^2\ge K .
\]
Set \(a^2=((t_i-c)^2+(t_j-c)^2)/2\).
Then \(s\le(c+a)^2\). If \(a<h-c\), convexity gives
\[
      \sqrt{1-t_i^2}+\sqrt{1-t_j^2}\ge2\sqrt{1-(c+a)^2}.
\]
Indeed one can replace \(t\) by \(c+|t-c|\) before applying
Jensen to \(y\mapsto\sqrt{1-(c+\sqrt y)^2}\) on
\([0,2(h-c)^2]\). For \(y>0\) the sign of the second derivative
is the sign of \(c-(c+\sqrt y)^3\). The function is continuous
at zero. This contradicts the bounds on \(z\). Thus \(a\ge h-c\).
It follows that
\[
 BB'\ \le\ L\,((t_i-c)^2+(t_j-c)^2),\qquad
 L=\frac{H^2}{8}\max\left\{
       \left(\frac{h^2-K}{h-c}\right)^2,
       \left(\frac{1-K}{1-c}\right)^2\right\}.
\]
For \(a\le1-c\) use \(4BB'\le H^2((c+a)^2-K)^2\)
and convexity of \(a+2c+(c^2-K)/a\) on \([h-c,1-c]\).
For larger \(a\) use \(s\le1\).

All alternatives therefore give the single LP inequality
\[
 C_*+\frac{K}{1+K}\big(V+V'+(1-K)J\big)
       +\alpha L\,\big((t_i-c)^2+(t_j-c)^2\big)\ge0 .
\]
Here \(J\) is the indicator of one common opposite. The row uses
only the existing moments. If either of the two projected squares
\(D,D'\) is at least four, take the last coefficient zero.
The proof applies to any spherical component and arbitrary disjoint
distances.

## Inserting the rows

Use all the occupations of an old type in the
[full compact scope](compact_wall_flow.md#which-chambers-enter).
Their labelling agrees with the [edge model](compact_edge_squares.md).
The squares and products are observed before summing. Thus every
constant on the right multiplies the corresponding mass. For \(J\)
take the old mass minus the distinct-opposite count and allow a
further copy of the old mass absent from the frame partition. The
allowance vanishes on every chamber and keeps the parent's
zero-deficit reference. Every old row, every equality and all 26
free corner potentials remain.

The [implementation](compact_opposite_products.py) bounds \(K\)
by an interval \([k,K_+]\) and the dual lengths by the original
Gram enclosures. The coefficient of \(V+V'\) rounds up using
\(K_+/(1+K_+)\), that of \(J\) using \(K_+(1-k)/(1+K_+)\).
Use the lower estimate of \(D\), or one if larger, on the coefficient
\(1-D\) in
\[
      V=(1-D)B+d_j(1-K^2)
                 \sum_{l\ne i,j}(-G_{jl})d_l B_{il}.
\]
All transverse entries here are nonnegative. The tests of the
two signs \(b,V\) also allow one unit of the coefficient grid in
the direction of \(B\). For the length test use \(K_+\) in
\(\alpha,H\), use \(k\) in each subtracted correlation and round
\(\gamma\) down. Every chosen \(c,h\) passes the two displayed
tests by rational inequalities; a failed choice supplies no cut.
The unbounded dihedral family uses only the first two uniformly
bounded estimates. The frame table still ranges over all 61 cases.

For a [regression](../../scripts/run_compact_opposite_products.py),
at every vertex of the compact eight-dimensional example obtain
each opposite from the actual adjacent vertex. Reconstruct \(R_i/d_i\)
in the input field and compute the length in two ways, once from
the normal and once from the endpoints. Test all pairs, including
coincidences. The rational test point rounds the tangents and
transverse entries down on the \(2^{-66}\) grid and the signed
products up with \(2^{-46}\) extra. These rational tests check the
formulas separately from the proof of the uniform lift. The model
uses the original moments and the stated outward coefficients.

A separate check exercises a negative product. Use two old
directions with \(K=1/2\), a simple contact to the other old wall
at each end, \(r=7/25,\ t=24/25,\ \ell^2=4r^2/3\). The residuals
are \(\ell n_j/2,\ell n_i/2\), so \(B=B'=r/2\) and
\(C_*=-\ell^2/8\). The remaining two old contacts and the contact
between the opposite walls are all disjoint. This tests a local
Gram calculation only.
