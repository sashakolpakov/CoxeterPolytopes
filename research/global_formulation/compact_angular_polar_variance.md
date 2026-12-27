# Gaussian moments of a maximizing cone

This proposed [row family](compact_angular_polar_variance.py) uses the
same incenter, energies and maxima as
[polar sections](compact_angular_polar_sections.md). It adds no variables.
The scope is compact Coxeter chambers in dimensions nine and ten, with
dimension eight for control, all labels and all 26 free feature prices.
The rows have yet to be validated and reviewed. They give no exclusion
on their own.

## An energy correction

Let \(p\) be a vertex of a \(q\)-face \(F\), \(q\ge3\), retained by
connected walls \(S\) of type \(T\) inside a component \(D\) of the
vertex. We use the incidences with \(j=|D|-|T|\le1\). The inward edge
directions of \(F\) at \(p\) split orthogonally into entire spherical
components outside \(D\) and, if \(j=1\), one further ray. Treat that
ray as an \(A_1\). Write \(U\) for any of these block occurrences.

Use a unit timelike vertex, the original center \(z\), its height
\(H=-z\cdot p\), and \(\delta=-z^2\). For walls \(S\) put
\(e_S=f_S^\top G_S^{-1}f_S\), where \(f_i=-z\cdot n_i\) and \(n_i\)
are outward unit wall normals. Put \(W=\delta+e_S\) and \(x=W/H^2\).
The projection of \(z\) into the span of \(F\) is \(H(p+v)\) with
\(v\) tangent at \(p\), of squared norm \(1-x\). Write \(v_U\) for
the component in block \(U\), and \(E_U=H^2\|v_U\|^2\). Then
\[
     W+\sum_U E_U=H^2 .
\]
For an outside component \(E_U=e_U\). For the extra ray released at
node \(i\) it is \(X_i^2=e_D-e_S\), by projection onto the unit dual.

Let \(C\) be the tangent directions having nonnegative product with
every inward edge direction, the antipode of the maximizing cone.
Let \(P\) and \(P'\) be its probabilities in the uniform tangent law
and the isotropic Klein chart orientation respectively. Both laws are
centrally symmetric. Put \(b=(q-1)/2\), \(\tau=(2P)^{-1/b}\). For
uniform unit \(\xi\) conditioned to lie in \(C\) set
\(m=\mathbb E[(v\cdot\xi)^2\mid C]\).
The [chart density](compact_angular_higher_signs.md#how-the-orientation-changes)
is \(x^b(x+(v\cdot\xi)^2)^{-q/2}\). Indeed Gaussian chart derivatives
on the tangent space have covariance \(I-vv^\top\), of determinant
\(x\) and inverse \(I+vv^\top/x\), and radial integration gives this
density. Jensen's inequality for the negative power gives
\[
   2WP'\ \ge\
   H^2\frac{x^{1+b}}{[\tau (x+m)^{q/(q-1)}]^b}.                 \tag{1}
\]

For a standard Gaussian \(g_U\) in each block, condition on its signs
in that block. Let \(A_U\) bound the squared norm of its conditional
mean and \(C_U\) bound the largest eigenvalue of its conditional raw
second moment. Both can be capped by the rank \(r_U\), since the
conditional squared radius still has mean \(r_U\). Let \(\bar A_r\)
be the maximum bound at rank \(r\). The conditional Gaussians of the
blocks are independent. Their joint radius is independent of the
direction and has mean square \(q\). Expanding the square and using
\[
 2\sqrt{A_U E_U A_V E_V}\le A_V E_U+A_U E_V
\]
on each cross term gives
\[
 H^2m\le\sum_U c_U E_U,\qquad
 c_U=\frac{C_U+\sum_{V\ne U}\bar A_{r_V}}q\le1.                \tag{2}
\]
The sum excludes just the designated occurrence.

Write \(p_U^+\) for an upper probability of the block cone and
\(\bar p_r\) for its maximum over rank \(r\). The product law gives
\[
 \tau_U^-=(2p_U^+\prod_{V\ne U}\bar p_{r_V})^{-1/b}\le\tau.
\]
Choose \(0\le d_U\le \tau_U^-(1-c_U^{q/(q-1)})\). Convexity of the
power \(q/(q-1)\), with weights \(x,E_U/H^2\) summing to one,
now gives
\[
 H^2\tau(x+m)^{q/(q-1)}
 \le \tau H^2-\sum_U d_U E_U
 = W+(\tau-1)H^2+\sum_U(1-d_U)E_U .                           \tag{3}
\]
This inequality uses the shape of the cone. The earlier two-cap
comparison pays \(W+(\tau-1)H^2\) in the denominator of (1).
Keep both comparisons.

## The Gaussian constants

In one complete block let \(u_i\) be the inward unit rays, \(K\)
their Gram, and \(p_0\) the probability of \(g\cdot u_i\ge0\) for all
\(\,i\). Let \(p_i,p_{ij}\) be the polar probabilities after deleting
the indicated nodes from the **wall diagram**, taking products over
components and one for the empty diagram. These are exactly the
probabilities on the corresponding boundary subspaces. Indeed the
subspace perpendicular to the omitted rays is the span of the remaining
simple normals. The projected surviving rays pair with these normals
as their negative duals up to positive factors, hence give the sign
test for the smaller diagram. The
[solid-angle formula](compact_angular_polar_cost.md#a-factor-for-each-spherical-component)
gives the product of \((d-1)/d\) over the fundamental degrees.

Integrating the Gaussian density \(\phi\) by parts on the cone with
outward conormals \(-u_i\) gives
\[
   \mu=\mathbb E[g\mid C_U^{\rm cone}]
        =\frac{\sum_i p_i u_i}{\sqrt{2\pi}\,p_0}.
\]
In fact \(-\nabla\phi=g\phi\), and the boundary density is
\((2\pi)^{-1/2}\) times the lower-dimensional Gaussian density.
For the second moment integrate the derivative of \(g\phi\) instead.
The interior identity contributes \(I\). On boundary \(i\) use the
first moment formula again, now with inward conormal
\((u_j-k u_i)/\sqrt{1-k^2}\), \(k=K_{ij}\). Combining the two
orders of each pair gives
\[
 \mathbb E[gg^\top\mid C_U^{\rm cone}]
 = I+\sum_{i<j}
 \frac{p_{ij}\,[u_i u_j^\top+u_j u_i^\top
              -k(u_i u_i^\top+u_j u_j^\top)]}
      {2\pi p_0\sqrt{1-k^2}} .
\]
All boundary terms at infinity vanish by Gaussian decay.

Use \(A_U\ge\|\mu\|^2\). For the second estimate replace the two
cross products by \(u_i u_i^\top+u_j u_j^\top\) in positive
semidefinite order. Put
\[
 w_i=\sum_{j\ne i}\frac{p_{ij}}{2\pi p_0}
                         \sqrt{\frac{1-K_{ij}}{1+K_{ij}}}.
\]
The resulting correction is \(\sum_i w_i u_i u_i^\top\). Its nonzero
eigenvalues are those of \(K\operatorname{diag}(w)\), so
\(C_U=1+\max_i\sum_j K_{ij}w_j\) suffices by nonnegativity of \(K\).
For the extra ray these formulas give \(A_U=2/\pi,\ C_U=1\).

A full dihedral block of label \(a\ge5\) has
\(2/5\le p_0=(a-1)/(2a)<1/2\) and \(k=\cos(\pi/a)\ge4/5\).
Here the squared mean norm is \((1+k)/(4\pi p_0^2)\) and the row
sum estimate is \(1+\sqrt{1-k^2}/(2\pi p_0)\). Use \(1+k\le2\),
\(\sqrt{1-k^2}\le3/5\), the lower probability \(2/5\) in these
two upper bounds, and \(p_U^+=1/2\) for (3). A dihedral subdiagram
of label at least five inside a higher rank spherical component has
label exactly five. All its transverse probabilities use that value.

The code uses the [dual enclosures](compact_angular_dual.md) for
\(\pi\) and \(K\). In \(w_i\) use the lower endpoint for \(K_{ij}\)
and round the square root upward. For the mean square and row sums
use upper Gram entries. Round both moment bounds up on the grid
\(10^{-6}\), capping by rank. Bound \(\tau_U^-\) downward and
\(c_U^{q/(q-1)}\) upward on the same grid by comparing integer
powers, then round \(d_U\) downward.

## Shared LP rows and control

In a block of [polar sections](compact_angular_polar_sections.md)
with rank partition \(L\), containing component \(D\) and retained
type \(T\), let \(Y=\sum 2WP'\), \(B=\sum W\). Keep the existing
upper estimate \(A\ge\sum(\tau-1)H^2\) from equation (3) of that
note. Put \(A'=A+\sum_{F,p}\sum_U(1-d_U)E_U\). Apply the tangent
of \(s^{1+b}\) at \(t^2\) to (1), taking \(s=x/[\tau(x+m)^{q/(q-1)}]\).
Multiplying by the positive denominator and using (3) yields
\[
 Y-\big((1+b)t^{q-1}-bt^{q+1}\big)B+bt^{q+1}A'\ \ge\ 0 .
\]
Use the same grid \(t=i/8\), \(2\le i\le8\). Omit a block if
every \(d_U\le1\), when these rows follow from the previous ones.

With \(k\) labelled subsets of type \(T\) in \(D\), each outside
type \(U\) contributes \(k\) times the ordered rank-pair charge
of \(U\) against \(D\). Equal types count distinct occurrences in
both orders. For the extra ray sum the measured axis squares over
the \(k\) deleted nodes. Subtract this same sum from \(k\) times
the count plus energy of \(D\) to obtain \(B\). Every bound is
invariant under consistent relabelling and uses the original
normalization.

For example, if all released blocks are rays, then \(\tau=4\) and
the exact \(c_U=(1+(q-1)2/\pi)/q\). Even after rounding, all
\(d_U>1\) for \(3\le q\le9\). For \(q\ge4\) one can already use
\(c_U^{q/(q-1)}\le c_U\) and \(2/\pi<0.637\). For \(q=3\),
\(c_U<0.759\) gives \(c_U^{3/2}<0.662\). This strictly improves
the local denominator whenever released energy is positive. The
correction contains energy terms even on the zero ordinary mass
face. If \(W\) also vanishes, (1) gives no positive lower bound
there. No global strict gap is inferred from this example.

The proposed control computes the true dimension-eight projection
total \(2\sum_F W_F\) once per retaining type and intersects all
old and new bounds on each shared maximum variable. It fills the
resulting intervals to the exact total in the fixture field and
checks every such row. The other parent constraints on maxima use
only these totals. The control tests compatibility of the split
without Gaussian quadrature.
