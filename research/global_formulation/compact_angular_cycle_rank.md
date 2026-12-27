# The number of nonzero products of facet normals

**Proposed inequalities, pending independent review.** In a face \(F\)
of dimension \(d\ge 2\), write \(d+b\) for its number of facets, \(D\)
for the number of disjoint facet pairs and \(B\) for the number of
ridges whose dihedral angle in \(F\) is less than \(\pi/2\). Then
\[
                  B+D\ \ge\ d+b-1+\max(0,2b-5).             \tag{1}
\]
For example, if \(d=9,\ b=5\) and there are three disjoint
pairs, this gives at least fifteen nonright ridges.
The proof applies to every face of a compact hyperbolic Coxeter
chamber. It requires no Coxeter property of that face.

## The graph and its nullity

Use the intrinsic unit outward facet normals of \(F\) in the
Lorentz space of dimension \(d+1\). Their pairwise products are
nonpositive by [orthogonal projection](compact_angular_ridges.md#passing-to-a-facet).
In detail, project the side normals off the retaining walls.
The inverse of the positive definite retaining Gram matrix is
entrywise nonnegative, so products can only decrease before
normalization. Each resulting normal is spacelike because the
retaining normals together with that side normal have positive
definite Gram matrix. The sides are in bijection with the
facets by simplicity.

Two orthogonal normals give meeting facets. Project an interior
point off the two normals. This adds positive multiples of them,
preserves strict negativity against every other normal and gives
a timelike vector. Normalization now gives a point of both facets.
Consequently the graph joining every pair of normals with nonzero
product has exactly \(B+D\) edges.

The normals span the full Lorentz space. Those at a vertex span
its orthogonal complement, and any remaining normal completes
the span. Thus their Gram matrix has negative index one and
nullity \(b-1\). The graph is connected. Otherwise one nonempty
orthogonal summand would be positive definite. The projection of
an interior point onto it is nonzero and has nonpositive products
with all the normals. Moving the point along this projection
reaches the light cone while every inequality is still strict,
contradicting compactness.

No principal submatrix is positive semidefinite and singular.
For such a submatrix take any nonzero kernel vector. Taking
absolute values cannot increase its quadratic form, so yields
a nonnegative kernel vector. The corresponding combination of
the normals is null and has negative product with an interior
point. Hence it is nonzero and future directed. Its products
with the other normals are nonpositive, giving a feasible ideal
ray, again impossible by compactness.

**Matrix lemma.** Let \(G\) be real symmetric of negative index
at most one, with no singular positive semidefinite principal
submatrix. Suppose the graph of its nonzero off-diagonal entries
is connected, with \(e\) edges and \(v\) vertices. If its nullity
is \(k\ge2\), then
\[
                       e-v+1\ge 2k-3 .
\]

Induct on the number of vertices. If there is a cut vertex,
the principal submatrix deleting it has at most one component
which is not positive definite. Indeed each such component has
a negative direction. There must be one, since an invertible
deletion leaves nullity at most one. Eliminate the other
components by a Schur complement. Only the diagonal at the cut
vertex changes. The remaining graph is connected and its cycle
rank \(e-v+1\) cannot increase. The nullity and negative index
are unchanged. A singular positive semidefinite principal
submatrix in the smaller matrix would give one in the original
matrix by adjoining the eliminated indices and using the same
Schur complement. Induction applies.

Without a cut vertex the graph has at least three vertices
since a single nonzero off-diagonal entry already forces rank
at least one. It has minimum degree at least two. Thus there
is a cycle, sufficient when \(k=2\). For \(k\ge3\) it cannot
be just a cycle. On a cycle, two consecutive coordinates
determine a kernel vector by applying the equation at each
successive node. Hence some vertex has degree at least three.
Deleting it preserves connectivity, reduces cycle rank by at
least two and leaves nullity at least \(k-1\). Apply induction
to this principal submatrix. This proves the lemma.

Using \(e=B+D,\ v=d+b,\ k=b-1\) gives (1), with connectivity
alone sufficient when \(b\le2\).

## The ordinary counts

In the [ordinary link counts](compact_angular_links.md) use
one total \(B_{d,b}\) per existing surplus class for \(3\le d\le n\).
Use the count \(g_0\) of faces in a class and its summed first
differences \(g_i\). The face numbers \(f_j\) are always the sums
within this class. For the one- and two-simplex products, evaluate
these quantities on the known product vectors. By the polar edge
count, \(D=\binom b2 g_0-g_2\) in every exact class, with
\(g_2=0\) in dimension three by Euler's formula. Thus impose
\[
 B_{d,b}\ge \left(d+b-1+\max(0,2b-5)-\binom b2\right)g_0+g_2 .
\]
For the pooled class \(b\ge d\) this substitution is not made.
In all classes \(0\le B_{d,b}\le f_{d-2}\). For \(d\ge5\) also
use the [bound \(B_{d,b}\ge d g_0\)](compact_angular_ridges.md).
If \(r=n-d\), summing over classes gives exactly
\(\sum_T\binom{|T|}{2} M_{r+2,T}\), where \(M_{s,T}\) counts
occurrences of a spherical component \(T\) among retaining
sets of size \(s\). Two released walls give a nonright ridge
precisely when they are in the same component.

## Transferring counts to facets

Within a class count every triple of facets meeting in a
codimension-three face by the number \(j\) of nonright pairs
among the three. Use \(T_j\) for \(j=1,2,3\) and leave
\(T_0=f_{d-3}-T_1-T_2-T_3\ge0\) implicit. Two totals are useful,
\[
   A=T_1+2T_2+3T_3,\qquad C=T_1+3T_2+3T_3 .
\]
The first counts facets of nonright ridges. The second sums
the nonright ridge counts of all facets of all the parents.
Indeed projecting off one of three normals gives a negative
product for the other two exactly when they are joined directly
or through that normal. A triple with two or three bonds yields
three negative products in the three projections. A single bond
yields just one.

For \(d=3\) use \(A=2B_{d,b}\). Otherwise every ridge has
at least \(\ell=d-2+\beta_{d-2}\) facets, using the
[surplus minima](compact_angular_surplus.md#a-bound-for-larger-numbers-of-facets)
\(\beta_i=1\) through four, \(2\) from five through seven
and \(3\) at eight. At fixed surplus a ridge has at most
\(u=d+b-2\) facets, one per remaining parent label. Thus
\[
\begin{aligned}
 \ell B_{d,b} &\le A\le u B_{d,b},\\
 \ell(f_{d-2}-B_{d,b}) &\le 3f_{d-3}-A\le u(f_{d-2}-B_{d,b}).
\end{aligned}
\]
Omit the two upper bounds in the pooled class.

The totals of all three \(T_j\)'s over surplus classes come
directly from ordinary component counts of rank \(s=r+3\).
For a component \(T\) of size \(a\), put
\[
       p(T)=\sum_{\{x,y\}\subset T}(\operatorname{dist}_T(x,y)-1).
\]
Its respective contributions to the three totals are
\[
       \binom a2(s-a),\qquad p(T),\qquad \binom a3-p(T).
\]
To see this, mark three released nodes. A pair of them has
negative projected product if its path uses only unmarked
nodes internally. Exactly two nodes in the component give one
bond. If all three are in the component, they give two bonds
when one lies on the path between the others, and three
otherwise. This uses only that spherical components are trees.

Finally for \(d\ge4\) fix a cutoff \(q<d-1\). Each facet of
a parent with surplus at most \(q\) also has surplus at most
\(q\), and every \((d-1)\)-face has \(n-d+1\) parents. Hence
\[
  \sum_{b\le q} C_{d,b}
       \le (n-d+1)\sum_{b\le q} B_{d-1,b}.
\]
The same holds with \(C_{d,b}\) replaced by \(3f_{d-3}-C_{d,b}\)
on the left and \(B_{d-1,b}\) by \(f_{d-3}-B_{d-1,b}\) on the
right, using the face counts of the respective dimensions.
These are the two complementary counts of actual incidences.

## Lift and control

The [extension](compact_angular_cycle_rank.py) keeps every
parent constraint, all 26 free feature coefficients and the
same chamber, incenter, wall labels and measurements. In
dimensions nine and ten all columns added here are ordinary
counts with the parent's common multiplier. They are independent
of how a dihedral of label at least six is tagged, since both
tags have the same path counts and their weights sum to one.
There is no limit on the number of facets or the meeting labels.

The dimension-eight control uses the stored chamber. It projects
the measured Gram matrix onto each face of dimension at least
two, checks (1) and counts the actual nonright ridges. It checks
the facet transfer directly before evaluating the generated
equalities and inequalities. As usual, a successful local check
would only cover the occupied classes of this example.
