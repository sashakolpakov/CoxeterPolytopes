# One perpendicular section for several incident edges

Consider a compact hyperbolic Coxeter chamber. Choose two
nonadjacent side walls of a polygon and let \(K\) consist of
these two walls and the \(n-2\) retaining walls of the polygon.
Then \(K\) is indefinite. Deleting either of the two side walls
leaves the spherical support of an edge. The Gram of \(K\) is
nonsingular of signature \((n-1,1)\), by clearing this edge
support and using compactness to exclude equality. Put
\[
    V=\{i\in K: K-i\text{ is spherical}\},\qquad N=G_K^{-1}.
\]
Every minimal empty intersection in \(K\) contains \(V\).
Thus \(2\le |V|\le5\). Conversely each pair \(i,h\) in \(V\)
is a pair of nonadjacent sides in the polygon on \(K-\{i,h\}\).
The choice of the pair does not enter the definition of \(V\).

## Two partitions

The edges on \(K-i\) meet a common hyperplane perpendicularly.
In the hyperboloid model this is the section in the span of
the normals in \(K\). Its unit normal \(\Omega\) is spacelike.
The foot \(y_i\) on the edge on \(K-i\) is obtained by
projecting \(n_i\) off the other normals and normalizing.
This is the point in the [projection comparison](compact_angular_legs.md).
In particular it lies on the edge, possibly at an endpoint.
Indeed its products with both endpoint walls are nonpositive
by acuteness and the nonnegative inverse of \(G_{K-i}\).
It is future pointing because its product with an interior
point is negative. Equivalently
\[
        G_i=-1/N_{ii},\qquad
        y_i=-\sqrt{G_i}\sum_{k\in K}N_{ik}n_k,\qquad
        s_{hi}=\operatorname{sech}^2 d(y_h,y_i)
                   =N_{hh}N_{ii}/N_{hi}^2 .
\]
The negative inverse diagonals are precisely the indices of
\(V\), by the cofactor formula and the single negative eigenvalue.

The two directions from \(y_i\) are the same vectors
\(\pm\Omega\) for all \(i\). In each direction record the
endpoint wall. If the foot itself is that endpoint, the
outward direction still specifies it. Equality of endpoint
walls gives two partitions of \(V\). On a given side, the
endpoint wall \(j\) at \(i\) cuts out exactly one class \(C\)
containing \(i\).

At this endpoint the directions acquiring \(i\) are exactly
the releases of the elements of \(C-\{i\}\). Indeed any such
release \(h\) gives a vertex on \(K-h\) with the same wall
\(j\), and the sign of \(n_j\cdot\Omega\) fixes the side.
Conversely two such vertices share \(n-1\) walls. Releasing
\(j\) returns along the original edge, on which \(i\) never
occurs. Thus each class of size at least two is exactly one
[group simplex](compact_angular_groups.md) with the extra
choice of a retaining wall \(j\). The inverse construction
takes all the supporting and side walls of that simplex and
erases \(j\), so the incidences are counted without choosing
a distinguished side of the polygon.

For a pair of indices the number of partitions in which they
are together counts the sides of the polygon adjacent to
both. Two means a quadrilateral. One means at least five
sides. Zero means at least six. In particular, in a polygon
of \(\ell\) sides the number of unordered pairs counted
twice is two for \(\ell=4\), otherwise zero. The number counted
once is \(\ell\) for \(\ell\ge5\), otherwise zero. These
claims follow by taking the two arcs of the polygon between
the two nonadjacent sides.

## A length at every point in a class

Write \(d_i\) for the squared hyperbolic tangent of the length
from \(y_i\) to the endpoint on one specified side. These
are the two fractions \(D/g\) in the projection comparison.
Their lengths on the two sides add to the edge length. At
each \(i\) at most one fraction can be zero.

For the wall \(w_i\) on a specified side with outward direction
\(e=\pm\Omega\) put \(b_i=e\cdot n_{w_i}>0\). The wall
equation gives \(\sqrt{d_i}=-y_i\cdot n_{w_i}/b_i\).
For any other index \(h\), use feasibility of its endpoint
to get \(\sqrt{d_h}\le-y_h\cdot n_{w_i}/b_i\). Along the
segment from \(y_i\) to \(y_h\), the unit direction pointing
towards \(y_h\) is a negative unit dual on the spherical
system \(K-i\) in the common section. Indeed only the
inequality on \(h\) changes from equality to strict inequality
among these walls. Hence its product with \(n_{w_i}\) is
nonnegative. The same computation as for the
[perpendicular components](compact_angular_returns.md) gives
\[
      d_i\ge s_{hi}d_h,\qquad
      w_h\ne w_i\quad\Longrightarrow\quad d_i d_h\ge s_{hi}.
\]
For the latter, project both normals off \(y_i,e\). Their
remainders have nonnegative product by inverse positivity
on \(K-i\). In particular zero on one side forces all its
speeds to be zero and its partition to have only one class.

## Recovering the observations

Start at an occurrence of an entering wall \(h\) with at least
two marks and choose an unmarked direction \(j\). Use all
[recorded contacts](compact_angular_shared.md) of \(h\).
Erasing \(j\) gives the components of \(K-h\) touched by \(h\).
Any other component is orthogonal to this entire connected
part and does not affect the displayed formulas. For a
direction outside the touched components use the same record
with multiplicity given by the remaining rank.

Let \(C\) be the inverse on the touched components, \(u\) the
column of negative products with \(h\), and \(G_h=u^\top Cu-1\).
The entries of \(N\) are given there by
\[
     N_{hh}=-1/G_h,\qquad N_{ih}=-(Cu)_i/G_h,\qquad
     N_{il}=C_{il}-(Cu)_i(Cu)_l/G_h .
\]
Recover \(V\) from the signs of the diagonals. The indices
of the class on the observed side are \(h\) and the surviving
marks. At each such index compute the squared height \(g_i\)
of the omitted wall at the original simplex vertex by the
same inverse calculation **before** erasing \(j\). Then
\(d_i=1-G_i/g_i\). Thus one local observation supplies the
whole class with its lengths.

Store the \(G_i\), the \(s_{hi}\), the direct labels on \(V\)
and the class with these fractions, up to one permutation
of at most five indices. Each class of size at least three
appears exactly once at each of its indices. In particular
the numbers of observations in the orbits of the decorated
matrix must be proportional to their sizes. The calculation
keeps a class only when the requisite small-field labels are
available. For a recorded section, any second class of size
at least three uses side labels already in \(V\). Contacts
to retaining walls are at most five. Indeed a higher label
would force that pair to be a separate component whenever
both are retained. Deleting each of the other sides in turn
would isolate the pair from the remaining sides, contrary to
the connected minimal empty intersection. Thus the same
recording rule applies to this whole class. Smaller classes
and sections with other labels require no such assumption.

The [control](../../scripts/check_compact_angular_section.py)
reads all the nonadjacent pairs of all polygons of the
eight-dimensional example directly. It checks the two
partitions and their lengths, the common squared height on
\(\Omega\), and agreement with the multiset obtained from
the marked groups. This is a local measurement test. No
classification of chambers is presumed.
