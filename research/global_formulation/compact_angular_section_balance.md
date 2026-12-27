# The enclosing ball on every Coxeter section

Take every compact chamber in dimensions nine and ten. In the
dimension-eight control use the same construction for sections of
dimension six. Use the [incenter measurements](compact_angular_contact_moments.md)
of the original chamber throughout. The [generator](compact_angular_section_balance.py)
keeps the model, all labels, every earlier row and all 26 feature
prices. The geometric inputs and these new inequalities await review.

## Which sections are used

Retain a connected spherical set \(J\) of rank \(k\) with
\(d=n-k\ge6\). At rank two use labels four and higher. At rank
three use \(B_3,H_3\), and at rank four use \(B_4,D_4,F_4,H_4\).
Every such face \(Y\) is a compact Coxeter chamber in its span.
For rank two this is the [two-wall argument](compact_angular_descent.md#passing-to-the-marked-faces).
For the other ranks project each wall of a facet of \(Y\) off the
retained normals. Write \(C=G_J^{-1}\), with \(G_J\) the Gram of unit
normals. A wall perpendicular to the retained set keeps its old length
and products with other perpendicular walls.

Any attachment to \(J\) must extend a spherical diagram, with just one
bond since the diagram is a forest. At \(F_4,H_4\) none is possible.
At [\(B_3,B_4,D_4\)](compact_walls/projections.md#recovering-contacts-with-the-removed-normals)
the bond is simple. The projected length is \(1/\sqrt2\) except for
the double-bond end of \(B_3\), where it is \(1/2\).
With only one attachment, a nonzero cosine below one is therefore
\(1/\sqrt2\). For two attachments at nodes \(i,j\), divide the old
cosine plus \(C_{ij}/4\) by the product of the projected lengths.
This gives at least one at identical nodes, and also at the two ends
of \(B_3\). At different leaves of \(D_4\) it allows only \(1/2\)
below one. Finally at \(H_3\) the only extension is to \(H_4\).
The attaching node has inverse diagonal \((5+\sqrt5)/2\), giving
length strictly below \(1/2\). The attached wall meets only
perpendicular walls with zero mutual cosine in the section.
This checks exactly the sections used. We impose no Coxeter
condition on other faces.

## A contribution from two or more supporting vertices

For the interior vector \(y\), write \(\delta=-y^2\) and
\(H_p=-y\cdot p\). The unnormalized projection on \(Y\) has squared
height \(W=\delta+f_J^\top C f_J\), where \(f_i=-y\cdot n_i\).
Projection preserves every vertex height on \(Y\).
Use the proposed lower bounds on the squared hyperbolic tangent of
the enclosing radius in [six](../../results/compact_rad6scope1_20261223.json),
[seven](../../results/compact_rad7scope1_20261223.json) and
[eight](../../results/compact_rad8scope1_20261223.json) dimensions.
In terms of the squared hyperbolic cosine they give
\(M_d=200/57,5,20/3\), respectively. The estimates at interior
centers give the same bound at the enclosing center by continuity.

Let \(\rho=1/70\) from the [contact estimate](compact_angular_contact_floor.md)
and \(1/232\) in the control. At each vertex \(p\) of \(Y\) the
difference \(H_p^2-W\) is at least \(d\rho\delta\). Indeed in the
full inverse Gram quadratic form the \(J\) block dominates \(C\)
entrywise by the block inverse formula and inverse positivity.
The other diagonal entries are at least one. Each of the \(d\)
remaining squared wall heights is at least \(\rho\delta\).

Apply the [balance identity](compact_angular_contact_balance.md#the-enclosing-ball-and-its-supporting-weights)
in \(Y\) to the projection of \(y\). Its weighted average of \(H_p^2\)
is at least \(M_d W\), and each weight is at most one half.
Subtract \(W+d\rho\delta\) first. This proves
\[
 \sum_{p\in Y} (H_p^2-W-d\rho\delta)
 \ \ge\ 2((M_d-1)W-d\rho\delta)
 \ \ge\ 2\big[(M_d-1)(1+\rho\,c_J)-d\rho\big]\delta ,
 \qquad c_J=\mathbf1^\top C\mathbf1.
\]
The second inequality follows from the same wall floor on every
product \(f_i f_j\).

## One sum per retaining type

For each type the left side sums over every incidence at a vertex.
Enumerate its connected subsets inside each single component, using the
original wall products and a rational lower enclosure of the principal
inverse. Use the exact component energy instead when \(J\) is that
component. Ordinary mass per occurrence is obtained by subtracting all
component energies from the squared height. The right side counts each
face once in the [ordinary rank table](compact_angular_face_series.md).
An occurrence of rank \(k\) at codimension \(k\) exhausts the retaining
walls. For the unbounded dihedral pool sum all three tags and use
\(c_J\ge10\) from \(\cos(\pi/m)\ge4/5\) for \(m\ge5\). Elsewhere
round \(c_J\) down. All inequalities are homogeneous. They are used
as comparisons on the fixed ambient chamber even though their
enclosing centers may differ from face to face.
