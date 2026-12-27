# When two triangles force a prism

Take a quadrilateral \(Q\) in a compact Coxeter chamber of
dimension \(n\). Write \(R\) for its retaining walls. Suppose
one pair of opposite edges lies in triangles after releasing
the **same** \(r\in R\). Their other endpoints off \(Q\) share
the \(n-3\) walls of \(R-r\) and the other two opposite side
walls of \(Q\). They are distinct and adjacent. These six
vertices now have degree three in the three-face on \(R-r\).
Connectedness of its graph gives the whole triangular prism.
Conversely each triangular prism contributes three such incidences.
This uses simplicity only.

In the [two partitions](compact_angular_section.md) take the
opposite side walls \(i,h\) which are exchanged on the edges
of interest. The two classes containing \(i,h\), one in each
partition, have intersection of size \(b\). The additional
\(b-2\) elements are exactly the choices of \(r\) for these
prisms. A second choice of the opposite pair uses another section.
A prism has a unique pair of triangular bases, so an incidence
with a fixed \(Q,r\) cannot be counted in both sections.

## The positive corner

Take a quadrilateral with three right angles and no direct
bond between adjacent ambient side walls. At the one remaining
corner \(p\), the two released walls \(i,j\) are joined in
their spherical component by a path of length \(d\ge2\).
Let \(h,w\) be their respective opposites. Each of the \(d-1\)
internal nodes \(r\) lies in exactly one of the two groups
acquiring \(h,w\) at \(p\). Indeed deleting \(r\) separates
the two pairs after projection, as in the
[common retaining wall test](compact_angular_separators.md).
The pair becoming spherical gives the two triangles and hence
a prism. Thus the \(d-1\) incidences are mandatory.

Suppose the group acquiring \(h\) contains \(u>0\) of these
nodes. Release \(j\) and reach the vertex \(q\) on \(w\).
The section on \(K=R+i+h\) has positive leg on the \(j\)
side of this edge and zero leg on the \(w\) side. In fact
\(w\) makes two right angles in the polygon, so its side
is the common perpendicular to the two opposite lines.
Equivalently clearing \(R\) gives zero products between
\(w\) and both \(i,h\), and hence clearing \(R+i\) leaves
zero product with \(h\). At \(p\) the corresponding product
is strictly negative by the positive cosine at \(i,j\)
and strict negativity between the two opposite lines.
The class on the \(w\) side therefore contains all of \(V\),
including every mark visible on the \(j\) side. The group
acquiring \(w\) at \(p\) contains \(j\) and all other internal
nodes. Its size is at least \(d-u\).

There is no contact of \(h\) with any node of the branch
toward \(j\) after deleting \(i\) in the old component.
Otherwise projection off \(R\) would give the wrong angle
at \(h,j\), by inverse positivity. Hence in this branch the
scalar products of the closing direction with unit duals
are proportional to their correlations with \(U_i\).
The correlations decrease along the path, by the inverse
identity at a separating node. Thus the \(u\) interior marks
are an initial segment. With \(k_{ij}=U_i\cdot U_j\) and
squared edge speeds \(t_i^2,t_j^2\) the zero return gives
\[
                         t_i^2t_j^2=k_{ij}^2 .
\]
Indeed the first leg has squared speed
\((C u_h)_j^2/(C_{jj}g_h)=k_{ij}^2/t_i^2\)
and the second leg vanishes.

## Allowed contacts at a zero return

Apply the [exchange calculation](compact_angular_alignment.md)
at an arbitrary observed transversal with positive first leg.
Keep the notation there, so \(R'\) denotes the edge supports,
\(C\) their inverse Gram, \(u,x,y\) the contacts of
\(h,j,w\) with \(R'\), and \(d_0\) the squared speed of
the positive leg. If the return has zero leg, then
\(-n_w\cdot n_h+x_0=0\) with \(x_0=y^\top Cu\).
Both terms are nonnegative. Thus \(w\) avoids every component
of \(R'\) touched by \(h\). Their total rank subtracted from
\(n\) leaves a budget \(r_0\) for the component of \(w\).
Use each spherical type of rank at most \(r_0\) and each
possible root. The other branches attached to \(j\) can
overlap the branches of \(w\) consistent with the rank,
as in the partial matching of the two observations.

Put \(\lambda=1/(a(1-d_0))\) and let \(b\) be the inverse
diagonal at \(w\). Then
\[
                -n_j\cdot n_w=\sqrt{\lambda/b}-x^\top Cy.
\]
For the field labels use the exact exchange test and count
the triangles by the same projected determinants. The remaining
possibility at \(w\) is a dihedral label \(m\ge7\). Then
\(b=\csc^2(\pi/m)\) and the branch is an isolated node.
If the two exchanged walls are perpendicular, the overlap
\(x^\top Cy\) has to be positive and is at least
\(\cos(\pi/m)/2\). Otherwise the first term alone is at
least \(1/2\). In both cases
\[
              4\lambda\ge \cot^2(\pi/m)>(49/22)^2-1
\]
by \(\sin(\pi/m)<\pi/7<22/49\).
When the budget and this necessary bound allow the tail, keep
all exchange labels and all group sizes. The earlier tests
continue to cover unrecorded groups and all disjoint distances.

The [control](../../scripts/check_compact_angular_prisms.py)
compares the observations against every such transversal
of the compact chamber in dimension eight, checks the prism
incidences directly and checks the marked paths of all its
quadrilaterals with three right angles and no direct bond.
These checks make no geometric existence claim in higher dimensions.
