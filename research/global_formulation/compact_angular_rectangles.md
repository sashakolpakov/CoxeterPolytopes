# A product of two simplexes at a positive corner

This argument uses the actual entering walls for the
[groups of edges](compact_angular_groups.md) at a vertex
\(p\) of a compact Coxeter chamber. It applies to every
choice of the chamber and vertex. The only diagrams required
for the calculation below are single spherical components.

Call a quadrilateral with three right angles a Lambert
quadrilateral. It has exactly one positive corner, meaning a
corner of positive cosine. This includes the case of an
ambient bond at that corner. A bond is impossible at a right
corner by projection. Group the positive corners at \(p\)
according to the **unordered pair** of different entering
walls \(h,w\) on their two edges. We claim that each group is
a rectangle. Its rows are \(u\) consecutive directions on one
side of a path in a spherical component of \(p\), its columns
\(v\) consecutive directions on the other. The count of
quadrilaterals without an ambient bond in the group is exactly
\(uv-1\). Both \(u,v\) are between one and four.

## Why the path is forced

Write \(G\) for the Gram of the old walls at \(p\), \(C=G^{-1}\).
Let \(i,j\) be one positive pair, with \(h\) entering on
release of \(i\), \(w\) on release of \(j\). The
[vanishing of the other three cosines](compact_angular_lambert.md)
says that upon clearing all the old walls except \(i,j\)
the three off-diagonal products for \(j,h\), \(i,w\), \(h,w\)
vanish. In particular \(i,j\) are in the same old component
\(T\), and \(h,w\) are orthogonal. Both entering walls touch
\(T\) since they close directions in it. In \(T\), every
contact of \(h\) lies on the \(i\)-side of the first edge
toward \(j\). Otherwise there is a path from \(h\) to \(j\)
not using \(i\), giving a strictly negative product after
projection. The same holds from \(j\) to \(i\) for \(w\).
No other old component can touch both entering walls.

Take in the tree \(T\) the two minimal connected subtrees
containing the respective contacts. They are disjoint. Their
unique shortest connecting path \(P\), including its endpoints
in the subtrees, contains \(i,j\) in this order. The same
observations apply to any positive Lambert pair for \(h,w\).
The two subtrees and \(P\) depend only on the two walls
and this vertex.

Write \(a,b\) for the lists of negative products of \(h,w\)
with the old walls and \(g_h,g_w>0\) for the squares of
the heights of the new walls at \(p\). For each \(r\in P\)
the removal of \(r\) separates all their contacts. The
[product identity](compact_angular_shared.md) and clearing
the other old nodes therefore give
\[
        \sqrt{g_hg_w}=a^\top Cb
             =\frac{(Ca)_r(Cb)_r}{C_{rr}} .
\]
Thus the two ratios
\((Ca)_r/\sqrt{C_{rr}g_h}\) and
\((Cb)_r/\sqrt{C_{rr}g_w}\) have product one. Neither is
one, since this would give a singular positive semidefinite
principal Gram upon replacing \(r\). The one greater than
one specifies the entering wall on that direction by the
[deletion test](compact_angular_legs.md).

The first ratio decreases strictly along \(P\) from the
\(h\) end to the \(w\) end. In fact, for \(x\) followed by
\(y\) on the path, deletion of \(x\) gives
\((Ca)_y=C_{yx}(Ca)_x/C_{xx}\) by separation. The factor
between the ratios is \(k_{xy}=C_{xy}/\sqrt{C_{xx}C_{yy}}\)
in \((0,1)\). The two lists of marks are therefore a nonempty
initial segment \(I\) and the nonempty remaining segment \(J\).
Each has at most four members since a group of edges has
size at most four.

For **every** \(x\in I,y\in J\), clearing the old nodes other
than \(x,y\) again leaves zero products for \(y,h\), \(x,w\),
\(h,w\). The projected normals of \(h,w\) have positive square
by the spherical replacements on the two edges. Their
orthogonality gives the fourth vertex by the spherical face
criterion. Thus each such pair gives a Lambert quadrilateral
at its positive corner. There is exactly one direct bond,
between the two nodes on either side of the cut. This proves
the claim, including uniqueness of the rectangle for these
entering walls.

Release the entire path at once. In the resulting face every
choice of omitting one element from \(I\cup\{h\}\) and one from
\(J\cup\{w\}\) is a vertex. These are \(p\), its neighbors and
the fourth vertices already constructed. The vertices differing
in just one choice are adjacent by simplicity. The \(u+v\)
edges at each such vertex exhaust its degree in the face.
Connectedness gives the combinatorics of
\(\Delta^u\times\Delta^v\). No Coxeter hypothesis on this
face has been used.

## One common squared speed

Order both lists from their outer ends toward the cut.
Let \(i,j\) now denote the respective outermost nodes.
For a direction \(x\), put \(t_x=\tanh L_x\) for its actual
edge length \(L_x\), and use \(k_{xx}=1\). The first ratio
above is \(1/t_x\) for \(x\in I\). Its successive factors
multiply to \(k_{ix}\), again by separation. For \(y\in J\)
the reciprocal applies. Consequently one scalar \(s=t_i^2\)
determines all these lengths,
\[
      t_x^2=s/k_{ix}^2,\qquad
      t_y^2=k_{ij}^2/(s k_{jy}^2),\qquad t_xt_y=k_{xy}.
\]
For the crossings \(x,y\) use the two intervals of the
[opposite distance comparison](compact_angular_lambert.md).
If \(A,B\) are the respective squared hyperbolic sines of
those distances, the right angles at the next vertices give
\[
  t_x^2=(A+k_{xy}^2)/(1+A),\qquad
  t_y^2=(B+k_{xy}^2)/(1+B).
\]
Each pair thus bounds the **same** scalar \(s\).
At an interior node of either list the direct exchange label
must be two, since there are no contacts there. At each outer
node keep its label for all pairs using that node. When a
list has more than one node the label is finite by the
triangle incidence. In a test which uses an adjacent pair
and leaves one old wall isolated after projection, its
projected squared norm is one. The same distance formulas
then apply with no private branch on that side.

The [arithmetic control](../../scripts/check_compact_angular_rectangles.py)
retains the union of possible intervals per pair, including
each finite label tail and all disjoint distances. It rounds
the squared cosines and speed bounds outwards to multiples
of \(2^{-40}\) and intersects the resulting closed sets.
The intervals for the two ends of one pair use the common rank
budget. Keeping choices from different pairs independent
apart from the specified label and speed can only enlarge
the possible set. An interval surviving these tests need not
be realized. Rectangles of size one have no unbonded member
and are omitted from this strengthening.
