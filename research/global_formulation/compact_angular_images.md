# Linear images of a common side matrix

This extension keeps every row of the [polygon size model](compact_angular_sizes.md).
The construction uses each [simplex group](compact_angular_groups.md)
of dimension at least two. Its edges and triangular corners have
already been counted. We now relate what the different counts can
say about the **same** simplex.

## The variables

Take the entire family of [common side matrices](compact_angular_completion.md)
in dimension \(n\). Each actual simplex has a minimal empty set
chosen and ordered as in the group construction. It gives one
marked template \(g\) and one completion \(U\) there. Use the
same order at every measurement. Put its matrix \(ff^\top/M\)
into \(Q_{g,U}\), using the projected side heights and the
global normalizing factor of the [covariance calculation](compact_angular_covariance.md).
Its order is at most five. Retain all nonnegative entries and
the nonnegative squares \((r f_i-s f_j)^2\) for
\((r,s)=(1,1),(2,1),(1,2)\), and the whole positive semidefinite
condition in the matrix extension.

The covariance formulas enclose every walk sum \(w_B\) between
two linear images \(l_B,u_B\) of this same matrix. Round a
coefficient down for the lower and up for the upper image.
All entries of \(Q\) are nonnegative. When no finite upper
image for a pair is available in a triangle with unbounded
label, introduce a nonnegative variable equal to the actual
contribution minus the rounded lower image. Add it to that
lower image and use the sum for both images. Use a separate
variable for every such pair, including when two or three labels
in the same triangle lie in the tail. Each occurrence
uses the same excess in every marginal below.

## Three ways to sum the images

1. For each \(g,B\) the walk variable in the group model lies
   between the two sums over the completions of \(g\). This
   also gives zero when there is no completion.
2. At a directed edge \(h i\), sort the sets \(B\) by whether
   they contain neither mark, \(i\) alone or \(h\) alone,
   discarding the sets containing both. The three sums are
   exactly the \(z,x,y\) of the [matching table](compact_angular_matching.md).
   Each part of the deletion \(S-h\) gives a list of possible
   marked components. Take the set of possible rooted types at
   \(i\) from that list. The cell receives the three lower images
   if this type is compulsory, and is allowed the upper images
   if this type is possible. Sum over all markings that have
   the same row in the original table. The cell bounds apply
   only where the dimension of the group is at least two.
3. At the triangular corner \(h;i,j\) omit the sets \(B\)
   containing \(h\), and sort the remaining ones by how many
   of \(i,j\) they contain. These are precisely \(z,b,c\)
   in the polygon size calculation. In a common component with
   both \(i,j\) marked we know their direct label, path length
   and cosine class. In distinct components we know the cosine
   is zero. Sum the size-three variables over the numbers of
   retaining components, and compare with the corresponding
   mandatory and possible images as in the edge calculation.

For the last comparison there is a second capacity. If the
connected component with both marks is determined up to the
symmetry of the unordered marked pair, its triangular corner
must use those two nodes. The sum of the compulsory lower images
is bounded by the available \(z,b,c\) on **all** corners with
that marked component. The remaining heights of vertices outside
that component are already included in \(z\). Simplicity makes
the corner unique and every triangle belongs to just one group.
Thus no demand can count the same corner twice.

All 26 feature potentials remain free. Nothing here prescribes
the other components of a vertex. The common side matrix is
formed before summing incidences and the same projected point
is used for every subface.
