# Separating the angular sums of short and long polygons

At a corner write \(m=H^2\), let \(e_i,e_j\) denote the two
squared edge heights and let \(z\) be the squared polygon height.
Use three nonnegative observations
\[
       z,\qquad b=e_i+e_j-2z,\qquad c=m-e_i-e_j+z .
\]
They sum to \(m\). In the [walk expansion](compact_angular_walks.md)
they count walks that visit neither, exactly one, or both of the
two released nodes. They also have a direct plane interpretation.
With \(k=\cos\theta\) for the interior angle at the vertex, put
\(u=\sqrt{e_i-z}\), \(v=\sqrt{e_j-z}\). The inverse Gram
calculation in the plane gives
\[
       b=u^2+v^2,\qquad
       c=\frac{k^2b+2kuv}{1-k^2},\qquad
       k^2 b\le(1-k^2)c,\quad (1-k)c\le kb.                    \tag{1}
\]
In particular \(c=0\) for a pair from different components.

## One angular price for each class

Group corners by the number of retained components, the label
of the released pair (pooling labels at least five), their
distance in the incident diagram and an interval for \(k\).
The distance is infinite for a pair in different components.
Let \(k_0,k_1\) be bounds enclosing all cosines in the class.
Use \(k_0\) for the first inequality in (1) and \(k_1\)
for the second. Keep separate sums of \(z,b,c\) on triangles,
quadrilaterals and polygons of at least five sides. The three sums
together must recover the original corner observations.

At the projected centre let \(\Delta\) be the angle between the
two perpendiculars to these sides. Write \(P\) for the integral
of \(z\Delta/(2\pi)\) on this class and size. Use the
[direct angular supports](compact_angular_perspective.md) at equal
parameters \(r=s\), which have equal slopes. Thus
\(P\ge a z-p b\) with the coefficients in units of \(\pi\).
One may also use the [cotangent comparison](compact_all_vertices.md).
Indeed the quantity \(D\) in that comparison is exactly
\[
 D=\frac{1-k}{1+k}\,z+\frac{2uv+kb}{(1+k)^2}
       \quad\text{if expressed in the two side heights,}
\]
and for \(k>0\) the second term can be written
\((1-k)c/(k(1+k))\). Thus an upper bound \(d\) usable in the
cotangent constraint can always be taken at most
\[
       \frac{1-k_0}{1+k_0}z+\frac{b}{1+k_0}.
\]
When \(k_0>0\) we can simultaneously impose the corresponding
upper bound using \(c\). These follow by substituting (1)
and \(2uv\le b\). Take \(d\) equal to the actual sum of \(D\)
in the lift.

## Which capacities can be used?

At each fixed number of retained components, triangles receive
three copies of their common \(z\) and quadrilaterals four.
The sum of \(P\) for triangles equals their total weight, and
the sum for quadrilaterals equals theirs. For all longer polygons
the sum of \(P\) is at most one fifth of their total corner
weight. This follows by summing to \(2\pi\) separately at each
polygon. We keep only the upper inequalities in this use of
\(P\). The respective lower bounds on the sums of \(d\) are
\(1/3,1,1+2/\sqrt5\) times the corresponding corner weights.
A projected triangle uses two paths of length at most three
and one of length at most two. A quadrilateral uses a path of
length at most seven. A quadrilateral with an ambient bond uses
at least one such bond. These are the
[short-face tests](compact_angular_model.md) applied to each
size separately. The triangle demands and the quadrilateral
demands must draw on disjoint corner observations.

Finally the [simplex groups](compact_angular_groups.md) prescribe
all three triangle observations at each ambient bond label. At
a triple of vertices \(h,i,j\) use \(Z_{hij}, Z_{hi}, Z_{hj}, Z_h\)
as the polygon, edge and vertex data at \(h\). Their direct label
is precisely the one between \(i,j\) in the minimal intersection.
When \(i,j\) are joined in that diagram with \(h\) deleted,
the path persists with exactly that length in the ambient tree.
Thus these three observations are compulsory at that path length.
In the disconnected case no definite length is asserted. No
two triangles can use the same corner. The same procedure gives
threshold lower bounds on the cosine of the triangle corner
from the corresponding inverse. All of these comparisons can
be used before one knows which additional vertex components occur.
