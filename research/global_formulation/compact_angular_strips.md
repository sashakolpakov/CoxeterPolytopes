# Matching the two ends of every edge outside triangles

Consider an edge on no triangle. The two exchanged walls are
\(i,j\) and the common retaining walls are \(R\). The marked
component of \(i\) in \(R+i\) gives the starting type \(T,i\).
The other end gives \(U,j\) in \(R+j\). Use the two corresponding
orientations in the [matching table](compact_angular_matching.md).
The following test imposes a common distance and a common set of
retaining components. All types at both ends are allowed as inputs.

## One restriction for every retaining wall

Take any \(r\in R\). The polygon obtained by releasing it along
the edge has angles with cosines \(k_r,l_r\) at the two ends
of the edge. Its sides crossing the edge at the two ends are
nonconsecutive, since the edge is on no triangle. The
[plane calculation](compact_angular_speed.md) gives
\[
      \cosh L\sqrt{1-k_r^2}\sqrt{1-l_r^2}-k_rl_r>1 ,
 \quad\text{or}\quad
      L>\operatorname{artanh} k_r+\operatorname{artanh} l_r .    \tag{1}
\]
The inequality is strict because the two supporting lines
are disjoint and cannot be parallel. Thus even when only the
first angle is known, \(1/(1-k_r^2)\) bounds \(\cosh^2 L\)
from below. The value of \(k_r\) is the correlation of \(i,r\)
in the inverse Gram of \(T\) if they belong to the same component,
and zero otherwise.

## The partial matching of branches

Erase the marked node in each component \(T,U\). Each remaining
branch is one whole component \(D\) of \(R\). The contact with
the marked node consists of a single bond at a marked point in
\(D\). This follows from the tree property. A branch at one end
is either absent from the other list or is matched to exactly one
isomorphic branch there. There are at most three branches at each
end. Only their partial matching is needed. The rank saved by
identifying matched branches is the sum of their orders, so the
combined rank after identification cannot exceed \(n-1\).
There may be any other components in \(R\).

Write \(a,b\) for the inverse diagonals at the two marked nodes.
For a common branch use \(C=G_D^{-1}\). Let the two contact
weights be \(u,v\), at \(s,t\) in \(D\). Vary the second point
over all permitted placements under the symmetries of \(D\).
Block inversion in the vertex gives
\[
     \sinh^2(\operatorname{artanh} k_r)=
           a\,u^2 C_{sr}^2/C_{rr}
\]
and similarly for the other end. Use (1) for each node of this
branch. Also the negative product between the two exchanged
walls after clearing \(R\) is
\[
      q=\mu+\sum_{\text{common branches}} u v C_{st},
             \qquad \cosh^2 L=abq^2 .                         \tag{2}
\]
Here \(\mu\) is the original negative product, given by the
marked minimal intersection. The squared hyperbolic cosine of the sum in (1)
is evaluated by the addition formula.
The recurrence stores the rank saving, bounds on the sum in (2)
and the terms needed for (1). It does not store a vertex forest.

Use lower bounds on all cosines for (1). For (2) take the interval
in both directions. In a dihedral component of arbitrary label at
least five, the inverse diagonal has no uniform upper bound. Keep
that upper end infinite and include the contact range through one.
The same convention for the upper end of (2) applies to a dotted
exchange. For a finite exchange labelled at least seven use the
whole interval from \(9/10\) to one for \(\mu\). A touched branch
itself can have a dihedral bond of at most five since it is within
a larger spherical component. Compare the upper end from (2) with
the lower end from (1). Retain the whole interval from the smallest
admissible lower value to the largest admissible upper value over
the compatible partial matchings. Further valid lower bounds from
the two oriented table entries for \(a,b,q,\cosh L\) apply
simultaneously.

## Comparing the measurements

On a possible paired entry let \(l\le\cosh^2 L\le h\).
The observations \(z,x,y\) of the table satisfy
\[
        (\sqrt l-1)z\le x+y\le(h-1)z .
\]
In fact if \(L=u+v\) are the distances to the projection then
\(x/z=\sinh^2 u,\ y/z=\sinh^2 v\). Their sum is smallest at
the midpoint and largest at an endpoint. The upper bound is
used only when finite. Reversing the edge leaves \(z\) fixed
and interchanges \(x,y\).
