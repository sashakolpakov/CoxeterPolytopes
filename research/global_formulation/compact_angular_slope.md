# One length for all projections to a third edge

Fix any vertex of a compact chamber in dimension nine or ten.
Keep the contacts of one or two [entering groups](compact_angular_squares.md)
and take a node \(j\) outside their marks. This comparison is
also used on the eight-dimensional control. Releasing \(j\) reaches
a vertex on a different entering wall \(r\). The exchange with
\(j\) may be disjoint and the wall \(r\) may have any number of
marks. We do not require its full record.

## Two coordinates

Let \(I\) be the old walls, \(R=I-j\), and \(y\) the negative
products of \(r\) with \(R\). Write
\[
       B=1-y^\top C_R y,\qquad
       t=\tanh L,\qquad \rho=1/(\sqrt B\cosh L).
\]
Here \(C_R\) denotes the inverse Gram. The new vertex gives \(B>0\).
Use the same \(t,\rho\) for every comparison at this edge. For
\(v\) equal to \(j\) or one of the observed entering walls,
put \(\mu_v=-n_v\cdot n_r\) and \(c_v=u_v^\top C_R y\), with
\(u_v\) the negative products of \(v\) with \(R\).

Let \(U_j\) be the outward unit dual at \(p\), and
\(D=(G_I^{-1})_{jj}\). In the plane perpendicular to \(R\)
the three projected normals for \(j,r,h\) are
\[
     U_j/\sqrt D,\qquad
     \sqrt B(\sinh L\,p-\cosh L\,U_j),\qquad
     \sqrt{g_h}(p-a_hU_j).
\]
Here \(g_h=(-p\cdot n_h)^2\) and \(a_h\) is the old
[leg tangent](compact_angular_legs.md), the nonnegative
square root of the drop in squared height divided by \(g_h\).
It is less than one because \(j\) is unmarked.
Taking products gives
\[
  t^2+B\rho^2=1,\qquad
  1=\rho\sqrt D(\mu_j+c_j),\qquad
  t=a_h+\rho\,\frac{\mu_h+c_h}{\sqrt{g_h}} .              \tag{1}
\]
Use the last equation for each observed wall.

## Only components with contacts are needed

A visible old component is one with at least one contact to
the observed walls. If \(j\) belongs to such a component,
erase \(j\) and retain the resulting components with a contact
to any of the observed walls or \(j\). The other components
of \(R\) contribute zero to all the \(c_v\). If \(j\) is in
an unseen component, its old leg tangents are zero.
Drop the equation for \(j\). In this case the other \(c_v\)
still use only the visible components, left intact.

Within each of these retained components the unknown \(y\) has
at most one nonzero entry since the replacement is spherical.
Its location and label determine its contributions to the three
\(c_v\) and to \(1-B\). Add these lists, retaining every sum of
cost strictly below one, including the empty choice. Use direct
labels up to six. A larger label is possible only on an isolated
node of \(R\) and then no other contact to \(R\) is possible.
Indeed any third incident node gives at least
\((9/10)^2+1/4>1\) in the two adjacent squared cosines.
Use \(\cos(\pi/7)>9/10\), which follows, for example,
by substituting \(22/49\) in the lower Taylor bound
\(1-x^2/2+x^4/24-x^6/720\) for \(\cos x\).
For this branch lower bound the contributions by using
\(9/10\), allowing all larger values.

Further contacts in the unused rank can only decrease \(B\).
When there is a visible contact of known label, the extra
contacts have labels at most six. The extra components that
supply a contact cannot have any bond above six, since adding
a new neighbor to such a dihedral gives a nonspherical component.
Sum the possible costs \(\mu^2(C_T)_{ii}\) by component rank,
allowing repetition. Keep the greatest upper bound for a sum
that uses at most the remaining rank and leaves the total
strictly below one. This gives a lower bound for \(B\).
With an unbounded contact or with no visible contact and
unused rank, zero is a valid lower bound. No large label
is omitted.

## Eliminating the two variables

For each of the \(\mu_v\) use the labels two through six
and the full interval \([9/10,\infty)\). This interval includes
all disjoint walls. Bound each linear expression for \(t\) in
(1) above and below by affine functions with nonnegative
coefficients, for all \(\rho>0\). Each lower function must
be at most every upper function. A zero upper function is
impossible since \(t>0\). The middle equation in (1) also
provides a union of intervals for \(\rho\).

For each affine expression \(a+p\rho\) the positive solution
of \((a+p\rho)^2+b\rho^2=1\) is
\[
      \rho_*=\frac{1-a^2}{ap+\sqrt{p^2+b(1-a^2)}} .
\]
Use upper bounds for \(a,p,B\) to lower bound \(\rho\) and
lower bounds to upper bound it. Use zero or infinity for
missing bounds. These inequalities follow from monotonicity
on the nonnegative half line. Intersect the resulting intervals
and use the smallest remaining \(\rho\) in all the lower
functions. Even when there is no finite upper slope, each
lower affine function \(a+p\rho\) gives
\(t\ge a+p\sqrt{1-t^2}/\sqrt{B_{\max}}\).
The right side decreases with \(t\), giving
\(t\ge a+p\rho_*(a,p,B_{\max})\).
Minimize over every retained choice of contacts.
This gives a lower bound for \(t\) at every unmarked edge.
A bound of one is incompatible with a finite edge.

The [checker](../../scripts/check_compact_angular_slope.py)
rounds outwards on an integer grid using exact field
enclosures and integer square roots. It compares each
bound with the corresponding measured edge in the known
compact example, including directions in the unseen rank.
The two-variable comparison is a necessary condition only.
