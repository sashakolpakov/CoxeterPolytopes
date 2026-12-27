# Quadrilaterals along a simplex

Use a [maximal simplex group](compact_angular_groups.md) \(F\) of
dimension \(a\ge2\). Write \(S\) for its \(a+1\) sides, \(R\) for its
retaining walls and \(p_h\) for its vertex missing \(h\in S\).
Choose one retaining wall \(j\). At each \(p_h\) release \(j\), reach
\(q_h\) and record the entering wall \(w_h\). It is outside \(S\cup R\).
Indeed the other possibility would make this direction part of the
original group.

## A partition on at most five points

For the edge \(p_hp_i\) consider the polygon obtained by releasing
\(j\) as well. It is not a triangle by maximality. It is a
quadrilateral if and only if \(w_h=w_i\). If the labels agree,
\(q_h,q_i\) are distinct vertices sharing \(n-1\) facets, and hence
are adjacent. Conversely a quadrilateral has one wall supporting
its opposite edge. Thus the quadrilaterals are exactly the pairs
within the classes of the partition of \(S\) by equality of \(w_h\).
The other pairs give polygons with at least five sides. There are
only \(5,15,52\) possible partitions in the three sizes.

At \(q_h\) the directions releasing \(i\in S-\{h\}\) and acquiring
\(h\) correspond precisely to the other elements of the class of
\(h\). Indeed the face in question has sides \(j,i,w_h,h\) if and
only if this happens. In general there could be more directions
acquiring \(h\), obtained by releasing retaining walls of \(F\).

## Retaining components perpendicular to the sides

Now require the component of \(j\) in \(R\) to have no contact
with any side in \(S\). This is an observable multiplicity. The
connected part of \(R\cup S\) containing the sides contains them
all since they occur together in a minimal empty intersection.
After erasing any \(h\), each component of this part still present
has a contact with \(h\). Conversely a component outside this part
has no such contact. Consequently the number of choices of \(j\)
is \(n\) minus the total rank of the components touched by the
missing wall at **any** \(p_h\). Other retaining directions still
use the partition rule, without the following refinements.

In the notation of the [projection comparison](compact_angular_legs.md)
on \(p_hq_h\), the leg at \(p_h\) is zero. Hence the marks with
\(v_i>G\) are exactly \(S-\{h\}\). Any direction acquiring \(h\)
at \(q_h\) has to be one of these, so its whole group has size
equal to the size of the class of \(h\) minus one. For size at
least two this uses one **positive** leg in the same contact
table at \(q_h\). The entry for an unmarked direction at that end
cannot be used twice. Reversing that direction fixes \(p_h\), and
its missing wall fixes the original group and simplex.

For such a return keep its base \(B\), erasing the unmarked
direction, and the multiset
\[
       \big\{(m_{hi},v_i)\mid i\ne h,\ w_i=w_h\big\}.
\]
Here \(m_{hi}\) is the actual direct label and
\(v_i=G/\tanh^2 d(p_h,p_i)\). The latter is the original inverse
diagonal contribution, unchanged by removal of the perpendicular
component. At the receiving end both quantities are computed
on the same base with the surviving marks. Require equality
of these multisets. The squared speed \(u_h=\tanh^2 d(p_h,q_h)\)
has to be \(1-G/g_{q_h}\) from the receiving record. Without
a multiple return retain the minimum positive leg estimate.
This refinement uses the groups with all requisite labels
through six. When a whole simplex cannot be read in this table
its previous constraints remain available. All actual returns
of size at least two from a recorded simplex have their marks
among its sides, so their required labels are available as well.

## The lengths at two vertices

Let \(e\) be the common outward unit dual at \(j\). It is the same
at all the vertices because its component is perpendicular to the
sides. For an entering normal \(w\) put
\(\alpha_h(w)=-p_h\cdot n_w>0\) and \(b(w)=-e\cdot n_w\).
Then \(b(w_h)>0\) and
\(\sqrt{u_h}=\alpha_h(w_h)/b(w_h)\). For each \(w=w_i\),
feasibility of \(q_h\) gives \(\sqrt{u_h}\le\alpha_h(w)/b(w)\).
The edge from \(p_i\) to \(p_h\) has the form
\(p_h=c p_i-\sqrt{c^2-1}\,U\), where
\(c=\cosh d(p_h,p_i)\) and \(U\) is an outward unit dual.
Acuteness and inverse positivity give \(U\cdot n_w\le0\).
Thus \(\alpha_h(w)\le c\alpha_i(w)\).

For distinct \(w_h,w_i\) decompose their normals at \(p_h\)
into their time parts, their components along \(e\), and the
orthogonal remainders. Both remainders have nonpositive products
with all the other old normals. Their product with each other
is nonnegative by inverse positivity. Acuteness of the two
entering walls implies
\(\alpha_h(w_h)\alpha_h(w_i)\ge b(w_h)b(w_i)\).
Combining these estimates, with \(s_{hi}=1/c^2\), gives
\[
          u_h\ge s_{hi}u_i,\qquad
          w_h\ne w_i\ \Longrightarrow\ u_hu_i\ge s_{hi}.
\]
In particular different classes force both squared speeds above
\(s_{hi}\). This applies also to arbitrary disjoint exchanges
along the exterior edges.

## Linear prices

For \(f(u)=u,\sqrt u,\tanh^2(\operatorname{artanh}\sqrt u/2)\)
one has \(f(u)+f(v)\ge2 f(\sqrt{uv})\). For the last function
use \(f(u)=(1-\sqrt{1-u})/(1+\sqrt{1-u})\), increasing and
convex, followed by the arithmetic and geometric means inequality.
Use the single-vertex price on each allowed interval and the
price \(2 f(\sqrt{s_{hi}})\) on pairs from different classes.
These prices can be added on disjoint sets, and half the sum
on a triple with all three pair estimates pays for each vertex
just once. The minimum over the surviving partitions bounds
the sum at all vertices of the simplex for this one \(j\).

The [arithmetic control](../../scripts/check_compact_angular_returns.py)
tests all three dimensions of simplex in the full component
recurrence. The compact example in dimension eight checks the
partitions, every adjacent polygon size, the measured returns,
the direction heights and the length comparisons in the field
of the original normals. No chamber in higher dimension is
assumed to have its combinatorics.
