# The inverse height seen from the other end of an edge

Use the [contact moments](compact_angular_contact_moments.md) of a
compact hyperbolic Coxeter chamber of dimension nine or ten, with
the same incenter and all original walls. Dimension eight serves as
a control. Keep the [rank partitions](compact_angular_rank_parts.md),
[ordered pair measurements](compact_angular_rank_pairs.md), every
parent constraint and all 26 free feature prices. All sums omit
the same divisor \(\sum_p H_p^2\) and the same optional conic scale.
Here \(z\) is the common future timelike vector, \(\delta=-z^2\)
and \(H_p=-z\cdot p\) at a future unit vertex \(p\).

For any list of occurrences of vertices take three sums
\[
 M=\sum H_p^2,\qquad D=\sum\delta,\qquad Z=\sum\delta^2/H_p^2.
\]
The matrix with rows \((M,D)\) and \((D,Z)\) is positive
semidefinite. It sums the outer products of \((H_p,\delta/H_p)\).
Consequently
\[
                Z-2tD+t^2M\ge0.                                  \tag{1}
\]
If \(H_p^2\ge b\delta\) throughout the list, then \(D\ge bZ\).
The [LP implementation](compact_angular_inverse_slots.py) uses (1)
at four rational prices \(j/\lceil 4b\rceil\), \(1\le j\le4\),
adding \(1/20,1/12\) for \(8\le b\le20\). Any real \(t\) is valid.
Repeated prices within a list and prices already present on the
same partition or single mark are omitted. This finite family
relaxes the matrix condition. No solver output enters its definition.

## Partition and occurrence sums

The rank partition \(L\) of a vertex lists the ranks of all its
spherical components with multiplicities \(m_s\). Apply (1) on
each partition, on each occurrence of type \(T\) in it, and on
each ordered pair of distinct occurrences of types \(T,U\) in it.
The first two lists have the existing \(Z_L,Z_{LT}\).
The third uses the existing \(M_{LTU},D_{LTU}\) and a new
\(Z_{LTU}\). For different types one coordinate represents either
order. For equal types it counts both orders of distinct occurrences.
Thus
\[
 \sum_{|U|=s} Z_{LTU}=(m_s-\mathbf1_{s=|T|})Z_{LT}.
\]
Summing \(Z_{LTU}\) over \(L\) recovers the original
[inball second moment](compact_angular_inradius.py) of \(T,U\).
These are the same vertex weights on every choice of marks.

Use the energy floors \(a_T\delta\) and \(p_r=\min_{|T|=r}a_T\)
of the contact moments. The factor \(b\) for (1) starts at
\(1+\sum_{r\in L}p_r\). For each mark \(T\) add \(a_T-p_{|T|}\).
This follows by decomposing \(H_p^2\) into \(\delta\) and the
component energies. Repeated marks apply to distinct components.

## Opposite heights

Release node \(i\) of a distinguished occurrence \(T\) at \(p\),
moving along the resulting edge to \(q\). Write \(x,y\) for the
two squared axial heights, measured at \(p,q\) respectively.
The common projection onto the edge line gives
\[
             H_p^2-x=H_q^2-y .
\]
In particular, knowing the sums of both axial heights and the
first vertex height determines the sum of opposite heights squared.
Keep a new sum \(W\) of \(\delta^2/H_q^2\), with two choices of list.

* At \((L,T,i)\) take every such release once. Write \(W_{LTi}\)
  for the sum. Use \(M,D,Z\) of \((L,T)\), \(X,Y\) the existing
  forward and reverse squared axis sums for \(i\), and \(k=1\).
* At \((L,T,U)\) mark another occurrence \(U\) and release
  **all** nodes of \(T\). Write \(W_{LTU}^{\rm out}\) for this
  directed sum. Use \(M,D,Z\) of \((L,T,U)\), \(X,Y\) the forward
  and reverse sums on this ordered pair, and \(k=|T|\).

In both cases the matrix for the opposite list has rows
\[
        (kM-X+Y,\ kD),\qquad(kD,\ W).                             \tag{2}
\]
For the numerical factor \(b'\) at the opposite end, start from
the marked \(b\) above. At a release \(i\) replace \(a_T\) by
\(\rho+\sum_{V\in T-i}a_V\), summing over all surviving pieces.
Here \(\rho=1/70\) in the target dimensions and \(1/232\) for the
control. Indeed the common projection has squared height \(\delta\)
plus the energies of the retaining wall components, including
the other marked occurrence when present. The opposite squared
axis \(y\) is at least \(\rho\delta\) by the incenter comparison.
The pieces are components of the retaining set. They need not
be components of the whole diagram at \(q\). For the second list
take the minimum over \(i\). This proves \(H_q^2\ge b'\delta\)
and justifies the cap and prices for (2).

There is a further linear comparison. On each edge
\[
 \frac{\delta^2}{H_q^2}-\frac{\delta^2}{H_p^2}
      =\frac{\delta^2}{H_p^2H_q^2}(x-y).
\]
Subtract \(\rho\delta\) from each of \(x,y\). Both remainders
are nonnegative and the coefficient on the right is between
zero and \(1/(bb')\). Summation gives
\[
         k\rho D-Y\ \le\ bb'(W-kZ)\ \le\ X-k\rho D .             \tag{3}
\]

## Reversal and the two marks

For fixed \(L,T\) summing \(W^{\rm out}_{LTU}\) over \(|U|=s\)
gives \((m_s-\mathbf1_{s=|T|})\sum_i W_{LTi}\), by choosing
the second occurrence before moving. For each retaining rank
partition \(J\) the sum of \(W_{LTi}-Z_{LT}\) over releases
leaving \(J\) vanishes. Indeed reversing the directed edge
preserves \(J\) and changes the sign of the difference.

One may instead mark an occurrence of a type \(U\) in the
**retaining** diagram of the edge. This diagram consists of all
unchanged components outside \(T\) and the pieces of \(T-i\).
Let \(m_{Ti,U}\) count pieces of type \(U\) in \(T-i\).
Reversal preserves the marked retaining walls, so
\[
 \sum_{L,T}\left(W^{\rm out}_{LTU}-|T|Z_{LTU}\right)
 +\sum_{L,T,i}m_{Ti,U}(W_{LTi}-Z_{LT})=0 .                       \tag{4}
\]
Absent pairs contribute zero. The two summands can exchange
roles on reversal. Neither summand is separately set to zero.
The whole argument commutes with the parent labelling averages.
All integer partitions and all spherical types of the available
ranks are allowed. Dihedral labels from five onwards share one
type. Deleting a node of that type leaves a singleton for every
label. When such a bond survives in a proper piece of a larger
irreducible its label can only be five.

## An inspection of the dimension-nine trial

For \(U=H_4\) the second sum in (4) is empty, since no larger
spherical irreducible contains \(H_4\). There are five releases
outside each such mark. Thus \(\sum_{L,T} W^{\rm out}_{LTU}\)
equals five times the original inverse occurrence mass
\(\theta_U=\sum_L Z_{LU}\). This supplies a comparison on the
previous coordinates alone by applying (1) to (2).

For illustration the recorded dimension-nine ball1lp/profile1
trial gives the following strict bounds from its nonzero
observations. Write \(D'=|T|D_{LTU}\) and
\(M'=|T|M_{LTU}-X+Y\). The first line sums the three indicated
lists and the second takes just one.

| \((L,T)\) for the fixed second mark \(H_4\) | \(D'\) | \(M'\) | \(t\) |
|---|---:|---:|---:|
| \((144,H_4),(234,H_3),(234,A_2)\) | \(>0.0499\) | \(<0.614\) | \(1/12\) |
| \((144,A_1)\) | \(>0.0062\) | \(<0.132\) | \(1/20\) |

Here \(144\) denotes the partition \((1,4,4)\) and \(234\)
denotes \((2,3,4)\). Both prices are included. For instance the
inverse matrix sum for \(H_4\) with five-contact \(a\) is
\(5+(2+a)^2/(2/3-a^2)\) by eliminating the two ends.
Using \(0.809<a<0.81\) also for the rounded-down contact gives
\(9<a_{H_4}<11\) after the energy scaling and rounding. For
these lists every other unmarked rank is at most four and one
can delete a node of \(T\) leaving pieces of types \(A_1,A_2\)
or none. Thus \(8<b'<20\), using \(p_r\le a_{A_r}\le20/70\)
for \(r\le4\). The first list includes the ordered equal-type
pair, where only one of the two marks is retained.

The other \(W\)'s are nonnegative. The two lines alone require
\[
 5\theta_{H_4}>
 0.0499/6-0.614/144+0.0062/10-0.132/400>0.00434 ,
\]
whereas the recorded \(\theta_{H_4}<0.000813\). This comparison
rules out a completion preserving those values. It says nothing
about the optimal objective at another point. The recorded point
is not a generator input.

The control reads the same exact eight-dimensional example and
incenter as the rank pair lift. It obtains \(W\) by visiting the
actual other vertex on each edge, and evaluates all added rows in
the example field. This provides a regression check, with no
claim of a dimension exclusion.
