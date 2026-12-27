# Singleton exchanges and the adjacent edges of a quadrilateral

These [proposed rows](compact_angular_native.py) use the same incenter,
normalization, [rank partitions](compact_angular_rank_parts.md) and
[matching cells](compact_angular_matching.md) in dimensions nine and ten,
with dimension eight for control. They retain all original rows and all
26 free feature prices. The comparisons need independent review. They
give a transfer between classes of vertices and do not by themselves
exclude either dimension.

## A price on two isolated ends

Write \(p\) for a unit vertex, \(H=-z\cdot p\), \(M=H^2\) and
\(\delta=-z^2\), using the same future timelike vector \(z\) throughout.
At \(p\) let \(L\) list the component ranks in nondecreasing order.
Suppose \(s\) components are singletons. Call a release of a singleton
**native** if the entering wall is also a singleton at the other
endpoint. Otherwise call this singleton release mixed. A native edge
keeps the entire diagram of retaining walls and has partition \(L\)
at both ends.

For a native release \(i\) of length \(l_i\) the old and new unit
outward normals \(n_i,f_i\) are orthogonal to all retaining walls.
Consequently the other endpoint and the entering normal are
\[
 p_i=p\cosh l_i-n_i\sinh l_i,\qquad
 f_i=p\sinh l_i-n_i\cosh l_i .
\]
The sign of \(f_i\) follows from \(p\cdot f_i<0\).
The exchanged walls are disjoint. Set
\(t_i=\sinh^2 l_i,\ X_i=-z\cdot n_i,\ Y_i=-z\cdot f_i\).
Then \(Y_i=H\sqrt{t_i}-X_i\sqrt{1+t_i}\). Minimizing the resulting
quadratic in \(X_i\) gives
\[
 X_i^2+\tfrac34 Y_i^2\ge M r(t_i),\qquad r(t)=\frac{3t}{7+3t}.
                                                               \tag{1}
\]
Both the length and this tangent argument concern the original edge.

For two native releases the entering walls are distinct, since \(f_i\)
is disjoint from \(n_i\) and \(f_j\) meets it. Their contact is
\[
                  -f_i\cdot f_j=\sqrt{t_i t_j}.                 \tag{2}
\]
It is positive, hence at least \(1/2\). Among any three of the entering
walls some pair has contact at least \(1/\sqrt2\). Otherwise all three
contacts are \(1/2\) and the sum of the three normals is a future null
vector in every original wall half-space, impossible by compactness.
Here we use the [contact signs and null vector test](compact_angular_contact_floor.md#contact-signs).

Order the \(k\) native values as \(t_1\le\cdots\le t_k\).
Thus \(t_1t_2\ge1/4\) for \(k\ge2\) and \(t_2t_3\ge1/2\)
for \(k\ge3\). Write \(S=\sum_i r(t_i)\). We claim \(S\ge B_k\)
where
\[
 B_0=B_1=0,\qquad B_2=6/17,\qquad
 B_k=263/2000+(k-1)\,93/400\quad(k\ge3).
                                                               \tag{3}
\]
At fixed product \(u v\le1\), the sum
\[
 r(u)+r(v)=\frac{21(u+v)+18uv}{49+21(u+v)+9uv}
\]
increases with \(u+v\). For a product lower bound one can first
decrease a variable until equality. This proves the two-term bound
\(2r(1/2)\). Put \(b=1/\sqrt2\). For \(k\ge3\), if \(t_2\le b\),
the first term costs at least \(r(b/2)\), the next two together at
least \(2r(b)\), and every later term at least \(r(b)\).
If \(t_2\ge b\), replace \(t_1\) by \(1/(4t_2)\). The sum of those
first two arguments is increasing in \(t_2\) on this range, giving
at least \(r(b/2)+r(b)\) for the two costs. Finally
\(b>7071/10000\) gives both rational roundings in (3).

## Payments at other vertices

Consider a native pair \(i,j\). Let \(R\) retain all walls except
\(n_i,n_j\), and put
\[
 W=M-X_i^2-X_j^2,\qquad y_i=t_i/(1+t_i).
\]
Here \(W\) is the squared height on the polygon with retainers \(R\).
Since \(Y_i\ge0\), we have \(X_i^2\le M y_i\).
As a function of \(y=t/(1+t)\), the cost is \(3y/(7-4y)\).
Its tangent at \(1/2\) has value \(a=3/10\) and slope \(c=21/25\).
It is convex, so
\[
 M(2a-r(t_i)-r(t_j))\le cM(1-y_i-y_j)\le cW.                   \tag{4}
\]
If \(t_it_j\ge1\) the middle expression is nonpositive.

When \(t_it_j<1\), the entering walls meet. They form an isolated
rank-two component together at the opposite vertex \(q\) with walls
\(R,f_i,f_j\). Indeed both normals are orthogonal to \(R\) and their
Gram is positive definite. A positive definite set of walls intersects
the chamber by projecting an interior point off their normals, using
the nonnegative inverse Gram and nonpositive off-diagonal products.
The vertices \(p,p_i,q,p_j\) are distinct. Each consecutive pair
shares \(n-1\) walls, so they give the whole boundary of this polygon.
The partition at \(q\) is \(P=L-\{1,1\}+\{2\}\) as multisets.

There are two ways of paying for \(W\).

* At \(q\) the squared vertex height less the energy of the indicated
  rank-two component equals \(W\). The component determines its
  complementary retaining walls, hence the polygon and its unique
  opposite corner. There is no repeated charge.
* At \(p_i\) release \(n_j\) towards \(q\). This is a mixed release
  with squared edge projection \(W+Y_i^2\). The new wall \(f_j\)
  has just one neighbor \(f_i\) in the diagram at \(q\). Thus this
  directed edge determines both entering walls, their polygon and
  \(p\). The analogous mixed release at \(p_j\) is distinct. Each
  mixed release pays at most once, even across different polygons.
  In particular both mixed releases start in partition \(L\).

Write \(\rho=1/70\) in the target dimensions by the proposed
[inradius estimate](compact_angular_contact_floor.md), and \(1/232\)
in the [control](compact_inradius_moments.md). Each mixed release
above has projection at least \(W+\rho\delta\).

## Scalar prices

For a fixed \(p\), let \(Q_{\rm all}\) be the sum of \(W\) over
the native pairs with \(t_i t_j<1\). Let \(Q_{\rm heavy}\) retain
only bonds of label at least four. The local comparisons have form
\[
               M S+C Q\ge \lambda(k-1) M .                      \tag{5}
\]
For \(s\ge2\), take first \(C=0\) and
\(\lambda=\min_{2\le j\le s}B_j/(j-1)\) by (3).
Two more choices give larger prices at the expense of corner payments.

For all bonds take \(\lambda=as/(s-1)\). When \(k\ge2\), add (4)
over all pairs to get
\[
            M S+\frac{c}{k-1}Q_{\rm all}\ge akM .
\]
Hence for size \(j=k\) use \(A_j=aj,\ d_j=j-1\).

For heavy bonds take \(\lambda=a\). Restrict first to the \(j\)
values \(t_i<1\), still ordered. Each omitted term costs at least
\(a\), exactly its required contribution in (5). The cases \(j=0,1\)
are immediate, and \(j=2\) follows from (3). For \(j\ge3\) all
pairs among positions \(2,\ldots,j\) have contact at least
\(1/\sqrt2\) by the bound on \(t_2t_3\), and less than one.
Also \(t_1>1/4\). Adding (4) on these positions and including
the first term gives
\[
 M\sum_{i=1}^j r(t_i)+\frac{c}{j-2}Q_{\rm heavy}
                   \ge M\big(a(j-1)+r(1/4)\big).
\]
Use \(A_j=a(j-1)+r(1/4),\ d_j=j-2\).

For either choice interpolate the corresponding comparison with
(3). For each \(2\le j\le s\) where \(B_j<\lambda(j-1)\), use
weight \((\lambda(j-1)-B_j)/(A_j-B_j)\) on the corner comparison.
It lies in \((0,1]\) and \(d_j>0\) in every required case.
Thus a single coefficient valid in (5) is
\[
 C=\max_{j:\ B_j<\lambda(j-1)}
       \frac{c\,(\lambda(j-1)-B_j)}{d_j(A_j-B_j)} .
\]
Omit choices already implied by the direct price.

## Lift to the common table

Fix a partition \(L\) with \(s\ge1\). Write \(M_L,D_L\) for its
vertex sums of \(M,\delta\) and \(E_L,Y_L\) for the sums of forward
and reverse squared axes over singleton releases. The former axis
sum is the singleton energy. Introduce three sums over directed native
releases in \(L\),
\[
       Z=\sum(M-X_i^2),\qquad X=\sum X_i^2,\qquad D=\sum\delta .
\]
The reverse square sum is also \(X\) by reversal. In particular
\(Z+X=\sum_p k_p M_p\). The mixed list has totals
\[
 D'=sD_L-D,\quad Z'=sM_L-E_L-Z,\quad X'=E_L-X,\quad Y'=Y_L-X.
\]
Add (1) and (5) using the common scaling of the parent to obtain
\[
        \tfrac74 X+C Q\ \ge\ \lambda(Z+X-M_L).                  \tag{6}
\]
For each nonzero price \(C\) insert both upper bounds for \(Q\).
One is \(\sum_T(m_{PT}-e_{PT})\) on the rank-two types at \(P\)
of the allowed labels, counting the entire pool from five on.
The other is \((Z'-\rho D')/2\) by the two mixed releases.
Every unused mixed projection is at least \(\rho\delta\).
For instance \(B_8=1.759>7/4\). If all singleton releases in a
partition with \(s\ge8\) are native, (6) with no corner charge
forces \(M_L=0\), since \(X\le M_L\). The comparison still applies
when the normalized ordinary mass tends to zero.

For the other rows group the nonsingleton releases having retaining
rank list \(L-\{1\}\). Their ordinary, projection and forward totals
are the sums of \(d_{PT},m_{PT}-x_{PTi},x_{PTi}\) on the corresponding
slots. Subtract \(D',Z',Y'\) respectively. The residual list consists
of the directed ends with nonsingletons at both ends. Each slot
determines exactly one \(L\). All component labellings give the same
retaining ranks for a given deleted node up to its orbit.

On the native, mixed and residual lists the counts are nonnegative
and each projection is at least
\((1+\rho\sum_{r\in L-\{1\}}r^2)\delta\), by the
[energy floor](compact_angular_contact_moments.md#a-lower-bound-for-each-energy)
applied to the retaining diagram. A singleton forward axis costs at
least \(\rho\delta\) in square. For a nonsingleton the squared axis
costs at least \(3\rho\delta\), applying also to the reverse mixed
axis. Indeed project the wall off all other incident normals. Its
remaining squared norm is at most \(3/4\), since it has a bond of
contact at least \(1/2\). The subtracted projection adds to the
wall normal a nonnegative combination with coefficient sum at least
\(1/2\), by the nonnegative inverse with diagonal at least one.
Thus its height before unit normalization is at least
\((3/2)\sqrt{\rho\delta}\).

Finally in the disjoint matching cells sum the three observations
for singleton releases and subtract \(\sum_L(Z,X,X)\). The remainder
consists of mixed disjoint releases, hence is nonnegative and bounded
above by the nonsingleton disjoint cells with the two axes interchanged.
All three measurements use the same directed occurrences.

The exact eight-dimensional control obtains the common rank sums
from the original walls. It reconstructs the native ends and the
disjoint cells, verifies (1) through (5) on the available events,
checks both injections into other incidences, and evaluates every
new row. It tests only the patterns present in the example.
