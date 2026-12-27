# A height bound for every wall

This is a proposed geometric cut for the compact research problem,
subject to review along with the local prices cited below. It uses
the [projection notation](compact_projection.md), in dimension
\(n=9,10\), with arbitrary finite and dotted labels.

**Claim.** Let \(p\) be farthest from the chosen strict interior
point, normalize as \(z_0=p-x\), and put \(F(Y)=-z_0\cdot Y\).
For **every actual unit wall** \(d\),
\[
                           0<F(d)<11/20.                 \tag{1}
\]
Consequently a wall \(c=s_0p-v\) gives the linear comparison
\(x\cdot v>s_0-11/20\), including a wall that closes no axis.
In the scaled variables of [wall prices](compact_wall_prices.md)
the subtracted constant is \(11z/20\) and one uses the **whole**
spatial vector, including its foreign part. The same bound on old
walls reads \(x\cdot n_i<11/20\).

We prove a slightly stronger local statement. For a fixed marked
wall \(d\), let \(q\) be farthest on its facet for the same functional,
\[
 H=F(q)\le1,\qquad F(Y)/H=-(q-y)\cdot Y,\qquad
 a=y\cdot d=F(d)/H,\qquad e=|y|^2<1 .
\]
We will rule out \(a\ge.55\). In particular one need not maximize
over the choice of wall. The only points compared with \(q\)
below are on this facet. We never assume the facet is Coxeter.

## What survives at a facet maximum

Use the old normals \(n_i\) at \(q\), including \(d\), and denote
their inverse Gram by \(C\), with \(D_i=C_{ii}\). Write \(U_i\)
for the unit duals, \(K_{ij}=U_i\cdot U_j\), \(X_i=y\cdot U_i\).
Let \(K_0\) be the component containing \(d\), of rank \(k\),
and let \(L\) be the energy on all other components. In the rest
of the note suppose \(a\ge.55\). Thus
\[
                          D_d a^2+L\le e<1.             \tag{2}
\]
Indeed all old normal coordinates \(y\cdot n_j\) are positive
and the inverse Gram is nonnegative. We use \(J,T,H_0\) for
\(t/(1+\sqrt{1-t^2}),4b/(1+b)^2,4b/(1-b)^2\) respectively.

* All displacements at \(q\) perpendicular to \(d\) satisfy
  the original farthest comparison with \(y\) in place of \(x\).
  In particular \(X_i\ge J(t_i)>t_i/2\) for \(n_i\ne d\), where
  \(t_i\) is the hyperbolic tangent of the actual edge length.
  Also \(X_d\ge a\sqrt{D_d}>t_d/2\). Thus a common opposite
  across components is impossible by the proof in the projection
  notes. Shadow comparisons between distinct opposites use only
  acuteness and still hold on **all** axes.
* If \(c=sq-v\) closes an axis \(i\) of a component \(D\), write
  \(b=|v_D|^2,\ Q=|v_{D^\perp}|^2\). Then \(Q<1\) by the spherical
  replacement and \(b+Q=1+s^2\). We still have \(b>1\), even
  when \(D=K_0\). In fact
  \(y\cdot v_D\ge X_i(v\cdot U_i)>s/2\) by inverse positivity
  after deleting \(i\). In each other component the spatial part
  of \(v\) is a multiple \(wU_j\) of one unit dual, since two
  contacts would give a cycle in the replacement. The shadow
  inequality gives \(w\le s t_j\), so \(wX_j\ge w^2/(2s)\).
  Summing and using \(y\cdot v<s\) proves \(s^2>Q\).
* For **each unmarked component** \(D\ne K_0\) one also has
  the full upper comparison
  \[
                       y\cdot v_D<\sqrt{b-1}.             \tag{3}
  \]
  To see this put \(\beta=-c\cdot d\). The timelike vector
  \(sq-v_{D^\perp}\) is the sum of \(c\) and a nonnegative
  combination of old normals in \(D\). Its product with \(c\)
  is \(1-b<0\), the old products on \(D\) vanish and all
  other products are nonpositive. Add \(\beta d\) to project it
  into the marked facet. All wall inequalities still hold by
  acuteness, with the product on \(d\) now zero. Writing
  \(u=\sqrt{b-1+\beta^2}\le s\), we get
  \[
                  y\cdot v_D<s-y\cdot v_{D^\perp}
                               \le u-a\beta .
  \]
  For \(\beta=0\) this suffices. Otherwise \(\beta\ge1/2\).
  Project \(q\) off \(sq-v_D\) as in the proof of (3b) of the
  projection notes. This feasible displacement \(sv_D/b\)
  also lies in the marked facet. Therefore
  \[
    y\cdot v_D\ge\frac{s}{1+\sqrt{1-s^2/b}}
                 \ge\frac{u}{1+\sqrt{3/4}} .
  \]
  Here \(1-s^2/b=(1-Q)/b\le3/4\).
  Thus \(a\beta/u<2\sqrt3-3<2a^2/(1+a^2)\), where the
  last strict inequality already holds at \(a=11/20\).
  Equivalently \(u-a\beta<\sqrt{u^2-\beta^2}\), as required.

This last step is useful below \(a^2=1/3\). Keeping only the
half-edge inequality would lose it.

## Inherited inputs and scope

The following are the only local prices used. They are pointwise
on the original unmarked components and use \(y\), with their
energies denoted by \(e_D\). They impose no bound on the number of
components at \(q\).

| Rank | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Lower bound | 0 | .09 | .298 | .309 | .448 | .56 | .66 | .70 | .75 |

* Use the [component estimates](compact_projection.md#component-estimates-in-dimensions-nine-and-ten)
  and [individual rows](compact_distance_marginals.md#individual-rows),
  including the [rank six](../../results/compact_wall25_20261223.json)
  and [rank seven](../../results/compact_wall26_20261223.json)
  improvements for chains. We also use \(e_{B_6}\ge.633\),
  \(e_{E_6}\ge.618\), \(e_{A_7},e_{E_7}\ge.70\) and
  \(e_{B_7}\ge.678\). For rank five, if every opposite has
  \(s^2\ge.1543\), use \(.541\) from the
  [height check](../../results/compact_height1_20261223.json)
  for \(A_5,D_5\), and \(.579\) for \(B_5\).
  All these calculations permit exterior components of total
  rank up to \(10-r\). The wall cells use the native norm test
  and (3), with single-wall, two-wall and polygon comparisons
  after clearing **all** foreign normals. The actual points
  are perpendicular to \(d\). The light-end choice and the
  chord and support inequalities use only the component itself.
  In particular the ordinary two-wall option called
  `--faces` in the wall checker does not require a
  global distance bound on another facet. The height check
  uses the ordinary local cells with the indicated lower bound
  on \(s^2\). No heavy-pair budget or global moved-vertex
  calculation is invoked.
* Use the [low dihedral list and two-low test](compact_projection.md#rank-two-below-p_0)
  and the pair floors \(p_0=2-\sqrt3\) on two singletons,
  \(g=\sqrt3-\sqrt2\) if at least one is larger. These use
  (3), interiority, shadow and feasible points supported on the
  two unmarked components. The bound on outside cost for an
  unmarked singleton of energy \(v\) is
  \(Q<v(3+v)/(1+v)^2\) by (3) and the edge comparison.
  In particular \(v<.077\) forces a pure opposite.
  The [reciprocal inequality](compact_distance_paths.md#a-reciprocal-lower-bound)
  then gives
  \[
     X_i\ge z(v)=\sqrt{1+3T(v)}-\sqrt{3T(v)}             \tag{4}
  \]
  on every axis of a nonsingleton except the marked axis.
  This includes the other axes of \(K_0\), since the mixed
  point on the two axes retains \(d\).
* The [rank pair proof](compact_distance_marginals.md#pair-rows)
  gives \(.448\) for \((2,3),(2,4)\). We use \(.448\)
  for \((1,4)\) **only with at most one other component**,
  so its singleton-target argument applies. For \((1,3)\)
  use [the .402 estimate](compact_face_distances.md#smaller-ranks-in-the-same-energy-range).
  The same .402 holds for \((1,4)\) without a component-count
  assumption. Below .402 the rank-four energy is below .414,
  so the selected wall is pure and the first part of the .448
  proof applies. These arguments use only unmarked axes, (3),
  and the product spectrum. The
  [small shared walls](../../results/compact_light1_20261223.json)
  of rank four below .414 are pure, with squared height
  \(.047213\ldots,.298791\ldots,.365685\ldots\) in \(A_4\)
  or \((1+\sqrt5)/2\) in \(H_4\). This uses the selected-wall
  conclusion, not a claim about every wall.

For later arithmetic, a low dihedral of energy below .15 has
one of the two pure data \((3;7),(7;3)\), writing the old label
first. In fact in the low list the larger squared tangent on
these two is
\[
     \tau=\frac{B-3/4}{B/4}\in(.304,.305),\qquad
     B=\cos^2(\pi/7)\in(.81174,.81175).
\]
Every other row has larger squared tangent above .47.
This also gives the .09 price. Below .2 the only additional
possibilities are the pure rows on \(\{3,8\},\{4,5\}\),
the two-contact rows, and possibly \((7;3)\) with outside
cost \(1/4\). The pure rows here have squared height at most
\(1/\sqrt2\). These statements follow by substitution in the
low list. One may bracket \(B\) using the largest root
\(2B-1\) of \(8u^3+4u^2-4u-1=0\).

We give the extra arguments needed for large unmarked total
rank first. They also give local prices when all the components
under discussion are unmarked at an ordinary farthest vertex.

## The last stem bond in \(D_6,D_7\)

Number the stem \(1,\ldots,m=r-2\) with spins \(+,-\).
Use the usual coordinates with stem duals
\(\sqrt2(e_1+\cdots+e_i)\) and spin duals
\((e_1+\cdots+e_{r-1}\pm e_r)/\sqrt2\).
The bonds at \(m-1,m\) have distinct opposites if
\(e_D<.6075\) for \(D_6\), or \(e_D<.6975\) for \(D_7\).
Here and below all numerical comparisons use strict caps.

Indeed a tie permits at most one contact on \(1,\ldots,m-1\)
and at most one on \(m,+,-\). In the first half deletion of
\(m\) leaves \(A_{m-1}\), with heavy weights possible only
at its ends. In the second half deletion of \(m-1\) leaves
\(A_3\), with heavy weights possible only at a spin.
Some native contact is heavy by \(b>1\) and absence of
simply laced Lannér diagrams.

* At 1 a heavy contact cannot be combined with a right contact
  since deletion of \(m-1\) already costs at least
  \(2/3+3/8\). Alone a double bond fails \(b>1\).
* At \(m-1\) a lone double gives the affine star. Any label
  five on the left requires \(m=4\), and the cost on deleting
  \(m\) is at least \(3\cos^2(\pi/5)/2>.981\).
  A left double at \(m-1\) and a spin contact fail deletion
  of \(m\). With a simple contact at \(m\) instead, the
  height squared is at least
  \((m-1)+m/2+\sqrt2(m-1)-1\), with retained cost
  \((m-1)/m\) on deleting \(m\).
* At a spin the double alone gives the affine attachment on
  \(D_4\). Label five costs more than .981 on deleting
  \(m-1\), with height squared at least \(3\cos^2(\pi/5)-1\).
  A spin double plus a left contact forces the latter at
  \(m-1\) by deletion of \(m-1\). The retained cost on
  deleting \(m\) is at least \(1/2+(m-1)/(2m)\)
  and height squared at least
  \((m-1)/2+r/4+(m-1)/\sqrt2-1\).

Each stated height and retained cost violates
\(s^2/(1-q_i)\le H_0(e_D)\) on the specified deletion.
For a left label five at \(m=4\), even the smallest
\(s^2\ge2\cos^2(\pi/5)-1\) gives a ratio greater than
16.9, while \(H_0(.6075)<15.8\).

## Six unmarked directions and a dihedral

Suppose these two components together cost less than .6975,
with at most one remaining old node.
The six must be \(A_6\) or \(D_6\), and the low dihedral has
energy below .1375. Take an end 1 on the chain with its first
three zero-sum coordinates using at most half its energy,
or take the long end in \(D_6\). Then
\[
                          X_1<.596.                     \tag{5}
\]
For the chain, \(X_1^2\le(7/6)(.6075/2)\).
For \(D_6\), the preceding distinct pair gives
\(P_{34}\ge J(\sqrt{3/4})=1/\sqrt3\), where \(P\)
denotes squared projection on the stated axes. Since
\(U_1\) has projection of length \(1/\sqrt3\) onto that
plane,
\[
       X_1\le\sqrt{P_{34}/3}+\sqrt{2(.6075-P_{34})/3}<.582 .
\]

Let \(f=t_1^2<.775\), and let \(s\) be the height of the
opposite \(c\) at 1. If it does not contact the dihedral,
then \(f<.603\). To see this release 1 and the dihedral
direction with squared tangent \(\tau\), using their
intersection or the common perpendicular endpoint on the
dihedral side. This is the positive-combination construction
in [the face comparisons](compact_face_distances.md#a-dihedral-and-one-other-component).
It gives
\[
 X_1\ge\frac{1-\sqrt{1-\tau-u^2}-\sqrt{.1375\tau}}u,\qquad
                 u=\min(\sqrt f,(1-\tau)/\sqrt f).
\]
For \(.603\le f<.775\) one has \(.7765<u<.835\),
\(u^2\ge.603\). For fixed \(\tau\) the expression increases
with \(u\) on this range. At \(u=\sqrt{.603}\) it exceeds
.63, contradicting (5).

Write \(u_0=\sin^2(\pi/7)/(1-4\sin^2(\pi/7))\), so
\(.762<u_0<.763\). The pure dihedral wall has squared height
\(1/(4u_0)\) on \((7;3)\) and
\(4(B-3/4)/3\) on \((3;7)\). Without contact to the
dihedral we must have \(s^2\le f/(1-f)<1.52\).
The product gap therefore leaves only \((7;3)\) with
\(s^2=u_0\). A contact to \((7;3)\) is impossible since
its old label is seven.

For a contact to \((3;7)\) of cost \(w\), the two squared
tangents are \(\tau,\tau/4\). We have
\[
             s^2\ge w/f_j,\qquad
             s^2<(1-w)\,.775/.225 .
\]
Here \(w\ge1/3\), and the next possible cost is \(2/3\).
Thus \(w=1/3,\ f_j=\tau\). A nonzero contact to the
dihedral opposite would add at least the reciprocal of
twice its height to \(\sqrt{w/\tau}\) in the lower bound
on \(s\), by its exact product. This is impossible, so
\(s^2=w/\tau=u_0+1/3\).

In both cases the native norm squared is \(1+u_0-Q'\),
where \(Q'\) is outside cost other than the dihedral.
The only possible further old node is \(d\).
To detail the finite-angle checks, let \(q'\) be the retained
native cost and \(\rho\) the contribution of its contact to
the removed coefficient, as in the wall prices. The weight
at 1 must be
\[
                \beta=\sqrt{(1+u_0-Q'-q')/D_1}-\rho .
                                                               \tag{6}
\]
Without a dihedral contact \(q'+Q'<.5\) follows from
\(f<.603\) and \(s^2>.762\). With one it is less than
\(.35\) by (5) and \(s^2>1.095\).
Consequently the only positive \(Q'\) is \(1/4\).
The only possible native extra is a simple contact on the
first or last node of the remaining \(A_5\), with
\(q'=5/12,\ \rho=5/12\) or \(1/12\), and \(Q'=0\).
These two choices give \(\beta\) in \((.46,.48)\) or
\((.80,.805)\), both gaps. With no extra and \(Q'=1/4\)
formula (6) gives \((.938,.9396)\) on \(A_6\), or
\((.869,.871)\) on \(D_6\). With both zero it gives
\((.938,.9396)\) on \(D_6\). These are gaps as well,
using \(\cos(\pi/9)>.9396\). Thus only \(A_6\) remains,
with no extra and \(Q'=0\).

Now \(t_*^2=u_0/(1+u_0)\in(.432,.433)\). For \((7;3)\)
work at \(q\). For \((3;7)\) go to the other endpoint
\(q'\) of the contacted dihedral edge. All six old chain
normals remain incident. The wall \(c\), orthogonal to the
dihedral opposite, has height \(s\sqrt{1-\tau}=\sqrt{u_0}\)
there, with unchanged chain part and zero remaining part.
Indeed its projection off the two incident dihedral normals
has that height and the same spatial vector. The projected
norm is one. Thus in either location it closes axis 1 at
\(t_*\), while it cannot close 2 since \(K_{12}^2=5/12<t_*^2\).
Formula (3a) of the projection notes gives a point in the
two-axis direction \(W\) with squared hyperbolic sine
\[
       u_0+\frac{(5/12)(1+u_0)}{u_0-(5/12)(1+u_0)}>26 .
\]
All retained walls include \(d\). At the base of this
comparison \(F/H\) is at least \(\sqrt{1-.1375}\), by
projection onto the dihedral plane. Along \(W\) the original
functional has slope at most
\(\sqrt{P_{12}}<\sqrt{7\cdot.6075/10}\) by the light end.
Consequently \(\sqrt{1-.1375}\le1/\sqrt{27}
+\sqrt{7\cdot.6075/10}\), a contradiction.

## Seven unmarked directions and a singleton

With at most one further old node and under the same
combined cap .6975 the only cases left by
the prices are \(B_7,D_7\). Write \(v\) for the singleton
energy, so \(X_1\ge z(v)\) by (4).

In \(B_7\), \(v<.0195\), giving \(X_1>.62\). Number the
stem first, so the unit duals are the normalized initial
segments of ones. If either of the bonds 5,6 or 6,7 has
distinct opposites, the corresponding projection has
\(P\ge J(\sqrt{5/6})>.648\). Thus
\[
                X_1\le\sqrt{P/5}+\sqrt{4(.6975-P)/5}<.57 ,
\]
using the bound on the projection of \(U_1\).
For a tie on all three nodes, deleting 7 permits one
stem contact at most. Deleting 5 shows that the weight at
7 is zero or simple. With zero weight, a double at 6 fails
deletion 5 and an interior double gives the affine star.
At 1 the contact fails the native norm test. A single simple
at \(h\ge2\) gives an affine subset on the wall and
\(h-1,h,\ldots,7\), since the tail after \(h\) costs
\(1/2\) at \(h\). Thus the weight at 7 is simple.
To break the affine path on the wall and \(4,5,6,7\)
there is a second contact at \(h=4,5\) or 6. A cycle must
not survive deletion 5, so \(h=4,5\), and deleting 7
forces a simple contact. At \(h=4\) deletion 5 costs at
least \(.4+.5\) with height squared at least
\(2+7/4+2\sqrt2-1\), exceeding the axial cap.
At \(h=5\) deletion 7 costs at least \(5/7\), giving
\(h_7\ge(5/2+7/4+5/\sqrt2-1)\,7/2>23\).
Hence \(P=X_7^2>.66\), and the same upper bound on \(X_1\)
again contradicts (4).

### The corner in \(D_7\)

Here \(v<.0375\) and \(P=P_{45}\ge J(\sqrt{4/5})>.618\)
by the distinct stem bond. We claim \(P<.633\).
The projection of \(U_1\) onto this plane has length \(1/2\).
If \(P\ge.633\), use
\[
   e_D\ge P+\frac{(z(v)-\sqrt P/2)^2}{3/4}
     \ge .633+\frac{(.544+5(.0375-v)-.398)^2}{3/4}.
\]
For the second step the first expression increases in \(P\)
in this range. Also \(z(.0375)>.544\) and
\(-z'(v)=3z(v)T'(v)/(2\sqrt{3T(v)}\sqrt{1+3T(v)})>5\)
up to .0375. This gives \(e_D+v>.6975\).

Thus every point of the 4,5 polygon has hyperbolic cosine
from \(q\) less than \(1.633/.367<4.45\). Its projected
opposites meet in a corner \(Q\), since the disjoint case
of (10) in the projection notes gives a feasible point with
cosine at least \(\sqrt{3(1+K)/(1-K)}\), \(K=\sqrt{4/5}\).
Let \(C_*=-q\cdot Q\). Write the normalized plane normals
as \(s_i q-\sqrt{1+s_i^2}\,V_i\) for \(i=4,5\), with
unit \(V_i\) in the two-axis cone. If their negative product
is \(g_*\), then
\[
 C_*^2=1+\frac{s_4^2+s_5^2+2g_*s_4s_5}{1-g_*^2}
 \ge\frac{1+K}{1-K}\,\frac{1+g_*}{1-g_*}.
\]
Indeed \(s_4s_5\ge g_*+K\sqrt{(1+s_4^2)(1+s_5^2)}
\ge g_*+K(1+s_4s_5)\). In particular \(g_*<.06\).
Also \(V_4\cdot V_5\le(C_*^2-1)/(C_*^2+1)<.905\)
by the same argument.

Neither wall can tilt toward the other released axis.
To see this, the endpoint cosine for a tilt by angle
\(\theta_i\) is \(\sqrt{1+s_i^2}\sin\theta_i\).
A positive cosine is at least .2. Indeed in the deletion
of 4 the other side is \(A_3\) rooted at the middle node,
giving a projected cosine at least \(1/(2\sqrt2)\) for
a contact there or on a spin. In the deletion of 5 the
other side is \(A_4\) rooted at its last node. Its smallest
positive cosine comes from a simple contact at 1 and is
\[
                \frac{.4/2}{\sqrt{1.6}\sqrt{1-3/8}}=.2 .
\]
These follow by clearing the other retained normals, using
the inverse after deletion as in the
[tilt calculation](compact_projection.md#a-shared-wall-at-low-energy).
The order of the projected rays is \(V_4,V_5\) from
\(U_4\) toward \(U_5\), since each has strictly larger
product with its own axis by cut and shadow. Thus a positive
cosine requires
\(V_4\cdot V_5\ge K\sqrt{1-(.2/4.45)^2}
+\sqrt{1-K^2}(.2/4.45)>.905\).

We now have \(V_i=U_i\). The actual wall product must be
zero and the two supports among retained nodes must be
in separate components of the retained diagram. Indeed a
common part could only be on one of the two old singletons,
which would add at least \(1/4\) to the projected contact.
Hence \(g_*=0\). Put \(h=s_4^2\), so
\[
        s_5^2=\frac{4(h+1)}{h-4},\qquad
        1+h+\frac{4(h+1)}{h-4}=C_*^2<4.45^2 .
\]
In particular \(4<h<12.46\).

### Moving to the corner

Let the actual wall at 4 have removed weight \(\beta\)
and an extra native contact \(\gamma\) at \(j=1,2,3\)
if present. There is at most one, and
\[
        1+h=\frac{8(\beta+j\gamma/4)^2}
          {1-j(4-j)\gamma^2/2-Q_0} ,                    \tag{7}
\]
with \(Q_0\) the cost on old singletons. For a positive
extra the only possibility is
\[
      j=1,\qquad \gamma=1/2,\qquad
      \beta=\cos(\pi/5),\qquad Q_0=0 .
\]
Here are the checks. An extra of label five can only be at
an end and gives \(1+h\ge 8(\cos(\pi/5)/4)^2/
(1-3\cos^2(\pi/5)/2)>17\), even with \(\beta=0\).
Larger labels fail the deletion. Thus the extra is simple
or double, the latter only at an end. With \(\beta=0\), the extra alone
fails the native norm test or gives a simply laced
obstruction or affine star. With \(\beta=1/2\), a simple
extra gives an affine cycle. A double extra already gives
\(1+h\ge 32(1/2+1/(4\sqrt2))^2>13.46\).
A double removed weight gives the affine star at 4 unless
\(j=3\), in which case (7) exceeds the cap. Thus
\(\beta\ge\cos(\pi/5)\). Formula (7) excludes
\(j=2,3\) and positive \(Q_0\). Label six gives an
affine path with node 5, and
\(8(.9009+1/8)^2/(5/8)>13.46\) excludes the entire
remaining finite and dotted range.

The same functional satisfies
\[
   F(Q)/H\ge C_*-\sqrt{.633}\sqrt{C_*^2-1}>.95 ,
       \qquad |y_{A_3}|\le\sqrt{.6975-.618}<.283,       \tag{8}
\]
where \(A_3\) denotes the old nodes \(1,2,3\). In the
first inequality \(C_*\ge\sqrt{(1+K)/(1-K)}>4.23\)
and the right side increases with \(C_*\).

If there is no extra, these three nodes are detached at
\(Q\). Some feasible displacement there in their span
has length at least \(1/\sqrt2\) in Klein coordinates.
For distinct opposites on any bond use construction (3)
of the projection notes at \(Q\), which uses no maximality.
In the common case take the longest of the three axial
displacements. For clarity, write \(b\) for the squared
native norm, \(R\) for the outside cost at this new vertex
and \(s^2=b+R-1>0\). **No** \(b>1\) test is imposed at
this vertex. Two contacts can only be at the ends, and
at least one is heavy to avoid an affine cycle. Then
\(s^2>.478\) and the middle deletion has cost at least
\(3/4\). For a single end contact of squared weight \(w\)
one needs
\[
                  1-3w/2<R<1-4w/3.
\]
Labels four and five give empty intervals of allowed costs.
For simple weight one needs \(5/8<R<2/3\), hence
\(R\ge.65\) and the far end has squared tangent
\((R-5/8)/(1/24)\ge.6\). For a single middle contact,
a double gives the affine star and a five gives squared
tangent above .7 at an end. A simple contact requires
\(R>1/2\), hence \(R\ge7/12\), and gives squared tangent
at least \(1/2\). All other labels fail a retained
three-node test. The cost gaps just used follow from the
individual positive outside costs below \(2/3\) in total
outside rank six:
\[
     1/4,\quad 1/3,\quad 3/8,\quad 2/5,\quad 5/12,
       \quad 3/7,\quad 1/2,\quad 3/5,\quad 5/8,\quad
       \cos^2(\pi/5).
\]
Use the spherical inverse diagonals, including the interior
of \(A_4\) and the spins of \(D_5\). A cost below
\(2/3\) has at most two summands.
Thus (8) gives
\(F(Q)/H\le(1+.283)/\sqrt2\), impossible. Here and in
the next comparison we use that
\(\sqrt{1-\rho^2}+\rho t\) decreases for
\(\rho\ge1/\sqrt2,\ t\le1\).

In the extra case the new chain at \(Q\) is
\((c_4,n_1,n_2,n_3)=A_4\). The old \(n_4\)
contacts just the two ends with weights
\(\beta=\cos(\pi/5),1/2\) and has no outside part.
Its squared height is
\(s^2=(8/5)(\beta^2+1/4)+(2/5)\beta-1>.77\).
It closes the last direction since the retained cost
is \(3\beta^2/2<1\). Indeed the spherical replacement
gives a feasible vertex by projection of \(Q\) off the
retained and replacing normals, using inverse positivity
and acuteness on every other wall. The squared tangent
exceeds .97. The last unit dual has perpendicular
component of length \(\sqrt{1-(3/2)/(8/5)}=1/4\)
off the old \(A_3\), by projecting its unnormalized
dual. Thus its functional value divided by \(H\)
is at most \(.283+1/4\), since the norm of the functional
on the tangent space at \(Q\) is below \(F(Q)/H\le1\).
This again contradicts (8). Both moved points retain the
marked wall.

## Two unmarked components of rank four

Assume their combined cost is below .6975. Each is below
.3885, so its selected pure wall is as in the low list
above. The product of the two
heights is a positive allowed contact. At least one
component costs less than .349, leaving only the first
\(A_4\) entry or \(H_4\) on that side. The first
\(A_4\) height times any other is below \(1/2\).
For \(H_4\) against either remaining \(A_4\) entry
the product is strictly between \(1/\sqrt2\) and
\(\cos(\pi/5)\) for the larger height, or between
\(1/2\) and \(1/\sqrt2\) for the smaller. Thus both
components are \(H_4\).

Use the [extra-side construction](compact_face_distances.md#the-extra-side-forced-by-compactness)
on their first directions, retaining every other component.
We include a direct exclusion at this cap, independent of
the energy or height at the marked singleton.
Write \(H_1^2=(1+\sqrt5)/2\), \(u=5/8\),
\(Y=\sqrt{H_1^2+u}\), and \(R=\sqrt{D_1}>7.4\).
The first two projected sides are
\(H_1q-YU,\ H_1q-YV\) with \(U,V\) orthogonal.
They are disjoint. At the next corner beyond the first
axis there is another wall, projecting to
\(s q-XU-ZV\), with \(Z>0\). The retained cost is
\(w\), and the negative product of the two projections
at that corner is \(l\ge0\). Therefore
\[
 X=(H_1s-l)/Y,\quad Z^2=1-w+s^2-X^2,\qquad
 1+\frac{H_1^2}{u}+
       \frac{(s+H_1l/u)^2}{1-w-l^2/u}
     <(1.6975/.3025)^2 .                                \tag{9}
\]
The denominator is positive by sphericity of the corner.
In particular \(s<5.29,\ l<.791\), giving
\[
 Z^2\le 1+\frac{us^2+2H_1sl}{Y^2}<13.69.
\]
On either side a direct contact to the released node
contributes at least \(R/2\) to the corresponding \(X,Z\).
A contact of weight \(\gamma\) at position \(j=1,2,3\)
of a retained \(A_3\) contributes
\(R\cos(\pi/5)(4-j)\gamma/2\), costs
\(j(4-j)\gamma^2/2\) in \(w\), and on the first side
adds \(j\gamma/4\) to \(l\). These are the inverse
\(A_3\) products, with at most one contact per copy.
Thus \(0<Z<R/2\) forces a retained contact on the second
side, giving \(w\ge3/8\). Now (9) gives \(s<4.19\),
hence \(X<R/2\). Also \(X>0\), since otherwise
\(Z>s\) contradicts \(H_1s\ge YZ\) from acuteness
with the second side. So the first side also has a
retained contact, giving \(w\ge3/4,\ s<2.65\).
Positions 1,2 would already give \(X>2.99\),
impossible. Position 3 gives \(l\ge3/8\), whence
\(1-w-l^2/u\le1/40\), contradicting (9).

## Adding the unmarked prices

Here are the sums needed for the different marked ranks.
All sums are on actual components at \(q\).

* For \(k=1\) the unmarked rank is 8 or 9. A single
  component costs at least .70. For two components the
  individual prices give .6975 except for \(6+2,7+1,4+4\),
  settled above. For three, a rank at least five plus
  \(p_0\) suffices. Three ranks at least three also
  suffice. With two such ranks use \(.448+.298\)
  if the third is a dihedral, or \(.402+.309\) if it
  is a singleton. For \(4+2+2\) use \(.448+p_0\)
  unless both dihedrals are low, when each costs \(>1/4\).
  Four components with a rank at least three cost at
  least \(.298+3p_0/2>.6975\). Four dihedrals suffice
  by the same two-low test, or by three high prices.
  For five, use \(.298+2p_0\) if possible. Otherwise
  there are at least three dihedrals, giving \(2g+.09\).
  Six or more cost at least \(3p_0\) by averaging pairs.
  This contradicts (2).
* For \(k=2\), \(D_d\ge4/3\) gives \(L<.596667\).
  Unmarked rank 7 or 8 contradicts this by the same
  sums, with the following details for the smaller
  threshold. The three-rank exceptions with largest
  at most four and total at least seven cost at least
  \(.298+g\) if a remaining rank is two or larger.
  Four with no rank above two include at least three
  dihedrals, so cost \(2g\) or more. For two components
  the only unresolved sums are \(5+2,6+1\).
  In \(5+2\) the dihedral costs less than .15, so
  its pure common wall has squared height below 1.62.
  Each rank-five wall then has \(s^2\ge.1543\). Indeed
  a contact to the dihedral gives \(s^2>Q\ge1/3\)
  and otherwise use the negative product gap with the
  pure wall. The height price gives \(.541+.09\).
  In \(6+1\) the singleton has \(v<.037\) and
  (4) gives \(X_i>.54\) on the unmarked node of
  \(K_0\). But that dual is perpendicular to \(d\),
  and \(.56+.55^2+.54^2>1\). In this argument even
  the individual prices suffice for \(6+2,7+1,4+4\).
* For \(k=3,4\) we use \(L\ge.448\) on total rank
  at least five. For two components use the individual
  price above rank four or the pair prices for
  \(1+4,2+3,2+4\), or two ranks at least three.
  Three components cost at least \(.298+p_0\) when
  there is a rank at least three and \(3g/2\) otherwise,
  since at least two ranks are then two. Four or more
  give \(2p_0\).
* For \(k=5,6,7\), the respective lower bounds are
  \(.309,.298,.09\) at unmarked ranks at least
  \(4,3,2\). For two components of total rank at
  least three use \(g\), and for three or more use
  \(3p_0/2\). For higher \(k\) use only \(L\ge0\).

## The marked component

The tests on this component use only the half-edge and native
norm facts above, plus comparisons on directions **other**
than \(d\). In particular we do not use (3) here.
By (2), the preceding sums and the spherical inverse diagonals,
the possibilities for \(k\ge3\) are

* an end of \(A_k\), or position 2 up to reversal in
  \(A_k\) with \(k\ge7\),
* the long end of \(B_k,D_k\), \(k\ge5\),
* the end of the longest arm of \(E_7\).

Indeed \(D_i=2i(k+1-i)/(k+1)\) in \(A_k\).
The \(B,D\) stem values are \(2i\), with remaining
values \(k\) in \(B\) and \(k/2\) in \(D\).
The \(H,F\) minima are at least two. The \(E\)
minima are \(8/3,3,4\), with second smallest at
least four in \(E_7\). Here \(D_3\) is counted as \(A_3\).

For any unmarked axis or any pair of them in \(K_0\),
write \(P\) for the squared projection on the indicated
span. If a set of normals \(I\) in \(K_0\) contains \(d\) and
omits these axes' indices, then
\[
             P<1-L-a^2(C_I)_{dd},                        \tag{10}
\]
where \(C_I\) is the **inverse of the restricted Gram**.
The two subspaces are perpendicular, and inverse positivity
gives the subtracted cost. For distinct opposites on a pair,
\(P\ge J(K_{ij})\). Thus a strict upper bound below
\(J(K_{ij})\) forces a tie. No set of five directions
can be tied since a minimal nonspherical diagram contains
every closed direction and the opposite, and has size
at most five.

For \(E_7\), take \(I\) to be the last two nodes of
the longest arm. The other five nodes have each adjacent
\(K^2\ge3/4\), whereas \(P<1-.09-4(.55)^2/3<.507\).
The central inverse diagonal is 24. The three arms of
lengths \(1,2,3\) have diagonals
\((7),(12,4),(15,8,3)\) from the centre outward.
The correlation bound follows by deleting the inward
neighbour, using \(1-K^2=D_i^{\rm deleted}/D_i\).
All five tie, a contradiction.

### Stem and fork

For a mark at 1 and directions at or beyond \(i\) on
the chain or stem, including both spins after the stem,
use the prefix \(I=1,\ldots,i-1\), obtaining
\[
                P<.395+.605/i-L.                         \tag{11}
\]
In \(B,D\) the consecutive stem squared correlations
are \(i/(i+1)\) and the two fork squared correlations
are \((k-2)/k\). For \(k\ge8\) all bonds beginning at
4 or later force ties, including the fork. For \(k=7\)
start at 3 using \(L\ge.09\), and for \(k=5,6\) start
at 2 using \(L\ge.298\). Each gives five tied nodes
except when \(k=5\).

For \(D_5\) the four tied nodes form \(D_4\) and these
four together with the new wall must themselves be
minimal nonspherical. There can be at most one contact
on that \(D_4\), since a path between two would omit
some tied node. At 2 or 3 only a simple bond survives,
by deleting one spin or deleting 2 respectively. At a
spin a double makes the affine attachment to \(D_4\)
and a five or larger fails deletion of the other spin
since an \(A_4\) end remains. This leaves only simple
bonds, impossible.

For \(B_5\), deletion 5 permits just one stem contact.
Deleting 2 leaves a double bond next to 5, so the
weight at 5 is at most simple. If it vanishes, a single
contact on the stem cannot suffice. A simple contact
at \(h\ge2\) gives the affine tail as before, a heavy
one at 2 or 3 fails deletion 5 by valence, a heavy one
at 4 fails deletion 2, and 1 alone misses the required
minimal diagram. With a simple contact at 5 the affine
path through \(2,3,4,5\) forces a second contact there.
Its cycle must contain node 2, so the contact is at 2,
simple by deletion 5. Already \(s^2\ge1+5/4+\sqrt2-1\)
and deletion 4 costs at least \(1/2+1/4\), violating
(11) on axis 4 by the edge comparison.

### Chains of rank five and above

Use \(N=k+1\), so adjacent squared correlations are
\(i(N-i-1)/((i+1)(N-i))\).
Recall the [interior-triple lemma](compact_moved_analytic.md#interior-triples-at-any-vertex).
In rank at least seven a tied triple of consecutive interior
nodes must be 2,3,4 from one end with a pure label-five
contact at that end. This statement holds at any vertex.

For a mark in position 2, (10) with \(I=1,\ldots,i-1\)
gives \(P<1-L-4(i-2)(.55)^2/i\) for \(i\ge3\).
It forces every bond from 4 onward, using the displayed
correlations. In rank at least eight there are five ties.
In rank seven use the triple 4,5,6 as below.

For a mark at 1 in rank 9 or 10, (11) forces both bonds
5,6 and 6,7. Indeed the caps are \(.516,.495834\)
and the respective lower bounds are at least
\(J(\sqrt{2/3}),J(4/5)\). This contradicts the
interior-triple lemma. In rank seven, (11) with \(L\ge.09\)
forces 4,5 and 5,6. The only possible tie on 4,5,6
is a pure contact at 7 with squared weight
\(w=\cos^2(\pi/5)\). But
\[
           t_4^2=\frac{7w/4-1}{w/4},\qquad
           X_4^2\ge J(t_4)^2>.49 ,
\]
whereas (11) on 4 gives \(X_4^2<.457\).
For the mark in position 2 the cap is smaller still.

In rank eight the caps on bonds 4,5 and 5,6 are
\(.54625-L,.516-L\), respectively, against
\(J(K)=.5\) and \(J(\sqrt{5/8})>.490\).
If \(L>.04625\) both ties follow immediately.
Otherwise the only unmarked component is a singleton.
For either pair \(i,i+1\), the length \(r\) of the projection
of \(U_8\) on the plane is \(K_{i+1,8}\), at most
\(.396,.5\), respectively. Thus for a distinct pair
\[
       P\ge J(K),\qquad
       P+\frac{(z(L)-r\sqrt P)_+^2}{1-r^2}
          <.395+.605/i-L .                              \tag{12}
\]
Here the larger span also omits the old prefix of (11),
and (4) gives the extra comparison. The left side increases
with \(P\ge J(K)\), and decreases when \(r\) increases
up to the stated bounds. For \(L\le.02\) use \(z(L)>.62\).
For \(.02<L\le.04625\) use \(z(L)>.51\) and reduce the
right side by .02. In both intervals (12) is impossible
on either bond. Hence 4,5,6 tie, contradicting the
interior-triple lemma.

In ranks five and six, (11) with \(L\ge.309,.298\)
respectively forces every bond from 2 onward. Only
rank five can remain. The four old nodes 2 through 5
and the new wall form a minimal nonspherical diagram.
A heavy contact at 2,3 or 4 fails deletion of one of
the outer tied nodes because both old neighbours remain.
Thus a heavy contact at 5 is necessary, of label at
most five by deleting 2. Another contact could only
be at 1 or 2 since the cycle must contain all tied nodes.
Deleting 3 then leaves the heavy bond internal in a
path of at least five nodes, impossible. A lone double
on the four tied nodes gives finite \(B_5\). Thus the
contact is a five, and deletion 2 costs \(3w/2>.981\),
excluding any outside contact. It gives
\[
                   t_2^2=(5w/3-1)/(w/6),\qquad
                   X_2^2>.41 ,
\]
contrary to \(P<.3885\) on this axis.

### Chains of ranks three and four

In both cases \(L\ge.448\), giving (11) below .2495
on 2,3 and below .149 on any single axis at or beyond
3, and on 3,4 when present. Every direction from 2
onward is therefore tied. Write \(s\) for the common
wall height. There is a heavy native contact by \(b>1\).
Two native contacts must have a path through every tied
node, and a third is impossible.

In \(A_3\) two contacts at 1,3 give
\(s^2>.478,\ q_2\ge3/4\), violating the axis 2 cap.
At 2,3 they give \(s^2>.95,\ q_3\ge1/3\), violating
the axis 3 cap. A lone contact at 1 fails the native
norm test since deleting 3 bounds its weight by
\(\cos(\pi/5)\). At 2 only label five passes the same
two tests, giving \(t_3^2\ge(2w-1)/(2w/3)\)
and \(X_3^2>.29\).

At 3 alone write \(b_3\) for the squared weight.
One needs \(b_3>2/3\), so the label is at least seven.
Deletion 2 permits no outside cost. Then
\[
             t_2^2=3-2/b_3,\qquad X_2^2>.189 .
\]
Labels eight and above give \(X_2^2>.2495\).
For label seven \(s^2=3B/2-1<.218\) and
\(L<1-.55^2-.189=.5085\).
Every split of the other six or seven ranks except
\(5+1,4+2\) exceeds this by the prices. In particular
three dihedrals use the two-low test or two high prices,
and four components cost at least \(2p_0\).
For \(5+1\) the pure wall forces all rank-five squared
heights above .1543 as before, giving .541. For \(4+2\)
the dihedral costs less than .2. Its low wall is pure,
since the only other components have ranks three and four,
excluding the \(1/4\) target. Its squared height is at
most \(1/\sqrt2\), giving a forbidden positive product
magnitude less than \(1/2\) with the pure marked wall.

In \(A_4\) two contacts have positions 1,4 or 2,4.
They give \(s^2>.48,\ q_3\ge5/6\), violating the
axis 3 cap. A lone contact at 2 cannot be heavy by
deleting 4. At 3 a double gives the affine star, a
five gives \(s^2\ge(12/5)w-1\) with \(q_4\ge3w/2\),
and larger labels fail deletion 4. At either end
only label five survives the native norm and deletion
tests. At 1 it gives \(t_4^2\ge((8/5)w-1)/(w/10)\)
and \(X_4^2>.30\), impossible.

At 4 the opposite is pure by deletion 2. Its squared
height is \(s^2=(8/5)w-1<.048\). Now \(L<.516\)
by (2). A remaining rank five costs at least .541
by the same height argument. A rank six costs .56.
No dihedral is low, since its low wall could not
contact the marked \(A_4\) (outside cost at least .4),
and its height squared is less than \(H_0(p_0)=2\),
violating the product gap with this pure wall.
Thus the only possible remaining split of five or six
ranks is \(4+1\). Indeed two dihedrals give \(2p_0\),
a rank three or four with two singletons gives at least
\(.298+p_0\), and four components already suffice.
If the singleton energy were below .104, its contact
bound would exclude a contact to the marked component
and its squared height would be at most \(H_0(.104)\),
again violating the product gap. Thus the other rank
four costs less than .412, so has a pure selected wall
of squared height below 1.62. Its product with the
marked pure wall is likewise impossible.

This exhausts (2), proving the local statement and (1).
The claim is an additional comparison on actual chambers.
It does not certify the nonexistence of such a chamber
or change the accepted dimension bound.

## Optional extension of the transfer to \(a\ge1/2\)

The following refinement concerns the **unmarked prices**.
It does not assert a \(1/2\) bound in (1). The preceding
proof of (1) is independent of it.

The half-edge argument including \(b>1\) still works at
\(a\ge1/2\). Suppose (3) fails for a wall closing an
unmarked component direction. Then \(\beta>0\), and the
same two projections give
\[
  \sqrt{b-1}\le y\cdot v_D<u-a\beta,\quad
  \frac{s}{1+\sqrt{(1-Q)/b}}<u-a\beta,\quad
  1<u/\beta<\frac{1+a^2}{2a}\le5/4 .                  \tag{13}
\]
In particular the last upper bound on \(y\cdot v_D\)
is below \(.6u\).

If \(\beta^2\ge1/2\) and \(u/\beta\le6/5\), the upper
ratio is at most \(7/12\), smaller than
\(1/(1+1/\sqrt2)\). For \(u/\beta>6/5\) we get
\(b>1.22\), hence \(1/(1+\sqrt{.5/1.22})>.6\),
again impossible. Thus \(\beta=1/2,\ u<.625\).
If \(Q\ge1/3\), then
\[
 \frac{s}{u(1+\sqrt{(1-Q)/b})}
 \ge\frac{\sqrt{1+1/(12\cdot.625^2)}}{1+\sqrt{2/3}}>.6 .
\]
Consequently \(d\) is a singleton, \(Q=1/4,\ s=u\),
and \(1<b<1+9/64\). The only outside contact is a
simple one at \(d\).

There can be only one native contact. For two, take
their old connecting path of length \(r\) in nodes.
If all its edges and the two new edges are simple it
is an affine cycle. Otherwise start with all simple
weights on this path and simple contacts at its ends.
The native norm squared on the path starts at one,
and the inverse Gram applied to the two contacts is
the all-ones vector. Increasing any edge or contact
weight to \(1/\sqrt2\) raises the norm squared by
at least \(2(1/\sqrt2-1/2)\), by evaluating the dual
quadratic form \(2v^tz-z^tB_{\rm path}z\) at the
all-ones vector, where \(v\) is the vector of contacts.
The full norm is at least this restricted norm.

For rank at least two the single native contact has
weight below one by \(D_i\ge4/3\). Using
\(1<D_i\gamma^2<1+9/64\) gives just

* a label five at an end of \(A_4,A_5,A_6\),
* labels seven or eight on \(A_2\),
* a simple contact on a spin of \(D_9\), already
  affine on the \(D_8\) tail.

For completeness, in a dihedral the norm is
\(\cos^2(\pi/m)/\sin^2(\pi/k)\) for old label \(k\)
and new label \(m\). The first strictly indefinite
possibilities at \(k=4,5,6,7\) already exceed
\(1+9/64\), and at \(k\ge7\) even a simple contact
suffices. For \(A_r,\ r\ge3\), a simple contact is
excluded by the simply laced test. A heavy contact at
an interior node either gives the affine star for a
double or already exceeds the norm range. The end
diagonal \(2r/(r+1)\) leaves exactly the stated fives.
In \(B,D\) use the diagonals above. In \(E\) any
heavy contact costs at least \(4/3\) and a simple one
is impossible. In \(F_4,H_3,H_4\) every diagonal is
at least \(24/5\) except \(4\) at the ends of \(F_4\)
and \((5+\sqrt5)/2\) at the smaller end of \(H_3\).

In the chain-end case deletion 2 retains cost
\(\cos^2(\pi/5)+1/4<1\), so this wall closes 2.
With \(t_1^2=1-.75/b\) and
\(t_2^2=t_1^2/K_{12}^2\), we have \(t_2^2> .7\)
by substitution. Thus
\[
 y\cdot v_D=\sqrt b\,X_1
    \ge\sqrt b\, K_{12}J(t_2)
    =\frac{s}{1+\sqrt{1-t_2^2}}>.6s ,
\]
contradicting (13).

In \(A_2\), \(t_1^2=1-.75/b>1/4\) so the second
axis has a distinct opposite. By shadow
\(t_2\ge1/(2t_1)\), and
\[
        e_D\ge J(t_2)^2>
        J\bigl(\sqrt{(1+9/64)/(4\cdot.625^2)}\bigr)^2
        >.31 .
\]
This cannot occur in the low dihedral table.
For the remaining possibility of rank one,
\(s>.25/(2\sqrt3-3)>.538\) by (13).
Then \(e_D\ge J(s/\sqrt{.75+s^2})^2>.08\).
Such a singleton contacts only the mark.

These last two exceptions leave the price inputs intact.
The rank-two exception uses only its high price \(p_0\).
In particular a pair involving it and another nonsingleton
already costs more than \(g\), and one with a rank
three or four costs more than .448. For pairing with
a singleton below \(g-.31\) the proof of \(g\) uses
purity of that singleton, the native norm, and the
two-axis comparisons. The rank-one exception cannot
occur in any use of (4) below .077. Every invocation
of a singleton contact bound at a higher threshold in
the inherited pair prices serves to exclude a contact to
another **unmarked** component, which is automatic in
this exception. When a singleton has only a marked
contact, the edge and product arguments against a pure
selected wall on another component remain unchanged.
Thus for the \(A_2\) exception the other six or seven
unmarked ranks still cost at least .448 by the preceding
sums, impossible with \(.31+.25\).

In particular (3) transfers to every unmarked
nonsingleton when \(a\ge1/2\). For unmarked singletons
the only possible failure is the specified pure native
dotted weight with one simple contact to the marked
singleton, at energy above .08. The unmarked rank-eight
estimate .6975 continues to hold for \(k=1\) throughout
this wider range. The tests in the marked component
itself used the stronger hypothesis \(a\ge.55\).
