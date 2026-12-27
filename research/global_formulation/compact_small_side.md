# Reducing the components at a farthest vertex

This is a proposed geometric input to the
[joint angle model](compact_joint_angles.md). It concerns dimensions
nine and ten. The [triple table](#coverage-of-triples) and
[comparisons for two larger components](#two-components-of-ranks-at-least-three)
leave just three kinds of data at the marked vertex. They are a connected
diagram, a singleton beside a large component or a dihedral beside a
large component. In both pairs one wall closes every small direction
and is perpendicular to the old normals of the larger component.
We do not have an exclusion of these last three cases.

## A singleton and a dihedral beside rank six

Write \(S,D,A\) for the components of ranks \(1,2,6\).
This is a proposed local price argument under review. Use the
[short-wall estimates](compact_terminal_distances.md#a-short-wall-in-ranks-five-and-six).
With a short wall on \(A\) we already have
\(.18+(2-\sqrt3)+.56>1\). Otherwise \(e_A\ge.61\), so
we need only consider
\[
                      E=e_S+e_D<.39 .
\]
Here is a reduction to five fixed configurations on the first
three axes. The final step tests these configurations against every direction in \(A\).
All energies and edge inequalities refer to the original
farthest vertex \(p\).

Use the notation and inequalities (1)–(5) of the
[projection argument](compact_projection.md#one-point-one-energy-budget).
Put \(u=t_S^2\), \(F(b)=J(\sqrt b)^2\). Thus \(e_S\ge F(u)\),
\(T(E)<.808\). On a wall of squared height \(h\), a retained cost
\(q\) gives squared tangent \(h/(h+1-q)\). A contact on \(A\)
costs at least \(3/7\), by the inverse diagonals of \(A_6,B_6,D_6,E_6\).
We use three observations.

1. For a contact of cost \(w\) from one of \(D,S\) to the other,
   the shadow gives \(h_i t_j^2\ge w/(1-q_i)\), where \(h_i\)
   denotes the squared edge sine. By (4), \(w/(1-q_i)<4/5\).
   More generally \(H(e_D)T(e_S)<4/5\), and likewise with the
   energies exchanged. In fact the right side in (4) at \(b=4/5\)
   is at most \(\sqrt6(.39)+.39^2/4<1\).
2. For edges with opposites missing each other's components, the
   sum of squared tangents is at most \(T(E)<.808\). Indeed (3)
   gives \(\min(R,1/R)\le T(E)\) for this sum \(R\). Compactness
   excludes equality \(R=1\), and \(R\le2T(.195)<1/.808\).
3. A singleton opposite can contact \(D\) only at a simple node
   of \(A_2\), at cost \(1/3\), with no further outside contact,
   by observation 1. In this case \(e_S>.13\), by the singleton
   bound \(Q<e_S(3+e_S)/(1+e_S)^2\). In particular \(e_D<.26\),
   so \(D\) has a common wall. If \(e_D\ge p_0=2-\sqrt3\),
   we have \(e_S<.123\), and the same singleton bound makes its
   wall pure. A contact at an \(A_2\) node may be at either end.

## A common opposite on the dihedral

Write \(c,d\) for the opposites on \(D,S\) respectively.
For \(c\) put \(h=s_c^2\), \(Q=\) outside cost, \(m=1+h-Q>1\),
\(M=\) larger squared native contact weight, and
\(f=\max_i t_i^2=h/(h+1-Q-M)\). A nonzero native contact has
a finite label, since the opposite is common. The smallest
possible \(f\) exceeds \(.304\), by the [common-wall table](compact_terminal_distances.md#two-dihedrals-beside-a-component-of-rank-at-least-five) for
\(Q=0\) above and monotonicity in \(Q\). Thus \(e_D>.09\)
and \(e_S<.30\). Write \(Q_S\) for the outside cost of \(d\).

**No contact in either direction.** The product of \(c,d\)
is strictly negative even if both contact \(A\), since their
outside dot product is at most \(\sqrt{Q Q_S}<s_c s_d\).
Thus \(h s_d^2\ge1/4\), so
\[
 .808> f+u\ \ge\
 \frac{h}{h+1-Q-M}+\frac{1}{1+4h(1-Q_S)}
 \ \ge\ \frac{2}{1+2\sqrt{(1-Q-M)(1-Q_S)}} .
\]
The last step follows by minimizing in \(h>0\) when
\(4(1-Q-M)(1-Q_S)>1\). Otherwise the preceding sum is
at least one. Consequently \((1-Q-M)(1-Q_S)>.54\).
This forces \(Q=Q_S=0,\ M=1/4\). The wall product has
magnitude exactly \(1/2\), since replacing \(1/4\) by \(1/2\)
in the product bound raises the minimum to
\(2/(1+\sqrt{3/2})>.808\).

Let \(k\) be the old dihedral label. For one simple contact
\(m=1/(4\sin^2(\pi/k))\), for two \(m=1/(2-2\cos(\pi/k))\).
The condition \(m>1\) requires \(k\ge7\) or \(k\ge4\),
respectively. At \(k=10\) or \(5\), respectively,
\(h=m-1=(1+\sqrt5)/2\), and
\[
            \frac{h}{h+3/4}+\frac1{1+4h}>.808 .
\]
This expression increases for \(h\ge1\). Hence the only data are
\[
                   (7;3),\quad (8;3),\quad (9;3),\quad (4;3,3).
                   \tag{P}
\]
Here \(s_d^2=1/(4h)\).

**Contact from \(D\) to \(S\).** Apply observation 1 to the
edge retaining the largest native contact. Its denominator is
\(1-Q-M\). This forces \(M=1/4,\ Q=1/4\), with no contact
to \(A\). As before \(k\ge7\) or \(k\ge4\), so \(d\) misses
\(D\). If \(-c\cdot d\ge1/2\), the product formula gives
\[
        \sqrt{hu}\ge\frac12+\frac12\sqrt{\frac{1-u}{1-Q_S}}
          >\frac{1}{\sqrt2}
\]
since \(u<.808\). Then \(H(e_D)T(e_S)\ge2hu>1\),
impossible. Thus \(c\perp d,\ u=1/(4h)\), and
\(f=1/(1+2u)\). At \(k\ge10\) or \(k\ge5\), respectively,
\(h=m-3/4>1.868\), so \(u<.134\).
For \(u\le.11\), \(F(1/1.22)>.39\). For \(.11\le u\le.134\),
\(F(1/1.268)+F(.11)>.39\). This leaves the same list (P).

In particular \(u<.433\), using \(.81174<\cos^2(\pi/7)<.81175\).
If \(d\) touched \(A\), the excess over one of its squared
native length would be
\[
        s_d^2-Q_S=\frac{u-Q_S}{1-u}
                      <\frac{.433-3/7}{.567}<.008 .
\]
But \(u>Q_S\ge3/7\), and (3b) gives
\(s_d^2-Q_S>X_S^2\ge F(3/7)>.13\).
Thus \(d\) is pure. Moving the base to the endpoint on \(S\)
interchanges the two singleton walls and gives precisely (P)
with the pure product of magnitude \(1/2\).

**Contact from \(S\) to \(D\).** The old type is \(A_2\)
and \(Q_S=1/3\) by observation 3. The preceding case excludes
a reverse contact. Also \(c\) cannot touch \(A\). Indeed \(m>1\)
on \(A_2\) requires a weight of label at least four, so
\(Q\ge3/7\) would give \(1-Q-M\le1/14\) and \(h>3/7\),
hence \(f>6/7\). With \(Q=0\) and \(f<T(.26)<2/3\), the
common-wall formula leaves just
\[
                (3;7),\quad(3;8),\quad(3;9),\quad(3;3,4).
\]
Indeed the next cases \( (3;10),(3;3,5),(3;4,4)\) have
\(f\ge2/3\). We have \(h<.472,\ f<.604\).
At the contacted node of squared tangent \(f_j\) a strictly
negative wall product would require
\[
 s_d\ge\sqrt{1/(3f_j)}+1/(2\sqrt h)>1.46,
 \qquad s_d^2\le(2/3)H(.30)<1.64 ,
\]
a contradiction. Hence \(s_d^2=1/(3f_j)\) and
\(u=1/(1+2f_j)\). For a single native contact the smaller
\(f_j=f/4\) gives \(u>.768\), impossible since
\(T(.30)<.711\). In the last case the smaller and larger
tangent squares lie in \((.385,.387)\) and \((.485,.486)\).
Contact at the smaller would imply
\[
 E\ge \frac{(J(\sqrt{.385})+J(\sqrt{.485}))^2}{3}
                 +F(1/(1+2(.387)))>.39
\]
by adding the two projections of mutual cosine \(1/2\).
Thus \(d\) contacts the node giving the larger tangent.
At the endpoint on this axis the retained node and \(c\)
form the new dihedral. The released node is its common opposite,
and \(d\) is now pure with product \(-1/2\) against that node.
This again gives (P).

In the last two paragraphs the change of base describes incidence
and distances only. Both new pairs of opposite walls really do
close their stated edges. At the new vertex the six normals on
\(A\) are still perpendicular to the three-dimensional space of
the configuration. In that space the two singleton walls are
disjoint, and each triangle wall together with either of the
other two is spherical. Projection off the retained normals
and the proposed closing wall gives the endpoint in each case,
with every other original wall passing by acuteness.
There is no claim that the changed vertex is farthest.

## Distinct opposites on the dihedral

Now \(e_D\ge p_0\), so the singleton opposite \(d\) is pure.
It has \(s_d^2=u/(1-u)\), \(u<T(.123)<.391\). Write the two
dihedral opposites as
\[
 c_i=s_i p-(s_i/r_i)V_i-\beta_i U_S-W_i,\qquad
             k=V_1\cdot V_2,\quad v=r_1 r_2 .
\]
Here \(V_i\) is a native unit vector in the cone of the two old
dual directions and \(W_i\) is on \(A\), with \(Q_i=|W_i|^2\).
Then \(1/2\le k\le v,\ r_i\le t_i\). Projecting onto the two
native axes as in (3) gives the squared displacement parameter
\[
 R=\frac{r_1^2+r_2^2-2kv}{1-k^2},\qquad
 \frac{2v}{1+k}\le R\le\frac{2T(e_D)}{1+k}.
\]
The upper bound follows by increasing both \(r_i\) to
\(\sqrt{T(e_D)}\), since \(r_i\ge k\). In particular
\(R<4(.808)/3<1/.808\), so (3) implies \(R\le T(e_D)<.808\).

**Neither \(\beta_i\) is positive.** By observation 2 both
\(r_i^2<.808-u\). Adjoin the perpendicular singleton displacement
to (3). The squared parameter is now \(R+u\), since the two
projected dihedral normals have no singleton part and \(d\)
has no dihedral part. All coefficients in (3) remain nonnegative
with the same scaling rule, so the same test applies. We have
\[
           R+u\le4(.808-u)/3+u<1/.808 ,
           \qquad R+u\le T(E)<.808 .
\]
But \(s_i s_d\ge1/2\) implies
\(r_i^2\ge s_i^2/(1+s_i^2)\ge b=(1-u)/(1+3u)\).
Thus \(R\ge2\max(k,b)/(1+k)\ge2b/(1+b)\), which gives
\[
                  R+u\ge(1+u^2)/(1+u)\ge2(\sqrt2-1)>.808 .
\]

**Both \(\beta_i\) are positive.** Since \(\beta_i\ge1/2\),
\[
 \frac{\beta_i^2}{s_i^2}\ge\frac{1-r_i^2}{3r_i^2}.
\]
Acuteness and \(W_1\cdot W_2\ge0\) imply
\(v-k\ge\sqrt{(1-r_1^2)(1-r_2^2)}/3\). The radicand equals
\((v-k)^2+(1-k^2)(1-R)\). Consequently
\[
          \frac{.808}{2}-\frac{k}{1+k}
    \ \ge\ \frac{v-k}{1+k}
    \ \ge\ \sqrt{\frac{1-k}{1+k}\frac{1-.808}{8}} .
\]
This fails at \(k=1/2\) and for every larger \(k\). Indeed
the difference of the two outside expressions is convex in
\((1-k)/(1+k)\) and negative at both endpoints \(0,1/3\).

**Just \(\beta_1>0\).** Its shadow gives \(s_1^2\ge1/(4u)\),
hence \(r_1^2\ge1/(1+3u)\). It follows that \(u>.079>T(.02)\)
and \(R,r_i^2\le T(e_D)<T(.37)<.789\).
Thus \(k<.789/(2-.789)<.652\). The old type is \(A_2\), and
neither projected direction rotates away from its original axis.
Indeed a retained native contact has weight at least \(1/2\).
The squared native length is at most \(1/(1-r_i^2)\), so such
a rotation has sine greater than \(\sqrt{.211}/2\). By shadow and the
edge equation \(V_i\cdot U_j\le r_i t_j<r_i\le V_i\cdot U_i\)
for \(j\ne i\), so both vectors remain on their own sides of
the bisector. In the sector of angle \(\pi/3\) this would give \(k>.68\).
We conclude that \(k=1/2,\ t_i=r_i\).

Observation 1 gives \(\beta_1=1/2\). If \(-c_1\cdot d\ge1/2\),
then
\[
             s_1\sqrt u\ge(1+\sqrt{1-u})/2>\sqrt{3/4}
\]
since \(u<.391\). This implies \(H(e_D)T(e_S)>1\), impossible.
So \(s_1^2=1/(4u)\).
If \(Q_1\ge3/7\), then \(r_1^2\ge z=1/(1+9u/7)\), giving
\[
               R\ge z+(1-z)^2/(3z).
\]
Indeed \(r_2\ge1/(2r_1)\) and the displayed function increases
for \(z>1/2\). On the three intervals cut at \(.2,.3\) in
\([0,.391]\), the right side exceeds \(.812,.756,.721\)
respectively. But \(T(e_D)\le T(.39-F(u))\) is below
\(.808,.752,.712\) respectively. Thus \(Q_1=0\).

Observation 2 gives \(t_2^2<.808-u\). Consequently
\[
 0<(-c_2\cdot d)^2\le
       \frac{u(.808-u)}{(1-u)(.192+u)}<1/2 ,
\]
so \(-c_2\cdot d=1/2,\ s_2^2=(1-u)/(4u)\).
Since \(v\le3R/4<.592\),
\[
        -c_1\cdot c_2=s_1s_2(1-1/(2v))
                 <(1-.5/.592)/.316<1/2 .
\]
Hence \(v=1/2\). Substitution in \(r_i^2=s_i^2/(1+s_i^2-
\beta_i^2-Q_i)\) gives
\[
       4(1-u)=(1+3u)(1+3u-4uQ_2),\qquad
       t_1^2=\frac1{1+3u},\quad t_2^2=\frac{1+3u}{4}.
\]

If \(Q_2\ge3/7\), then \(27u^2+58u-21\ge0\), so \(u>.315\).
For \(Y=t_2U_2+\sqrt u\,U_S\) we have
\(.801<|Y|^2=(1+7u)/4<.808\), in particular \(u<.319\).
The displacement \(Y\) is feasible by (3). Projection onto it
costs at least \(F(.801)>.38\) and contributes at most
\((t_2/2)\sqrt{.39/.801}<.245\) to \(X_1\). But
\(X_1\ge J(t_1)>.418\). Thus the energy on these three axes
exceeds \(.38+(.418-.245)^2>.39\). Therefore \(Q_2=0\).

The remaining data have
\[
  9u^2+10u-3=0,\qquad
  s_1^2=1/(4u),\quad s_2^2=(1-u)/(4u),\quad s_d^2=u/(1-u).
\]
The six walls form the Lambert cube with its three acute angles
equal to \(\pi/3\). Indeed the three opposite pairs are disjoint
by these heights and the native lengths, the three simple bonds
are the old \(A_2\), the contact of \(c_1\) to the old singleton
and the contact of \(c_2\) to \(d\). All other products vanish.
Choosing one wall from each opposite pair gives a spherical
diagram. Projection onto these walls with all six normals of
\(A\) retained gives each corner, and every other original wall
passes by acuteness.

## Testing the remaining six axes against the same face

We give the exact construction of the local inequalities in
[the small face calculation](../../scripts/check_compact_small_side.py).
Use the configuration at the original vertex. Do not transport the
farthest assumption. For each of the four entries in (P), use the
three positions just derived, with no contact between the old factors,
with \(c\) touching the singleton, or with \(d\) touching the
dihedral. The labels ending in 0, 1 and 2 distinguish these positions
in this order. Together with the cube this gives thirteen choices.
All are necessary data. Some may be geometrically impossible.

Let \(C\) be the inverse old Gram matrix on the three small directions,
with the singleton first. Write vectors on this subspace in the old
dual basis. Thus \(\langle a,b\rangle_C=a^TCb\) is the spatial
product. For each additional small wall write \(H_jp-V_j\), using
the **unit** normal and \(H_j>0\). All its components lie in this
Lorentz subspace of dimension four. Both the old and additional small
walls are perpendicular to the six old normals of \(A\).

### A common lower bound on the small energy

Intersect triples of small walls by solving for \(p-y\).
An old equation sets one coordinate of \(y\) to zero. The other
equations are \(\langle V_j,y\rangle_C=H_j\). Keep triples for
which the linear system is invertible and \(|y|^2<1\). The three
normals span a spacelike space because they are independent and
perpendicular to this timelike vector. Orthogonally projecting
\(p\) off their span adds a nonnegative combination of the three
normals by inverse positivity. The other original inequalities
therefore hold by acuteness, and the six old equalities are unchanged.
The resulting unit point \(q=(p-y)/h,\ h=\sqrt{1-|y|^2}\), is in
the chamber. An inconclusive triple can be omitted.

Use \(x_s\) for the original centre component on the small side.
We have \(\langle x_s,y\rangle_C\ge 1-h\). For any nonnegative
weights on these inequalities put
\[
 Y=\sum w_j y_j,\quad b\le\sum w_j(1-h_j),\quad d\ge|Y|^2.
\]
For \(b,d>0\), we get \(E\ge b^2/d\) and
\[
           |x_s-(b/d)Y|^2\le E-b^2/d .
\]
The checker proposes weights by solving small Gram systems,
rounding down to four decimal places and replacing negatives by zero.
Only the displayed inequalities enter the proof. Denote the best
certified lower bound by \(L\), starting at \(.3178\) from
\(\sqrt3-\sqrt2\). If \(L\ge.39\) the case is finished. Otherwise
use \(e_A<1-L\). Bound each product \(\langle x_s,W\rangle_C\)
by Cauchy on the ball just obtained with \(E\le.39\), intersected
with \([0,\sqrt{.39}|W|]\) for vectors \(W\) in the positive dual
cone. With no improving weights the latter interval suffices.

### The same wall height at every small vertex

For a unit wall closing direction \(i\) on \(A\) write
\[
                 c=sp-v-W,\quad W\text{ on the small side}.
\]
The squared outside cost \(Q=|W|^2\) satisfies the
[contact bound](compact_wall_prices.md#two-consequences-of-the-same-projection)
\[
 Q<\frac{e_A(3+e_A)}{(1+e_A)^2}
  \le\frac{(1-.3178)(4-.3178)}{(2-.3178)^2}<\cos^2(\pi/12).
\]
Thus on the singleton and on at most one of the two dihedral nodes,
the possible coefficients of \(W\) are zero or the cosines for
labels 3 through 11. The two nodes cannot both be touched since
they form a connected component of the spherical replacement.
Use every such \(W\) with admissible cost.

For each small opposite simultaneously,
\[
          s H_j-\langle W,V_j\rangle_C
        \in \{0\}\cup\{\cos(\pi/m):m\ge3\}\cup(1,\infty).
\]
Intersect these tests on the single variable \(s\). The comparison
uses enclosures of the cosines through label 20 and the whole
interval \([\cos(\pi/21),\infty)\) thereafter. To apply this to a
[wall interval](compact_wall_prices.md#covering-the-wall-distances),
write \(z\) for the scale of the wall and \(D_i\) for the inverse
old diagonal on \(A\). For retained native cost \(q_0\) one has
\(z^2=D_i/(s^2+1-Q-q_0)\). The numerator of the axial time at
\(p\) is \(zs\), and the native part is \(zv\). Use
\[
      zs-z(.55+\langle x_s,W\rangle_C)
         \le x_A\cdot(zv)\le zs-z\langle x_s,W\rangle_C
\]
by the [marked-wall bound](compact_marked_wall.md) and interiority.

At each small vertex \(q=(p-y)/h\) set
\[
       t=\frac{z(s-\langle W,y\rangle_C)}{h\sqrt{D_i}},
       \qquad f=\frac{1-\langle x_s,y\rangle_C}h .
\]
Here \(t>0\) since \(s^2>Q\). Project \(zc\) off the three
incident small walls and all old normals in \(A\) except \(i\).
The projected vector is \(\sqrt{D_i}(tq-U_i)\), by orthogonality
of the two old factors. This projection adds a nonnegative
combination of the retained normals. If \(t<1\), projecting
\(q\) off this vector gives a positive multiple of \(q-tU_i\).
The product with the new wall is zero, and every other wall
inequality holds by acuteness or orthogonality. If \(t>1\),
\(tq-U_i\) itself has nonpositive products with all the walls,
including \(c\), since its product with the projected vector is
\(\sqrt{D_i}(1-t^2)<0\). Both points are future timelike.
Normalizing and applying the farthest inequality gives
\[
 x_A\cdot U_i\ge
 \begin{cases}
 (f-\sqrt{1-t^2})/t&0<t<1,\\
 tf-\sqrt{t^2-1}&t>1 .
 \end{cases}
\]
On an interval containing one the calculation simply drops this test.
All lower bounds are rounded down, and when there are several
admissible \(W\)'s the weakest bound in each coordinate is used.
The [wall calculations](compact_wall_prices.md#from-cells-to-prices)
then apply in the same six coordinates with their common energy cap.

### Result for ranks \(1,2,6\)

The [interval check](../../results/compact_threeside3_20261223.json)
covers every choice in (P) at each of its three base positions
and the cube. The table gives the certified lower bounds on the
sum of the two smaller energies. Columns refer to the position
at the original vertex.

| Small face | No contact between factors | Dihedral touches singleton | Singleton touches dihedral |
|---|---:|---:|---:|
| \((7;3)\) | .321846 | .330438 | .328784 |
| \((8;3)\) | .330227 | .336742 | .339747 |
| \((9;3)\) | .364214 | .370006 | .376590 |
| \((4;3,3)\) | .364973 | .381558 | .367975 |

For the cube the bound is \(.351837\). For each of the thirteen
bounds \(L\), all of \(A_6,B_6,D_6,E_6\) were tested at the cap
\(1-L\). All 52 tests passed. Subject to the geometric inputs,
this gives the price one on \(1,2,6\). The
[first invocation](../../results/compact_threeside1_failure_20261223.json)
stopped on a missing command argument before any comparison.
The [earlier receipt](../../results/compact_threeside2_20261223.json)
uses a superseded spectrum test. When a scale interval starts
at zero the actual contact has no finite upper bound. The corrected
checker keeps that entire interval in this test, allowing arbitrary
dotted contacts. All counts here use the corrected rerun.
The successful invocation used the following arguments under the
[research watchdog](compact_distance_replay.md#replay-on-retained-inputs),
with a fresh trace path for a replay.

~~~sh
run_compact_check small_side_replay scripts/check_compact_small_side.py \
  --types A6 B6 D6 E6 --energy 1 --trace results/small_side_replay.jsonl \
  --split 4 --links 1 --bisect 1 --limit-label 16 --cover 8000 --depth 28
~~~

## Two singletons beside rank seven

The same calculation applies to a quadrilateral with one continuously
variable side. Suppose the component ranks in dimension nine are
\(1,1,7\). Write \(e_1,e_2\) for the singleton energies and
\(E=e_1+e_2\). The seven costs at least \(.70\). The smaller singleton
therefore has energy below \(.15\). Its opposite cannot contact the
seven since the contact cost would be at least \(7/16\), greater than
\(.15(3.15)/(1.15)^2\). If the seven has a short wall its squared
height is below \(.146\), whereas the small singleton's opposite
has squared height below \(H(.15)<1\). Their product is forbidden
since both walls miss the other's component and the short wall
is pure. Use the [rank seven price](compact_terminal_distances.md#ranks-seven-and-higher)
for the remaining case. Hence
\[
                      2-\sqrt3\le E<.295 .
\]

Write \(c_i=s_ip-v_i\) for the singleton opposites, \(u_i=t_i^2\).
They are distinct. We have \(s_1 s_2\le H(.15)<1\) since \(\log H\)
is concave on \((0,.30)\). A contact between a singleton opposite
and the other old singleton must have weight \(1/2\). Otherwise
\(w/(1-q)\ge1\) in the [contact inequality](compact_projection.md#inequalities-on-different-components).
If the same wall also touched the seven, the ratio would be at
least \((1/4)/(1-1/4-7/16)=4/5\), again impossible by that inequality.
Both singletons cannot have such a contact. The native parts have
lengths greater than one by (3b) and its proof, so the spatial inner
product would exceed one.

**No contacts between the two components.** Put \(R=u_1+u_2\).
Then \(R\le 2T(.15)<1\), so (3) gives \(R\le T(E)<.711\).
The outside parts of the two opposites have lengths smaller
than \(s_1,s_2\), hence the wall product is strictly negative.
Its magnitude is at least \(1/2\). If either wall touched the seven,
\[
 \frac14\le s_1^2s_2^2
 \le\frac9{16}\frac{u_1u_2}{1-R+u_1u_2}
 \le\frac9{16}\left(\frac{.711}{2-.711}\right)^2<\frac14 .
\]
Thus both are pure, and the same upper bound without the factor
\(9/16\) gives \(s_1s_2=1/2\) by the gap up to \(1/\sqrt2\).
Order the two axes so \(u_2\le u_1\).

**A contact from the first opposite to the second singleton.**
The second opposite misses the seven too. Otherwise
\(e_2>.19\) by the contact bound, and \(H(e_1)T(e_2)\ge1/3\)
by the shadow on axis two. But for \(y=e_2>.19\) and \(a=.30-y\),
\[
 \frac{d}{dy}\log(H(a)T(y))
 =-\frac{1+a}{a(1-a)}+\frac{1-y}{y(1+y)}
 <-1/a+1/y<0 .
\]
At the left endpoint \(3H(.11)T(.19)<1\), a contradiction.
Now \(s_1s_2\ge\sqrt{1+s_2^2}/2\) with equality, since a positive
excess would be at least \(1/2\) and force \(s_1s_2>1\).

In the order of these two cases put \(a=0,1\) respectively.
Writing \(y=u_2\), we have
\[
   s_1^2=\frac{1-(1-a)y}{4y},\quad s_2^2=\frac y{1-y},
   \quad u_1=\frac{1-(1-a)y}{1+3y}.
\]
There are four vertices of the small face. Their Klein displacements
on the two orthogonal axes are
\[
     (0,0),\quad(\sqrt{u_1},0),\quad(0,\sqrt y),\quad
                        ((1-ay)\sqrt{u_1},\sqrt y).
\]
Each adjacent pair of defining walls is spherical, so projection
gives a point in the chamber, including the last one. Direct
substitution gives its displayed coordinates. For \(a=0\) use the
diagonal from the first vertex to the last. For \(a=1\) use the
diagonal joining the middle two. In both cases the squared hyperbolic
tangent of its length is
\[
                  R(y)=\frac{1+3y^2}{1+3y}.
\]
The projection of the original centre to the small face, normalized
to a unit point, is \((p-x_s)/\sqrt{1-E}\). All four vertices are
within distance \(\operatorname{arctanh}\sqrt E\) of it, by the
same original height comparison. The diagonal bound gives
\(E\ge J(\sqrt{R(y)})^2\). Since \(R\) decreases up to \(1/3\)
and increases thereafter, \(.18<y<.53\), with \(y\le1/3\)
if \(a=0\).

For every unit wall on the seven we also have \(s^2\ge.35\).
In the presence of a singleton contact use \(s^2\ge.25/T(.295)\)
by shadow. Otherwise it has strictly negative product with both
opposites, so \(s^2\ge\max(1/(4s_1^2),1/(4s_2^2))\). If \(a=0\)
this is at least \(1/2\), and if \(a=1\) use
\(\max(y,(1-y)/(4y))>.35\).

The [quadrilateral calculation](../../scripts/check_compact_side_quadrilateral.py)
uses one closed interval for \(a=0\) and three closed intervals for
\(a=1\), split at \(.255,.39\). Use \(E\ge .2679\), the diagonal
bound and \(E\ge\sum J(t_i)^2\). Enclose the original \(X_i\) by
\(J(t_i)\le X_i\le\sqrt{.295-J(t_{3-i})^2}\).
The comparison with every small opposite and every small vertex
is now the one above in two coordinates. The contact cost is below
\(.733(3.733)/(1.733)^2<\cos^2(\pi/12)\), so the two contact
labels are independently covered by zero and 3 through 11.
All four spherical types of rank seven enter the comparison.

The [quadrilateral receipt](../../results/compact_sidesquare2_20261223.json)
covers the four intervals and four spherical types on each.
All sixteen tests passed at the full cap with the corrected
zero-scale rule, superseding the
[first version](../../results/compact_sidesquare1_20261223.json). Thus the proposed price
on \(1,1,7\) is one. The replay command is

~~~sh
run_compact_check singleton_pair_replay scripts/check_compact_side_quadrilateral.py \
  --types A7 B7 D7 E7 --energy 1 --trace results/singleton_pair_replay.jsonl \
  --split 4 --links 1 --bisect 1 --limit-label 16 --cover 8000 --depth 28
~~~

## Coverage of triples

The following is the resulting proposed reduction in dimensions
nine and ten, subject to independent review. The
[component argument](compact_projection.md) gives at most three
components and excludes triples with all ranks at least three.
The table accounts for all other triples. Empty entries mean no
triple of that sum uses the indicated argument.

| Sum nine | Sum ten | Comparison at the strict cap one |
|---|---|---|
| \(1,1,7\) | \(1,1,8\) | [Quadrilateral](#two-singletons-beside-rank-seven) for seven and [short-wall alternative](compact_terminal_distances.md#ranks-seven-and-higher) for eight |
| \(1,2,6\) | \(1,2,7\) | [Small face](#result-for-ranks-126) for six and \(.70+\sqrt3-\sqrt2\) for seven |
| \(1,3,5\) | \(1,3,6\), \(1,4,5\), \(2,3,5\) | [Short-wall allocation](compact_terminal_distances.md#a-singleton-and-rank-three) |
| \(2,2,5\) | \(2,2,6\) | [Two dihedrals](compact_terminal_distances.md#two-dihedrals-beside-a-component-of-rank-at-least-five) |
| \(1,4,4\) | | [Two \(H_4\)'s](compact_terminal_distances.md#two-h_4s-and-a-singleton-at-full-energy) and [remaining singleton comparisons](compact_terminal_distances.md#a-singleton-between-two-fours-at-the-full-cap) |
| \(2,3,4\) | \(2,4,4\) | [High dihedral energy](compact_terminal_distances.md#high-dihedral-energy-at-the-full-cap) and [low dihedral energy](compact_terminal_distances.md#low-dihedral-energy-at-the-full-cap) |

In the last two rows also use the [final comparison for the
absence of a pure shared wall](compact_terminal_distances.md#closing-the-cases-with-no-pure-shared-wall).
If accepted, these exclusions impose zero mass on every triple
at the marked farthest vertex. They concern that vertex, and give
no restriction of this form on arbitrary vertices. They are
additional to the [registered model at \(9/10\)](compact_terminal_distances.md#checking-the-lp-and-sdp).

## Two components of ranks at least three

The only pairs to consider are \(3+6,\ 4+5\) in dimension nine and
\(3+7,\ 4+6,\ 5+5\) in dimension ten. The
[short-wall comparison](compact_terminal_distances.md#ranks-seven-and-higher)
already deals with \(3+7\). In \(5+5\) there cannot be a short wall
on both sides, so \(.586+.448>1\).

### A short wall on the five or six

If the larger component of \(3+6,\ 4+5,\ 4+6\) has a short wall,
it is a chain with the pure terminal five. The other component
has price at least \(.414\) by the partner comparison. Thus the
larger component has energy in \([.448,.586]\) on rank five, or
\([.56,.586]\) on six. Use the [shared wall calculation](compact_terminal_distances.md#applying-a-shared-wall-to-the-other-component)
on the smaller component. All four initial directions on the chain
are closed by the selected wall. The [first interval](../../results/compact_shortwall8_20261223.json)
and [second interval](../../results/compact_shortwall9_20261223.json)
for rank five meet at \(.552\). The [check for rank six](../../results/compact_shortsix1_20261223.json)
uses all three spherical types of rank three and all five of rank
four. These comparisons prove the price one in this case.

### A common upper bound on each projection

In the absence of a short wall on the larger component, the respective
floors are \(.586,.61\). For \(4+6\) use the
[short \(A_4\) argument](compact_terminal_distances.md#a-short-a_4-beside-rank-six),
the [pure \(H_4\) argument](compact_terminal_distances.md#a-pure-h_4-beside-rank-six)
and the [remaining rank-four argument](compact_terminal_distances.md#the-last-four-beside-a-six-with-no-short-wall).
For \(3+6\) and \(4+5\) the smaller component must cost less than
\(.39\) and \(.414\), respectively. There is therefore a pure selected
wall by the [low component analysis](compact_terminal_distances.md#a-short-wall-in-ranks-five-and-six).
Keep every possible selection and write \(b\) for an upper bound
on this component's energy.

Use the notation of the shared wall calculation. On the smaller
component we have \(X_j\ge r_j=J(\min(t_j,1/t_j))\). From
\(K=U_i\cdot U_j\) and Cauchy on \(U_j^\perp\),
\[
 X_i\ge Kr_j-\sqrt{(1-K^2)(b-r_j^2)},\qquad
 X_i\le Kr_j+\sqrt{(1-K^2)(b-r_j^2)}
          \quad\text{if }r_j>K\sqrt b.
\]
The lower inequality follows by monotonicity. For the upper one
the unconstrained maximum occurs at \(K\sqrt b\), giving the
required monotonicity above that value. Also \(X_i\le t_i\) by
interiority and inverse positivity. Intersect the bounds over \(j\)
with \([r_i,\sqrt b]\), obtaining \([a_i,b_i]\).

For every wall of the larger component with scaled normal
\(sp-V-z\sqrt Q U_i\), use
\[
  s-z\sqrt Q b_i-.55z\le x\cdot V\le s-z\sqrt Q a_i
\]
and \(s^2\ge z^2/5\). The displacement at the corner with small
direction \(k\) used the upper bound \(\sqrt b\) on \(X_k\).
Use \(b_k\) in that same inequality. For any permitted choice of
the outside contact these are necessary tests. If several remain
possible the [checker](../../scripts/check_compact_shared_axis_price.py)
retains the weakest of the resulting bounds. In particular an
incompatible choice at one wall cannot be used to increase the
price of another.

For \(3+6\), the [four full checks](../../results/compact_sharedaxis2_20261223.json)
cover fourteen choices on the small side for each of
\(A_6,B_6,D_6,E_6\). Thus \(3+6\) and \(4+6\) are excluded at
the strict cap one, subject to review of the inputs.

For \(4+5\), [all seven choices for \(A_5\)](../../results/compact_sharedaxis5_20261223.json)
and [choices zero through five on \(B_5,D_5\)](../../results/compact_sharedaxis4_20261223.json)
pass the same test. This leaves choice six on \(B_5,D_5\), the
pure \(H_4\). The [first calculation](../../results/compact_sharedaxis1_failure_20261223.json)
and [a narrower interval](../../results/compact_sharedaxis3_failure_20261223.json)
did not eliminate all possibilities.

### The extra corner beside rank five

Take the pure \(H_4\) selection, with the other component \(B_5\)
or \(D_5\). Use the [first corner construction](compact_terminal_distances.md#the-first-corner-beyond-a-pure-h_4-edge).
Write \(l=\sqrt b\) for the upper bound on the norm in \(H_4\).
Let \(U\) be the direction at the five end and let \(V_j\) be
any direction on the other component. Set \(X_j=x\cdot V_j\).
The first tangent is \(t\in(.849,.8494)\) and
\(1-t^2<.2787\).

The opposite on the five is orthogonal to \(H_4\), which has
no connected spherical extension. If its tangent square is at
most \(.279\), its squared height is at most \(.279/.721\).
Its unit height times \(\sqrt\phi\) therefore lies strictly
between zero and \(\cos(\pi/5)\). Its squared height is either
\(1/(4\phi)\) or \(1/(2\phi)\). Two native contacts would give
squared native length at least \(3/2\), by the inverse diagonals
at least two and off-diagonals at least one. For a single contact
the possible diagonals are \(2,5/2,4,5,6,8\). Multiplying by a
squared weight gives \(1+1/(4\phi)\) or \(1+1/(2\phi)\) only
at diagonal two with label five. Indeed the required weight is
already below \(1/2\) beyond diagonal five, and for the first
four diagonals compare successively with the weights of labels
3 through 6. A dotted weight is too large. This opposite
is axial on the long end. Any other direction it closes
has squared tangent at least twice the first, since its squared
correlation with the long end is at most \(1/2\). This would
exceed \(.279\). Thus all axes except that end are disjoint in
the sense of the first corner construction. At that end use
the test only with a separate lower bound above \(.279\).

On every disjoint axis the extra corner has cosine \(C>4.7\).
Consequently
\[
                  X_j\ge (1-1/4.7-.8494l)/.484.
\]
Here and below the numerator is positive for \(l\le\sqrt{.414}\).
We improve the estimate unless the corner wall is
\[
         d_j=\phi^{3/2}p-v_H-\phi V_j ,                     \tag{A}
\]
where the original selection is \(\sqrt\phi p-v_H\).

For \(C\ge6.5\) use the lower bound
\((1-1/6.5-.8494l)/.506\) by the same directional comparison.
Otherwise the [first-side contact calculation](compact_terminal_distances.md#a-pure-h_4-and-another-component)
through the formula for (2) applies. The part using the energy
cap \(.733\) is omitted. The contact and projection estimates
there use the ambient dimension nine and \(C<6.5\), and impose
no restriction on the second component's rank. If the released
node is missed, the only possibility is (A). If it is contacted,
use \(sp-XU-ZV_j\) for the projected normal. As there, \(X>3.7\),
\(s>4.35\), no other \(H_4\) node is touched and the retained
cost is \(w<.512\). The contact \(g\) with the selected wall
vanishes, since \(g\ge1/2\) would already give
\[
 C^2\ge 1+\phi/(5/8)+
 \frac{(4.35+.5/1.273+1.27\cdot .5/(5/8))^2}{1-.25/(5/8)}>6.5^2 .
\]
Thus \(X=ts\) and \(Z^2=1-w+(1-t^2)s^2\).

For \(w=0\) the [face estimates](compact_terminal_distances.md#two-h_4s-and-a-singleton-at-full-energy)
give \(s-X(x\cdot U)-ZX_j<.391\) for a simple contact to the
released node, and \(<.444\) for a multiple contact, in which
case \(s>6.15\). For \(w>0\) the released contact must be simple.
A simple retained contact gives the upper bound
\(.121+.6\sqrt{.512-.25}<.444\). Otherwise a multiple retained
contact has to be a single double at an isolated node, because
even a two-node retained component gives cost at least \(2/3\).
Its cost is exactly \(1/2\) and clearing this contact gives the
bound \(.444\) with no remaining correction. In each case we get
\[
    X_j\ge \frac{s_0(1-.8494l)-B}{\sqrt{1-w_0+.2787s_0^2}},
\]
using the triples \((s_0,w_0,B)\) equal to
\((4.35,0,.391),(6.15,0,.444),(4.35,.25,.444)\), respectively.
The right side increases with \(s_0\). Take the minimum of these
three numbers and the bound for \(C\ge6.5\).

It remains to test (A). Its contact at the released large node
is \(\phi/\sqrt{D_j}\). For **every** scaled large opposite
\(s'p-V\) at scale \(z\), its contact with (A) would be
\[
                 (\phi^{3/2}s'-\phi V\cdot V_j)/z .
\]
These walls are distinct by their \(H_4\) contacts. If either
number misses the spectrum of distinct walls, use the improved
bound. This is valid even for an opposite associated with a
different axis. Otherwise use the bound from \(4.7\). The
[corner checker](../../scripts/check_compact_five_corner.py) uses
the previously defined energy intervals and the same vector on
all five axes.

The [last corner check](../../results/compact_fivecorner1_20261223.json)
covered all four closed subintervals from \(.3090169\) through
\(.414\) for each of \(B_5,D_5\). This completes the proposed
price one for \(4+5\), subject to review. Its arguments are

~~~sh
run_compact_check five_corner_replay scripts/check_compact_five_corner.py \
  --types B5 D5 --energy 1 --trace results/five_corner_replay.jsonl \
  --split 5 --links 1 --bisect 2 --limit-label 18 --cover 20000 --depth 34 --slices 4
~~~

## A dihedral with a single partner

For \(2+7\) and \(2+8\) we first show the larger component
costs at least \(.7321\). On eight nodes we have the
[unrestricted \(A_8\) check](../../results/compact_fullrank1_20261223.json)
at ambient dimension ten. The other three types have
[price \(.735\)](compact_terminal_distances.md#ranks-seven-and-higher)
because the short-wall alternative requires type \(A\).

On seven nodes the earlier price \(.70\) already leaves
less than \(.30\) on the dihedral. Whenever an opposite from the
seven touches the dihedral it touches just one node. Write \(k\)
for the old dihedral label and \(m\) for this new contact label.
Its outside cost is
\[
 Q=\cos^2(\pi/m)/\sin^2(\pi/k)<1.
\]
Either label at least six makes the cost at least one, and
testing 3 through 5 leaves only
\((3,3),(3,4),(3,5),(4,3),(5,3)\). With no contact put \(Q=0\)
for **every** old label. On a wall of unit height \(s\) the
shadow comparison gives \(Q\le s^2 T(.30)\). These are the only
changes to the [large-component tests](compact_wall_prices.md).
The [restricted check](../../results/compact_pairseven1_20261223.json)
covers all four spherical types of rank seven with the prescribed
remaining rank. The earlier unrestricted attempts at this price on
[the chain](../../results/compact_fullrank2_failure_20261223.json)
and [other types](../../results/compact_fullrank3_failure_20261223.json)
reached their visit limits. Neither supplies a bound.

In particular, for both rank pairs the dihedral energy is below
\(.2679<2-\sqrt3\). The [low list](compact_projection.md#small-components-with-a-common-opposite)
forces a common opposite. This wall is pure. Any outside cost
in the list is at most \(3/8\), whereas a single contact to the
seven or eight costs at least \(7/16\). For the old label and
the nonzero new labels the possibilities are
\[
 (3;7),(7;3),(3;8),(8;3),(3;9),(9;3),
 (4;5),(5;4),(3;3,4),(4;3,3).
\]
The [triangle calculation](compact_face_distances.md#a-dihedral-and-one-other-component)
retains the two other vertices of this same triangle and the
spectrum of products with its opposite. It uses the full interval
from the lower price of each triangle up to \(.2679\).

### Two coordinates of the centre on the triangle

In the first [triangle run](../../results/compact_fulltriangle1_failure_20261223.json)
all ten choices for \(A_8\) closed, but the first \(D_8\) choice
reached the limit of 12,000 visits. The following refinement keeps
the two actual coordinates of the centre on the triangle throughout.
It applies in dimensions nine and ten.

Write \(U_0,U_1\) for the two unit duals in the triangle and
\(K_{jk}=U_j\cdot U_k\). Write \(Y_k=x\cdot U_k\),
\(t_k\) for the two edge tangents and \(H\) for the height of
the common opposite. On a band with small energy at most \(b\)
use
\[
       J(t_k)\le Y_k\le M_k=\min(t_k,\sqrt b).
\]
Indeed \(x\) projects into the positive cone of \(U_0,U_1\).
The common wall has spatial part \(v\) with \(v\cdot U_k=H/t_k\).
Its positive wall distance gives \(v\cdot x<H\). Since
\(v\) is a positive combination of duals,
\(v\cdot U_j\ge K_{jk}v\cdot U_k\), so
\(H>(v\cdot U_k)Y_k\).

For a scaled wall \(sp-V-z\sqrt Q\,U_j\) at a large axis \(i\),
test both possible positions \(j\), requiring the spectrum
against the common wall and the shadow on \(j\). If \(Q=0\)
there is only one case. Use the polygon with \(i,k\) released
for each \(k\). This gives the same
[orthogonal angle bound](compact_face_distances.md#one-remaining-component-of-rank-one)
as for a singleton, now using \(M_k\) as the upper bound.
The corner and opposite cosines come from
[the shared wall calculation](compact_terminal_distances.md#applying-a-shared-wall-to-the-other-component)
with \(B=\sqrt Q K_{jk}\).
For the adjacent vertex put \(a=(s-zBt_k)/\sqrt{D_i}\).
The projection described above gives the point
\(uU_i+t_kU_k\) with \(u=\min(a,(1-t_k^2)/a)\).
If \(Q=0\), exchanging axes also gives the point
\(t_iU_i+\min(t_k,(1-t_i^2)/t_k)U_k\), with \(t_i=s/\sqrt{D_i}\).
Each formula allows decreasing either coordinate since the two
axes and the origin complete the corresponding Klein rectangle.
On each such point \(uU_i+tU_k\) impose
\[
            uX_i+tY_k\ge1-\sqrt{1-u^2-t^2}.
\]
Also impose both bounds on the original wall distance,
\[
    s-.55z\le x\cdot V+z\sqrt Q\,Y_j\le s .
\]
Use the [marked wall estimate](compact_marked_wall.md) for the
first and interiority for the second.

The [plane checker](../../scripts/check_compact_triangle_plane.py)
first eliminates the two small coordinates by using their one-sided
bounds, then retains them in the full quadratic test. In the coordinates
\(x\cdot n_\ell\) the two additional normals give the block
\[
                \begin{pmatrix}1&-K_{01}\\-K_{01}&1\end{pmatrix}
\]
in the Gram matrix of the linear forms, orthogonal to the large
block. Rounding the cosine down and adding the width of its
enclosure to both diagonals majorizes the block. To cover several
admissible contact positions in a row, take the smallest guaranteed
displacement, the weakest lower price or the largest coefficient on
each nonnegative coordinate. Every rejection uses either the
large-component threshold or the full threshold one with an exact
nonnegative linear combination of rows as in the
[distance test](compact_wall_prices.md#from-cells-to-prices).
No energy from a second centre is available.

### Other projections at the same triangle vertex

For \(D_8\) the [two-coordinate test](../../results/compact_triplane1_20261223.json)
closed \((3;7)\). The [first attempt at \((7;3)\)](../../results/compact_triplane2_failure_20261223.json)
reached 14,000 visits. Here is a further row that also works
if the other two vertices of the triangle have different angles.

Let \(w=sp-V\) be any scaled opposite on the large component
with **no** small contact. Let \(G\) be the projection of \(V\)
onto any subset of its old normals, \(W=V-G\) and \(M=|W|^2>0\).
Then \(w+G=sp-W\) is obtained by adding old normals with
nonnegative coefficients. At the triangle vertex
\(q=(p-t_k U_k)/\sqrt{1-t_k^2}\) project \(w+G\) off the two
small incident normals. The resulting normal is
\[
          \frac{s}{\sqrt{1-t_k^2}}q-W .
\]
This projection adds nonnegative combinations of the two incident
normals, since the two old sets are perpendicular. These two small
walls and the selected large walls have positive definite Gram.
The projected normal is nonzero. If spacelike, project \(q\) onto
its hyperplane. If timelike, take the normal itself. In each case
the selected wall inequalities hold by construction, and the
others by acuteness and feasibility of \(q\). The null case
gives a feasible ideal point and is impossible. In the original
coordinates the resulting Klein point in both cases has displacement
\[
        t_k U_k+\lambda W,\qquad
        \lambda=\min\left(\frac{s}{M},\frac{1-t_k^2}{s}\right).
\]
Repeating at \(p\) gives \(\min(s/M,1/s)W\), which allows
rounding both coordinates of the displacement down by convexity.
The new row is
\[
       t_k Y_k+\lambda\,x\cdot W\ge
              1-\sqrt{1-t_k^2-\lambda^2 M}.
\]

For the unprojected small opposite \(c=Hp-v\) write
\(g=Hs\). Then \(w+gc\) has square \(\sigma=z^2-g^2\)
and is perpendicular to \(c\). The
[Schur estimate](compact_schur_distances.md) gives
\[
           F(w)+gF(c)\le
           \sqrt{\max(-\sigma,(1-b)\sigma)} .
\]
Use \(b=0\), or \(b=b_{n-2}\) if \(2g>z\), since in the
spacelike case this is then a Coxeter face of codimension two.
The same estimate applies to each heavy old contact, retaining
the contribution of the small component when present.
The [section calculation](../../scripts/check_compact_cross_sections.py)
keeps the two coordinates for the first two rows and uses the
weaker of the applicable bounds on each interval.

The [first section run](../../results/compact_section1_failure_20261223.json)
and the [subdivided run](../../results/compact_section2_failure_20261223.json)
both reached visit limits for \(D_8,(7;3)\). No exclusion is
inferred from those runs. For the joint angle model the dihedral
input stops at the common pure opposite.

## A singleton beside rank eight or nine

The [unconditional component estimate](compact_face_distances.md#one-remaining-component-of-rank-one)
on the larger factor gives \(v^2<.227\) where \(v=x\cdot U_S\).
Let the singleton opposite be \(c=sp-\eta U_S-\sqrt Q\,U_j\)
where \(U_j\) lies in the large factor, \(t=s/\eta\) and
\(\eta^2=(1-Q)/(1-t^2)\). Assume \(Q>0\). The contact bound gives
\[
          Q<\frac{v^2(3+v^2)}{(1+v^2)^2}<1/2 .
\]
On \(B,D,E\) all inverse diagonals are at least two.
On \(A\) the only possibilities are simple attachments at either
end, with \(Q=4/9\) or \(9/20\). The right side at \(v^2=.20\)
is \(4/9\), so \(.447<v<.477\).

### A perpendicular corner at the attachment

Writing \(y=\sqrt Q/\eta\), the shadow and interior inequalities
give
\[
   t_j\ge y/t,\qquad v+yJ(y/t)\le v+yX_j<t.
\]
Thus \(t>.74\), since otherwise \(y>.601\) and
\(.447+.601J(.601/.74)>.74\). Moreover
\[
  X_j<\frac{\eta(t-v)}{\sqrt Q}
      \le \sqrt{(1-Q)/Q}\,J(t)<.534 .
\]
Here \((t-J(t))/\sqrt{1-t^2}=J(t)\) and \(J(t)\le v\).
Consequently \(t_j<.832\), \(s<.922\).
Write the actual unit opposite at \(j\) as \(d\) with spatial
coefficients \(R\) on \(U_j\) and \(\delta\) on the singleton.
The remaining part is perpendicular to both.
Then \(R\le1/\sqrt{1-t_j^2}<1.81\) and
\[
 0\le-c\cdot d=R(st_j-\sqrt Q)-\eta\delta
             <1.81(.922\cdot.832-2/3)-\eta\delta .
\]
Both the product magnitude and \(\delta\) are zero or at least
a half. Since \(\eta>1\), both must vanish. In particular
\(t_j=\sqrt Q/s\) exactly. Conversely, an opposite with zero
singleton contact which misses this endpoint as a closing
direction has strictly positive product magnitude against \(c\).
Indeed its height \(s'\) and spatial coefficient \(R'\) satisfy
\(R'\le s't_j\), so \(s's-\sqrt Q R'\ge s's(1-t_j^2)>0\).

There is one more restriction on **all** opposites at the large
factor. Each must meet the old singleton wall at its endpoint.
A finite label at least four would define a compact Coxeter face
of codimension two. The [face bound](compact_terminal_distances.md#the-same-radius-bound-on-every-coxeter-face)
on the squared norm of the projection of \(p-x\) to their span
is at most \(.393\), whereas the two positive wall distances
would give at least \(2v^2>.40\) by the inverse Gram.
Thus these contacts have weight zero or a half.

The [tilted endpoint checker](../../scripts/check_compact_tilted_end.py)
uses both orientations relative to the light end of \(A\). In
addition to the two projected singleton comparisons it imposes
the preceding restrictions, the marked wall estimate and the same
codimension-two face bound for every finite label at least four
on the large component. For a scaled wall \(s'p-V-z\delta U_S\)
of scale \(z\) contacting a large old normal \(n_a\) with scaled
weight \(\alpha\), this last row is
\[
 x\cdot(V-\alpha n_a)\ge
 s'-z\delta v-\sqrt{(1-b_{n-2})(z^2-\alpha^2)} .
\]
The [first attempt](../../results/compact_mixedend1_failure_20261223.json)
without the perpendicular corner reached its visit limit.

The [revised check](../../results/compact_tilt1_20261223.json)
closed both ends in \(A_8\) and \(A_9\). The initial tangent
range is divided into three closed intervals. The shadow or
the estimate \(t>.74\) rules out the first two for each
attachment. The [trace](../../results/compact_tilt1_trace_20261223.jsonl)
records the last four comparisons.

~~~sh
run_compact_check tilted_replay scripts/check_compact_tilted_end.py \
  --types A8 A9 --energy 1 --trace results/tilted_replay.jsonl \
  --split 4 --links 1 --bisect 1 --limit-label 16 --cover 8000 --depth 28 --slices 3
~~~

Thus the remaining singleton opposite is pure. Its common
distance still has to be compared against **all** large
opposites at total energy below one.

## A uniform distance estimate for disjoint sides

The following estimate applies to any two distinct opposite sides
that are disjoint after restriction to the two-dimensional face.
It holds in the presence of further contacts to retained walls.
Use the [polygon notation](compact_wall_prices.md#the-same-distance-in-every-pair).
Let \(K\) be the old correlation. Let the projected outward unit
normals be \(C,D\) with heights \(s,t\) at \(p\) and
\(-C\cdot D=g>1\). Write \(G=\sqrt{g^2-1}\).
Then one of the two feet of their common perpendicular has cosine
of distance from \(p\) at least
\[
     \frac{\sqrt{1+K}+\sqrt{2}}{\sqrt{1-K}}
     > 2\sqrt{\frac{1+K}{1-K}}.
\]
Indeed their unit spatial directions are in the old dual cone,
hence have product at least \(K\). Therefore
\[
 st\ge g+K\sqrt{(1+s^2)(1+t^2)}\ge g+K(1+st).
\]
Both feet \((gC+D)/G,(C+gD)/G\) are feasible. Their products
with the retained normals vanish. For \(C,D\) the products
are zero or negative, and for every other wall they are
nonpositive by acuteness and the nonnegative coefficients in
each projection. Their time components are positive and the
vectors have square \(-1\). Their two distance cosines have product
\[
 \frac{(gs+t)(s+gt)}{g^2-1}\ \ge\
 \frac{(g+1)(g+K)}{(g-1)(1-K)}
 =\frac{g-1+3+K+2(1+K)/(g-1)}{1-K}.
\]
The arithmetic and geometric mean inequality now gives the claim.
In a new comparison one may therefore replace the old uniform
upper bound on \(u^2\) by
\((1-K)/(\sqrt{1+K}+\sqrt2)^2\) in the disjoint case. The
previously registered prices use their original inequalities.
