# Remaining diagrams at an order-nine triangular vertex

Keep the assumptions and notation of
[the seven ridge edges](compact_exceptional_ridge_edges.md). This
reduction also uses the inherited [component and selected-wall
estimates](compact_native_fork.md#small-rank-inputs) for a farthest
vertex in a compact Coxeter seven-polytope. Subject to these inputs,
one can choose a maximizing ridge vertex \(y\) whose diagram \(S\)
has one of the following forms.

1. The diagram is connected of rank seven.
2. It has rank six and one singleton, and the exceptional ridge
   facet \(U_0\) closes the singleton.
3. It is \(H_4\) and a rank-three component. A single wall
   perpendicular to the rank-three component closes all four \(H_4\)
   axes and has just one old contact, simple at the end away from
   the bond of order five.

The argument concerns necessary diagrams and leaves these cases open.

## Applying the component estimates

For a component \(Q\) of \(S\) let
\(E_Q=\|\Pi_{\operatorname{span} Q} X\|^2\).
Their sum is \(E<.831\). Approximate the normalized projection of
\(q\) into \(R\) by interior centres of \(R\). Pass to a subsequence
having one common farthest vertex \(y\), possible by finiteness.
Then \(y\) maximizes \(F\) on \(R\), so the preceding edge argument
applies. The normalized projected centre is proportional to \(y+X\).
The vectors at \(y\) for the interior centres converge to \(X\),
since one obtains each vector by dividing the centre by its negative
product with \(y\) and subtracting \(y\). The individual component
lower bounds therefore pass to this same \(X\). Whenever the limiting
energy lies strictly below a selection threshold, the same is true
along the tail, and the actual opposite walls and their heights are
fixed by \(y\) throughout. This use of interior centres needs no
approximation of the original diameter estimates.

Write \(b=-y\cdot U\) for each actual opposite \(U\). The squared
height in the linked estimates is \(b^2\). On any nonsingleton
component the lower bound \(b>.998\) rules out all the following
short selections.

* In rank three, energy below .414 requires a selected wall of
  squared height below .964. Hence \(E_Q\ge.414\).
* In \(A_4,D_4\), the table below .452 leaves only the row of
  energy at least .440. In \(B_4,F_4\) the lower bound is .492.
* In ranks five and six, the bounds in the absence of a wall with
  \(b^2<1/5\) are respectively .586 and .61.

In \(H_4\) below .507, the linked calculation gives a common closer
at the four axes, with one simple native contact at the fourth
node in order from the five end. With \(Q'\) the squared length of
its tangent projection on the other components,
\[
 b^2=\phi+Q',\qquad t_1^2=\frac{\phi+Q'}{\phi+5/8},
 \qquad \phi=(1+\sqrt5)/2.
\]
If \(Q'>0\), then \(Q'\ge1/4\) and
\(E_{H_4}\ge J(t_1)^2>.419\). If \(Q'=0\), call the selection
pure. For any other component \(D\) with an axis \(j\) having
\(t_j^2>1-t_1^2\), the [first corner on the \(H_4\)
side](compact_terminal_distances.md#the-first-corner-beyond-a-pure-h_4-edge)
gives
\[
 E_{H_4}+E_D\ge\frac{4.7-1}{4.7+1}>.649.
\]
Indeed the corner lies in the plane of the two axes and its distance
from \(y\) has hyperbolic cosine above 4.7. Every axis with \(b>.998\)
satisfies the tangent hypothesis since
\(t_j^2\ge b^2/(1+b^2)>.49>1-t_1^2\).

## Dihedrals and singletons

Every dihedral component costs at least .25. For order three this
follows by testing \(X\) on the sum of the two directions, since
both projections exceed .456 and their correlation is \(1/2\).
For larger order, assume the energy is less than .25.
Both edge tangents are below .8, so (4) of the edge argument
forces a common closer. Since \(b>.998\), (3) there implies \(B<1/2\)
on both deletions. Thus every native contact is simple and there
are no outside contacts. Indeed at least one native contact is
needed and deleting the other node retains that contact. Any outside
contact would add at least \(1/4\). Both native contacts present
would give
\[
       1+b^2=1/(2(1-\cos(\pi/l)))
\]
at old order \(l\). For four this is below \(1+.998^2\), and
for five or higher \(b^2\ge\phi\). The latter violates (3) with
\(B=1/4\). With only one native contact
\(1+b^2=1/(4\sin^2(\pi/l))\). The lower bound on \(b\)
requires \(l\ge9\). At nine \(b=h\), and this wall is pure on the
contacted axis, so \(F(U)\le f(h)<.18\) gives
\(X_j\ge(h-.18/.8347)/M>.57\). From ten on \(b^2\ge\phi\)
and deleting the uncontacted node again gives \(B=1/4\).

For a singleton beside a component of rank six, unless \(U_0\)
is present, its projection exceeds .472. A positive \(B\) is
at least \(3/7\) by the inverse diagonal bound on the six, giving
this directly from (3). For \(B=0\) use the pure-wall calculation
in the edge argument with splitting point \(1.267\) in place of
\(1.23\). On \([.998,1.267]\), \(f'(b)>.8\) and
\(f(b)\le f(1.267)<.42\), so
\((1+b^2)f'(b)>.8347+b f(b)\). The lower bound is at least
\((1.267-.42/.8347)/\sqrt{1+1.267^2}>.472\).

## The partitions

There are at most three components. At two components, ranks
\(5+2\) cost at least \(.586+.25>.831\). Ranks \(6+1\)
require \(U_0\) since \(.61+.472^2>.831\). Ranks \(4+3\)
require a pure \(H_4\) since \(.419+.414>.831\).
Three components of ranks \(3+2+2\) or \(3+3+1\) cost at least
\(.414+2(.25)\) or \(2(.414)+.222^2\), respectively.
For \(5+1+1\) the two singleton costs together exceed
\(\min(2(.456)^2,.222^2+.475^2)\), again enough.

For \(4+2+1\) without \(U_0\), a pure \(H_4\) is impossible
by the first corner bound since \(.649+.456^2>.831\).
The other possibilities cost at least
\(.419+.25+.456^2>.831\).

Suppose \(U_0=b_0 y+a d_i\) is present with ranks \(4+2+1\).
The four costs at least .440. To see this for \(H_4\), suppose
its energy is below .440. Then its displayed tangent forces
\(Q'<.30\) since \(t_1^2<4(.440)/(1+.440)^2\). Thus \(Q'\)
is zero or \(1/4\), the latter only from a simple contact with \(i\).
The product magnitude of this wall with \(U_0\) would have to be
\[
            b_0\sqrt\phi\quad\text{or}\quad
            b_0\sqrt{\phi+1/4}-a/2 .
\]
The first lies strictly between \(1/2\) and \(1/\sqrt2\),
the second strictly between zero and \(1/2\).
This proves the claim for the four. In particular the dihedral
would cost less than \(.831-.440-.222^2<.342\).

## A dihedral beside the exceptional singleton

Denote the axes of the dihedral by \(j,k\). If its order is at
least four, the original pair bound (3) from
[the order-nine proof](compact_order_nine_branch.md#spherical-and-height-restrictions)
in its projection form gives
\[
          E_{\{j,k\}}\le\frac{1}{5A^2}<.2871.
\]
Indeed the projection of \(rq\) on the old pair is \(A\) times
the projection of \(X\). Both \(X_j,X_k\) are therefore below .536.
The closers must be the same by (4) of the edge argument, since
both squared edge tangents are below
\(4(.2871)/(1+.2871)^2<1/\sqrt2\).

At order three both projections are also below .536. Otherwise
their sum exceeds \(.536+.475\), and the squared norm of the
two-coordinate projection is at least
\[
 \frac{.536^2+.475^2-.536(.475)}{3/4}>.342 .
\]
Here the minimum over the indicated lower bounds occurs at the
two endpoints by convexity and the positive partial derivatives
there.

Use the product with \(U_0\) as in the edge argument.
On either axis the closer has \(b\ge h\). Because
\(J(\tanh(\operatorname{arsinh}(\sqrt2 h)))>.536\), we have
\(B<1/2\) and \(b<\sqrt2 h\).
Thus a contact at \(i\) must be simple, with \(b=ah\), and has
no other retained contact. Such a closer cannot be shared because
it needs a native contact in the pair. Without a contact at \(i\)
one must have \(b=h\). If the closer is shared, both deletions
give \(B<1/2\), so exactly as above all native contacts are simple
and there is no outside contact. Two simple contacts cannot give
\(1+b^2=M^2\) since the value is strictly between those at old
orders four and five. A single contact requires old order nine,
excluded above by the pure height estimate \(X_j>.57\).
This eliminates every shared case and hence all orders at least four.

It remains to consider distinct closers at order three. Neither can
contact the other node of the pair. Indeed this would require
\(b=h\), and writing \(u_U\) for the spatial part of the closer
on \(j\), we would have
\[
 \frac{u_U\cdot d_k}{b}
   =\frac{1}{2t_j}+\frac{\sqrt3\,\beta_k}{2b}
   \ge \frac{1}{2(.834)}+\frac{\sqrt3}{4h}>1,
\]
since \(t_j\le 2X_j/(1+X_j^2)<.834\).
But acuteness with the distinct closer on \(k\) forces this
ratio to be at most \(t_k\), by the residual argument of (4).

After projecting away the old normals other than \(j,k\), the
spatial parts of the two closers are therefore parallel to
\(d_j,d_k\) respectively. Both tangents lie between .776 and
.834 by the exceptional-singleton calculation in the edge proof
(the pure \(b=h\) case would give \(X>.57\)).
The intersection of the two projected sides has squared Klein norm
\[
        R_*=\frac{t_j^2+t_k^2-t_jt_k}{3/4},\qquad
        .802<R_*<.928 ,
\]
using monotonicity on this box. The point is a chamber vertex
since it lies inside the ball and the two projected spatial
directions are independent, giving a spherical replacement as
before. Farthest comparison on its plane now gives
\(E_{\{j,k\}}\ge J(\sqrt{R_*})^2>.38\).
This contradicts the cap .342 and proves the reduction.
