# How many directions must be checked together?

This continues the [nearest-wall proof attempt](nearest_wall.md).
Even the full collection of polygons through the mark permits the
following local witness. A single additional LP inequality for each
triple excludes it.

## All two-faces through the mark

Take orthogonal unit axes \(f_i\) at \(p\) and opposing walls
\(g_i=a_i p-b_i f_i\) with \(b_i=\sqrt{1+a_i^2}\).
In Klein coordinates \(p-w\), these give
\(0\le w_i\le t_i=a_i/b_i\). Choose \(n=22\) and
\[
 a=2^{-1/4},\quad a_1=A=1/(2a),\quad a_i=a\ (i\ge2),\qquad
 x_1=3/10,\quad x_i=1/10\ (i\ge2).
\]
Then \(\|x\|^2=3/10\), and \(p-x\) represents an interior point.
The negative pairings between opposing normals are \(1/2\) and
\(1/\sqrt2\), giving the required labels 3 and 4. Each \(g_i\) is
ultraparallel to \(f_i\) and orthogonal to all other \(f_j\).

Every rectangle through \(p\) is inside the ball since
\(2\max_i t_i^2=2(\sqrt2-1)<1\). Their vertices are the origin,
22 axis endpoints and 231 double endpoints. At every such vertex
each positive slack is \(t_i\) at an active coordinate or \(a_i\)
at an inactive one. We have \(F(p-w)=A(1-x\cdot w)\le A\), and
\(A<t_i\) for \(i\ge2\). When 1 is active,
\(A(1-3t_1/10)\le t_1\) since \(b_1\le1+3A/10\).
Thus all 254 vertices satisfy every comparison against the 44 normals.

Each vertex has the correct elliptic diagram. There is no connected
affine subset. A pair \(f_i,g_i\) is indefinite. Every triple of
opposing normals is indefinite by comparison with a triangle of
simple bonds since at least one bond is stronger. All remaining
connected subsets are elliptic. This chamber has infinite volume
because \(1/\sqrt{22}<t_1\), so it is only a local witness.

## A row for any number of directions

Use \(u_i,d_i\) as in the main note. Suppose the cutting walls
\(g_i=a_i p-v_i\) of directions in \(S\) satisfy
\(v_i\cdot u_j=0\) for distinct \(i,j\in S\).
Put \(B_i=v_i\cdot u_i,\ t_i=a_i/B_i\in(0,1)\).
Take \(S\) inclusion-minimal with
\(\|\sum_{i\in S}t_i u_i\|^2\ge1\).

Every proper subset \(D\) gives an actual finite vertex along
\(p-\sum_{i\in D}t_i u_i\). Indeed the retained and inserted normals
are independent by pairing against the omitted duals. They are
orthogonal to a timelike vector. Project an interior point onto their
common line. This adds a nonnegative combination of these normals,
since their Gram inverse is nonnegative. Every other original wall
therefore pairs strictly negatively with the projection, which lies
on the future ray.

For strict inequality on \(S\), fix any \(j\in S\) and start at the
vertex for \(D=S\setminus\{j\}\). Follow the edge dropping \(f_j\).
The new walls and retained \(f_i\)'s fix all other coordinates.
The endpoint is represented by \(p-w\) where
\(w=\sum_{i\in D}t_i u_i+t u_j\), \(0<t<t_j\), since the proposed
final corner is beyond the ball. Finite volume gives a finite or
ideal endpoint. Apply (1) to \(f_j,g_j\) to obtain
\[
 F(p-w)\le\min(t/d_j,a_j-t B_j)\le L_j=\frac{a_j}{1+d_j B_j}.
\]
With \(T(S)\) the distinct components meeting \(S\), Cauchy–Schwarz,
\(\|w\|\le1\) and \(F(p-w)=A(1-x\cdot w)\) give
\[
 \sum_{T\in T(S)}e_T\ge\left(1-\frac{\min_{j\in S}L_j}{A}\right)_+^2. \tag{8}
\]
At equality in the corner test, the last wall could contain the
lightlike endpoint. Then (8) is unavailable without further proof.

Take any triple among the last 21 axes of the example. Its corner
has squared norm \(3(\sqrt2-1)>1\). The ratio
\(L_j/A=\sqrt2/(1+\sqrt{1+1/\sqrt2})\) is less than \(31/50\).
Each triple costs at least \((19/50)^2\). Give every triple the
multiplier \(1/\binom{20}{2}\) so each axis is charged once.
The total price \(7(19/50)^2=2527/2500>1\) excludes the pattern
for every possible \(x\).

## A row at any known affine component

Let \(N\) be the marked null sum of a connected affine subdiagram
\(T\), normalized to minimum mark one. It pairs nonpositively with
every other wall and determines an ideal vertex by finite volume.
Every other wall at that cusp is orthogonal to the diagram, by
pairing with its positive null sum. Thus \(T\) is an entire factor.
Send this \(N\) to infinity, giving \(h_T=1\).
Put \(u=F(N)>0\), and let \(s\) be the least factor height there.
Let \(W>0\) bound below the sum of the unit-height variances of all
remaining factors. For example use \(W=(n-1-r_T)/16\) when the
remaining rank is positive.

Apply the two-sample argument of the main note with \(u\) multiplying
the left side of (2), since this cusp need not maximize the ratio.
It gives
\[
          u(V_T+Ws^2)<2s,\qquad F(N)<1/\sqrt{V_T W}.          \tag{9}
\]
The second inequality follows from
\((\sqrt{V_T}-\sqrt W s)^2\ge0\). Even with no remaining factors,
\(F(N)<2/V_T\) follows from \(s\le1\). Thus the original linear
functional evaluated on a known marked sum has a bound independent
of the unknown completion.

These tests do not guarantee enough usable sets in (8) or affine
components in (9) to exhaust the energy at every disconnected mark.
The [checker](../../scripts/check_nearest_mixed.py) verifies the
local witness and its exclusion by (8). The geometry remains subject
to source review.
