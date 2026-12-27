# A maximum taken over edges

Fix one interior vector \(z\). Among the edges choose an edge
\(E\) with greatest height of the perpendicular projection of
\(z\). This is the [rank \(n-1\) maximum](compact_all_vertices.md#maximizing-the-projection-at-any-rank).
It does not require an endpoint to be farthest. Scale \(z\)
so the common projection height of \(E\) is one. The projection
is in the relative interior, since clearing the edge supports
adds a nonnegative combination of their normals and preserves
strictness at every other wall.

For each polygon \(Q\) containing \(E\), let \(Z_Q\) be its
projection height, and put \(a_Q=1-Z_Q^2\). Equivalently this
is the squared hyperbolic tangent of the distance, in \(Q\),
from the projected centre to the line of \(E\).
If \(S\) is the edge support and \(Q\) releases \(i\in S\),
then with \(C=G_S^{-1},\ f_j=-z\cdot n_j\),
\[
       a_Q=(Cf)_i^2/C_{ii},\qquad f^\top C f=1+z^2<1 .
\]
These identities follow by orthogonal projection. For an
occurrence of a spherical component they use only the common
second moments of its wall heights.

## Three corner prices

Let \(k_v\) be the actual cosine at a vertex of \(Q\).
For a polygon with \(m\) sides we have
\[
   \sum_v\arccos\big((1+k_v)a_Q-k_v\big)\le 2\pi.            \tag{1}
\]
Indeed all sides have projection height at most one. If
\(d_i,d_j\) are distances from the projected centre to
consecutive sides, the angle between the perpendiculars
has cosine
\(\tanh d_i\tanh d_j-k_v\operatorname{sech}d_i
                               \operatorname{sech}d_j\).
This follows by projecting the two unit normals to the tangent
space at the projected centre and normalizing. The two squared
hyperbolic tangents are at most \(a_Q\). The perpendicular feet
lie on the sides by the same all-wall argument. Their cyclic
angles sum to \(2\pi\), proving (1).

Here are three useful prices in (1).

* Five or more sides require
  \(a_Q\ge\cos(2\pi/5)=(\sqrt5-1)/4\).
* For four sides with at least one cosine at least \(k>0\),
  \[
              a_Q\ge q(k)=\frac{\sqrt{1+k}-1}{2}.
  \]
  Indeed \(3\arccos a+\arccos((1+k)a-k)\le 2\pi\)
  for \(a=a_Q\). For \(a\ge1/2\) the claim is immediate.
  Otherwise taking the cosine gives
  \(4a^3-3a\le(1+k)a-k\). Divide the factored inequality
  by \(1-a>0\).
* With two cosines at least \(1/2\), four sides require
  \(a_Q\ge1/5\). Use \(2\arccos a+
  2\arccos((3a-1)/2)\le2\pi\).

Thus angular information on a polygon becomes a linear lower
bound on a **single** observation on the maximizing edge. All
corners of that polygon contribute, even the ones off the edge.

## An exclusion with unrestricted meeting labels

**Claim.** In dimension \(n\ge9\) the maximum cannot occur
at an edge with mutually orthogonal incident walls at each
of its two endpoints. No restriction is placed on other
vertices, labels or distances.

Suppose it did. The \(N=n-1\) retaining normals \(n_i\) are
orthonormal. Both endpoint normals are perpendicular to their
span. Write \(a_i=a_{Q_i}=f_i^2\) on the polygon releasing
\(i\). Our budget is
\[
                       \sum_{i=1}^N a_i<1 .                  \tag{2}
\]
There are right angles at both ends of \(E\) in \(Q_i\).
This rules out a triangle. On a quadrilateral at least
one other angle is nonright. Its cosine is the negative
ambient product between the opposite side wall and the
respective endpoint wall, divided by the length of the
opposite normal after projection off \(S-i\). This uses
orthogonality of the endpoint wall to \(S\). Consequently
that cosine is at least \(1/2\).

Call a direction simple here if the polygon is a quadrilateral
with just one nonright angle, its opposite wall has a single
bond of label three with the corresponding endpoint wall
and is perpendicular to \(S-i\). On any other quadrilateral,
either there are two cosines at least \(1/2\), or there is
one at least \(1/\sqrt3\). Indeed a contact with \(S-i\)
shortens the projected normal to at most \(\sqrt3/2\), and
a label above three already costs \(1/\sqrt2\).
By (1) we may charge
\[
         a_i\ge .1123\ \text{always},\qquad
         a_i\ge .1279\ \text{outside the simple directions}.
                                                               \tag{3}
\]
These are downward roundings of \(q(1/2),q(1/\sqrt3)\).

Write \(L\) for the length of \(E\), \(c=\cosh L\).
Let \(u,v\) be the distances from its projection point to
the endpoints, so \(u+v=L\). In every \(Q_i\), the sides
through the endpoints have squared projection heights
\(1-a_i+\sinh^2 u,\ 1-a_i+\sinh^2 v\). This follows by
clearing the orthogonal walls \(S-i\) together with the
endpoint normal. Maximality gives
\[
        \sinh^2(L/2)\le\min_i a_i<1/N,\qquad c<1+2/N\le5/4 .
\]

For a simple direction let \(p_i\) denote the endpoint at
which the opposite wall is perpendicular to the endpoint
wall. Its actual unit normal has the form
\[
             h_i=\sqrt g\,p_i-\sqrt{1+g}\, n_i,\qquad
             g=\frac1{4\sinh^2 L} .
\]
Indeed the other endpoint contact is \(1/2\), and the old
wall \(i\) has nonpositive product with \(h_i\). Maximality
on the opposite side gives
\[
 \sqrt g\cosh d_i-\sqrt{1+g}\sqrt{a_i}\le\sqrt{a_i},
 \qquad
      a_i\ge R(g)\cosh^2 d_i,\qquad
      R(g)=\frac{\sqrt{1+g}-1}{\sqrt{1+g}+1},                 \tag{4}
\]
where \(d_i\) is \(u\) or \(v\) according to \(p_i\).
In fact the left hand expression is \(-z\cdot h_i\), and
its square plus \(1-a_i\) is the squared height on that side.

The normals \(h_i\) are distinct by their displayed forms.
If two simple directions use the same endpoint then
\(-h_i\cdot h_j=g\). This positive contact cannot be \(1/2\),
since the two walls together with the other endpoint wall
would form an affine triangle of simple bonds. The sum of
the three normals would be a feasible ideal ray by acuteness
and its negative product with \(z\). Thus \(g\ge1/\sqrt2\).
By (4) **every** simple direction now costs at least \(.1279\),
contradicting (2).

There is at most one simple direction per endpoint. With at
most one altogether, the charge is at least
\(.1123+7(.1279)>1\). In the remaining case the two use
opposite endpoints and their negative product is
\[
             gc=\frac{c}{4(c^2-1)}>1/2 .
\]
It must be at least \(1/\sqrt2\), including disjoint walls.
The displayed function decreases for \(c>1\), and at
\(c=1.195\) is less than \(1/\sqrt2\). Hence \(g>.58\).
If \(c\ge1.16\), one of the two directions has
\(\cosh^2 d_i\ge (1+c)/2\ge1.08\), so (4) gives
\(a_i\ge .122\). If \(c<1.16\) then \(g>.72\), which
also suffices. The charge is at least
\(.122+.1123+6(.1279)>1\). This finishes the claim.

## The scalar LP

One can normalize the mass of these edges to a variable \(m\).
Choose eight indices, including the two simple ones in
the last case. The integrals \(b_i\) of their charges satisfy
\(\sum b_i<m\) at positive mass. In each class the preceding lower rows sum to
at least \(m\). Equivalently each class has zero mass.
Labels at other vertices remain arbitrary throughout. This
is a constraint on the choice of a maximizing edge. It does
not exclude the other edge supports or the ambient dimensions.
The proof and computations remain subject to independent review.

## When the meeting labels are two and three

Under this additional assumption we can drop the two endpoint
conditions. We still assume the \(n-1\) walls supporting the
maximizing edge are mutually orthogonal. Use
[flagness and the quadrilateral count](README.md#why-the-remaining-chamber-is-flag).
Every polygon has at least four sides. In each quadrilateral
some consecutive side walls have an ambient bond. Projecting
off the other \(n-2\) retaining walls can only increase that
cosine. Thus \(a_i\ge .1123\) throughout. Already \(N\ge9\)
is impossible, and at \(N=8\) five sides would cost at least
\(.309+7(.1123)>1\). We need consider only quadrilaterals.

Write \(a,b\) for the two endpoint normals and \(p_a,p_b\)
for their respective endpoints. Write \(d_a,d_b\) for the
numbers of contacts of the two normals with \(S\). Each number
is at most two by [the exchange inequality](compact_all_vertices.md#maximizing-the-projection-at-any-rank).
Their projections off \(S\) have lengths
\(\lambda_a=\sqrt{1-d_a/4},\ \lambda_b=\sqrt{1-d_b/4}\).
Their normalized projections are the endpoint normals of the
segment, so
\[
               \lambda_a\lambda_b c\ \ge\ -a\cdot b>1 .
\]
The last step uses flagness, as there is no common point of
\(S,a,b\). On every untouched direction the same two endpoint
height comparisons as above give \(a_i\ge(c-1)/2\).
At least four directions are untouched. If \(d_a+d_b\ge2\),
then \(c>4/3\) and \(4/6+4(.1123)>1\), impossible.

It remains to consider one contact, say \(a\) with \(n_t\).
From the seven untouched directions we get
\[
  2/\sqrt3<c<1+2(1-.1123)/7<1.26,\qquad 0<g<3/4.
\]
On such a direction call \(h\) the opposite wall. By flagness
\(h\) is disjoint from \(n_i\), and incident to every member of
\(S-i\) as well as both endpoint walls. Different directions
therefore have different opposite walls. There must be a direct
bond to \(a\) or \(b\).

* The only way to get below \(.1279\) is a bond to \(b\)
  alone, with no contact to \(S-i\). Call this low type.
  Its normal is \(h_i=\sqrt g\,p_a-\sqrt{1+g}\,n_i\).
  Two low types have negative product \(g\), which would
  have to equal \(1/2\). Together with \(b\) this gives the
  forbidden affine triangle.
* There must be one low type since
  \(7(.1279)+.1123>1\). Each of the six other untouched
  directions has \(a_j<1-2(.1123)-5(.1279)<.136\).
  Two positive cosines would each be at least \(1/3\),
  since the only possible indirect one is through \(n_t\)
  to \(a\). They would cost \(1/7\) by (1). A single
  cosine at least \(2/3\) also costs more than \(.136\).

Thus there are just two possibilities for each of these
six directions. To see them let \(d\) count the bonds from
\(h_j\) to \(S-j\). In the case of a direct bond to \(a\)
the cosine is at least \(1/(\sqrt3\sqrt{1-d/4})\), so
\(d=0\). In the case of one to \(b\) the cosine is
\(1/(2\sqrt{1-d/4})\), so \(d=1\), away from \(t\).
The edge-plane parts of these two types are respectively
\(\sqrt{4g/3}\,p_b\) and \(\sqrt g\,p_a\), by the consecutive
contacts. The negative product of the first type with the
low type would be \(2gc/\sqrt3\), strictly between \(1/2\)
and one, by the bounds on \(c\). This cannot occur.

For the second type, the contact in \(S-j\) must be with
\(n_i\) of the low type. Otherwise the negative product is
again \(g\), forbidden by the triangle with \(b\). Hence
\(g-\sqrt{1+g}/2\) is a nonnegative contact below \(1/2\),
so it vanishes and \(g>1/2\). Two of these six normals now
have negative product \(g-1/4\), strictly between zero and
\(1/2\). This final contradiction proves the extension.

In particular the orthogonal support is impossible in this
restricted label range even with arbitrary contacts at its
ends. For general labels the first claim above still applies.
