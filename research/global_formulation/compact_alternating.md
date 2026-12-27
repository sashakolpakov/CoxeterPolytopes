# Alternating corners give linear tests on a quadrilateral

Use the [all-vertex height notation](compact_all_vertices.md).
At a corner the two released walls are the side walls of the
polygon that meet there. Write \(e=1\) if they are joined by an
ambient Coxeter bond and \(e=0\) otherwise. Let \(c\) be the
number of components in the vertex diagram, and put
\[
                 l=c-1+e,\qquad d=\mathbf1_{\{l>0\}}.
\]
In particular \(d=0\) means that the vertex diagram is connected
and the released walls are orthogonal in the ambient chamber.

## Count bonds before projecting

Fix a quadrilateral. Its retained walls \(S\) have \(t\) components.
For each of its four side walls \(a\) let \(b_a\) be the number of
bonds from \(a\) to \(S\). At the corner with sides \(a,b\)
the diagram \(S+a+b\) is a forest. Counting vertices minus bonds gives
\[
               l_{ab}=t+1-b_a-b_b .
\]
Adding over either opposite pair of corners gives the same number.
In particular, on any quadrilateral containing a corner with \(d=1\),
**at least two** corners have \(d=1\). If just one ambient bond is
present among the adjacent side pairs, at least one of the two
neighboring corners of this bond has disconnected diagram.

In the flag case every quadrilateral has an ambient bond by
the [two opposite pairs argument](README.md#why-only-two-unrestricted-dimensions-remain).
Thus \(\sum d\ge2\) on every quadrilateral. The following assignments
pay at least \(\pi\) on every polygon of a flag chamber,
\[
                 a_{ij}=\frac\pi5(1+d_{ij}/2) .
\]
The sum is already sufficient for five or more sides. Flagness
excludes triangles. The older assignment \(\pi(1+e)/5\) is still
available. One may use the better sum for the entire polygon, or
mix the two rules with coefficients common to the polygon. A
pointwise minimum taken separately at each corner need not work.

## Arbitrary finite Coxeter labels

Call an ambient bond heavy if its label is at least four. Let
\(g_{ij}=1\) if at the current vertex there is a heavy bond
at distance at most three from **either** released wall, and
zero otherwise. Distance here is the number of diagram edges to
the nearer endpoint of the bond. At either of the two edges of the polygon starting there, one
wall through the vertex leaves and one wall enters at the far
endpoint. Put \(g'_{ij}=1\) if at least one of these exchanges
involves a heavy bond **between the leaving and entering walls**,
and zero otherwise. Write \(b=\max(g,g')\). This last observation
cannot be read off from the starting vertex alone.

We will use [minimal empty intersections](compact_endpoint_reach.md)
of order between three and five. Every such diagram contains a
heavy bond, by the absence of simply laced Lannér diagrams of these
orders.

* Every triangle has \(\sum b\ge2\). A minimal empty intersection
  on its three side walls and some retained walls contains all three
  side walls since each pair meets on the polygon. Choose a heavy
  bond. If it joins two side walls, those walls replace each other
  at the ends of the edge on the third side, so \(g'=1\) at both
  ends. If it joins a retained wall to a side wall, \(g=1\) at the
  two corners containing that side wall. If it lies within the
  retained walls, take a shortest path from the bond to any side
  wall in the minimal diagram. All its internal vertices are
  retained. Its length is at most three, and it survives at both
  corners on that side.
* Every quadrilateral without an ambient bond between successive
  sides has \(\sum b\ge2\). Choose a minimal empty intersection on
  each opposite pair and some retained walls. It must contain both
  walls of that pair. If both diagrams had order two we would have
  orthogonal timelike subspaces. Hence at least one has order from
  three to five. Take a heavy bond in it. If the bond joins the
  opposite side walls, they replace one another across either of
  the other two sides, so \(g'=1\) at all four corners. Otherwise
  the same argument as for triangles gives \(g=1\) at two corners.

Thus for arbitrary labels the angular assignment
\[
           a_{ij}=\frac\pi5\left(1+\max\{d_{ij}/2,b_{ij}\}\right)
\]
works on every polygon. If the number of sides is known, the
surcharge can be reduced to \(\max\{d,b\}/2\) for quadrilaterals
and set to zero for \(m\ge5\). On triangles the constant angle
\(\pi/3\) also works. In all cases the counting statement can be
multiplied by \(Z_S^2\), the height common to the polygon.

## An edge form of the alternating equality

For a real observation \(u_a\) that depends on the retained walls,
the side wall \(a\) and their common heights, the corners of the
quadrilateral satisfy
\[
        (u_0+u_1)+(u_2+u_3)=(u_1+u_2)+(u_3+u_0).
\]
This identity alone becomes tautological after forgetting the order.
A useful ordered consequence is the following. If at one corner the
value \(u_i+u_j\) lies above a threshold, at least one neighboring
corner is above the midpoint of that threshold and a common lower
bound on \(u_i+u_j\). Both use the same \(Z_S^2\). This gives linear
counting rows for any fixed threshold, with a factor two if one
neighbor can serve two corners. Taking nonnegative integer \(l\)
above and threshold zero yields the two-corner support test.
