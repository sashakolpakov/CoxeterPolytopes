# Coupling endpoint edge lengths, axial heights and orthogonal face projections

Use the complete fixed-nine lift of the parent, with its two endpoint
frames and its choice of a diameter endpoint for the edge-flow marginals.
At each chosen endpoint the farthest-vertex comparison bounds every
half-edge tangent by the axial projection on that same unit edge
direction. Integrating the resulting moment bounds gives the [edge
dominance constraints](compact_d9_edge_axial_dominance.md). Every
endpoint outside a particular type contributes zero to its homogeneous
rows. The edge and axis directions use the same numbering in the
endpoint flow. The construction keeps all parent coordinates, equations
and cones, including its 26 intrinsic feature coordinates.

## The square of an orthogonal sum

Fix any nonempty subset \(S\) of walls at either endpoint. Its component
supports \(C_1,\ldots,C_k\) are the nonorthogonality components of the
induced spherical Gram. The associated wall spans are mutually
orthogonal. Let \(z_S\) denote the squared norm of the projection of the
one original diameter tangent vector on these walls. The parent already
records \(\mathbb E[z_S^2]\). For \(k\ge3\), the identity
\[
\mathbb E[z_S^2]
=\sum_{i<j}\mathbb E[z_{C_i\cup C_j}^2]
 -(k-2)\sum_i\mathbb E[z_{C_i}^2]
\]
uses these same coordinates. Indeed, pointwise \(z_S=\sum_i z_{C_i}\)
and \(z_{C_i\cup C_j}=z_{C_i}+z_{C_j}\). After expansion each single
square has coefficient one and each mixed product has coefficient two.
Integration preserves the identity without any assumptions about
independence between the components.

The compiler visits every nonempty subset of both \(D_9\) and
\(E_8+A_1\) at both endpoints. It uses four distinct oriented blocks
across the three unordered endpoint cells: endpoint exchange identifies
the other orientation of each equal-type cell. The mixed cell retains
the two orientations separately. All equations use existing face-square
entries. Independent compact \(H^8\) controls compute each face
projection from its restricted wall Gram and compare the squares.

In the stored \(D_9,D_9\) cell, releasing wall 6 leaves a six-wall
chain and two isolated fork tips. Mask 447 is their union. Its square
equals the sum for masks 191, 319 and 384 less the squares for masks
63, 128 and 256. The interval repair changed only face square 447,
so this relation separates the point independently of the edge rows.
The separate edge certificate applies to the original edge and height
coordinates and survives arbitrary changes to the marked-wall heights
and the face fourth moments.
