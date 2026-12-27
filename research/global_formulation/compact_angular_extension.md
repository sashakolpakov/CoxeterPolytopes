# Which components can carry an edge?

An oriented edge has two descriptions in the [angular LP](compact_angular_polar.md).
At its initial vertex the departing wall \(i\) belongs to a connected
spherical component \(D\). In its [group simplex](compact_angular_groups.md)
it has an entering wall \(h\), a set \(S\) of side walls and
a marked minimal empty intersection \(L\) containing \(S\).
In particular \(h,i\in S\). The following compatibility test
uses only \(D\) and \(L\).

## A necessary simultaneous extension

Set \(W=D\cap (L-h)\). This is a union of whole connected components
of \(L-h\) and contains \(i\). Indeed all nodes of \(L-h\) are old,
and a bond cannot leave the old component. Consider all such unions
and all label-preserving induced embeddings of \(W\) in \(D\) matching
\(i\). Omit a union when \(|D|+|L|-1-|W|>n\).

Identify the two copies of \(W\). Between a vertex of \(D-W\)
and a vertex of \((L-h)-W\) there is no bond. Join \(h\) as
in \(L\) and leave it orthogonal to \(D-W\). Denote the resulting
diagram by \(G\). For each \(s\in S\) we must have
\[
                         G-s\text{ spherical}.                 \tag{1}
\]
Indeed all extra nodes of \(D-W\) contain the whole simplex.
They are old walls outside \(S\). At the vertex missing side \(s\)
the true induced diagram is spherical. In constructing \(G\)
we have possibly weakened some bonds from \(h\). Decreasing entries
of a symmetric nonnegative matrix cannot increase its spectral
radius, so this preserves positive definiteness of the Gram.
For \(s=h\) the condition already holds by construction.

We check (1) by the finite irreducible types. A connected component
must be a tree. At a root record the sorted list of pairs consisting
of a bond label and the code of the corresponding rooted branch.
Induction gives a complete rooted isomorphism test. Taking the
minimum over roots tests unrooted trees. All dihedral labels
at least seven have the same symbol. This retains the test because
such a bond in a finite diagram is a component by itself.
The old dihedral pool can use any of the three symbols \(5,6,7\).
Every orbit of roots of every possible old component is included.

## Price of a compatible pair

Clear the nodes \(K=G-\{h,i\}\). Put \(C\) equal to their inverse
Gram, and let \(\alpha,\beta\) be the lists of negative products
with them from \(i,h\) respectively. Using the lower rounded bond
weights of the [minimal intersection test](compact_endpoint_reach.md),
set
\[
 c_i=(1-\alpha^\top C\alpha)^{-1},\quad
 c_h=(1-\beta^\top C\beta)^{-1},\quad
 q=\mu+\alpha^\top C\beta,\qquad u=q^2c_i c_h .
\]
For the disjoint pair use \(\mu=1\) as a lower bound. The program
checks \(u\ge1\). Restoring omitted bonds and walls increases
all three prices \(q,c_i,c_h\) by the nonnegative walk expansion.
Thus at the actual edge
\[
                \cosh L_e\ge\sqrt u,\qquad
                \tanh L_e\ge\sqrt{1-1/u}.
\]
Take the minimum of each lower bound over all compatible embeddings
for the same two descriptions. Each resulting restriction is
necessary. No realization of a surviving gluing is asserted.

## Control

The [checker](../../scripts/check_compact_angular_extension.py)
uses every marked minimal empty intersection, every spherical
component up to the ambient rank and every distinguished root.
It checks that each of the 328 oriented edges in the measured
eight-dimensional chamber has an allowed match and verifies the
inverse-diagonal and length inequalities in the quadratic field.
The test is independent of an optimizer. It never enumerates
collections of vertex components.
