# The seven-face at a cross bond

**Proposed final step of the [fourteen-facet argument](compact_angular_fourteen.md).**
Suppose the fourteen walls of a compact Coxeter nine-chamber have
at least two disjoint pairs, forming a matching. Assume that
there are no missing triples, that all meeting labels are at most
five, that paired endpoints meet other walls only at right angles
or at \(\pi/3\), and that the diagram contains neither \(H_4\) nor
\(F_4\). As shown in the [section argument](compact_angular_fourteen_seven.md),
there are then no missing sets of order five.

Choose any two disjoint pairs. They cannot be orthogonal to each other, since
each spans a Lorentz plane. Choose an endpoint \(x\) in one pair and
\(y\) in the other with a bond between them. The bond is simple
by the endpoint condition. The seven-face \(Q=x\cap y\) has ten
facets. The two mates drop out, and each remaining label meets \(x,y\)
jointly since there are no missing triples. We use the original wall
normals throughout and make no Coxeter assumption on \(Q\).

## The three possibilities

Use the [Gale diagram for three extra facets](compact_angular_surplus.md#three-extra-facets).
The ten labels form \(2k+1\) nonempty cyclic runs and the minimally
empty sets in \(Q\) are precisely the unions of \(k\) consecutive runs.
Each has size at most four. Indeed a minimally empty set in \(Q\)
can be extended to an ambient Lannér diagram using some of \(x,y\).
In particular each four-set is already an ambient Lannér diagram.
Summing the sizes of the unions gives
\[
                       10k\le4(2k+1).
\]
Consequently \(k=1\) or \(2\). In the former case all three runs
have size at least two, giving \(4,4,2\) or \(4,3,3\). In the latter
every adjacent sum must be four, so the odd cycle has all runs of
size two. This use of the Gale diagram requires neither an order-type
database nor a classification of lower-dimensional Coxeter chambers.

## A four-wall contact test

For an ambient Lannér diagram \(D\) of order four let
\(d_D(i)\) be the maximum inverse Gram diagonal at \(i\) on a proper
subset through \(i\). We use the
[four-wall estimate](compact_angular_surplus.md#two-small-gram-calculations)
\(d_D(i)\ge2\). For spherical sets on either side of a bond of
cosine \(c\), with union spherical, their inverse diagonals \(a,b\)
at the endpoints satisfy \(c^2 ab<1\). Erase other cross bonds,
which preserves positive definiteness by testing on absolute values,
and take the Schur complement. In particular a single outside wall
meeting every proper subset of \(D\) can contact only a site with
\(d_D(i)<4\).

Suppose \(D\) has a five. An outside wall meeting every proper
subset cannot touch any node of \(D\). Indeed on a triple \(H_3\)
containing the five, an attachment would give a connected spherical
extension of \(H_3\), necessarily \(H_4\). A node outside every such
triple can occur only as the far tip of the path \(5,3,m\).
To see this, the two nodes off the five must connect it to the tip
in two steps. The intermediate node cannot touch both ends of the
five by sphericality of proper triples. The first step is simple by
the same test. The value \(m=3\) makes \(D\) spherical, and \(m=5\)
puts the tip on another \(H_3\). For \(m=4\), attaching at the tip
on the terminal path \(3,4\) forces \(F_4\), again impossible.

## Excluding the three possibilities

**Two blocks of four.** Each is an ambient Lannér diagram and
any two proper subsets, one from each, meet together. Every cross
bond would require \(d_D(i)d_{D'}(j)<4\), which is impossible.
Without a cross bond their spans contain orthogonal timelike
vectors, also impossible.

**Five blocks of two.** Write the blocks as \(A,B,C,D,E\) in cyclic
order. The four-set \(A\cup B\) is ambient Lannér. Each individual
outside label among the other three blocks meets every proper subset
of it on \(Q\). Yet \(B\cup C\) is connected and gives a contact.
Thus \(A\cup B\) has no five by the preceding test. The same holds
at each position. Every block pair is therefore a four-cycle with
at least one double bond. Indeed trees with labels at most four are
spherical or contain a nonspherical proper subdiagram in this rank,
and a simple cycle is affine. In the cycle on \(B\cup C\) each
member of \(B\) touches \(C\), and in \(E\cup A\) each member of
\(A\) touches \(E\). Hence every site of \(A\cup B\) admits a
contact. But a node on a double bond has a centered triple with
inverse diagonal at least four, a contradiction.

**Blocks of sizes four, three and three.** Write \(D\) for the
four-block and \(B\) for one of the triples. The ambient extension of
\(B\) must have order four, so after interchanging \(x,y\) it is
\(L=B\cup\{x\}\). Every proper subset of \(L\) containing \(x\)
meets \(y\) and any proper subset of \(D\) simultaneously on \(Q\).
If \(L\) had a five, \(x\) would lie in an \(H_3\) through this
bond. The only other possibility above is the tip of \(5,3,m\),
which cannot have only simple contacts for \(m\ge4\). The bond
\(xy\) would extend the triple to \(H_4\). Thus \(L\) has no five.
It is a four-cycle with one double, because no double touches \(x\)
and two adjacent doubles give a singular triple.

Write the cycle in order \(x,a,b,c\), with \(ab\) double. Each
site of \(L\) has inverse diagonal at least two on a proper subset
**containing \(x\)**. Use \(x,a,b\) for \(a,b\), giving four and
three respectively, \(x,c,b\) for \(c\), giving two, and \(c,x,a\)
for \(x\), also giving two. A bond to \(D\) is therefore impossible
by the same product test on these meeting subsets. Orthogonal
timelike spans again give a contradiction. This exhausts the list.
