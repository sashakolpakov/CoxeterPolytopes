# Gale prices in a marked facet

This is a consequence of the original [LP](linear_program.md) at an
isolated marked node. Its variables are the same heights and distances
as in the [marked facet comparison](marked_ridges.md). All variables
of the ambient model, including its 26 free potentials, are retained.
The following argument and its computations require independent review.

Take the original functional \(F\), a unit wall \(d\) of greatest
height, a vertex \(p\) maximizing \(F\) on that facet, and \(F'=F/F(p)\).
Assume \(F(d)\ge b>1/\sqrt8\). Use the whole incident Gram at \(p\),
and suppose the normal \(n_m=d\) is perpendicular to every other
incident normal. All directions and products below are in the original
chamber.

## Which opposite walls are needed?

Choose a nonnegative, nonzero combination \(U\) of the unit duals
\(U_j\) with \(j\ne m\). Every point of \(p-tU\), when timelike
and normalized, is on the hyperplane of \(d\). The first wall that
bounds the ray meets this facet. The opposite closing direction \(m\)
cannot be that wall. Indeed its squared component in the singleton
must exceed one by the
[half-edge estimate](projections.md#a-half-edge-estimate-using-both-maxima).
Since the singleton is spanned by \(d\), the negative scalar product
of its opposite with \(d\) exceeds one. The two hyperplanes are
disjoint. This argument imposes no condition on the remaining
dihedral angles of the facet.

Consequently, after the unmarked opposites have been specified, the
first wall is among those walls or closes **no** old edge. For this
last case apply the [Gale LP](gale_prices.md) in all \(n\) coordinates.
In the marked coordinate use the trivial tangent ceiling one. The
shadow bound there follows from acuteness at the actual opposite,
even though its identity has been omitted. All unmarked tangent
ceilings use actual edge bounds on the facet. The marked normal is
one of the retained normals in the spectrum and finite Gram tests.
Every normalized wall height lies in \([0,11/20]\), since
\(F'(w)\le F'(d)<11/20\). The price for every specified opposite is
also included. Only the direction of the ray omits index \(m\).

If \(M\) bounds all resulting first slopes and \(B=U\cdot U\),
compactness gives \(M^2>B\). The point obtained by normalizing
\(p-U/M\) is on the marked facet and satisfies every chamber inequality.
As \(F'\le1\) there, \(F'(U)\ge M-\sqrt{M^2-B}\). The
[implementation](facet.hpp) uses the original [ray prices](ray_price.hpp)
with this single change in the possible first walls. The regression on
the two measured Bugaenko inputs retains all actual opposites and tests
rays omitting the chosen coordinate. It uses the measured heights
in place of relying on the single-wall theorem for dimension eight.

## Subdivisions and transport of rows

All constraints inherited by a descendant of a marked cell are copied
from the same chamber alternative. A proposed dual weight selects a
subset of them without changing any coefficient. Thus no validity
claim about a floating point solution is needed. The additional
small-face, finite-graph and contact tests are the original ambient
ones on the actual walls. The [original contact intervals](coverage.md)
also apply to the marked calculation. One may drop the open interval
between two consecutive supported ranges, or split the permitted
Coxeter labels into two complementary intervals. Both surviving
children have to be covered.

For a marked \(D_8+A_1\) or \(D_7+2A_1\) with isolated mark, label
the two unmarked leaves by the [same ordering](crossing_the_mark.md#interchangeable-leaves)
before evaluating any region. At each unmarked axis use its actual
opposite, which may be shared. A binary condition tests a finite
opening, a single contact, a maximum finite opening label, contact with
an old node, or the reciprocal parameter relative to a dyadic
threshold. A finite opening has reciprocal parameter one for this
last test. Both closed children include the threshold. These tests
do not bound the number of other walls. A wall closing several
axes has to satisfy all relevant tests on that same wall.

The [subdivision checker](../../../scripts/check_compact_marked_pieces.py)
reconstructs the earlier full marked domains and their ridge prices.
It checks each additional marked type, labelled diagram, leaf order,
region, height threshold, exact source archive, positive controls and
watchdog result. It joins a region only after both children pass, with
the same source archive and label cutoff. Coverage at a smaller
height threshold applies at a larger one by retaining the identical
centre, facet and maximizing vertex. A stopped test cannot contribute a
leaf. Numerical counts on such a test measure work only.
