# One entering wall and a compactness test

At a vertex of a compact acute-angled chamber, let \(h\) be an
entering wall and let \(I\) be the old walls. The Gram on \(I\)
is positive definite. In a compact chamber no principal subdiagram
can be parabolic. In fact a nonzero positive linear combination
of normals from a connected parabolic component would be lightlike,
and its products with all original normals would be nonpositive.
It is nonzero and future pointing by its product with an interior
point. Its ray would be in the closure of the chamber, contradicting
compactness.

## Adding the component contributions

Write \(u_i=-n_h\cdot n_i\). For a subset \(J\) of a spherical
component \(T\) of \(I\), put
\[
               c(J)=u_J^\top G_J^{-1}u_J,\qquad c(\varnothing)=0.
\]
The cost is nonnegative. For each \(T\) on which \(u\) is
nonzero take all attainable costs at most one. Start with zero
and add one cost from each of these sets, discarding partial sums
larger than one. If a sum equals one, the record is impossible.
Indeed after eliminating just the chosen old walls from the
Gram on them and \(h\), the last diagonal is one minus this sum.
Zero gives a positive semidefinite singular Gram. Conversely
every such subset containing \(h\) gives a sum of one. Extra
components orthogonal to \(h\) have identically zero cost.
The recurrence needs only the recorded components and tests
subsets of one component at a time.

## Finding the contacts

For groups with at least two marks use the
[shared component construction](compact_angular_shared.md).
The exact small-field slots are checked for uniqueness before
this test. Failure at one vertex excludes the entire measured
simplex type.

For a group of one edge, retain the
[common matching graph](compact_angular_common.md). For a possible
match with finite exchange label, let \(T,i\) be the rooted old
component and \(U,h\) the rooted new one. Write \(a,b\) for
their inverse diagonals. The [height calculation](compact_angular_conjugates.md)
gives the possible \(g=(-p\cdot n_h)^2\), the squared hyperbolic
cosine \(w=1+bg\) of the edge length and the reverse height
\(bg/a\). Use the same \(w\) in both directions. The known
component of the old inverse times the contact vector is
\[
                  (G_I^{-1}u)_i=\sqrt{a(g+1/b)}.
\]
Indeed the mixed product after clearing the retaining walls is
\(q\) with \(g=aq^2-1/b\), and the indicated entry is \(aq\).

Each branch of \(U-h\) either coincides with a component of
\(T-i\), with one contact in a position preserving the rooted
branch, or belongs to a separate old component. The contact
of \(h\) with \(i\) itself is given by the exchange label.
Retain all possible assignments giving the displayed entry
and fitting the total rank. Discard any having a singular subset.
Require that exactly the single marked node can be released,
using the [inverse diagonal test](compact_angular_legs.md).
The lengths need a surviving assignment at both ends. The
test does not require the two sets of possible assignments to
be independent. It discards a length only if one of them is empty.

The pooled dihedral endpoints, the unrestricted label tail and the
distances between disjoint walls keep their previous constraints
where the small-field test is unavailable. The
[checker](../../scripts/check_compact_angular_affine.py) compares
the contacts and lengths with the known compact chamber in
dimension eight and includes singular and nonsingular controls.
