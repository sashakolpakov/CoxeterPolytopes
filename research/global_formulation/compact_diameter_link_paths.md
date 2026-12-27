# Shared facets on a four-node path in a spherical vertex link

Use a pair of diameter vertices \(p,q\) and their full spherical vertex
frames as in the [joint endpoint model](compact_diameter_pair.md). Fix an
incident facet normal \(n_i\) at \(p\). Write \(e_t\) for the normalized
incident normals at \(q\), \(B_{st}=e_s\cdot e_t\), and
\(z_t=-r\,n_i\cdot e_t\), where \(r=1/\cosh d(p,q)\). These are entries
of a single row of the existing cross Gram matrix. For each induced
four-node path \(a-j-k-b\) whose successive Coxeter labels are three and
whose other pairs are orthogonal, impose
\[
      2\mathbb E[z_jz_k]+4\mathbb E[z_az_k]+4\mathbb E[z_jz_b]\ \geq\ 0.
\]
All three terms are original entries of the order-101 joint moment block.

For an external \(n_i\), all four coordinates are nonnegative by
acuteness. If \(n_i=e_t\), its entire cross row is \(-rB_{t,*}\). The
first term can be negative only at \(t=j,k\). At \(t=j\) it equals
\(-r^2\), the second equals \(r^2\), and the third vanishes. At \(t=k\)
the third supplies \(r^2\) and the second vanishes. At \(t=a,b\), every
product involving the negative diagonal has other factor zero. For a
shared facet outside the path all four coordinates are nonnegative.
This proves the inequality before taking expectations. A single choice
of shared facet determines the labels on both edges adjoining it. The
individual pairwise sign bounds in the parent allow those choices to
vary independently. The registration tests whether the new inequality
separates a previously verified point.

Equivalently, introduce \(s_{it}=\mathbb E[r^2\mathbf1_{n_i=e_t}]\).
The middle bond yields
\(2\mathbb E[z_jz_k]+s_{ij}+s_{ik}\ge0\).
Two orthogonal neighbors of \(j\) give
\(4\mathbb E[z_az_k]\ge s_{ij}\), since a shared \(e_j\) contributes
exactly \(r^2\) there and every other contribution is nonnegative.
The orthogonal neighbors of \(k\) give
\(4\mathbb E[z_jz_b]\ge s_{ik}\). Adding eliminates both unknowns.
In a full incidence formulation the same \(s_{it}\) would serve at both
ends of a matched facet, with at most one match in each row and column
on each observation. The displayed path inequality is a projection of
those incidence conditions and uses no additional decision variables.

The [implementation](compact_diameter_link_paths.py) takes every induced
path of this form in each of the two surviving nine-dimensional link types,
every incident facet at the other endpoint and both endpoint orientations.
The two equal-type cases and the mixed case cover the four ordered pairs.
The argument applies to every actual chamber in the parent's scope and
is unaffected by the total number of its facets or any other edge label.
All parent equalities and cones, including the 26 feature equations, are
retained literally. For local controls the checker evaluates the path
formula on every chamber facet against each of the 41 actual vertex
frames in dimension eight. It checks the shared middle-node cancellation
and also reads the products through the joint observation indices at the
two orientations of the measured diameter.
