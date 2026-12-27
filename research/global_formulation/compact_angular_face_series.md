# Two substitutions for all the face and angle sums

Use the [ordinary moments](compact_angular_transport_moments.md),
the [second component](compact_angular_transport_pairs.md),
the [common edge carriers](compact_angular_carriers.md) and the
[unconditional section rows](compact_angular_sections8.md) on the **same**
chamber as in the [angular problem](compact_angular_model.md).
The existing height scale, projections, incidence marginals and all
26 free feature prices stay unchanged. For every compact chamber of
dimension nine or ten this gives the simultaneous observation below.
The control uses dimension eight. We do not require a bound on labels,
edge lengths or the number of facets. The new formulas depend only on
the retaining walls of each face, with no Coxeter assumption on that face.

The [previous angle calculation](compact_angular_areas.md#one-bound-in-degree-six)
bounded a triple product at vertices. We can keep the product exactly.
In fact the same calculation gives every degree, including the
higher angle identities of faces, by two substitutions into one
polynomial. The variables are ordinary component moments. The construction
starts with the complete set of irreducible types and uses no selected
vertex or face catalogue.

## The common polynomial

Let \(r\) denote codimension. For a face \(E\), write \(U(E)\)
for the multiset of its nonsingleton retaining components. A monomial
\(X^U\) has one factor \(X_T\) per occurrence in \(U\). In a product
over all components set \(X_{A_1}=1\). Suppress the common positive
factor \(\delta/M\) of all the [ordinary counts](compact_angular_links.md),
and take expectations over the dihedral tags described below. Define
\[
 P_r(X)=\sum_{\operatorname{codim} E=r} X^{U(E)},\qquad
 P_r(1+y)=\sum_\mu b_{r,\mu} y^\mu .
\]
The sum includes the chamber at rank zero. The coefficient \(b_{r,\mu}\)
counts choices of a subset of distinct occurrences, with multiplicities
of types prescribed by \(\mu\). The empty choice gives \(S_r\), a single
choice gives \(M_{r,T}\), and a pair gives \(P_{r,T,D}/(1+\mathbf1_{T=D})\)
in the old ordered-pair notation. These are the existing columns.
Only orders three through \(\lfloor r/2\rfloor\) need new ones.
Take every monomial of weighted degree \(\|\mu\|=\sum_{T\in\mu}|T|\le r\).
Writing \(\ell(\mu)\) for the number of factors gives
\[
 0\le b_{r,\mu}\le \binom{\lfloor r/2\rfloor}{\ell(\mu)}S_r.
\]
Nonnegativity of all coefficients of \(P_r(X)\) is imposed as well.
For fixed output rank \(s\), a monomial \(X^U\) leaves exactly
\(s-\|U\|\) singleton components. Thus at polygons its coefficient
contributes to the corresponding count by number of components. At
vertices we also sum the ordered pair counts at fixed component number,
pooling the dihedral tags again. For multiplicities \(m_T,m_D\)
the multiplier is \(m_T(m_D-\mathbf1_{T=D})\).

## One linear formula

For a spherical irreducible \(T\), let \(B_T(z,X)\) record choices
inside that component, with \(z\) marking each deleted wall and
\(X\) recording nonsingleton components of the result. Write \(B_1\)
for the singleton polynomial. The transformed polynomial of the rank
\(r\) population is
\[
       \mathcal B_r(z,X)=\sum_\mu b_{r,\mu} B_1^{r-\|\mu\|}
                 \prod_{T\in\mu}\left(B_T-B_1^{|T|}\right).       \tag{1}
\]
Indeed at one face start with \(B_1^r\), then for each nonsingleton
occurrence choose whether to keep the singleton product or add the
displayed difference. Expansion gives (1). It is **linear** in all
measured quantities. To obtain the same answer by direct multiplication
one would multiply the \(B_T\) for all components of that one face,
then sum. Multiplying averages would not give (1).

* For flags, run through all subsets of the simple nodes of \(T\).
  Give each weight one, so \(B_1=1+z\).
* For internal angles, run through all parabolic types \(W\) obtained
  by restriction, including the empty type. Give the corresponding
  monomial \(z^{|T|-|W|}X^{U(W)}\) weight
  \(|\mathcal W_W|N(T,W)/|\mathcal W_T|\), where \(\mathcal W\)
  denotes the finite reflection group and \(N\) counts reflection
  flats. Here \(B_1=1+z/2\). The [flat-counting identity](compact_angular_curvature.md#why-rational-numbers-suffice)
  gives precisely the sum of the internal angles over the choices.
  Orthogonality gives the multiplication over components.

Write \(d=n-s\). At fixed \(s,U\) let \(f_k\) and \(a_k\) be the
coefficients of \(z^{n-k-s}X^U\) in the two versions of
\(\mathcal B_{n-k}\), respectively. Each target \(d\)-face of that
type receives the number of its \(k\)-faces in \(f_k\), and the sum of
their internal angles in \(a_k\).

## Linear conditions on the coefficients

Use \(h_j=\sum_{k\ge j}(-1)^{k-j}\binom{k}{j}f_k\). Impose \(h_j=h_{d-j}\)
and the [same lower bounds on the differences](compact_angular_links.md#the-same-count-in-each-face)
for this population. For \(1\le j\le d/2\), use
\(h_j-h_{j-1}\ge a f_d\) with \(a=\mathbf1_{d-j\ge4}\).
At \(j=1\) raise \(a\) to at least \(\lceil d/4\rceil-1\), and at
\(j=2,\ d\ge9\) raise it to two. A codimension-two face cut out
by a pair of label at least four is itself a compact Coxeter
chamber. In dimensions seven and eight such a section has at least
three more facets than its dimension by the [section bounds](compact_angular_sections8.md).
Hence both its first and second differences are at least two.
Each inequality holds before summation.

For odd \(d\) the [angle sum](compact_angular_curvature.md) gives
\(\sum_k(-1)^k a_k=0\). For \(d=2j\) it gives
\[
             (-1)^j\sum_k(-1)^k a_k
                  = \frac{2}{\omega_d}\sum_F \operatorname{vol}_d(F)
                  \ \ge 0 ,
\]
where \(F\) ranges over the target population. Empty populations
have value zero. At \(d=1\) the equality is already the flag identity
for a segment. At \(d=0\) it suffices to use nonnegative counts.

## Unbounded labels and checks

As in the [dihedral split](compact_angular_areas.md#the-unbounded-label-range),
use an independent tag \(6\) or \(\infty\) on each bond of label
\(m\ge6\), with probabilities \(6/m\) and \(1-6/m\). The same tag
follows a surviving bond through all flags. Such a bond is an isolated
component whenever it occurs in a spherical set. Its angle polynomial
is \(X_{I_2(m)}+z+z^2/(2m)\) with the corresponding tag on the first
term. If the bond is retained, its angle factor is one. If both walls
are deleted, the target monomial is independent of its tag and the
expected last coefficient is exactly \(1/(2m)\). If one is deleted the
sum is one. Independence between distinct bonds therefore gives the
true expected contributions to each marked target. Every volume sign
is applied to actual faces. No limit tag is used as a realized wall.

The [implementation](compact_angular_face_series.py) checks the identities
in dimension eight by directly deleting retaining subsets at every face
and comparing **every** flag coefficient. It also compares the sums of
the marked angle coefficients with direct univariate products and tests
every proposed row. For each target tag and source dimension it
also multiplies the same flat-angle tables on actual component
occurrences, independently of the polynomial shift in (1). This
checks the substitution while retaining the flat counts as inputs.
These are local regression checks. Independent
review and a verified exclusion are still required.
