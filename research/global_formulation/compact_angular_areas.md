# Polygon areas by retaining component

Take a compact hyperbolic Coxeter chamber of dimension nine or ten.
Use every nonempty face with the common ordinary weight in the
[incidence counts](compact_angular_links.md). The formulas below
suppress that weight. They also apply to the control in dimension
eight. No face is assumed to inherit the Coxeter property.

## A uniform area estimate

Let \(a_Q=\operatorname{area}(Q)/(2\pi)\) and let \(m_Q\) be the number
of corners of a polygon \(Q\). At a corner with internal angle
\(\alpha\), put \(k=\cos\alpha\) and \(\eta=\arcsin(k)/\pi\).
The unit dual Gram at the vertex has nonnegative entries by inverse
positivity, so every \(k\) is nonnegative. Gauss–Bonnet gives
\[
                a_Q=\frac{m_Q}{4}-1+\frac12\sum_{p\in Q}\eta_p .
\]
For triangles use the [lower bound on the sum of the three excesses](compact_angular_model.md#lower-bounds-for-angle-sums-without-a-cutoff)
at threshold zero. Call this rational bound \(b\).
The calculation in \( \mathrm{triangle\_angles} \) checks \(b>1/2\)
on every marked minimal intersection, using the smaller cosines
obtained by omitting additional retaining walls.

In a quadrilateral, one corner has its two released walls joined
by a [path of length at most seven](compact_all_vertices.md#which-corners-have-positive-cosine).
On a simple path of length \(\ell\) with every label three, the
normalized inverse entry between the ends is \(1/(\ell+1)\), by
the tridiagonal determinant recurrence. Restoring bonds and walls
can only increase this cosine. Indeed, on eliminating the other
walls the magnitude of the off-diagonal entry increases and each
diagonal decreases by the nonnegative inverse expansion.
Consequently \(\eta\ge 1/(8\pi)>1/26\) there. A polygon with at
least five sides already gives \(a_Q\ge 1/4\). Thus
\[
         a_Q\ \ge\ \epsilon
             =\min\{(b-1/2)/2,\ 1/52\}>0.
\]

## Count a polygon once per occurrence

For each spherical type \(U\) let \(m_U(R)\) denote its number of
occurrences in the retaining diagram \(R\). Write \(r=n-2\) and
let \(R_Q\) retain \(Q\). We need the two sums
\[
 C_U=\sum_Q m_Q m_U(R_Q),\qquad
 B_U=\sum_Q a_Q m_U(R_Q).
\]
The first is the [two-wall deletion count](compact_angular_links.md#counts-after-deleting-walls)
with one marked component. In a vertex component \(D\), choose
\(j\) nodes to retain and sum the \(U\)-multiplicities of the
resulting diagrams. The outside factor is
\(\binom{n-|D|}{r-j}\). Sum these amounts against \(M_{n,D}\).

For two deletions in the same \(D\), let \(T\) be the full type
remaining in that component, possibly empty or disconnected.
Let \(l_D(T)\) count the pairs giving \(T\). Define
\[
 d_D(T)=\frac{l_D(T)}4-
             \frac{|W_T|}{|W_D|}N(D,T),\qquad d_D=\sum_T d_D(T).
\]
By the [angle sum over reflection flats](compact_angular_curvature.md#why-rational-numbers-suffice),
\(d_D(T)\) is the sum of the corner deficits
\(1/4-\alpha/(2\pi)\) over those deletions. In particular
\(4d_D=-[t^2]H_D(t)\). For two deletions in distinct components
the angle is right, giving zero deficit. It follows that
\[
 B_U=\frac{C_U}{4}-M_{r,U}
       +\sum_D M_{n,D}\sum_T m_U(T)d_D(T)
       +\sum_D P_{n,D,U}d_D .
\]
The first deficit term marks a surviving occurrence inside \(D\).
The other marks an untouched occurrence outside \(D\). The latter
uses the ordered pair convention, including when \(U=D\).
The sum of \(|U|B_U\) over \(U\) equals \(r V_2\).
As \(m_U(R_Q)\le\lfloor r/|U|\rfloor\), the following two
inequalities use only the existing variables.
\[
 0\le B_U-\epsilon M_{r,U}\le
       \left\lfloor r/|U|\right\rfloor(V_2-\epsilon S_r).
\]

For \(E_8\) the [module](compact_angular_areas.py) recovers exactly
the required flat counts without rebuilding all flat orbits.
Let \(C\) be the exact inverse Gram of this component. The angle
of the cone spanned by unit duals \(i,j\) is
\[
 \arctan\left(\sqrt{C_{ii}C_{jj}-C_{ij}^2}/C_{ij}\right).
\]
The inverse has strictly positive entries. The code sums outward
rational bounds on these angles divided by \(2\pi\) for each \(T\).
Multiplication by \(|W_D|/|W_T|\) encloses the integer \(N(D,T)\).
It requires the interval to contain exactly one integer and checks
the total deficit against the component table.

## One bound in degree six

Continue with the [transformed angle polynomial](compact_angular_curvature.md#a-fourth-degree-comparison-using-only-pairs).
Put \(h_{D,j}=[t^j]H_D\), extended by zero, and \(A_D=-h_{D,2}=4d_D\).
In the degree-six coefficient on the face side, the constant,
single and pair contributions sum to
\[
\begin{aligned}
 L={}&64 S_{n-6}
   +\sum_{d=0}^4(-2)^d\sum_D h_{D,6-d}M_{n-d,D}\\
   &+\frac12\sum_{d=0}^2(-2)^d\sum_{D,T}P_{n-d,D,T}
                  \sum_{j=2}^{4-d}h_{D,j}h_{T,6-d-j}.
\end{aligned}
\]
Each nonconstant factor starts at degree two. The only remaining
term is \(-E\), where \(E\) sums \(A_D A_T A_B\) on unordered
triples of distinct component occurrences at vertices. Hence
\[
 L-E=\binom n6 S_n-4\binom{n-2}4 V_2+
               16\binom{n-4}2V_4-64V_6.
\]

For residual rank \(s\) in \(k\) components, bound their total
\(A\) by
\[
 U(0,0)=0,\qquad
 U(s,k)=\max_D \{A_D+U(s-|D|,k-1)\},\qquad
 C(s)=\max_k U(s,k).
\]
The maxima range only over feasible ranks and counts. For an
ordered pair \(D,T\) at a vertex of component count \(c\), set
\(s=n-|D|-|T|\). The contribution to \(6E\) from this pair
is at most
\[
 A_D A_T C(s)-
     A_{\bar D}A_{\bar T}\big(C(s)-U(s,c-2)\big).
\]
Here a bar replaces a dihedral of label at least five by the
label five, leaving all other types unchanged. Its price can
only decrease. The bound follows by multiplying
\(U(s,c-2)\) by \(A_D A_T\), then reducing the saving.
Sum the first term on \(P_{n,D,T}\) and the saving on the
[ordinary pairs at fixed \(c\)](compact_angular_census.md#counting-the-components).
The latter store one entry for two different types, so use
twice that entry for the two orders. Divide by six to obtain
\(\widehat E\ge E\). Since \(V_6\ge0\), the row is
\[
       \binom n6 S_n-4\binom{n-2}4V_2+
                  16\binom{n-4}2V_4-L+\widehat E\ \ge\ 0 .
\]

## The unbounded label range

Keep five separate. For each bond of label \(m\ge6\), give it
the two tags \(6,\infty\) with probabilities \(6/m,1-6/m\).
Use the same tag wherever both walls survive and take independent
choices on different bonds. Such a pair is isolated in every
spherical diagram containing it. Its polynomial is
\(1+z+z^2/(2m)\), and \(A=1-2/m\). Both are affine in \(1/m\).
The limit tag uses \(1/m=0\).

For a polygon retaining that bond, its mark depends on the tag
but its area is the actual area. At a corner the only term
depending on the reciprocal label occurs when both walls are
deleted. That bond then supplies no mark. The mark can still
come from another bond, whose tag is independent. Thus the
area identity and bounds apply after taking expectations.
For degree six, expand the true polynomial first. Every product
is affine separately in each reciprocal label, so its expectation
is exact. The estimate on the triple contribution holds for each
tag assignment. No volume sign or geometric realization is required
for a fictitious chamber carrying the limit tags.

The rows retain the parent variables and all its constraints.
They are proposed necessary conditions, pending independent review.
