# Counting maxima with one retained component

This proposal uses the same incenter, squared heights, normalization and
26 free feature prices as the [angular model](compact_angular_model.md).
It applies to every compact Coxeter chamber in dimensions nine and ten
and to the control in eight. There is no cutoff on lengths, labels,
vertex counts or the number of components of a given type. The LP rows
use existing columns. The cone formulation adds auxiliary variables.
The [generator](compact_angular_retained_polar.py) implements a finite
set of LP inequalities. The full cone below is a separate proposal.
The geometric inputs and the implementation await independent review.

## One maximum on each face

Use unit vertices \(v\), unit outward wall normals \(n_i\), the common
interior vector \(z\), and
\[
 \delta=-z^2,\qquad H_v=-z\cdot v,\qquad f_i=-z\cdot n_i .
\]
In all sums use the same optional scale divided by \(\sum_v H_v^2\).
In particular \(U=\mathtt{face\_units\_0}\) is one copy of \(\delta\),
\(V=\mathtt{face\_units\_}n\) is its sum over vertices and \(M\) is
the sum of \(H_v^2\) with that scale. At full scale \(M=1\).

For a \(q\)-face \(F\) with retaining walls \(S\), let \(T\) be one
occurrence of a connected component of \(S\). Write \(C_T\) for its
inverse Gram and put
\[
  e_T=f_T^\top C_T f_T,\quad w(F,T)=\delta+e_T,\quad
  W_F=\delta+\sum_{T\text{ in }S} e_T .
\]
The weight \(w(F,T)\) is identical at every vertex of \(F\) and is at
most the projected squared height \(W_F\). For the chamber itself use
one empty mark, \(w=W_F=\delta\). For each fixed rank \(r=n-q\) and
type \(T\) let \(G_{r,T}\) sum \(w\) once per marked face, including
repetitions of the type. Thus \(G_{0,\varnothing}=U\).

An isotropic linear functional in the Klein chart at \(z\) has exactly
one maximum on each face almost surely. Consequently \(G_{r,T}\) equals
the sum, over all its vertex incidences, of \(w\) times the probability
of a maximum there. A vertex is a maximum precisely when all \(q\)
inward edges point downhill. This statement only uses the convex face.

### A cap estimate

Take \(2\le q\le n\) and \(b=(q-1)/2\). Let \(p\) be the probability
of all these signs for an isotropic tangent functional and let
\(x=W_F/H_v^2\). The chart probability is at least
\[
 B(x,p)=\frac12\left(\frac{x}{x+a(p)}\right)^b,\qquad
 a(p)=(2p)^{-1/b}-1 .                                             \tag{1}
\]
Here is the [cap argument](compact_angular_ordinary_caps.md) before
weakening its coefficients. In the tangent plane of \(F\) the chart
functional has covariance, up to scale, \(I-uu^\top\), where \(u\)
is the projection of \(z/H_v\) and \(1-\|u\|^2=x\).
Indeed the derivative on a tangent vector \(y\) is
\((y+(u\cdot y)v)/H_v\), giving that metric. The Gaussian direction
density relative to uniform measure is
\(x^b(1-(1-x)\sin^2\theta)^{-q/2}\) at angle \(\theta\) to \(u\),
by radial integration. For \(x=1\) any axis works. The density is
smallest at the poles, so among sets of measure \(2p\) the union of
two equal axial caps minimizes the chart probability. Apply this to
the polar cone and its negative, which overlap only on a null set.

Write \(h(t)=\Pr_{\rm unif}(\cot^2\theta\ge t)^{-1/b}\). Then
\(h(0)=1\) and \(h\) is concave. Indeed
\[
 h(t)^{-b}=\int_0^1
  [(1+t)^{1-1/(2b)}(1+t-y)^{1/(2b)}]^{-b}
                  \frac{y^{b-1}\,dy}{\mathrm{Beta}(b,1/2)} .
\]
The bracket is concave for \(b\ge1/2\). The map
\(g\mapsto(\int g^{-b})^{-1/b}\) is increasing and concave by
homogeneity and convexity of the negative power after both functions
are scaled to value one. The chart contracts the axial coordinate by
\(\sqrt{x}\), so caps of threshold \(t\) pull back to threshold \(t/x\).
Choose \(h(t)^{-b}=2p\). Concavity gives
\(h(t/x)\le1+(h(t)-1)/x\), proving (1), including \(q=2\).

The bound increases in \(x\) and in \(p\). For fixed \(0<x\le1\)
both convexity in \(p\) and monotonicity of \(B(x,p)/p\) follow by
expanding
\[
 B(x,p)=p x^b[1-(1-x)(2p)^{1/b}]^{-b}
\]
in nonnegative powers of \((1-x)(2p)^{1/b}\).

## Grouping the incidences

For a proper face, use the vertex component count \(c\), the marked
parent component \(D\) of rank \(d\), its subset \(A\) of retained
nodes, and one occurrence \(J\) of type \(T\) in \(A\). At a fixed
occurrence of \(D\) take every such choice, with
\[
  j=q-d+|A|,\qquad k=\binom{n-d}{j}
\]
ways to select the released nodes outside \(D\). Skip impossible
choices. These classes count each marked incidence exactly once since
every component of \(S\) lies in one original component. They require
only subsets within a single irreducible. With index \(i=(c,D,A,J)\),
let \(M_i,N_i\) be the corresponding sums of \(H_v^2,w\). In particular
\(0\le N_i\le M_i\).

Take a common lower bound \(p_i>0\) for the mean tangent probability
over those \(k\) choices at **each** occurrence of \(D\). The weight
\(w\) and \(H_v\) are fixed across these choices. Replace \(x\) in
(1) by \(w/H_v^2\) and use convexity in \(p\). Summing within class
and using convexity of \(y^{b+1}/s^b\) for \(y\ge0,\ s>0\) gives
\[
 \boxed{\displaystyle
  2G_{r,T}\ \ge\ \sum_i \theta_i
           \frac{N_i^{b+1}}{(N_i+a_i M_i)^b}},
 \qquad a_i\ge a(p_i).                                          \tag{2}
\]
For proper faces \(\theta_i=1\). The summand is zero at \(M_i=N_i=0\).
The convexity used here is that of the perspective of \(y^{b+1}\).
For \(q=1\) the probability is \(1/2\) and \(2G_{r,T}=\sum_i N_i\)
by the two endpoints of each edge. This also checks the multiplicity.

### Polar probabilities using only irreducibles

For a subset \(L\) of the directions of \(D\), the tangent probability
\(p_D(L)\) is the probability of simultaneous negative signs in a
Gaussian with covariance the corresponding principal submatrix of
the normalized inverse Gram. Signs from distinct components are
independent. The [sign proof](compact_angular_higher_signs.md) gives
nonnegative expectations of all even sign products and the product
lower bound for two such products, also for overlapping index sets.
Thus \(2^{|L|}p_D(L)\) is at least one plus the sum of the pair and
quartet marks contained in \(L\). The pair mark for the pooled
dihedral is \(3/5\). One can add, for every larger even subset, the
largest product of pair marks over its perfect matchings.

A second bound for this multiplier is \((4/3)^{e(L)}\), where
\(e(L)\) counts the bonds induced on \(L\). Indeed adjacent dual
directions have correlation at least \(1/2\). Schur elimination of
the other walls can only increase the negative off-diagonal magnitude
and decrease the two unit diagonals, so the normalized two-node
inverse has at least the original contact. Thus the sign correlation
is at least \(1/3\). Each subset of the induced bonds gives a sign
monomial on its odd-degree nodes with expectation at least
\((1/3)^{\#\text{selected bonds}}\). These monomials are distinct
because a nonempty forest has a leaf. Summing proves the bound.

For a simple uniform choice take
\(p_i=2^{-j}\underline p_D(D\setminus A)\) using any such lower
bound \(\underline p_D\). To improve the factor \(2^{-j}\) let
\(m=n-d,\ h=c-1\). The outside forest has \(m-h\) bonds. A selection
of \(\ell\) bonds uses at most \(s=\min(2\ell,m)\) nodes, which are
all released with probability at least
\(\binom{m-s}{j-s}/\binom mj\). Thus one can replace \(2^{-j}\) by
\[
   2^{-j}\sum_{\ell=0}^{m-h}
     \binom{m-h}{\ell}3^{-\ell}
        \binom{m-\min(2\ell,m)}{j-\min(2\ell,m)}\bigg/\binom mj .
\]
This uses no distributional hypothesis on outside components.

The implementation takes the better of the induced-diagram and
matching bounds in the [polar calculation](compact_angular_polar_cost.md)
for the released nodes in \(D\), then uses the forest factor outside.
It groups the releases by \(J\). Every neighbor of \(J\) outside
\(J\) must be released, and no node of \(J\) can be released.
All other nodes are free. If the outside neighborhood has size
\(s\), the resulting multiplicities must sum to
\(\binom{n-|J|-s}{q-s}\), with impossible choices counted as zero.
This is checked for every \(J\). Equal tangent coefficients can be
collected before forming the linear combination of wall products.

## The whole chamber

For \(q=n\) each vertex must pay only once. The following allocation
keeps the full probability at a single nonsingleton component with
any number of isolated nodes. Choose a lower bound
\(r_D\le2^d p_D(D)\) at least \((4/3)^{d-1}\) as above. At fixed
component count \(c\) put
\[
 L_c=2^{-n}(4/3)^{n-c},\quad R_D=r_D/(4/3)^{d-1},\qquad
 \lambda_D=
 \begin{cases}
 (d-1)/(n-c)&c<n,\\
 1/n&c=n .
 \end{cases}
\]
Use classes \(i=(c,D)\), one observation per occurrence,
\(M_i=\sum H_v^2,\ N_i=\sum\delta\), and
\[
       p_i=L_c R_D,\qquad \theta_i=(R_D-1+\lambda_D)/R_D .
\]
The true tangent probability \(p\) satisfies
\(p\ge L_c\prod_D R_D\ge p_i\). Also
\[
 \sum_D \theta_i p_i
   =L_c[1+\sum_D(R_D-1)]\le L_c\prod_D R_D\le p .
\]
Every sum or product here counts occurrences. Since \(B(x,p)/p\)
is increasing, \(\sum_D\theta_i B(x,p_i)\le B(x,p)\) with the
same \(x=\delta/H_v^2\) for all occurrences. This proves (2) with
left side \(2U\). For \(c<n\) singleton terms vanish. For \(c=n\)
they receive \(1/n\) each.

For the large connected types one can take the exact probabilities
\[
 p_{B_d}(B_d)=b_d=\binom{2d}{d}4^{-d},\qquad
 p_{D_d}(D_d)=2b_d-b_{d-1}=\frac{d-1}{d}b_{d-1}.
\]
Indeed the polar cone is generated by the simple roots, up to reversal
of sign. In the usual orthonormal coordinates write \(S_j\) for the
prefix sums of independent standard Gaussians. The simple roots
\(e_i-e_{i+1}\) and \(e_d\) of \(B_d\) give the conditions \(S_j>0\)
for every \(j\), up to null boundaries. Splitting the walk at its
unique minimum, including \(S_0=0\), gives
\(\sum_{j=0}^d b_j b_{d-j}=1\) by independence, symmetry and reversal
of the first \(j\) increments. The generating series is therefore
\((1-t)^{-1/2}\). For \(D_d\) replace \(e_d\) by \(e_{d-1}+e_d\).
The conditions become \(S_1,\ldots,S_{d-2}>0\) and
\(S_{d-1}>|S_d-S_{d-1}|\). On the event of positive first \(d-1\)
prefix sums, the two choices of sign of the last increment give
events of measure \(b_d\) whose union is that entire event. Their
intersection is the required cone. For \(A_d\) the analogous value
is \(1/(d+1)\). Project \(d+1\) independent Gaussians onto their
zero-sum plane by subtracting the mean. Exactly one cyclic shift
has all first \(d\) prefix sums positive by the unique minimum among
the first \(d+1\) positions starting at zero. The projected Gaussian
is isotropic in the plane. These formulas give exact tangent
probabilities. The chart comparison remains a lower bound.

## Existing columns

Use the [face marginals](compact_angular_links.py) and the
[face moment map](compact_angular_face_moments.py). In the notation
below all columns are formed by the existing `join` convention.

* Put \(m_{c,D}=\mathtt{copies}_{c,D}\) and
  \(d_{c,D}=m_{c,D}-\mathtt{energy}_{c,D}
      -\sum_E\mathtt{charge}_{c,E,D}\), summing available ordered
  charges, including distinct equal-type occurrences. These are the
  sums of \(H_v^2,\delta\) over the specified occurrences. Thus
  \(M_i=k m_{c,D}\), \(N_i=k(d_{c,D}+E_{c,D,J})\), where
  \(E_{c,D,J}\) sums \(e_J\) over the same occurrences. For the
  chamber take \(k=1\) and \(E_{c,D,J}=0\).
* For nonpooled \(D\) compute \(E_{c,D,J}\) on original node indices
  using \(\mathtt{wall}_{c,D,a,b}\) with coefficient
  \((2-\mathbf1_{a=b})(C_J)_{ab}\) for \(a\le b\) in \(J\).
  The inverse is that of the induced component \(J\). This works
  also when \(J\) is a label-five pair inside \(H_3,H_4\).
  For a pooled parent \(I\) of label at least five the whole-pair
  energy is \(\mathtt{energy}_{c,I}\). The retained singleton after
  deleting \(i\) has energy \(\mathtt{energy}_{c,I}-
  \mathtt{axis}_{c,I,i}\) by the two-wall Schur formula. This
  identity holds for the actual label at every occurrence.
* The ordinary part of \(G_{r,T}\) is
  \(\sum_{\operatorname{pool}(D)=T}\mathtt{face\_single}_{r,D}\).
  For the dihedral pool include the five, six and infinite tags
  together. For a nonpooled \(T\) add
  \(\sum_O (2-\mathbf1_{a=b})(C_T)_{ab}\,q_{r,T,O}\) using one
  representative \((a,b)\) per unordered-pair orbit \(O\).
  Here \(q_{r,T,O}\) is `name(r,key)` in the face moment map,
  a top-rank `fmatrix` observation in `lift(n)[1][r,q]`. The
  coordinate already sums the entire orbit, so no extra orbit
  multiplicity enters. These proper-face coordinates are available
  for \(1\le r<n\).
* For \(T=I\), add its diagonal orbit \(q_{r,I,00}\) and the
  `BOND` coordinate at rank \(r\), then subtract the two-node
  walk contributions of the label-five bonds in \(H_3,H_4\) at that
  rank. Indeed `BOND` sums \(e_{\{a,b\}}-f_a^2-f_b^2\) over
  **all** bonds of label at least five, and the only such bonds
  outside the isolated pool lie in those two types. The subtraction
  is exactly the group-zero contribution in
  `apply(base,kernel(r,0,side))`. Use its lower enclosure at
  `side=0` for an upper capacity. No pooled off-diagonal moment
  or representative large label is needed.

For rational comparisons round the capacity coefficients upward
and the nonnegative inverse coefficients in \(N_i\) downward on
the nonnegative original wall products. The pooled singleton
difference stays exact. Choose \(a_i\ge0\) rational with
\((1+a_i)^{q-1}(2p_i)^2\ge1\). These substitutions weaken (2)
since each debit is increasing in \(N_i\) and decreasing in \(a_i\).

## LP rows, cone form and the zero-unit boundary

For each class take a separate rational \(0\le t_i\le1\). Tangency
at \(N_i/(N_i+a_i M_i)=t_i^2\) gives the linear row
\[
 2G_{r,T}\ge\sum_i\theta_i
 \left[t_i^{q-1}(1+b(1-t_i^2))N_i-b a_i t_i^{q+1} M_i\right].     \tag{3}
\]
One may use different tangents in the same row and omit classes by
taking \(t_i=0\). Only a choice of prices is made here. No face or
vertex is required to realize any proposed ratio.

To reproduce the finite rows let \(P(T)\) be the sum of the entries
of the lower inverse on the full diagram from the walk calculation.
Set \(P(I)=11\) for the pooled dihedral and \(P(\varnothing)=0\).
Use the following trial ratios with \(m=n-d\),
\[
 y=\min\left(1,\frac{u+P(T)}{u+P(D)+m+2(m-c+1)}\right),
 \qquad u=0,8,70,\infty .
\]
The last ratio is one. Omit the zero ratio on the chamber.
These are choices of tangent points only. The value 11 never
replaces an actual dihedral energy. With \(\eta_i=2^q p_i\),
round \(\eta_i^{-2/(q-1)}\) upward to a multiple of \(10^{-5}\),
multiply by four and subtract one to obtain \(a_i\). Round
\(\sqrt{y/(y+a_i)}\) down to a multiple of \(1/512\) for \(t_i\).
Both roundings use integer powers. At \(u=0\) the proper-face
rows still compare projected energies when the ordinary counts
are zero. Whether those comparisons suffice is a separate question.

For the entire family introduce \(L_i\ge0\) with
\[
 N_i^{q+1}\le L_i^2 (N_i+a_i M_i)^{q-1},\qquad
 \sum_i\theta_i L_i\le 2G_{r,T}.
\]
Use nonnegative factors throughout. Pad the \(q+1\) factors on the
right by copies of \(N_i\) to the next power of two. Combine each
pair \(u,v\) into a nonnegative \(s\) by
\(\left(\begin{smallmatrix}u&s\\s&v\end{smallmatrix}\right)\succeq0\),
or the equivalent rotated second-order cone. Require the final
output to be at least \(N_i\). This is equivalent even when \(N_i=0\).

The smallest useful test ignores all marks. The chart density is
at least \(x^{(n-1)/2}\) and the uniform tangent probability at
least \(2^{-n}\). Applying the same perspective inequality gives
\[
                     V^{n+1}\le(2^n U)^2 M^{n-1}.
\]
This single cone forces \(V=0\) at \(U=0\) for finite \(M\). All
ordinary face counts then vanish by incidence with vertices. A
finite list of positive tangent points alone lacks this implication
as \(V/M\) tends to zero. Even the full cone permits \(U>0\) with
sufficiently small \(V/M\). An exclusion would require the other
constraints and a verified certificate on the registered model.
