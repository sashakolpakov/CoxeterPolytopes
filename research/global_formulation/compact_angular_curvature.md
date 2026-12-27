# One angle sum in every dimension

There is a global linear test that counts just faces and their
normal components. The vertices of a compact Coxeter chamber
are simple and its nonempty faces are indexed by their spherical
sets of retaining walls. A face inside the chamber can have
angles that are not Coxeter angles. We will sum the internal
angles over the ways that a given retaining set can occur
inside a larger set. These sums are rational.

Use normalized internal solid angles, so a half-space has angle
\(1/2\) and the whole space has angle one. For a \(k\)-face
\(F\) let \(A(E,F)\) be the internal angle at a nonempty face
\(E\subseteq F\) inside \(F\). Include \(E=F\).
[Poincaré's angle sum, Hild §2.3, equations (15) and (16)](https://homeweb.unifr.ch/kellerha/pub/ThierryHild-Dissertation-Juli2007.pdf#page=21)
gives
\[
 \sum_{E\subseteq F}(-1)^{\dim E}A(E,F)=
 \begin{cases}
  (-1)^j\,2\,\operatorname{vol}_{2j}(F)/\omega_{2j},&k=2j,\\
  0,&k\text{ odd},
 \end{cases}                                                  \tag{1}
\]
where \(\omega_k\) is the volume of the unit \(k\)-sphere.
Use counting measure in dimension zero. This formula applies
to every face, including the chamber itself.

## Why rational numbers suffice

Let \(S\) be the retaining diagram of \(E\) and \(r=|S|\).
The tangent cone normal to \(E\) is the fundamental cone of
the finite reflection group \(W_S\) in \(r\) dimensions.
A retaining subset \(T\subseteq S\) corresponds to a face
\(F\supseteq E\). The solid angle of the corresponding
\((r-|T|)\)-face of the cone in its own span is \(A(E,F)\).
This follows by restriction to the hyperplanes indexed by
\(T\) in the tangent space. No formula for the individual
angles is needed.

For a type \(U\) of rank \(s\), count the reflection flats of
codimension \(s\) in this Euclidean arrangement with pointwise
stabilizer of type \(U\). Write this number as \(N(S,U)\).
A flat is the intersection of some reflecting hyperplanes.
For subsets of the simple generators use type up to isomorphism.
We have
\[
 \sum_{\substack{T\subseteq S\\\operatorname{type}(T)=U}}
                 A(E,F_T)=
                \frac{|W_U|}{|W_S|}\,N(S,U).                   \tag{2}
\]
Indeed the reflecting hyperplanes decompose each flat into
full-dimensional cells with internal angles summing to one
in that flat. A point inside one of these cells lies in a
closed fundamental chamber. Locally the simple walls through
the point generate all its incident chambers by reflection
across their common panels, so their number is the order of
the pointwise stabilizer. Each cell is therefore counted
\(|W_U|\) times among all \(|W_S|\) chambers. All chambers
give the same sum. This proof includes the zero flat with its
single angle one. It also shows that all flats arise by
translating the spans perpendicular to standard parabolic
subsets.

For one irreducible \(D\) form
\[
             K_D(z)=\sum_U
                   \frac{|W_U|}{|W_D|}N(D,U)\,z^{|D|-|U|}.
\]
The coefficient of \(z^0\) is one and that of \(z\) is
\(|D|/2\), since each one-dimensional cone is a ray.
For a product the polynomial is the product of these factors
by orthogonality. Thus the polynomial of a face requires only
its spherical components.

## The global rows

Let \(S_E\) be the walls retaining \(E\). Sum (1) first
over the larger faces, then use (2). This gives the identity
\[
 \boxed{\qquad
 C_P(z)=\sum_E(-z)^{\dim E}\prod_{D\in S_E}K_D(z)
       =\sum_{j\ge0}(-1)^j V_{2j}z^{2j},\qquad
 V_k=\frac{2}{\omega_k}\sum_{\dim F=k}\operatorname{vol}_k(F).
 \qquad}                                                       \tag{3}
\]
Here \(D\in S_E\) ranges over component occurrences. All odd
coefficients must vanish. All even coefficients have the
displayed alternating signs, strictly, through degree \(n\).
Multiplying (1) by any function of the retaining type of
\(F\) gives the refined rows. For example use an indicator
of its component count and its number of heavy bonds.
In the product in (3) record the corresponding counts in
\(U\) before multiplying. The sign is weak if the class is empty.

## A fourth-degree comparison using only pairs

Introduce
\[
     H_D(t)=(1-t)^{|D|}K_D\!\left(\frac{2t}{1-t}\right)
            =1+a_Dt^2+b_Dt^3+c_Dt^4+\cdots .
\]
The linear term vanishes for every type. To get degree
\(2j\) in a product one needs at most \(j\) nonconstant
factors. Put \(a(S)=\sum_D a_D\), and define \(b(S),c(S)\)
by the same rule. Use \(N_j\) for the number of faces
of dimension \(j\), with \(v=N_0\). Comparing coefficients
in \((1-t)^n C_P(2t/(1-t))\) gives
\[
 \begin{split}
 \binom n2 v-4V_2
    &=4N_2+\sum_p a(S_p),\\
 -\binom n3 v+4(n-2)V_2
    &=-8N_3-2\sum_e a(S_e)+\sum_p b(S_p),\\
 \binom n4 v-4\binom{n-2}2 V_2+16V_4
    &=16N_4+4\sum_Q a(S_Q)-2\sum_e b(S_e)\\
    &\quad+\sum_p\left[c(S_p)+
                           \sum_{\{D,T\}\subset S_p}a_Da_T\right].
 \end{split}                                                  \tag{4}
\]
Here \(p,e,Q\) denote vertices, edges and polygons. The last
sum is over unordered pairs of distinct occurrences, even
when their types coincide. This needs no new vertex diagrams.
The vertex terms require only the [ordinary census](compact_angular_census.md)
after separating the dihedral price. The edge terms are
one half of the sums on deleting one wall at every vertex.
For a component \(D\), a deletion outside it has \(n-|D|\)
choices. On deleting a node inside \(D\), sum the price over
the components of the remainder. The same computation with
two deletions gives \(\sum_Q m_Q a(S_Q)\) where \(m_Q\) is
the number of corners. Keeping the factor \(m_Q\) matters.
Equation (4) requires counting each polygon just once.

For linear programming multiply every term of (4) by the
common factor \(\delta/\sum_p H_p^2\) used on the ordinary
observations. A positive multiple of \(V_2,V_4\) is still
positive. Weak inequalities keep the zero closure available.
The coefficients do not impose a radius bound or use a
projection of the centre. These rows use ordinary counts
even when an angular LP also has varying height weights.

## Computing the component coefficients

For \(A_r\) use partitions of \(r+1\) coordinates into
equality blocks, with a block of size \(i\) contributing
\(A_{i-1}\), ignoring rank zero. For \(B_r,D_r\) use a zero
block of size \(s\) and signed equality blocks on the other
coordinates. In \(D_r\) exclude \(s=1\). A nonempty zero block
contributes \(B_s\) or \(D_s\), with \(B_1=A_1\),
\(D_2=A_1+A_1,\ D_3=A_3\). These descriptions follow by
solving the equations \(x_i=\pm x_j\), together with
\(x_i=0\) in type \(B\). In the absence of a prescribed zero,
inconsistent signs around a cycle force a zero block of
at least two coordinates. Conversely any such block is obtained
using both signs on a pair and joining the rest. Each ordinary
block of size \(i\) in the signed description admits \(2^{i-1}\)
relative sign choices. The multiplicity for unsigned block
sizes with \(m_i\) blocks of size \(i\) is
\(r!/(s!\prod_i (i!)^{m_i}m_i!)\) on \(r\) coordinates.

For \(E,F,H\) the [calculation](compact_angular_curvature.py)
takes all simple subsets of one irreducible, using the root
coordinates to record the normal lines of the hyperplanes containing the flat.
The span of a set of simple roots contains exactly the roots
supported there. Distinct flats have distinct sets of lines
because the flat is their common perpendicular. Reflecting
these sets in the simple generators and continuing to closure
therefore computes the \(N(D,U)\). All arithmetic takes place
in integers or in \(\mathbb Z[\phi]\), with
\(\phi^2=\phi+1\). The order for an exceptional type is checked
from one root orbit and the stabilizer of a dominant root.
The low classical ranks are checked by both calculations.

For the unbounded dihedral label \(m\) the polynomial is
\(1+z+z^2/(2m)\). One may retain five separately and
represent any \(m\ge6\) by the convex combination of six
and the coefficient limit at infinity with weights \(6/m\)
and \(1-6/m\). Such a dihedral is an isolated component
whenever it occurs in a spherical diagram. Use the same
choice throughout the incidences of that bond, and independent
splits on distinct bonds. Each polynomial is affine in each
individual reciprocal label, so this split is exact for the
ordinary rows. It does not replace a geometric angle in
another family. In particular it asserts no parallel walls.

The [check](../../scripts/check_compact_angular_curvature.py)
uses every nonempty face of the measured eight-dimensional
chamber. It compares both evaluations of (4), the deletion
counts and the odd and even tests, including the indicated
refinements. These are proposed constraints. They require
independent geometric review before use in any new bound.
