# Simultaneous local determinants on fifteen facets in dimension nine

Suppose a compact nine-dimensional chamber has fifteen facets. Use the
research [fifteen-facet incidence bounds](compact_angular_fifteen.md).
There are two to five dotted pairs, each wall has at most two dotted
neighbors, and if there are five pairs then at least two walls have
two dotted neighbors. These geometric inputs are pending independent
review. Every actual graph in this scope is a union of paths, cycles,
and isolated vertices. Enumerating these component sizes allows every
assignment of finite Coxeter labels and ultraparallel distances.

Felikson and Tumarkin count the vertices outside an elliptic vertex
diagram that are joined to it only by ordinary edges. In their
few-dotted-pair class this produces an eleven-wall set in dimension
nine with no dotted edges. At fifteen facets their hypothesis is at
most four dotted edges. Here we count *all* eleven-wall sets without
requiring a chosen vertex, and also cover the fifth dotted edge using
the degree restrictions above. [Essential hyperbolic Coxeter polytopes,
Lemmas 3.6–3.7 and Remark 5.4](https://arxiv.org/pdf/0906.4111#page=12)

Each such set yields a vanishing principal Gram determinant with only
ordinary Coxeter entries. In addition, for each dotted pair \(e=(i,j)\)
take every eleven-wall set containing exactly that dotted pair. Using
its other nine walls \(R\), define

\[
 p_{R,e}(t)=\det G_{Rij}\big|_{g_{ij}=g_{ji}=-t}
           =a_R t^2+b_R t+c_R.
\]

The degree bound follows from multilinearity, and \(a_R=-\det G_R\).
All coefficients depend only on ordinary angles in this window. All
rows for the same physical pair must vanish at the *same* \(t>1\).
Equivalently the matrix with rows \((a_R,b_R,c_R)\) annihilates
\((t^2,t,1)\). Its three-row minors vanish even at singular \(G_R\).
If \(a_U b_R-a_R b_U\ne0\), the two rows fix the distance weight as
\((a_Rc_U-a_Uc_R)/(a_U b_R-a_R b_U)\). Identically zero or proportional
rows are possible. Counts of labelled minors measure constraints to
impose and do not establish their algebraic independence.

For a spherical \(R\), let \(C=G_R^{-1}\) and let \(u,v\) be the
nonnegative contact columns of the two exterior walls on \(R\).
The orthogonal complement of the vertex normals is a timelike line.
The two projected outward normals point in the same time direction
because their products with the vertex are both negative. With unit
normals the local determinant hence selects the signed root

\[
   t=\sqrt{(u^{\mathsf T}Cu-1)(v^{\mathsf T}Cv-1)}
          -u^{\mathsf T}Cv>1 .
\]

Every actual fifteen-facet chamber in the stated scope maps to these
relations by using its physical Gram entries and its dotted graph. The
[checker](../../scripts/check_compact_fifteen_determinants.py) counts
the windows on every permitted graph shape. On the two complete compact
fixtures it checks the single-distance identities in their stored
positive wall scalings, including the quadratic coefficients, common
roots and the timelike sign at every participating vertex basis. This
is a rank and incidence constraint on labelled chambers. Turning the
polynomials into SDP rows requires products from the same observation.
