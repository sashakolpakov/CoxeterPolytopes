# Wall products on the faces of one compact chamber

The [weighted face counts](compact_angular_weighted.md) use the same
walk weight on every subface of its support. They sum over all supports
of a given size. We can keep track of **which component contains the
ends of the walk** at each intermediate face. This gives a small
collection of matrices even when the number of walls of the chamber
and its dihedral labels are unbounded.

Work in dimensions nine and ten, with dimension eight for the
control. Use the [all-vertex normalization](compact_angular_model.md)
and the very same interior vector \(z\) on the whole chamber \(P\).
For an original outward unit wall normal \(n_a\) put
\(f_a=-\langle z,n_a\rangle>0\). Write \(\delta=-z^2\),
\(H_p=-\langle z,p\rangle\) at unit vertices, and \(M=\sum_p H_p^2\).
All observations admit the same optional overall scaling as the parent
LP. Only the last comparisons below require the
[choice of an incenter](compact_inradius_moments.md).

## Two marked walls

A nonempty face \(F\) of codimension \(r\) has \(r\) retaining walls.
Its dimension is \(d=n-r\). For each occurrence of a connected type
\(T\) in their spherical diagram, take the column \(f_T\) of the
**original** wall heights in that component. No height is recomputed
after projecting onto \(F\). Choose a labelling by \(T\) and average
over its label-preserving automorphisms. Thus repeated occurrences
count separately, and the average is independent of the labelling.

For an orbit \(O\) of unordered pairs \(\{a,b\}\), allowing \(a=b\),
use the coordinate
\[
 q_{r,T,O}=\frac1M\sum_{\operatorname{codim}F=r}
     \sum_{T\text{ in }F}\ \sum_{\{a,b\}\in O} f_a f_b .
\]
An off-diagonal pair contributes **once**. The averaged matrix
\(Q_{r,T}\) has entry \(q_{r,T,O}/|O|\) at \(a,b\). In particular
it is entrywise nonnegative and positive semidefinite. Use every
irreducible type of rank at most \(r\). As in the angular LP, pool
all dihedral components of label at least five into \(I\). Keep
only their diagonal orbit \(D_r\), the sum of both squared heights
per occurrence divided by \(M\). We will account for their two-wall
walks separately.

At vertices (\(r=n\)) the nonpooled coordinates are sums of the
old wall entries over the component counts \(c\) and the pairs in
the orbit. The pool requires no new vertex products. If its energy
is \(e\) and its two unit dual heights are \(X_0,X_1\), then
\[
       f_0^2+f_1^2=2e-X_0^2-X_1^2,\qquad
       w_{\{0,1\}}=X_0^2+X_1^2-e .
\]
Indeed deleting wall \(i\) leaves the squared height of the other
wall as energy \(e-X_i^2\), by orthogonal projection. Use these
identities on the old energy and axis sums over \(c\).

## Deleting a wall

Let \(E\) send codimension \(r\) to \(r-1\). For a representative
\((T,\{a,b\})\) of a source orbit, count the following deletions.

* Each of the \(r-|T|\) walls outside the component gives the
  same type and orbit.
* For a deletion in \(T\), keep the pair if both endpoints survive
  in a common component. This is equivalent to retaining their
  unique path, which for \(a=b\) is one node. In the surviving
  component count the new type and the orbit of the surviving pair.

The number sent to each target orbit is independent of the
representative. These integers multiply the **orbit sums** directly.
In particular either diagonal of \(I\) has one deletion to the
singleton, and no missing cross entry can reach a retained diagonal.
An internal deletion in a larger component can leave a bond of
label five. Its diagonal contributions enter \(D_{r-1}\) in the
same way. Ignore a distinct pair upon arrival at the pool, since
it can never subsequently enter a recorded orbit.

For example, take the path \(A_3\) on \(1,2,3\). Its end diagonal
orbit stores \(f_1^2+f_3^2\) per occurrence. Deleting the middle
node sends that sum to the singleton diagonal. Deleting the end
opposite each mark sends the same sum to the \(A_2\) diagonal.
In contrast, the middle diagonal \(f_2^2\) goes twice to the
\(A_2\) diagonal, once for each end deleted.

For a fixed target face \(F\), each \(k\)-face \(A\subseteq F\)
retains all walls of \(F\). Endpoints in one target component
therefore belong to one component at \(A\). Their product has
the same value along every deletion order from \(A\) to \(F\).
Conversely all such deletions give actual containing faces by
simplicity. Each incidence occurs \((d-k)!\) times. With \(q\)
stacked over ranks, put
\[
             L_{r,k}=\frac{(E^{d-k}q)_r}{(d-k)!},
                    \qquad 0\le k\le d .
\]
This is precisely the target orbit sum with each face \(F\) weighted
by \(f_k(F)\), its number of \(k\)-faces, including \(f_d(F)=1\).
The endpoint rule works because the target pair is connected. A
rule for endpoints in different target components would also need
to follow components that split.

## Face identities and matrix inequalities

Form \(h_j=\sum_{k=j}^d(-1)^{k-j}\binom{k}{j}L_{r,k}\) and
\(g_j=h_j-h_{j-1}\) for \(1\le j\le\lfloor d/2\rfloor\).
The Dehn–Sommerville equations \(h_j=h_{d-j}\) hold entrywise,
since each incidence has been counted with its target face's
fixed wall product. In fact Euler's relation at every target
already gives the full symmetry. Let \(J\) act by \((-1)^d\)
in dimension \(d\). Then
\[
     e^E Jq=q,\qquad JE=-EJ,\qquad
     J e^{-E/2}q=e^{-E/2}q .
\]
As in the [ordinary parity substitution](compact_angular_partition_projection.md#recovering-the-odd-dimensional-face-populations),
the odd-dimensional entries can be eliminated by
\(q_{\rm odd}=\tanh(E/2)q_{\rm even}\). The series terminates.
Indeed with \(Z_t\) acting by \(t^d\), the full \(h\)-polynomial is
\(e^E Z_{t-1}q\). The identities \(Z_t E=t E Z_t\) and
\(Jq=e^{-E}q\) give \(Z_t e^E Z_{1/t-1}q=e^E Z_{t-1}q\).
All signs and bounds on substituted entries must still be imposed.

Use the general [face-series bounds](compact_angular_face_series.md#linear-conditions-on-the-coefficients)
without the special heavy section improvement. Start with
\(\ell_{d,j}=\mathbf1_{d-j\ge4}\), raise it to at least
\(\lceil d/4\rceil-1\) for \(j=1\), and to two for \(j=2,\ d\ge9\).
These bounds hold on each face by the
[simple face argument](compact_angular_links.md#the-same-count-in-each-face).
For each target consider any of the face statistics
\[
        \Lambda(F)=f_k(F)\quad\text{or}\quad
        \Lambda(F)=g_j(F)-\ell_{d,j} f_d(F).
\]
They are nonnegative. The coordinate vectors are \(L_{r,k}\) or
\(g_j-\ell_{d,j}L_{r,d}\), respectively. Convert each vector back
to a matrix \(Q_{r,T}[\Lambda]\) by dividing by orbit sizes.
For every real column \(v\) the quadratic form is the sum of
\(\Lambda(F)(v^\top f_T)^2/M\), averaged over labellings. Thus
\[
       Q_{r,T}[\Lambda]\succeq0,\qquad
       Q_{r,T}[\Lambda]_{ab}\ge0 .
\]
An LP may take any fixed rational \(v\), for example
\(v=e_a-t e_b\). These linear tests relax the matrix condition.
For \(I\) use just \(D_r[\Lambda]\ge0\). The signs concern the
combined rows even when their formulas in the face counts have
negative coefficients.

## One additional scalar for all labels at least five

At rank \(r\ge2\) put
\[
 B_r=\frac1M\sum_{\operatorname{codim}F=r}
       \sum_{\substack{ab\text{ a retaining bond}\\m_{ab}\ge5}}
                         w_{\{a,b\}} .
\]
This includes the label-five bonds in \(H_3,H_4\) as well as
the isolated components \(I\). In particular the mark persists
when its surrounding component breaks up. The deletion factor
is exactly \(r-2\). Hence at target rank \(r\) its \(f_k\)-weighted
value is \(\binom{n-k-2}{d-k} B_{n-k}\). Use the same Euler,
symmetry and difference rows, or the same parity substitution
with this scalar deletion rule. Write \(B_r[\Lambda]\) for the
result of the same linear combination as for the endpoint entries.

For a bond with cosine \(c\) the two-wall walk weight is
\[
  w_{\{a,b\}}=
        \frac{c^2(f_a^2+f_b^2)+2c f_a f_b}{1-c^2}.
\]
Thus the part \(A_r[\Lambda]\) from \(H_3,H_4\) is determined by
their **target** matrices at \(c=c_0=\cos(\pi/5)\). At the
vertices \(B_n\) is this contribution plus the pooled two-wall
sum computed from the axes above. More generally
\[
  B_r[\Lambda]-A_r[\Lambda]\ \ge\
          \frac{c_0^2}{1-c_0^2}\,D_r[\Lambda] .
\]
The difference counts precisely the isolated dihedral occurrences,
and the bound follows before summation from \(c\ge c_0\).
A rational LP can replace both terms on the right of
\(B_r[\Lambda]\ge A_r[\Lambda]+c_0^2D_r[\Lambda]/(1-c_0^2)\)
by lower enclosures. Apply these to the nonnegative entries after
forming the indicated statistics. For an equality involving
\(A_r[\Lambda]\) retain both lower and upper comparisons.

## Returning to the old walk populations

For each nonpooled \(T\) and support size \(s\), sum the
[walk matrices](compact_angular_walks.md#the-common-weights-on-subfaces)
over connected subsets of \(T\) of size \(s\), omitting the
two-node bonds of label five. Call the resulting matrix \(W_{T,s}\).
It is entrywise nonnegative by the walk expansion. The omission
only affects \(s=2\). In a symmetric matrix pairing
\(\langle W,Q\rangle=\sum_{a,b}W_{ab}Q_{ab}\) the off-diagonal
products occur twice, even though they occur once in the orbit sums.

For the [existing walk count](compact_angular_weighted.md#what-weight-to-use)
\(S_{m,k}=M^{-1}\sum_{|J|=n-m}w_J f_k(P_J)\) take \(s=n-m>0\)
and \(r=n-k\), with \(0\le k\le m\). Then
\[
 \boxed{\displaystyle
     S_{m,k}=\sum_{T\ne I}\langle W_{T,s},Q_{r,T}\rangle
                      +\mathbf1_{s=1}D_r+\mathbf1_{s=2}B_r .}
\]
Here the scalar \(B_r\) is taken as zero for \(r<2\). Indeed a
\(k\)-face contributes exactly the walks supported on its
retaining walls. Each nonempty support is in one component.
All heavy two-node terms of label at least five are supplied once
by \(B_r\), including those inside \(H_3,H_4\). The two isolated
singleton terms are supplied by \(D_r\). For \(m=n\) the empty
support gives the ordinary count \(\delta f_k(P)/M\).

The left side at \(k=0\) is the old vertex mass \(V_m\), at
\(k=1\) it is \(mV_m/2\), and at \(k\ge2\) it uses the existing
face coordinates. These are simultaneous identities for all
dimensions of subfaces. For irrational entries the
[leaf calculation](compact_angular_walks.py) gives rational lower
and upper matrices, which bound the pairing on both sides using
entrywise nonnegativity. No substitution of a representative label
is needed for the unbounded pool.

## Optional incenter floors

With the [incenter lift](compact_inradius_moments.md#using-one-centre-in-the-moment-system)
take \(\rho=1/232\). Let \(N_{r,T}[\Lambda]\) count occurrences
of \(T\) at the target rank with weight \(\delta\Lambda(F)/M\).
These ordinary counts are obtained by summing the
[face series](compact_angular_face_series.md) with the multiplicity
of \(T\) in each target type. Sum the dihedral tags for \(I\).
Every original product satisfies \(f_a f_b\ge\rho\delta\).
Consequently
\[
     q_{r,T,O}[\Lambda]\ge |O|\rho\, N_{r,T}[\Lambda],
              \qquad D_r[\Lambda]\ge 2\rho\, N_{r,I}[\Lambda].
\]
For the isolated bonds the mixed product also gives
\(B_r[\Lambda]-A_r[\Lambda]\ge
 (c_0^2 D_r[\Lambda]+2c_0\rho N_{r,I}[\Lambda])/(1-c_0^2)\).
These floors use the same choice of centre throughout. Without
that choice the endpoint construction and its deletion rules
remain valid on their own.

The construction keeps the parent measurements and all 26 free
feature prices. It gives necessary rows for the stated dimensions.
A local lift check, exact reduction and a verified certificate
are separate from the geometric argument.

## Joint measurement and checks

Use the [incenter model](compact_inradius_moments.md) as parent.
The [implementation](compact_angular_face_moments.py) keeps the
Euler equations and applies the incenter floors at every rank
to the top counts and to each indicated difference of face counts.
To evaluate the ordinary incidence form in a floor, replace
each diagonal product by \(\delta\) before deletion. Each initial
diagonal orbit thus contributes its size times the ordinary count.
Divide by the size of the final diagonal orbit to recover the
occurrence count at the target. No off-diagonal contribution
can turn into a diagonal under restriction.

The LP tests the matrices in the directions \(e_a-t e_b\) at
\(t=1/2,1,2\). For the pooled bond floor it uses \(809/1000\)
as a lower enclosure for \(c_0\). It uses the same centre for
[the capacity bounds](compact_angular_walk_capacity.md), which
split the same walk weights by the ranks outside their component.
Both families keep the original variables and constraints.

On the known chamber one can recover each support weight by
subtracting all proper subset weights from the projected
squared height. The control does this in the exact root field.
It counts incident faces directly for each endpoint orbit and
compares with every form obtained by deletion before testing
the inequalities. This tests the formulas for the example.
The uniform lift rests on the deletion argument.
