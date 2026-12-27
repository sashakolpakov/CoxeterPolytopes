# Which edges can leave a face with a specified component?

Take a compact hyperbolic Coxeter chamber in dimension nine or ten.
Use dimension eight for control. Use the same incenter, scale,
original normals and all 26 free feature coefficients as in the
[rank pair lift](compact_angular_rank_pairs.md). The
[inequalities](compact_angular_outside_prices.py) require no new
variables. Every component and every meeting label is allowed,
with the same dihedral pool starting at five.

## Joint lift

Use a single observation of the chamber on the registered rank
model. Keep all its variables, equations and inequalities. Each
new comparison uses the same vertices, edges and faces of this
observation. The following arguments specify all additional rows.

* Along an edge track the outside occurrence below, the
  [branches left at either end](compact_angular_branch_prices.md)
  and the [energy on those branches](compact_angular_retained_energy.md).
* On adjoining edges compare [a singleton and another direction](compact_angular_native_mixed.md)
  or [two singleton starts](compact_angular_paired_starts.md).
  Both use actual edge lengths and the original walls.
* At vertices use [one inverse squared height](compact_angular_shared_height.md)
  in every component count, with the inradius lower bound of
  the parent. No product of two averaged measurements occurs.
* On faces count [long corners](compact_angular_long_sections.md)
  and [minimal failed exchanges](compact_angular_failures.md)
  with weights constant over each face. Compare volumes by
  [integrating disjoint normal sectors](compact_angular_normal_tubes.md).

The angle weights, face counts, component energies and volumes
all use the common normalization of their parent measurements.
No choice in one comparison restricts the chamber used by
another. The two target dimensions have separate finite rank
schemas. These proposed refinements leave the earlier
[least-counterexample argument](README.md#why-only-two-unrestricted-dimensions-remain)
unchanged. Neither these proofs nor the controls substitute
for independent geometric review.

## Keeping a component fixed

At a vertex choose an occurrence of type \(D\). Follow edges
releasing a node of a **different** component \(T\). All the
walls of \(D\) remain. If \(D=H_4,F_4,E_8\), they are a full
component at the other vertex as well. Indeed no larger connected
spherical diagram can contain any of these three. One can therefore
sum edge bounds inside the face retaining \(D\). The comparison
does not require choosing a new center for that face.

For general \(D\) there are exactly two possibilities. In the first
the marked occurrence stays separate at the opposite vertex. In the
second it is a branch of the opposite component \(U\), joined to the
arriving node. In this case it appears on deleting that node from
\(U\), and it was outside \(T\) at the first end. These alternatives
also apply to a single wall and to each actual dihedral type.

## An edge bound on the two vertex heights

Write \(H,J\) for the heights at the first and second endpoints,
\(X,Y\) for the axial heights there, and \(\ell\) for the edge length.
With \(C=\cosh\ell\) and \(s=C^2-1\), the identities
\[
 H^2-X^2=J^2-Y^2,\qquad H\sqrt{s}=CX+Y
\]
follow by projecting the common center to the edge line. For
\(a,b>0\) and \(0\le\lambda\le a\), suppose we know \(C\ge c\ge1\).
Put
\[
 r=\max\left(0,\frac{\lambda(a+bc^2)-ab(c^2-1)}
                        {a+b+(a-\lambda)(c^2-1)}\right).
\]
Then
\[
              aX^2+bY^2\ \ge\ \lambda H^2-rJ^2 .           \tag{1}
\]
Indeed \(0\le r\le\lambda\) and
\[
 (\lambda-r)(a-r+(b+r)c^2)
       \le (a-r)(b+r)(c^2-1).
\]
The same inequality holds with \(C\) in place of \(c\) since
the right side grows at least as fast. Apply weighted Cauchy to
\(CX+Y\) with coefficients \(a-r,b+r\), then use the first
identity. If \(a=r\), then \(\lambda=r\) and the result is
immediate. The free threshold with \(r=0\) is
\(p(c)=ab(c^2-1)/(a+bc^2)\). We round \(p\) down and \(r\) up
on a rational grid of step \(10^{-7}\), checking the latter
inequality exactly.

## Summing without a table of marked edges

Fix the rank partition \(L\), the released type \(T\) and the mark
\(D\) outside it. Use every orbit of slots \(i\) of \(T\). In the
[edge comparison](compact_angular_rank_exchange.md), \(R\) gives
the ranks on the edge, \(t,u\) give the two rooted components,
\(A,B\) are their branch multisets after deletion, and \(S\)
consists of the actual shared branches. Distinct equal branches
are counted with multiplicity. The comparison gives a lower bound
\(c\) for every possible channel, including all disjoint distances.
Use the smallest bound when several label classes are possible.

* A mark outside both components must fit into the unused ranks
  of \(R\) after paying for \(A+B-S\). At the opposite slot of
  \(U\) with partition \(L'\), the sum of \(J^2\) available to
  these marks is at most the ordered pair mass \(P_{L',U,D}\).
* An absorbed mark has at most \(k=m_D(B-S)\) choices. Use
  the mass \(M_{L',U}\) of all occurrences of \(U\), charging at
  most \(kr\) per unit. The branches shared with \(T\) cannot
  be marked this way.

The opposite partition is recovered by replacing the ranks of
\(B\) in \(R\) by the rank of \(U\). In either case a fixed
oriented reverse slot specifies one actual edge. For that slot
take the maximum required charge over the possible source records
in the same case. Multiply by the size of the opposite orbit.
The two cases may both occur on different copies of the same
type, so we add their allowances. Labels of symmetric nodes are
immaterial since each bound holds before averaging.

For each source slot select \(\lambda_i\) using only its possible
channels. The choices below simply keep the family finite.
Take \((a,b)=(1,1),(1,4),(4,1)\), and for each of
\(q=0,1/8,1/4,1/2,3/4\) start at \(aq\). Raise this to at
least the minimum of the rounded \(p(c)\) over possible channels.
Cap it by the minimum over unchanged marks with the very same
rooted component at the opposite slot, or by \(a\) if none.
Each choice is in \([0,a]\).

Finally sum (1) over slots and all ordered pairs of occurrences
at the source. The left side is exactly \(aF_{L,T,D}+bB_{L,T,D}\)
in the pair notation. Its demand is
\((\sum_i\lambda_i)P_{L,T,D}\), minus the allowances above.
Keep distinct rows with a positive net demand on the source mass.
All retained rows hold without restrictions on the total number
of facets, choice of outside types or realizability of the other
candidate channels.

The control measures the ordered pairs and both axial contributions
on the 41 vertices of the compact eight-dimensional chamber and
evaluates every generated row for that dimension. This finite test
does not establish the geometric claims or an exclusion.
