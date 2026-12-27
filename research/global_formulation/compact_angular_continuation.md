# Following a group across every direction of another group

Fix a vertex of a compact chamber. Let \(h,w\) be two distinct
entering walls, each acquired on at least two edges. Use
[the group records](compact_angular_shared.md) when all required
contacts lie in the recorded field, together with the
[affine test](compact_angular_affine.md). The two groups have
disjoint sets of marks. Their squared wall heights are
\(g_h,g_w\). The shared-component comparison gives a set of
possible labels between \(h,w\), including disjointness. One
label must work for the entire comparison below.

Take any mark \(j\) of \(w\). Release it and reach \(q\) on
\(w\). Write \(u=\tanh^2 L_j\). This value and the direct
label on \(j,w\) are known from the record of \(w\).
This record also determines the rooted component of \(j\)
at the original vertex. The rooted component of \(w\) at
\(q\) is recovered by deleting \(j\) and keeping all the
resulting components touched by \(w\), with their contacts.
Each has only one contact. These are exactly the branches
at the root. Unrelated components are immaterial.

Take every [section observation](compact_angular_section.md)
of \(h\) at an unmarked direction. If its leg is positive
the recorded root must equal the rooted component of \(j\).
If the leg is zero allow any direction outside the recorded
components. Put \(d,e\) for the two squared leg tangents.
For each candidate require
\[
   d\le u,\qquad
   u=\left(\frac{\sqrt d+\sqrt e}{1+\sqrt{de}}\right)^2 .
\]

## The two possibilities at the other end

If at least two directions at \(q\) acquire \(h\), this
group must have a recorded observation with the same base.
This uses the propagation of the field condition in the
section argument. When \(d,e,u\) belong to the field, so
does \(\sqrt{de}\), since
\[
              2(1-u)\sqrt{de}=u(1+de)-d-e .
\]
Consequently equality of the squared speeds can be checked
in the field. When the second leg is positive also match
the rooted component of \(w\) at \(q\). When it vanishes
the entire component of \(w\) must fit outside the rank
of the shared base. Use the [two-positive-leg test](compact_angular_alignment.md)
or the [zero-leg test](compact_angular_prisms.md) with the
known crossing label and size of the group of \(w\).
The direct label of \(h,w\) is now known from the receiving
record. So is an allowed number of marks in common on these
two observations. In the zero case the smaller class gives
all common marks because the zero leg gives the whole class.

If zero or one direction at \(q\) acquires \(h\), use the
[escape bound](compact_angular_legs.md) \(e\ge e_0\).
To compare \(u\) with the corresponding speed at \(e_0\),
take the sign of
\[
                u(1+d e_0)-d-e_0-2(1-u)\sqrt{d e_0}.
\]
At most one mark can be shared. A disjoint pair \(h,w\)
cannot have any mark of \(h\) at \(q\), since releasing \(w\)
returns to the original vertex and every other direction keeps
\(w\). In that case the second leg must be at least the
largest \(s_{hi}\) for \(i\ne h\) in the section, by the
comparison for distinct classes on that side.

There is an additional lower bound at this step. Write
\(b\) for the inverse Gram diagonal at \(w\) at the new
endpoint. The contact of \(w\) with \(h\) after clearing the
common supporting walls is at least \(\mu=-n_h\cdot n_w\).
Its square is \(D_q/b\) in the projection comparison.
The first leg gives \(G=g_h(1-d)\), while
\(D_q=g_h(\sqrt u-\sqrt d)^2/(1-u)\) by subtraction
of the two lengths. Since \(g_w=u/(b(1-u))\), necessarily
\[
          g_hg_w(1-\sqrt{d/u})^2 \ge \mu^2.
\]
In the disjoint case require the left side strictly above
one. This is a sign test in at most one quadratic extension.

## A common integer

Perform these tests at every marked \(j\), then interchange
the two groups. For this \(j\) the number of shared marks is
the number of quadrilaterals at the original vertex using \(j\)
and an \(h\)-mark. Indeed a quadrilateral occurs exactly when
releasing that other mark at \(q\) acquires \(h\). Thus the
sum of the common mark counts on the first list must equal
their sum on the second list. Impose this with a single label
between the entering walls. Check the sets of possible sums by
addition, retaining all choices. Any disagreement of the two
totals excludes the simultaneous occurrence of these records.

The [control](../../scripts/check_compact_angular_continuation.py)
checks the actual transverse exchanges and receiving groups in the
known eight-dimensional chamber, including the label and common
count. In dimensions nine and ten the calculation tests the
families with at least three marks and with \(g\le1\).
Other groups retain their original scope. Neither a surviving
pair nor the numerical frequency of the exclusions establishes
a dimension bound.

## Repeat the test at the next vertex

The reverse of the edge releasing \(j\) belongs to the
same simplex as the original edge. Among the
[complete simplex records](compact_angular_completion.md)
keep all reversed observations having the same direct label
and speed, and the rooted components interchanged. Require
all deletions of that simplex to pass the one-wall tests.
If the simplex is recorded at one of its vertices it is
recorded at all of them, since the scope is determined by
the common projected matrix.

For a required return of the first group, that return and
the reversed observation must be compatible at \(q\). Their
two entering walls are \(h,j\), whose label is known from
the first observation. It is two when the erased direction
is in an untouched component. Require this particular label
in the compatibility test. If the two records at \(q\)
belong to the domain in use, require the label to have
survived the preceding pass too. Start with the full pair
domain, including repetition when possible. Successive
passes retain every realized pair by induction, using the
same neighbor of the actual vertex as a witness. Outside
that domain use only the shared-component check. At most
the initial number of label choices can be deleted before
stabilization. This argument uses no finite cap on the
number of vertices in the chamber.
