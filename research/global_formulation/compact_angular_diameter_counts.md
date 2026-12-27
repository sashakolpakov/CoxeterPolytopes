# Can ordinary counts alone limit the number of eligible edges?

The [diagnostic](../../scripts/probe_compact_diameter_counts.py)
uses the existing registered angular model in dimensions nine and ten.
All geometric inputs, equations and variables are unchanged. Write
\(U=S_0\) for the chamber count and \(V=S_n\) for the vertex count in
the [common units](compact_angular_counts.md).
Let \(C\) count edges whose retaining diagram consists of one component
of type \(B_8,D_8,E_8\) in nine or \(D_9\) in ten. In terms of the
[face marginals](compact_angular_links.md) this is just the sum of
the corresponding single-component counts at rank \(n-1\).
The question addressed by this test is whether the selected prices
can exclude \(C\ge 2U>0\). This choice of target imposes no geometric
condition on the model.

## Testing a choice of multipliers

Use the same count prefixes as the original count-price search.
Optionally include the higher face moments and rank-partition counts.
Keep homogeneous inequalities supported on these columns, also
allowing a coefficient outside the list if it is negative. Keep
equations on these columns and all 26 feature equations, with free
multipliers. Include the original nonnegativity rows on every used
variable. Other multipliers are set to zero. This gives a necessary
test on every actual chamber. The chamber count and edge count scale
together. On any actual lift \(V>0\), so we can use \(V\le1\) to set
the scale of a test point in the homogeneous comparisons.

First maximize \(C\) on this selection at \(U=0\). This asks about
directions of the selected cone and is never an assumption on a
chamber. Separately maximize \(U\) on the same selection without
that equation. If the two exact points are \(r,x\) respectively,
with \(C(r)>0,\ U(x)>0\), put
\[
        a=2U(x)/C(r),\qquad y=(x+a r)/(1+a).
\]
Then \(C(y)\ge2U(y)>0\) and \(V(y)\le1\).
Thus no certificate using just these prices and this endpoint count
can exclude all chambers. This requires only rational feasible
points on the selection, even if the objectives have not been
optimized.

Reopen the original unscaled model and evaluate each saved rational
point on every row, setting all unused variables to zero. Report all
failure counts. A failure on a selected row invalidates the test.
Failures outside the selection may be repairable by extending the
point. A passing selection gives no full primal or geometric claim.
