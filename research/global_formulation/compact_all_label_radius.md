# Transverse radius for every numbering of a marked D₆ + 3A₁

Let a compact hyperbolic Coxeter nine-polytope supply the original ordered diameter data and transverse maximizing vertex. Write \(r=1/\cosh d(p,q)\), \(u=r^2\), \(R=d(v,pq)\), \(a=-r p\cdot v\), \(b=-r q\cdot v\) and \(W=(1-u)\sinh^2R\). Here \(pq\) denotes the complete line. The foot lies on the closed diameter segment. Indeed the law of cosines at each endpoint and the diameter inequality put both angles there at most \(\pi/2\). Thus the foot belongs to the chamber. These formulas imply
\[
 \tanh^2R=\frac{W}{W+1-u},\qquad
 rW=2ab-r(a^2+b^2+1-u)\le 2.
\]
The last inequality uses \(a,b\le1\) and \(r>0\). The [radius theorem](compact_d6_singleton_radius.md) gives \(\sinh^2R<589\) whenever the nine marked walls have spherical diagram \(D_6+3A_1\). The proof uses every edge of this marked vertex and requires no allocation of endpoint energy among its components.

For a numbered diagram let \(E\) be its five unordered bonds. Within the marked spherical diagram, \(C_{ij}=-G_{ij}\) belongs to \(\{0,1/2,\cos(\pi/4),\ldots\}\). Every hypothetical chamber satisfies
\[
 589r(1-u)-rW+200\sum_{i<j}
 \big(C_{ij}-\tfrac12\mathbf1_{ij\in E}\big)^2\ge0
\]
for each such \(E\). On an exact match the strict radius bound gives the inequality. If the Gram data differ, some magnitude differs from its target by at least \(1/10\), so the penalty pays for \(rW\le2\). Integrate in each original endpoint cell. Under endpoint exchange the bond coordinates and \(r,u,W\) are unchanged.

## Exact projection of the auxiliary variables

In one cell write \(m\) for its unnormalized moment functional. Define
\[
 Z=589 m(r-ru)-m(rW)+200\sum_{i<j}m(C_{ij}^2)+250m(1).
\]
The five squared target magnitudes sum to \(5/4\). Expanding the row for \(E\) gives \(Z\ge200\sum_{ij\in E}m(C_{ij})\).

Let \(d\) be the trivalent node and \(A\) the unordered three nodes in its long arm. For each ordering \(c,b,a\) of \(A\), the long arm runs along \(d,c,b,a\). The two short tips \(e,f\) may be any pair of the five remaining nodes. In each of the \(9\binom83=504\) groups introduce a scalar \(H\) with the six lower bounds \(H\ge200m(C_{dc}+C_{cb}+C_{ba})\) and ten upper bounds \(Z\ge H+200m(C_{de}+C_{df})\). Choosing \(H\) to be the maximum of its six lower bounds lifts every set of moments satisfying the sixty individual rows in the group. Conversely, adding each lower and upper inequality recovers the literal row. This proves exact projection, including for mixtures and zero-mass cells. The new coordinates are affine totals and maxima of linear functionals on the cell moments. They are auxiliary optimization variables.

The unique trivalent node and long arm distinguish the \(9\binom83\cdot6\binom52=30240\) labelled diagrams. All three original endpoint cells yield 90,720 literal inequalities, encoded by 24,192 scalar cones, 3 affine equations and 1,515 additional real variables. The parent model may distinguish arbitrary wall labels. Every numbering is tested without imposing symmetry. Each literal row averages its own off-pattern penalties, so a random marked Gram can have weaker separation than a deterministic marked Gram.

## Controls

The registration verifies the labelled catalogue by a second enumeration of injections of a fixed six-node diagram into nine slots. It also checks the squared Lorentz projection identity and the location of the geodesic foot directly on all 41 vertices of the compact eight-dimensional Bugaenko example, using its stored diameter. This exercises the projection arithmetic. The rank-nine inequality uses the rank-nine wall and energy estimates.

The stored parent point has deterministic marked diagram and \(r=1/10000,\ a=b=(1+r)/2\). Its matching labelled row has exact slack
\[
 (1-r^2)\left(589r-\frac{1-r}{2}\right)<0.
\]
The separating row is recovered from an actual path/branch pair. Hence no choice of the new auxiliary coordinates lifts that particular point. Replacing the distances gives a separate rational candidate whose feasibility must be checked against every original equality and cone of the frozen child.
