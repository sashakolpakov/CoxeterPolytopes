# A common-line bound for \(B_6+3A_1\) and \(E_6+3A_1\) in dimension nine

Let \(v\) maximize distance from a diameter line of a compact Coxeter nine-polytope, with spherical link \(B_6+3A_1\) or \(E_6+3A_1\). Set \(F\) equal to the half-sum of the unit ideal endpoint directions in the Klein chart about \(v\), \(b=|F|^2\), and \(u=F/b\). The perpendicular foot between the finite diameter endpoints is represented by \(v+F\) up to normalization. For each feasible Klein displacement \(y\), orthogonal projection off \(F\) gives the angular comparison \(2u\cdot y\ge |y|^2+(u\cdot y)^2\). In the inward convention a closing normal \(hv+z\) gives \(u\cdot z\le h/b\). These statements hold pointwise for this one vector. [Foot and virtual-vector proof](compact_close_line_d6.md) [Sign convention and projection review](compact_close_line_energy_review.md)

## Uniform height gap on both types

Write \(\delta=1/b-1\). Suppose \(\delta\le1/90\). Every true edge has \(t=\tanh L\ge21/100\) at a four-component vertex. If the same owner closed two directions in different components, project its normal off all the other old walls. Its projected halfspace contains the true foot. The two edge comparisons then give
\[
 1+\delta\ \ge\frac{u\cdot d_i}{t_i}+\frac{u\cdot d_j}{t_j}
 \ \ge\frac{2}{1+\sqrt{1-(21/100)^2}}>1+1/90 .
\]
Thus distinct components have distinct owners. [Edge floor](compact_short_edge_collar.md#four-spherical-components-at-a-transverse-maximum) [Original projection](compact_projection.md)

For any owner, let \(K\) be its squared spatial norm in its native component and \(Q\) its squared norm on the remaining components. Spherical replacement gives \(Q<1\), and normalization gives \(K+Q=1+h^2\). The case \(K=1\) produces an actual feasible null ray by projecting off the native component. If \(K<1\), both parts have squared norm below one. Write the total instead as \(N+\sum_{i=1}^3 c_i^2\), with \(N\) on the rank-six space and \(c_i\) the three singleton contacts. Then \(N<1\) and \(c_i^2<1\) for every \(i\).

The old inverse Gram \(C\) has diagonal multiset \(\{2,4,6,6,8,10\}\) for \(B_6\) and \(\{8/3,8/3,4,20/3,20/3,12\}\) for \(E_6\). A nonzero bond has magnitude at least \(1/2\). Two contacts already cost at least one by nonnegativity of \(C\), and an order-four or stronger bond costs at least one on its own. Thus \(N\in\{0,1/2\}\) for \(B_6\) and \(N\in\{0,2/3\}\) for \(E_6\). Each \(c_i^2\) belongs to
\[
 \left\{0,\tfrac14,\tfrac12,\tfrac{3+\sqrt5}{8},\tfrac34\right\}
 \ \cup\ [\cos^2(\pi/7),1) .
\]
The lower endpoint of the interval exceeds \(4/5\). Each of the \(2\cdot6^3\) interval sums per type is either at most one or strictly above \(21/20\), as the checker verifies with rational enclosures. Thus \(h^2>1/20\) for any hypothetical \(K<1\), including singleton-native owners. The two projected points of squared radii \(h^2/K\) and \(h^2/Q\) must both obey the virtual comparison. Summing gives \(u\cdot z\ge h(1+h^2/4)>h(1+1/80)>h/b\), a contradiction. Hence \(K>1\) for every owner.

## Repricing the rank-six component with its actual Coxeter labels

For native \(K>1\), the projection onto the other components gives
\[
 u\cdot z_{\mathrm{native}}\le\sqrt{K-1}+\delta h .
\]
The checker applies this bound to the complete existing native catalogue, keeping its outward interval bounds and squared-energy budget \(0.70\). The simply-laced exclusion requires **both** the old rank-six diagram and its contacts with the additional wall to be simply laced. It applies in \(E_6\). In \(B_6\) a new wall with all simple contacts remains in the search because of the old order-four bond. Old labels also enter each spherical Gram inverse, angular correlation and affine subdiagram test. Noncoincidence of owners in different components, already proved above, supplies the original foreign shadow condition. For possible outside costs the checker retains the original overestimate allowing all finite spherical components of total rank three. The compatibility search and angular energy prices apply without assuming that the total energy of \(u\) is below one. [Enumeration scope and finite tail](compact_projection.md#component-estimates-in-dimensions-nine-and-ten)

The argument giving the three singleton energies a strict sum above \(0.424\) uses the fourth component only through the distinct-owner tests, native \(K>1\), inverse-Gram positivity and the cost of a nonzero retained contact being at least a quarter. All four facts were established above for \(B_6\) and \(E_6\). Its pair comparison, complete three-owner case split and directed-cycle Jensen estimate therefore apply to both types. The checker replays their arithmetic. [Three singleton proof](compact_close_line_singleton_triple.md)

For either type a verified component floor \(L\) yields exclusion of the tested \(b\ge1/(1+\delta)\) whenever \(L+0.424\ge 1+\delta\), because the singleton inequality is strict and \(\lVert u\rVert^2=1/b\). The [worker](../../scripts/check_compact_close_line_rank_six_types.py) tests \(\delta=1/90\), then \(1/589\) if needed. It records the exact margin separately for each diagram and tests every orientation and energy allocation within its stated link type.
