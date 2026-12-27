# Wall heights and surviving openings at a marked compact nine-dimensional vertex

Take a compact hyperbolic Coxeter nine-polytope and choose the same strict
centre, farthest vertex, normalized functional and opposite walls as in the
[finite-radius lift](compact_nine_strict.md). The [completed energy
comparison](../../results/compact_energy9single18_20261225.json) reduces
this marked vertex to a single \(D_9\) or a single \(E_8+A_1\).
The [first-opening calculation](../../scripts/check_compact_first_openings.py)
checks the actual ranges covered, including equality at every interval
boundary. In particular it imposes no unconditional bound on the
singleton edge length in the second frame. All original inequalities and
the 26 feature equations are retained.

The [marked-facet comparison](compact_walls/marked_ridges.md) gives a
common upper bound \(h=21/50\) on the value \(F(w)\) at every unit wall in
dimension nine. This uses the [completed marked
coverage](../../results/compact_mr9h420v7_data_20261225.json).
On the old walls let \(f_i=F(n_i)\), and let the opposite of edge \(i\)
have norm \(v_i\) in the parent's axial normalization. The value on that
opposite before division by its norm is \(T_i-X_i-z_i\), where \(z_i\)
is the centre's product with the transverse part. Thus
\[
   h v_i\ge T_i-X_i-z_i,\qquad
   f_i(h-f_j)\ge0,\qquad (h-f_i)(h-f_j)\ge0.
\]
The same bound on each old height holds conditionally on every opposite
group in each complete edge partition. Multiplying by that group's
indicator gives linear constraints on its existing first moments. The
eight-dimensional regression measures heights against every original wall
using the example's own bound of one.

The frame mass equals each of its unique component occupations. Its edge
times agree with the component times under the parent's explicit change
of numbering. In the singleton case its dual direction is the old unit
normal itself. The [singleton edge proof](compact_small_side.md#a-singleton-beside-rank-eight-or-nine)
gives an opposite perpendicular to the entire other component. In its
axial normalization the transverse vector vanishes. The norm of the wall is
\(\operatorname{sech} L=1-2Y\), and the edge endpoint is the perpendicular
foot, so \(Z=T\). The regression compares the distance to each such wall
and the vertex-to-vertex edge length independently in the stored example.

For the \(D_9\) identities use the [first and second edge calculations](compact_d9_opening_rows.md).
For both frames use the [projected five-dimensional energy floors](compact_nine_sectional.md).
All equations are evaluated at this one marked vertex and summed against the
same occupation measure. The certificate checker can therefore test the entire
original model over rational arithmetic. The geometric and historical
source inputs still require independent review.
