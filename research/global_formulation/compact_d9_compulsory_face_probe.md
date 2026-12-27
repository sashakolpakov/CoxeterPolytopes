# A compulsory polygon in the two-face at a \(D_9\) diameter endpoint

Fix a diameter endpoint \(p\) of type \(D_9\) in the compact dimension-nine model. Number its old walls from the long tip starting at one. Write \(t_i=\tanh L_i\) for the lengths of the edges that release wall \(i\). The first closing wall is pure, \(t=t_1\) satisfies \(1/2<t^2\le 79/128\), and \(t_1t_2\ge 1/\sqrt2\). The strict lower bound follows because \(t_2<1\). These are the marked endpoint reductions inherited by this test. The argument makes no assumption on the number of facets. [First two opening times](compact_d9_opening_rows.md)

Use the Lorentz convention \(p^2=-1\). Take orthonormal tangent vectors \(e_1,e_2\) so that the first two outgoing unit tangents are \(e_1,(e_1+e_2)/\sqrt2\). The outward old first normal is \(n_1=(-e_1+e_2)/\sqrt2\). In the Klein chart centered at \(p\), the point with coordinates \((x,y)\) represents the future unit vector proportional to \(p+x e_1+y e_2\). Retaining walls \(3,\ldots,9\) defines the two-face.

## Four points that every chamber contains

The first two points are \(p\), with coordinates \((0,0)\), and its first neighbor \(Y=(p+t e_1)/s\), with coordinates \((t,0)\), where \(s=\sqrt{1-t^2}\). The pure closing wall at \(Y\) has outward normal \(w=(t p+e_1)/s\). Eight independent walls through \(Y\), namely \(w,n_3,\ldots,n_9\), are perpendicular to the plane spanned by \(Y,e_2\). Their Gram matrix \(G\) is positive definite. Project \(n_1\) perpendicular to their span. With \(m_k\) these eight outward normals and \(b_k=-n_1\cdot m_k\ge0\), the projection is
\[
 N=n_1+\sum_k(G^{-1}b)_k m_k
 =\frac{t}{s\sqrt2}Y+\frac{1}{\sqrt2}e_2 .
\]
Here \(G^{-1}\) is entrywise nonnegative. The inequality \(t^2>1/2\) makes \(N\) future timelike. It pairs to zero with the eight retained normals and pairs to \(N^2<0\) with \(n_1\). For every other chamber wall each summand in the first expression for \(N\) has nonpositive pairing. Thus its unit normalization lies in the chamber and has Klein coordinates \((t,(1-t^2)/t)\). This check includes an arbitrary additional wall. [Projection lemma](compact_second_edge_floors.md#the-length-floor-imposed-by-a-wall-outside-the-edge)

The point at edge parameter \(1/(\sqrt2\,t)\) on the second ray also lies in the chamber, because \(t_2\) is at least this large. Its coordinates are \((1/(2t),1/(2t))\). Klein convexity now gives the entire hull of these four points. Its inequalities are
\[
                  0\le y\le x,\qquad x\le t,\qquad x+y\le 1/t .
\]
Consequently the polygon with \(x\le 1/\sqrt2\) and \(x+y\le\sqrt{128/79}\), keeping \(0\le y\le x\), is contained in every such two-face.

## A rational probe in the original two-frame coordinates

Set \(a=35/100\), \(b=28/100\), \(D=2(a^2+b^2)\). The Poincaré ball coordinates \(\sqrt2(a,b)\) give Klein coordinates \(2\sqrt2(a,b)/(1+D)\). The two cutoffs follow by squaring and checking \(16a^2\le(1+D)^2\) and \(8(a+b)^2(79/128)\le(1+D)^2\). Let \(C\) denote the inverse \(D_9\) unit Gram matrix, now indexed from zero, and let \(n_j\) use that same array numbering. The hyperboloid representative is \(P=cp-\sum_j v_j n_j\) with
\[
 c=\frac{1+D}{1-D},\qquad
 v_j=\frac{2\big((a+b)C_{0j}-2b\,\mathbf1_{j=0}\big)}{1-D}.
\]
Indeed \(e_1=-\sum_j C_{0j}n_j/\sqrt2\), and \(e_2=e_1+\sqrt2\,n_0\). The Lorentz representative has square \(-1\). All the displayed coefficients are rational.

At each marked \(D_9\) end, this gives a point in the same actual chamber. Every remote outward wall contains that point on its inward side. Its distance to the far endpoint, and to every retained probe in the other frame, is at most the diameter \(\Delta\). Thus the normalized distance \(K=-\operatorname{sech}(\Delta)P\cdot P'\) lies in \([\operatorname{sech}\Delta,1]\). Bilinearity expresses these bounds in the original two-endpoint observations, including their cross-wall products. Each resulting affine factor \(L\) is nonnegative pointwise. Its product with any other certified nonnegative factor has nonnegative expectation, and the shell identity \(r^2+f^\top Cf=1\) gives
\[
   (\mathbb E L)^2\ge(\mathbb E Lr)^2+
              (\mathbb E Lf)^\top C(\mathbb E Lf).
\]
The scalar inequality also holds for a zero-mass cell. The two-ended pricing script evaluates the occupied \(D_9,D_9\) cell of the saved point. The same mixed probe is available on the \(D_9\) side of a mixed cell, and the unprobed \(E_8+A_1\) cell retains its parent constraints. [Original two-frame pairing](compact_diameter_pair.md) · [Previously tested one-edge probes](compact_diameter_probe_hodge.md)

## Conditional inequalities on the wall partitions

Let \(q=t^2\), \(f_i=-r q_{\rm far}\cdot n_i\), \(r=\operatorname{sech}\Delta\), \(X_1=(Cf)_0/\sqrt2\), and \(X_2=(Cf)_1/2\). The normalized tangent direction \(h=r q_{\rm far}-p\) has \(h\cdot e_1=X_1\) and \(h\cdot e_2=X_1-\sqrt2 f_0\). For any compulsory Klein point \(\xi\), comparison with the far end gives \(h\cdot\xi\ge1-\sqrt{1-\|\xi\|^2}\). At \(\xi=(t,(1-t^2)/t)\), multiplying by \(t\) yields
\[
 X_1-\sqrt2(1-q)f_0\ \ge\ \sqrt q-\sqrt{(1-q)(2q-1)}.
\]
The right side decreases on \(1/2<q\le79/128\). Its derivative has this sign because \(3-4q>0\) and \(q(3-4q)^2>(1-q)(2q-1)\). With \(\beta=79/128\) the simple check \((3-4\beta)^2/2>(2\beta-1)/2\) suffices. Any upper bound \(B\le\beta\) on \(q\) therefore gives a linear inequality by substituting \(B\) on both sides, since \(f_0\ge0\).

Every wall-mask class can use \(B=\beta\). A finite second opening additionally has \(q=1-y_1^2/2\), \(19/20<y_1<99/100\), so \(B=439/800\) is valid. On the mask where one wall closes axes two and three, \(q=1/2+1/[2(8\gamma^2+8\gamma+1)]\), with \(7/10<\gamma<81/100\), giving a tighter interval. Applying these implications to the actual indicator of a wall class \(g\) only requires its existing mass and conditional first moments. Half-edge distance comparisons bound \(X_1,X_2\) below by the corresponding half-angle tangent, and the first pure closing wall bounds \(X_1\le t\). [Finite shared mask](compact_d9_shared_opening_atoms.md)

For the additional moment checks, an interval \(l_g\le Y\le u_g\) holds pointwise on its class. Four products of interval-endpoint differences give lower and upper bounds on \(\mathbb E[\mathbf1_g YZ]\) from its conditional first moments. Sum the tightest lower and upper bounds over the complete partition for each released axis and compare to \(\mathbb E[YZ]\) from the parent. Applying the upper bounds to each \(f_i f_j\) also bounds the conditional energy, since every \(C_{ij}\) is nonnegative. Its lower bound is at least both \((120/121)m_g\) and \(m_g-\mathbb E[\mathbf1_{D_9}r^2]\). Here \(r\le1/11\) and \(m_g\) is the class mass. For the radial first moment the triangle inequality gives \(\sum_i\sqrt{C_{ii}}f_i\ge\sqrt{1-r^2}\). The checker encloses radicals outwards at denominator \(10^{10}\).

## Exact pricing in dimension nine

The same original-coordinate point with \(D_9,D_9\) mass one passes both checks. Across 27 positive wall groups, all 2,421 tested conditional and partition inequalities have nonnegative slack. At both ends, the compulsory mixed probe adds 30 nonnegative factors. All 6,135 tested products and 60 weighted Lorentz inequalities have nonnegative slack. These rows preserve this witness of feasibility for the fixed-nine relaxation. [Partition result](../../results/compact_d9_second_step_partition_20261226.json) · [Partition execution](../../results/compact_d9_second_step_partition_run_20261226.json) · [Two-ended result](../../results/compact_d9_compulsory_face_probe_20261226.json) · [Two-ended execution](../../results/compact_d9_compulsory_face_probe_run_20261226.json)

Run these commands sequentially from the repository root with the scientific Python environment. Each script accepts an optional absolute point path. The default is the original-coordinate point in the radial sphere model's sphere-supported recovery. The output and execution paths must be fresh. Each receipt records its input and checker hashes. [Wall-partition checker](../../scripts/check_compact_d9_second_step_partition.py) · [Two-ended checker](../../scripts/check_compact_d9_compulsory_face_probe.py)

~~~sh
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py --parent-lock \
  --ledger results/d9_partition_replay_run.json -- \
  scripts/check_compact_d9_second_step_partition.py --out results/d9_partition_replay.json

python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py --parent-lock \
  --ledger results/d9_face_probe_replay_run.json -- \
  scripts/check_compact_d9_compulsory_face_probe.py --out results/d9_face_probe_replay.json
~~~
