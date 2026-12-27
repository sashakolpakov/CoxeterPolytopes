# A weighted Lorentz inequality at the second edge of a diameter frame

Take the same diameter pair and occupation measure as in the [endpoint SDP](compact_diameter_pair.md). At either endpoint of type (D_9) let (n_i) be its original unit normals, (A) their Gram matrix and (C=A^{-1}). Use zero-based index (j=1) for the second position from the long end. Its dual vector (V=sum_i C_{ji}n_i) has square (d=C_{jj}=4). With (u=313/1000), put (c=(1+du^2)/(1-du^2)) and (s=2u/(1-du^2)). The future point (p'=cp-sV) is on the second edge at hyperbolic time (	anh d(p,p')=ssqrt d/c). It lies before the other endpoint because (d s^2/c^2<64/79) whereas the squared time to that endpoint is at least (64/79). This uses the inherited compact nine-dimensional marked-vertex reduction and the [two first-edge time bounds](compact_d9_opening_rows.md). The construction covers every chamber in that scope, all Coxeter labels and all facet counts.

Write (r=operatorname{sech} d(p,q)) and (f_i=-r,qcdot n_i). Every point of the chamber is within the diameter of (q), so the following affine expression is nonnegative on each observation:
[
  L=1+r p'cdot q=1-c+s(Cf)_j .
]
Projection onto (p^perp) gives (r^2+f^t C f=1). In particular
((r,C^{1/2}f)) is a unit vector in Euclidean space. With (a=int L, b=int Lr, y=int Lf), the triangle inequality gives
[
 egin{pmatrix}
  a&b&y^t\ b&a&0\ y&0&aA
 end{pmatrix}succeq0 .
]
If (a>0) this is (a^2ge b^2+y^t C y). It also holds for zero mass, since all entries then vanish. Thus all entries of the block are *linear* in the existing degree-two moments. Applying a Lorentzian norm constraint to this reweighting is valid before or after averaging. It uses neither integrality of wall classes nor a rank-one condition on the averaged data. For a (D_9,D_9) cell use both orientations; for a mixed cell use the (D_9) side. A cell with two (E_8+A_1) endpoints has no (D_9) observation and contributes zero.

The exact test on the old point gives a negative Schur margin at each of its two (D_9) endpoints. [Original-coordinate pricing](../../results/compact_diameter_interior_edge_probes_20261226.json)
