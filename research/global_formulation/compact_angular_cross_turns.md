# The polygon charge between different components

The [ordinary polygon inequality](compact_angular_planar.md) prices
pairs of axes in a common component. At all remaining corners the
two axes are orthogonal. Their contribution can be estimated from
the [ordinary edge counts by length](compact_angular_speed_bins.md)
and the [ordinary wall moments](compact_angular_transport_moments.md).
The [new rows](compact_angular_cross_turns.py) apply to every compac
chamber in dimensions nine and ten, with dimension eight as control.
They keep the same centre, all parent constraints and all 26 free
feature prices. There are no new variables.

## Sharing one centre across a polygon

Use the parent incenter \(z\), allowing any positive scaling. Pu
\(H(p)=-\langle z,p\rangle\) for a unit timelike point \(p\), and
\(B=\log H\). At a vertex let \(u_i\) denote the unit inward edge
direction releasing wall \(i\). Write
\[
 x_i=-dB(u_i)=\langle z,u_i\rangle/H(p),\qquad
 \gamma=\frac{-\langle z,z\rangle}{\sum_p H(p)^2},\qquad
 \sigma=\gamma\sum_p1 .
\]
An overall rescaling of the measurements multiplies \(\gamma\) as
well. Thus \(\sigma\) is the parent slack. Every \(x_i\) lies in
\((0,1)\) by inverse positivity at the vertex and timelikeness.

For a polygon \(F\) take the orthogonal projection \(z_F\) onto
its Lorentz span and put \(\eta_F=-\langle z_F,z_F\rangle/H^2\).
The [divergence formula](compact_angular_divergence.md) gives
\[
 \mathcal B=2\pi\sum_S(V_2(S)+E_2(S))
 =\gamma\sum_F\int_F(1+\eta_F)
 =\gamma\sum_F\int_{\partial F}\partial_\nu B ,
\]
where \(\nu\) is the outward conormal in the polygon. The sum
over retaining types \(S\) includes all tags with their paren
weights. Every unordered pair of directions at a vertex determines
one polygon by simplicity.

Split each boundary edge at the minimum of \(H\) along its line.
This point lies on the edge since the inward derivative of \(H\)
is negative at both ends. If \(p\) is at distance \(s\) from
the minimum on the edge along \(u_j\), then \(H=Z\cosh w\)
at distance \(w\) from the minimum and \(x_j=\tanh s\).
The conormal along this edge is constant in the Lorentz model.
For \(a=\partial_\nu B(p)\), the flux from the minimum to \(p\)
is therefore
\[
 a\cosh s\int_0^s\frac{dw}{\cosh w}
   = a x_j R(x_j^2),\qquad
 R(q)=\int_0^1\frac{du}{\sqrt{(1-q)(1-qu^2)}}
     \ge 1+\tfrac23q .
\]
The equality uses \(\int_0^s dw/\cosh w=\arcsin(\tanh s)\).
Apply \((1-y)^{-1/2}\ge1+y/2\) to both factors to obtain the bound.

With \(k=\langle u_i,u_j\rangle\), the two endpoint derivatives
are \(a=(x_i-kx_j)/\sqrt{1-k^2}\) and \(b=(x_j-kx_i)/\sqrt{1-k^2}\).
Both are nonnegative by the principal inverse comparison in the
[polygon calculation](compact_angular_planar.md#a-quadratic-charge-and-its-minimum-per-unit-energy).
For pairs in one component keep that calculation's lower bound
for \(a x_j+b x_i\). Denote its ordinary sum by \(I\), using
the empty set of outside marks. Explicitly this sums all the
finite forms \(F_{TD}\) and adds
\(\kappa(E_{\rm pool}-M_{n,\infty})\), with
\(\kappa\) rounded down from \(\sqrt3/4\).
The [dihedral correction](compact_angular_planar.md#unbounded-labels)
uses \(k\sqrt{1-k^2}\ge(\sqrt3/4)\min(1,6/m)\) at label \(m\ge5\).
The infinity tag pays for the missing fraction since the normalized
component energy is at most one. More explicitly, for \(m\ge6\)
and energy \(0\le e\le1\), the tag mixture uses
\(e-(1-6/m)\le (6/m)e\). This comparison applies after the
prescribed split of a dihedral observation into tags.

For distinct components \(k=0\). With \(q=x_i x_j\), their two
fluxes at this corner add to at leas
\[
  2q+\tfrac23q(x_i^2+x_j^2)
   \ge 2q+\tfrac43 q^2
   \ge 2(1+\tfrac43\tau)q-\tfrac43\tau^2
   \qquad(\tau\ge0).
\]
Let \(m_T\) be the ordinary number of occurrences of componen
type \(T\) at all vertices, combining the dihedral tags. Distinc
occurrences of the same type count separately. The ordinary number
of pairs in different components is
\[
 C_*=\binom n2\sigma-\sum_T\binom{|T|}2m_T .
\]
Writing \(S_D=\sum_{i\in D}x_i\) for each component occurrence
\(D\) at a vertex and \(S=\sum_D S_D\), the ordinary sum of
\(2q\) over these pairs is \(P=\gamma\sum_p(S^2-\sum_D S_D^2)\).
It remains to lower bound \(P\) by linear observations.

## First moments from the edge intervals

On a full edge of length \(L\) let \(x,y\) be the values at its
ends in the corresponding inward directions. The two distances
to the common minimum add to \(L\). Thus, with \(t=\tanh L\),
\[
 h=x+y=t(1+xy),\qquad x^2+y^2=h^2-2h/t+2,\qquad
 t\le h\le 2t/(1+\sqrt{1-t^2}).
\]
The upper bound follows from concavity of the hyperbolic tangen
on the positive half-line. For \(\mu\ge0\) and \(0<b\le t\),
shrink both distances by the same factor until the new speed is
\(b\). Each endpoint value decreases weakly. Consequently
\[
 x+y+\mu(x^2+y^2)\ge
 c_\mu(b)=\min_{b\le h\le 2b/(1+\sqrt{1-b^2})}
             \{h+\mu(h^2-2h/b+2)\}.
\]
Set \(c_\mu(0)=0\) and \(c_0(b)=b\). For positive \(b,\mu\)
round the square root down to enlarge the interval, clip
\(1/b-1/(2\mu)\) to that interval and round the value down
to a multiple of \(10^{-9}\). Call the resulting lower price
\(d_\mu(b)\).

Multiply the ordinary directed count in each edge interval by
the price at its left endpoint. A direction \(i\) in a componen
\(T\) also has the [individual speed floor](compact_angular_ears.md#using-all-directions-at-once)
\(l_{Ti}\) from the minimal core comparison. When \(l_{Ti}\ge9/10\)
the direction necessarily belongs to the last interval. Add
\([d_\mu(l_{Ti})-d_\mu(9/10)]_+m_T\) for each such node.
Both prices bound the same endpoint sum, so this uses their
maximum. The resulting total \(A_\mu\) satisfies
\[
 A_\mu\le2\gamma\sum_p S +2\mu U,\qquad
 U=\gamma\sum_{p,i}x_i^2 .
\]
The factor two counts the two directed copies of each edge. No
assignment of opposite endpoint types is needed.

## A lower bound for the missing products

Put \(W_T=\gamma\sum_{p,D:\,\mathrm{type}(D)=T} S_D^2\).
For a finite type outside the pool let \(G\) be its unit roo
Gram matrix, \(C=G^{-1}\), \(f_a=-\langle z,n_a\rangle\)
for the unit outward wall normals, and \(v_{ia}=C_{ia}/\sqrt{C_{ii}}\).
Then \(x_i=v_i f/H\). The parent matrices are \(Q_T=\gamma
\sum_{p,D:\,\mathrm{type}(D)=T}ff^\top/H^2\). Use entrywise upper
enclosures \(v^+\) from the [dual calculation](compact_angular_dual.md)
to price the contribution to \(U\) and the value of \(W_T\), respectively,
by the matrices
\[
  (v^+)^\top v^+,\qquad
  (v^+)^\top\mathbf1\mathbf1^\top v^+ .
\]
Round each coefficient up to a multiple of \(10^{-9}\) before
doubling off-diagonal terms in the pairing with \(Q_T\). These
are upper estimates because all factors are nonnegative. In the
dihedral pool each \(x_i^2\) is bounded by the squared norm of
the normalized component projection \(f^\top C f/H^2\).
Use \(2E_{\rm pool}\) for its contribution to \(U\) and
\(4E_{\rm pool}\) for \(W_{\rm pool}\). Write the resulting
upper forms as \(\widehat U,\widehat W_T\).

Fix \(r>0\) and \(v_T\ge r\). At each vertex,
\[
 (S-r)^2\ge\sum_D(S_D-r)_+^2,\qquad
 (s-r)_+^2\ge (1-r/v_T)s^2-r(v_T-r)\quad(s\ge0).
\]
For the first inequality, if any term is positive, then \(S-r\)
dominates the sum of the positive parts. For the second, on
\(s\ge r\) the difference equals \(r(s-v_T)^2/v_T\), and on
\([0,r]\) the right side is nonpositive. Expanding the firs
square and using the estimate on \(A_\mu\) now gives
\[
 P\ge D_{r,\mu,v}
 =r A_\mu-2r\mu\widehat U-r^2\sigma
     -\sum_T\left(\frac r{v_T}\widehat W_T+r(v_T-r)m_T\right).
\]
The implemented inequalities are
\[
 \boxed{\quad
  2\pi^+\sum_S(V_2(S)+E_2(S))\ \ge
    I+(1+\tfrac43\tau)D_{r,\mu,v}-\tfrac43\tau^2 C_*
       \quad}
\]
with the parent upper enclosure \(\pi^+\). Take
\(r\in\{2,5/2,3,7/2\}\), \(\mu\in\{0,1/2\}\),
\(\tau\in\{0,1/10\}\) and \(v_T=\max(r,\lambda |T|)\)
for \(\lambda\in\{0,2/3\}\). All 32 rows are linear and
homogeneous in ordinary measurements. They hold before averaging
over labellings and with every allowed unbounded dihedral label.
The common normalization can be cancelled for a real chamber.
The rows alone do not exclude a zero ordinary mass in a relaxation.

## Dimension-eight control

The control uses the exact [incenter](compact_incenter_example.py)
of the stored example and takes \(\gamma=1\). It reconstructs
\(Q_T\), pooled energy and \(x_i^2\) from the actual incident walls,
whose squared norm is two. For each edge it determines the interval
by the squared speed and checks the addition formula as
\[
 t^2(1+x^2 y^2)-x^2-y^2=2(1-t^2)xy .
\]
It checks the sign before squaring here and in each endpoint price
comparison. Ordinary polygon volumes come from the signed direc
angle sums over the faces. For the upper side of each row the
control substitutes the minimum of the [ball ceilings](compact_angular_divergence.md#a-volume-bound-for-the-energy)
for each energy. This tests the generated rows with an auxiliary
energy assignment. It does not evaluate any centre-dependent integral
by quadrature. The dimension bounds remain unchanged.

## A direct area bound from the projected corner

The same edge and wall measurements give a second comparison using
ordinary polygon areas alone. It uses no estimate of an energy
integral. At a corner put \(x=x_i\), \(y=x_j\), \(s=\sqrt{1-k^2}\),
and keep the conormal derivatives
\(a=(x-ky)/s\), \(b=(y-kx)/s\). Define
\[
 L=ay+bx,\qquad h=L/s,\qquad
 Q=\frac{x^2+y^2-2kxy}{s^2}.
\]
The number \(Q\) is the squared length of the projection of
\(\nabla B\) onto the plane of the polygon. Thus \(Q<1\).
We have \(0\le h\le Q\), since
\(Q-h=(x-y)^2/(1-k)\).

Let \(\alpha\) be the hyperbolic interior angle and \(\bar\alpha\)
the Euclidean interior angle in the Klein chart with centre \(z\).
The projection \(p\mapsto p/H(p)\) sends each geodesic segmen
to a straight segment in the affine plane \(H=1\), which has a
Euclidean metric. The tangent image of \(u_i\) is
\((u_i+xp)/H(p)\), and likewise for \(u_j\). Taking their
normalized product gives the endpoint at \(t=1\) in
\[
 \alpha(t)=\arccos\frac{k-txy}{\sqrt{(1-tx^2)(1-ty^2)}} ,
 \qquad \alpha(0)=\alpha,\quad\alpha(1)=\bar\alpha .
\]
The numerator of one minus the squared cosine is
\(s^2(1-tQ)>0\). Differentiation gives
\[
 2\alpha'(t)=\frac{ay/(1-ty^2)+bx/(1-tx^2)}{\sqrt{1-tQ}}.
\]
For \(L=0\) this vanishes identically. Otherwise use convexity
of \(v\mapsto(1-tv)^{-1}\) with weights \(ay,bx\). Write
\(w=(ay^3+bx^3)/L\). Convexity of the cube with weights
\(a,b\) gives
\[
 w\ge\frac{L^2}{(a+b)^2}\ge\frac{h^2}{2Q},
 \qquad (a+b)^2=(1-k)(Q+h)\le 2(1-k)Q .
\]
The last inequality for \(w\) uses \(s^2=(1-k)(1+k)\).
For fixed \(t,h\), the function
\((1-th^2/(2Q))\sqrt{1-tQ}\) is decreasing for \(Q\ge h\).
Its derivative has the sign of
\(t[(h/Q)^2-1-th^2/(2Q)]\). Consequently
\[
 \alpha'(t)\ge
 \frac{L}{2(1-th/2)\sqrt{1-th}}
 =s\,\frac{d}{dt}\arcsin\frac{th}{2-th}.
\]
Integrating yields the pointwise estimate
\[
 \boxed{\quad\bar\alpha-\alpha\ge s\arcsin\frac{h}{2-h}
                      \ge s\frac{h}{2-h}.\quad}
\]
The first inequality is an equality at a right angle with \(x=y\).
All corners of a polygon use the same chart. Its Euclidean angle
sum is \((m-2)\pi\) for \(m\) vertices, so the sum of these angle
increases is exactly its hyperbolic area by Gauss–Bonnet.

For every rational \(p>0\) the last expression is at leas
\(p^2L/2-(p-1)^2s\). The difference divided by \(s\) is
\([1-p(1-h/2)]^2/(1-h/2)\).
Let \(S^+\) bound the ordinary sum of the sines of the corner
angles. Use one for pairs of distinct components, and for each
pair within a finite component use the upper square root of
\(1-(k^-)^2\) from the lower Gram enclosure. A dihedral pair of
label five has sine below \(3/5\) since its cosine is above
\(4/5\). For \(m\ge6\), use \(\sin(\pi/m)\le\pi/m\le(3/5)(6/m)\).
Thus the weight \(3/5\) on the finite dihedral tags and zero on
the infinity tag suffices after splitting. There is no label cutoff.

The resulting 64 comparisons use the preceding lower bound on the
cross terms. For \(p\in\{1,17/16,9/8,5/4\}\) they read
\[
   2\pi^+\sum_S V_2(S)\ \ge    \frac{p^2}{2}(I+D_{r,\mu,v})-(p-1)^2S^+ .
\]
All the measurements are ordinary vertex counts, normalized wall
products, edge counts and areas. In the control, these rows use
the actual polygon areas and have no energy coefficient.
