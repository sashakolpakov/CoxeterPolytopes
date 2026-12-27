# A necessary intermediate side in a compact flag polygon

This is the geometric argument for the optional test in
[compact_bridge.py](../../scripts/compact_bridge.py). It uses the original
point \(p\), the original farthest vector \(x\), and the sign and
projection conventions of [the compact notes](compact_projection.md).
It applies in the flag case with meeting angles \(\pi/2,\pi/3\).

## The two local energy bounds

For the \(D_r\) component write \(A_k=x_1+\cdots+x_k\) and let \(e\) be
the squared projection on the optional singleton. At slope \(\ell>0\) use
\[
 P=\sum_{l\le k}(x_l-\ell)^2+e,\qquad
 T=2\ell A_k-k\ell^2+\sum_{k<l\le r}x_l^2 .
\]
Thus \(P+T=\|x\|^2<1\). The bridge test can be used to refute either
\(P\le p_*\) or \(T\le t_*\). In a combined proof the two thresholds
sum to one. Both tests use the same slope and prefix length.

Let \(J\) be a nonempty set of released nodes of this component.
For \(W\) a nonzero nonnegative linear combination of their duals,
write \(X(W)=x\cdot W/\|W\|\). We need an upper bound \(Q_J\)
on \(X(W)^2\) when \(W\) gives a feasible displacement from \(p\).
The chamber inequalities give \(X(W)>0\).

* In the prefix test assume \(\max J\le k\). Cauchy gives
  \(Q_J=(\sqrt{p_*}+\ell\sqrt{\max J})^2\).
* In the fork test assume \(\min J\ge k\). The first \(k\) entries
  of \(W\) have a common value \(c>0\). Put \(L=\|W\|^2/c^2\). In
  the usual \(D_r\) coordinates the stem duals are \(\sqrt2\) times
  prefix indicators and the two end duals are
  \((1,\ldots,1,\pm1)/\sqrt2\). Thus every coordinate has absolute
  value at most \(c\), and \(L\in[\min(\min J,r-1),r]\).
  Completing the square gives
  \[
   T=2\ell\,x\cdot W/c-\ell^2L+
      \sum_{l>k}(x_l-\ell W_l/c)^2 .
  \]
  Hence take \(Q_J\) equal to the maximum of
  \((t_*+\ell^2 L)^2/(4\ell^2 L)\) at the two endpoints, by convexity in
  \(L>0\).

If \(S p-W\) is future timelike and feasible, the farthest-point
inequality gives
\[
  \frac{S^2-\|W\|^2}{S^2}\ \ge\
       \left(\frac{1-Q_J}{1+Q_J}\right)^2,\qquad
  \sinh^2 d\big(p,(S p-W)/\sqrt{S^2-\|W\|^2}\big)
       \le H(Q_J)=\frac{4Q_J}{(1-Q_J)^2}
  \tag{1}
\]
whenever \(Q_J<1\). We call the left side of the first inequality the
loss. An upper bound at least one for \(X(W)^2\) supplies no restriction.

## A side between the two known sides

Release \(I=\{i,j\}\) and retain all the other old facets through \(p\),
including the singleton if present. Work in the resulting hyperbolic
polygon. Orthogonally project normals off all retained old normals.
When the projected square is positive, normalize the projection to
unit square. Each projection adds a nonnegative linear combination
of retained old normals by inverse positivity. Write \(n_i',n_j'\)
for the unnormalized projections of the two released old normals.
Their Gram is the inverse of the \(I\)-principal block of the old
inverse Gram matrix. Their duals in the tangent plane are
\(\omega_i,\omega_j\).

Suppose the opposite walls \(c_i,c_j\) along the two initial edges
have actual product strictly below \(-1\). Their normalized projections
are \(C=s p-v\) and \(D=t p-w\), with \(s,t>0\) and
\(-C\cdot D=g>1\). Put \(\Delta=g^2-1\). The polygon sides on \(C,D\)
are disjoint. Follow the boundary from \(C\) to \(D\) along the arc
avoiding \(p\). There must be an intermediate side. Write \(B\) for the
normalized projection of its actual wall \(b\) and \(S=-p\cdot B\).

The wall \(b\) is disjoint from **both** released old facets. Indeed,
if it met the old facet \(i\), then that facet, \(b\) and all the
retained old facets would meet pairwise. By flagness their intersection
would be on the edge through \(p\) omitting \(j\). Simplicity leaves
only the two endpoint walls \(n_j,c_j\), neither of which is \(b\).
Interchange \(i,j\) for the other assertion. Thus for either \(l=i,j\)
we have
\[
  \beta_l=-b\cdot n_l>1,\qquad
  \alpha_l=-B\cdot n_l'\ge\beta_l/\sqrt h,\qquad
  h=\|\operatorname{proj} b\|_{\mathrm{Lor}}^2\in(0,1].
  \tag{2}
\]
Here and below a projected square is the Lorentz product of the
projection with itself. The positivity of \(h\) follows from the
spherical diagram of the retained facets and \(b\).

## The common perpendicular and its sign

Let \(B_0\) be the unit vector orthogonal to both \(C,D\) in this
three-dimensional Lorentz space, chosen with \(s_0=-p\cdot B_0>0\).
To see that the choice is well defined, put \(V=v/\|v\|\),
\(W=w/\|w\|\), \(u=s/\|v\|\), \(z=t/\|w\|\). The two spatial vectors
are independent by the axial cut and the shadow inequality, which
place them on opposite sides of the angular bisector of the two
released directions. Both belong to the positive dual cone. Since
\(V\cdot W=\kappa<uz\), the solution of
\(V\cdot y=u,\ W\cdot y=z\) is a positive combination of \(V,W\)
with coefficients \((u-\kappa z)/(1-\kappa^2)\) and
\((z-\kappa u)/(1-\kappa^2)\). The plane spanned by \(C,D\) has one
negative eigenvalue, so its complement is spacelike. Normalize
\(p-y\) to obtain \(B_0\). In particular
\(\alpha_{0l}=-B_0\cdot n_l'>0\).

Put \(d_l=(n_l')^2,\ u_l=-C\cdot n_l'\) and \(v_l=-D\cdot n_l'\).
The latter two quantities are nonnegative. Projection onto
\(\operatorname{span}(C,D)\) gives
\[
 s_0^2=\frac{s^2+2gst+t^2}{\Delta}-1,\qquad
 \alpha_{0l}^2=d_l+\frac{u_l^2+2gu_lv_l+v_l^2}{\Delta}.
 \tag{3}
\]
For \(a=-B\cdot C,\ b_*=-B\cdot D\) we have \(a,b_*\ge0\) by
acuteness and projection. The decomposition of \(B\) is
\[
 B=\lambda B_0+
    \frac{a(C+gD)+b_*(gC+D)}{\Delta},\qquad
 \lambda^2=1+\frac{a^2+2gab_*+b_*^2}{\Delta}.          \tag{4}
\]

For the first intermediate side we have \(a<1\), because it meets
\(C\) in a finite vertex. Also \(u_j^2<d_j\), since \(C\) meets the
released old wall \(j\) in a finite vertex. To prove **\(\lambda>0\)**,
put \(u=u_j,\ v=v_j,\ d=d_j\). The difference
\[
 \begin{aligned}
 &\big((a+gb_*)u+(ga+b_*)v\big)^2-\Delta^2\lambda^2\alpha_{0j}^2\\
 &=\Delta\big[(b_*^2-1)u^2+(a^2-1)v^2-2(ab_*+g)uv\\
 &\hspace{40mm}-(\Delta+a^2+2gab_*+b_*^2)d\big]
 \end{aligned}
\]
is strictly negative. Indeed \(b_*^2(u^2-d)\le0\), and the remaining
terms are nonpositive with \(-\Delta d<0\). If \(\lambda<0\), pairing
(4) with \(-n_j'\) would give \(\alpha_j<0\), contrary to (2).
The last side satisfies the same sign argument with \(C,D\) and
\(i,j\) interchanged. In both cases \(\lambda\ge1\).

## First and last sides

For the first side, \(b_*<1\) implies that the original wall \(b\)
meets \(c_j\), because the projected negative product is at least
the actual one. The retained old walls, \(b\) and \(c_j\) then meet by
flagness. So this first side is also the last. Conversely, if there
are two or more intermediate sides, the first has \(a<1,\ b_*\ge1\)
and the last has \(b_*<1,\ a\ge1\). The checker accepts a possible
common side or requires separate possibilities at **both** ends.
No identity between the two different intermediate walls is imposed.

Use \(H_*=H(Q_I)\). At a finite meeting of \(C,B\), the projection
of \(p\) off them is the actual polygon vertex. Its squared hyperbolic
sine is
\[
 \frac{s^2+S^2+2asS}{1-a^2}
   =s^2+\frac{(S+as)^2}{1-a^2}.
\]
Consequently
\[
 S\le \sqrt{(H_*-s^2)(1-a^2)}-as.                    \tag{5}
\]
Use the corresponding bound with \(t,b_*\) when \(D,B\) meet.
For a common intermediate side use both bounds. On the other hand (4)
gives
\[
 S=\lambda s_0+
    \frac{a(s+gt)+b_*(gs+t)}{\Delta}.               \tag{6}
\]
In particular \(s_0^2+\max(s^2,t^2)\le H_*\), using the first and last
sides, even when these are different.

Positive projected contacts need a careful lower bound. Suppose \(C\)
comes from an actual wall with projected square \(h_C\) and let \(E\)
list its additional old contacts. Each old contact with a retained
wall has weight \(1/2\). Write \(R_{lk}\) for the Gram of the parts
of \(\omega_l,\omega_k\) removed by projection onto the span of
\(\omega_i,\omega_j\). The \(R_{lk}\) are nonnegative by the Schur
identity. A positive actual contact gives
\(a\ge1/(2\sqrt{h_C})\). A zero actual contact can also give \(a>0\)
through the Schur correction. In this case there is a retained node
\(k\) contacted by \(b\) for which
\[
  c_k=\tfrac14\sum_{l\in E}R_{lk}>0,\qquad
  h\le1-R_{kk}/4,\qquad
  a\ge\frac{c_k}{\sqrt{h_C(1-R_{kk}/4)}}.
\]
Take the minimum over these possibilities and the positive actual
contact. The singleton, when present, is one of the retained nodes.
The bound for \(b_*\) uses the same rule. Thus for a meeting side
one uses zero or the lower endpoint of the positive range, and for
a disjoint side one uses the lower endpoint one. These choices weaken
(5) and (6) in the required directions.

## Releasing the neighbours again

For either \(l=i,j\), release also all old neighbours of \(l\). Denote
this larger index set by \(J_l\). The projection \(b'\) of the actual
wall \(b\) off the remaining old normals has square \(h'\ge h\).
The old normal \(n_l\) itself is now unchanged. Hence
\(-b'\cdot n_l=\beta_l\) and \(-p\cdot b'=\sqrt h\, S\).
The common perpendicular endpoint represented by
\[
             b'+(h'/\beta_l)n_l
\]
has square \(-h'(1-h'/\beta_l^2)<0\). It is orthogonal to \(b\),
has negative product with \(n_l\), and passes all other original
walls by the nonnegative projection coefficients and acuteness.
Its spatial direction thus lies in the positive dual cone on \(J_l\).
Using (2), put \(w=h'/h\ge1\) to get the loss bound
\[
 \frac{h'(1-h'/\beta_l^2)}{h S^2}
 \le \frac{w(1-w/\alpha_l^2)}{S^2}.                 \tag{7}
\]
In particular this calculation allows contacts of \(b\) with any
retained walls.

Let \(M\) be an upper bound on \(S\) from (5). From (4) and (6)
\(\alpha_l/S\) is a weighted mean of
\[
 q_0=\frac{\alpha_{0l}}{s_0},\qquad
 q_1=\frac{u_l+g v_l}{s+gt},\qquad
 q_2=\frac{gu_l+v_l}{gs+t}.
\]
Omit \(q_1\) if \(a=0\), and \(q_2\) if \(b_*=0\). The first weight
is at least \(\lambda s_0/M\), using lower bounds in the numerator.
If \(f\) is a lower bound on this weight, then
\(q=f q_0+(1-f)\max(q_0,q_1,q_2)\) bounds the mean above, using upper
bounds for each retained entry. We have
\(1<\alpha_l^2\le X=q^2 M^2\). For the common perpendicular
\(a=b_*=0\), also cap \(X\) by (3). A cap \(X\le1\) is impossible.
Maximizing the right side of (7) gives the upper bound
\[
 q^2
 \begin{cases}
    (X-1)/X^2,&1<X\le2,\\
    1/4,&X\ge2 .
 \end{cases}                                      \tag{8}
\]
Indeed for \(x=\alpha_l^2>1\), the maximum of
\(w(1-w/x)/x\) on \(w\ge1\) is \((x-1)/x^2\) up to \(x=2\)
and \(1/4\) thereafter. The first expression increases on \([1,2]\).
Compare (8) to the lower bound in (1) on \(J_l\).

## Interval evaluation

The implementation uses the two unnormalized projected squared
lengths \(A,B'\), unnormalized time coordinates \(\sigma,\tau\), and
the raw projected negative product \(G\). Thus
\[
 s=\sigma/\sqrt A,\qquad t=\tau/\sqrt{B'},\qquad
 g=G/\sqrt{AB'} .
\]
For fixed additional contacts \(A,B'\) are constant. The two heights
and the nonnegative dual coefficients are increasing functions of
the removed weights. The checker encloses \(G\) by its dotted-branch
lower and upper bounds, adding the fixed Schur correction. This uses
the monotonicity of a wall contact divided by the two positive
effective contact parameters. Where the raw contact is positive,
it too is increasing.

The right sides in (3) decrease with \(g>1\) for fixed other entries.
In (6) the quantities \(\lambda^2\), \((s+gt)/\Delta\) and
\((gs+t)/\Delta\) also decrease with \(g\), by differentiation. Use
lower bounds on heights and contacts, and the upper endpoint of \(g\),
for a lower bound in (6). Use lower endpoints of heights and contacts
in (5) to bound \(M\) above.

For clarity write \(x,y\) for the raw dual coefficients of node \(l\)
on the two projected walls. With \(D_G=G^2-AB'\),
\[
 q_0^2=\frac{d_l D_G+B'x^2+2Gxy+A y^2}
                 {B'\sigma^2+2G\sigma\tau+A\tau^2-D_G},
 \quad
 q_1=\frac{B'x+Gy}{B'\sigma+G\tau},\qquad
 q_2=\frac{Gx+Ay}{G\sigma+A\tau}.
\]
Use upper endpoints for \(x,y\) and lower endpoints for
\(\sigma,\tau\). The first expression has a nonnegative convex
numerator and a concave denominator in \(G\). If the denominator
is positive at both endpoints, the larger endpoint ratio is an
upper bound throughout. Otherwise defer the test. The other two
ratios are linear-fractional with positive denominators and likewise
attain their maxima at endpoints. For the additional cap in (3) use
the lower endpoint of \(G\) only when \(D_G>0\). These rules permit
closed subdivisions and outward rounding even when an endpoint
coincides with the lower boundary of a dotted interval.

## Two further edges at a finite replacement vertex

The separate `--lookahead` test in
[check_compact_fork.py](../../scripts/check_compact_fork.py)
uses the same height functional \(F(Y)=-\langle p-x,Y\rangle\).
It has value one at \(p\), and at most one everywhere on the
polytope. Here \(m=r-2\) is the trivalent node. Replace any subset
\(I\subseteq\{m,r-1,r\}\) containing \(m\) by its actual opposites,
provided they meet pairwise. The retained facets and the replacements
meet pairwise, hence give a finite vertex \(q\) by flagness. Retain
the singleton if present. We do not assume \(q\) maximizes height.

Take the two retained stem directions \(m-2,m-1\) at \(q\). Denote
their unit duals by \(U,W\) and their product by \(K\). We have
\(1/2\le K<1\) by the old bond, since clearing the other incident
normals can only decrease the two diagonal entries and the off-diagonal
entry. The two opposite walls at \(q\) are distinct by flagness.
The geometric part of the two-direction argument in the compact notes
produces a feasible point
\[
             (q-\rho w)/\sqrt{1-\rho^2},\qquad
 w=\frac{aU+bW}{\sqrt{a^2+2Kab+b^2}},\quad
 a,b\ge0,\quad a+b>0,\quad
 \rho^2\ge R=\frac{2K}{1+K}.
\]
In detail, after clearing the other incident normals, let the spatial
unit directions of the two new walls have product \(K'\ge K\) and
normalized offsets \(r_1,r_2\). Acuteness gives
\(K'\le r_1r_2\) and the two cuts give \(r_1,r_2<1\). The point solving
the two wall equations has squared displacement
\(L=(r_1^2+r_2^2-2K'r_1r_2)/(1-K'^2)\).
Both coefficients on the two unit directions are positive. Use the
displacement itself for \(L<1\), or divide it by \(L\) for \(L>1\).
The resulting point is a nonnegative combination of \(q\) and the
two projected normals, so all omitted walls pass by acuteness. The
incident inequalities follow from the positive dual cone and the two
cutting products are nonpositive by the scaling. Equality \(L=1\)
would be a feasible light ray. The bounds
\(2K'/(1+K')\le L\le2/(1+K')\) give
\(\rho^2=\min(L,1/L)\ge R\).

Maximality at the original vertex gives
\[
 F(q)\le\sqrt{1-\rho^2}+\rho F(w).
\]
In the frame at \(q\) the spatial part of \(p-x\) has norm
\(\sqrt{F(q)^2-(1-\|x\|^2)}<F(q)\le1\). Hence
\(|F(w)|<1\). The derivative of the right side is
\(F(w)-\rho/\sqrt{1-\rho^2}<0\) for
\(\rho\ge\sqrt R>1/\sqrt2\). We may therefore use \(\rho=\sqrt R\).
The two dual directions have positive \(F\) by the chamber condition
at \(q\) and inverse positivity. Since
\[
 a^2+2Kab+b^2\ \ge\ (a+b)^2(1+K)/2,
\]
we conclude that
\[
 F(q)\le \eta+\gamma\max\{F(U),F(W)\},
 \qquad
 \eta=\sqrt{\frac{1-K}{1+K}},\qquad
 \gamma=\frac{2\sqrt K}{1+K}.                         \tag{9}
\]
This proof requires no parameters for the next two opposite walls.

### Returning to the original coordinates

For \(i\in I\) denote the actual opposite by \(c_i\) and its
unnormalized projection off the retained old walls by
\(d_i=s_i p-v_i'\). Let \(G\) be the Gram of these projected normals,
\(A=G^{-1}\) and \(L=As\). Orthogonal projection of \(p\) gives
\[
 q=q_0p-V,\qquad q_0=\sqrt{1+s^tAs},\qquad
 V=\frac{\sum_{i\in I}L_i v_i'}{q_0}.
\]
Within the retained old normals the chain \(1,\ldots,m-1\) is a
component of type \(A_{m-1}\). Its duals in its own span are
\[
 u_j=\sqrt2\left(\mathbf1_{[1,j]}-\frac{j}{m}\mathbf1_{[1,m]}\right),
 \qquad C^0_{jl}=u_j\cdot u_l=\frac{2\min(j,l)(m-\max(j,l))}{m}.
\]
For \(j=m-2,m-1\) form
\[
 \delta_{ji}=-u_j\cdot c_i
    =\frac12\sum_{\substack{l\in E_i\\0<l<m}} C^0_{jl},
 \qquad t_j=A\delta_j,\qquad
 B_j=u_j+\sum_{i\in I}(t_j)_i d_i .
\]
Here \(E_i\) lists the additional contacts of the old opposite \(c_i\).
We have \(B_j\perp q\), since \(u_j\) belongs to the retained span
and \(d_i\perp q\). The retained products are unchanged and
\(B_j\cdot c_i=0\), since \(d_l\cdot c_i=G_{li}\).
Consequently \(B_j\) is the actual dual at \(q\), with
\[
 B_j\cdot B_l=C^0_{jl}+\delta_j^t A\delta_l .
\]
Normalizing these two vectors supplies \(U,W,K\) in (9). This step
accounts also for replacements that attach to the retained chain.

Write a normalized choice as \(B_j/\|B_j\|=T_jp+Z_j\). For at
least one of the two choices, (9) becomes
\[
 x\cdot Y_j\ge h_j-\eta,\qquad
 Y_j=V+\gamma Z_j,\qquad h_j=q_0-\gamma T_j .
\]
Since \(V\cdot Z_j=-q_0T_j\) and \(\|Z_j\|^2=1+T_j^2\),
\[
                   \|Y_j\|^2=h_j^2-(1-\gamma^2).
\]
Both \(u_j\) and every \(v_i'\) are constant on the first \(k\)
coordinates, as \(j\ge k\). If their resulting common entry in \(Y_j\)
is \(c>0\), square completion in the fork budget gives
\[
 T\ \ge\ 2y(h_j-\eta)-y^2\big(h_j^2-(1-\gamma^2)\big),
                  \qquad y=\ell/c .                \tag{10}
\]
To refute the budget both alternatives must fail. The test defers
a choice when its lower bound on \(c\) is nonpositive or its lower bound
on \(h_j\) does not exceed the upper bound on \(\eta\).

For a fixed product pattern \(G\), the matrix \(A\), vectors
\(\delta_j,t_j\), and normalized correlation \(K\) are fixed.
The endpoint computations enclose \(s,L,q_0\) and the common
entries of \(v_i'\) by monotonicity. Use
\[
 T_j=t_j^ts/\|B_j\|,\qquad
 Z_j=(u_j-\sum_i(t_j)_i v_i')/\|B_j\|
\]
with outward intervals, retaining both possible signs for the
subtraction in \(Z_j\). The implementation stores spatial entries
in units of \(\sqrt2\) until forming \(y\). Use an upper bound on
\(\eta\) and a lower bound on \(1-\gamma^2=((1-K)/(1+K))^2\).
The right side of (10) with these bounds is concave separately in
\(h_j\) and \(y\) on the remaining rectangle, since there
\(h_j^2\ge1-\gamma^2\). Checking its four corners suffices.
