# Full half-edge moments on the supported interval

Use the original compact marked centre and the same frame measures as the
[registered opening model](compact_surviving_openings.md). For an actual edge
of length \(L\), put \(w=\tanh(L/2)\) and \(t=\tanh L=2w/(1+w^2)\).
Use the original coordinates \(m,W,T,Y,A,B\) for the integrals of
\[
     1,\quad w,\quad t,\quad w^2/(1+w^2),\quad t^2,
       \quad w^3/(1+w^2)^2 .
\]
The last two are the diagonal time product and the angle-third coordinate
in the [joint angle model](compact_joint_angles.md). The
[distance lift](compact_distances.md#distance-variables) accounts for
the first four observations. These six coordinates determine the moments
\(s_k=\int w^k/(1+w^2)^2\) for \(0\le k\le5\):
\[
 s_0=m-Y-A/4,\quad s_1=T/2-B,\quad s_2=A/4,\quad
 s_3=B,\quad s_4=Y-A/4,\quad s_5=W-T/2-B .
\]
If every actual half-edge tangent lies in \([l,h]\), impose
\[
 (s_{i+j+1}-l s_{i+j})_{0\le i,j\le2}\succeq0,\qquad
 (h s_{i+j}-s_{i+j+1})_{0\le i,j\le2}\succeq0 .
\]
The integrands are the outer product of \((1,w,w^2)\) with itself,
weighted by \((w-l)/(1+w^2)^2\) and \((h-w)/(1+w^2)^2\).
The same support also gives \(lm\le W\le hm\) and
\(lY\le W-T/2\le hY\) since \(w-t/2=w^3/(1+w^2)\). These rows
involve only registered parent variables.

At the \(E_8+A_1\) singleton, both edge ends are perpendicular
to \(E_8\). Comparison of the original centre at the two ends gives
\(w\le X_9\). Its unit dual is the singleton unit normal, so
\(X_9=f_9\le21/50\) by the marked height cap. The resulting inequality
\((21/50)Y-W+T/2\ge0\) already separates the old pure \(E_8+A_1\)
assignment: its \(W-T/2\) numerator is 129233652547612 and its
\(Y\) numerator is 261438299393281 over the common denominator
8385522542420372.
[Exact old witness](../../results/compact_distance_20261223/n9/union1sdp/shortrepair1/original_point.exact.json)

For a general unit dual \(U_i\), write \(x\) for the original centre
displacement normalized at the marked vertex. It has squared norm less
than one. Let \(\alpha\) denote the squared length of the orthogonal
projection of \(U_i\) to a fixed normal span. If the squared projection
of \(x\) there is at most \(b<\alpha\), Cauchy gives
\[
     w_i\le X_i\le \sqrt{\alpha b}+\sqrt{(1-\alpha)(1-b)} .
\]
Indeed the right side increases with \(b\) up to \(\alpha\).
For the span of \(n_i\) use \(\alpha=1/C_{ii}\) and \(b=(21/50)^2\).
For a node in the removed four-wall span, use
\(\alpha=(G_{SS}^{-1})_{ii}/C_{ii}\). The
[sectional energies](compact_nine_sectional.md) give \(b=11/100\)
and \(9/100\) on the two frames.

For the first two \(D_9\) axes take the
[opening time bounds](compact_d9_opening_rows.md) and convert them by
the increasing map \(t\mapsto t/(1+\sqrt{1-t^2})\).
In this frame the pure dotted first opposite closes only the first
edge. Every other edge has a distinct opposite. The two-wall inequality
gives \(t_i t_1\ge C_{i1}/\sqrt{C_{ii}C_{11}}\). This gives
a lower bound for every remaining edge using the upper bound on \(t_1\).

For each \(E_8\) direction use the
[full-component projection argument](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8).
Every exterior unit wall touching that component has some contact
\(\beta_j\ge1/\sqrt2\), and its squared normal projection \(K\) is
at least \((3+\sqrt5)/2\). For a fixed candidate \(j\) put
\(b=\max((3+\sqrt5)/2,C_{jj}/2)\) and
\(u=(C_{jj}-C_{ji}^2/C_{ii})/2\).
The part orthogonal to \(U_i\) has squared norm at least \(u\).
The tube argument gives a feasible step out of the marked vertex along
\(-U_i\) of tangent \(a\), with \(a^2=(b-1)/(b-u)\) for \(u<1\),
and allowing every \(a<1\) for \(u\ge1\). Take the minimum over
possible \(j\). Perpendicular exterior walls and old walls satisfy their
inequalities along the step. The entire step belongs to the actual
edge, so \(t_i\ge a\). The implementations round the resulting
half-tangent interval endpoints outward to millionths.

The [local control](compact_half_edge_support.py) checks the identities
by polynomial interpolation after clearing the common denominator. At
both actual \(E_8\) maxima of the dimension-eight chamber it compares
the directional tube bound with every actual adjacent edge length and
checks \(w_i\le X_i\) using the original centre and exact squared
products. The dimension-nine height and sectional inputs rely on their
separate source audits. Each matrix and scalar row remains valid under
occupation averaging. Further geometric review is pending.

For each ordered pair of different nodes in one surviving component, let
\(v=t_j\) and \(u_k=\int v w_i^k/(1+w_i^2)^2\).
The [parent's conditional moment formula](compact_conditional_moments.py)
reconstructs \(u_0,\ldots,u_4\) from its three neighbor coordinates, the
two-axis time product, and the neighbor's time. Convert its half-tangent
bounds to time bounds \(a,b\) by the increasing function
\(x\mapsto2x/(1+x^2)\). For each sequence \(z=u-as\) and \(z=bs-u\)
of length five add the order-three Hankel matrix \((z_{k+l})\) and the
order-two Hankel matrix on
\[
      d_k=-z_{k+2}+(l_i+h_i)z_{k+1}-l_i h_i z_k,\quad 0\le k\le2.
\]
The weights are respectively \(v-a\) or \(b-v\), with the latter matrix
also carrying \((w_i-l_i)(h_i-w_i)\). The denominators are positive.
The two components give 128 ordered pairs. In the separate eight-dimensional
control both endpoints use the measured intervals on each of their 56
ordered pairs, so the signs of all four weights can be checked in the
original quadratic field using squared edge times.
