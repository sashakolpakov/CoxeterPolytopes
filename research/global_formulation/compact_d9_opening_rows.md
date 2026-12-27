# Edge moments at the remaining \(D_9\) endpoint

Use one actual maximum \(p\) of the near-diameter lift and number its
\(D_9\) diagram from the long tip beginning at one. The stored array
indices begin at zero. The [nine-dimensional height coverage](compact_height_certificates.md#a-disjoint-first-opening-in-d_9)
excludes every finite first opening, every first opening below
\(y_1=7/8\), and every case where the second wall meets the first normal
nonorthogonally. The [fork calculation](compact_walls/joint_returns.md#a-disjoint-opening-at-the-long-tip-of-d_9)
then gives a pure dotted first wall closing just axis one. Write \(w_i\)
for the opposite on axis \(i\), \(t_i=\tanh L_i\), \(r_i=\operatorname{sech}L_i\),
and \(v_i=\tanh(L_i/2)\). With the original [moment units](compact_joint_angles.md),
\(\ell_i w_i=t_i p-U_i-R_i\) and \(R_i\perp U_i\), where \(U_i\)
is the unit dual of old normal \(n_i\). The pure opening has \(R_1=0\),
\(\ell_1=r_1=y_1/\sqrt2\) and wall distance coordinate \(z_1=t_1\).
All first-wall mixed normal moments and all first-wall transverse
coordinates therefore vanish, as does the entire mixed-first-wall class
in the joint law on axes one and three.

## Both opening times

In the standard \(D_9\) realization take \(U_1=e_1\),
\(U_2=(e_1+e_2)/\sqrt2\) and \(n_1=(e_1-e_2)/\sqrt2\). Then
\(U_1=(U_2+n_1)/\sqrt2\). The established condition \(w_2\perp n_1\)
implies \(R_2\perp n_1\), since \(U_2\perp n_1\). Thus \(R_2\perp U_1\).
Put \(k=1/\sqrt2\). Distinctness and acuteness of the two opposite
walls give

\[
      t_1t_2-k=\ell_1\ell_2(-w_1\mathbin\cdot w_2)\ge0.
\]

For a finite second opening, the fork calculation gives \(w_1\perp
w_2\), so \(t_1t_2=k\) exactly. It also gives \(19/20<y_1<99/100\),
with no label cutoff. At any second opening the normalized original
height satisfies \(f_2\le21/50\). Since \(U_2\cdot n_2=1/2\) and
the centre vector has squared norm less than one, its unit-dual height
satisfies

\[
 X_2\le \tfrac12 f_2+\tfrac{\sqrt3}2\sqrt{1-f_2^2}
 \le \tfrac{21}{100}+\tfrac{\sqrt3}2\sqrt{1-(21/50)^2}<249/250.
\]

The upper envelope increases through \(f_2=21/50<1/2\). The
farthest-point condition \(v_2\le X_2\) and monotonicity of
\(2v/(1+v^2)\) give \(t_2\le b=124500/124501\). Consequently

\[
   k/b\le t_1\le\sqrt{79/128},\qquad
   k/\sqrt{79/128}\le t_2\le b,
   \qquad y_1^2\le 2-b^{-2}<(131071/131072)^2.
\]

This last exclusion also applies when the second opening is dotted.
On the finite second event the narrower time intervals follow from
\(t_1^2=1-y_1^2/2\) and \(t_2=k/t_1\). Let \(m\) denote the
\(D_9\) mass and \(m_d\) the mass of a dotted second opening. If
\(B\) bounds \(t_1t_2\) from above on all openings, then

\[
       km\le\int t_1t_2\le km+(B-k)m_d.
\]

The same partition weights the two individual time intervals. In
particular the comparison continues to hold in a mixture of endpoint
types and both kinds of second opening.

## Second-wall masks

A finite second wall attaches simply to the long tip \(n_3\) of the
retained \(D_7\), or to a fork leaf. Its product magnitude with
\(n_2\) is at least \(1/\sqrt2\). If an original axis other than
one, two or three were also closed by \(w_2\), the new spherical
vertex would contain \(n_2\) and all of \(n_1,n_3,w_2\). Their three
squared contacts at \(n_2\) already sum to at least one. More precisely
the vector with coefficient one at the centre and the three positive
contacts at the leaves has nonpositive square, even when two leaves
have a further bond. Thus the only masks are \(\{2\},\{2,3\}\).
A dotted wall only closes its own axis. This accounts for every mass
and conditional height that is set to zero.

When the second wall also closes axis three, its bond to \(n_2\) has
label four or five because \(n_1,n_2,w_2\) are spherical. A fork-leaf
attachment would retain the trivalent \(D_6\) together with a heavy
bond in the same connected spherical diagram, which finite Coxeter
classification excludes. Thus this is a long attachment. Put
\(P^2=2(\gamma+1/2)^2\), with \(\gamma\le\cos(\pi/5)<81/100\).
The fork formula gives

\[
 y_1^2=\frac{2(P^2-1/2)}{2P^2-1/2}<(24/25)^2.
\]

This tightens the first- and second-axis time bounds within this
particular wall mass.

## Circle and weighted rows

For a certified interval \([a,b]\) of \(t\) put \(c=\sqrt{1-b^2}\),
\(d=\sqrt{1-a^2}\). The row generator retains the endpoint bounds on
\(t,r,v\), the quadratic secants for \(t^2,r^2\), and the four
products of endpoint differences for \(tr\). It also uses the lower
chord for the concave function \(r(t)\) and its unit-circle supporting
lines. All radicals are enclosed outwards. The same bounds hold after
multiplication by any other time coordinate or a nonnegative monomial
on another edge. The [joint law](compact_joint_angles.md#the-conditional-gram-matrices)
already records \(1,t,r,t^2,tr\) in either factor. Its original
observations include \(r=1-2Y\) and \(tr=t-4v^3/(1+v^2)^2\).
The equations and inequalities in the [generator](compact_d9_opening_rows.py)
are all expectations of these pointwise statements under the original
marked-vertex occupation. Its algebra checks cover circular support,
the zero-contact identity, and the strict rational cutoffs. They do
not assert realization of the auxiliary scalar samples.
