# Mixed second moments of edge directions at one diameter endpoint

For two axes in one surviving spherical component, the same diameter
direction gives \(x_i x_j\ge w_i w_j\), where \(x_k\) is its projection
on the inward unit edge direction and \(w_k=\tanh(L_k/2)\). Both factors
are nonnegative by the [edge comparison](compact_edge_axial_rows.md).
The actual height second moments give
\(\int x_i x_j=(C H C)_{ij}/\sqrt{C_{ii}C_{jj}}\).
The mixed time moments observe \(u_k=\int t_j w_i^k/(1+w_i^2)^2\)
for \(k=0,\dots,4\), with \(t_j=2w_j/(1+w_j^2)\).
[Existing mixed coordinates](compact_conditional_moments.py)

For rational \(a,b\) the nonnegative polynomial
\((w-l_i)(w^2+bw+a)^2\) yields a linear minorant \(D\) for the missing
\(u_5\). Set \(B=u_1+2u_3+D\). Then \(B\le\int w_i t_j\).
The inverse function \(t\mapsto w=t/(1+\sqrt{1-t^2})\) is convex.
Its tangent at the time corresponding to \(w=s\) is \(\alpha t+\beta\),
with \(\alpha=(1+s^2)^2/(2(1-s^2))\) and
\(\beta=-2s^3/(1-s^2)\). Multiplying that tangent by \(w_i\ge0\)
gives \(\int x_i x_j\ge\alpha B+\beta W_i\).

The scalar flow parent retains the full mixed sequence on selected
neighbors and the pair moment \(\int t_i t_j\) on all pairs. Applying
an inverse-time tangent to \(t_i\), then multiplying it by \(t_j\),
gives another lower bound on \(\int w_i t_j\) using just
\(\int t_i t_j\) and \(\int t_j\). All pairs can therefore be priced on
the reduced scalar model as well.

Every choice \(a,b\in\mathbb Q\), \(0\le s<1\), gives a valid linear
inequality. The checker chooses rational coefficients from the supplied
point and retains the complete original-coordinate row for each signed
failure. It rounds the square root in the Gram scaling down. This remains
valid for a negative right side since the left side is nonnegative.
There are 72 ordered pairs in \(D_9\) and 56 in \(E_8\); the singleton
in the second frame supplies no ordered pair in its own component.
