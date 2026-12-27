# A uniform lower bound on the projection onto three orthogonal closed edges

Let three mutually orthogonal edges at a transverse maximum have closing walls perpendicular to their respective edges. For their span \(W\) and the half-sum and half-difference \(F,D\) of the two ideal endpoint directions, one has
\[
                  \|F_W\|^2+2\|D_W\|^2>477/1000 .
\]
This holds at any dimension and for arbitrary closing distances. In particular a central frame with singleton amplitude \(137/201\) can still fail all three perpendicular closures, even though it has more singleton energy than the earlier amplitude \(7/11\).

Write \(B(U)=\|F_U\|^2+2\|D_U\|^2\) and assume \(B(W)\le b=477/1000\). At a compulsory point of radius \(\rho\) in \(U\subset W\), the [two-end comparison](compact_pure_pair_projection_energy.md) gives \(\rho\le 2\sqrt{B(U)}/(1+B(U))\). To see the applicable range, the denominator bound here is \(1-B(U)/2+3f^2/2\). The resulting upper bound for \(\rho\) increases through \(f=\sqrt{B(U)}\) whenever \(B(U)\le1/2\).

Pick a pair of edges with \(c=s_1s_2\ge1/\sqrt2\), where \(s_i=\sinh L_i\). Such a pair exists by the parabolic-triangle argument. Three lower bounds hold simultaneously. Put \(P=B_1+B_2\), \(K(s)=(\sqrt{1+s}-1)/(\sqrt{1+s}+1)\), \(J(n)=(1-\sqrt{1-n})/(1+\sqrt{1-n})\).

* The two single edges give \(s_i\le2\sqrt{B_i}/(1-B_i)\). With \(z=\sqrt{B_1B_2}\le P/2\) this implies \(c\le4z/(1-P+z^2)\le 2P/(1-P/2)^2\), since \(z^2<1-P\). Inverting gives \(P\ge 2K(c)\). Also \(c\le2b/(1-b/2)^2<5/3\).
* Their compulsory clipped corner has squared norm at least \(n(c)=\min(2c/(1+c),(1+c)/(2c))\), by the [pair calculation](compact_pure_pair_projection_energy.md). Inverting its radius bound gives \(P\ge J(n(c))\).
* The third wall has positive Gram magnitudes \(s_1s_3,s_2s_3\ge1/2\). Hence \(s_3^2\ge1/(4c)\) and \(B_3\ge K(1/(4c))\).

Consequently \(B(W)\ge\max(2K(c),J(n(c)))+K(1/(4c))\). The [interval checker](../../scripts/check_compact_three_pure_projection_energy.py) covers the whole remaining interval by 1,920 adjacent intervals of width \(1/2000\) from \(0.707\) to \(1.667\). On \([l,u]\) it uses \(2K(l)\), \(J(\min(2l/(1+l),(1+u)/(2u)))\), and \(K(1/(4u))\). Every bound is directed outward before comparison with \(477/1000\). The minimum exceeds the assumed upper bound.

For the fixed-time central families with \(a=b=(1+r)/2\), \(r=1/10000\), the squared norm of the finite tangent sum on \(W\) is \((1-r)^2s^2+2r(1-r)\) for singleton amplitude \(s\). This follows by subtracting the core norm \((1-r)^2(1-s^2)\) from the full squared tangent sum \((1+r)^2-2r(1+r)\). Thus \(B(W)\le[(1-r)^2s^2+2r(1-r)+4r(1+r)]/(1+r)^2\). The checker verifies the strict conflict at both amplitudes. This conclusion applies to any actual mark with the stated energy, independently of its singleton orientation; it does not assume all three closing walls in a compact chamber must be perpendicular.
