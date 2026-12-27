# The high-order ridge in the original second-edge marginals

Write \(M=N_{D_9}\), \(w=\tanh(L_2/2)\), \(t=\tanh L_2\),
\(\rho=\operatorname{sech} L_2\), and \(x\) for the second axial
height. In the joint law on edges two and four, the left component
consists exactly of the occurrences where the second wall has a
nonzero projection to the retained normal span. Let \(T\) be its
mass. This component gives \(R=\int_T\rho\) and
\(S=T-\int_T t^2=\int_T\rho^2\). Both finite attachment types are
tilted. Thus \(P=M-T\) counts precisely the pure dotted occurrences.
The tilted dotted mass is \(J=T-m_{2,0}-m_{6,0}\).
[Angle-law identification](compact_d9_mask_angle_gluing.md) ·
[Finite attachments and masks](compact_d9_opening_rows.md)

Write \(\rho_L(m)=(1/\sqrt8)/(\cos(\pi/m)+1/2)\) for the long
attachment and \(\rho_F(m)=(1/\sqrt{32})/(\cos(\pi/m)+1/4)\) for
the fork. Both decrease with \(m\). Choose rational values with
\(\rho_L(71)<a<\rho_L(70)\) and \(\rho_F(4)\le b<a\). Set
\(H(\rho)=(a-\rho)(\rho-b)\). On every finite long attachment with
\(m\le70\), and on every possible fork, \(H\le0\). On a long
attachment with \(m\ge71\), \(\rho_L(\infty)<\rho\le\rho_L(71)\);
hence \(H\le A\) with a rational positive bound computed from these
interval endpoints. On the tilted dotted occurrences use
\(H\le D=(a-b)^2/4\). The unconditional tilt moment therefore gives
\[
 m_{L,\ge71}\ \ge\ [ -S+(a+b)R-abT-DJ ]/A.
\]
The [whole-ridge comparison](compact_d9_second_bond_gap.md) gives a
gap \(x-w>1/50\) on that high-order long attachment and eliminates all
high-order forks. It gives \(x-w\ge\rho(w-21/50)\) on the pure
dotted part. Elsewhere the gap is nonnegative.

For a lower bound \(B\le\int_P\rho(w-21/50)\) we may use the
constant from the ridge comparison times \(P\). A second choice comes
from \(w(\rho)=\sqrt{(1-\rho)/(1+\rho)}\). The measured lower
bound \(t^2\ge64/79\) implies \(0\le\rho<1/2\), on which
\(w''=w(1-2\rho)/(1-\rho^2)^2\ge0\). Take a tangent of this
convex function and multiply by \(\rho\) before integrating.
The two moments on \(P\) are \(M-2Y-R\) and
\(M-\int t^2-S\) in original coordinates. Every rational tangent
point from the checker gives two valid original-coordinate rows
\[
 X-W\ge B,\qquad 50A(X-W-B)+S-(a+b)R+abT+DJ\ge0 .
\]
These inequalities include the cases where the displayed high-mass
bound is nonpositive. No conditional half-edge mass is guessed.

Eliminating the high forks also caps \(w\) on the entire finite
unshared event by the larger of \(w_F(70)\) and \(w_L(\infty)\).
Use the sharper \(w_L(5)\) cap on the finite shared mask, and the
parent's \(249/250\) on the dotted event. Their mass-weighted sum
is an upper bound on the original \(W\). The same intervals give
linear bounds on the actual tilt moments \(R\) and \(S\).
