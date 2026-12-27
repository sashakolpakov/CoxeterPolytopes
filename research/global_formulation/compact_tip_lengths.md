# The two actual end vertices give a common edge-length bound

For the [selected diameter pair](compact_diameter_pair.md), both
permitted links give
\[
                 \sinh L<330
\]
on every incident edge. At an \(E_8+A_1\) end the singleton length
\(K\) satisfies \(\tanh K>.077\). This uses both spherical
replacements of the same seven retained walls whenever the other
end has a small positive contact. The proof covers all facet counts.
It depends on the [wall-height estimate](compact_surviving_openings.md)
and the inherited geometric reductions. Independent review is pending.

## Three tip bounds at an \(E_8+A_1\) end

Use the [polygon coordinates](compact_e7_side_packing.md) with
\(X=X_9=F(n)\), \(a=\sqrt{1-X^2}\), \(s=\tanh K\), \(v=\sinh K\)
and \(Y(u)=p\cosh u-n\sinh u\). The singleton's actual neighbor
and the sign at the other end wall give
\[
       \tanh(K/2)\le X\le s,\qquad F(Y(u))\ge a.
\]
Use \(H=rq-p,\ F(Z)=-rq\cdot Z,\ X_i=H\cdot d_i\)
for inward unit edge directions \(d_i\). For each of the three tips
\(i=4,6,7\), take its actual closer \(T\) at \(p\). Use the
[old inverse Gram coordinates](compact_e8_tip_residual_ratio.md)
and [two-end identity](compact_e8_two_end.md). Thus
\[
    T=\sqrt D\,Y(u)+A d_i+R,\qquad
    R\in\operatorname{span}(E_8-i),\quad
    B=\|R\|^2,\quad \lambda^2=1-B>0,\quad A=\sqrt{D+\lambda^2}.
\]
The two singleton contacts \(b,b'\) are
\(\sqrt D\sinh u,\sqrt D\sinh(K-u)\), with \(0\le u\le K\).
Some contact is at least \(1/2\), so \(D^{-1/2}\le 2v\).

If \(B=0\), the bound \(F(T)\le.42\) gives
\[
                X_i\ge P(a,v):=\frac{a-.84v}{\sqrt{1+4v^2}}.
\]
Indeed \((a-.42y)/\sqrt{1+y^2}\) decreases for \(y=D^{-1/2}>0\).

For \(B>0\) put \(M(a,z)=a\sqrt{1+z^2}-z\), decreasing in
\(z\ge0\). We claim
\[
          X_i\ge M(a,c_i v),\qquad c_4=c_6=1,\quad c_7=\sqrt5/2 .
\]
First, the [side point construction](compact_e7_side_packing.md#a-test-for-any-attached-side-and-a-forced-quadrilateral)
works for each of the three retained sets. With
\(\bar T=(T-R)/\lambda\) and \(\sinh L=\sqrt D/\lambda\),
\[
  Z=\cosh L\,Y(u)+\sinh L\,d_i
    =\operatorname{sech} L\,Y(u)+\tanh L\,\bar T
\]
is future unit and lies on \(T\) and the retained walls.
The term \(-R\) is a nonnegative combination of the retained
normals by the inverse Gram formula, so the second representation
checks every other original wall. Thus \(F(Z)\le1\) gives
\(X_i\ge M(a,\lambda/\sqrt D)\). This suffices for \(B\ge3/4\).

The [complete spherical extensions](compact_e8_tip_residual_ratio.md)
with \(0<B<3/4\) are \(B=1/2\) at 6 and \(B=7/16\) at 7.
If either contact is at least \(1/\sqrt2\), then
\(\lambda/\sqrt D\le\sqrt2\lambda v\le c_i v\).
Otherwise one of the two contacts is \(1/2\), at end \(e=0\) or
\(K\). At that end the same wall \(T\) closes the tip edge.
Indeed the Schur pivot on adding \(T\) to the retained walls and
that singleton is \(\mu^2=1-B-1/4>0\). Projecting an interior
point off the nine normals adds nonnegative multiples by inverse
positivity. After normalization it satisfies all remaining inequalities
strictly, giving the other vertex of that edge.

The edge direction at \(Y(e)\) is the same \(d_i\). Its length
\(L_e\) has \(\cosh L_e=A/\mu\), \(\sinh L_e=\sqrt{D+1/4}/\mu\).
Comparison at this actual vertex gives
\[
  X_i\ge\frac{A F(Y(e))-\mu}{\sqrt{D+1/4}}
      \ge M\!\left(a,\frac{\mu}{\sqrt{D+1/4}}\right)
      \ge M(a,2\mu v).
\]
Now \(2\mu=c_i\) in both cases. We never require \(Y(K)\)
to be a farthest vertex.

## The singleton cannot be too short

Suppose \(s\le.077\), set \(a_0=\sqrt{1-.077^2}\) and
\(v_0=.077/a_0\). Each normalized bound \(P(a,v)/a\) or
\(M(a,c_i v)/a\) increases with \(a\) and decreases with \(v\).
Use \(a\ge a_0,\ v\le v_0\). Then \(X_4/a, X_6/a>.9239\) and
\(X_7/a>.9171\). Yet the [weighted sum of the tip directions](compact_endpoint_scalar_gram_lp.md)
with weights \(1/2,1/3,1/6\) has norm below .9208.
Its product with \(H/a\) is at most that norm since the \(E_8\)
projection of \(H\) has norm below \(a\). The weighted lower bound
is greater than .9227. This proves \(s>.077\).

## Excluding a small neighborhood of every direction

Take \(\epsilon=.078\). Suppose \(\|H-d_i\|\le\epsilon\)
on any \(E_8\) axis. In particular \(0\le X\le\epsilon\).
The inverse Gram gives some \(j\in\{4,6\}\) with
\(d_i\cdot d_j\le.817\). The component of \(H\) transverse to
\(d_i\) within \(E_8\) has norm at most \(\sqrt{\epsilon^2-X^2}\).
The upper bound below increases with the cosine up to .817. Thus
\[
 X_j\le .817+\sqrt{1-.817^2}\sqrt{\epsilon^2-X^2},\qquad
 X_j\ge\min\{P(a,v),M(a,v)\},\qquad v\le\frac{2X}{1-X^2}.
\]
The [arithmetic checker](../../scripts/check_compact_tip_lengths.py)
splits \(0\le X\le.078\) into 78 equal closed intervals. On each
it uses the left end for the upper bound and the right for the lower
bound. The lower exceeds the upper by more than .00094 throughout.
For the singleton itself, \(X\le.42\) immediately suffices.

At \(D_9\) use one-based indices from the long tip. Suppose again
\(\|H-d_i\|\le\epsilon\). The [initial edge estimates](compact_tip_circuits.md)
give \(X_2>.71\). For \(i\ge5\) the upper bound
\(\sqrt{2/5}+\epsilon\sqrt{3/5}<.71\) contradicts this.
For \(i\le4\),
\[
 X_7\le\sqrt{4/7}+\epsilon\sqrt{3/7}<.808,\qquad
 X_8,X_9\le2/3+\epsilon<.79 .
\]
Use the [hub proof through the sole order-five leaf](compact_high_second_hub.md#leaf-replacements).
Those steps require only these three bounds. They leave a hub
contact \(\gamma\ge\cos(\pi/5)\) and either no retained bond,
a simple bond at one leaf, or a simple bond at 1.
The pure case gives \(X_7>.84\). In the single-leaf case the
residual term is supported on coordinates 8 and 9, so its product
with \(H\) is at most \(\epsilon/2\). This is smaller than the
term used in the [single-leaf estimate](compact_high_second_hub.md#large-contact-at-the-hub),
again giving \(X_7>.84\).

With a simple bond at 1, any dotted hub gives \(X_7>.8262\),
already too large. At a finite hub the [earlier table](compact_hub_circuit.md)
gives \(X_7>.79\), excluding \(i\le3\) since
\(\sqrt{3/7}+\epsilon<.79\).
For \(i=4\) we have \(X_1\le.5+\epsilon<.58\).
For a finite hub the ridge gives \(F(W)\le.263\), so at \(i=4\)
\[
 X_7\ge\frac{\sqrt{14\gamma^2+2\gamma-.5}-.263-.58/\sqrt2}
                 {\sqrt{14}\gamma}>.8275
\]
by substitution at .809 and monotonicity to 1.

Finally \(2(1-X_i)>\|H-d_i\|^2>\epsilon^2\) and
\(\tanh(L_i/2)\le X_i\) give \(\sinh L_i<2/\epsilon^2<330\).

## Retained bond orders

In the [whole-ridge test](compact_tip_circuits.md) substitute
\(X\ge s/2>.0385\). With \(\varphi=(1+\sqrt5)/2\),
\(\varphi(\pi/21)^2<.0385\), hence bonds between an \(E_8\)
closer and the old singleton have order at most 20. For an old
component wall and a closer perpendicular to the singleton the
same argument requires
\[
 \max(.24,.0385h)\le\sqrt{1+2h\varphi}\,\pi/m,\qquad h=-p\cdot T .
\]
The quotient is maximal at \(h=.24/.0385\), giving \(m<61\).
Every retained bond of order greater than six is isolated at the
new vertex. Thus the overall retained order bound is 60 on the
\(E_8+A_1\) side. This does not assert the same restriction on
an arbitrary released contact. At \(D_9\) the previous bound 27
still applies.
