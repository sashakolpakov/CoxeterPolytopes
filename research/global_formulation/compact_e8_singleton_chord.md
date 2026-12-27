# The three tips and the hub at a short \(E_8\) edge

Take an \(E_8+A_1\) end \(p\) of a selected diameter pair in a
compact hyperbolic Coxeter nine-polytope. Let \(p'\) be the other
endpoint of its singleton edge, of length \(K\), and let \(n,n'\)
be its two end walls. Put \(s=\tanh K\), \(v=\sinh K\).
Under the [marked height](compact_surviving_openings.md) and
[tip comparisons](compact_tip_lengths.md), we obtain
\[
                              s>2/25 .
\]
Moreover for \(s\le9/100\) each of the three tip directions at
\(p,p'\) has a **common closer**. Each such wall contacts precisely
one of \(n,n'\), by a simple bond. All three consequently have
the same squared \(E_8\) projection \(1+1/(4v^2)\).
The choice of contacted end may depend on the tip. Independent review
of the argument and its geometric inputs is pending.

## A lower bound when the two closers differ

Use the same opposite diameter endpoint \(q\) throughout, with
\(F(Y)=-q\cdot Y/\cosh d(p,q)\). In the component numbering the hub
is 0, and the long, middle and short tips are 4, 6 and 7. At both
ends of the singleton edge the unit inward tangents \(d_i\) for the
eight old directions coincide. Write
\[
 X_i=-F(d_i),\qquad x=F(n),\qquad a=\sqrt{1-x^2},\qquad
 H=F(p')=\cosh K-x\sinh K .
\]
The [singleton inequalities](compact_tip_lengths.md#three-tip-bounds-at-an-e_8a_1-end)
give \(\tanh(K/2)\le x\le s\), so
\(\sqrt{1-s^2}\le H\le1\) and \(a\ge\sqrt{1-s^2}\).
The norm of the projected tangent vector in \(E_8\) is strictly
below \(a\). Thus every positive weighted sum of \(X_i/a\) is less
than the norm of the corresponding sum of \(d_i\).

Whenever the closers on an old direction \(i\) are distinct, the
[chord comparison](compact_d9_four_chord.md#height-comparison) gives
\[
 \frac{X_i}{a}\ge X_i\ge
 \frac{1+H}{2}-\sqrt{\frac{\cosh K-1}{2}+\frac{(1-H)^2}{4}}
 >.952\qquad (s\le.09).
 \tag{1}
\]
Indeed both sets of eight retained spherical normals span the
orthogonal complement of the corresponding vertex and \(d_i\),
as required by that proof. For the numerical bound use
\(H\ge\sqrt{1-.09^2}\) and \(\cosh K\le1/\sqrt{1-.09^2}\).

## Upper bounds from the three tips

For \(s\le s_0\), set \(a_0=\sqrt{1-s_0^2}\), \(v_0=s_0/a_0\).
The [three tip bounds](compact_tip_lengths.md#three-tip-bounds-at-an-e_8a_1-end)
give \(X_i/a\) at least the smaller of
\[
  \frac{1-.84v_0/a_0}{\sqrt{1+4v_0^2}},\qquad
  \sqrt{1+c_i^2 v_0^2}-c_i v_0/a_0 ,
 \qquad c_4=c_6=1,\quad c_7=\sqrt5/2 .
\]
Both expressions decrease when \(v_0\) increases and \(a_0\) decreases.
Let \(C\) be the inverse unit Gram of \(E_8\), so
\(d_i\cdot d_j=C_{ij}/\sqrt{C_{ii}C_{jj}}\).

For \(s\le.09\) the long and middle normalized heights exceed .909.
Since \(|d_4+d_6|<1.848\), both are below .939. Also
\[
 |.4d_4+.2d_6+.4d_7|<.9245<.6(.909)+.4(.948).
\]
Thus all three normalized heights are below .948.

For \(s\le.08\) the long and middle normalized heights exceed .9205
and the short one exceeds .9139. Here
\[
 |.48d_4+.36d_6+.025d_7+.21d_0|
              <.84(.9205)+.025(.9139)+.21(.942).
\]
Consequently \(X_0/a<.942\).

## Restrictions on a common closer

By (1) we have a common closer \(T\) for each tip when \(s\le.09\),
and also for the hub when \(s\le.08\). Put \(b=-T\cdot n\),
\(u=-T\cdot n'\), \(\beta_j=-T\cdot n_j\) on \(E_8\) and
\(D=\beta^\mathsf T C\beta-1\). The squared projection on the seven
retained old normals is \(B\). The [two-end identities](compact_e8_two_end.md)
give
\[
 Dv^2=b^2+u^2+2bu\cosh K,\qquad
 B+\max(b,u)^2<1,\qquad b+u>0 .
\]
We exclude both positive contacts and any multiple bond to an end wall.

If \(B=0\), decompose
\(T=\sqrt D\,Y+\sqrt{D+1}\,d_i\), where \(Y\) is a unit point
of the singleton edge. As \(F(Y)\ge a\),
\[
 \frac{X_i}{a}\ \ge\
 \frac{1-F(T)/(a\sqrt D)}{\sqrt{1+1/D}} .
\]
Two positive contacts give \(D\ge1/v^2\), so using \(F(T)\le.42\)
the right side exceeds .957 at \(s\le.09\). If one contact is
at least \(1/\sqrt2\), then \(D\ge1/(2v^2)\) and the
[multiple-bond estimate](compact_walls/diameter_walls.md) gives
\(F(T)\le1/\sqrt{10}<.3163\). The right side now exceeds .951.
Both contradict the normalized upper bounds.

If \(B>0\), take the end with the larger contact \(b_*=\max(b,u)\).
Use its actual lateral endpoint in direction \(d_i\), with last
pivot \(\mu^2=1-B-b_*^2\). The [endpoint comparison](compact_tip_lengths.md#three-tip-bounds-at-an-e_8a_1-end)
gives
\[
 X_i/a\ge\sqrt{1+z^2}-z/a,\qquad z=\mu/\sqrt{D+b_*^2}.
\]
Indeed the cosine and sine of the hyperbolic edge length are
\(\sqrt{D+1-B}/\mu,\sqrt{D+b_*^2}/\mu\), and the initial
height is at least \(a\). This proof also applies at the hub.
At any tip \(B\ge7/16\), and at the hub \(B\ge1/4\), from the
retained inverse diagonals and the least nonzero contact \(1/2\).
If both contacts are positive use \(D\ge1/v^2,\ b_*^2\ge1/4\).
If one is multiple use \(D\ge1/(2v^2),\ b_*^2\ge1/2\).
Either way,
\[
 z\le(\sqrt5/4)v\quad\text{at a tip},\qquad
 z\le v/\sqrt2\quad\text{at the hub}.
\]
Thus \(1-z/a>.948\) at the tips for \(s\le.09\), and
\(1-z/a>.942\) at the hub for \(s\le.08\). Again both are impossible.
This leaves exactly one simple bond, proving the three-tip assertion.

In particular at the long tip \(B\ge3/4\) for any retained
attachment by the inverse diagonal there. The simple end contact
therefore forces \(B=0\). Writing \(g\) for the released contact,
we have \(4g^2=1+(1-s^2)/(4s^2)>4\) for \(s\le.09\).
Consequently **every finite long opening requires \(s>.09\)**.

## The hub spectrum

Assume \(s\le.08\). At the hub the same conclusion and the
[earlier strict bound](compact_tip_lengths.md#the-singleton-cannot-be-too-short)
\(s>.077\) give
\[
     39.8125\le J:=\beta^\mathsf T C\beta
                  =1+\frac{1-s^2}{4s^2}<43,\qquad B<3/4 .
\]
The diagonal and the hub row of \(C\) are respectively
\((60,40,24,12,4,28,8,16)\) and \((60,48,36,24,12,40,20,30)\).
The retained inverse diagonals after removing the hub are
\((8/5,12/5,12/5,8/5,4/3,4/3,1)\).
By the [heavy contact rule](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8),
at least one old contact has magnitude at least \(1/\sqrt2\).

* At the hub itself, a contact of order at least six or disjoint
  gives \(J\ge45\). Order five alone gives
  \(60\cos^2(\pi/5)<39.8125\), and any further contact pushes it
  above 43 by the hub row. Order four would require orthogonality
  to all three old neighbours, since \(30+30/\sqrt2>43\).
  But then \(T,0,1,5\) give a parabolic star with positive Gram
  null vector \((1/\sqrt2,1,1/2,1/2)\).
* Otherwise a heavy contact occurs away from the hub. It occupies
  at least \(1/2\) of the retained cost, so it is the only retained
  contact. It must be of order four at 5 or 6, or order four or
  five at 7, by \(B<3/4\). Without a hub contact the resulting
  \(J\) is at most 28. With a simple hub contact, the choices
  5 and 7 give at least \(15+14+40/\sqrt2\) and
  \(15+8+30/\sqrt2\), respectively, both above 43.
  The remaining choice 6 gives \(15+4+20/\sqrt2<39.8125\).

This exhausts the hub possibilities. The
[arithmetic checker](../../scripts/check_compact_e8_singleton_chord.py)
verifies the scalar bounds, the weighted norms and the inverse data.
It uses rational square-root enclosures and the same cosine bounds
as the finite middle calculation. The result leaves larger singleton
lengths open and changes no registered model or accepted bound.
