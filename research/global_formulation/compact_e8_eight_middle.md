# A pure order-eight long tip forces a disjoint middle opening

Take a marked \(E_8+A_1\) end of a compact Coxeter nine-polytope.
Number the component from zero, with long and middle tips 4 and 6.
Assume the wall \(W\) closing the long tip has sole contact
\(\cos(\pi/8)\) at 4 among the original nine normals. Let \(K\)
be the singleton length and \(n,n'\) its two end walls. We prove
that the middle closer \(T\) cannot meet the released wall at a
finite angle. The [earlier height comparison](compact_height_certificates.md#the-e_8a_1-case)
handles \(\operatorname{sech} K\le15155/16384\). What follows uses only
the complementary range, with equality allowed. Independent review
of this argument and its inputs is pending.

Put \(k=4\cos^2(\pi/8)=2+\sqrt2\). The
[singleton argument](compact_walls/e8_singleton_length.md) gives
\(\sqrt{k-1}\sinh K=1/2\), since the left side is the positive contact
of \(W\) with \(n'\) and is strictly below \(1/\sqrt2\).

## Two contacts of the middle closer

Let \(C\) be the inverse unit Gram in component numbering. Write
\(a=-T\cdot n_6\), \(b=-T\cdot n\), \(P=-T\cdot p\) at the original
vertex \(p\). Apart from the released wall the possible \(E_8\)
contacts of \(T\) are [none or one simple bond](compact_e8_tip_residual_ratio.md#middle-tip)
at \(j=4,5,7\) of the retained \(D_7\). Indeed its inverse diagonal
entries are at least two, and only these three are below four.
Two contacts would give a nonpositive Schur pivot. The
[heavy contact rule](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8)
therefore forces \(a\ge1/\sqrt2\). In particular \(T\ne W\).
Also \(T\ne n'\) since \(T\) retains \(n\).

Put \(B=(C_{jj}-C_{6j}^2/8)/4\) and take all terms involving \(j\)
to be zero if absent. By the [two-end identities](compact_e8_two_end.md),
\[
 A=(8a+C_{6j}/2)/\sqrt8,\qquad B+b^2<1,\qquad
 P^2=A^2+B+b^2-1.
\]
The two quantities
\[
 u=-T\cdot n'=P\sinh K-b\cosh K,\qquad
 v=-T\cdot W=\sqrt{k-1}\,P-\sqrt{k}(2a+C_{4j}/4)
\]
must be zero, a cosine \(c_l=\cos(\pi/l)\) with integer \(l\ge3\),
or greater than one. For the second formula use \(C_{46}=4\) and
\(W\perp n\). Assume \(a=c_m\) for some integer \(m\ge4\).

* **No attachment.** Eliminating \(P\) gives
  \[
    t^2:=u^2+b^2+2ub\cosh K=(8a^2-1)/(4(k-1))<1.
  \]
  At least one of \(u,b\) vanishes since two positive contacts are
  each at least \(1/2\). Thus \(t^2\) must be a squared contact.
* **Attachment at 4.** Here \(C_{64}=C_{44}=4\). Since \(P<A\),
  \[
   v<\sqrt{2(k-1)}(2a+1/2)-\sqrt{k}(2a+1).
  \]
  This increases with \(a\) and is negative even at one.
* **Attachment at 5 or 7.** The respective pairs \((C_{6j},C_{4j})\)
  are \((14,8),(10,6)\). Both give \(B=7/8\), hence \(b=0\). For
  \(z=2a+C_{6j}/8\),
  \[
   v=\sqrt{k-1}\sqrt{2z^2-1/8}-\sqrt{k}(z+1/4).
  \]
  Its derivative in \(z\) exceeds \(\sqrt{2(k-1)}-\sqrt{k}>0\).

## Gaps in the angle spectrum

Each table entry gives the complete range of integer orders \(m\)
for which the indicated quantity falls strictly between \(c_l\)
and \(c_{l+1}\), with \(c_2=0\). Empty cells contain no order.

| Quantity | \(l=2\) | \(l=3\) | \(l=4\) | \(l=5\) |
|---|---:|---:|---:|---:|
| \(t\), no attachment | | 4–5 | 6–10 | \(\ge11\) |
| \(v\), attachment at 5 | | 4–5 | 6–12 | \(\ge13\) |
| \(v\), attachment at 7 | 4 | \(\ge5\) | | |

The [rational checker](../../scripts/check_compact_e8_eight_middle.py)
compares only the endpoints of the increasing functions, using
\(a=1\) for the unbounded tails. For the first row it squares both
nonnegative sides. It encloses each \(c_l\) by testing positive
definiteness of the tridiagonal matrix with diagonal \(2x\) and
off-diagonal \(-1\) on \(l-1\) nodes. Its eigenvectors have entries
\(\sin(ij\pi/l)\) for \(1\le i,j<l\), so the test is equivalent
to \(x>c_l\). All radicals use rational bounds checked by squaring.

These contradictions exclude every finite middle order. Compactness
rules out a parallel pair. The remaining disjoint opening requires
a separate argument.
