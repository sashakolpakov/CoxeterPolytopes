# Three missing walls including the long tip and both leaves

Suppose both ends \(p,q\) of the [selected diameter](compact_diameter_pair.md)
have diagram \(D_9\), and \(d=\cosh\Delta\) satisfies \(d^2\le375/2\).
We prove that the missing set at either end cannot be
\(\{1,8,9\}\), with the long tip numbered 1 and the hub numbered 7.
The proof covers both identifications of the shared path and uses the
marked endpoint bounds cited below. It awaits independent review.

## The first closer must be incident to the other end

Assume the missing set at \(p\) is \(\{1,8,9\}\). Write \(n_i,m_i\)
for the unit outward normals at \(p,q\), respectively, and put
\(H=q/d-p,\ F(Y)=-q\cdot Y/d\). In the
[orthonormal stem coordinates](compact_high_second_hub.md#notation-and-two-bounds),
the common stem walls \(n_2,\ldots,n_7\) give
\[
 H=(A,B,B,B,B,B,B,B,C),\qquad
 A^2+7B^2+C^2=1-1/d^2 .
\]
By the [first two edge bounds](compact_mixed_overlap.md#the-two-diagrams-and-the-common-heights)
at this end alone,
\[
 \sqrt2(.716)<A+B,\qquad
 A\le t\le\sqrt{79/128}<.786,\qquad
 W_1=(t p+e_1)/s,\quad s=\sqrt{1-t^2}.
\]
Here \(W_1\) is the pure first closer and \(t\) is its edge tangent.
We have \(A>.77\), since \(A+\sqrt{(1-A^2)/7}\) increases up
through .77 and is below \(\sqrt2(.716)\) there. Thus \(B<.242\),
and \(A-B=2A-(A+B)<2(.786)-\sqrt2(.716)\). In particular
\[
            .37<F(n_1)=(A-B)/\sqrt2<.4.                    \tag{1}
\]

Every original wall missing \(q\) has height above one at \(q\).
For clarity, the [small-height argument](compact_d9_overlap.md#at-most-one-small-height)
for this part only needs that the wall misses \(q\). Its contacts
with the \(D_9\) at \(q\) include a heavy one, of magnitude at least
\(\alpha=1/\sqrt2\), since an indefinite simply laced extension
would contain an affine subdiagram. A heavy contact at a stem
position \(j\ge3\) or a leaf gives squared height at least
\(6/2-1\) or \(4.5/2-1\), respectively, by the inverse Gram.
A heavy contact at 1 or 2 gives first spatial coordinate at least
one. Acuteness against the pure first closer at \(q\) then gives
height at least \(1/.786\), unless it is that closer itself.
The closer has height above one by its first edge tangent
exceeding \(1/\sqrt2\).

But
\[
       -q\cdot W_1=d(t-A)/s<13.7(.786-.77)/.618<1 .
\]
Hence \(W_1\) is incident to \(q\) and \(t=A\).
It is perpendicular to all six common walls, and is a missing
node at \(q\) with no shared neighbor.

The common diagram \(A_6\) is either a six-node stem interval
or a path using one leaf. The latter consists, up to leaf exchange,
of \(3,4,5,6,7,9\). The stem interval \(1,\ldots,6\) is impossible
since at least one of \(1,2,3\) is missing at \(q\), by the same
\(X_2>.716\) bound. If the interval is \(2,\ldots,7\) all three
missing nodes have a shared neighbor. Thus the missing nodes at
\(q\) are \(1,2,8\) and \(m_1=W_1\).

## Contacts with the remote long tip

Let \(x_j=-n_1\cdot m_j\) for \(j=2,8\). Both \(n_1\) and \(m_j\)
attach to the shared path, each by one simple edge. A simple bond
between them would give an induced affine cycle. A finite heavier
bond is impossible by (1), since the
[seven-dimensional ridge estimate](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge)
would imply \(F(n_1)\le1/\sqrt{10}\). Thus each \(x_j\) is zero
or dotted. For a dotted value the foot
\((x_j n_1+m_j)/\sqrt{x_j^2-1}\) belongs to the chamber by the
[common perpendicular argument](compact_pair_deficit.md#the-d_7-intersection).
Since \(F(m_j)=0\), this yields
\[
             x_j\ge1/\sqrt{1-F(n_1)^2}>1.07 .
\]

At least one \(x_j\) must vanish. Indeed put
\(g=-n_1\cdot m_1=1/(\sqrt2 s)>1.1\) and \(b=1.07\).
The remaining shared contact of \(n_1\) is simple at \(m_3\)
or \(m_9\), the two ends of the common path. If both \(x_j\)
are positive, the [opposite-end formula](compact_d9_overlap.md#heights-at-the-other-end)
applied to \(h_1=-q\cdot n_1\) gives
\[
 h_1^2\ge 2g^2+12.5 b^2+1.125-1+6gb+g+5b>30 .
\]
Here the inverse Gram entries between \(1,2,8\) are \(2,1,2\)
in pair order \(12,18,28\). The shared contact contributes at
least \(1.125\) on the diagonal and at least \(g+5b\) in cross
terms. This contradicts \(h_1^2<.4^2(375/2)=30\).

## Neither contact can vanish

Suppose \(x_j=0\) for \(j=2\) or 8. The wall \(m_j\) has one
simple contact at a shared \(n_a\), where
\[
                a\in\{2,7\}\ (j=2),\qquad
                a\in\{3,6\}\ (j=8).
\]
Indeed \(m_2\) attaches to the first node and \(m_8\) to the
penultimate node of \(3,4,5,6,7,9\), which maps onto
\(2,\ldots,7\) in either order. The other possible contacts of
\(m_j\) are \(c=-m_j\cdot n_8\) and \(e=-m_j\cdot n_9\).
At least one is heavy. Both are zero or heavy because each
positive simple contact would again complete a simple cycle.
Set \(L=c+e\ge\alpha\).

Resolve \(m_j=k_j p+Z\) at \(p\). The inverse Gram gives
\[
        2k_j^2=a-2+2aL+8L^2+(c-e)^2,\qquad
        Z_1=(1+L)/\sqrt2 .
\]
On the other hand \(-W_1\cdot m_j\) equals \(1/2\) for \(j=2\)
and zero for \(j=8\). Using \(t=A\) gives the identity
\[
 \frac{(1+L+\sigma)^2}{A^2}=a-2+2aL+8L^2+(c-e)^2,\qquad
 \sigma=\begin{cases}s/\sqrt2& j=2,\\0& j=8.\end{cases}       \tag{2}
\]
In the first case \(7/16\le\sigma<.452\).

For \(a\ge3\) the right side is at least \(1+6L+8L^2\),
which exceeds \((1.452+L)^2/.77^2\) for \(L\ge.707\).
This follows at .707 and by comparison of derivatives thereafter.
Thus \(a=2,\ j=2\).

* If \(L=\alpha\), one contact is zero and the right side of
  (2) is \(4\alpha+9/2<7.4\). The left side is at least
  \((1+.707+7/16)^2(128/79)>7.4\).
* With just one positive contact of larger magnitude we have
  \(L\ge\cos(\pi/5)>.809\). The right side \(4L+9L^2\)
  exceeds \((1.452+L)^2/.77^2\) from .809 onward.
* With two positive contacts \(L\ge\sqrt2>1.414\).
  Already \(4L+8L^2>(1.452+L)^2/.77^2\) from 1.414 onward.

The last two polynomial comparisons also follow at the indicated
left endpoints and by comparison of derivatives. All alternatives
contradict (2), completing the exclusion.
