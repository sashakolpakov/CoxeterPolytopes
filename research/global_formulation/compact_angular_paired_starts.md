# Two singleton directions across one edge

Use a compact hyperbolic Coxeter chamber in dimension nine or ten.
Use the same comparison in dimension eight for the control. The
[generator](compact_angular_paired_starts.py) uses the original
walls, one incenter and the [partition measurements](compact_angular_rank_parts.md).
It retains all labels, all distances and the 26 free feature
prices. Nothing here assumes an upper bound on the number of facets.

## The two walls at the far ends

Let \(p,q\) be adjacent unit vertices. Write \(H,J\) for their
heights and \(X,Y\) for the axial heights of this edge at the
two ends. Set
\[
 W=H^2-X^2=J^2-Y^2,\qquad C=-p\cdot q=(HJ+XY)/W .
\]
These are the usual edge identities for the common center.
Mark any isolated wall \(i\) at \(p\) retained on the edge and
any isolated wall \(j\) at \(q\) retained there. They may differ.
Suppose first that both marks are [native](compact_angular_native.md).
This means that on releasing the marked wall the new wall is
also isolated at the new vertex. Write \(L,L'\) for the two
lengths on releasing the marks, and \(D,D'\) for the sums of
the two squared axial heights along these respective edges.

Write \(n_i,n_j\) for the marked outward unit normals. Put
\(S=\sinh L\) and \(S'=\sinh L'\). The two new normals are
\[
 m=p S-n_i\cosh L,\qquad m'=q S'-n_j\cosh L'.
\]
Indeed the new wall is perpendicular to all the remaining walls
at its endpoint, and the signs follow from the original inequalities.
The two formulas are in the same Lorentz space. Both marks
are perpendicular to both \(p,q\). If \(i\ne j\), the two marked
normals are perpendicular as well. Thus \(-m\cdot m'=CSS'>0\).
The new normals are distinct, so \(CSS'\ge1/2\) by the Coxeter
contact gap for original walls, including disjoint walls.
If \(i=j\), the two new normals cannot agree, since projecting
off \(n_i\) would give \(pS=qS'\). Hence
\(CSS'\ge\cosh L\cosh L'\ge1\) by the wall signs.

We obtain the following two comparisons.
\[
 \boxed{\quad W\le a(D+D'),\qquad
           a=2\ \text{if }i=j,\quad a=4\ \text{otherwise}.\quad}  \tag{1}
\]
In fact the endpoint identity \(HS=X_i\cosh L+Y_i\) on the first
marked edge gives \(H^2S^2\le(2+S^2)D\), and similarly at \(q\).
If either cost is at least \(W/2\), (1) follows immediately.
Otherwise Cauchy gives
\[
 CW\le\sqrt{(2H^2-W)(2J^2-W)}
     \le 2\sqrt{(H^2-D)(J^2-D')}.
\]
It follows that \(CSS'W\le4\sqrt{DD'}\le2(D+D')\), as required.

In every comparison pay \(aD\) on a native mark and \(H^2\)
on any other mark at \(p\), and correspondingly at \(q\).
If either mark is nonnative, its payment alone covers \(W\).
One may always use \(a=4\) even for equal walls. We can also
pay different prices at the two ends. For distinct walls the
same proof works with \(2D+8D'\) and its reverse, since
both coefficients are at least two and \(8\sqrt{DD'}\le2D+8D'\).
For equal walls \(C\tanh L\tanh L'\ge1\). From the first
Cauchy inequality, \(\tanh^2 L\le2D/(H^2+D)\), and similarly
at the other end. Thus \(CW\le2HJ\) gives
\(W\le4\sqrt{DD'}\le D+4D'\), and also the reverse.

## Retaining the axial cost

Put \(d=D+D'\), \(P=W+X^2+Y^2\) and \(K=W^2/P\).
When both marks are native, we have
\[
 2d\ge W+K\quad(i=j),\qquad 4d\ge W+3K/8\quad\text{always}.       \tag{2}
\]
Indeed for equal marks the estimate with the hyperbolic tangents
and \(CW\le2\sqrt{(H^2-W/2)(J^2-W/2)}\) gives
\[
 W\le 4\sqrt{DD'}\sqrt{\frac{(H^2-W/2)(J^2-W/2)}
                                  {(H^2+D)(J^2+D')}}
    \le 2d\left(1-\frac W{H^2+J^2}\right).
\]
The last step drops \(D,D'\) from the denominators and uses the
arithmetic mean and \(1/H^2+1/J^2\ge4/(H^2+J^2)\).
Since \(H^2+J^2=P+W\) this proves the first estimate.
For distinct marks we can assume \(d<W/2\), since \(K\le W\).
The proof of (1) gives
\[
 W\le 4d\sqrt{\frac{(H^2-W/2)(J^2-W/2)}
                      {(H^2-D)(J^2-D')}}
 \le 4d\left(1-\frac{W-d}{2P}\right).
\]
Here both denominators are at most \(P\), and each numerator
is smaller than its denominator. Thus
\(4d-W\ge 2d(W-d)/P\ge 3K/8\) by \(W/4\le d<W/2\).

For \(u=0,1/4,1/2,3/4,1\) set \(g=2u-u^2\) and replace
\(K\) on the right by \(gW-u^2(X^2+Y^2)\). The difference
is \((W-uP)^2/P\). At rate two use a nonnative payment
\((1+g)H^2\), and at rate four use \((1+3g/8)H^2\). Either
payment covers its entire demand even if the other end pays
nothing. At \(u=0\) this is the original comparison.

## How many marks have to match?

Let \(r\) be the number of isolated nodes on the common retaining
diagram, after the two exchanged walls are omitted. At the first
vertex let \(s\) count isolated nodes outside the released
component, and at the second let \(t\) have the analogous meaning.
These are two subsets of the same \(r\) nodes. Their intersection
has size at least \(s+t-r\), and we can match \(\min(s,t)\)
marks without requiring them to agree. For each edge, if \(B_p(a)\)
denotes the sum of costs at **all** singleton starts at \(p\), then
\[
 (s+t-r)W\le B_p(2)+B_q(2),\qquad
 \min(s,t)W\le B_p(4)+B_q(4).
\]
The upper sums can include the released direction itself.
In fact match \(e=\max(0,s+t-r)\) identical marks first and
then complete to \(m_*=\min(s,t)\) pairs. In the rate-two
budget each of the remaining pairs pays for at least half of
\(W\). Thus \((e+m_*)W/2\le B_p(2)+B_q(2)\).

At rank partition \(L\) let \(m\) count its ones, \(M_L\)
be its vertex mass and \(x_L,z_L\) be the native forward
squares and common edge masses. Reversal of a native start
preserves \(L\). The sum of the native costs is \(2a x_L\)
and the nonnative mass is \(m M_L-x_L-z_L\). Thus the full
budget equals \(m M_L+(2a-1)x_L-z_L\).

At fixed retaining ranks \(R\) use the oriented price
\(2\min(s,h)-h\) on \(W\), for \(1\le h\le r\). For \(h=r\)
the two prices sum to \(2(s+t-r)\). For smaller \(h\) they
sum to at most \(2\min(s,t)\). Averaging the price for \(h\)
with the price for \(r\) therefore gives a price whose two
orientations sum to at most \(e+m_*\), payable at rate two.
Hence the oriented total in each comparison is at
most twice the sum of the corresponding budgets at the incident
vertices, once per eligible release. An end with \(s=0\)
can be omitted from the costs by using only the paired marks.
For each rank in \(L\), count the maximum number of eligible
releases yielding \(R\) among all types of that rank, and sum
with the rank multiplicities. This gives an upper bound for
the coefficient of the partition budget.

The [two-end measurements](compact_angular_strip_transfer.md)
also give the exact sum of \(W\) for certain pairs of descriptors.
Apply these comparisons directly on each pair, using also
the asymmetric prices on distinct descriptors. At an end
releasing a specified node of type \(T\), at most the multiplicity
of its rank in \(L\) can pay from any one vertex. If both
descriptors agree the measured sum already includes both
orientations and each end budget is used once. For \(E_8+A_1\)
on releasing a node of \(E_8\), the sole singleton is necessarily
native since \(E_8\) cannot extend spherically. Its reverse
retains the very same \(E_8\), so the budget there is exactly
\(2a\) times the energy of the singleton on this ordered pair.

For (2) the same matching gives an additional demand of
\(\alpha K\) with \(\alpha=(13e+3m_*)/16\) at rate two
and \(\alpha=3m_*/8\) at rate four. The former counts one
per identical match and \(3/16\) per remaining match. On a
descriptor pair the measured axial sum is \(x+y\), or \(2x\)
when both descriptors agree and both orientations are counted.
Use the larger nonnative payments just described in place of
the old nonnative mass.

For the rank comparison write \(E_s=2s-r\) and
\(M_s=2\min(s,h)-h\). Add the following oriented demands
to the corresponding original prices times \(W\).
\[
  g(13E_s+3M_s)W/16-2u^2s X^2,\qquad
  3gM_s W/8-3u^2 sX^2/4 .
\]
Indeed \(E_s+E_t\le2e\), \(M_s+M_t\le2m_*\), and
\(\alpha\le\min(s,t)\) at rate two or \(3\min(s,t)/8\)
at rate four. Thus the two extra demands together are at
most twice the linear lower estimate for \(\alpha K\).

The control uses exact field arithmetic for every eligible pair
of marks in the eight-dimensional example and evaluates the
generated rows on its actual measurements. It records which
cases occur. Neither the finite control nor these proposed
inequalities establish a dimension exclusion.
