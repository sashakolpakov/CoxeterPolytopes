# A common five-node path cannot realize the four deletions

At two \(D_9\) ends of a [selected diameter](compact_diameter_pair.md)
in a compact Coxeter nine-chamber, the preceding
[overlap](compact_d9_overlap.md) and
[four-deletion estimates](compact_d9_four_deletions.md) imply
\[
             \cosh^2\Delta\le375/2
       \quad\Longrightarrow\quad
             \text{at least six walls are common}.
\]
We prove the last step here. The reductions use the inherited marked
endpoint estimates and await independent review.

## The two paths and the energy cost

Suppose exactly five walls are common. Use the notation of the
[four-deletion proof](compact_d9_four_deletions.md), in particular
\(n_i,m_j\) for the original outward unit normals at \(p,q\),
\(h_i=-q\cdot n_i\) and \(Q=\cosh^2\Delta-1\le186.5\).
Up to leaf exchange the common path, listed in order at either end,
is one of
\[
 \begin{array}{c|c|c}
   &\text{path}&\text{missing indices}\\ \hline
 A&4,5,6,7,9&1,2,3,8\\
 B&3,4,5,6,7&1,2,8,9 .
 \end{array}
\]
Call the identifications aligned when these lists correspond in
order and reversed otherwise. In the mixed case take \(A\) at \(p\).
All height comparisons can also be used in the other orientation.

On \(A\), if \(h_3\ge a,\ h_8\ge b,\ h_2\ge z\), the energy formula
and \(h_1+h_2\ge2.72\) give
\[
 Q\ge 2\big((2.72+a+b/2)^2+(z+a+b/2)^2+(a+b/2)^2\big)+3b^2 .
\]
On \(B\), if \(h_2\ge a,\ h_8,h_9\ge b\), use \(h_1>1\) to get
\[
 Q\ge 2\big((1+a+b)^2+(a+b)^2\big)+12 b^2 .
\]
Each of the following lower bounds already gives \(Q>186.5\)
by direct substitution. Every terminating decimal denotes a rational.

| Path | \(a\) | \(b\) | \(z\) |
|---|---:|---:|---:|
| \(A\) | 2.40 | 2.91 | 1 |
| \(A\) | 3.11 | 2.40 | 1 |
| \(A\) | 2.30 | 2.91 | 1.39 |
| \(A\) | 2.08 | 3.28 | 1 |
| \(B\) | 2.30 | 3.11 | |
| \(B\) | 3.11 | 2.30 | |

## Boundary heights

For a missing \(i\) with one shared neighbor, let \(s\) be the
neighbor's image at \(q\). Retain
\[
 \beta_j=-n_i\cdot m_j,\qquad h_i^2=\beta^\mathsf{T}C\beta-1,\qquad
 Z_1=\sqrt2\sum_{j=1}^7\beta_j+(\beta_8+\beta_9)/\sqrt2 .
\]
Here \(C\) is the inverse unit Gram of \(D_9\) and
\(\beta_s=1/2\). Another contact is heavy, of magnitude at least
\(1/\sqrt2\). The first entering wall \(W_q\) at \(q\) has
[speed](compact_d9_overlap.md#heights-at-the-other-end)
\(1/\sqrt2<t\le\sqrt{79/128}<.786\). It differs from \(n_i\), and
\[
              -n_i\cdot W_q=(t h_i-Z_1)/\sqrt{1-t^2}\ge0.
\]

For \(s=3,4\) we have the following estimates.

* With at least three positive contacts, \(h_i>2.43\). A heavy
  stem gives \(Z_1\ge1+3/(2\sqrt2)\). A heavy leaf with two
  positive stems gives \(Z_1\ge1/2+\sqrt2\). With both leaves
  positive and one heavy use
  \(h_i^2\ge2.25+1.125+.5+3.5/\sqrt2+1/\sqrt2+.5-1\).
* Suppose only the heavy contact and the simple one at \(s\)
  are present. At stem 1 the heavy contact would give
  \(h_i^2-Z_1^2=(s-3)/2\le1/2\), whereas
  \(h_i^2-Z_1^2\ge(49/79)Z_1^2>1/2\).
  At a stem \(j\ge2\),
  \(h_i^2\ge s/2+1+2\sqrt2\).
  At a leaf an order-four contact gives the affine fork on
  \(n_i,6,7,8,9\), since \(s\) lies outside that fork. Thus
  \(h_i^2\ge s/2+4.5(.809)^2+s(.809)-1\), using
  \(\cos(\pi/5)>.809\).

Consequently \(s=4\) gives \(h_i>2.40\) and \(s=3\) gives
\(h_i>2.30\). If \(s=3\) and \(h_i<2.40\) the heavy contact
is at a stem, so \(Z_1\ge1+1/\sqrt2\).
For \(s=6,7\) with a heavy contact at a leaf, we have
\[
 h_i^2\ge s/2+2.25+s/\sqrt2-1,
 \qquad h_i>2.91\ \ (s=6),\qquad h_i>3.11\ \ (s=7).
\]

## Forcing heavy contacts

The following applications of compactness only use original walls.
A simply laced cycle is affine, as is a four-leaf star or a tree
with two degree-three nodes connected by a path and two simple
leaves at each end. In the latter two cases use coefficient one
along the central path, including its ends, and \(1/2\) on the
leaves. For a cycle use constant coefficients. These give positive
null vectors for the indicated unit Gram matrices. In particular
an extra bond between two neighbors of one node cannot be simple.

Whenever one of the missing \(n_i\) attaches to the shared node
\(m_7\), it must have a heavy contact at a missing leaf of \(q\).
Indeed, in the applications here \(m_6\) is shared and perpendicular
to \(n_i\). Unless \(n_i\) contacts one of \(m_8,m_9\), the three
neighbors of \(m_7\) at \(q\) together with \(n_i\) give a
four-leaf star. A simple contact makes a triangle. Hence
\(h_i>3.11\).

* On aligned \(A,A\), node 8 maps its shared neighbor to 7
  and node 3 maps its neighbor to 4. The first \(A\) row
  contradicts the resulting \(h_8>3.11,\ h_3>2.40\).
* On reversed \(A,B\), node 3 maps its neighbor to 7 and
  node 8 maps its neighbor to 4. This gives the second \(A\) row.
* On \(B,B\), the neighbors of \(2,8,9\) map to \(3,7,7\)
  when aligned and to \(7,3,3\) when reversed. These give the
  two \(B\) rows.

For aligned \(A,B\), \(n_8\) attaches to \(m_6\). Without a
contact to \(m_8,m_9\) we have two forks at 6,7 with leaves
\(m_5,n_8\) and \(m_8,m_9\). A simple contact to either leaf
makes a four-cycle, so a heavy contact gives \(h_8>2.91\).
The shared neighbor of \(n_3\) maps to 3, forcing \(h_3>2.30\).
By the first and third \(A\) rows we must have
\(h_3<2.40,\ h_2<1.39\).

The [small-height classification](compact_d9_overlap.md#at-most-one-small-height)
now forces \(n_2=W_q\). Its other alternative, a sole leaf
contact \(c\ge\cos(\pi/5)\), gives
\(h_2^2=4.5c^2-1>1.39^2\).
Use \(i=3\) in the first entering wall formula. Since \(n_2,n_3\)
are adjacent at \(p\),
\[
 .786(2.40)>t h_3=Z_1+\sqrt{1-t^2}/2
                 \ge1+1/\sqrt2+\sqrt{49/128}/2,
\]
which is impossible.

## Reversed \(A,A\)

Now \(n_3\) attaches to \(m_9\), and \(n_8\) to \(m_5\).
If \(n_8\) and \(m_8\) are perpendicular the shared path together
with these two walls has forks at 5 and 7, with two leaves at
each end. A simple contact makes a five-cycle through \(5,6,7\).
Order four makes the affine path \(m_5,n_8,m_8,m_7,m_9\) with
orders \(3,4,3,3\), whose leading Gram determinants are
\(1,3/4,1/4,1/16,0\). Thus \(v=-n_8\cdot m_8>.809\), and
\[
          h_8^2\ge4.5v^2+5v+1.5>2.91^2 .
\]
The [shared component estimate](compact_d9_four_deletions.md#heights-and-the-position-of-shared-neighbors)
gives \(h_3>2.08\). The first and fourth \(A\) rows imply
\(h_3<2.40\) and \(h_8<3.28\). In particular \(v<1\).
Any further positive contact of \(n_8\) would be at \(1,2,3\),
adding at least \(.5+1+v\) to the last lower bound, contradicting
\(h_8<3.28\).

Let \(\alpha,\beta\) be the contact vectors of \(n_3,n_8\) at \(q\)
and \(e_j\) the coordinate columns. Thus
\(\beta=v e_8+e_5/2\) and \(\alpha_9=1/2\).
Besides 9, \(\alpha\) has just one positive contact. Indeed a
heavy stem and a second positive stem give
\(Z_1\ge1+3/(2\sqrt2)\), and a simple contact at 8 makes the
four-cycle on \(n_3,m_8,m_7,m_9\). A heavy contact at 8 with
another positive stem gives the two-leaf bound \(h_3>2.43\).
The sole extra contact cannot be at 1 since then \(h_3^2=Z_1^2\).
At 2 or 3, order four makes an affine star with the adjacent stems.
Order at least five at 3 gives
\(h_3^2\ge6(.809)^2+3(.809)+.125>2.40^2\).

As \(n_3\perp n_8\), resolution in the \(q\) frame gives
\[
 \alpha^\mathsf{T}C\beta=h_3h_8,\qquad
 (\alpha-\beta)^\mathsf{T}C(\alpha-\beta)=2+(h_3-h_8)^2 .
\]
There are two remaining cases.

* If \(\alpha=c e_8+e_9/2\), then \(1/\sqrt2\le c<1\), since
  \(h_3^2=4.5c^2+3.5c+.125\). Hence \(|c-v|<.293\).
  The second displayed product equals
  \(1.125+4.5(c-v)^2-1.5(c-v)<2\), a contradiction.
* If \(\alpha=c e_2+e_9/2\), then \(c>.809\) and
  \(h_3^2=4c^2+2c+.125\). Squaring gives
  \(h_3>2c+.46,\ h_8>2v+1.25\). But
  \[
   (2c+.46)(2v+1.25)-\alpha^\mathsf{T}C\beta
       =(2c-.83)v+.5c-.675>0,
  \]
  using \(\alpha^\mathsf{T}C\beta=2cv+2c+1.75v+1.25\).
  This contradicts the first displayed product.

Both orientations of every path pair have now been excluded.
The argument leaves up to three missing walls per endpoint and
does not give a dimension bound.
