# Four missing walls at each of two \(D_9\) ends

Suppose both ends \(p,q\) of the [selected diameter](compact_diameter_pair.md)
in a compact Coxeter nine-chamber have diagram \(D_9\), and that
\(\cosh^2\Delta\le375/2\). The [first overlap estimate](compact_d9_overlap.md)
leaves at most four missing walls at each end. If there are exactly
four, the following argument forces the common diagram to be \(A_5\).
At either end the missing set, up to exchanging the two leaves, is then
\[
                  \{1,2,3,8\}\quad\text{or}\quad\{1,2,8,9\}.
\]
This is a necessary restriction conditional on the cited reductions.
The two orientations may give different missing sets.

## Heights and the position of shared neighbors

Number the stems from 1 to 7, with 7 the fork and 8,9 the leaves.
Use outward unit normals \(n_i,m_j\) at \(p,q\), respectively.
Let \(I\) be the missing set at \(p\), meaning those indices \(i\)
for which \(n_i\) does not occur at \(q\), and define \(J\) in the
reverse direction. The five common physical walls give isomorphic
induced diagrams. Write \(d=\cosh\Delta\), \(h_i=-q\cdot n_i\);
these heights are positive on \(I\) and vanish elsewhere.

The inverse unit Gram \(C\) has \(C_{ij}=2\min(i,j)\) on the stems,
\(C_{ij}=i\) for stem \(i\) and leaf \(j\), and leaf entries \(4.5\)
on the diagonal and \(3.5\) off it. Thus with
\[
 S_l=\sum_{i=l}^7 h_i+(h_8+h_9)/2,\qquad
 Q=d^2-1=h^\mathsf{T}C h=2\sum_{l=1}^7 S_l^2+h_8^2+h_9^2,
\]
we have \(Q\le186.5\). We use terminating decimals as rationals.
Call a missing node a boundary node if it has a shared neighbor.
The [small-height estimate](compact_d9_overlap.md#at-most-one-small-height)
gives \(h_i\ge1.72\) at all missing nodes except
possibly one. Any exception has \(h_i>1\) and is not a boundary node.

At least one of \(1,2,3\) is missing in each frame. Indeed in the
[orthonormal stem coordinates](compact_high_second_hub.md#notation-and-two-bounds)
the tangent vector \(H=q/d-p\) has squared norm below one. If
\(1,2,3\) were shared then \(H_1=H_2=H_3=H_4\), inconsistent
with \(X_2=(H_1+H_2)/\sqrt2>.71\) from the
[first edge estimates](compact_tip_circuits.md#all-eighteen-first-edges-have-sinh-l800).
Some node of index at least 5 is also missing. Otherwise \(H\)
is supported on its first four coordinates, implying
\(X_7\le\sqrt{4/7}\) and \(X_8,X_9\le2/3\) by Cauchy.
This contradicts the [fork dichotomy for both kinds of second opening](compact_second_pair.md#the-long-attachment).

For a boundary node \(i\), put \(\beta_j=-n_i\cdot m_j\).
Each shared neighbor maps to a simple contact \(1/2\), and there
is a heavy contact \(\beta_j\ge1/\sqrt2\) with some \(j\in J\)
by the [other-end estimates](compact_d9_overlap.md#heights-at-the-other-end).
We use
\[
 h_i^2=\beta^\mathsf{T} C\beta-1,\qquad
 .786 h_i>Z_1=\sqrt2\sum_{j=1}^7\beta_j+(\beta_8+\beta_9)/\sqrt2 .
\]
The latter comparison uses acuteness with the first entering wall
at \(q\). This wall has a single dotted contact and so differs
from \(n_i\). All omitted contributions to the quadratic form
are nonnegative.

* A shared neighbor mapped to a stem and a heavy contact with a stem
  give \(Z_1\ge1+1/\sqrt2\), hence \(h_i>2.17\).
* Two shared neighbors give \(h_i>2.17\). For a heavy stem,
  two simple contacts suffice in \(Z_1\). For a heavy leaf and
  two simple stem contacts, \(Z_1\ge 1/2+\sqrt2\), giving even
  \(h_i>2.43\). For a heavy leaf, a simple leaf and a simple stem,
  \[
  h_i^2\ge 2.25+1.125+.5+3.5/\sqrt2+1/\sqrt2+.5-1>2.43^2.
  \]
  In particular when at most one leaf is shared at \(q\), two
  shared neighbors always give \(h_i>2.43\), since a heavy stem
  then gives \(Z_1\ge1+3/(2\sqrt2)\).
* A shared neighbor belonging to a common component on at least
  three nodes gives \(h_i>2.08\). Its image cannot be node 1,
  because that would require \(1,2,3\) shared at \(q\).
  If its image is a stem \(s\ge2\), only a heavy leaf needs
  checking. With another contact the preceding two-simple-contact
  estimates apply using \(1/2\) as a lower bound on the third
  contact. With no other contact and \(s\ge6\), use
  \(h_i^2\ge 2.25+s/2+s/\sqrt2-1\).
  For \(2\le s\le5\) a double bond at the leaf makes an affine fork
  with \(6,7,8,9\), excluded by compactness. Along the path from
  that leaf to 7 take coefficients one, with \(1/2\) at the two
  other neighbors of 7 and \(1/\sqrt2\) at \(n_i\). The contact
  is therefore at least \(\cos(\pi/5)>.809\), so
  \(h_i^2\ge4.5(.809)^2+1+2(.809)-1>2.08^2\).

  If the shared neighbor maps to a leaf, a heavy leaf gives
  \(h_i^2\ge2.25+1.125+3.5/\sqrt2-1>2.08^2\).
  For a heavy stem \(j\), any third contact gives
  \(Z_1\ge1+1/\sqrt2\). With only these two contacts and \(j\ge3\)
  use \(h_i^2\ge3+.125+3/\sqrt2\). At 2 a double bond gives
  the affine star on \(n_i,1,2,3\) by the same null vector rule.
  Thus \(h_i^2\ge4(.809)^2+2(.809)+.125>2.08^2\).
  At 1 the two contacts give \(h_i^2=Z_1^2\), impossible.

## Four stems missing

Write \(I=\{u,v,w,z\}\) in increasing order, so \(z\ge5\).
The following lists give lower bounds on successive \(S_l\),
starting at \(l=1\). An omitted suffix has lower bound zero.
In each row twice the sum of the squares exceeds \(186.5\).

| Condition | Lower bounds |
|---|---|
| \(z=7\) | \(6.61,4.89,3.17,2.17,2.17,2.17,2.17\) |
| \(z=6,\ w\le4\) | \(6.61,4.89,3.89,2.17,2.17,2.17\) |
| \(z=6,\ w=5,\ v\le3\) | \(6.16,4.44,3.44,3.44,3.44,1.72\) |
| \(z=6,\ w=5,\ v=4\) | \(6.16,4.44,4.44,4.44,2.72,1.72\) |

In the first two rows \(z\) has two shared neighbors, and in
the second \(w\) is a boundary node. In the third row both 5 and
6 are boundary nodes. In the fourth at most one of \(4,5\) can
have a small height.

If \(z=5\), the shared diagram consists of \(D_4\) on \(6,7,8,9\)
and one isolated node \(r\le4\). The \(D_4\) at \(q\) must likewise
use 7 and all three neighbors of 7, so 5 is missing there too.
All heavy contacts are to stems, and \(r\) maps to a stem.
Every missing neighbor of \(r\) therefore has height above \(2.17\).
Node 5 is always a boundary node. The same sum of squares test gives
the following contradictions.

| \(r\) | Lower bounds on \(S_1,\ldots,S_5\) |
|---|---|
| 1 | \(6.16,6.16,4.44,2.72,1.72\) |
| 2 | \(6.61,4.89,4.89,2.72,1.72\) |
| 3 | \(6.61,4.89,3.89,3.89,1.72\) |
| 4 | \(7.06,5.34,4.34,2.17,2.17\) |

This excludes four missing stems in **either** orientation. Hence
at most one leaf in each diagram is shared. From now on a missing
node with two shared neighbors has height above \(2.43\).

## Three stems and one leaf missing

Write \(I=\{u,v,w,8\}\) with \(u<v<w\). Suppose \(w\ge4\).
For \(w=4,5\) the path \(w+1,\ldots,7,9\) is shared and has
at least three nodes. Thus \(h_8,h_w>2.08\).
At \(w=6\) both 6 and 8 have shared neighbors. At \(w=7\)
only 7 is guaranteed a shared neighbor among these two.

When \(v\le w-2\), \(v\) is a boundary node and \(w\) has two
shared neighbors. When \(v=w-1,\ u\le v-2\), all three stems
are boundary nodes. For three consecutive missing stems use
\(h_u\ge1.72\) and allow \(h_v\) as low as one.
These give the following lower bounds. Twice the sum of the displayed
squares, plus the square in the last column, exceeds \(186.5\).

| Condition | Lower bounds on successive \(S_l\) | Lower bound on \(h_8\) |
|---|---|---|
| \(v\le w-2,\ w=4,5\) | \(6.19,5.19,3.47,3.47,1.04,1.04,1.04\) | \(2.08\) |
| \(v\le w-2,\ w=6\) | \(6.01,5.01,3.29,3.29,3.29,3.29\) | \(1.72\) |
| \(v\le w-2,\ w=7\) | \(6.01,4.65,2.93,2.93,2.93,2.93,2.93\) | \(1\) |
| \(v=w-1,\ u\le v-2,\ w=4,5\) | \(6.56,4.84,4.84,3.12\) | \(2.08\) |
| \(v=w-1,\ u\le v-2,\ w\ge6\) | \(5.66,3.94,3.94,3.94,3.94\) | \(1\) |
| \(v=w-1,\ u=v-1,\ w=4,5\) | \(5.84,5.84,4.12,3.12\) | \(2.08\) |
| \(v=w-1,\ u=v-1,\ w\ge6\) | \(4.94,4.94,4.94,4.94\) | \(1\) |

In the third row \(h_u+h_8/2\ge1.86\) since at most one
of those nodes has a small height. The only remaining case here
is \(w=3\), leaving the five-node path \(4,5,6,7,9\).

## Two stems and both leaves missing

Write \(I=\{u,v,8,9\}\), \(u<v,\ u\le3\). Suppose \(v\ge3\).
If \(v=7\), the shared component ending at 6 has at least
three nodes, so \(h_7>2.08\). Also \(h_u\ge1.72\), and
\(h_8+h_9\ge2.72\). If \(v=5,6\), node \(v\) has two shared
neighbors, and both leaves as well as \(u\) are boundary nodes.
For \(v=3,4\) the shared component ending at 7 has at least
three nodes, so both leaves have height above \(2.08\).
If \(u\le v-2\) then \(v\) has two shared neighbors.
Otherwise both stems are boundary nodes.

| Condition | Lower bounds on successive \(S_l\) | Lower bound on \(h_8^2+h_9^2\) |
|---|---|---|
| \(v=7\) | \(5.16,3.44,3.44,3.44,3.44,3.44,3.44\) | \(1+1.72^2\) |
| \(v=5,6\) | \(5.87,4.15,4.15,4.15,4.15\) | \(2(1.72)^2\) |
| \(v=3,4,\ u\le v-2\) | \(6.23,4.51,4.51,2.08,2.08,2.08,2.08\) | \(2(2.08)^2\) |
| \(v=3,4,\ u=v-1\) | \(5.52,5.52,3.80,2.08,2.08,2.08,2.08\) | \(2(2.08)^2\) |

Each row again contradicts \(Q\le186.5\). Thus \(v=2\), leaving
the shared five-node path \(3,4,5,6,7\). Together the reductions
give the claimed alternatives, without imposing an order cutoff
on any other facet. They leave the common five-node path to be tested.
