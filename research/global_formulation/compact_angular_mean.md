# A pointwise length inequality without a rank cutoff

Let \(P\) be compact Coxeter of dimension \(n\ge7\). At any
vertex, for the full lengths of its \(n\) outgoing edges,
\[
             \boxed{\displaystyle
         \sum_{i=1}^n \min(\tanh L_i,2/3)\ \ge\ n/2 .}        \tag{1}
\]
We give a direct proof using the [unique close wall](compact_angular_unique.md).
The stronger [group prices](compact_angular_close.md) in the two
fixed dimensions also keep track of the type of that wall.

## Basic estimates

Write \(t_i=\tanh L_i\). Only a vertex with some \(t_i\le1/2\)
needs consideration. Its entering wall \(h\) is unique among such
edges. All edges outside that group therefore pay \(1/2\) each,
even after clipping. For a singleton group every other \(t_j\)
is at least \(\sqrt{3/7}\), by [the product inequality](compact_angular_tiny.md#why-a-larger-cutoff-needs-care),
which proves (1). Assume that at least two edges acquire \(h\).

Use \(u,g,C,w_i\) from the unique-wall argument. All contacts
of \(h\) are marks, at most one in each touched component. For
each such component \(T\) let \(x\) be its contact and write
\[
 b=u_x^2 C_{xx},\qquad s=\sqrt{g/b},\qquad
 k_j=C_{xj}/\sqrt{C_{xx} C_{jj}} .
\]
Then \(t_x=s\). At any other node of \(T\), \(w_j=bk_j^2\).
If \(k_j>s\) the speed is \(s/k_j\). If \(k_j<s\) the speed is
at least \(\max(1/2,k_j/s)\), by the [direction bound](compact_angular_directions.md).
For a simple path of rank \(d\) contacted at the first node,
\(k_j^2=(d+1-j)/(dj)\). In particular all nodes past a
specified index for which \(k_j\le2s\) pay at least \(1/2\).

For each untouched direction we may use the stronger bound
\[
 t_j^2\ge P/(P+g),\qquad
 P=\min\left(\{1/4\}\cup\left\{
       \frac{(Cu)_i^2}{4-C_{ii}}:\ (Cu)_i>0,\ C_{ii}<4
                                  \right\}\right).             \tag{2}
\]
Indeed the [two legs](compact_angular_legs.md) at that edge
have first leg zero and second squared numerator at least \(P\).
Below, decimals in lower bounds are exact rationals rounded
down. All tabulated speeds include the clipping at \(2/3\).

## One touched component

Put \(a=\cos^2(\pi/5)=(3+\sqrt5)/8\). We have
\(1<b\le4/3\). The tree has a label at least five, by the
[affine subtree argument](compact_angular_unique.md#why-the-common-part-is-a-path).
If the heavy label occurs in the old tree, the only possible
case is \(I_2(7)\) with simple contact. Indeed no diagonal of
\(H_3,H_4,I_2(5)\) times a squared contact lies in that interval,
and a label six next to a simple bond gives a parabolic triple.
Here \(s^2=1-4\sin^2(\pi/7)\) and the second speed is
\(s/\cos(\pi/7)\). They pay at least \(.49,.54\).

Otherwise the contact itself has label at least five and
\(C_{xx}\le4/(3a)<2.04\). The only possibilities for a
nonsingleton are a simple path at an end, or diagonal two.
This follows directly from the inverse diagonals in the
[component comparison](compact_angular_unique.md#why-the-common-part-is-a-path).
In the latter case the label is five and \(s>.485\).
Some neighbor has \(1/2\le k_j\le1/\sqrt2\), as is seen on
the simple triple, on the double pair, and at the indicated
end of \(B_d\) or \(D_d\). The two directions already pay
more than one. No other node is short since every other
\(k_j\) is at most \(1/\sqrt2\).

On a simple path a label six is impossible. For a label
at least seven, \(s>.420\) if \(d\ge3\), so the next
direction pays at least \(.593\), and all later ones pay
at least \(1/2\). At \(d=2\) the speeds are \(s,2s\).
Only \(s<1/3\) needs consideration. Then \(s>.27\),
\(g<1/8\) and \(P\ge1/8\), so two untouched directions
more than pay for the deficit.

It remains to take label five on the simple path. Here
\(b=2ad/(d+1)>1\), hence \(d\ge4\).
The following lower bounds use the first four directions.

| Rank | First | Second | Third | Fourth |
|---|---:|---:|---:|---:|
| 4 | .210 | .340 | .510 | .660 |
| 5 | .288 | .455 | .644 | .660 |
| At least 6 | .329 | .465 | .569 | .658 |

For the last row use \(s\ge.329,\ k_j\le1/\sqrt j\). At an
unmarked node among these four, \(k_j/s\ge 2/\sqrt8\).
In all rows any later direction pays at least \(1/2\).
At rank four \(g<.048,\ P>.043\), so (2) pays \(2/3\) on
each untouched direction. This finishes the first case.

## Several touched components

Each branch with \(h\) added is spherical, by deleting a
contact on another branch. A branch here means one whole
touched component. Its cost is one minus the reciprocal of
the inverse diagonal at \(h\) in the extended tree. At least
one extended branch has a heavy label, so has cost at least \(a\).
Denote the greatest cost by \(b\) and the sum of all the rest
by \(c\). The short direction implies
\[
          g=b+c-1\le b/4,\qquad c\le1-3b/4<.510 .
\]
Thus only the largest branch contains a heavy label. Its
extension is \(I_2(m),H_3,H_4\) with \(h\) at an end.
There can be at most two more branches. If two occur both cost
\(1/4\), so the largest costs at most \(2/3\) and is a single
node with label five. The speeds are at least \(.485,.66,.66\).
If one more branch occurs its cost \(c\) is \(1/2\) or
\(d/(2(d+1))\) for a simple end path of rank \(d\).
Indeed the extended spherical tree has terminal diagonal
at most \(1/(1-.510)\), and the only values above two begin
at \(5/2\). At \(c=1/2\) one again has \(b=a\), with the
two contacts paying at least \(.485,.55\). Every other mark
has speed at least the speed of its own contact.

First suppose the largest branch is a singleton. Label six is
forbidden by the adjacent simple bond. If the label is at least
seven then \(b>.81\). For \(c\ge1/3\) the two contacts pay at
least \(.42,.65\). For \(c=1/4\) and \(b\ge.86\) they pay
at least \(.35,.66\). Otherwise \(g<.11,\ P=1/12\), so (2)
gives at least \(.65\) on every other direction. The two
contacts pay at least \(.27,.48\).

For label five we must have \(d\ge3\). The entries in the
last four columns are on the path, starting with its contact.

| Rank | Singleton | First | Second | Third | Fourth |
|---|---:|---:|---:|---:|---:|
| 3 | .210 | .280 | .480 | .660 | |
| 4 | .288 | .369 | .600 | .660 | .660 |
| At least 5 | .329 | .413 | .583 | .666 | .568 |

At rank three \(g<.030,\ P=1/40\), giving at least \(.66\)
on every untouched direction. For the last row the speed at
the path contact belongs to \([.413,.556]\). If the third
or fourth is unmarked use \(k_3^2\ge1/5,\ k_4^2\ge1/10\),
respectively. All later nodes pay at least \(1/2\).

Finally consider the two exceptional extensions.
The contact can be at either end of the extended path.
* With a five on the new bond, \(b=4a/3\) or \(3a/2\).
  In the first case the two contact speeds are at least
  \(.374,.66\), and the other node in the large branch pays
  at least \(.66\). In the second case \(c=1/4\) and the
  speeds on the large branch are at least \(.485,.66,.50\).
  The remaining contact pays at least \(.66\).
* With a simple bond extending \(H_3\), \(b=(1-a)/(3-4a)\)
  and \(c=1/4\). On the large branch \(s\ge.413\), and the
  other two squared correlations are
  \(1/(4(1-a)), a/(3(1-a))\). These three directions pay
  at least \(.413,.485,.519\), and the singleton at least
  \(.66\).
* With a simple bond extending \(I_2(5)\), \(b=1/(4(1-a))\).
  The path has rank \(d\ge2\). At \(d=2\) the four directions
  pay at least \(.280,.345,.413,.66\). Use
  \(P=1/24,\ g<.057\) on the untouched directions.
  For \(d=3,4\) the two dihedral directions and the first two
  path directions pay at least \(.369,.455,.512,.666\).
  For \(d\ge5\) the two contacts alone pay at least
  \(.440,.580\), and the second dihedral direction pays
  at least \(.54\). Any remaining path direction pays
  at least \(1/2\).

In each case summing the displayed entries and the baseline on
the unused directions proves (1). No chamber is assumed to
realize any of these contact possibilities.

## What the LP receives

For every increasing convex function \(\phi\) of the speed,
Jensen gives \(\sum_i\phi(t_i)\ge n\phi(1/2)\). In particular
the ordinary mean speed is at least \(1/2\), the mean squared
speed is at least \(1/4\), and the mean of
\(\tanh^2(L_i/2)\) is at least \((2-\sqrt3)^2\).
The last function is convex in \(t_i\). The same proof
retains the entire excess of \(\phi\) above its value at
\(2/3\) on individually observed edges. These comparisons
hold separately at every vertex before integration.

There is a useful way to reuse exactly this inequality in both
open dimensions. At any meeting pair of label at least four,
the [projection argument](README.md#why-the-dimension-drops-by-two)
gives a compact Coxeter face of dimension \(n-2\ge7\).
Its outgoing edges at this vertex are the original edges
except the two directions releasing this pair. They have the
same lengths. Thus one may delete each such pair in turn
and apply (1) to the remaining directions. This statement
uses only the faces proved to be Coxeter.

Independent review of the geometric proof remains pending.
