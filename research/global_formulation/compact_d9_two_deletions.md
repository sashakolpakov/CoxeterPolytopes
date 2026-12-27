# Two \(D_9\) ends cannot have only one or two missing walls at small diameter

Let \(p,q\) be a marked diameter pair of a compact Coxeter nine-polytope,
both of type \(D_9\). Let \(S\) be their common physical walls. We prove
\[
             \cosh^2 d(p,q)\le375/2\quad\Longrightarrow\quad |S|\le6 .
\]
Together with the [five-common-wall argument](compact_d9_overlap.md),
this leaves only five or six common walls at that diameter threshold.
This proof uses the marked endpoint estimates linked below and awaits
independent review. It allows any number of additional facets.

## The two missing positions

Write \(n_i,m_k\) for the unit outward normals at \(p,q\), respectively.
At both ends number the stem \(1,\ldots,7\) from its long tip and
the leaves \(8,9\). Let \(I,J\) denote the missing positions at
\(p,q\), so \(|I|=|J|=9-|S|\). In each diagram the surviving
positions give the same induced graph on \(S\). Set \(d=\cosh d(p,q)\),
\(H=q/d-p\), \(h_i=-q\cdot n_i\). The heights are positive precisely
on \(I\). With \(C\) the inverse unit Gram matrix of \(D_9\),
\[
 Q=d^2-1=h^\top C h\le186.5 .
\]
Here \(C_{ik}=2\min(i,k)\) on the stem, \(C_{ij}=i\) from stem
\(i\) to a leaf \(j\), and the leaf block has diagonal \(4.5\)
and off-diagonal \(3.5\). All terminating decimals denote rationals.

Use the [orthonormal stem coordinates](compact_high_second_hub.md#notation-and-two-bounds)
at \(p\). The first seven inward unit tangents are normalized prefix
sums, and the last two have first eight entries \(1/3\) and last
entry \(\pm1/3\). Write \(X_k\) for the products of \(H\) with
these tangents. We recall the [endpoint estimates](compact_mixed_overlap.md#the-two-diagrams-and-the-common-heights)
that concern just one \(D_9\) end. We have \(H_1\le\sqrt{79/128}\)
by containment in the pure first closer and \(X_2>.716\).
The latter follows from \((8-.42\sqrt{15})/\sqrt{79}>.716\)
in the pure case and the half-angle comparison with
\(\cosh L_2\ge\sqrt8(1/\sqrt2+1/2)\) in the tilted cases.
Also \(X_7>.79\) or \(\max(X_8,X_9)>.74\) by the
[fork test including disjoint openings](compact_second_pair.md#the-long-attachment).

Thus some \(i\le3\) belongs to \(I\). Otherwise
\(H_1=H_2=H_3=H_4\), contrary to \(X_2>.716\) and \(\|H\|<1\).
Also some \(j\ge5\) belongs to \(I\). Otherwise \(H\) is supported
on the first four coordinates, yielding \(X_7\le\sqrt{4/7}\)
and \(X_8,X_9\le2/3\). This already excludes one omission
regardless of the diameter threshold. If there are two omissions,
write \(I=\{i,j\}\) with \(i\le3,\ j\ge5\), and similarly at \(q\).
We may relabel the two leaves separately at either end.

Deleting these two nodes gives the following complete table. Before
the deleted \(i\) we retain \(A_{i-1}\), omitting \(A_0\). Between
the deletions we keep the intervening path, including the remaining
leaf when a leaf was deleted. Beyond a deleted stem \(j\) the
remaining graph is respectively \(D_4,A_3,2A_1\).

| \(j\) | \(i=1\) | \(i=2\) | \(i=3\) |
|---|---|---|---|
| 5 | \(A_3+D_4\) | \(A_1+A_2+D_4\) | \(A_2+A_1+D_4\) |
| 6 | \(A_4+A_3\) | \(A_1+2A_3\) | \(2A_2+A_3\) |
| 7 | \(A_5+2A_1\) | \(A_4+3A_1\) | \(A_2+A_3+2A_1\) |
| 8 | \(A_7\) | \(A_1+A_6\) | \(A_2+A_5\) |

Hence \(J=I\) except for a possible exchange of 2 and 3 in the
first row. We allow path reversals and permutations of isomorphic
components in matching \(S\).

## Contact and height rules

Write \(\alpha=1/\sqrt2\), calling a contact of magnitude at least
\(\alpha\) heavy. For each missing normal \(T=n_l\), write
\(T=h_l q+Z\), \(Z\perp q\), and \(\beta_k=-T\cdot m_k\).
As in the [opposite-end height calculation](compact_d9_overlap.md#heights-at-the-other-end),
\[
 h_l^2=\beta^\top C\beta-1,\qquad
 Z_1=\sqrt2\sum_{k=1}^7\beta_k+(\beta_8+\beta_9)/\sqrt2 .
 \tag{1}
\]
All contacts are nonnegative, and those with \(S\) are just the
simple contacts to the shared neighbors of \(l\). A heavy contact
must occur in \(J\). Indeed the Gram extension by \(T\) is indefinite
by \(h_l>0\). A simply laced indefinite diagram contains an affine
subdiagram, excluded by compactness. Each missing normal here has
a shared neighbor, so cannot be the pure first closer at \(q\)
whose only contact there is dotted. Acuteness against that closer
\((tq+e_1)/\sqrt{1-t^2}\), \(t\le\sqrt{79/128}<.786\), gives
\[
                         h_l\ge Z_1/t>Z_1/.786 .             \tag{2}
\]
In all lower bounds from (1) we may omit any other contacts by
nonnegativity of the inverse entries.

Two missing normals from opposite ends that attach to one common
component of \(S\) cannot have a simple mutual contact. The path
between their attachments would give a simple cycle, which is affine.
If they attach to two common components their contact must be heavy,
since a zero contact would also give a simple cycle via the two paths.
Each missing node has at most one neighbor per shared component by
the tree property of \(D_9\), so these are induced cycles, including
when two attachments coincide.

## A deleted stem at 5

First suppose \(i=3\) at either end and take this end as \(p\).
The two neighbors of 3 map to stems in the path components.
The neighbors of 5 map to a stem and a leaf of the shared \(D_4\),
the latter possibly stem 6 of the full diagram.
Both heavy contacts are to stems at \(q\). Thus
\[
 h_3>(1+\sqrt2)/.786>3.07,\qquad
 h_5>(1+3/(2\sqrt2))/.786>2.62 .
\]
Now \(Q>6(3.07)^2+12(3.07)(2.62)+10(2.62)^2>186.5\).
Hence \(I=J\) with \(i=1\) or 2.

In either case \(n_5,m_5\) attach to the same path component and
the shared \(D_4\), so their contact is heavy. At \(q\) the shared
neighbors are a stem \(s\ge2\) and a \(D_4\) leaf \(v=6,8,9\).
Using \(C_{sv}\ge2,\ C_{5s}\ge4,\ C_{5v}\ge5\) gives
\[
                    h_5^2\ge5+1+1.125+1+9\alpha-1>13.48 .
\]
At \(i=2\) we have \(h_2>3.07\) by the same two-stem comparison,
and \(Q>4(3.07)^2+8(3.07)\sqrt{13.48}+10(13.48)>186.5\).

At \(i=1\) the neighbor of \(n_1\) maps to \(m_s\) with \(s=2\)
or 4. If \(n_1\) has no contact with \(m_5\), put
\(x=-n_1\cdot m_1\ge\alpha\). Then (1) and (2) imply
\[
 \frac{256}{79}(x+1/2)^2\le h_1^2=2x^2+2x+s/2-1
                     \le2(x+1/2)^2+1/2 ,
\]
impossible. Since \(n_1,m_5\) both attach to the same \(A_3\),
their positive contact must be heavy. Therefore
\(h_1^2\ge5+1+4\alpha-1>7.82\).
This gives \(Q>2(7.82)+4\sqrt{7.82(13.48)}+10(13.48)>186.5\).

## A deleted stem at 6 or 7

At \(j=6,\ i=1\) both \(n_6,m_6\) attach to the \(A_4\)
and the middle of \(A_3\). Thus their bond is heavy.
The shared neighbors of \(n_6\) are a stem at least 2 and \(m_7\).
Using just the leaf lower bounds \(C_{77}\ge4.5,\ C_{k7}\ge k\)
for this last stem gives
\(h_6^2\ge6+1+1.125+1+10\alpha-1>15.19\).
The first node has \(h_1>(1+1/\sqrt2)/.786>2\) by (2).
Already \(12(15.19)+2(2)^2>186.5\).

At \(j=6,\ i=2,3\), each missing node has two shared neighbors
with at least one mapping to a stem. Thus both heights exceed 2.62.
At \(i=3\) this gives \(Q>30(2.62)^2>186.5\).
At \(i=2\), the two neighbors of \(n_6\) map to a terminal
of one \(A_3\) and the middle of the other. One is among
\(m_3,m_4,m_5\) and the other among \(m_7,m_8,m_9\).
Using the same leaf lower bounds and the heavy bond to
\(m_2\) or \(m_6\), (1) gives
\[
 h_6^2\ge 2+1.5+1.125+1.5+6\alpha-1>3.05^2 .
\]
Hence \(Q>4(2.62)^2+8(2.62)(3.05)+12(3.05)^2>186.5\).

At \(j=7\), \(n_7,m_7\) both attach to the longest path and
each attaches to two of at most three isolated nodes, hence at
least one in common. Their contact is heavy. In the numbering
at \(q\) one shared neighbor of \(n_7\) is a path stem at least
2 and at least one other is a leaf of \(D_9\). Thus
\[
                  h_7^2\ge7+1+1.125+11\alpha-1>15,
                  \qquad Q\ge14 h_7^2>186.5 .
\]

## A deleted leaf

Now \(j=8\). At \(i=1\), the coordinates of \(H\) are \(A\)
followed by eight entries of absolute value \(B\), with only the
last possibly negative. Indeed the two missing dual directions
are the first coordinate and a leaf direction. Hence
\[
 \sqrt2 X_2=A+B\le A+\sqrt{(1-A^2)/8}
 \le\sqrt{79/128}+7/32<\sqrt2(.716).
\]
The second bound uses monotonicity up to \(A=\sqrt{79/128}\).
This is impossible.

Take \(i=2,3\). There are two shared paths, the initial
\(1,\ldots,i-1\) and the longer \(i+1,\ldots,7,9\).
Put
\[
 x=-n_i\cdot m_i,\quad y=-n_8\cdot m_8,\quad
 z=-n_i\cdot m_8,\quad w=-n_8\cdot m_i .
\]
We have \(x\ge\alpha\) by the two common paths.
Every pair here attaches to the longer path, so each of the
other contacts is zero or heavy. In fact \(y\ge\alpha\).
If the long path is preserved, \(y=0\) gives an affine star
at the common hub with leaves \(m_6,m_9,n_8,m_8\).
If the path reverses, \(y=0\) gives an affine fork with branch
points \(m_{i+2},m_7\), each with two simple leaves.
For either fork the null coefficients are one along the central
path and \(1/2\) on the four leaves.

### Reversed long path

If \(z=0\), adding \(n_i,m_8\) to \(S\) gives a tree about
\(m_7\) with arm lengths \(1,i+1,6-i\). The two longer arms
contain lengths \(3,3\), giving an affine subtree with arms
\(1,3,3\). Its null coefficients starting from a central one
are \(1/2\) on the short arm and \(3/4,1/2,1/4\) on each
other arm. By symmetry \(w=0\) is likewise impossible.
An order-four \(w\) gives an affine star at \(m_i\) with
\(n_8,m_{i-1},m_{i+1}\) pairwise orthogonal. Its three
squared contacts sum to one. The same applies to \(z\) on
exchanging ends. An order-four \(y\) gives the affine fork on
\(n_8,m_8,m_7,m_6,m_9\) with a terminal double bond, since
\(n_8\) attaches to the path at \(m_{i+2}\), away from this
fork. Null coefficients in the displayed order are
\(1/\sqrt2,1,1,1/2,1/2\).

Thus \(z,w,y\ge\cos(\pi/5)>.809=:b\). In the \(q\) diagram
\(n_i\) has simple contacts with \(m_9\) and an initial stem
at least 1, and \(n_8\) has one simple contact with \(m_{i+2}\).
Using \(i\ge2\), formula (1) yields
\[
 \begin{aligned}
 h_i^2&\ge .5+1.125+2+4.5b^2-1+.5+4\alpha+4.5b+4\alpha b>14.8,\\
 h_8^2&\ge 2+8.5b^2-1+8b+4b^2>15.6 .
 \end{aligned}
\]
It follows that \(Q>4(14.8)+4\sqrt{14.8(15.6)}+4.5(15.6)>186.5\).

### Preserved long path

Here \(n_i\) attaches to \(m_s,m_{i+1}\) with \(1\le s<i\),
and \(n_8\) to \(m_7\). Let \(L\) be the value for \(h_i^2\)
in (1) omitting the contact \(z\), and put
\[
        R=(s+i+1)/2+i x,\qquad B=1+y .
\]
Then \(L\ge.5+1.5+2+1+6\alpha-1>8.24\),
\(R\ge2+2\alpha>3.41\) and \(B\ge1+\alpha>1.707\).
Expanding (1) gives
\[
 \begin{aligned}
 h_i^2&=L+2Rz+4.5z^2,\\
 h_8^2&=4.5B^2-2B+2i B w+2i w^2 .
 \end{aligned}                                                   \tag{3}
\]
If both \(z,w\) are heavy these bounds give
\(h_i^2>15.3,\ h_8^2>16.5\), and hence
\(Q>4(15.3)+4\sqrt{15.3(16.5)}+4.5(16.5)>186.5\).

Otherwise exchange the ends if needed so \(w=0\).
The equality \(n_i\cdot n_8=0\) gives one more identity by the
same inverse Gram calculation on their spatial components,
\[
              h_i h_8=R B+(4.5 B-1)z .
\]
Squaring and using (3) gives \((z+R B)^2=L h_8^2\).
To bound \(R\), the spatial vector used for \(L\) is supported on
the first \(i+1\) orthonormal coordinates and has squared norm
\(1+L\). Its product with the vector of \(i+1\) entries
\(1/\sqrt2\) is \(R\), by the prefix-sum formula. Thus
\[
           R/\sqrt L\le\sqrt{2(1+1/L)}<1.5 .
\]
The expression \(\sqrt{4.5B^2-2B}-1.5B\) increases for \(B>1.707\)
and exceeds .55 there. Consequently
\[
       z=\sqrt L\,h_8-R B>.55\sqrt{8.24}>1.5 .
\]
Formula (3) now gives \(h_i^2>28.5,\ h_8^2>9.69\).
This contradicts \(Q\le186.5\) since
\(4(28.5)+4\sqrt{28.5(9.69)}+4.5(9.69)>186.5\).
All two-deletion cases have been excluded.
