# Common walls at two \(D_9\) ends

Suppose both ends of a [selected diameter pair](compact_diameter_pair.md)
have type \(D_9\). Then
\[
          \cosh^2\Delta\le375/2
          \quad\Longrightarrow\quad
          \text{the two vertices have at least five common walls}.
\]
This partial restriction allows arbitrary other facets. It uses the
[first opening reductions](compact_d9_opening_rows.md) at both ends
and is conditional on those inputs and independent review.

Number from the long tip at each end, with hub 7 and leaves 8 and 9.
Use the [stem frame and inverse unit Gram \(C\)](compact_high_second_hub.md#notation-and-two-bounds).
The normals at \(p,q\) are \(n_i,m_j\) respectively. Write \(S\) for
the common physical walls, \(I,J\) for the missing nodes of the
respective diagrams, and \(h_i=-q\cdot n_i\). The heights are positive
precisely on \(I\). Resolving \(q\) at \(p\) gives
\[
             Q=h^\top C h=\cosh^2\Delta-1 .
\]
The stem entries of \(C\) are \(2\min(i,j)\), the entries from
stem \(i\) to either leaf are \(i\), and the leaf block has diagonal
\(4.5\) and off-diagonal \(3.5\). All decimals here are rational.

## Heights at the other end

For \(i\in I\), put \(T=n_i=h_i q+Z\), \(Z\perp q\), and
\(\beta_j=-T\cdot m_j\). Thus
\[
 h_i^2=\beta^\top C\beta-1,\qquad
 Z_1=\sqrt2\sum_{j=1}^7\beta_j+(\beta_8+\beta_9)/\sqrt2 .
\]
All contacts are nonnegative and one is heavy, meaning at least
\(1/\sqrt2\). Indeed the extended diagram is indefinite since
\(h_i>0\), and the [simply laced affine obstruction](compact_hub_circuit.md#the-actual-closer-at-the-fork)
applies. The heavy contact must be in \(J\), since every shared
contact is at most simple. Thus a boundary node of \(I\), meaning
one with a shared neighbor, has at least two positive contacts.

In the inward coordinates at \(q\) the pure first closer is
\[
     W=(t q+e_1)/\sqrt{1-t^2},\qquad
              1/\sqrt2<t\le\sqrt{79/128}<.786 .
\]
If \(T=W\), then \(h_i>1\), and the only contact is dotted at
\(m_1\). There is at most one such exception. Otherwise
\(-T\cdot W\ge0\) gives \(h_i\ge Z_1/t\).

## At most one small height

Put \(a=1.72\). At each end at most one of the missing heights can
be below \(a\). Any such height exceeds 1 and belongs to a node
with no shared neighbor.

To see this, first let \(T\) have at least two positive contacts.
If one is heavy at a stem then \(Z_1\ge1+1/(2\sqrt2)\), giving
\(h_i>a\). For a heavy leaf with a second contact away from 1,
\(h_i^2\ge2.25+1+2/\sqrt2-1>a^2\). If the only other contact
is at 1, order four at the leaf would still leave the affine
fork on \(T,6,7,8,9\). Thus \(h_i^2\ge4.5(.809)^2+.5+.809-1>a^2\).

Suppose now that the sole contact is at \(j\), with magnitude
\(c\). If \(j=1\), \(T=W\), since two unit normals with positive
heights and spatial components in the same direction have positive
product. For \(j=2\) the inequality \(h_i\ge Z_1/t\) gives
\[
                  4c^2-1\ge(256/79)c^2,
                  \qquad h_i^2\ge64/15 .
\]
At \(j=3\) order four gives an affine star using 2 and 4. At
order five, \(.809<c<.810\) and \(1.70<h_i=\sqrt{6c^2-1}<1.72\).
Consequently
\[
                 0< -W\cdot T
                  = (t h_i-\sqrt2 c)/\sqrt{1-t^2}<1/2 ,
\]
which is impossible. Higher orders or a dotted contact give
\(h_i^2\ge3.5\). For \(4\le j\le7\), \(h_i^2\ge3>a^2\).

For a sole leaf contact the [same affine fork](compact_hub_circuit.md#the-actual-closer-at-the-fork)
excludes order four. Thus for \(h_i<a\) one has
\(.809<c<1\) and \(h_i=\sqrt{4.5c^2-1}\). There cannot be two
such walls. If their contact magnitudes are \(c,c'\), their
spatial product is at least \(3.5cc'\), whereas the product of
their heights is at most \(4.5cc'-1\) by squaring. This would give
positive normal product. Also
\[
            -W\cdot T=(t h_i-c/\sqrt2)/\sqrt{1-t^2}
                      >h_i-c>1/2 ,
\]
since \(\sqrt{4.5c^2-1}-c\) increases from a value above \(1/2\)
at \(.809\). Thus \(W\) cannot belong to the \(D_9\) at \(p\) in
this case. This proves the height estimate.

## At least five missing nodes

Suppose now that \(|I|=|J|\ge5\) and \(Q\le186.5\).
Select five missing nodes and use the listed submatrices \(B\)
of \(C\) as entrywise lower bounds on their principal submatrix,
matching nodes by increasing index. If the sum of
entries is \(b\) and the row sum of any possible small height is
at most \(w\), replacing one coordinate of the constant vector
\(a\mathbf1\) by 1 costs at most \(2(a-1)a w\). All other terms
of the full quadratic form are nonnegative, so
\[
                  Q\ge b a^2-2(a-1)a w .                    \tag{1}
\]
With at least four missing stems select four of them and any
other missing node. Use \(1,2,3,4,8\), giving
\((b,w)=(84.5,24)\) and \(Q>186.5\). Here a fifth stem dominates
the leaf entries. Applying this at both ends leaves exactly five
missing nodes in each diagram, both leaves and three stems.
Let \(v\) be the last missing stem.

* For \(v=7\), use \(1,2,7,8,9\), giving \((92,34)\).
  For \(v=5,6\), use \(1,2,5,8,9\), giving \((80,16)\) since
  \(v\) is a boundary node. Both bounds exceed \(186.5\).
* For \(v=4\) with the second stem at least 3, use \(1,3,4,8,9\),
  giving \((84,24)\), again sufficient. For \(1,2,4,8,9\) the
  values are \((74,14)\), since 4 and both leaves are boundary
  nodes. Node 4 has two shared neighbors, both stems at \(q\).
  Their two simple contacts and a heavy contact give
  \(Z_1\ge.5+\sqrt2\), hence \(h_4>2.43\).
  Adding \(8(2.43^2-a^2)\) to (1) suffices.

Hence \(I=\{1,2,3,8,9\}\). Applying the preceding deductions with
ends exchanged gives the same set \(J\). The shared diagram is
the path \(4,5,6,7\). Each of \(3,8,9\) has a shared neighbor,
necessarily at a stem \(s\ge4\) in the opposite diagram.
For a heavy stem contact this yields \(h_i\ge(1+1/\sqrt2)/.786>2.17\).
For a heavy leaf one gets \(h_i^2\ge2.25+2+4/\sqrt2-1>2.17^2\).
Now \((b,w)=(68,14)\), and the three diagonal increments give
\[
            Q\ge68a^2-2(a-1)a(14)+15(2.17^2-a^2)>186.5 .
\]
This proves the five-common-wall implication. Cases with at least
five shared walls remain undecided by this argument.
