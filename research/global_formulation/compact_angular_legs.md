# Following one wall along a different edge

Take a vertex \(p\) with old walls \(I\). A wall \(h\) enters
on every edge of a group \(J\) of size at least two. Follow
any edge \(pq\) releasing \(j\notin J\) and acquiring \(w\).
Put \(R=I-j\). The wall \(h\) is present at neither endpoint.
Write \(g_p=(-p\cdot n_h)^2\) and \(g_q=(-q\cdot n_h)^2\).
We use the [component records](compact_angular_shared.md) with
all marked labels at most six, as in the common height test.
All other groups and all edge lengths remain available in
the underlying LP.

## A projection common to both endpoints

For a set of old normals \(D\), use \(C_D\) for the inverse
Gram, and \(u_D\) for the negatives of their products with
\(n_h\). Define
\[
       G=u_R^\top C_Ru_R-1,\qquad D_p=g_p-G,\quad D_q=g_q-G.
\]
The intersection of \(R\) and \(h\) is empty since \(j\notin J\).
In fact a spherical Gram would give the other endpoint of this
edge. A singular positive semidefinite principal Gram would
contain a parabolic diagram, impossible in a compact chamber.
Hence \(G>0\) by the Schur complement.

The projection of \(n_h\) to the Lorentz plane of the edge is
timelike with square \(-G\). Dividing by \(\sqrt G\) gives a
point of the edge. Its products with \(n_j,n_w\) are nonpositive
by inverse positivity and acuteness, and these two walls cut out
the edge on its line. Thus the distance from this point to \(p\)
and that to \(q\) add to \(L\), the length of the edge, and
\[
        L=\operatorname{arsinh}\sqrt{D_p/G}
                      +\operatorname{arsinh}\sqrt{D_q/G}.       \tag{1}
\]
Both numerators are nonnegative. At \(p\) one has
\(D_p=(C_Iu_I)_j^2/(C_I)_{jj}\). In particular \(D_p=0\)
exactly when \(j\) belongs to an old component untouched by
\(h\). In this case \(D_q>0\) and
\(\tanh^2 L=D_q/(G+D_q)\).

Only those components of \(R\) with a positive contact with
\(h\) are needed. Denote by \(B\) their multiset with those
contacts. This multiset is the same at both ends. The
calculation erases \(j\) from its old component, retains
each component still touched, and leaves all other touched
components unchanged. When \(D_p=0\), no erasure in a recorded
component is needed.

## Losing the group has a cost

For each \(i\in R\), put \(v_i=(C_Ru_R)_i^2/(C_R)_{ii}\).
Then \(v_i>G\) precisely when the Gram on \(R-i+h\) is
spherical. This follows by clearing \(R-i\). Equality is
impossible by compactness. In particular each mark of \(J\)
has \(v_i>G\). There are at most four such indices because
each belongs to every minimal empty intersection in \(R+h\),
and these include \(h\) and have size at most five.
Write \(v_{(2)}\) for the second largest value.

Adding \(w\) to \(R\) can only increase these normalized
squares. Indeed let \(y\) be the negatives of its products
with \(R\), \(b=(1-y^\top C_R y)^{-1}\),
\(\nu=-n_w\cdot n_h\), \(d=(C_R)_{ii}\),
\(z=(C_Ru_R)_i\) and \(r=(C_Ry)_i\). By clearing \(i\)
in the inverse, \(u_R^\top C_Ry\ge zr/d\). The new normalized
square is
\[
        \frac{(z+br(\nu+u_R^\top C_Ry))^2}{d+br^2}
                    \ \ge\ \frac{z^2}{d}.
\]
Consequently if \(D_q<v_{(2)}-G\), at least two directions
at \(q\) acquire \(h\). The direction releasing \(w\) is
not one of them, since it returns to \(p\). Every direction
acquiring \(h\) has its mark among the \(i\) with \(v_i>G\),
by deleting \(w\) from the new spherical diagram. All these
marks lie in \(B\). Hence all the side labels needed for the
new group were already visible in \(R+h\). The group at \(q\)
is included in the same small-field calculation, even though
the label or distance between \(j\) and \(w\) was unrestricted.
On erasing \(w\) it has the same \(B\).

There is also a lower bound \(P_B\) on any strictly positive
\(D_q=b(\nu+u_R^\top C_R y)^2\). For \(\nu>0\) use \(1/4\).
Otherwise some \(y_i\ge1/2\) with \((C_Ru_R)_i>0\)
contributes. Since \(y^\top C_Ry\ge (C_R)_{ii}/4\),
one has \((C_R)_{ii}<4\). Use the bound
\[
        P_B=\min\left(\{1/4\}\ \cup\
           \left\{\frac{(C_Ru_R)_i^2}{4-(C_R)_{ii}}\ \middle|\
                i\in B,\ (C_R)_{ii}<4\right\}\right).
\]
The same holds at \(p\).

## Two thresholds

Start with \(D_p=0\). Set
\(c_B=\max(P_B,v_{(2)}-G)\). Either \(D_q\ge c_B\), or
\(h\) enters in a group at \(q\) with at least two marks.
In the second case the positive value \(D_q\) occurs in the
complete table for the same \(B\), paired with one of the
unmarked directions in a touched component. This gives an
unconditional lower bound and a threshold for requiring
a recorded return. Both convert to bounds for \(\tanh^2 L\)
via \(x\mapsto x/(G+x)\).

The [checker](../../scripts/check_compact_angular_legs.py)
works with exact field elements including the inverse-diagonal
drops on each touched component. It checks that every required
component record is unique for these dimensions and stops on
an ambiguous answer. The regression compares both descriptions
of the base \(B\), tests the squared addition formula (1) and
checks all required returns in the eight-dimensional chamber.
This uses no restriction on the other walls of the chamber.
