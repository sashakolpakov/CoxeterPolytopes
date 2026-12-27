# The two outer edges exclude the low-height region

For an \(E_8+A_1\) end of the [selected diameter](compact_diameter_pair.md)
of a compact Coxeter nine-polytope, one has
\[
                         X_4>4/5\quad\text{or}\quad X_9>11/100.
\]
This is a conditional geometric exclusion for any number of facets.
It uses both continuations of one side of a single physical polygon.
The geometry and the inherited estimates await independent review.

Suppose both upper bounds hold. Use the [forced quadrilateral](compact_e7_side_packing.md)
and the notation of the [cube exclusion](compact_e6_cube_exclusion.md).
Here \(D=1/(4\sinh^2 K)\) is a local squared distance parameter.
Put \(C=\cosh K=\sqrt{1+1/(4D)}\).
The retained six normals \(S\) form \(E_6\) on \(0,1,2,5,6,7\).
The other two old normals are \(M,N\) at positions 3 and 4. The
quadrilateral has sides \(N,n_0,W,n_1\) with \(W\perp n_0\) and
\(-W\cdot n_1=1/2\). At the corners \(Q_i\) on \(W,n_i\) take
the actual edges retaining \(S,W,n_i\), with inward unit direction
\(V\) and entering walls \(T_i\). By the cube exclusion at least
one \(T_i\) attaches to \(S\).

## Coordinates at either corner

Use \(d,V\) and \(F\) from the cube proof. Write \(x=-F(d)\),
\(z=-F(V)\). For \(i=0,1\) put \(s_0=1,\ s_1=2/\sqrt3\).
By the [side-height comparison](compact_e6_side_height.md) and
[two-corner estimates](compact_e6_two_corners.md),
\[
 5.04<D<8.25,\quad 0\le x\le.8,\quad 0\le z<.462,\quad
 F(Q_i)>s_i(.99585\sqrt{D+1}-.8\sqrt{D+i/4})>.65 .
\]
The middle expression increases in \(D\). The same diameter
functional is used regardless of which singleton end is marked.

Fix \(T=T_i\). Write
\[
 \beta=-M\cdot T,\quad\gamma=-N\cdot T,\quad c=-W\cdot T,
 \qquad b_j=-n_j\cdot T\quad (j=0,1).
\]
The new vertex makes \(S+T\) spherical. Thus \(T\) is perpendicular
to \(S\) or has just one simple bond to position 2 or 6. Indeed
the inverse diagonals of \(S\) are at least four except at these
two ends, where they equal \(8/3\). Their mutual inverse entry is
\(4/3\). Denote the three choices by \(j=0,2,6\), respectively,
where 0 denotes no bond. Let \(B=\|\Pi_S T\|^2\). With
\[
 (B,\delta_j)=(0,0),\ (2/3,2/3),\ (2/3,1/3)
\]
in that order, \(P=T\cdot V=\sqrt3(\beta+\delta_j)\). Indeed
\(M=\Pi_S M-V/\sqrt3\) and \((\Pi_S M)\cdot T=\delta_j\).
Also \(N=-d/2+\sqrt3 V/2\). Consequently
\[
 \begin{split}
 \lambda^2&=1-B-s_i^2(c^2+i c b_i+b_i^2)>0,\qquad
 G=-T\cdot Q_i=\sqrt{P^2-\lambda^2}>0,\\
 T&=G Q_i+P V+\Pi_S T+\Pi_{\langle W,n_i\rangle}T,\\
 P F(Q_i)-G z&\le\lambda .                                      \tag{1}
 \end{split}
\]
The last comparison uses the actual other endpoint
\((P Q_i+G V)/\lambda\) and \(F\le1\). In particular
\(.188P<\lambda\).

Put \(R=\|\Pi_{E_8}T\|^2-1\). We have \(R\ge2D\) by the
[exterior gap](compact_e7_side_packing.md#a-gap-for-every-other-exterior-wall).
Its possible second wall at the first level would have a heavy
contact to 6, impossible at this spherical replacement.

## The singleton at the same corner is perpendicular

If \(j\ne0\), positivity of the pivot in (1) forces \(c=b_1=0\)
at \(i=1\). At \(i=0\) at most one of \(c,b_0\) is positive,
and then it is \(1/2\). A simple contact at \(M\) would give a
simple cycle through the path from \(M\) to \(j\), hence an affine
diagram. If \(\beta=0\), then \(P\le2/\sqrt3\). At \(i=0\),
\(-p_0\cdot T=\sqrt{D+1}G-\sqrt D\,c\), hence
\(R\le(D+1)(4/3-1/12)<2D\). At \(i=1\), \(b_1=c=0\)
gives \(R=(4/3)(D+1)G^2\le(4/3)(D+1)<2D\).
Thus \(\beta\ge1/\sqrt2\). Now
\(.188\sqrt3(1/\sqrt2+1/3)>1/\sqrt{12}\)
excludes either positive contact at \(i=0\). This proves
\(b_i=c=0\) on every attached wall. In particular two such walls
cannot coincide, since an exterior wall cannot be perpendicular
to both \(n_0,n_1\).

If \(j=0\), the other wall attaches to \(S\), so again the walls
are distinct. We use the full perpendicular-wall comparisons of
the [two-corner proof](compact_e6_two_corners.md#bounds-on-the-n-contact).
In particular \(R<45.5\), including \(R<36\) for \(\gamma=0\),
and \(R<27\) at \(\gamma=1/\sqrt2\). A dotted \(\gamma\) requires
\(i=1,\ R<34\). Finite \(\gamma\) belongs to
\(\{0,1/2,1/\sqrt2\}\). If \(c,\gamma>0\) they both equal \(1/2\).

In fact \(c\in\{0,1/2\}\). Otherwise \(c\ge1/\sqrt2\) is finite,
\(\gamma=0\), and
\[
 F(T)\le1/\sqrt{10}-c F(W),\quad
 F(W)>.9939\sqrt5-.8\sqrt6 .
\]
This uses the same ridge projection at \(W,T\) as at the singletons.
The lower bound \(F(T)>.9939\sqrt R-.9238\sqrt{R+1}\) gives
\(R<13.6\). The increasing positive upper estimate from the
[side-height proof](compact_e6_side_height.md#contacts-with-both-disjoint-sides)
then gives
\[
 c\le\sqrt{(D+1/4)R}-\sqrt{.75(D+1)(R+1)}
    <\sqrt{8.5(13.6)}-\sqrt{.75(9.25)(14.6)}<1/\sqrt2 .
\]

If \(b_i>0\), the opposite contact must also be positive.
Otherwise the wall is perpendicular to \(S,n_{1-i}\) and
\(c\le1/2\), so it also closes the other corner by the spherical
projection criterion. Both positive contacts must be simple, by
the finite bounds in the side-height proof and \(R<45.5\) in the
two-corner proof. Then \(c=1/2\) gives an affine triangle on
\(W,n_1,T\), and \(c=0\) again gives spherical replacements at
both corners. Hence \(b_i=0\) in this case too.

## Joint test on the remaining intervals

For either wall put \(b=b_{1-i}\). In (1) the last projection
is \(-s_i^2 c(W+i n_i/2)\). Taking products with \(d,n_{1-i}\)
and using the two singleton identity gives
\[
 \begin{split}
 A=T\cdot d &= s_i\sqrt{D+i/4}\,G-s_i^2 c\sqrt{D+1},\\
 \gamma&=(A-\sqrt3 P)/2,\\
 b&=s_i G\sqrt{1+1/D}/2-
       \begin{cases}c/2&i=0,\\s_i^2 c C/2&i=1,\end{cases}
 \qquad R=4Db^2.
 \end{split}
\]
Both \(b,\gamma\) are contacts. For \(j=0\), a finite \(b\)
must be \(1/\sqrt2\) or \(\cos(\pi/5)\) by \(R\ge2D\) and
the singleton comparison. It cannot give a positive pivot at
the opposite corner. For the same wall the lower bound
\(.99585\sqrt R-.9238\sqrt{R+1-\gamma^2}\) on \(F(T)\)
is below .42, and below \(1/\sqrt{10}-.053 b\) for finite \(b\).

Subscript the variables of (1) by their corner. At least one
of the \(c_i\) vanishes. Since
\(-Q_0\cdot Q_1=2C/\sqrt3\) and
\(-Q_0\cdot n_1=\sqrt{1+1/D}/2\), the last contact is
\[
 e=-T_0\cdot T_1=\frac{2C}{\sqrt3}G_0G_1-P_0P_1
        -(\Pi_S T_0)\cdot(\Pi_S T_1)
        -\frac{c_1}3 G_0\sqrt{1+1/D}.
\]
The projected product vanishes if either wall is perpendicular to
\(S\), and equals \(2/3\) or \(1/3\) for the same or different
attachments. With both attached, \(e\ge1/\sqrt2\). At \(e=1/2\)
there would be a simple cycle. At zero, attaching twice to the
same tip gives two forks connected by a path, with two single leaves
at each fork after trimming the other arms. This is affine by taking
weight one on the path and \(1/2\) on each leaf. Attaching at opposite
tips gives the affine tree with arm lengths \(3,3,1\).

The [interval checker](../../scripts/check_compact_e6_attachments.py)
uses (1) to take \(\beta\le2\) on attached walls and \(\beta\le4\)
on perpendicular ones. The lower limit is order four or order five,
respectively. It covers orders through 40, the closed interval from
\(\cos(\pi/41)\) to one and the whole dotted interval. Checks of
general contact values retain the entire tail from \(\cos(\pi/31)\)
upwards. Every one of the 128 closed subintervals of \(D\) uses
all four choices \((j,2c)=(0,0),(0,1),(2,0),(6,0)\) at each
corner. The two-wall test takes the product of the surviving intervals
over the **same** \(D\), omitting only the case where both walls
are perpendicular, already excluded by the cube argument.
All subdivisions use enclosing balls. An unresolved interval at the
subdivision limit counts as incomplete. The final check leaves none.
This proves the disjunction. No change to a registered model or to
a dimension bound follows without the remaining cases and review.
