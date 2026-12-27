# Transverse energy at each of the three \(E_8\) tips

At an \(E_8+A_1\) endpoint let \(s\) be the hyperbolic tangent of the singleton edge length. Let \(i\) be one of the three \(E_8\) tips, with \(R_i\) the residual of its actual opposite wall \(w\) in the normalization \(\ell w=t_i p-U_i-R_i\). Component indices \(4,6,7\) label the long, middle and short tips, respectively. Then
\[
 |R_4|^2\le(110/91)s^2,\qquad |R_6|^2\le3s^2,\qquad |R_7|^2\le(11/4)s^2.
\]
These estimates use both singleton end walls \(n,n'\) of the same physical edge. They apply separately at either marked endpoint of type \(E_8+A_1\). An occurrence of another type supplies zero to the three integrated rows. The original coordinates for the two sides are \(\mathrm{normal\_product}_{E8,i,i}\) and \(\mathrm{time\_product}_{A1,0,0}\). [Original normalization and numbering](compact_e8_opening_rows.md) · [Opposite-wall product dictionary](compact_terminal_distances.md#the-scale-of-an-opposite-wall)

## A ratio for each incident wall

Let \(C\) be the inverse unit Gram on \(E_8\), \(\beta\) the vector of nonnegative contacts of \(w\) with that diagram, \(K=\beta^\mathsf TC\beta\), and \(A=(C\beta)_i/\sqrt{C_{ii}}>0\). Let \(B\) be the squared projection of \(w\) onto the span of the seven retained \(E_8\) normals, so \(K=A^2+B\). The \(E_8\) displacement bound gives \(K\ge\varphi^2=(3+\sqrt5)/2\) for this actual exterior wall. Put \(b=-n\cdot w\), \(b'=-n'\cdot w\). They are nonnegative, at least one is positive, and every positive value is at least \(1/2\). Projection onto the eight walls retained across the \(i\)-edge gives
\[
 \ell=1/A,\qquad |R_i|^2=(B+b^2)/A^2,\qquad B+b^2<1.
\]
The last strict inequality is the Schur complement for the actual replacement vertex. The two contact heights at the ends of the singleton edge give \(At_i s=b+\sqrt{1-s^2}\,b'\). In particular \(b^2/A^2\le s^2\). If \(B=0\) this proves \(|R_i|^2\le s^2\), and if \(b>0\) it proves \(|R_i|^2/s^2\le1+B/b^2\). [Singleton-end identity](compact_e8_opening_rows.md#an-opening-at-an-e8a1-vertex) · [Projection norm and both endwall contacts](compact_e8_two_end.md)

When \(b=0\) the foot of \(w\) on the singleton edge is \(p\). Hence \(b'^2=(K-1)s^2/(1-s^2)\). Set \(y=b'^2\). Direct substitution now gives
\[
 \frac{|R_i|^2}{s^2}=\frac{B}{y}\left(1+\frac{B-1+y}{A^2}\right)
 = \frac{B}{A^2}+\frac{B(K-1)}{y A^2}.
\]
This expression decreases in \(y\) for \(B>0\), since \(K>1\). Substituting a lower bound for \(y\) is valid regardless of the sign of \(B-1+y\).

If \(B>0\), the seven retained nodes form a connected diagram at every tip and all values of \(B\) follow from classification of **spherical** diagrams of rank eight. The new vertex makes their union \(K'\) with \(w\) positive definite. Writing \(d'\) for its inverse unit Gram diagonal at \(w\), we have \(B=1-1/d'\). In the special case \(K'=E_8\) and \(b=0\), its new edge lies at the adjacent vertex. The wall \(n'\) has just one contact with this \(E_8\), at \(w\), because the other seven belong to the original \(E_8\). The positive contact \(b'\) makes \(n'\) an exterior wall for this \(E_8\), so the same displacement estimate gives \(d'b'^2\ge\varphi^2\). [Displacement at an \(E_8\) edge](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8)

## Long tip

The retained diagram is \(E_7\), so an attachment is a single simple bond at the old neighbor, giving \(K'=E_8\), \(d'=4\), \(B=3/4\) and \(b=0\). Put \(\gamma=-w\cdot n_i\). The old inverse diagonal and off-diagonal \(4,6\) give \(A=2\gamma+3/2\). The released contacts \(0\) and \(1/2\) are impossible on this attached branch because they give an affine tree and affine triangle, respectively. Thus \(\gamma\ge1/\sqrt2\) for a finite opening, and \(\gamma>1\) for a dotted one. It follows that \(A^2>42/5\), \(b'^2\ge\varphi^2/4>13/20\). The ratio formula gives
\[
 |R_i|^2/s^2 \le \tfrac{15}{13}\left(1+\tfrac{2}{5}\tfrac{5}{42}\right)
 =\tfrac{110}{91}.
\]
For comparison the absolute bound on this branch alone is \(B/A^2=3/(4\gamma+3)^2<9/100\). [Released contacts and affine diagrams](compact_e8_first_masks.md) · [Other-end contact in the replacement \(E_8\)](compact_e8_two_end.md#finite-openings-at-the-long-tip)

## Middle tip

The retained diagram is \(D_7\). A spherical connected \(K'\) of rank eight containing it is \(D_8\) with \(w\) its long tip or \(E_8\) with \(w\) its middle tip. The remaining rank-eight types \(A_8,B_8\) are paths, whose vertex deletions cannot give \(D_7\). The inverse diagonals \(d'=2,8\) give \(B=1/2,7/8\).

* For \(B=1/2\) and \(b>0\), strict sphericity forces \(b^2=1/4\), hence \(|R_i|^2/s^2\le3\). If \(b=0\), substituting \(y=1/4\) in the decreasing ratio gives an upper bound at most 2.
* For \(B=7/8\), sphericity forces \(b=0\). The replacement \(E_8\) gives \(8y\ge\varphi^2>2\). The finite Coxeter spectrum and the dotted case then give \(y\ge1/2\). Since \(A^2\ge\varphi^2-7/8>13/8\), the ratio is at most \((7/4)(1+(3/8)/(13/8))=28/13<9/4\).

## Short tip

The retained diagram is \(A_7\). In its path numbering \(1\le j\le7\) the inverse unit Gram diagonal is \(j(8-j)/4\). The single simple attachments which remain spherical are at distances 1, 2 or 3 from a path boundary when the terminal node counts as position 1. These give \(A_8,D_8,E_8\) with \(B=7/16,3/4,15/16\). A double bond at a terminal node gives \(B_8\) with \(B=7/8\). A cycle cannot occur in a spherical Coxeter diagram of rank eight, so these are all connected cases.

Only \(B=7/16\) allows \(b>0\). In that case \(1+B/b^2\le 11/4\). For \(B=7/16,\ b=0\), substituting \(y=1/4\) instead gives an upper bound at most \(7/4\). For the three remaining \(B\), the value \(b'=1/2\) is excluded in the original compact chamber:

* In \(D_8\), \(d'=4\), so adding \(n'\) by this simple bond has zero Schur complement. The resulting Gram matrix is singular positive semidefinite.
* In \(B_8\), the bond adjoining \(w\) is the terminal double bond. The chain on the last four old nodes and \(n'\) has labels \(3,3,4,3\). Its leading determinants before the final node are \(1,3/4,1/2,1/8\); the final determinant is zero. Therefore it is singular positive semidefinite.
* In \(E_8\), the new simple bond extends the short arm. Truncating the old long arm to length two leaves three arms of length two. Their unit Gram has null-vector entries 3 at the center, 2 on its neighbors and 1 at the ends. Eliminating the six arm nodes first leaves a zero pivot after six positive pivots.

Compactness excludes each of these parabolic subdiagrams. Thus \(y\ge1/2\). We have \(B\le15/16\), \(A^2\ge\varphi^2-B>25/16\), so the ratio is at most
\[
 (15/8)\big(1+(7/16)/(25/16)\big)=12/5<11/4.
\]
The middle- and short-tip proofs use no bound on the released bond order and include disjoint released walls.
