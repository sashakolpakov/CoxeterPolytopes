# Counting a rank-eight block on its whole transverse face

Let \(P\) be a compact hyperbolic Coxeter chamber of dimension
\(n=9,10\). The argument also applies to the control at \(n=8\).
Use unit outward wall normals, future unit vertices, and one interior
timelike vector \(z\) throughout. Write \(\delta=-z^2\),
\(H_X=-z\cdot X\), and \(Z_F^2=-z_F^2\) for the squared height of
the orthogonal projection of \(z\) to the Lorentz span of a face \(F\).
Use the [angular model](compact_angular_model.md) with its common
normalization and all 26 free feature prices. We suppress that factor
in every sum.

An eight-face with eleven facets is a **mark**. Put
\[
 g=n-7,\qquad L_*=\sum_{\text{marks }F}Z_F^2,\qquad
 L_n=\delta\,\#\{\text{marks}\}.
\]
Let \(\mathcal E_D\) sum the component energies \(f_D^\top G_D^{-1}f_D\)
over occurrences of type \(D\) at all vertices, with \(f_i=-z\cdot n_i\).
The proposed inequalities for marks alone are
\[
\begin{aligned}
 \mathcal E_{E_8}&\ge g\left(\tfrac{61}{2}L_*+\tfrac{13}{4}L_n\right),\\
 \mathcal E_{E_8}+\mathcal E_{H_4}
       &\ge g\left(\tfrac{329}{8}L_*+\tfrac{39}{8}L_n\right).
\end{aligned}                                                    \tag{1}
\]
The factor \(g\) counts a point, the two ends of an edge, or at
least three vertices of a polygon. The last section adds a term for
seven-dimensional products to the second row.

## Geometric inputs and the three vertices

Use the [eleven-facet lemma](compact_angular_eleven.md) and the
[structure and disjointness of marks](compact_angular_disjoint_child.md).
The inputs needed here are that different marks are disjoint and
that the eleven original side walls of a mark \(F\) are perpendicular
to its retaining walls. They consist of two mutually orthogonal
\(H_4\) paths \(U,V\), numbered from the five end with consecutive
labels \(5,3,3\), and \(a,b,x\). The simple bonds of \(a,b,x\)
to the paths are \(av_4,bu_4,xu_4,xv_4\). All their other products
with the paths vanish. We identify a wall with its normal.

Write \(\phi=(1+\sqrt5)/2,\ r=\sqrt\phi,\ t=\phi^6=9+4\sqrt5\).
Let \(Q\) be the vertex on \(U,V\). In the two path spans use
dual bases \(\widehat u_i,\widehat v_i\). For either unit path
Gram the leading determinants in orders two, three and four are
\(1-\phi^2/4,\ (3-\phi^2)/4,\ 1/(16\phi^4)\).
Cofactors give the inverse entries
\[
 C_{11}=8\phi^4,\quad C_{14}=2\phi^5,\quad C_{44}=4\phi^2 .
\]
The eight path normals and \(Q\) span \(F\). The prescribed products,
unit norms and the signs at \(Q\) give
\[
 a=rQ-\widehat v_4/2,\qquad b=rQ-\widehat u_4/2,\qquad
 x=\phi rQ-(\widehat u_4+\widehat v_4)/2 .
\]
Besides \(Q\), select the vertices
\[
 P_1=tQ-\phi r\widehat u_1-r\widehat v_1,\qquad
 P_2=tQ-r\widehat u_1-\phi r\widehat v_1 .
\]
Their norms are \(-1\) because \(t^2-8\phi^5(\phi^2+1)=1\),
and their products with \(Q\) are \(-t\). At \(P_1\) the only
positive values of \(-P_1\cdot w\) are \(\phi r,r,\phi^4r\) on
\(u_1,v_1,a\), respectively. For example the products with \(x,b\)
vanish by \(\phi t=(\phi+1)C_{14}/2\) and \(t=\phi C_{14}/2\).
Interchanging the paths and \(a,b\) gives the check at \(P_2\).
These are all the side inequalities in \(F\). At either vertex
the eight incident sides form \(E_8\), a simple fork with arm
lengths \(1,2,4\). The omitted wall of height \(r\) touches the
tip of the length-four arm by a five bond and no other node.
Finally \(-P_1\cdot P_2=t^2-16\phi^6=2t-1\).

Call the eight incident side normals at a selected vertex \(X\)
its block \(I\). The block spans the tangent space of \(F\) at \(X\).
Its energy \(e_I\) is the squared norm of the projection of \(z\)
to that positive definite span. In particular
\[
                   e_I=H_X^2-Z_F^2 .
\]
For positive weights \(b_i\) on unit points \(X_i\in F\), Cauchy
and the reverse Lorentz inequality applied to \(z_F\) give
\[
 \sum_i H_{X_i}^2\ge
 \frac{-(\sum_i b_i X_i)^2}{\sum_i b_i^2}\, Z_F^2 .
\]
The two \(P_i\) with equal weights give \(2tZ_F^2\). The three
points in order \(Q,P_1,P_2\) with weights \(3,4,4\) give
\((9+112t)Z_F^2/41\). Subtracting the copies of \(Z_F^2\)
and using \(t>143/8\), the selected energies sum to at least
\((135/4)Z_F^2\) on the two \(E_8\) blocks and \(46Z_F^2\)
on all three blocks.

## Repeated use of one block

Fix the **actual eight walls** \(I\) of a selected block. Their
common face \(R_I\) has dimension \(n-8\) by simplicity. At every
vertex of \(R_I\) they still form an entire \(E_8\) or two entire
\(H_4\) components. Neither admits a connected spherical extension,
by the spherical classification. Thus the same energy \(e_I\) occurs
at every vertex of \(R_I\). Moreover
\[
             Z_{R_I}^2=\delta+e_I,\qquad v_I=f_0(R_I)\ge g .
\]
Two different blocks of these kinds cannot use the same vertex,
since in rank at most ten there is room for only one \(E_8\) or
one pair of \(H_4\)'s there. Extra single \(H_4\) occurrences
may be discarded in a lower bound.

Suppose two distinct selected vertices \(X,Y\) have the same \(I\).
For \(E_8\) choose the respective walls of contact \(r\) specified
above. The long arm is intrinsic, so the two walls have identical
products with every member of \(I\). For two \(H_4\)'s fix one
of the paths and choose the wall \(a\) or \(b\) attached at its
fourth node at each vertex. Their products with \(I\) again agree,
and the contact is \(r\). In either case the chosen normals have
the form
\[
                        w=u+rX,\qquad w'=u+rY,\qquad u\in\operatorname{span} I.
\]
Indeed each lies in the span of its own mark, which is the direct
sum of \(\operatorname{span} I\) and its vertex line. The common
products fix \(u\). Writing \(c_{XY}=-X\cdot Y>1\) gives
\[
               w\cdot w'=1-r^2(c_{XY}-1)<1 .
\]
The two walls are distinct, so their ambient product is nonpositive.
It follows that \(c_{XY}-1\ge1/\phi\). This holds for nonadjacent
vertices of \(R_I\) as well.

Let \(h>0\) selected vertices lie on \(R_I\), each with its own
eight-face \(F_X\). Write \(D_X=Z_{F_X}^2-\delta=H_X^2-Z_{R_I}^2\).
Applying the preceding Cauchy comparison on \(R_I\) with equal
weights yields
\[
 \sum_X D_X\ge
 \frac{Z_{R_I}^2}{h}\sum_{X\ne Y}(c_{XY}-1)
 \ge (h-1)(\delta+e_I)/\phi .
\]
The pair sum is ordered. Thus
\[
                 v_I e_I\ge g\sum_X(e_I-\phi D_X).             \tag{2}
\]
For \(h=0\) the empty sum also works. Summing (2) over blocks gives
the two bounds in (1) before rational rounding, with penalties
\(2g\phi(L_*-L_n)\) and \(3g\phi(L_*-L_n)\), respectively.
The replacement \(\phi<13/8\) is valid because \(D_X\ge0\).
The proof uses every vertex of the transverse face and makes no
assumption on its polygon size or angles.

## Adding the unpaired seven-dimensional products

Use also the [product and extra vertex results](compact_angular_product_counts.md).
Each seven-face of type \(\Delta^4\times\Delta^3\) outside the
marks has a distinguished eight-face \(Y\) and a vertex \(q\)
on a pair \(U,V\) as above. Its ten original normals \(U,V,a,x\)
are perpendicular to the retainers of \(Y\) and have the same
contacts as above. The product is the facet at \(a\). Select
\(q=Q\) and \(p=P_2\), the product vertex omitting \(u_1,v_1\).
The formulas for these points use only the ten normals. Their
existence follows from the product description, without assuming
these are all the walls of \(Y\). The cited disjointness and
extra vertex results make these selected vertices distinct from
one another and from the selections in the marks. The two energies
sum to at least \((t-1)Z_Y^2\ge(135/8)Z_Y^2\) by the equal-weight
comparison at distance cosine \(t\).

For the \(E_8\) selections the common wall comparison still applies.
For the two \(H_4\)'s it works with contact \(r\) whenever at least
one selection comes from a mark, since that mark supplies either
choice of path. For two unpaired selections use \(x\) at both
vertices. Its two simple contacts are fixed independently of path
order, and its height is \(\phi r\). Hence \(c_{XY}-1\ge1/\phi^3\)
in that case. Give each selected vertex weight \(\lambda_X=\phi\)
except for the unpaired \(q\)'s, which have \(\lambda_X=\phi^3\).
For all distinct selections on the same block,
\(\lambda_X\lambda_Y(c_{XY}-1)\ge\max(\lambda_X,\lambda_Y)\).
Weighted Cauchy now gives
\[
 \sum_X\lambda_X D_X\ge
 \frac{Z_{R_I}^2}{\sum_X\lambda_X}
    \sum_{X\ne Y}\lambda_X\lambda_Y(c_{XY}-1)
 \ge (h-1)Z_{R_I}^2 .
\]
Here one uses \((\sum_X\lambda_X H_X)^2\le
(\sum_X\lambda_X)(\sum_X\lambda_X H_X^2)\).
This proves (2) with \(\lambda_X\) in place of \(\phi\).

Use the existing [weighted product counts](compact_angular_product_counts.md#height-and-component-energy)
\(P_m,L_m\), with the empty support at \(m=n\). Set
\[
 L_*=\sum_{m=8}^n L_m,\qquad
 W_*=\sum_{\substack{8\le m\le n\\m\ne n-1}}P_m+2L_{n-1},
 \qquad U_n=P_n-2L_n .
\]
Omit \(2L_{n-1}\) at \(n=8\). The walk identity gives the previous
\(L_*\). For unpaired products, \(U_n\) is their count times
\(\delta\) and \(W_*-2L_*\le U=\sum Z_Y^2\), since the facet
support is omitted. Each contributes a penalty of
\((\phi+\phi^3)(Z_Y^2-\delta)\). Since \(\phi+\phi^3=3\phi+1<47/8\)
and \(U\ge U_n\), the second row of (1) strengthens to
\[
 \boxed{\displaystyle
 8(\mathcal E_{E_8}+\mathcal E_{H_4})\ge
 g\left[329 L_*+39 L_n+88(W_*-2L_*)+47 U_n\right].}
\]
These rows give no additional charge in the absence of the indicated
faces. They use the earlier structural lemmas as inputs. Independent
review and the effect on the full LP remain open.

## Five measurements keeping the two kinds of blocks separate

The [generator](compact_angular_mark_transfer.py) retains the sums
before combining the estimates. Write \(A,B\) for the energies of
the selected \(E_8\) and paired \(H_4\) blocks in marks, and \(C,D\)
for the corresponding sums in unpaired products. The fifth variable is
\(U=\sum Z_Y^2\) on the latter products. All five have the common
normalization of the height measurements. These are actual simultaneous
sums on the same chamber. There is no choice of a new centre or of
a new diagram for any occurrence. This extension of the
[edge interval model](compact_angular_speed_bins.md) can be used
together with the [cross-component polygon comparisons](compact_angular_cross_turns.md).
It needs no restriction on labels or on the number of facets.

Put \(E=\mathcal E_{E_8}\) and let \(J\) count only the energies of
\(H_4\)'s occurring in pairs. The ordered charge with two \(H_4\)
marks counts each first component once in such a pair because
three copies would have rank twelve. Thus \(J\) is already a
linear combination of original coordinates. We have
\[
 A+C\le E,\qquad B+D\le J,\qquad
 U_n\le U,\qquad W_*-2L_*\le U\le\sum_{m=8}^n(P_m-2L_m).
\]
For the upper bound the additional facet term counts every
omitted singleton support for an unpaired product and may count
other supports as well. The product and mark counts are pointwise
before applying the nonnegative weights. The
[disjoint vertex count](compact_angular_product_counts.md#height-and-component-energy)
also gives
\[
     \mathrm{total}\ge A+B+C+D+41L_*+21U.
\]
This follows by using the selected energies and at least the
projected squared height at all the other counted vertices.

Apply the transverse argument to marks alone, unpaired products
alone, or both. With \(i,j\in\{0,1\}\) indicating the sources,
\[
\begin{aligned}
  8 E &\ge g\{8(i A+j C)-26i(L_*-L_n)-13j(U-U_n)\},\\
  8 J &\ge g\{8(i B+j D)-13i(L_*-L_n)-34j(U-U_n)\}.
\end{aligned}
\]
For the last term use \(\phi^3=2\phi+1<34/8\).
The proof first establishes these inequalities on each actual
transverse face. It never multiplies a marginal equation by a
variable.

For \(s,k>0\) use the weighted Cauchy inequality with cost
\(k\) on the \(Q\) height and unit cost on each \(P\) height.
The numerator uses weights \((s,1,1)\) or \((s,1)\) and the
denominator is the sum of their squares divided by the costs.
Subtract the baseline heights and put \(t_0=143/8<t\). This gives
\[
\begin{aligned}
 A+kB &\ge
 \left(\frac{s^2+4t_0(1+s)}{2+s^2/k}-2-k\right)L_* ,\\
 C+kD &\ge
 \left(\frac{s^2+1+2t_0s}{1+s^2/k}-1-k\right)U .
\end{aligned}
\]
Use also \(4A\ge135L_*\). The generator takes three rational
choices for each formula, including the original equal-cost choices.
The eight-dimensional control has one mark and no unpaired
products. It checks the three distance cosines and all generated
rows at the stored centres. It does not test a transverse edge or
polygon in a higher dimension.
