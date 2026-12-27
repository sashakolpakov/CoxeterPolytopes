# The long-tip transverse square at two neighbouring $E_8$ links

Take a marked diameter endpoint of type $E_8+A_1$, its opposite singleton wall $n'$ and old singleton $n$. Write $s$ for the hyperbolic tangent of the singleton edge length. Release the long-tip wall of $E_8$, component axis $i=4$, frame axis zero. At the far vertex of this lateral edge the entering wall is $W$. Write $t=\tanh L$, $h=\operatorname{sech}L$, and use the original transverse vector $R$ and scale $\ell$ in $\ell W=t p-U_i-R$, where $\ell^2=h^2+|R|^2$. The original nonnegative observables for the two squares are $V=\int |R|^2=\texttt{normal_product_E8_4_4}$ and $S=\int s^2=\texttt{time_product_A1_0_0}$. The endpoint measure gives zero to both on $D_9$. [Opening coordinates](compact_e8_opening_rows.md)

The retained old diagram is $E_7+A_1$. Its positive definite vertex extension either leaves $W$ perpendicular to $E_7$ or adds it by a single simple bond at the old neighbour $j=3$ of the released tip. On the perpendicular branch $R=(\ell b)n$ where $b=-W\cdot n\ge0$. The inequality $\ell b\le ts$ from the other singleton endwall gives $|R|^2\le s^2$ and $R\cdot U_j=0$. On attachment, the replacement $E_7+W$ is itself $E_8$, $b=0$ and $W$ is its long tip. Put $\gamma=-W\cdot n_i$. The finite orders 2 and 3 are excluded on the attached branch by the affine subtree and affine triangle respectively. Thus every finite attachment has $\gamma\ge 1/\sqrt2>7/10$ and finite closing mask 3. A dotted attachment has $\gamma>1$ and closing mask 1. [Complete mask and affine exclusions](compact_e8_first_masks.md)

In the old $E_8$ inverse unit Gram the two diagonal entries and their cross term are $4,12,6$. The retained $E_7$ inverse entry at $j$ is $12-6^2/4=3$. The spatial component of $W$ on the released dual direction is $A=2\gamma+3/2=1/\ell$. Its squared retained projection is $3/4$. Consequently

\[
  \ell=2h,\qquad h=\frac{1}{4\gamma+3},\qquad |R|^2=3h^2,\qquad
  R\cdot U_j=\frac{3}{\sqrt{12}}h=\frac{\sqrt3}{2}h .
\]

In particular $h\le5/29$ on the finite attached event and $h<1/7$ on the dotted attached event. The other singleton contact $b'=-W\cdot n'$ is positive since $t s=\ell \sqrt{1-s^2}\,b'$ and $s,t>0$. Its sole contact with the replacement $E_8$ is the long tip $W$. The exterior-wall displacement estimate on this actual neighbouring $E_8$ gives $4(b')^2\ge(3+\sqrt5)/2$. This step uses only the spherical replacement and the chamber walls at the two vertices. It applies to the dotted branch as well. The singleton time then obeys

\[
 B=(b')^2=\frac{(A^2-1/4)s^2}{1-s^2},\qquad
 \frac{|R|^2}{s^2}=\frac{3}{4B}\left(1+\frac{B-1/4}{A^2}\right).
\]

For $B>1/4$, $A^2>1/4$ the last expression decreases in both variables. Substitute $B\ge13/20$ and $A^2\ge42/5$ to obtain $|R|^2\le(110/91)s^2$. On attachment this also gives $s^2\ge (273/110)h^2$, hence $|R|^2-s^2\le(57/110)h^2$. [Neighbouring $E_8$ and projection floor](compact_e8_two_end.md) · [Exterior-wall estimate](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8)

Integrate these inequalities on the same marked endpoint measure. Let $M_3,M_d$ denote the finite mask-3 and dotted mask-1 occupations, and $H=\int R\cdot U_3$. The mask occupations may also include perpendicular cases. Nonnegativity gives

\[
 \begin{aligned}
 V&\le (110/91)S,\\
 V&\le S+\tfrac{57}{110}\bigl(\tfrac{25}{841}M_3+\tfrac1{49}M_d\bigr),\\
 V&\le S+\tfrac{21}{200}H.
 \end{aligned}
\]

The last coefficient bounds $(57/110)(2/\sqrt3)(5/29)$. The original geometry also gives the elementary $V\le S+(9/100)N_{E_8}$ from $3h^2<9/100$ on attachment. The analogous [middle- and short-tip replacement comparisons](compact_e8_tip_residual_ratio.md) give $V_6\le3S$ and $V_7\le(11/4)S$. The [exact checker](../../scripts/check_compact_two_type_opening_rows.py) prices all six inequalities on the pure-$E_8$ point, checks the finite spherical deletions and algebraic constants, and reconstructs the original-coordinate quartic row for the other endpoint type from its finite atoms and whole dotted intervals. [Tilted second opening](compact_d9_tilted_second_support.md)

The registered child appends these seven homogeneous scalar rows to the complete conditional-box model with the same coordinates, equations, 26 feature potentials and finite-radius lift. Every actual chamber uses its original endpoint occupations on both types.
