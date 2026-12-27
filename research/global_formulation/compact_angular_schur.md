# One square couples the components in the flag test

Use the [angular incidence inequality](compact_angular_joint.md)
with the [polygon prices](compact_angular_flag.md) in the case
where all meeting labels are two or three. Keep a common
nonnegative multiplier \(w\) on the
[edge distance inequality](compact_angular_length.md).
The sum over the vertices is nonpositive. As in the original
test, the choices of supporting planes can vary from vertex
to vertex. The angle and distance multipliers are common to
the whole chamber.

## The term between two components

For directions in different components put
\(a=X_iX_j/H^2\) and \(s=1-(X_i^2+X_j^2)/H^2\).
Then \(0<s\le1-2a\) and the squared height of the polygon
is \(sH^2\). Writing \(\Delta\) for the turn of the two
perpendiculars at the projected centre,
\[
         \frac{\Delta}{2}
             =\frac\pi4-\frac12\arctan(a/\sqrt s).
\]
This is the right angle case of the
[distance formula](compact_angular_perspective.md). For fixed
\(a\), \(s\arctan(a/\sqrt s)\) increases with \(s\) by
\(\arctan u\ge u/(1+u^2)\). Hence for a common polygon
charge \(h\) at these corners,
\[
 (\Delta/2-\pi h)sH^2
 \ \ge\ \gamma(H^2-X_i^2-X_j^2)-H^2\psi(a),\qquad
 \psi(a)=\frac{1-2a}{2}\arctan\frac{a}{\sqrt{1-2a}},
 \quad\gamma=\pi(1/4-h).
\]
The derivative of \(\psi\) equals
\(\sqrt{1-2a}/(2(1-a))-\arctan(a/\sqrt{1-2a})\).
The first summand is decreasing and the second is decreasing.
Use the upper tangent \(\alpha+\beta a\) at any
\(0\le q\le1/4\), where \(\beta>0\). The tangent point is
the same on all pairs of different components at this vertex.

## Separate matrices

For an occurrence \(T\) put \(r=|T|\), \(f=f_T\),
\(C=C_T\), and \(L_T f=\sum_{i\in T}X_i\).
Let \(N_T\) represent \(\sum_{i\in T} X_i^2\) on \(f\).
Use the individual angle and length supports within \(T\),
including the charges and multiplier above. Write their sum
as \(a_T H^2+ f^\top B_T f\). The matrices are those of the
[joint calculation](compact_angular_joint.md), subtracting
\(a_T C_T\) from the matrix evaluated at \(H^2=f^\top C_T f\).

Set
\[
 A_T=a_T+(\gamma-\alpha)r(n-r)/2,\qquad
 M_T=B_T-\gamma(n-r)N_T+\tfrac12\beta L_T^\top L_T .
\]
Write \(A=\sum_T A_T\), counting repeated components separately.
On using \(H^2=\delta+\sum f^\top C_T f\), the total
contribution of the vertex is bounded below by
\[
 A\delta+\sum_T f_T^\top(M_T+A C_T)f_T
                 -\tfrac12\beta\left(\sum_T L_T f_T\right)^2 .
\]
This follows by expanding the square. Use upper approximations
to the nonnegative rows \(L_T\) consistently in the cross
products before this expansion. Equivalently one can increase
the rows again in the negative term alone. Lower the matrix
entries on \(f\ge0\) before the positivity test.

## Checking all ranks

Fix the number \(c\) of components and the largest rank \(r_0\).
In each recurrence take one leading occurrence of rank \(r_0\).
Fill the remaining rank \(n-r_0\) with \(c-1\) components of
ranks at most \(r_0\) from the entire \(A,D,E\) family. At
each step keep just the best total for each accumulated rank
and count. By induction this includes all actual choices.

First minimize \(A\) to obtain a positive lower bound \(A_0\).
Require the rounded matrices \(P_T=M_T+A_0 C_T\) to be
positive definite and assign the scalar prices
\[
                b_T=\tfrac12\beta L_T P_T^{-1}L_T^\top.
\]
Now maximize the sum of these prices by the same recurrence.
A maximum at most one proves positivity of the vertex term
by Cauchy, with \(A_0\delta>0\) left over. To compute the
inverse expression it suffices to adjoin the row and column
\(L_T\) with a zero last diagonal. The negative ratio of
bordered and original determinants gives the desired
quadratic. The [arithmetic check](../../scripts/check_compact_angular_schur.py)
uses integer elimination with positive pivots on \(P_T\).
Floating point choices specify only the rational tangent
parameters. Each listed support is checked with directed
rounding. An unresolved rank and count leaves the test open.
There is no restriction on the original feature potentials.
