# Comparing the two directions of an exchange

The [quadratic maximum](compact_angular_quadratic.md) yields a
second family of estimates at **all** vertices, without choosing
a maximum. It is convenient to use parameters \(0\le r\le1\)
independently for each such estimate. Write \(H=-z\cdot p\),
\(f_i=-z\cdot n_i\) and \(\delta=-z^2\) for the fixed interior
centre. Let \(i,h\) be exchanged walls and \(R\) their common
retaining set. Put
\[
 a=(C_{R+i})_{ii},\quad X=(C_{R+i} f)_i/\sqrt a,\qquad
 W_h(r)=\frac{(C_{R+h}(r) f)_h}{\sqrt{C_{R+h}(r)_{hh}}}.
\]
The vector of wall heights in each expression is restricted to
the indicated walls. We use \(C_S(r)=((1-r)\mathrm{Id}+rG_S)^{-1}\)
and \(C_S=C_S(1)\). All inverses exist and are entrywise
nonnegative.

Let \(u,v\) be the two vectors of negative contacts of \(i,h\)
with \(R\), and set
\[
 q=v^\top C_R v<1,\quad
 p_0\le p_*=-n_i\cdot n_h+u^\top C_R v,\quad A=\sqrt a\,p_* .
\]
We always take \(p_0\ge0\). Use one for a disjoint exchange.
For a meeting exchange use the lower bound obtained by retaining
just the old nodes of its [marked minimal diagram](compact_angular_groups.md)
in this expression, by inverse positivity.

## The cost of omitting the common walls

Let \(R'\) be the union of those components of \(R\) that
admit a larger spherical component as an extension. It suffices
to omit \(H_4,F_4,E_8\) and the dihedrals of label at least six,
or even to keep all of \(R\). The vector \(v\) is zero on
omitted components, by positive definiteness of \(R+h\).
Put
\[
    Z^2=(1-r)^2 f_{R'}^\top C_{R'} C_{R'}(r)^2 f_{R'},
           \qquad D=H^2-X^2-Z^2.
\]
The eigenvalues of \((1-r)C_{R'}(r)\) are in \([0,1]\) and
the inverses commute. Hence \(0\le Z^2\le f_R^\top C_R f_R\)
and \(D\ge\delta>0\). This quantity can be chosen with the
same omitted components at the two ends.

Expansion of the entering normal at \(p\), followed by the
block inverse identity on \(R+h\), gives
\[
 \sqrt{A^2-1+q}\,H
 = A X+\sqrt{1-r^2v^\top C_R(r)v}\,W_h(r)
                   +(1-r)v^\top C_R C_R(r) f_R .
\]
Cauchy bounds the last term by \(\sqrt q\,Z\).
If \(A\ge1\), another application of Cauchy gives
\[
    \sqrt{A^2-1}\sqrt{D+X^2}+\sqrt q\,Z
                     \le \sqrt{A^2-1+q}\,H .
\]
Consequently
\(\sqrt{A^2-1}\sqrt{D+X^2}-A X\le W_h(r)\).
The left side increases with \(A\ge1\) because \(D>0\).
Thus at every \(0\le b\le p_*\) we have
\[
        (ab^2-1)D\ \le\ X^2+2\sqrt a\,b X W_h(r)+W_h(r)^2 .
\]
Indeed for \(ab^2\ge1\) use \(\sqrt a\,b\) in place of \(A\)
and square after moving the negative term. Otherwise the
left side is nonpositive.

## Linear rows

Choose \(\theta>0,\ s>0\). Insert \(b=\min(\theta,p_0)\),
divide by \(a\), apply Young's inequality and enlarge \(D\)
to \(H^2-X^2\) only in the correction. This gives
\[
 \boxed{\quad
 (\theta^2-1/a)_+ D\ \le\
  (1+s)\frac{X^2}{a}
  +(1/a+\theta^2/s)W_h(r)^2
  +(\theta^2-p_0^2)_+(H^2-X^2) .\quad}                          \tag{1}
\]
The positive part on the left is allowed by nonnegativity
of the right. For any fixed \(0<d\le1\), restrict the charge
to axes with \(1/a\le d\), then pay for all reverse terms
with \(d+\theta^2/s\). This uses only the original axes and
the same reversed edges, with the last correction charged on
both orientations of the common edge height. It applies at
arbitrary meeting labels. For \(r=0\) the reverse term is
just the squared height of the other wall. For \(r=1\)
it is the square of the reverse axis height. Intermediate
choices retain some of the information from the common walls.

A convenient version for summation divides (1) by the coefficient
of \(W_h(r)^2\). Put \(\lambda=1/a\). For any
\(0<b_*\le\theta^2\) use the charge on the left below only on
axes with \(\lambda\le b_*\). Then
\[
 \mathbf1_{\lambda\le b_*}
 \left(\frac{s(\theta^2-\lambda)}{\theta^2+s\lambda}D
      -\frac{s(1+s)\lambda}{\theta^2+s\lambda}X^2\right)
 \le W_h(r)^2+s(1-p_0^2/\theta^2)_+(H^2-X^2).                   \tag{2}
\]
Both coefficients on the left have the correct monotonicity
to substitute an upper bound on \(\lambda\) throughout a
component type. If it exceeds \(b_*\), simply erase the
left term and retain the nonnegative right side. In the
unbounded dihedral family one can therefore use
\(\lambda\le1-\cos^2(\pi/5)\).

Sum (2) over all oriented edges. The \(W_h(r)^2\) terms
are precisely the \(W_i(r)^2\) terms by reversal. The correction
is read off the same simplex height measurements as in the
[determinant comparison](compact_angular_projection.md).
When estimating \(Z^2\) within the old component with \(i\)
deleted, one needs the corresponding coefficient matrix on
that component alone. For every other occurrence \(D_0\) one
can use the upper estimate \(\kappa_{D_0}^2 e_{D_0}\) with
\(\kappa\) an upper bound on the greatest eigenvalue of
\((1-r)C_{D_0}(r)\), or zero on an omitted component.
This uses exactly the ordered occurrence energies of the
original model. In particular a component that cannot acquire
the arriving wall keeps all of its energy in \(D\).
The comparison is independent of any choice of a maximum
and makes no claim that the new cone is infeasible.

The [implementation](compact_angular_exchange.py) uses the
threshold \(b_*=\theta^2\). On a pooled dihedral put
\(l=\cos(\pi/5)\). At \(r=0\) the two reversed squares have sum
\(f_1^2+f_2^2\le(1-l^2)e_T\). At \(r>0\) we may use the two
ordinary axis squares instead, since
\[
 W_i(r)=\frac{f_i+r u^\top C_R(r)f_R}
                {\sqrt{1-r^2u^\top C_R(r)u}}
\]
increases with \(r\) by the walk expansion. The same
\((1-l^2)e_T\) times \((1-r)^2\) bounds the internal
loss after deleting either member. On other types all required
entries can be bounded from their values in the multiquadratic
field. The upper bound on the outside eigenvalue uses the
largest row ratio on a positive vector, or one by the
spectral comparison above.

The [checker](../../scripts/check_compact_angular_exchange.py)
tests the expansion and (2) in the known chamber, with the
actual negative product after projection for \(p_0\) and
four choices of \(r\). For this comparison only components of
the retained walls actually touched by \(h\) are needed in
\(Z^2\), by the same proof. The aggregated LP has its own
lift check.
