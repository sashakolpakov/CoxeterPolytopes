# The second wall cannot attach at the fork on any finite opening

Use the [marked diameter reduction](compact_d9_opening_rows.md) at
a \(D_9\) vertex of a compact nine-dimensional Coxeter polytope.
Number nodes from one, with hub 7 and leaves 8 and 9. Suppose
the second closer \(W\) attaches simply to a fork leaf \(j\) of
the retained \(D_7\). Then
\[
                        g=-W\cdot n_2>51/50 .
\]
Thus **every finite second opening attaches to the long tip of the
retained diagram**. This argument does not use an enumeration of the
orders of the second opening. The [hub comparison](compact_hub_circuit.md)
then bounds the remaining finite orders by 16. Independent review
of the inherited and new geometric arguments is pending.

## The height forced on the attached leaf

Write \(H=rq-p\), \(F(Y)=-rq\cdot Y\), \(X_i=H\cdot d_i\)
in the inward tangent convention of the [simultaneous tests](compact_tip_circuits.md).
Use the unit duals \(d_i\) pointing into the chamber. Put
\(t=\tanh L_1\), \(s=\sqrt{1-t^2}\). The actual first closer
is \(W_1=(tp+e_1)/s\), with \(1/2<t^2\le79/128\).
Suppose \(g\le51/50\). The [attachment classification](compact_d9_second_disjoint_gap.md)
gives \(g\ge1/\sqrt2\), with \(W\perp n_1\), and
\[
 W=h p+2g d_2+\frac{3}{2\sqrt2}d_j,\quad
 A=2g+1/2,\quad h=\sqrt{A^2-1/8}.
\]
Indeed the two dual lengths are \(2,3/\sqrt2\), with unit
directions of mutual product \(\sqrt2/3\).
Now
\[
 0\le -W_1\cdot W=(th-A/\sqrt2)/s
 <2.54(.786-.707)/.618<1/2,
\]
so this contact is zero. Consequently \(t=A/(\sqrt2 h)\) is
between .714 and .720, using the two endpoints for \(g\).
The second edge has \(\cosh L_2=\sqrt8 A\), so
\[
 X_2\ge w=\tanh(L_2/2)=\frac{h}{A+1/\sqrt8}.
\]
But \(F(W)\ge0\) also gives
\[
 X_j\le\frac{2\sqrt2}3(h-2g w)
       =\frac{1+\sqrt2}{3}w<.70
\]
by monotonicity of \(w\) and \(A\le2.54\).

## The same leaf must have height greater than .70

Let \(T\) be the actual closer on the leaf edge. Write \(T=H_0p+Z\),
\(a=-n_j\cdot T\), \(A_0=Z\cdot d_j\), and
\(B=\|Z-A_0 d_j\|^2\). Thus
\[
 H_0^2=A_0^2+B-1,\quad
 \cosh L_j=A_0/\sqrt{1-B},\quad
 D=-W_1\cdot T=(t H_0-e_1\cdot Z)/s.
\]
The walls \(T,W_1\) are distinct since \(T\) retains \(n_1\).
We need only these equations, the contact spectrum and the
[wall and ridge height estimates](compact_d9_second_bond_gap.md).
In particular \(\cosh L_j>149/51\) implies \(X_j>.70\).

The retained diagram is the path \(A_8\), numbered in order from
1 to 7, then the other fork leaf at position 8. There is at most
one attachment, since a cycle is not spherical. Its inverse unit
Gram diagonal at position \(i\) is \(2i(9-i)/9\).
Sphericity \(B<1\) therefore allows a simple attachment only at
\(1,2,7,8\) and a double bond only at 1 or 8. No larger label
fits. At least one old contact of \(T\) is heavy by the
[simply laced affine obstruction](compact_hub_circuit.md).

* With a double bond at 1 or 8, \(a=0\) gives the affine fork
  described in the hub argument, at the long end or at the other
  leaf. Hence \(a\ge1/2\), \(B=8/9\) and
  \(A_0\ge(9/4+1/\sqrt2)/(3/\sqrt2)\), which suffices.
* For a simple bond at position \(i\), \(a\ge1/\sqrt2\),
  \(A_0=((9/2)a+C_{ji}/2)/(3/\sqrt2)\), where \(C\) is the
  old inverse Gram and the four entries are \(1,2,7,7/2\)
  respectively. The costs \(B\) are \(4/9,7/9,7/9,4/9\).
  At positions 2, 7, 8 these lower bounds already give
  \(\cosh L_j>149/51\).
* At position 1, a released label four gives an affine fork on
  \(T,j,7,6\) and the other leaf. Label six is affine with 7.
  At labels five and seven the same first closer gives
  \[
    H_0^2=(9/2)a^2+a-1/2,\qquad e_1\cdot Z=(1+a)/\sqrt2,
    \qquad 0<D<1/2,
  \]
  using the bounds on \(t\). Both are impossible. At all labels
  from eight on and for every dotted contact, substituting
  \(a\ge\cos(\pi/8)\) gives \(\cosh L_j>149/51\).

Finally let \(T\) have no retained contact. Then
\(A_0=3a/\sqrt2\), \(e_1\cdot Z=a/\sqrt2\),
and \(X_j=(H_0-F(T))/A_0\).
Labels four and six again give affine subdiagrams. At label five
\(1/2<D<1/\sqrt2\). For every finite label at least seven,
\(A_0\ge3\cos(\pi/7)/\sqrt2\) and
\(F(T)\le\sin(\pi/7)/\sqrt5\), giving \(X_j>.70\).
If \(a\ge1.05\) the same comparison uses \(F(T)\le.42\)
and gives \(X_j>.70\). The function
\(\sqrt{1-A_0^{-2}}-M/A_0\) increases in \(A_0>1\) for all
these caps \(M\).

On \(1<a<1.05\) the contact \(D\) increases in \(a,t\).
Indeed \(\partial H_0/\partial a=(9/2)a/H_0>3/\sqrt2\),
and the sign of the derivative in \(t\) is that of
\(H_0-ta/\sqrt2>0\). At \((1,.714)\) and \((1.05,.720)\)
the values are respectively above \(1/\sqrt2\) and below one.
Thus the bond between \(W_1\) and \(T\) itself defines a Coxeter
ridge of order at least four. Its height comparison gives
\(F(T)\le1/\sqrt{10}\). Substitution of \(A_0\ge3/\sqrt2\)
again gives \(X_j>.70\).

This contradicts the first calculation at the same leaf. The
proof allows every other opening and arbitrary additional facets.
The [arithmetic check](../../scripts/check_compact_fork_leaf_circuit.py)
tests the stated end values with outward enclosures.
