# The exceptional triangle required by second order nine

Number the \(D_9\) walls from one at the long end, with hub 7 and
leaves 8 and 9. Suppose the second entering wall \(W=W_2\) has
order nine with \(N=n_2\) at a selected diameter endpoint \(p\)
of a compact Coxeter nine-polytope. Keep the same other diameter
endpoint \(q\), \(r=\operatorname{sech}d(p,q)\), \(F(Y)=-rq\cdot Y\)
and \(H=rq-p\) throughout.

**Necessary triangle.** At every vertex \(y\) maximizing \(F\)
on the ridge of \(N,W\), let \(S\) denote its other seven
incident walls. There must be a wall perpendicular to all of \(S\)
whose two contacts with \(N,W\) have magnitudes \(1/2,0\) in
some order. The face retaining \(S\) is then a triangle of angles
\(\pi/9,\pi/3,\pi/2\).

We prove this by excluding the branch in which **some** maximizing
vertex has no such wall. The case with the exceptional triangle at
every maximizing vertex remains open. The proof uses the inherited
[marked endpoint estimates](compact_surviving_openings.md) and
[seven-face radius estimate](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge).
It is conditional on those inputs and awaits independent review.

## Normal and angular bounds on this branch

Put \(g=\cos(\pi/9)\), \(s=\sin(\pi/9)\), \(L=\operatorname{span}(N,W)\),
and \(P=\|\Pi_L(rq)\|\). The ridge is a compact Coxeter seven-face.
Indeed any wall with a positive contact against the pair has squared
normal projection at least \(M^2=1/(4s^2)>1\), so cannot meet the
ridge. Projecting \(q\) to the ridge and using its radius estimate
gives \(F(y)\ge\sqrt5\sqrt{P^2+r^2}\) at the chosen maximum.

Assume there is no exceptional wall at \(y\). The second alternative
of the [maximizing vertex displacement](compact_vertex_ridge.md#at-most-one-wall-can-restrict-a-long-displacement)
applies separately here. For clarity, write each wall missing \(y\)
as \(T=h_T y+A_T+C_T\) with \(A_T\in L\) and \(C_T\) in the span
of \(S\). Inverse positivity gives \(C_T\cdot C_{T'}\ge0\), and
all nonzero \(A_T\) lie in a sector of width \(\pi/9\).
Acuteness therefore gives
\[
        h_T h_{T'}\ge g\|A_T\|\|A_{T'}\|\qquad(T\ne T').
\]
At most one wall with nonzero projection has
\(h_T/\|A_T\|<\sqrt g\). Put \(v=\sqrt{1-3s^2}/g<\sqrt g\).
If the possible exceptional ratio comes from two positive contacts
or one of magnitude at least \(1/\sqrt2\), then
\(\|A_T\|^2\ge2M^2\), so the ratio is at least
\(\sqrt{1-2s^2}>v\). For just one simple bond the projection lies
on a boundary ray with norm \(M\). Here \(C_T\ne0\) by hypothesis
and \(\|C_T\|\ge1/2\) by its product with a contacted member of \(S\).
Consequently \(h_T^2\ge M^2-3/4=(vgM)^2\).
Choose \(u\) on the other boundary ray of the normal sector in
this case and any inward unit direction otherwise.
Then \((y+vu)/\sqrt{1-v^2}\) satisfies every wall, including
the defining pair and all of \(S\). The diameter comparison yields
\[
              P\le B=\frac{\sqrt{1-v^2}}{\sqrt5-v}.
\]
We use this formula only on the stated branch.

Use the [marked frame](compact_high_second_hub.md#notation-and-two-bounds),
with \(d_i\) the inward unit tangent, \(X_i=H\cdot d_i\) and
\(H_l=H\cdot e_l\). Thus \(d_i\) is the normalized prefix sum
for \(i\le7\), and \(d_j=(e_1+\cdots+e_8\pm e_9)/3\) for the
leaves. By the [second attachment restriction](compact_fork_pair.md)
and [first pair identity](compact_d9_opening_rows.md#both-opening-times),
\[
 \begin{gathered}
 N+W=h p+V,\qquad V=(2g+1,2g,2,0,\ldots,0)/\sqrt2,\qquad
 h^2=4g^2+4g+1/2,\\
 W_1=(t p+e_1)/s_1,\qquad t=(2g+1)/(\sqrt2 h),\quad
 s_1=\sqrt{1-t^2}.
 \end{gathered}
\]
In particular \(H_1\le t<.730\). Put \(U=V/\|V\|\) and
\(z=(h-\sqrt{2(1-g)}B)/\|V\|\). Then \(H\cdot U\ge z\).
For a tangent vector \(u\) with \(k=U\cdot u<z\|u\|\), use
\[
 H\cdot u\le D(u):=zk+\sqrt{1-z^2}\sqrt{\|u\|^2-k^2}.
 \tag{1}
\]
This is Cauchy on the perpendicular components, since the upper
expression decreases when \(z\) increases. Substituting the two
tip directions and their mean gives, for \(j,k\) the two leaves,
\[
 \sqrt{1-z^2}<.324,\quad X_7<.856,\quad X_j<.803,\quad
 (X_j+X_k)/2<.781 .
 \tag{2}
\]
Here \(U\cdot d_7=(4g+3)/(\sqrt{14}\|V\|)\) and
\(U\cdot d_j=(4g+3)/(3\sqrt2\|V\|)\). The squared norm of the
mean of the leaf directions is \(8/9\). Since
\(\tanh(L_i/2)\le X_i\) for the actual edge length \(L_i\),
we have \(\cosh L_7<6.49,\ \cosh L_j<4.632\).

## Spherical and height restrictions

For a closer \(T=h_T p+u_T\) on axis \(i\), write
\(A=u_T\cdot d_i\), \(B_T=\|u_T-A d_i\|^2\). The old contacts
\(\beta_l=-T\cdot n_l\) determine
\[
 u_T=\sum_l\beta_l\sqrt{C_{ll}}d_l,\quad
 h_T^2=A^2+B_T-1,\quad \cosh L_i=A/\sqrt{1-B_T},
 \qquad C=G_{D_9}^{-1}.
\]
Indeed sphericity of the replacement gives \(B_T<1\), and the
other equations follow from unit norm and incidence. The
[inverse entries](compact_high_second_hub.md#notation-and-two-bounds)
are \(2\min(i,l)\) on the stem, \(i\) from stem \(i\) to a leaf,
and \(4.5,3.5\) on and off the leaf diagonal.
Every closer needs a heavy old contact (magnitude at least
\(1/\sqrt2\)), since the indefinite extension cannot be simply
laced in a compact chamber. Use \(0\le F(T)\le.42\).
For any other wall \(T'\) with contact
\(a=-T\cdot T'=\cos(\pi/l)\), \(l\ge4\), we also have
\[
        F(T)+a F(T')\le\sqrt{(1-a^2)/5}
 \tag{3}
\]
by projection on the Coxeter seven-ridge, as in the linked proof.
If \(a>1\), the point \((aT+T')/\sqrt{a^2-1}\) is future unit
and satisfies all walls by acuteness and its two direct products.
Thus
\[
          F(T)+F(T')/a\le\sqrt{1-a^{-2}} .
 \tag{4}
\]

At a leaf \(j\), denote the released contact by \(a\), and call
the other leaf \(k\). The [retained path test](compact_high_second_hub.md#leaf-replacements)
still leaves just three rows. In detail, a spherical extension of
the \(A_8\) path has at most one attachment. Its inverse diagonal
\(2l(9-l)/9\) allows a simple attachment at \(1,2,7,k\) or a double
one at \(1,k\). A simple bond at 7 gives \(\cosh L_j>6\). With a
simple bond at 2 the released order four gives an affine fork, so
\(\cosh L_j\ge4.5\cos(\pi/5)+1>4.632\). For double attachments,
the cases \(a=0\) and also \(a=1/2\) at position 1 are affine
as in the retained path test. The rest have \(\cosh L_j\ge5.5\).
In the remaining rows, the two attached cases have \(B_T=4/9\).
The upper limits on \(a\) follow by the length cap there and by
\(F(T)\le.42\) in the pure case, where \(X_j\ge
(\sqrt{4.5a^2-1}-.42)/(\sqrt{4.5}a)\) increases with \(a\).

| Retained contact | \(h_T^2\) | Strict upper limit on \(a\) |
|---|---:|---:|
| None | \(4.5a^2-1\) | \(1.43\) |
| Simple at 1 | \(4.5a^2+a-.5\) | \(1.52\) |
| Simple at \(k\) | \(4.5a^2+3.5a+.125\) | \(1.24\) |

## The hub closer

Write \(W_7=h_7p+u_7\), \(\gamma=-W_7\cdot n_7\).
On the retained \(A_6+A_1+A_1\) one has
\[
 \sqrt{14}A=14\gamma+\sum_{l=1}^6 2l\beta_l+7(\beta_8+\beta_9),
 \qquad B_T=\beta_{1:6}^{\mathsf T}G_{A_6}^{-1}\beta_{1:6}
                       +\beta_8^2+\beta_9^2 .
\]
The inverse \(A_6\) diagonal is \(2l(7-l)/7\). A retained stem
contact can occur at only one position, since a cycle is not
spherical. A heavy one must be double at 1 or 6 and alone.
We detail the full comparison at the thresholds (2).

* For order four at 7, \(W_7\) must contact two or more of
  \(6,8,9\), since two untouched neighbors give an affine star
  of orders \(4,3,3\). If 6 is contacted, or a leaf contact is
  heavy, the formulas give \(\cosh L_7>6.49\). For just two
  simple leaf bonds, \(B_T=1/2,\ A>4.51\); the residual
  \(u_7-A d_7\) is supported on coordinates 8 and 9. Thus (3)
  and (2) give \(X_7>\sqrt{1-.5/4.51^2}-(.317+.230)/4.51>.856\).
* A double at 6 with \(\gamma=0\) gives the affine fork on
  \(W_7,6,7,8,9\). A double at 1 with \(\gamma=0\) gives the
  full affine fork. With \(\gamma=1/2\) a double at 1 gives
  \(t\sqrt{3.5+\sqrt2}<1+1/\sqrt2=e_1\cdot u_7\), violating
  acuteness against \(W_1\). The remaining double stem cases
  have \(\cosh L_7>6.49\).
* Suppose \(\gamma\le1/2\) and a leaf is heavy. If a retained
  stem contact occurs as well, \(B_T\ge13/14\). The length
  bound excludes this unless \(\gamma=0\) and the stem contact
  is at 1. In that case the heavy leaf must have order four by
  \(B_T<1\), and \(W_7,j,7,6,k\) is affine. Two leaf contacts
  with \(\gamma=1/2\) give \(\cosh L_7>6.49\). With \(\gamma=0\)
  two contacts must have orders \(5,3\) or \(4,3\). The first
  has \(\cosh L_7>6.49\); the second closes the simple leaf too,
  giving an excluded double attachment at its other leaf.
  With \(\gamma=1/2\) and just one heavy leaf, the wall also
  closes that leaf with an excluded simple attachment at 7.
  These identifications use the [spherical deletion argument](compact_high_second_hub.md#the-wall-closing-the-hub).
* When the only contact is at one leaf \(j\), its order is finite
  by sphericity. Four and six are affine. For orders five and
  seven, put \(a=\cos(\pi/l)\). Then
  \[
       -W_1\cdot W_7=(t\sqrt{4.5a^2-1}-a/\sqrt2)/s_1
  \]
  lies respectively between the cosines of orders 3 and 4,
  and between those of 4 and 5, both impossible. For orders
  at least eight, \(u_7+a n_j=\sqrt{7/2}\,a d_7\).
  Inequality (3) gives
  \(X_7\ge(\sqrt{4.5a^2-1}-.172)/(\sqrt{7/2}\,a)>.856\),
  using the increasing expression at \(a=\cos(\pi/8)\).

Thus \(\gamma\ge\cos(\pi/5)\). The following cases have
\(\cosh L_7>6.49\) by the displayed hub formulas, with all other
contributions nonnegative.

| Retained contacts | Lower bound on \(\sqrt{14}A\) | Lower bound on \(B_T\) |
|---|---:|---:|
| A stem position from 2 through 5 | \(14(.809)+2\) | \(5/7\) |
| Position 1 and a leaf | \(14(.809)+1+3.5\) | \(3/7+1/4\) |
| Position 6 and a leaf | \(14(.809)+6+3.5\) | \(3/7+1/4\) |
| Both leaves | \(14(.809)+7\) | \(1/2\) |
| One leaf of order at least six | \(14(.809)+7(.866)\) | \(3/4\) |

With just a simple bond at 6, \(A>4.62,\ B_T=3/7\).
The residual product is \((X_7/\sqrt7-H_7)/\sqrt2<.229\)
because \(H_7\ge0\) by the old walls. For finite \(\gamma\),
\(F(W_7)<.263\) yields \(X_7>\sqrt{1-(4/7)/4.62^2}-
(.263+.229)/4.62>.856\). For disjoint contact
\(\cosh L_7>20/\sqrt8>6.49\).

If there is just one leaf contact \(b\), the residual has norm \(b\)
on coordinates 8 and 9. Hence
\[
     X_7\ge\sqrt{1-(1-b^2)/A^2}-(M+.324 b)/A ,
     \qquad A=(14\gamma+7b)/\sqrt{14}.
\]
For finite \(\gamma\) use \(M=.263\), and \(A>3.96\) at \(b=.5\),
\(A>4.34\) at \(1/\sqrt2\le b<.810\). Each lower bound exceeds
.856. For \(\gamma>1\) use \(M=.42\) and \(A>4.67\) at \(b=.5\);
larger \(b\) give \(\cosh L_7>6.49\).

For the pure hub, \(X_7\ge\sqrt{1-A^{-2}}-M/A\) with
\(A=\sqrt{14}\gamma\). In the finite case take \(M=.263\).
For \(1<\gamma\le1.04\) take \(M=.277\) from (4), and for
\(\gamma>1.04\) take \(M=.42\). In every case the lower bound
at the left endpoint exceeds .856.

## The remaining attachment at 1

The simple bond at 1 gives
\[
       h_7(x)=\sqrt{14x^2+2x-.5},\quad
       u_7(x)=\sqrt{14}x\,d_7+e_1/\sqrt2
\]
at \(x=\gamma\). Order five gives
\((t h_7(x)-(2x+1)/\sqrt2)/s_1\) strictly between the cosines of
orders four and five. Six is affine with a leaf. At higher finite
orders, (3) gives \(F(W_7)+.9 F(n_7)<.202\).
But \(h_7(x)-H\cdot(u_7(x)+y n_7)\) increases in \(x\ge.9\)
for fixed \(y\), since \(h_7'(x)>\sqrt{14}\).
For the following two evaluations one has
\[
 k=U\cdot(u_7(x)+y n_7)
   =\frac{(2x+1)(2g+1)+4x(g+1)}{2\|V\|},\quad
 Q=\|u_7(x)+y n_7\|^2=h_7(x)^2+1+y^2-2xy,
 \qquad k<z\sqrt Q .
\]
At \(x=y=.9\), (1) gives
\(h_7(x)-zk-\sqrt{(1-z^2)(Q-k^2)}>.202\), excluding the finite
orders. At \(x=1,\ y=1/1.05\) the same lower bound exceeds
\(\sqrt{1-1/1.05^2}\). By (4) this excludes
\(1<\gamma\le1.05\). Finally
\(\cosh L_7=(14\gamma+1)/\sqrt8<6.49\). Thus
\[
                           1.05<\gamma<1.24 .
\]

## Both leaf closers against this same hub wall

Take \(T_j\) as above, with \(a=-T_j\cdot n_j\), height \(h_T\).
It differs from \(W_7\) because it retains 7. Hence
\(e=-W_7\cdot T_j\) must be zero or at least \(1/2\).

**Simple at the other leaf.** Orders four and five at \(j\)
would also close 7, giving \(A_6+B_3\) or \(A_6+H_3\) there.
Order six gives an affine path through \(T_j\). Thus
\(.9<a<1.24\), and
\[
       e=h_7(\gamma)\sqrt{4.5a^2+3.5a+.125}-(7\gamma+.5)(a+.5).
\]
It increases in both arguments. Indeed the second radical has
derivative greater than \(\sqrt{4.5}\) and its ratio to \(a+.5\)
exceeds \(\sqrt{3.5}\) already at .9, increasing thereafter.
Use \(h_7'>\sqrt{14}\) and \(\sqrt{4.5}h_7>7\gamma+.5\).
The value at \(a=\gamma=1.24\) is below \(1/2\). Equality \(e=0\)
requires
\[
       4.5-\frac{a+1}{(a+.5)^2}=3.5+\frac{2}{h_7(\gamma)^2}
           \le 3.5+\frac{2}{15.5}.
\]
Thus \(a<1.03\). For \(a<1\) use (3) to get \(F(T_j)<.202\);
for \(a>1\) use (4) to get \(F(T_j)<.240\). Parallelism is
impossible. Yet \(F(T_j)>\sqrt{4.5a^2+3.5a+.125}-
\sqrt{4.5}(a+.5)(.803)>.240\) by (2) and the value at .9.

**Simple at 1.** Order four is affine, so \(a>.809\). Set
\[
 f(a)=\sqrt{4.5a^2+a-.5},\quad
 d(a)=\frac{t f(a)-(a+1)/\sqrt2}{s_1},\quad
 e=h_7(\gamma) f(a)-(7\gamma+.5)a-\gamma-.5.
\]
Both contacts increase in \(a\), and \(e\) increases in \(\gamma\).
Indeed \(f'>\sqrt{4.5}\) and \(\sqrt{14}f>7a+1\) by \(14a^2>8\).
The first contact \(d(a)=-W_1\cdot T_j\) is positive already
at .809. If \(d(a)\le\cos(\pi/5)\), then \(d(a)\ge1/2\)
implies \(1.134<a<1.375\) by endpoint evaluation. But \(e\)
lies strictly between 0 and \(1/2\) by the two evaluations at
\((\gamma,a)=(1.05,1.134),(1.24,1.375)\).
Otherwise \(d(a)\ge\cos(\pi/6)\) gives \(a>1.416\).
For \(d(a)<1\), (3) bounds \(F(T_j)\) by \(1/\sqrt{20}\).
For \(d(a)>1\), \(d(1.52)<1.01\) and (4) give the same bound.
Consequently
\[
       X_j\ge\frac{f(a)-1/\sqrt{20}-t/\sqrt2}{\sqrt{4.5}a}>.803 .
\]
The right side increases from its value at 1.416 because
\(a f'(a)-f(a)=(1-a)/(2f(a))\) and \(a<1.52\).

**Two pure leaves.** Both closers are now pure, with released
contacts \(a,b\). For each one
\[
   e=h_7(\gamma)\sqrt{4.5a^2-1}-(7\gamma+.5)a .
\]
It increases in \(a\) and is negative at 1, since
\((7\gamma+.5)^2=3.5h_7(\gamma)^2+2\).
Thus \(1<a,b<1.43\). The two closers are distinct, and their contact
\[
 E=\sqrt{4.5a^2-1}\sqrt{4.5b^2-1}-3.5ab
\]
increases in both arguments on this range by differentiation.
If either hub contact vanishes, say for \(a\), then
\[
       a^2=1+\frac{2}{14\gamma^2+2\gamma-2.5}\le15.5/13.5 .
\]
But \(0<E<E(1.072,1.43)<1/2\). If both hub contacts are
positive, each is at least \(1/2\). Squaring gives
\[
 (14\gamma^2+2\gamma-2.5)a^2-(7\gamma+.5)a-h_7(\gamma)^2-.25\ge0.
\]
At \(a=1.28\) this expression is convex in \(\gamma\) and negative
at 1 and 1.24. Monotonicity of \(e\) in \(a\) therefore implies
\(a,b>1.28\). Hence \(E>1.28^2-1>1/2\).
By (2) one leaf has height below .781, so its released contact is
below 1.31 by the pure height bound. This gives
\(E<E(1.31,1.43)<1\). Now (3) for the two leaf closers implies
\(F(T_j)<.317\), whence
\[
 X_j\ge\frac{\sqrt{4.5a^2-1}-.317}{\sqrt{4.5}a}>.803
\]
at \(a>1.28\), the final contradiction.

This proves the necessary wall at every maximizing vertex \(y\).
To see the triangle, in the plane retaining \(S\) all three wall
normals are unchanged. Each pair together with \(S\) is spherical,
so all three pairwise vertices are in the chamber by the spherical
face criterion. The three half-planes already bound their compact
triangle, and convexity prevents any other wall from cutting it.
The argument leaves that triangular alternative undecided.
