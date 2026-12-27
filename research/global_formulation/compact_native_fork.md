# Native opposite walls at a compact \(D_r\) vertex

This is the argument for
[check_compact_native_fork.py](../../scripts/check_compact_native_fork.py).
Its possible scopes are \(D_9,D_{10},D_9+A_1\), with an optional
specified opposite. The default scope requires an opposite having
only label five at node \(1\). The option `--anchor none` drops that
requirement. A surviving interval gives no realization result. The
argument makes no flag assumption.

Use the single farthest vector \(x\), the dual basis \(\omega_i\),
its Gram \(C\), and equations (1), (3a), (3b) of the
[projection notes](compact_projection.md). The trivalent node is
\(r-2\), its two short arms are \(r-1,r\), and the optional singleton
is \(0\). Write \(R_I=C-C_{*,I}C_{I,I}^{-1}C_{I,*}\). This is the
Gram of the residuals of the duals after projecting onto the released
dual span \(I\). On its nonzero block it is the inverse Gram of the
retained old facets, so its entries are nonnegative.

## All possibilities at a selected direction

For the actual opposite at \(i\) write its unit normal as
\(c=s_0p-\beta\omega_i-E\), with \(E\) the sum of all other weighted
duals. There is at most one positive coefficient of \(E\) on each
connected component after deletion of \(i\), since the replacement is
spherical. All these coefficients are finite labels. Allow zero,
all finite labels and every dotted weight at \(i\). A large-label
tail is enclosed by \([\cos(\pi/(M+1)),1]\) above cutoff \(M\).
The eigenvalue obstruction in (3b) requires a native weight exceeding
\(1/2\). We can also reject induced simply laced cycles and the
following affine subdiagrams.

* A label six followed by a single bond with the two ends orthogonal.
* A star with labels four, three and three and pairwise orthogonal leaves.
* A label four attached only at a leaf of the last \(D_4\).

For the star the three squared weights sum to one. For the last test
the leaf inverse diagonal of \(D_4\) equals two. These tests are used
only when the extra contacts leave the indicated induced diagram intact.

Set \(D=C_{ii}\), \(\rho=E\cdot\omega_i/D\) and
\(q=\|E-\rho\omega_i\|^2<1\). The compact variable
\[
 z=(\beta+\rho)^{-1},\qquad
 zc=sp-V,\qquad V=\omega_i+z(E-\rho\omega_i),\qquad
 s^2=D-(1-q)z^2
\]
includes the entire dotted half-line by allowing zero as a limiting
endpoint. The denominator is positive since the wall closes \(i\).
Each nonzero native coefficient is at least \(1/2\) and each native
entry of \(C\) is at least one, so \(z\le 2D<10r\). This also covers
\(\beta=0\).

Put \(M_j=(V\cdot U_j)^2\), \(U_j=\omega_j/\sqrt{C_{jj}}\). For
each \(j\), the quantity \(V\cdot\omega_j\) equals
\(C_{ij}+zR_{\{i\}}(E,\omega_j)\), where \(R\) acts on dual
coefficients. It is nondecreasing in \(z\).
A cut requires \(M_j>s^2\), and a distinct opposite implies
\(M_j<s^2\) by the shadow inequality. Thus either
\(t_j^2=s^2/M_j\) or \(t_j^2\ge M_j/s^2\), giving a lower comparison in
both cases. A single wall closes at most four directions by the Lannér
argument. A dotted contact at \(i\) precludes a cut anywhere else.
When a requested direction has uncertain status, the checker branches
over each possible tie with an existing wall and all distinct new
opposites. It also excludes all intersections of compulsory cut sets.
This covers arbitrary shared opposites, including nonadjacent ties.

For example the specified label five alone at \(1\) has
\(s_0^2=2\cos^2(\pi/5)-1=(\sqrt5-1)/4\). In the scaled convention
\(V=\omega_1\), \(s^2=2-\sec^2(\pi/5)\), and \(M_j=2/j\) on the
stem, \(2/r\) at the spins. Exactly the first four directions close.

## Enforcing the full contact spectrum

For another scaled normal \(tp-W=z'c'\) set
\[
 P=\omega_i\cdot W,\qquad
 L=R_{\{i\}}(E,W)\ge0,\qquad
 g=-c\cdot c'.
\]
The actual contact equation is
\[
 t\sqrt{D-(1-q)z^2}=P+(L+gz')z .
\]
This formula also covers overlapping supports and contacts on an
outside singleton. Given a putative lower bound \(g_0\ge0\), membership
in \(g\ge g_0\) requires
\[
 [t^2(1-q)+(L+g_0z')^2]z^2+2P(L+g_0z')z
       \le Dt^2-P^2 .
\]
The inequality reverses for an upper bound. All coefficients on the
left are nonnegative. For a necessary upper bound on \(z\) take lower
left coefficients and the upper right side. Reverse these endpoints
for a lower bound on \(z\). If the left side can vanish identically in
the weak upper test, keep the whole interval. An actual right side
at most zero is impossible for the upper test, since \(z>0,q<1,t>0\).
Intersect with the contact ranges \(0,\cos(\pi/m),m\ge3\), or \(g>1\).
The fixed-wall comparison keeps separate intervals, and the remaining
pairs can use their union's enclosing interval. Thus an approximation
to a discrete contact cannot discard a possible exact contact.

## The pure label-five wall at the long end

Here is a hand reduction for the default anchor in **connected**
\(D_9,D_{10}\). Put \(m=r-2,\ c=\cos(\pi/5),\ a=2c^2-1,\ d=1/\sqrt2\)
and denote the two spins by \(+,-\).
For a different actual opposite with native vector \(v\) its contact
with this anchor has to be
\[
       g(v)=\sqrt{a(\|v\|^2-1)}-c\,\omega_1\cdot v
                \ \in\ \{0,1/2,d,c,\ldots\}\cup(1,\infty).
\]
**The remaining opposites are all distinct, and every one has a
positive contact at its own removed node.** The only possible remaining
pure wall with a finite label is label five at node \(5\).

First consider just one native contact. Such a wall closes its own
axis, so its contact is outside the first four. A finite weight
\(u\) is in \([d,1)\). For a spin use
\(\sqrt{a(ru^2/2-1)}-cu\). This lies strictly between zero and
one half. For a stem position \(k\) use
\(\sqrt{a(2ku^2-1)}-2cu\). At \(k=5\) its only allowed value
is zero, at \(u=c\). At \(k=6,7\) it lies strictly between zero
and one half. At \(k=8\) it increases past \(1/2\) between
\(.94\) and \(.951\), and stays below \(d\). No finite label lies
in that interval since \(\cos(\pi/9)<.94\) by the triple-angle
formula and \(\cos(\pi/10)>.951\). These functions are increasing
by differentiation. The label-five wall at \(5\) closes only that
remaining direction since on deleting any later stem node the
retained inverse diagonal at \(5\) is at least \(10/6\), and deleting
a spin gives \(10(r-5)/r\).

Suppose now that two directions close and the wall has at least two
contacts. The path between any two contacted nodes in the old tree
must contain both closed nodes. Otherwise deleting one of the closed
nodes would leave a cycle in a spherical diagram. Cutting any edge on
the path between the two closed nodes now shows that there is exactly
one contact on each side. Both labels are finite and at least one
has weight at least \(d\).

* First let the closed nodes be stem positions \(5\le i<j\le m\).
  The left contact must be at \(i\). Otherwise deletion of \(i\)
  retains a left cost at least \((i-1)/(2i)\) and a right cost at
  least \(3/8\), with one of those minima doubled. This exceeds one.
  For \(i\le m-2\) the right \(D_{r-i}\) has inverse diagonals at
  least two, forcing the right label three. The left weight is then
  at least \(d\). Deletion of \(j\) retains left inverse diagonal
  \(2i(j-i)/j\), forcing \(j=i+1\) and left weight exactly \(d\).
  A right contact beyond \(j\) would cost at least another \(1/4\)
  in addition to \(i/(i+1)\), so it is at \(j\). The same conclusion
  holds for \(i=m-1\) if the right weight is \(1/2\). Otherwise
  the right diagram on deleting \(i\) is \(A_3\), forcing a heavy
  contact on a spin. The left weight is \(1/2\) and deletion of \(m\)
  forces the spin weight \(d\).
* If a stem position \(i<m\) and a spin close, that spin is contacted
  and the same deletion argument forces the other contact at \(i\).
  But deleting the spin leaves inverse diagonal \(2i(r-i)/r\ge4\)
  at \(i\), impossible even at weight \(1/2\).
* If \(m\) and a spin close, the spin is contacted. A second contact
  strictly to the left of \(m\) would, on deletion of \(m\), have
  to be simple at \(1\) or \(m-1\) with spin weight \(d\). Position
  \(1\) leaves the affine attachment on the last \(D_4\), and
  \(m-1\) fails the preceding diagonal test on deleting the spin.
  Thus the second contact is at \(m\) or the other spin. At \(m\)
  it must have weight \(1/2\) by deletion of the spin. For contacts
  at both spins, deletion of \(m\) requires weights \(1/2,u\) with
  \(u=d\) or \(c\).
* If the two spins close then both are contacted. Deleting either
  leaves inverse diagonal \(2(r-1)/r\) at the other. Both weights
  \(d\) would give cost exactly one on deleting \(m\), an impossible
  light ray. This again leaves a spin pair \(1/2,d\).

The following bounds rule out every remaining pair. They follow by
substitution in \(g(v)\), with \(2.23606<\sqrt5<2.23607\) and
\(1.41421<\sqrt2<1.41422\). For the spin with a central contact
use that the expression increases with \(u\), by differentiating
\(\sqrt{a(ru^2/2+mu+m/2-1)}-c(u+1)\).

| Native vector | Conditions | Interval containing \(g(v)\) |
|---|---|---|
| \(d\omega_i+\omega_{i+1}/2\) | \(i=5,6\) | \((.12,.35)\) |
| \(d\omega_i+\omega_{i+1}/2\) | \(i=7\) | \((.51,.55)\) |
| \(d\omega_++\omega_{m-1}/2\) | either rank | \((.23,.39)\) |
| \(u\omega_++\omega_m/2\) | \(r=9,\ d\le u<1\) | \((.34,.47)\) |
| \(u\omega_++\omega_m/2\) | \(r=10,\ u=d\) | \((.46,.49)\) |
| \(u\omega_++\omega_m/2\) | \(r=10,\ c\le u<1\) | \((.51,.62)\) |
| \(u\omega_++\omega_-/2\) | \(u=d,c\) | \((.23,.40)\) |

Finally suppose the removed weight is zero. A spin deletion permits
only one contact. A deletion at a stem position \(5\le i<m\) likewise
permits at most one since the costs on opposite sides with one heavy
contact already exceed one. A single contact would close another
axis. On deleting \(m\), three positive contacts cost at least
\((m-1)/(2m)+1/4+1/4+1/4>1\) including the heavy increment.
For two contacts on the spins the last table row applies. For one on
the left and one on a spin, the cost forces the left contact simple
at \(1\) or \(m-1\) and spin weight \(d\). The first is affine and
the second is the third table row. This proves the stated reduction.
The checker keeps the broader alternatives and does not require this
hand reduction.

## Affine cuts for distance variables

The following inequalities are independent of the interval checker.
They apply to any distinct opposites with \(0<K=U_i\cdot U_j<1\),
in particular all pairs among the remaining directions of the
connected anchored case. Write \(t=t_i\), \(X_k=x\cdot U_k\),
\(D=1-K^2\), and put
\[
 \alpha=\frac{v_i\cdot U_j}{v_i\cdot U_i}.
\]
Inverse positivity and the shadow comparison give
\(K\le\alpha\le t t_j\). Also \(J(t_k)\le X_k<t_k\), since
\(x\cdot v_k<s_k\) and \(x\cdot v_k\ge X_k(v_k\cdot U_k)\).
The latter follows by inverse positivity after deletion of \(k\).
Thus one can use all tangents to \(J\) and to \(K/t\) in the
inequalities \(X_i\ge J(t)\) and \(t_j\ge K/t\).

The feasible point of (3a) has Klein displacement
\[
 Y=\frac{(t^2-\alpha^2)U_i+(\alpha-Kt^2)U_j}{t(1-K\alpha)} .
\]
Indeed \(Y\cdot U_j=\alpha/t\) is preserved by that projection and
the other equation is \(Y\cdot v_i=s_i\).
The loss \(1-Y^2\) has numerator
\((t^2-\alpha^2)[D(1-t^2)+(\alpha-K)^2]\) on the squared
denominator. For any \(u>0\) the arithmetic-geometric mean inequality
therefore gives
\[
 R(\alpha)=(t^2-\alpha^2)(X_i+u/2)+(\alpha-Kt^2)X_j
 -t(1-K\alpha)+\frac{D(1-t^2)+(\alpha-K)^2}{2u}\ \ge0 .
\]
This also supplies a degree-three polynomial moment inequality.

To obtain affine inequalities, suppose \(a\le t\le b,\ c\le t_j\le d\).
Put \(m_0=J(a)\), \(n_0=J(c)\), \(A=(u-D/u)/2\) and
\(B=\sqrt{D(1-n_0^2)}\). Set
\[
 E=\max\left(0,H+(bd-K)\max(0,1/(2u)-m_0-u/2)\right),
 \qquad H=d+K(a-2m_0-u).
\]
For \(K^2\ge1/2\) one can replace \(H\) by the smaller of itself and
\(K[b+(K^{-2}-2)m_0-u]\). In fact, for \(\delta=\alpha-K\),
\[
 R(\alpha)-R(K)=\delta(X_j+Kt-2KX_i-Ku)
    +\delta^2(1/(2u)-X_i-u/2).
\]
Use that \(t-2J(t)\) decreases, and, for the second estimate,
\(X_i\ge KX_j\). It follows that \(R(\alpha)\le R(K)+E(t t_j-K)\).

Write \(L(t)=(t^2-K^2)/D\). For \(e=a\) set \(s=A+B\), and for
\(e=b\) set \(s=A\). Take
\[
 H_s(t)=
 \begin{cases}
 ((a+b)t-ab-K^2)/D,&s\ge0,\\
 (2qt-q^2-K^2)/D,&s<0
 \end{cases}
\]
where \(q\) is arbitrary. For each choice and either
\(P=b t_j+c t-bc\) or \(P=a t_j+d t-ad\), impose
\[
 L(e)(X_i+u/2)+(1-L(e))(KX_j+D/(2u))
 +s(H_s(t)-L(e)) + E(P-K)/D\ \ge\ t .
\]
Indeed \(R(K)/D\) is the first two terms with \(e=t\), minus \(t\).
Their slope in \(L\) is \(A+X_i-KX_j\in[A,A+B]\) by inverse
positivity and Cauchy in \(U_j^\perp\). The two endpoint choices
give upper bounds on these terms. The secant or tangent replaces
\(sL(t)\) by an affine upper bound and \(P\ge t t_j\) on the box.
All these comparisons concern one vector \(x\).

## Uniform bounds at the anchored spins

Continue with the pure label-five anchor in connected \(D_9,D_{10}\).
Here and below \(c=\cos(\pi/5)\), \(a=2c^2-1,\ d=1/\sqrt2,\ m=r-2\).
Use unscaled wall normals. Both spins have **dotted** removed weights.
Indeed deletion of \(+\) leaves \(A_{r-1}\), so in
\(v=\beta\omega_++\delta\omega_k\) the only possible nonzero extras are
\[
 k\in\{1,2,m,-\},\ \delta=1/2,\qquad
 k\in\{1,-\},\ \delta=d .
\]
This follows from the diagonals \(2k(r-k)/r\), numbering the other
spin last on the chain. The function \(g(v)\) increases in \(\beta\)
since \(\|v\|^2-1=(r/2)(\beta+\rho)^2-(1-q)\), \(q<1\) and
\(\sqrt{ar/2}>c\). For a finite removed weight, the following
tests exhaust the alternatives.

* A pure wall or \(k=m\) was treated in the preceding hand reduction.
  At \(k=1,2\) even \(\beta=1\) gives \(g<0\).
* At \(k=-,\delta=1/2\) one needs \(\beta\ge d\). On \([d,1]\)
  one has \(.23<g<.49\).
* At \(k=-,\delta=d\) one can allow \(\beta\in[1/2,1]\).
  In rank nine, \(.23<g<.45\). In rank ten, \(.23<g<.57\) and
  \(g(\sqrt3/2)<1/2<g(.9)\) with \(.9<\cos(\pi/7)\).

All bounds here are by substitution at the endpoints. In the last
case the formula in rank ten is
\(\sqrt{a(5\beta^2+4\sqrt2\beta+3/2)}-c(\beta+d)\).

Here is a useful way to bound the entire dotted tail. Given a unit
direction \(W\) with \(x\cdot W\ge l>K=U_i\cdot W\), set
\[
 M_i=K l+\sqrt{(1-K^2)(1-l^2)},\qquad
 h_i=\frac{1-M_i^2}{1+M_i^2}.
\]
Then \(X_i<M_i<1\) by Cauchy and \(\|x\|<1\). In particular
\[
 \eta_i=\sqrt{1-t_i^2}=
 \frac{\sqrt{1-q_i}}{\sqrt{C_{ii}}(\beta_i+\rho_i)}>h_i ,
 \qquad \beta_i+\rho_i<\frac{\sqrt{1-q_i}}{\sqrt{C_{ii}}h_i}.
 \tag{A}
\]
The same implication holds for any verified strict cap \(M_i<1\).
Take \(W=U_4,\ l=J(t_4)>.786\). This treats all stem indices at
least seven and both spins since \(K=2/\sqrt i\) or \(2/\sqrt r\).
It also bounds the only possibly unbounded **retained** labels in
this anchored case. A retained label \(L\ge6\) requires an isolated
node after deletion, so it can occur only on a spin when deleting
\(m\). Then \(q_m\ge\cos^2(\pi/L)\) and
\(\beta_m+\rho_m\ge1/2+\sqrt3/4\). Consequently
\[
 \pi/L\ \ge\ \sin(\pi/L)>
 \sqrt{2m}\,h_m(1/2+\sqrt3/4).
\]

At either spin the possible contact costs and offsets are
\[
\begin{array}{c|cc}
 k & \rho &q\\\hline
 1,2 &2k\delta/r & 2k(r-k)\delta^2/r\\
 m &2m\delta/r &4m\delta^2/r\\
 - &m\delta/r &2(r-1)\delta^2/r
\end{array}
\]
For a pure spin \(g\ge1/2\) since \(g(1)>0\). In either rank,
a given pure contact \(g\) with the anchor determines \(\beta\) by
\[
    (ar/2-c^2)\beta^2-2cg\beta-a-g^2=0.
\]

## A linear spin bound in rank ten

In connected anchored \(D_{10}\), one has
\[
                       \max(X_+,X_-)>.81.
\]
Thus one may label the spins so that \(X_+>.81\).
Using this spin in (A) bounds both nodes five and six, since
\(U_i\cdot U_+=\sqrt{i/10}\) there.

Suppose instead both projections are at most \(.81\). Then (A)
gives \(\beta+\rho<2.16\sqrt{1-q}\) at either spin. The table
excludes \(k=2,m\) or \(\delta=d\) since \(\beta>1\). For
\(k=1,\delta=1/2\) it gives \(\beta<1.51\), but \(g(1.51)<0\).
For \(k=-,\delta=1/2\) it gives \(1<\beta<1.21\), forcing
\(g=1/2\) in
\[
 g=\sqrt{a(5\beta^2+4\beta+1/4)}-c(\beta+1/2).
\]
Call this case \(M\). For a pure spin \(\beta<2.16\) gives
\(g<.9<\cos(\pi/7)\). Write \(F(Y)=-(p-x)\cdot Y\).
For the four possible pure contacts one has
\(F(c_\pm)\ge\sqrt{5\beta^2-1}-.81\sqrt5\beta\), an increasing
lower bound. Substitution gives the following intervals.

| Case | \(g\) | Interval for \(\beta\) | Strict lower bound on \(F(c_\pm)\) |
|---|---|---|---:|
| \(A\) | \(1/2\) | \((1.367,1.369)\) | .408 |
| \(B\) | \(d\) | \((1.79,1.795)\) | .631 |
| \(C\) | \(c\) | \((2.005,2.015)\) | .735 |
| \(D\) | \(\sqrt3/2\) | \((2.12,2.135)\) | .79 |
| \(M\) | \(1/2\) | \((1.048,1.050)\) | |

Two \(M\) walls have mutual contact \((\beta-1/2)^2-1<0\).
Between \(M\) and a pure wall the contact equals
\[
 \sqrt{(5\beta^2+4\beta+1/4)(5\beta'^2-1)}-(4\beta+2.5)\beta'.
\]
It increases in \(\beta'\), since
\(\sqrt{5(5\beta^2+4\beta+1/4)}>4\beta+2.5\) on the interval
for \(M\). This expression is negative at \(A\), and strictly
between zero and \(1/2\) at \(B,C,D\).

For pure walls \(P,Q\) the mutual contact
\(G=\sqrt{(5\beta^2-1)(5\beta'^2-1)}-4\beta\beta'\) increases in
both weights on these intervals by differentiation. In case \(AA\)
it is \(\beta^2-1\in(.868,.875)\), strictly between labels six
and seven. In the other cases \(G>1\). Then \(P+GQ\) is feasible
since its products with \(P,Q\) are nonpositive and all other
walls pass by acuteness. Hence \(F(P)+GF(Q)\le\sqrt{G^2-1}\).
The following upper bounds on \(G\), together with the lower
table entries in the indicated order, contradict that inequality.
It suffices to check each upper endpoint since
\(\sqrt{G^2-1}\) has derivative greater than one.

| Pair | \(AB,AC,AD\) | \(BB\) | \(BC,BD\) | \(CC\) | \(CD,DD\) |
|---|---:|---:|---:|---:|---:|
| \(G\) at most | 1.84 | 2.23 | 2.86 | 3.07 | 3.56 |

## A linear spin bound in rank nine

In connected \(D_9\) with the pure label-five anchor, one has
\[
                         \max(X_+,X_-)>.8166 .                \tag{B}
\]
The larger spin may be called \(+\) by symmetry. Since
\(\sqrt{6/9}<.8166\), this bounds both \(X_5\) and \(X_6\) away
from one by (A). In particular \(X_6<1-5\cdot10^{-9}\), since
otherwise \(\|x-U_6\|<10^{-4}\) and both spin projections would
be below \(\sqrt{6/9}+.0001<.8166\).

Suppose both \(X_\pm\le .8166\). By (A),
\[
                     \beta_\pm+\rho_\pm<2.36\sqrt{1-q_\pm}.
                     \tag{C}
\]
Write \(F(Y)=-(p-x)\cdot Y\), so \(F(P)>0\) for every wall normal
and \(F(Y)\le\sqrt{-Y^2}\) for every feasible timelike vector.

### The two spins are determined

Apply (C) to the preceding table of \(\rho,q\) at a spin. At
\(k=1,\delta=1/2\) one has \(\beta<1.65\) whereas \(g(1.65)<0\).
For \(k=2,m\) or \(\delta=d\), (C) gives \(\beta<1\).
The only remaining nonpure candidate is \(k=-,\delta=1/2\), with
\(1<\beta<1.38\). Its increasing contact
\[
 \sqrt{a(4.5\beta^2+3.5\beta+1/8)}-c(\beta+1/2)
\]
lies strictly between zero and \(d\), so it must equal \(1/2\),
giving \(1.3207<\beta<1.3209\). Call this case \(M\).
At a pure spin (C) gives \(\beta<2.36\) and hence \(g<\sqrt3/2\).
The three possible contacts with the first wall are called
\(A,B,C\) below. Their weights satisfy
\[
 (4.5a-c^2)\beta^2-2cg\beta-a-g^2=0 .
\]
The last column follows from
\(F(c_\pm)\ge(c\beta+g)/\sqrt a-.8166\sqrt{4.5}\beta\) in the pure
case, replacing \(\beta\) by \(\beta+1/2\) in this bound for \(M\).
All the numerical intervals here follow by rational endpoint
substitution, for instance with radicals bounded within \(10^{-8}\)
by squaring.

| Case | \(g\) | Interval for \(\beta\) | Strict lower bound on \(F(c_\pm)\) |
|---|---|---|---:|
| \(A\) | \(1/2\) | \((1.5798,1.5799)\) | .461 |
| \(B\) | \(d\) | \((2.082,2.0824)\) | .694 |
| \(C\) | \(c\) | \((2.337,2.34)\) | .807 |
| \(M\) | \(1/2\) | \((1.3207,1.3209)\) | .32 |

Two \(M\) walls give mutual contact \((\beta-1/2)^2-1<0\).
For \(M\) of weight \(\beta\) and a pure wall of weight \(\beta'\),
their contact is
\[
 G=\sqrt{(4.5\beta^2+3.5\beta+1/8)(4.5\beta'^2-1)}
          -(3.5\beta+2.25)\beta'.
\]
The table gives \(0<G<1/2\) for \(MA\), impossible,
\(.95<G<.98\) for \(MB\), and \(1.1<G<1.25\) for \(MC\).
In the last case the two normals \(P,Q\) in that order have
\(P+GQ\) feasible, whereas
\(F(P)+GF(Q)>.32+.807>\sqrt{1.25^2-1}\).
For \(MB\) let \(P\) be the pure wall and \(Q\) the other one, with
times \(s>4.3\) and \(t<3.56\). Write \(\delta_0=1-G^2\). Then
\[
 Y=P+GQ+\delta_0p/s
\]
passes every original wall. Its product with \(P\) is zero and with
\(Q\) negative, and all other products are nonpositive by acuteness.
Hence \(F(P)\le F(Y)\le
\sqrt{\delta_0(1+2Gt/s+\delta_0/s^2)}<.52\), a contradiction.

### The two pure weights

For two such walls the mutual contact is
\[
 G=\sqrt{(4.5\beta^2-1)(4.5\beta'^2-1)}-3.5\beta\beta'>1 .
\]
This expression increases in each argument on the displayed
intervals, as follows directly by differentiation. For each pair
except \(BB\), upper bounds by substitution are

| Pair | \(AA\) | \(AB\) | \(AC\) | \(BC\) | \(CC\) |
|---|---:|---:|---:|---:|---:|
| \(G\) at most | 1.51 | 2.256 | 2.63 | 3.9 | 4.48 |

If \(P,Q\) are the two walls in table order, \(P+GQ\) is feasible.
Thus \(F(P)+GF(Q)\le\sqrt{G^2-1}\), contradicting the two tables.
For the numerical comparison substitute the lower bounds for \(F\)
and the upper bound for \(G\), since \(\sqrt{G^2-1}\) has derivative
greater than one. This leaves \(BB\).

### A necessary side of the spin polygon

Release both spin nodes. In the resulting compact polygon the two
opposite unit normals \(P,Q\) are unchanged, since they are pure.
Their common weight \(\beta\) is in the interval for \(B\) above.
Write \(G=\beta^2-1,\ \Delta=G^2-1,\ w=F(P),\ w'=F(Q)\).
In particular \(3.33<G<3.34\) and \(w,w'>.694\). On the Lorentz
three-space of the polygon the functional \(F\) is represented by
a timelike vector of squared norm \(-N\), where
\[
 N=1-\|\operatorname{proj}_{\operatorname{span}(U_+,U_-)}x\|^2
                 >.249 .
\]
Indeed if the squared projection norm is written as
\((X_+^2+X_-^2-2KX_+X_-)/(1-K^2)\), \(K=7/9\), both its partial
derivatives are nonnegative by \(X_\pm\ge KX_\mp\). This region is
convex. Increasing along the segment to \((.8166,.8166)\) therefore
gives the upper bound \(9(.8166)^2/8\).

Let \(B_0\) be the unit spacelike normal orthogonal to \(P,Q\) in
this three-space, with positive time coordinate \(s_0\).
Its spatial direction is \(W=(1,\ldots,1,0)/\sqrt8\) by symmetry.
From the orthogonal decomposition in the basis \(P,Q,B_0\),
\[
 s_0^2=\frac{2(4.5\beta^2-1)}{G-1}-1,\qquad
 F(B_0)^2=\frac{w^2+2Gww'+w'^2}{\Delta}-N .
\]
Since \(s_0>3.85\) and \(x\cdot W\le\sqrt{9/8}\cdot .8166<.8662\),
\(F(B_0)=s_0-\sqrt{1+s_0^2}\,x\cdot W>3.85-3.978\cdot .8662>.400\).

The sides on \(P,Q\) are disjoint. Consider the first intermediate
side after \(P\) on the arc of the polygon boundary avoiding \(p\).
Let \(B\) be the unit projection of its actual wall, and put
\(u=-B\cdot P,\ v=-B\cdot Q\). Then \(0\le u<1,\ v\ge0\).
As \(P,Q\) are pure, each positive projected contact is at least
\(1/2\), even when the intervening wall has other contacts.
We have
\[
 B=\lambda B_0+
       \frac{(u+Gv)P+(Gu+v)Q}{\Delta},\qquad
 \lambda^2=1+\frac{u^2+2Guv+v^2}{\Delta}.
\]
For either projected old spin normal \(n'\), its squared length is
\(9/16\) by the inverse spin Gram, and
\[
 \alpha=-B_0\cdot n'=\sqrt{9/16+\beta^2/\Delta}>0 .
\]
Pair with the old node contacted by \(Q\). If \(\lambda<0\), then
\(-B\cdot n'=\lambda\alpha+(Gu+v)\beta/\Delta<0\), since
\((Gu+v)^2=\Delta(\lambda^2+u^2-1)<\Delta\lambda^2\).
This contradicts acuteness and the nonnegative projection correction.
Thus \(\lambda\ge1\), with no flag assumption.

If either \(u\) or \(v\) is positive, then
\[
 F(B)>.400+\frac{.694}{2(G-1)}>.548 .
\]
The vertex where \(P,B\) meet consequently has squared height
\[
 N+\frac{w^2+2u w F(B)+F(B)^2}{1-u^2}
       >.249+.694^2+.548^2>1 .
\]
This is impossible at the original farthest vertex. Thus the
intermediate normal is exactly \(B_0\).

Finally \(B_0\) cannot be the normalized projection of an actual
wall. The retained diagram is \(A_7\), so at most one retained
contact occurs. Write its index and weight as \(k,\delta\), setting
\(\delta=0\) in the pure case. Then its projected squared length
is \(h=1-\delta^2 k(8-k)/4>0\). Orthogonal projection of
\(\omega_k\) onto the spin span has coefficient \(k/8\) on each
spin. Hence the actual two spin weights must both equal
\[
         \sqrt h\,\alpha-\delta k/8,\qquad
         \alpha^2=9/16+1/(\beta^2-2).
\]
The interval for \(\beta\) gives
\(.9905<\alpha^2<.9909\), strictly between
\(\cos^2(\pi/32)\) and \(\cos^2(\pi/33)\).
For example use \(3.14159<\pi<3.14160\) and
\(x-x^3/6<\sin x<x\) at these two arguments.
This excludes \(\delta=0\). For \(\delta=1/2\), the possible
\(k=1,2,3,5,6,7\) give respectively a value strictly between
\(1/2\) and \(d\), two values in \((0,1/2)\), a negative value,
and two values in \((0,1/2)\). For \(\delta=d\), only \(k=1,7\)
are possible and the values lie in \((0,1/2)\) or are negative.
Higher labels already make \(h<0\). All possibilities fail, proving
(B).

## The removed finite labels also have a bound

Only stem indices \(i\ge5\) remain to consider. Suppose the removed
weight is \(\beta=\cos(\pi/M)\), and put
\[
 H=\omega_1\cdot v/2,\qquad g=\sqrt a\,s-2cH .
\]
Every stem contact contributes its weight to \(H\), and every spin
contributes half its weight. In this finite case \(H<2.14\).
Indeed the left component after deletion is \(A_{i-1}\), whose
minimum inverse diagonal is at least \(8/5\). For \(i<m\) the
other component has minimum inverse diagonal at least \(3/2\).
Thus the contribution from all retained contacts is bounded by
\(\sqrt{5/8+2/3}\) by Cauchy and \(q<1\). For \(i=m\) replace
\(2/3\) by \(1/4+1/4\) from the two isolated spins.

Suppose first \(M\ge10^4\) and \(g\ge.9\).
Project \(p\) off the two actual normals \(c_i,n_i\).
The resulting feasible homogeneous vector is
\[
 p+\frac{s}{1-\beta^2}(c_i+\beta n_i).
\]
Both active products vanish and all others pass by acuteness.
Its unit spatial direction is
\(W=(v-\beta n_i)/\sqrt{s^2+1-\beta^2}\).
Since \(s=(2cH+g)/\sqrt a\), \(H\ge\beta>.95\) and
\(\omega_4\cdot n_i=0\), we have
\[
 s>4.3,\qquad
 U_4\cdot W\le\frac{2\sqrt{2a}H}{2cH+.9}<.773 .
\]
Here \(v\cdot U_4\le2\sqrt2 H\) follows from the old inverse Gram.
For this projection the square root of the loss satisfies
\(\eta=\sqrt{(1-\beta^2)/(s^2+1-\beta^2)}<\pi/(4.3M)\).
By (1), \(x\cdot W\ge\sqrt{(1-\eta)/(1+\eta)}\ge1-\eta\), so
\(\|x-W\|<\sqrt{2\eta}<.013\), contradicting \(X_4>.786\).

It follows that for \(M\ge10^4\) the contact with the anchor must
be one of \(0,1/2,d,c,\sqrt3/2\). For each fixed choice of the
retained data, each such contact determines at most one removed
weight, by strict monotonicity in the contact equation. Equivalently
use the quadratic equality
\[
       a(\|v\|^2-1)=(2cH+g)^2,
\]
whose coefficient of \(\beta^2\) is \(2ia-4c^2>0\).
The finite reduction needs no label recognition for these roots.

For an explicit, loose bound on \(M\), there is at most one retained
label \(L\ge6\) since its cost is at least \(3/4\). Put \(L=1\)
if there is none, and \(N=\operatorname{lcm}(120,2L)\).
All coefficients of the quadratic lie in \(\mathbb Q(\zeta_N)\).
Adjoining \(\beta\) and then \(\zeta_{2M}\), which solves
\(Z^2-2\beta Z+1=0\), increases the degree by at most four.
Thus
\[
 \varphi(\operatorname{lcm}(N,2M))/\varphi(N)\le4 .
\]
Any prime in \(2M\) but absent from \(N\) would be at least seven
and contribute a factor of at least six. Consequently the ratio
equals \(\operatorname{lcm}(N,2M)/N\), so \(M\le2N\le240L\)
in the large-label branch. In the retained-label bound of (A)
one may use \(L<850\). Indeed \(K=2/\sqrt m<.756\) and
\(l>.786\) give \(1-M_m>(.030^2+.036^2)/2\) from the squared
distance of the two unit vectors \((K,\sqrt{1-K^2})\) and
\((l,\sqrt{1-l^2})\). Also \(h_m\ge1-M_m\).

This bounds all native contacts of the actual opposites in the
connected anchored case. It does not exclude that case. In
particular a finite label between two new walls can still have a
large tail, for which the interval formulation remains applicable.

## Original-wall comparisons

For a known cut at \(i\) and a distinct opposite at \(j\), project
the first wall off every old node outside \(\{i,j\}\), writing
\(sp-W\) for the result. Let \(d=\|W\|^2-s^2>0\), \(m=M_j<s^2\).
Equation (3a) gives squared hyperbolic sine \(s^2/d+m/(s^2-m)\).
The spatial direction after multiplying by a positive scalar is
\[
 d\,(V\cdot U_j)U_j+(s^2-m)W .
\]
In the dotted case the two endpoints on the common perpendicular
with the original \(n_i\) are represented by \(zc+u n_i\) with
\(u=\beta z\) and \(u=z^2/(\beta z)\). Their losses are respectively
\(((\beta z)^2-z^2)/s^2\) and \(z^2(1-1/\beta^2)/s^2\).
Each passes all original walls since the two source products are
nonpositive and all other products follow by acuteness.

For two distinct opposites, release their marked axes or all old nodes.
Write their projected normals as \(A=sp-U,B=tp-W\) with Gram
\(\left(\begin{smallmatrix}a&-G\\-G&b\end{smallmatrix}\right)\).
Both squares are positive by their individual cuts. Each projection
adds a nonnegative combination of retained old normals. Put
\[
 \Delta=ab-G^2,\quad u=bs+Gt,\quad v=at+Gs,\quad L=us+vt .
\]
For either sign of \(\Delta\) use
\[
 Z=\max(\Delta,0)p+uA+vB .
\]
Its products with the two actual source walls equal
\(\min(\Delta,0)s,\min(\Delta,0)t\). Every retained product vanishes
and the remaining inequalities hold by acuteness. The vector is
future pointing and has spatial direction \(uU+vW\).
For \(\Delta>0\) its loss is \(\Delta/(\Delta+L)\), and for
\(\Delta<0\) its loss is \(-\Delta/L\). Equality gives an impossible
feasible light ray. An interval straddling zero can use the larger
of the two upper loss bounds. If certainly disjoint, also project
one normal off the other in both orders. For \(GA+aB\) the loss
\(a(G^2-ab)/(Gs+at)^2\) increases with \(G\). The same sign checks
pass all walls. This does not infer incidence from pairwise meetings.

## Integer comparison certificates

Every nonnegative dual direction can first be divided by the sum of
its coefficients. If \(a_i\in[l_i,h_i]\), its normalized coefficient
lies between \(l_i/(l_i+\sum_{j\ne i}h_j)\) and
\(h_i/(h_i+\sum_{j\ne i}l_j)\), with zero lower bound when \(l_i=0\).
Use the lower vector to bound the norm below and the upper vector
for the linear left side, since \(C\ge0\) entrywise and all
\(x\cdot\omega_i>0\). Include \(x\cdot V<s\) and the native upper
comparison (3b). Round each dual coefficient up and each right side
down after positive rescaling. In the standard coordinates
\(\sqrt2\,\omega_i\) is integral on \(D_r\). On an optional singleton
round the remaining scalar up in its signed direction.

For any resulting rows \(x\cdot Y_i\ge b_i\) and nonnegative integers
\(a_i\), let \(W=\sum a_iY_i\), \(L=10^{16}\). The integer test
\[
                  2L\sum a_i b_i-\|W\|^2\ \ge\ L^2
\]
contradicts \(\|x-W/L\|^2\ge0,\ \|x\|^2<1\).
Coordinate updates seek such multipliers. Failure of an update gives
no exclusion. All unresolved continuous boxes are subdivided by
closed bisection or reported as open when a stopping limit is reached.

## Two pure fives in a chain or fork

Here is a proposed exclusion at the full energy threshold, independent
of the interval search above. It uses the
[radius floors and exit bound](compact_terminal_distances.md#leaving-a-coxeter-face-in-a-perpendicular-direction).
In a **connected** \(D_9,D_{10},B_9,B_{10}\) at the original farthest
vertex, suppose that both \(c_1,c_5\) have a single contact of label
five on their respective nodes. The contradiction uses only their
products with the old walls and the opposite at 6. In particular the
dotted weights at 6 need no cutoff.

Use \(n_i=(e_i-e_{i+1})/\sqrt2\) down the stem, ending with
\(e_r\) for \(B_r\) or \((e_{r-1}+e_r)/\sqrt2\) for \(D_r\).
Interiority orders the coordinates \(x_j\) of the original vector
in decreasing order. They are positive except possibly the last
in type \(D\), which we can take nonnegative by interchanging the
spins. Set \(S_i=\sum_{j\le i}x_j\) and write
\[
 \phi=(1+\sqrt5)/2,\quad c=\phi/2,\quad
 k=\sqrt2c,\quad t=\sqrt{\sqrt5-2},\quad T=1/t .
\]
Then \(k^2(1-t^2)=1,\ T=4t+t^3,\ 1-4t^2=t^4\).
The two walls have heights \(h_1=kt,\ h_5=kT\) and spatial
vectors \(c\omega_1,c\omega_5\). In particular the walls are
orthogonal, \(x_1<t<.48587\) and \(S_5<T<2.05818\).

### A bound on the sixth coordinate sum

On any \(H_4\) of actual unit walls \(a,b,d,e\) numbered from
the five, clear \(b,d,e\) from \(a\) by the inverse of \(A_3\).
Writing \(F(Y)=-(p-x)\cdot Y\), we have
\[
 F(a)+\tfrac32 c F(b)+c F(d)+\tfrac12 c F(e)
 \ \le\ \sqrt{.552(1-3c^2/2)}<.088 k .                  \tag{1}
\]
Indeed the norm squared of the cleared vector is \(1-3c^2/2\)
and the squared projection of \(p-x\) on this span is less than
\(1-.448\), using the Coxeter face in dimension five or six.
With \(a,b,d,e=c_5,n_5,n_6,n_7\), this gives
\[
     (3S_4+S_8)/4>T-.088>1.970 .
\]
Write \(a_0=S_4,\ z=S_6,\ d_0=S_8-S_6\). Then
\[
   a_0+z\le 2S_5<4.11636,\qquad 3a_0+z+d_0>7.88 .
\]
Cauchy followed by the tangent bound at \((1.736,.644,.290)\)
on the three sums gives
\[
 \begin{aligned}
 1&>a_0^2/4+(z-a_0)^2/2+d_0^2/2\\
  &\ge .224a_0+.644z+.29d_0-1.002842\\
  &>-.646a_0+.354z+2.2852-1.002842>z-1.378 .
 \end{aligned}
\]
We will use \(z<2.380\), hence \(X_6=z/\sqrt6<.972\).

### The sixth wall

Write its spatial part as
\(v=\beta\omega_6+\delta\omega_j+\epsilon\omega_l\).
The last two terms record the optional contacts to the left
\(1\le j\le5\) and the right \(l>6\). There is at most one per
side by sphericity on deletion of 6. Take missing weights zero.
Put
\[
 B=\frac{v\cdot\omega_6}{12},\quad
 q=\|v-B\omega_6\|^2=q_L+q_R,\quad
 q_L=\delta^2j(6-j)/3,\quad s=\sqrt{12B^2-1+q}.
\]
Here \(s\) is the height of the sixth wall. Thus \(q<1\).
The left weight is simple or double, with a double possible
only at 1 or 5. A positive \(q_R\) is \(3/8\) or at least
\(1/2\). Indeed the right components are \(A_3,D_4,B_3,B_4\)
respectively, with inverse diagonals \(3/2,2,3/2\) for \(A_3\),
\(2,4,2,2\) for \(D_4\), \(2,4,3\) for \(B_3\) and
\(2,4,6,4\) for \(B_4\). The
only right cost strictly below \(1/2\) is a simple at a spin
of \(D_9\), when a contact is present. Cost \(1/2\) occurs
only at a simple contact on 7 or on a spin of \(D_{10}\).

Let \(\eta=\sqrt{1-q}/(\sqrt{12}B)\), the reciprocal hyperbolic
cosine to the sixth neighbour. Since \(X_6\ge
\sqrt{(1-\eta)/(1+\eta)}\), we have
\[
                   \eta>.0283.                            \tag{2}
\]
The negative wall products with the two fives are
\[
 g_5=h_5s-10cB-v_0,\qquad g_1=h_1s-2cB-2c(1-j/6)\delta,
 \qquad v_0=cj\delta/3.
\]
These identities follow by taking the scalar products with
\(\omega_5,\omega_1\), using \(C_{ij}=2\min(i,j)\) on the stem.
They hold for every right contact, including the short root
of \(B_9\) or \(B_{10}\).

First, \(g_5=0\). In fact \(h_5\sqrt{12}-10c<.0672\).
If \(g_5>0\), then \(B>(.5+v_0)/.0672>7.44\). This violates
(2) for \(q\ge1/2\). A left contact would give \(B>9.4\)
and \(q\ge5/12\), also impossible. If \(g_5\ge1/\sqrt2\)
then \(B>10.5\), again impossible by (2). Thus \(g_5=1/2\),
\(q\le3/8\) and there is no left contact. The walls
\(n_5,c_5,c_6\) form \(H_3\), so clearing the first two gives
\[
              F(c_6)\le\sqrt{.552(1-1/(4(1-c^2)))}<.391
\]
using the radius bound at dimension six or seven. But
\(\eta<.039\), so \(X_6>.96\), leaving norm below \(.28\)
orthogonal to this direction. Hence
\[
 F(c_6)\ge s-\sqrt2 Bz-.28\sqrt q
 >.098(7.44)-.04-.28\sqrt{3/8}>.51 ,
\]
where \(\sqrt{12}B-s<1/(\sqrt{12}B)<.04\).

Now \(g_5=0\) gives
\[
 \begin{aligned}
 (20c^2-12)B^2-20cv_0B-v_0^2-h_5^2(1-q)&=0,\\
             g_1&=(10-6\phi)B-(\phi-j/3)\delta .
 \end{aligned}                                            \tag{3}
\]
The quadratic has a unique positive root. Without a left contact,
\(g_1=(10-6\phi)h_5\sqrt{(1-q)/(20c^2-12)}\).
The coefficient of \(\sqrt{1-q}\) lies in \((.657,.660)\).
Thus for \(q=0,3/8\) the product lies strictly between \(1/2\)
and \(1/\sqrt2\), and for \(q\ge1/2\) it lies strictly between
zero and \(1/2\).

With a left contact (3) gives \(B>4j\delta\). For \(j=3,4,5\)
use \(q\ge3/4,2/3,5/12\), respectively, to contradict (2).
For \(j=1,\delta=1/2\) and \(q_R=0\) or \(3/8\), the root is
in \((2.4,3.1)\) by endpoint substitution, giving \(0<g_1<1/2\).
All remaining choices satisfy
\[
 1-q=(2j\delta)^2/12,\qquad
 B=2j\delta(\phi+7/12),\quad g_1=(j-1)\delta\phi,\qquad
 \eta=1/(12\phi+7).                                     \tag{4}
\]
Indeed the only choices left are a simple at 2 with no right
contact, a double at 1 with no right contact, or a simple
at 1 and \(q_R=1/2\). Substitute in (3) for the identities.
In particular \(.962<X_6<.972\).

For a simple at 2 we have \(B>4.40\), \(q=2/3\), \(g_1=c\).
Apply (1) to \(c_1,c_6,n_2,n_3\) to get \(F(c_6)<.084\).
On the other hand \(z>2.35\) and
\[
 F(c_6)=s-\sqrt2 Bz-(S_2-z/3)/\sqrt2
 > .098(4.40)-.022-(.972-2.35/3)/\sqrt2>.27 ,
\]
since \(\sqrt{12}B-s=(1-q)/(\sqrt{12}B+s)<.022\).

### A double at 1

At the sixth neighbour \(q_6\) the old diagram becomes
\(B_6\) on \(n_5,\ldots,n_1,c_6\), and a perpendicular
component \(D\) on the original right. We have
\[
 H=F(q_6)=\frac{1-\sqrt{1-\eta^2}X_6}{\eta}>.75,\qquad
 \|x_D\|\le\sqrt{1-X_6^2}<.274 .
\]
Here \(x_D\) is the projection of the original vector. Every
feasible displacement \((q_6-\rho U)/\sqrt{1-\rho^2}\)
with \(U\) unit in \(D\) satisfies
\[
             H\le\sqrt{1-\rho^2}+\rho\|x_D\|.
\]
If a bond of \(D\) has distinct opposites at \(q_6\), the
[two-direction construction](compact_projection.md#releasing-two-directions)
gives such a point with \(\rho\ge\sqrt{2K/(1+K)}\) and
\(K\ge1/\sqrt3\) in all four types. Its feasibility uses only
acuteness and compactness at \(q_6\). At \(X_6=.972\) the left side
is above \(.75\) while the right is below
\(.518+.856\sqrt{1-.972^2}<.72\), by monotonicity in \(\rho\).
As \(X_6\) decreases to \(.962\), the left side increases at
rate above 26 while this upper bound increases at rate below 4.
Thus all axes of \(D\) have a common opposite \(d\).

At \(q_6\), \(c_5\) has just its label five on \(n_5\) and
height \(h_1\), by the \(B_6\) inverse Gram. If \(d\) contacts
this \(B_6\), the only possible spherical extension is a simple
bond at \(n_5\), of cost \(1/2\). Then the height \(s_d\) of \(d\)
at \(q_6\) satisfies \(h_1 s_d\ge c\) by acuteness with \(c_5\).
Every tangent of \(d\) on \(D\) is therefore at least
\(s_d/\sqrt{s_d^2+1/2}>.899\). The last height comparison
would give \(H<.44+.274\), impossible.

Thus \(h_1s_d\) is a positive contact. A wall closing every
axis has at most two contacts on \(D\), and two can occur only
at the ends of a path. Indeed the path between contacted nodes
must contain every deleted node to avoid a cycle. In \(A_3\)
the weights are at most \(c\) by the \(A_2\) diagonal test,
and for two end contacts one is simple by deleting the centre.
This gives \(s_d^2\le3(c^2+1/4)/2+c/2-1<.762\), including
the smaller single-contact bounds. In \(D_4\) a leaf weight
is at most \(c\) and a central weight is simple, giving
\(s_d^2\le1/2\). All these cases have \(h_1s_d<1/2\).
In \(B_3\) a single contact has \(s_d^2\le2c^2-1\), and
two contacts have weights \(u,1/2\) from the simple end,
with \(u=1/2,1/\sqrt2,c\). Then
\[
                      s_d^2=2u^2+\sqrt2 u-1/4 .
\]
The products \(h_1s_d\) lie in \((.54,.55),(.73,.74),(.82,.83)\),
respectively. All three intervals miss the contact spectrum.

In \(B_4\), deleting the first node excludes any contact at
three and permits only a simple at four. Deleting the last
excludes any heavy contact at two and leaves at most label
five at one. Thus for one contact \(s_d^2\le2c^2-1\).
For two end contacts, deleting two retains cost \(1/2\)
at the right and forces a simple on the left. This gives
\(s_d^2=1/2+1/\sqrt2\), so \(.60<h_1s_d<.62\), again
impossible.

### Two simple contacts

Let \(l=7\) or one of the two spins in \(D_{10}\). Now
\(s^2=26\phi+16\). The four walls \(c_1,n_1,c_6,n_l\)
form \(H_4\). Applying (1) in this order gives
\[
 (\phi+1/2)S_6+\tfrac34 S_2+\tfrac14(x_7+x_8)
 >t+s/\sqrt2-.088>5.786 .                               \tag{5}
\]
For a stem contact use \(\beta=\phi\), and for a spin
\(\beta=\phi+1/4\). In the latter case the signed \(x_{10}\)
and the \(x_9\) terms cancel between \(F(c_6)\) and \(F(n_l)\).

There is one more useful linear row. The two \(H_4\)'s on
\(c_1,n_1,n_2,n_3\) and \(c_5,n_5,n_6,n_7\) are perpendicular.
Call their common face \(M\). The perpendicular projection of
\(p\) onto its Lorentz space, normalized, is
\[
 q_0=\frac{p-t\sum_{i=1}^4e_i-t^3\sum_{i=5}^8e_i}{t^4}.
\]
This follows from the two five contacts and
\(1-4t^2-4t^6=t^8\). Project the old wall \(n_8\) off
these two systems as well. Its projection is
\((q_0/t-e_9)/\sqrt2\), so its normalization is
\(Y=k(q_0-te_9)\). This point belongs to \(M\). Indeed the
projection adds a nonnegative combination of the eight
defining normals, so all other walls pass by acuteness.
The product with \(n_8\) is negative because the projection
has negative square.

At every vertex of \(M\) all the other incident walls are
perpendicular to each \(H_4\), by maximality of the spherical
type. The exit direction at \(c_1\) is therefore the same unit
dual at every such vertex,
\[
                 U=\frac{2t p-U_4}{t^2},\qquad
                 F(U)=\frac{2t-S_4/2}{t^2}<1 .
\]
One can see the sign and formula by following the edge back
from the fourth neighbour of \(p\). The inequality uses
\(X_4\ge J(2t)\). The [exit bound](compact_terminal_distances.md#leaving-a-coxeter-face-in-a-perpendicular-direction)
gives tangent at least
\(\tau=\sqrt{\phi/(\phi+5/8)}\) along this direction.
Consequently the value of \(F\) at each vertex of \(M\) is
at most \(\sqrt{1-\tau^2}+\tau F(U)\) by the comparison at
the exit endpoint and monotonicity in the tangent. The same
bound applies to \(Y\) by convexity on the compact face.
Substitution yields
\[
      S_4+.2882(S_8-S_4)+.0681 x_9>2.018 .                \tag{6}
\]
Explicitly set \(D_0=k/t^3-\tau/(2t^2)\). The two coefficients
before rounding up are \(k/(tD_0),kt/D_0\), and the lower
bound is
\((k/t^4-\sqrt{1-\tau^2}-2\tau/t)/D_0\). These comparisons
can be checked by squaring, using
\(1.61803398<\phi<1.61803400\) and \(.4858682<t<.4858684\).

Add .34 times (5), .74 times (6), and subtract .33 times
\(S_4+S_6<4.11636\) and .07 times \(S_2<.97174\).
The result has right side greater than \(2.034\).
After rounding up as needed, the five respective
coefficients on \(S_2,S_4-S_2,S_6-S_4,S_8-S_6,x_9\) are
\[
              .985134,\quad .800134,\quad .603402,
                       \quad .298268,\quad .050394 .
\]
The squared Euclidean norm of this row is below \(4.131\),
where each of the first four entries occurs twice. Since
\(2.034^2>4.131\), Cauchy contradicts \(\|x\|<1\).

## Radius bounds in dimensions five and six

Let \(P\) be any compact hyperbolic Coxeter polytope of dimension
\(k=5,6\), with no flag condition. For any centre let \(R\) be the
maximum distance to \(P\). We obtain
\[
 \tanh^2 R\ge b_k,\qquad
 b_5=L\left(\frac{\phi}{\phi+5/8}+\frac1{1+4\phi}\right)
        \in(.4487,.449),\qquad b_6=.597 ,
 \qquad
 L(f)=\frac{1-\sqrt{1-f}}{1+\sqrt{1-f}},
 \quad \phi=\frac{1+\sqrt5}{2}.
\]
The first constant is sharp. We make no optimality assertion for
the second. Both apply to a Coxeter face of the indicated dimension
with its intrinsic radius. The proof does not assume that a general
face is Coxeter.

It suffices to consider strict interior centres. Nearest-point
projection onto the polytope cannot increase any distance to it,
and interior points approximate a boundary centre. At a farthest
vertex use [the original vector and axes](compact_projection.md#one-point-one-energy-budget),
writing \(E=|x|^2=\tanh^2 R\), \(X_i=x\cdot U_i\),
\(f_i=t_i^2\), \(h(c)=s^2\) for the wall \(c=sp-v\). Thus
\(X_i\ge\sqrt{L(f_i)}\) and \(s^2=(1-q_i)f_i/(1-f_i)\).
Every comparison below uses this one \(x\).

### Small-rank inputs

We use only the following local results from the larger-dimensional
calculations. The [component estimates](compact_projection.md#component-estimates-in-dimensions-nine-and-ten)
allow outside components of total rank **at most** \(10-r\) for an
old component of rank \(r\), including total rank zero. The
[wall comparisons](compact_wall_prices.md) used below likewise
allow every outside cost coming from at most \(10-r\) old nodes.
They clear the outside normals before making the comparisons.
No exclusion of rank partitions in dimension nine or ten is used.

* The [individual bounds](../../results/compact_component_profiles_20261222.json)
  in ranks three, four and five are \(.298,.309,.448\), with
  \(.492\) for \(B_4,F_4\), \(.633\) for \(B_6\) and \(.618\)
  for \(E_6\). The [pair inequalities](compact_projection.md#a-nonsingleton-costs-more-in-a-pair)
  give \(p_0=2-\sqrt3\) on two singletons and
  \(g_0=\sqrt3-\sqrt2\) on any other pair.
* A [low dihedral](compact_projection.md#rank-two-below-p_0)
  has energy below \(p_0\) and a common opposite. We denote a
  single contact of label \(m\) on old label \(k\) by \((k,m)\).
  Put \(B=\cos^2(\pi/7)\in(.81174,.81175)\) and
  \(\tau=(B-3/4)/(B/4)\in(.304,.305)\). For \((3,7),(7,3)\)
  with zero outside cost the larger squared tangent is \(\tau\).
  All other low data have larger squared tangent above .47.
  Thus rank two costs at least .09 and below .157 only these two
  pure data occur. Their squared heights are
  \(h_{37}=4(B-3/4)/3\) and \(h_{73}=(B-3/4)/(1-B)\).
  When a dihedral has only pure opposites, its largest squared
  tangent is at least \(\tau\) even without a price cutoff.
  Indeed distinct opposites give \(t_1t_2\ge1/2\), and for a pure
  common wall the list for \(\max f_i<2/3\) follows just from
  the tangent test in the cited proof.
* Below .414 in rank three there is a
  [pure selected wall](compact_projection.md#a-shared-wall-in-each-of-two-components).
  The [list of its heights](../../results/compact_light1_20261223.json)
  gives \(h<.479\) or \(.809<h<.964\). For \(A_4,D_4\)
  below .452 the [pure shared wall test](../../results/compact_puretie3_20261223.json)
  and [selection](compact_terminal_distances.md#three-components-with-a-rank-four)
  give the following rounded bounds, using the
  [rank-four rows](../../results/compact_rankfour3_20261223.json).
  Here the two contacts in the last \(A_4\) row occur at an
  end and its neighbour in the stated order.

  | Type | Contact labels | Squared height | Energy at least |
  |---|---|---|---|
  | \(A_4\) | 5 | \((.0472,.0473)\) | .309 |
  | \(A_4\) | 7 or 8 singly | \((.298,.366)\) | .388 |
  | \(A_4\) | 9 | \((.412,.413)\) | .421 |
  | \(A_4\) | 4 and 3 | \((1.248,1.249)\) | .440 |
  | \(D_4\) | 6 or 7 singly | \([.5,.624)\) | .430 |

* In ranks five and six a [short wall](compact_terminal_distances.md#a-short-wall-in-ranks-five-and-six)
  has \(s^2<1/5\) and must be pure with just a label five at
  an end of \(A_r\). Without a short wall the bounds are
  [.586 in rank five](../../results/compact_shortwall5_20261223.json)
  and [.61 in rank six](../../results/compact_shortwall3_20261223.json),
  using the individual bounds above for \(B_6,E_6\).

We also need the \(H_4\) case up to energy .507. Number from
the five end. Every bond has \(K>.9\), so (2) of the projection
notes forces a common opposite. This must have a simple contact
at node four and no other native contact. In fact the first three
inverse diagonals exceed 37.5. Any such contact would give
\(1+s^2>37.5/4\) and \(f_i\ge s^2/(1+s^2)>T(.507)\).
At node four the diagonal is \(4(1+\phi)\). A double or heavier
contact gives \(s^2\ge2(1+\phi)-1\) and retained cost at least
\(3/4\) on deletion of node one, again too large. With outside
cost \(Q\) the simple contact gives
\[
       s^2=\phi+Q,\qquad f_1=\frac{\phi+Q}{\phi+5/8}.
\]
The other components' opposites cannot contact the old \(H_4\)
since it has no connected spherical extension. For \(Q=0\), if
any squared tangent in another component exceeds \(1-f_1\),
the [next corner on the first side](compact_terminal_distances.md#the-first-corner-beyond-a-pure-h_4-edge)
gives \(E\ge3.7/5.7\). Equality of the tangent sum to one gives
a feasible ideal point by (3) of the projection notes. Thus below
.597 all those squared tangents are less than \(1-f_1<.279\).

### Dimension five

Suppose \(E<b_5\). With three or more components, the splits
\(1+1+3,\ 1+2+2,\ 1+1+1+2,\ 1+1+1+1+1\) cost at least
\(p_0+.298,\ 3g_0/2,\ p_0+g_0,\ 5p_0/2\), respectively.
For \(2+3\) the dihedral costs less than .151 and rank three
less than .359. The two pure selections have negative product
of magnitude \(\sqrt{h_Dh_3}\). The height ranges above put
\(h_Dh_3\) in \((0,1/4)\) or \((1/4,1/2)\), both forbidden.

For \(1+4\) the singleton energy \(v\) is below .14.
Its [outside cost bound](compact_distance_marginals.md#pair-rows)
\(Q<v(3+v)/(1+v)^2<2/5\) forces a pure opposite, of squared
height \(a\le H(v)=4v/(1-v)^2\). In \(A_4,D_4\) below .414
the selected height is below .0473, or the energy is at least
.388 with height below .413. In either range \(a h_4<1/4\),
using \(v<.061\) in the second. At energy at least .414 one has
\(v<.035\). The [reciprocal inequality](compact_distance_paths.md#a-reciprocal-lower-bound)
gives \(X_i\ge z=\sqrt{1+3T(v)}-\sqrt{3T(v)}\) on every axis.
Summing on the two ends of \(A_4\) or three leaves of \(D_4\)
gives energy at least \(3z^2/2>.449\) by Cauchy.

In \(H_4\) a mixed opposite has \(Q\ge1/4\), forcing energy
at least .419 by \(f_1\). The shadow gives the singleton
squared tangent at least \(Q/(\phi+Q)>.133\), so \(v>.035\).
For a pure opposite \(a\phi\ge1/4\), and the two unlinked
directions give \(E\ge L(f_1+a/(1+a))\ge b_5\) by (3).

The connected case requires a short wall, at node one of \(A_5\).
Write \(w=\cos^2(\pi/5)=(3+\sqrt5)/8\). Its squared height
is \(h=5w/3-1\). It closes the first four directions since
\(h/(v\cdot U_i)^2<1\) exactly there. In the plane of \(U_4,U_5\)
the projection of its spatial part is parallel to \(U_4\),
with \(f_4=6h/w\) and \(K_{45}^2=2/5\).
The [single-wall projection](compact_projection.md#a-single-wall-and-a-point-on-a-neighbouring-edge)
therefore gives a feasible point of squared hyperbolic cosine
\[
 C^2=1+\frac{f_4}{1-f_4}+\frac{2/5}{f_4-2/5},
 \qquad
 1-C^{-2}=\frac{\phi}{\phi+5/8}+\frac1{1+4\phi}.
\]
The last equality follows from \(\phi^2=\phi+1\).
This finishes dimension five.

**Sharpness in dimension five.** Take the old normals of
\(H_4+A_1\) at \(p\) and add just the two unit normals
\[
 \sqrt\phi\,p-\omega_4/2,\qquad
 \sqrt a\,p-\sqrt{1+a}\,U_5,\qquad a=1/(4\phi).
\]
They have product \(-1/2\). The new contacts to old normals
are the simple bond at four and a dotted bond at five.
In Klein coordinates the intersection of the half-spaces
is given by \(y=\sum_{i=1}^5 b_i U_i\) with
\[
      b_i\ge0,\qquad \sum_{i=1}^4 b_i/t_i\le1,
      \qquad b_5\le t_5 .
\]
Here \(b_i\) are local coordinates. This is a simplex times an
interval, with simplex vertices
\(0,t_iU_i\) for \(1\le i\le4\) and interval endpoints
\(0,t_5U_5\), \(t_5^2=a/(1+a)\).
All vertices have squared norm at most
\(r=f_1+t_5^2<1\). Their convex hull lies strictly inside
the Klein ball. Each inequality defines a facet, and only
the two interval facets are disjoint. Thus this is a compact
Coxeter polytope of finite volume.
For \(y_*=t_1U_1+t_5U_5\) every vertex displacement \(y\)
satisfies \(y_*\cdot y=|y|^2\), since
\(U_1\cdot U_i=t_i/t_1\) by the inverse of the chain.
The midpoint of the diagonal from \(p\) to \(y_*\) has
Klein displacement \(x=y_* /(1+\sqrt{1-r})\), and
\[
 x\cdot y=\frac{|y|^2}{1+\sqrt{1-r}}
       \ge \frac{|y|^2}{1+\sqrt{1-|y|^2}} .
\]
This is (1) at every vertex. Its radius has squared hyperbolic
tangent \(L(r)=b_5\). This boundary centre can be approached
from the interior.

### Dimension six

Suppose \(E<.597\). Five or more components cost at least
\(5p_0/2\). For \(1+1+1+3\) use \(3p_0/2+.298\), for
\(1+1+2+2\) use \(2g_0\), and for \(1+2+3\) use
\(g_0+.298\). In \(2+2+2\) two low components are impossible.
The [two-low test](compact_projection.md#two-low-rank-two-components)
requires an outside cost \(1/4\) for each, hence an old
singleton. Thus \(2p_0+.09\) suffices.

For \(1+1+4\) the four costs less than .330. Each singleton
costs less than .149 by the [.448 pair bound](compact_distance_marginals.md#pair-rows)
on the other singleton and the four. Here there is exactly
one other component in each use of that bound. Neither singleton
can contact the four by the outside cost inequality. In \(A_4\)
the product of the pure selection of height squared below .0473
with either singleton is impossible since \(.0473 H(.149)<1/4\).
In \(H_4\) the selection is pure and both singleton squared
tangents are below .279. Thus their squared heights are below
\(.279/.721\). Neither singleton can contact the other since
the shadow would require \(1/4\le(.279/.721)\cdot.279\).
Their product is then strictly between \(-1/2\) and zero.

Two threes would each cost below .299, but the
[low selections](../../results/compact_light1_20261223.json)
each cost at least .2985481.
In \(1+5\) the singleton costs less than .149. Its outside
cost bound excludes a contact to the five, where the least
cost is \(5/12\). A short wall on the five is impossible
since \(.123H(.149)<1/4\). Otherwise the five costs at
least .586, giving singleton energy \(v<.011\). The reciprocal
inequality gives \(X_i\ge z(v)>.70\) on every axis of the
five. Take the ends of the two chain types, or the long end
and one spin in \(D_5\). Their correlation is at most \(1/2\),
so the five alone costs more than \(2(.70)^2/1.5>.597\).

**The connected case.** A short wall at one end of \(A_6\)
is necessary. Put \(c=\cos(\pi/5)\), \(h=12c^2/7-1\).
Again it closes exactly directions one through four by the
chain inverse. Here \(f_4=14h/(3c^2)\), giving \(X_4>.684\).
As \(K_{46}=\sqrt2/3\), even \(E<.61\) gives
\[
 X_6<\sqrt{2\cdot.61(1+\sqrt2/3)}-.684<.657 .
\]
The opposite at six has weight \(\beta\) at six and at most
one other weight \(\delta\), at \(j\) on the retained \(A_5\).
Allow \(\delta=0\). Otherwise \(\delta=1/2\), or
\(\delta=1/\sqrt2\) at an end, by the retained cost below.
With \(D=12/7,\ A=\beta+j\delta/6,\ q=j(6-j)\delta^2/3\),
the squared height is \(DA^2-1+q\). Thus
\[
 A\le\frac{1+X_6^2}{(1-X_6^2)\sqrt D}\sqrt{1-q}
   <1.94\sqrt{1-q}.
\]
Its negative product with the short wall is
\[
 \sqrt h\sqrt{DA^2-1+q}-2cA/7-c(6-j)\delta/3
 <.227A-c(6-j)\delta/3<1/2.
\]
It must vanish. For \(j\le4\) and \(\delta>0\), or \(j=5\)
and \(\delta=1/\sqrt2\), the lower bound
\(A>c(6-j)\delta/(3\cdot.227)\) exceeds the upper bound.
For \(\delta=0\) the equation gives
\(\beta^2=h/(Dh-4c^2/49)\in(.78,.79)\), between labels six
and seven. For \(j=5,\delta=1/2\) the positive root of
\[
      (Dh-4c^2/49)A^2-(4c/7)(c/6)A-c^2/36-7h/12=0
\]
is between .95 and 1.01 by substitution. Thus
\(\beta=A-5/12\) is between labels three and four.

### A dihedral and a rank-four component in dimension six

Write \(v=e_2\), so \(.09\le v<.288\) and \(e_4<.507\).
If the four is \(H_4\) the dihedral opposites are pure.
For a pure \(H_4\) wall the largest dihedral squared tangent
is at least \(\tau>.279\), excluded by the first corner.
For a mixed wall the formula for \(f_1\) leaves only the
outside cost \(Q=1/3\) at an \(A_2\) node. Now
\(e_4\ge L((\phi+1/3)/(\phi+5/8))>.46\).
So the dihedral is \((3,7)\). The absolute product of the two
walls is at most \(\sqrt{h_{37}(\phi+1/3)}<1/2\).
Orthogonality would give \(\phi+1/3=Q/f_j\) at the contacted
node, impossible for \(f_j=\tau,\tau/4\).

For \(A_4\) with the pure terminal five at one, the four squared
tangents are \(h C_{ii}/(c C_{1i})^2\) with \(h=8c^2/5-1\).
The first three are below .271 and the fourth lies in
\((.721,.722)\). Any dihedral opposite of squared height \(a\)
has \(a\le H(.288)(1-Q)\), with \(Q\) its cost on the four.
It must contact the four since \(h H(.288)<1/4\).
The shadow \(Q\le a f_j\) permits only a simple contact at
four. Indeed \(Q\ge.4\) and \(H(.288)<2.28\), and a double
or heavier at four costs at least .8. The product gives
\[
           0\le\sqrt{ha}-c/5<1/2 ,
\]
so \(a=c^2/(25h)\). The native squared norm
\(1+a-.4\in(1.154,1.155)\) is impossible on a dihedral.
Two positive contacts give norm squared one for the simple
triangle or at least 1.47 otherwise. For one contact its
squared weight must be \((1+a-.4)\sin^2(\pi/k)\).
For \(k=3,4,5,6\) it lies respectively between labels
eight and nine, four and five, three and four, three and four.
For \(k\ge7\) it is below \(1/4\).

Suppose next \(e_4<.452\). The remaining selections in the
table have \(e_4\ge.388\), whence \(v<.209\). The low dihedral
is pure since an outside cost on rank four is at least .4.
From the low list its height squared is below .33, in
\((.44,.48)\) or equal to \(1/\sqrt2\).
Indeed the rows on \(\{3,9\}\) cost more
than .22. The selected height squared between .298 and .413
therefore gives a product squared below \(1/4\) or strictly
between \(1/4\) and \(1/2\). In the latter comparison use
the three heights \(8\cos^2(\pi/m)/5-1\) for \(m=7,8,9\),
with the first below .30 and the last two above .36.
For \(D_4\) the squared heights are \(1/2\) and
\(2B-1\in(.623,.624)\). Multiplying by the three dihedral
ranges above never gives \(1/4\) or reaches \(1/2\).
For the two-contact \(A_4\) we have \(v<.157\), leaving
just \(h_{37},h_{73}\). Their products with a squared
height in \((1.248,1.249)\) are below \(1/4\) or strictly
between \(1/4\) and \(1/2\). This excludes all these selections.

**The four at energy at least .452.** Now \(v<.145\), so the
dihedral has the pure common wall of height squared \(h_{37}\)
or \(h_{73}\). For each opposite \(d=sp-w\) on the four
we claim that at least one of the following holds.

1. Its squared native norm equals
   \(N=1+(1-B)/(4B-3)\in(1.761,1.764)\).
2. The corresponding \(X_i\) exceeds the bound in the second
   row of the following table.

   | \(v\) below | .145 | .130 | .110 | .094 |
   |---|---|---|---|---|
   | \(X_i\) above | .624 | .638 | .656 | .660 |

First suppose it does not contact the dihedral. The product on
\((7,3)\) gives \(s^2=1/(4h_{73})=N-1\) or
\(s^2\ge1/(2h_{73})\). On \((3,7)\) it gives
\(s^2\ge1/(4h_{37})\). Except at \(N\) these imply
\(f=f_i\ge s^2/(1+s^2)>.603\).
Use the dihedral direction with squared tangent \(\tau\).
If \(f+\tau<1\) the intersection in (3) gives
\[
 X_i\ge\frac{1-\sqrt{1-f-\tau}-\sqrt{\tau v}}{\sqrt f}
 \ \ge\ \frac{1-\sqrt{.696-f}-\sqrt{.305v}}{\sqrt f}.
\]
The last expression increases with \(f\) in this range, and
at .603 gives the claimed bounds. If \(f+\tau>1\) put \(y=1-f\).
The displacement \(\sqrt f U_i+yU_j/\sqrt\tau\) is feasible.
In homogeneous coordinates it is the convex combination of
\(p-U_i/\sqrt f,\ p-U_j/\sqrt\tau\) with weights \(f,y\).
These vectors are positive multiples of the two normals after
clearing all other old normals. The released old products
are nonpositive by the dual cone, the first opposite product
vanishes and the second is negative since \(y<\tau\).
All remaining walls pass by acuteness. Hence
\[
 \sqrt{1-y}\,X_i\ge1-\sqrt{y(1-y/\tau)}-y\sqrt{v/\tau}.
\]
This gives \(X_i>.66\). Indeed \(\sqrt{v/\tau}<.691\),
\(.66\sqrt{1-y}\le.66-.33y\), and
\[
 \sqrt{y(1-y/\tau)}+.361y
 \le\frac{.361\tau+\sqrt{\tau+(.361\tau)^2}}2<.337 .
\]
The case of equality \(f+\tau=1\) is impossible by compactness.

A contact to \((7,3)\) costs more than one. For \((3,7)\)
a label at least five gives \(Q\ge4\cos^2(\pi/5)/3\), so
\(s^2\ge Q/\tau>H(.507)(1-Q)\), impossible.
This leaves \(Q=1/3,2/3\).
For a contact at \(j\) the exact negative product is
\(\sqrt{h_{37}}(s-\sqrt{Q/f_j})\). It is below \(1/2\)
since \(s^2\le H(.507)(1-Q)\) and \(f_j\le\tau\).
Hence \(s^2=Q/f_j\). For \(Q=1/3,\ f_j=\tau\) this gives
native norm squared \(1+s^2-Q=N\). Otherwise
\(f_i\ge s^2/(1+s^2-Q)>.867\), so \(X_i>.68\).

It remains to check which native weights can give \(N\).
A single contact uses inverse diagonal \(1.6,2.4\) on \(A_4\),
\(2,4\) on \(D_4\), \(2,4,6\) on \(B_4\), or \(4,12\) on
\(F_4\). Dividing \(N\) by each leaves only a dotted contact
at an \(A_4\) leaf. In particular \(N/2\) lies between the
squared cosines for eight and nine. A dotted contact can
close only its own direction. Two contacts on \(B_4,F_4\)
already cost more than \(N\) by the inverse matrices.
On \(A_4,D_4\) some weight must be at least \(1/\sqrt2\)
by the [native norm test](compact_projection.md#discarding-all-other-components-at-once).
On \(D_4\) the resulting pair costs at least \(3/2+1/\sqrt2\).
On \(A_4\) a pair containing that weight away from the two-end
configuration costs at least \(.8+.6+.8/\sqrt2\). For the
two ends alone a simple and a double give less than 1.49,
while a simple and a five give \(1.6(1/4+c^2)+.4c>1.77\)
and two doubles give 2. Any third contact includes a pair
away from the two-end configuration.

Thus the second alternative applies on both middle axes of
\(A_4\), on any two \(D_4\) leaves and on the ends of
\(B_4,F_4\). The respective correlations are \(2/3,1/2,1/2\)
and \(1/\sqrt2\). For \(v\ge.11\) the four costs less than
.487, excluding \(B_4,F_4\) already. Thus for the successive
intervals \([.130,.145),[.110,.130),[.094,.110),[.090,.094)\)
the correlation is at most \(2/3,2/3,1/\sqrt2,1/\sqrt2\).
With the respective bounds \(a\) from the table Cauchy gives
\(e_4\ge2a^2/(1+K)\), exceeding \(.467,.487,.503,.507\),
respectively. Each contradicts \(e_4<.597-v\).
This finishes the radius bound in dimension six.

## Radius comparisons in dimensions seven and eight

For any compact hyperbolic Coxeter polytope of dimension seven
or eight, with any centre as above, we obtain the radius estimates
\[
      \tanh^2 R\ge b_k,\qquad b_7=.70,\qquad b_8=.75 .
\]
We make no optimality assertion. The only cases requiring the
joint comparisons at the end of the proof are \(1+6,2+5\) and
\(1+7,2+6\). No part of the reduction uses a radius estimate
on a face of dimension seven or eight.

### The first corner with an \(H_4\) component

Here are details of the
[corner calculation](compact_terminal_distances.md#the-first-corner-beyond-a-pure-h_4-edge)
at the two new caps. Assume the \(H_4\) has the pure selection
at node four and release its first direction \(U\) and a
direction \(V\) in a second component. Assume that their squared
tangents sum to more than one. Put
\[
 H=\sqrt\phi,\quad u=5/8,\quad Y=\sqrt{\phi+u},\quad
 t=H/Y,\quad R_0=\sqrt{16+24\phi}.
\]
Here \(R_0^2\) is the first inverse diagonal of \(H_4\).
Following the side \(Hp-YU\) gives a new corner whose other
wall projects to \(sp-XU-ZV\). Let \(w_A,w_B\) be its retained
costs on \(H_4\) and the other component. In this calculation
there are just two components. Let \(k\) be the negative product
of the two projected walls. As in the cited argument \(X,Z>0\),
and the hyperbolic cosine \(C\) of the distance to the corner satisfies
\[
 s=X/t+k/H,\qquad Z^2=1-w_A-w_B+s^2-X^2,\qquad
 C^2=1+\phi/u+\frac{(s+Hk/u)^2}{1-w_A-w_B-k^2/u}.
\]
The denominator is positive. At the two caps \(C<17/3,7\)
respectively by (1). A direct contact of weight \(\beta\) at
the released \(H_4\) node contributes \(R_0\beta\) to \(X\).
Number the retained \(A_3\) from the released end. A simple
contact at its position \(j\) contributes
\[
          (4-j)Y,\qquad j(4-j)/8,\qquad j/8
\]
to \(X,w_A,k\), respectively. These follow from the inverse of
\(A_3\) and \(R_0\cos(\pi/5)=4Y\). A heavier contact scales the
first and third entries by twice its weight and the second by
the square of this factor. There is at most one retained contact.
The rest of \(k\) is the actual negative product with the
selected wall, zero or at least \(1/2\).

The following short list suffices for \(C<7\).

* With a direct contact there is no retained one on \(H_4\).
  Otherwise \(X\ge R_0/2+Y,\ w_A\ge3/8\) already give \(C>7\).
  A direct weight at least \(\cos(\pi/5)\) gives \(s>7\).
  A positive \(k\) gives \(s>4.35+.5/H\) and denominator at
  most .6, again impossible. Hence \(k=w_A=0\). For a simple
  contact put \(a=9/4+5\phi/2\). Then
  \[
    X=R_0/2,\quad s^2=21/4+17\phi/2,\quad
    Z^2=a-w_B,\quad w_B<.582 .
  \]
  For a double contact \(X,s\) are multiplied by \(\sqrt2\),
  \(Z^2=2a-1-w_B\) and \(w_B<.17\). For \(C<17/3\) only the
  simple contact remains, with \(w_B<.335\).
* Without a direct contact, \(j=1\) is impossible since even
  the simple contact gives \(C>7\). A double at two or three
  fails the denominator test, as does an extra positive product
  with the selected wall. For simple contacts at two and three
  the respective data are
  \[
  \begin{array}{c|cccc}
    j&X&k&s^2&1-w_A-k^2/u\\ \hline
    2&2Y&1/4&(15+25\phi)/4&2/5\\
    3&Y&3/8&\phi^3&2/5
  \end{array}
  \]
  A further \(w_B\ge1/4\) gives \(C>7\) in both rows.
  Thus \(w_B=0\), and \(Z^2<5.4\). For \(C<17/3\) only the
  last row remains, with \(Z=\phi\).

**Two fours at the .75 cap.** Both energies are below .441,
and one is below .375. By the small-rank inputs the latter
has the terminal five on \(A_4\) or a pure \(H_4\) wall.
Every selection is pure since a contact to rank four costs
at least .4, too large for the mixed \(H_4\) formula at this
cap. The terminal five gives a forbidden product with every
other selection since \(.0473\phi<1/4\). Against \(H_4\)
the single contacts \(7,8,9\) on \(A_4\) have squared products
\(\phi(8\cos^2(\pi/m)/5-1)\) in \((.48,.49),(.59,.60)\)
and \((.66,.67)\), respectively, all gaps.

The two-contact \(A_4\) and the \(D_4\) selections cost at
least .430. On either, the two closed directions are adjacent.
They have squared tangents at least \(.5/1.5>1-t^2\).
The other \(H_4\) costs less than .32. Apply
[the directional comparison](compact_terminal_distances.md#the-first-corner-beyond-a-pure-h_4-edge)
to each of the two directions. It gives
\[
         X_i\ge\frac{1-1/4.7-t\sqrt{.32}}
                         {\sqrt{1-t^2-1/4.7^2}}>.63 .
\]
Their correlation is at most \(1/\sqrt2\), so their component
costs at least \(2(.63)^2/(1+1/\sqrt2)>.441\).

For two pure \(H_4\)'s release the first direction on each.
If \(w_B=0\), then \(Z\ge R_0/2\), whereas every case of the
list gives \(Z^2\le2a-1<R_0^2/4\). If \(w_B>0\), only the
direct simple contact on the first side remains. On the second
side a retained contact must be simple since \(w_B<.582\), and
there can be no direct contact there since \(Z<R_0/2\).
Consequently \(Z\) is \(Y,2Y\) or \(3Y\), contradicting
\(2.39<\sqrt{a-w_B}<2.51\). This excludes two fours.

**A three and a four at the .70 cap.** Their energies are
below .391 and .402 respectively. Take the pure selections
from the small-rank inputs. The four cannot be \(A_4\).
For a terminal five use \(.0473\cdot.964<1/4\).
For a seven or eight use \(h_3<.479\), or the two intervals
\((.809,.810)\) and \((.957,.964)\) in the
[rank-three list](../../results/compact_light1_20261223.json).
The heights \((.298,.299)\) and \((.365,.366)\) put every
product squared in a gap on both intervals.

Thus the four is \(H_4\). On \(A_3\) the possible selected
heights squared below the energy cap are in
\[
 (.217,.218),\ (.280,.281),\ (.324,.325),\
 (.478,.479),\ (.957,.958).
\]
The first four times \(\phi\) give gaps. The last one
corresponds to a double at an end with a simple at the middle.
It closes both these directions and costs at least .358.
Each squared tangent is at least \(.957/1.957>1-t^2\).
The directional comparison above, with .342 in place of
.32, gives \(X_i>.60\) on both. This costs at least
\(2(.60)^2/(1+1/\sqrt3)>.391\).

For \(H_3\) the selected height squared is above .809 and
all directions close. Release the node at the five end,
of inverse diagonal \(3\phi^2\). In the last row of the
corner list the contact weight there must be
\(\phi/\sqrt{3\phi^2}=1/\sqrt3\), impossible. In the direct
simple case the required weight is
\[
   \frac{\sqrt{a-w_B}}{\sqrt3\,\phi}-\rho .
\]
For \(w_B=0\), \(\rho=0\) gives a value between .89 and .90.
Otherwise the only possibility is a simple contact to the
retained \(A_2\), with \(w_B=1/3\) and
\(\rho=\phi/3,\phi/6\) by its inverse Gram. These give
values in \((.33,.34)\) and \((.60,.61)\), also gaps.

For \(B_3\) number the chain toward the double bond.
The first selection, a five at node one, has squared tangents
\(f,2f,3f\) for \(f=\sqrt5-2\). With \(V_i\) the three axes
put \(y=tU+\sqrt f V_1\). It is feasible by (3), with
\(.957<|y|^2<.958\). Hence
\[
 x\cdot(y+.3V_3)\ge1-\sqrt{1-|y|^2}+.3\sqrt{L(3f)}>.955 ,
 \qquad |y+.3V_3|^2=|y|^2+.6\sqrt{f/3}+.09<1.218.
\]
This contradicts \(E<.70\).

The other selection has simple contacts at both ends,
height squared \(h=(1+2\sqrt2)/4\), and spatial coefficient
\(\sqrt{h+1/2}\) on both first axes. Both squared tangents
exceed \(1-t^2\). In the last row of the corner list the
negative product with the selection would be
\[
          \sqrt h\,\phi^{3/2}-\sqrt{h+1/2}\,\phi
          \in(.05,.07).
\]
Thus both axes require the direct simple contact. Releasing
axis one retains a dihedral of label four so \(w_B=0\).
On axis two a positive retained cost could only be \(1/4\)
on one of the two isolated nodes. The weight at two would be
\[
          \frac{\sqrt{a-1/4}}{2}-\rho,\qquad
          \rho=1/4,\ 1/(2\sqrt2).
\]
The two values lie in \((.979,.980)\) and \((.875,.877)\),
between labels fifteen and sixteen, or six and seven.
Consequently both extra walls have \(w_B=0\). They are
distinct, with spatial parts \(R_0 U/2+\sqrt a V_i\),
\(i=1,2\). Their negative product
\(a(1-1/\sqrt2)-1\in(.84,.85)\) is forbidden. All the
decimal comparisons in this corner argument can be made
with \(1.61803398<\phi<1.61803400\) and squaring positive
quantities, using \(\cos(\pi/15)<.979<.980<\cos(\pi/16)\).

### The remaining rank splits

For a connected component of rank seven use the
[.705 bound without a short wall](../../results/compact_shortwall6_20261223.json)
and the [.70 bound on all \(A_7\)](../../results/compact_wall26_20261223.json).
The only possible exception to .705 is on \(A_7\), and the
two tests allow an empty outside diagram or a singleton.
Likewise the [rank-six estimates](compact_face_distances.md#smaller-ranks-in-the-same-energy-range)
give .56 with up to two outside nodes, so we can use the
weaker price .505 below.
In rank eight the [.773 bound](compact_face_distances.md#one-remaining-component-of-rank-one)
uses the ordinary local wall tests on
[\(A_8\)](../../results/compact_wall29_20261223.json) and
[\(B_8,D_8,E_8\)](../../results/compact_wall30_20261223.json).
They allow outside rank at most one, including zero. Neither
test requires the other component to supply an opposite.

For five or more components use the
[.75 packing bound](compact_projection.md#packing-the-component-energies)
on any five. Use the [.44 singleton and rank three bound](compact_terminal_distances.md#a-singleton-and-rank-three)
and the [.448 pair bounds](compact_distance_marginals.md#pair-rows)
below. We use .448 on \(1+4\) with at most one further component.
With more components the same bound holds when the four costs
less than .414. Indeed the singleton would cost less than .14
in a violating pair, excluding a contact to the four. The pure
selection and perpendicular estimates in the cited pair proof
then apply with any other components. In particular a singleton
of height squared \(a\) has \(f_S\ge a/(1+a)\) even with other
contacts.

The following bounds handle the indicated splits directly.
On \(1+1+2+4\) the four costs less than \(.75-p_0-.09<.414\).

| Dimension | Ranks | Bound |
|---|---|---|
| 7 | \(1,1,1,4\) | \(.309+3p_0/2\) |
| 7 | \(1,1,2,3\) | \(.44+g_0\) |
| 7 | \(1,1,5\) | \(p_0+.448\) |
| 7 | \(1,3,3\) | \(.44+.298\) |
| 8 | \(1,1,1,5\) | \(3p_0/2+.448\) |
| 8 | \(1,1,2,4\) | \(.448+g_0\) |
| 8 | \(1,1,3,3\) | \(2(.44)\) |
| 8 | \(1,2,2,3\) | \(.44+.357\) |
| 8 | \(1,1,6\) | \(p_0+.505\) |
| 8 | \(1,2,5\) | \(g_0+.448\) |

Here two dihedrals cost at least .357, since either one costs
at least \(p_0\) or both cost more than .25. For \(1+2+2+2\)
and \(2+2+2+2\) use \(2p_0+g_0\) if at least two dihedrals
are high and \(.50+g_0\) otherwise. For \(2+2+3\) use
\(p_0+.448\) if one dihedral is high, or \(.50+.298\)
otherwise. For \(2+3+3\) the dihedral costs less than .154
and each three less than .362. The pure height products are
excluded exactly as for \(2+3\) in dimension five.

For \(1+3+4\) both large components have the low pure
selections, since \(e_3<.75-.448\) and \(e_4<.75-.44\).
The terminal five on \(A_4\) is excluded by the product with
the three, and a pure \(H_4\) gives \(e_3+e_4\ge3.7/5.7\)
by the first corner. Indeed the only rank-three selections
below .302 are the terminal five on \(B_3\) and the terminal
four on \(H_3\), each with a squared tangent above .70.
This contradicts \(e_3+e_4<.612\).

For \(2+2+4\) two low dihedrals suffice. Otherwise the other
dihedral and the four together cost less than \(.75-p_0<.483\).
In particular the dihedral costs below .174 and is pure.
The only possible mixed low row with a nonsingleton target
has outside cost at least \(1/3\) and energy above .22.
The pure \(H_4\) case again fails the first corner test.
In \(A_4\) the selection has a single contact of label 5,
7 or 8 and fails the same product gaps as in \(2+4\).

For \(1+2+4\) the four costs less than \(.70-g_0<.383\)
and the dihedral less than \(.70-.448=.252\).
The low dihedral cannot contact the four. Its squared height
is below 1.14 by the low list, excluding the terminal five
on \(A_4\). Against \(H_4\) the first corner gives
\(e_2+e_4\ge3.7/5.7\), so the singleton costs less than .051.
Its wall is pure. The product with \(H_4\) forces its squared
height to equal \(1/(4\phi)\), since \(H(.051)\phi<1/2\).
The dihedral wall cannot contact the singleton by
\(1.14\,T(.051)<1/4\). Now their squared product is below
\(1.14/(4\phi)<1/4\), impossible.

For \(3+5\) the three costs below .302 and the five requires
a short wall. Their pure selections give a forbidden product
since \(.964\cdot.123<1/4\).

### The four remaining pairs

For \(2+5\) in dimension seven and \(2+6\) in dimension eight
the dihedral costs less than .252 and .245, respectively,
by the individual bounds .448 and .505. It is pure because
an outside contact costs at least \(5/12>3/8\). Neither
large component can have a short wall, since the product of
the squared heights would be at most \(1.14\cdot.123<1/4\).
Thus the large component costs at least .586 or .61,
respectively. The dihedral energy \(v\) is below .114 or
.14, so it has exactly one of the two pure data
\((3,7),(7,3)\).

For \(1+6\) in dimension seven the
[.56 rank-six bound](../../results/compact_wall25_20261223.json)
for the chain and the individual bounds for the other types
give singleton energy \(v<.14\). Its wall is pure by the
outside cost test. A short wall on the six would give
product squared below \(.123H(.14)<1/4\), so the six costs
at least .61 and \(v<.09\). For \(1+7\) in dimension eight
the rank-seven component estimate above gives \(v<.05\),
again forcing a pure singleton. This uses the component
estimate alone, prior to any conclusion about a radius in
dimension seven.

It remains to apply the
[joint comparison](compact_terminal_distances.md#charging-the-side-displacement-to-its-own-component)
to these four pairs. In its notation take \(y=\sqrt v\).
All opposite walls share the same column \(y\) and the same
native column \(u=(x\cdot n_i)_i\) on the large component,
whose Gram matrix is \(M\). A feasible displacement \(aU_i+tU\)
along a native axis and an axis of the small component gives
\[
 a X_i+t y\ge 1-\sqrt{1-a^2-t^2},\qquad
 u^tM^{-1}u+y^2<e .
\]
The first row follows from (1) and \(x\cdot U\le y\).
The second relation uses the orthogonal direct sum at the
original vertex. This is why a combination with row
\(\lambda^tu+\mu y\ge b>0\) and
\(b^2\ge e(\lambda^t M\lambda+\mu^2)\) excludes a cell.
The comparison points and their common intervals are given
in the cited construction.

Here are the full scopes of the
[four checks](../../scripts/check_compact_side_energy.py).
In each row the large component has energy at least \(h\),
and \(e\) is the strict total cap. For a dihedral both
orders of the triangle occur. For a singleton the cuts
listed below are on \(y\), covering \([0,\sqrt{e-h})\).

| Ranks | Large component types | \(e\) | \(h\) | Small component data |
|---|---|---|---|---|
| [\(2+5\)](../../results/compact_livecost2_20261223.json) | \(A_5,D_5,B_5\) | .70 | .586 | \((3,7),(7,3)\) |
| [\(1+6\)](../../results/compact_livecost3_20261223.json) | \(A_6,D_6,B_6,E_6\) | .70 | .61 | \(0,.195,.245,.277,.301\) |
| [\(2+6\)](../../results/compact_livecost4_20261223.json) | \(A_6,D_6,B_6,E_6\) | .75 | .61 | \((3,7),(7,3)\) |
| [\(1+7\)](../../results/compact_livecost5_20261223.json) | \(A_7,D_7,B_7,E_7\) | .75 | .70 | \(0,.19,.224\) |

These are all the irreducible spherical types of the indicated
ranks. For a pure singleton of tangent \(t\), interiority and
the edge comparison give \(y<t\) and \(t^2\le T(y^2)\).
Thus an interval \([a,b]\) on \(y\) needs only
\(a\le t\le\sqrt{T(\min(b^2,e-h))}\). The small-singleton
comparison is used only where \(b^2\le .077\), with the
ordinary pure singleton comparison on the remaining interval.
The checks omit the marked-wall and face-radius rows of
the joint comparison since the ambient dimension is below
nine. Each record covers all its small-component data for
every listed type. This exhausts the rank splits at both caps.

## The other long-end contacts in connected \(D_9,D_{10}\)

Here the only cap is \(E<1\). In particular the following
reduction does not rely on the four side checks above. Write
\(m=n-2\), number the stem from the simple end, and put
\(X_i=x\cdot U_i\), so \(X_1=x_1,\ X_2=(x_1+x_2)/\sqrt2\).
The [long-end alternatives](compact_terminal_distances.md#the-long-end-of-a-chain-or-fork)
give the spatial part of the first opposite as
\[
       v=\beta\omega_1+\delta\omega_2/2,\qquad
       \delta=0,1 .
\]
We supply finite upper bounds on the label of \(\beta\), and
a compact interval for its dotted branch.

**Bounds from the other end.** Some bond in the final
\(D_4\) on \(m-1,m,+,-\) has different opposites.
Indeed a wall closing both spins must contact both. If it
missed one of them, deleting that spin would force at most
one contact in the remaining \(A_{n-1}\). A lone simple
contact is impossible by the native norm test and the absence
of simply laced Lannér diagrams. A double could only be at
an end of the retained chain by its inverse diagonals, and
all higher labels cost more than one. A double at one
violates the strict native norm test and a double at the
other spin gives the affine attachment to the final \(D_4\).
With both spins contacted, deleting \(m-1\) leaves a cycle.

Let \(i,j\) be such a distinct pair, \(i=m-1\) or \(m\)
the earlier stem position. Equation (2) of the projection
notes supplies a unit direction \(W\) in the two-axis cone
with \(x\cdot W\ge l=\sqrt{J(K_{ij})}\). Use
\(K_{ij}=\sqrt{(m-1)/m}\) or \(\sqrt{m/n}\) respectively.
As \(W\) is constant on its first \(i\) coordinates,
\(U_a\cdot W\le k=\sqrt{a/i}<l\) for \(a=1,2\).
Consequently
\[
 X_a<kl+\sqrt{(1-k^2)(1-l^2)},\qquad
 \begin{array}{c|cc}
 n&X_1\text{ below}&X_2\text{ below}\\ \hline
 9&.88&.950\\
 10&.86&.929
 \end{array}
\]
by substituting the two bonds in each rank.

**A tighter exit from a dihedral face.** This argument applies
to any incident pair of walls of label \(L\ge7\) in dimensions
nine and ten. Write \(\theta=\pi/L,\ \alpha=\cos\theta\),
\(G=1/(4\sin^2\theta)\). Let \(N\) be their span and
\(r=|\operatorname{proj}_N(p-x)|\). At a vertex \(q\)
maximizing \(F\) on the common Coxeter face put \(h=F(q)\).
The [face comparison](compact_terminal_distances.md#leaving-a-coxeter-face-in-a-perpendicular-direction)
gives \(r\le d h,\ h\le1\), where
\[
         d=\sqrt{1-b_{n-2}},\qquad b_7=.607,\quad b_8=.6975 .
\]
All other incident normals at \(q\) are orthogonal to \(N\)
since \(I_2(L)\) has no connected spherical extension.

If the two exits have distinct opposites, construction (3)
gives a feasible point from \(q\) in \(N\) of squared tangent
at least \(2\alpha/(1+\alpha)\). This uses no maximality at
\(q\). If they have a common opposite, choose the direction
that retains a positive contact. Let \(B\) be the squared
native norm, \(u\) the retained cost on the other defining
wall, and \(v_0\) the other retained cost. Then
\[
 B\ge G,\quad u\ge1/4,\qquad
 t^2=1-\frac{1-u-v_0}{B-u}
       \ge1-3\tan^2\theta .
\]
Here the fraction decreases in \(u\) since \(B>1\).
If \(v_0>0\) use \(v_0\ge1/4\). If the contact is heavier
than simple or both walls are contacted, use \(B\ge2G\).
In each of those cases \(t^2\ge f=1-2\tan^2\theta\).
The distinct-opposite case also gives at least \(f\).
In the exceptional case the common opposite has just one
simple contact and spatial part entirely in \(N\). Its
height at \(q\) is \(\sqrt{G-1}\).

In the first cases \(h\le\sqrt{1-f}+\sqrt f\,r\) by the
exit comparison since \(f>d^2\). In the exceptional case
the [height bound on every unit wall](compact_marked_wall.md)
gives \(h\sqrt{G-1}\le11/20+\sqrt G\,r\).
When \(G(1-d^2)>1\) we therefore obtain
\[
 r\le \min\left(d,\max\left\{
    \frac{d\sqrt{1-f}}{1-d\sqrt f},
    \frac{11d/20}{\sqrt{G-1}-d\sqrt G}\right\}\right).
                                                        \tag{7}
\]
Both inner bounds decrease with \(L\). For the first use
\(\sqrt f>d\), and for the second the denominator increases
with \(G\). Independently, without the marked-wall input
one can always use the first bound with \(f=1-3\tan^2\theta\)
whenever this \(f\) exceeds \(d^2\).

**Application to a finite first contact.** Now take the pair
to be \(n_1,c_1\), with \(\beta=\alpha\). Deletion of node two
shows that the second direction closes on \(c_1\). In terms
of its tangent \(t_2\) put
\[
 \eta=\sqrt{1-t_2^2}=\frac{\sin\theta}{\beta+\delta}.
\]
In fact \(c_1+\beta n_1=(\beta+\delta)(t_2p-U_2)\) has
squared norm \(1-\beta^2\). Hence
\[
                 X_2\ge\sqrt{1-\eta^2}-\eta r .           \tag{8}
\]
For either choice of \(\delta\) the right side with (7)
increases with \(L\). The following values already violate
the upper bounds on \(X_2\), excluding the indicated label
and every larger one.

| Dimension | \(\delta\) | \(L\) | \(r\) below | \(\eta\) below |
|---|---|---|---|---|
| 9 | 0 | 24 | .306 | .13166 |
| 9 | 1 | 17 | .445 | .09268 |
| 10 | 0 | 18 | .294 | .17634 |
| 10 | 1 | 13 | .445 | .12143 |

For instance the bounds on \(\eta\) use \(\tan\theta\)
or \(\tan(\theta/2)\) respectively. One can check these
roundings with \(3.14159<\pi<3.14160\), the alternating
series for sine and cosine through degree eight and the
next term as error, followed by squaring positive quantities.

**The dotted contact.** Let \(A=.88,.86\) and
\(B=.950,.929\) in dimensions nine and ten respectively.
For \(\beta>1\) put \(y=\sqrt{\beta^2-1}/(\beta+\delta)\).
The vector \(c_1+\beta n_1\) now gives a feasible point
after normalization. Its products with the two source
walls are nonpositive and every other wall passes by
acuteness. Thus \(B>X_2\ge\sqrt{1+y^2}-y\), giving
\[
                        y>\frac{1-B^2}{2B}.
\]
When \(\delta=0\) the unit height bound on \(c_1\) gives
\(\sqrt{2\beta^2-1}<11/20+\sqrt2\beta A\), hence
\[
      \beta<\frac{(11/20)A+\sqrt{1+(11/20)^2-A^2}}
                         {\sqrt2(1-A^2)} .
\]
When \(\delta=1\), \(\sqrt{1-t_1^2}=1/(2\beta+1)\)
and the edge comparison at one gives
\(\beta<A^2/(1-A^2)\). All these comparisons apply to
the original farthest vector and are independent of the
contacts among the other opposites.

### Linear rows for the long end

These are proposed rows in the
[existing moment variables](compact_terminal_distances.md#a-matrix-of-wall-distances).
They hold on connected \(B_n,D_n\) in dimensions nine and ten.
In this subsection \(m\) is the mass of occurrences. Write
\(B_{ij}=R_i\cdot U_j\) before summation and use \(C_{ij}\)
for the transverse Gram entries. The only old normal contact
at the first wall besides its own is the optional simple at
two, so
\[
 R_1=\rho e_2,\qquad
 \rho=\begin{cases}0&\delta=0,\\ 1/(2\beta+1)&\delta=1.\end{cases}
\]
Thus \(0\le\rho\le\sqrt2-1\). In either case
\(\sqrt{1-T_1^2}=1-2Y_1\), and for a positive \(\rho\)
this square root equals \(\rho\). The actual normal scale is
\(\sqrt{1-T_1^2+\rho^2}\). Summing gives the exact equalities
\[
 B_{1j}=\sqrt{2/j}\,B_{12}\quad(j\ge2\text{ on the stem}),
 \qquad B_{1,\pm}=\sqrt{2/n}\,B_{12},
 \qquad L_1-m+2Y_1=(2-\sqrt2)B_{12}.
\]
The last chain node in type \(B_n\) uses \(j=n\).
The following inequalities also use only existing coordinates.
\[
 \begin{aligned}
 0\le z_1&\le B_{12},\qquad
 C_{11}\le(2-\sqrt2)B_{12},\\
 -(\sqrt2-1)B_{j1}&\le C_{1j}\le(2-\sqrt2) B_{j2},\\
 \tfrac25 C_{11}&\le T_1-Z_1\le\tfrac12 C_{11}.
 \end{aligned}
\]
Indeed \(0\le x_2\le1/\sqrt2\) by the ordering of the
coordinates, and \(e_2=\sqrt2 U_2-U_1\). For the last row,
when \(\rho>0\) the ratio to \(\rho^2\) is
\(\sqrt{1-\rho^2}/(\sqrt{1+\rho^2}(1+\sqrt{1+\rho^2}))\),
decreasing to a value above \(2/5\) at \(\sqrt2-1\).

Write \(a=m-\delta_{13}\), \(b=\delta_{13}-\delta_{12}\)
for the masses of the first wall closing four and two
directions, respectively. Here the subscripts on \(\delta\)
indicate the distinct-wall variables. Set
\[
 \Psi=\sqrt2(A_{11}+C_{11})-2B_{12},\quad
 K_0=m/\sqrt2+B_{12},\quad h_5=(5-2\sqrt5)/\sqrt2 .
\]
Then
\[
 \begin{aligned}
 0&\le\Psi-A_{12}\le\delta_{12}/\sqrt2,\\
 K_0-A_{12}&\le h_5a+.172b,\\
 \Psi+K_0-2A_{12}&\ge h_5a+\epsilon b .
 \end{aligned}
\]
One can use \(\epsilon=.009,.016\) in ranks nine and ten,
respectively, using (7), (8) and the
[type \(B\) endpoint bounds](#both-ends-at-once).

For a finite first contact the wall is common to the first
two axes and \(T_2=\sqrt2 T_1/(1+\rho)\). Thus
\(\Psi=A_{12}\) in either contact pattern. On the four-axis
tie \(K_0-\Psi=h_5\). On the two-axis tie the difference is
\(\tan^2(\pi/L)/\sqrt2\) for a single contact of label
\(L\ge7\), and \((3\rho-1)/\sqrt2\) with a simple extra
contact. Both are at most .172 and decrease with \(L\).
For the lower bounds in both types use the respective
largest labels \(23,16\) or \(17,12\).

In the dotted case \(K_0\le A_{12}\) by shadow. For a
single contact \(T_1>1/\sqrt2\) and
\(\Psi=\sqrt2 T_1^2\ge T_1\). With the extra contact
\(\rho<1/3\) and \(\Psi=\sqrt2(1-\rho)\ge\sqrt{1-\rho^2}=T_1\).
So \(A_{12}\le\Psi\) and \(\Psi-K_0\le1/\sqrt2\).
Finally \(\Psi+K_0\ge2T_1\) follows from
\((T_1-1/\sqrt2)^2\ge0\) in the first case and
\((3-\rho)^2-8(1-\rho^2)=(3\rho-1)^2\) in the second.
This proves the rows upon summation. For a rational LP,
bound each irrational coefficient outwards in the indicated
direction on the nonnegative variables \(a,b,\delta_{12}\)
and the nonnegative transverse, mass and time terms.

### Which walls can miss both ends of the first edge?

In connected \(D_9,D_{10}\) assume the first contact
\(\beta\) is dotted. No opposite at stem position \(j\ge4\)
or at a spin is perpendicular to both \(n_1,c_1\).
Indeed if \(d=sp-v\) is perpendicular to both, the first
two spatial coordinates satisfy
\[
 v_1=v_2=s\,t_*,\qquad
 t_*^2=\begin{cases}
 1-1/(2\beta^2)&\delta=0,\\
 \beta/(\beta+1)&\delta=1.
 \end{cases}
\]
Both values exceed \(1/2\), so
\(\sum_{i=3}^n v_i^2=1-(2t_*^2-1)s^2<1\).
This sum is the squared norm computed from the contacts on
the old \(D_{n-2}\). Its inverse diagonals are at least two,
so all these contacts are simple. By the native norm test
a heavy contact is required. It must be at two. On deletion
of \(j\) the retained inverse diagonal there is \(4(j-2)/j\),
using \(j=n\) for a spin. This is at least two, contradicting
the retained cost less than one.

At \(j=3\) the retained left diagram is \(A_2\), permitting
just the heavy weights \(\gamma=1/\sqrt2,\cos(\pi/5)\)
at two. A further contact strictly beyond three costs at
least \(1/2\) on deleting three, so the only possible extra
is simple at three. Write \(e=0,1\) for its absence or
presence. The affine star excludes \(e=0,\gamma=1/\sqrt2\).
Every remaining possibility fixes the first dotted weight,
since
\[
       2(\gamma+e/2)^2
         = t_*^2\left(4(\gamma+e/2)^2+e/2-1\right).
\]
Each of these walls closes two as well. Indeed after deletion
of two the cost is \(e/2\). Thus the absence of that tie also
excludes a common perpendicular wall at three.

### A quantitative separation for the dotted first contact

Take \(j\ge5\) or either spin of a connected \(D_9,D_{10}\),
or any \(j\ge5\) in a connected \(B_9,B_{10}\). Begin with
a dotted first contact. For
\(d=c_j=sp-v\) write
\[
 a=-n_1\cdot d,\quad b=-c_1\cdot d,\quad
 Q=\sum_{i=3}^n v_i^2,\quad Q_0=
 \begin{cases}
 (n-2)\cos^2(\pi/5)/2 & D_n,\\
 5/2 & B_n .
 \end{cases}
\]
Then
\[
 Q\ge Q_0,\qquad
 (Q-1)(\beta^2-1)\le a^2+2\beta ab+b^2.                \tag{9}
\]
The second inequality follows by projecting \(d\) onto
the orthogonal sum of the old tail on \(3,\ldots,n\) and the plane of
\(n_1,c_1\). The plane contributes
\(-(a^2+2\beta ab+b^2)/(\beta^2-1)\) and the remaining line
is spacelike.

For the first inequality in type \(D\) a heavy contact must occur somewhere
since the native norm is greater than one and there is no
simply laced Lannér diagram. Deleting \(j\) leaves the inverse
diagonals at one, two, three equal to \(2(j-1)/j,\ 4(j-2)/j,\)
\(6(j-3)/j\), again using \(j=n\) for a spin. Thus no heavy
contact is possible at two or three. At one the heaviest
possibility is a double, and in that case every other retained
contact vanishes since the remaining budget \(1/j\) is below
\(1/4\). There must still be a contact at \(j\), since a
lone double at one gives native norm squared one. A simple
at \(j\) would give the affine path \(n_j,d,n_1,n_2,n_3\)
with labels \(3,4,3,3\). This proves that there is a heavy
contact at four or later, including the spins.

The inverse diagonal in the old \(D_{n-2}\) is \(2(i-2)\)
on the stem and \((n-2)/2\) on each spin. Thus a label at
least five suffices, as does a double at any stem \(i\ge5\).
A double at four forces some extra contact at three or five
to break the affine star on \(d,n_3,n_4,n_5\). This gives
\(Q\ge 2+1/2+\sqrt2\) by the inverse entries. A double at a
spin forces another contact on the last old \(D_4\) to break
its affine extension. Each such extra contact contributes at
least \((n-2)/8\), giving \(Q\ge3(n-2)/8\).

In type \(B\), deleting \(j\) leaves the same three inverse
diagonals at one, two and three. At most one contact can be
retained on the left. There is some contact in the tail
\(3,\ldots,n\), since a lone double at one or simple at two
gives native norm squared one. Two contacts in the tail
suffice by the inverse entries. Two stem contacts contribute
at least \(1/2+1+1\), and a stem contact with the last node
gives at least \(1/2+(n-2)/4+1/\sqrt2\).

Suppose there is just one tail contact. A simple at \(i<n\)
gives an affine subset on \(d,n_{i-1},n_i,\ldots,n_n\).
Indeed \(d\) misses \(n_{i-1}\), also for \(i=3\) by the
left deletion test. At the central node \(n_i\) the three
branches cost \(1/4,1/4,1/2\), using the inverse of the
right \(B\) chain or its final double bond. A simple at
\(n\) gives the affine path on the last four old nodes and
\(d\). A heavy contact cannot occur at three, a double at four
gives the affine star, and higher labels at four already cost
more than \(5/2\) in the tail. All heavy contacts farther along
cost at least three. This proves (9).

For example, in type \(D\), \(a\le1/\sqrt2\) and \(b\le1\) would give
\((Q_0-1)(\beta^2-1)\le3/2+\sqrt2\beta\).
Thus \(\beta\ge2.13\) in dimension nine or \(\beta\ge1.90\)
in dimension ten forces every such \(d\) to be disjoint
from \(c_1\). For \(a=0\) the corresponding sufficient
thresholds drop to \(1.34,1.28\).

### A single row for every first wall except the pure five

The bound \(Q\ge Q_0\) above does not require the dotted
first contact. The only projection using \(\beta>1\)
was the second inequality of (9). We first sharpen another
estimate that works for both finite and dotted contacts.
If \(a=0\), then \(v_1=v_2\) and
\[
                    u=v_2/\sqrt{Q-1}<5/4.
\]
Indeed, if two is missed then \(v_2=v_3\le\sqrt Q\).
If it is contacted the bond must be simple, and three and
four are missed by the left deletion test. Then
\(v_2=1/\sqrt2+v_3\) and \(v_3=v_4=v_5\le\sqrt{Q/3}\).
Either bound suffices if \(Q\ge2.8\).

For \(Q<2.8\) a label five or higher at four is impossible
since the retained inverse diagonal \(8(j-4)/j\) is at
least \(8/5\). Thus type \(B\) needs two tail contacts,
which could only be simples at three and four by the
inverse entries. These violate the left deletion test.
In type \(D\) the only possibility is a lone heavy spin
contact in the tail. Indeed a double there needs another
contact in the last \(D_4\), giving \(Q>2.8\) on including
the positive cross term. A higher label with any other
tail contact gives at least \(Q_0+1/2+\cos(\pi/5)\).
For a lone spin contact we have
\(v_2\le1/\sqrt2+\sqrt{Q/(n-2)}\), which suffices for
\(Q\ge2.29\).

For the LP the walls \(c_1,c_j\) are always distinct for
these \(j\), even on the finite first branch. In the notation
of the preceding section, for \(\sqrt2/3\le\lambda\le.60\)
one has
\[
 A_{1j}-K_{1j}m-B_{1j}-B_{j1}-C_{1j}
       +\lambda(\sqrt2 B_{j1}-B_{j2})
     \ \ge\ \tfrac{\lambda}{2}(\delta_{12}-2Y_j)
                +\tfrac{\sqrt2}{6}(\delta_{13}-\delta_{12}).
\]
Here \(K_{1j}=U_1\cdot U_j\). The first five terms together
are the negative product of the scaled walls \(l_1 c_1,l_j c_j\).
The parenthesis is the negative product of \(l_jc_j\)
with \(n_1=\sqrt2 U_1-U_2\). Both are nonnegative. Since
\(l_j\ge1-2Y_j\), it suffices to prove \(l_1b+\lambda a\)
is at least \(\lambda/2\) for a dotted first weight,
and at least \(\sqrt2/6\) for a finite weight with just
the first two directions tied. This is immediate if \(a>0\).

Otherwise \(v_1=v_2\). Since \(s^2=2v_2^2+Q-1\), the exact
product is
\[
 l_1b=\sqrt{Q-1}\left(T_1\sqrt{1+2u^2}-(1+\rho)u\right).
\]
For a single first contact of label at least seven we have
\(\beta>.9,\ T_1^2=1-1/(2\beta^2)>31/81,\ \rho=0\).
For the extra contact \(T_1^2=1-\rho^2\),
\(\rho=1/(2\beta+1)\le\sqrt2-1\), giving
\(T_1^2/(1+\rho)^2\ge\sqrt2-1\). Both lower bounds
exceed \(25/66\ge u^2/(1+2u^2)\), so \(b>0\).
In the finite case \(l_1\ge\sqrt2/3\), and the angular gap
gives the claim.

For \(\beta\ge1.15\) substitute \(T_1\ge.78,\ \rho=0\)
in the single contact case. For the extra contact substitute
\(T_1\ge.95,\ \rho\le10/33\). Each substituted parenthesis
is decreasing on \([0,5/4]\) and exceeds .28 there. This
gives \(l_1b>.30\).

For \(1<\beta<1.15\) a single contact gives
\(l_1b\ge1/(2\sqrt2\beta)>.30\). For the extra contact substitute
\(T_1\ge.94,\ \rho\le1/3\) in the same parenthesis.
It decreases to a value above .21, giving
\(l_1b>.21\sqrt{1.29}>\sqrt2/6\). Since
\(l_1=\sqrt2/(2\beta+1)\le\sqrt2/3\), this requires
\(b>1/2\) and hence \(b\ge1/\sqrt2\). Thus
\(l_1b\ge1/(2\beta+1)>.30\), proving the row without
any unit height bound.

## A pure five forces a dotted last weight in \(B_9,B_{10}\)

Work at the original farthest vertex with the full budget
\(|x|^2<1\). Let \(n=9,10,\ m=n-1\), use \(n_n=e_n\)
as last old normal, and retain the constants
\[
 c=\cos(\pi/5),\qquad k=\sqrt2 c,\qquad
 h=\sqrt{2c^2-1}.
\]
Suppose the first wall is \(hp-c\omega_1\). We show
\[
 X_n<\begin{cases}.953&n=9,\\ .935&n=10,\end{cases}
 \qquad -n_n\cdot c_n>1 .                                  \tag{10}
\]
No marked-wall estimate is needed. The argument uses the
[two-five exclusion](#two-pure-fives-in-a-chain-or-fork).

### How the fifth direction bounds the last

Suppose the displayed bound on \(X_n\) fails. Resolving
\(U_5\) along \(U_n\) with product \(\sqrt{5/n}\)
then gives \(X_5<.913\) in either rank. Write the fifth
opposite as \(sp-v\), put \(B=v\cdot\omega_5/10\), and
let \(q=|v-B\omega_5|^2\). There is at most one retained
contact on each side. On the left \(A_4\) record it as
weight \(\delta\) at \(j=1,\ldots,4\), or zero if absent.
It costs \(2j(5-j)\delta^2/5\). On the right \(B_{n-5}\)
the only possible contact is a simple at six, of cost \(1/2\).
We have
\[
 \begin{split}
 s^2&=10B^2+q-1,\qquad
 \frac{\sqrt{1-q}}{\sqrt{10}B}
       \ge\frac{1-X_5^2}{1+X_5^2},\qquad B<3.50\sqrt{1-q},\\
 g&=-c_1\cdot c_5=hs-2cB-\eta,\qquad
 \eta=2c(1-j/5)\delta .
 \end{split}
\]
Thus \(g+\eta<.140 B\), so \(g=0\) by the product gap.
In the absence of a left contact this forces \(B=c\sqrt{1-q}\).
For \(q=1/2\) the actual weight at five would then be
\(c/\sqrt2-1/2\in(0,1/2)\), and \(q=0\) gives the
excluded two pure fives.

For a left contact, \(\eta<.49\sqrt{1-q}\) excludes
\(j\le3\), a double at four, and simultaneous simple
contacts at four and six, by their costs. Only the simple
at four remains, \(q=2/5,\ \eta=c/5\). The positive root of
\[
      (10h^2-4c^2)B^2-4c\eta B-\eta^2-3h^2/5=0
\]
lies in \((1.422,1.426)\). Thus the contact at five has
weight \(\mu=B-2/5>1\). The vector \(n_5+\mu c_5\)
is timelike and feasible after normalization, by its
products with both source walls and acuteness with all
others. Its spatial direction
\(W=(\mu v-n_5)/\sqrt{\mu^2s^2+1-\mu^2}\) satisfies
\[
 x\cdot W\ge\frac{\mu s-\sqrt{\mu^2-1}}
                   {\sqrt{\mu^2s^2+1-\mu^2}}>.948,
 \qquad
 W\cdot U_n=\frac{\mu\sqrt{10}B\sqrt{5/n}}
                   {\sqrt{\mu^2s^2+1-\mu^2}}<.76 .
\]
This gives \(X_n<.948(.76)+
\sqrt{(1-.948^2)(1-.76^2)}<.935\), a contradiction.

### The finite last contacts

Write the last opposite as \(Rp-a\omega_n-b\omega_j\),
where \(j\) records the optional contact on the retained
\(A_m\). By its inverse diagonals, \(b=1/2\) at one of
\(1,2,m-1,m\), or \(b=1/\sqrt2\) at \(1,m\), or zero.
We have \(a>0\). Indeed a retained simple alone would
give insufficient norm at one or two, or the affine
branch at \(m-1,m\) as in (9). A double alone has
insufficient norm at one and gives an affine \(4,4\)
path at \(m\). Put
\[
 q=2j(n-j)b^2/n,\quad
 C_n=\frac{\sqrt n(a+\sqrt2 jb/n)}{\sqrt{1-q}},
 \quad
 G(a)=h\sqrt{n a^2+2\sqrt2 jba+2jb^2-1}-k(a+\sqrt2 b).
\]
Here \(C_n\) is the hyperbolic cosine of the last edge
and \(G(a)=-c_1\cdot c_n\). The latter is strictly
increasing, since the derivative of the square root
is greater than \(\sqrt n\) by \(q<1\).

Suppose \(a\) is finite. For \(j=1\) and also at \(j=2\)
in rank nine, \(G(1)<0\), impossible. In rank ten at
\(j=2\), \(G(1)<1/2\) and the only zero is in
\((.93,.95)\), where the only finite label is nine.
But by squaring, a zero is quadratic over
\(\mathbb Q(\sqrt2,\sqrt5)\) or lies in that field,
and hence cannot have degree three over the rationals.
The degree of \(\cos(\pi/9)\) is three by its cubic
\(8x^3-6x-1\) and the rational root test.

For the remaining contacts put \(d=1/\sqrt2\) and
\(a_i=\cos(\pi/i)\). When \(j\ne m\) a double at \(n\)
gives the affine \(4,4\) path through \(n\). With no
extra contact the simple at \(n\) gives the affine path
on the last four old nodes and the new wall. At \(j=m\)
with \(b=d,\ n=10\), any \(a\ge d\) gives \(C_n=10a+9>16\),
violating \(X_n<.935\) since \(X_n\ge\sqrt{(C_n-1)/(C_n+1)}\).
The remaining finite contacts are covered by the table.
Every open interval in the last column is forbidden.

| \(n\) | \(j,b\) | label at \(n\) | \(G(a)\) lies in |
|---|---|---|---|
| 9 | absent | \(\ge5\) | \((0,1/2)\) |
| 10 | absent | \(5\) through \(12\) | \((0,1/2)\) |
| 10 | absent | \(\ge13\) | \((1/2,d)\) |
| both | \(m-1,1/2\) | 3 | \((0,1/2)\) |
| 9 | \(m-1,1/2\) | \(\ge5\) | \((1/2,d)\) |
| 10 | \(m-1,1/2\) | \(5,6\) | \((1/2,d)\) |
| 10 | \(m-1,1/2\) | \(\ge7\) | \((d,c)\) |
| 9 | \(m,1/2\) | 3 | \((0,1/2)\) |
| 9 | \(m,1/2\) | \(4\) through \(10\) | \((1/2,d)\) |
| 9 | \(m,1/2\) | \(\ge11\) | \((d,c)\) |
| 10 | \(m,1/2\) | 3 | \((1/2,d)\) |
| 10 | \(m,1/2\) | \(4\) through \(6\) | \((d,c)\) |
| 10 | \(m,1/2\) | \(7\) through \(10\) | \((c,a_6)\) |
| 10 | \(m,1/2\) | \(\ge11\) | \((a_6,a_7)\) |
| 9 | \(m,d\) | \(3,4\) | \((1/2,d)\) |
| 9 | \(m,d\) | \(5\) through \(7\) | \((d,c)\) |
| 9 | \(m,d\) | \(\ge8\) | \((c,a_6)\) |
| 10 | \(m,d\) | 3 | \((d,c)\) |

To verify the table it suffices to compare squares
\(h^2(na^2+2\sqrt2 jba+2jb^2-1)\) and
\((k(a+\sqrt2 b)+z)^2\) at each endpoint, where \(z\)
is the respective gap boundary. For unbounded labels
use \(a=1\) as upper endpoint. For example take
\(3.14159265<\pi<3.14159266\), the two successive
cosine sums through degrees twelve and fourteen, and
\(1.41421356<\sqrt2<1.41421357\) and
\(2.23606797<\sqrt5<2.23606798\).
This proves (10) without truncating the label range.

### A gap in the fifth time and its linear consequences

The same argument gives more information before using \(X_n\).
Keep the pure first five. If \(B\le3.50\sqrt{1-q}\), then
the only remaining fifth wall has \(v=\mu\omega_5+\omega_4/2\)
with \(1.022<\mu<1.026\). Indeed the exclusions using the
product with \(c_1\) and the bounds on \(q\) needed only
this bound on \(B\). In this case
\[
 .985<T_5<.986,\qquad
 R_5\cdot U_4=\frac{\sqrt{4/5}}{10B}>.0627,\qquad X_5>.839 .
\]
Otherwise
\[
 \sqrt{1-T_5^2}<1/(3.50\sqrt{10}),\qquad
             T_5>.9958,\qquad X_5>.913 .
\]
In this second case the actual weight at five exceeds
\(1.022\) too. If \(g>0\) this follows from \(B>.5/.140\),
since the corrections to \(B\) are at most
\(4/(5\sqrt2)+1/2\). At \(g=0\), a left contact is necessary
as above. For \(j\le3\), \(B>\eta/.140\ge2c/(5\cdot.140)>2.31\),
and at \(j=4\) a double gives \(B>1.63\) with no right
contact. With a simple at four the only additional case is
\(q=9/10\) from a simple at six. The same quadratic for \(B\),
with \(h^2/10\) in place of \(3h^2/5\), gives \(1.19<B<1.22\).
This makes the actual weight \(B-.9\) strictly between zero
and \(1/2\).

Consequently both five and \(n\) have opposites distinct from
all others. For the last axis one also has \(C_n>3.30,3.95\)
in ranks nine and ten respectively. With any extra contact
this follows from \(a>1\) and \(q\ge(n-1)/(2n)\). Without
an extra, in rank nine \(0<G(1)<G(1.10)<1/2\) and in rank
ten \(1/2<G(1)<G(1.25)<1/\sqrt2\). This proves the claim
even with no height estimate.

Use the moment notation above, summing over all connected
\(B_n\) occurrences in rank \(n\). Write \(p_4=m_D-\delta_{13}\)
for the mass of the pure first five, \(m_D\) for the total
mass. The following rows use only existing linear variables,
with \((u,t)=(.953,.952)\) or \((.935,.967)\) in ranks
nine and ten respectively.
\[
\begin{aligned}
 \delta_{ij}&\ge p_4 &&(i=5,n,\ j\ne i),\\
 X_n&\le u p_4+\delta_{13}, & T_n&\ge t p_4,\\
 X_5+1.2 B_{54}&\ge .913 p_4, & T_5&\ge .985 p_4,\\
 T_5+.18 B_{54}&\ge .9958 p_4,\qquad&
 2Y_5+1.32 B_{54}&\ge .9096 p_4 .
\end{aligned}
\]
The time gap gives a further linear condition on the second
moment, valid also for unconditioned data,
\[
 A_{55}-(.986+.9958)T_5+.986(.9958)m_D
          \ \ge\ -\frac{(.9958-.986)^2}{4}\delta_{13}.
\]
Indeed the quadratic is nonnegative on the indicated branch
and has the stated minimum elsewhere.

One may also impose the contact weights directly. For the
summed scales \(L_i=\langle l_i\rangle\) the rows are
\[
\begin{aligned}
 \sqrt n L_n+\sqrt{n(n-1)}B_{n,n-1}
   &\le m_D+\delta_{13},\\
 1.022\sqrt{10}L_5+\sqrt{20}B_{54}+\sqrt{30}B_{56}
   &\le m_D+1.044\delta_{13}.
\end{aligned}
\]
For the second row one needs the elementary fact that
the contact at five is positive even without the first five.
Otherwise two retained contacts would be simple and form an
affine cycle. A single simple gives insufficient native norm
at one or two and the affine branch at any later position.
A double at one fails the norm test and at four gives the
affine star. These are all possibilities on the retained
\(A_4,B_{n-5}\). The analogous positivity for \(n\) was shown
above without using \(c_1\). For either row let \(\nu_i\)
be its actual contact. Then
\(l_i\nu_i=V_i\cdot n_i\le 1/\sqrt{C^{\rm old}_{ii}}\)
by the nonpositive old off-diagonal entries and the
representation of \(R_i\) on retained normals. In the
pure-five branch use \(\nu_n>1,\nu_5>1.022\), and in
the complement use \(\nu_i\ge1/2\). Expanding
\(V_i\cdot n_i\) in terms of the neighbouring axes gives
the displayed comparisons.

## Cutting off the last label in connected \(B_9,B_{10}\)

Now allow **every** first contact. At the original farthest
vertex with \(|x|^2<1\), a finite label between \(n_n\)
and its opposite is below 600. In particular this bound does
not require a tie at the terminal double bond. It uses one
motion to the first quadrilateral and the exit estimate
on a dihedral face. The cutoff is deliberately coarse.

### A large last label fixes the centre direction

Use \(m=n-1,\ p_i=e_1+\cdots+e_i\) and the notation for
the last opposite above, \(c_n=Rp-a p_n-\sqrt2 b p_j\).
By deletion of \(n\) the optional \(b\) is simple at
\(1,2,m-1,m\) or double at \(1,m\). Suppose
\[
 a=\cos\theta,\qquad \theta=\pi/L,\qquad L\ge600,\qquad
 \sigma=\sin\theta .
\]
The projected normal \(c_n+a n_n=Rp-V\) has
\(V=a p_m+\sqrt2 b p_j\). Write \(P=|V|\), so
\(P^2-R^2=\sigma^2\). On the face defined by the two
walls, of dimension seven or eight, use the version of
(7) with \(f=1-3\tan^2\theta\). This requires only
\(b_{n-2}\ge .607\), and gives for the norm \(r\)
of the projection of \(p-x\) on their normal span
\[
 r\le\frac{\sqrt{.393}\sqrt{1-f}}{1-\sqrt{.393f}}
       <3\tan\theta.
\]
Thus \(x\cdot V\ge R-\sigma r\). With \(P,R>2.828\)
this implies
\[
 1-x\cdot V/P\le\frac{\sigma^2}{P(P+R)}
                   +\frac{\sigma r}{P}<1.125\sigma^2 .
\]
Define \(W\) by normalizing \(p_m+\sqrt2 b p_j\).
The change on normalizing two nonzero vectors is bounded
by twice the change in the vectors divided by the first
norm. Consequently
\[
               |x-W|<1.5\sigma+2(1-a)/a<.008 .          \tag{11}
\]

We may assume the first wall is not a pure five by (10).
The [early comparison](compact_moved_analytic.md#separating-the-ends)
gives projection norm at least .6435 or .730 on the first
two or three coordinates, respectively. The corresponding
norms for \(W\) are at most .629 and .705 when \(b=0\),
\(j=m-1,m\), or \(j=1,\ b=1/2\). This follows by summing
the squares of its first coordinates. We are left with
two possible vectors before normalization,
\[
        (2,1,\ldots,1,0),\qquad
        (1+1/\sqrt2,1+1/\sqrt2,1,\ldots,1,0).           \tag{12}
\]
Call these cases I and II. Write \(D_0=\sqrt{x_1^2+x_2^2}\).
By (11), \(x_1<.612,\ D_0<.711\). At the first wall any
extra contact would give \(x_1\ge\sqrt{\sqrt2-1}\)
from its edge tangent, so the wall is pure.

Suppose its contact has finite label \(l\), of weight
\(\beta=\cos(\pi/l)\). Then \(l\ge7\) and
\[
  X_2\ge\sqrt{\frac{1-\tan(\pi/l)}{1+\tan(\pi/l)}} .
\]
At ten this exceeds .713, so \(l=7,8,9\).
In case II of rank ten, \(X_2<.6825\) by (11)
while the lower bound at nine exceeds .6827.
For the remaining choices consider
\[
 -c_1\cdot c_n=
 \sqrt{(2\beta^2-1)(na^2+2\sqrt2 jba+2jb^2-1)}
                    -\sqrt2\beta(a+\sqrt2 b).
\]
The following intervals result from \(.99998<a<1\)
and \(.90096<\cos(\pi/7)<.90098\),
\(.92387<\cos(\pi/8)<.92389\),
\(.93968<\cos(\pi/9)<.93971\).

| case | \(n\) | \(l\) | interval |
|---|---|---|---|
| I | both | 7,8,9 | \((.05,.40)\) |
| II | 9 | 7,8 | \((.52,.68)\) |
| II | 9 | 9 | \((.73,.76)\) |
| II | 10 | 7 | \((.64,.67)\) |
| II | 10 | 8 | \((.77,.80)\) |

Each is an open gap. Thus the first contact must be dotted.

### Moving across the first two axes

The first two opposites are distinct. Every point of the
two-axis polygon has hyperbolic cosine from \(p\) at most
\((1+D_0^2)/(1-D_0^2)<3.06\).
Its initial correlation is \(1/\sqrt2\). Disjoint projected
sides or a projected negative product at least \(1/2\)
would require a cosine at least
\(\sqrt3(1+\sqrt2)\), by the
[two-side construction](compact_moved_analytic.md#the-terminal-polygon-with-distinct-opposites).
The first opposite is unchanged by clearing the retained
walls. Therefore any positive projected product magnitude
would be at least \(1/2\). The sides meet orthogonally.
The [endpoint inequality](compact_moved_analytic.md#reading-the-other-three-angles)
with \(C<3.06,\ K\ge2/3\) gives endpoint cosines below
\(1/2\). In particular \(c_2\) misses \(n_1\), since the
first old normal is unchanged by the projection.

On deleting two the retained \(B_{n-2}\) permits only a
simple at three. If present, the weight at two is at least
\(1/\sqrt2\) by the affine branch and cycle tests.
The cosine on axis two would be at least
\(2(1/\sqrt2+1/2)/\sqrt{1/2}>3.06\). Thus \(c_2\) is
pure as well. At the opposite vertex \(q\) of the
quadrilateral the old \(B_{n-2}\) is detached. Writing
\(t=T_1\), the two wall equations give \(T_1T_2=1/\sqrt2\)
and
\[
 q=C\big(p-t e_1-(1/t-t)e_2\big),\qquad
 C=(3-2t^2-1/t^2)^{-1/2}\ge1+\sqrt2 .
\]

In case I \(D_0<.683\), so
\[
 F(q)\ge C-.683\sqrt{C^2-1}>.91
\]
by the lower bound on \(C\). In case II the first two
coordinates of \(W\) are equal and below .497. Hence
\[
 F(q)>C(1-.497/t-.008)>.88 .
\]
For the second inequality \(C<3.06\) forces \(t>.75\).
On the intervals \((.75,.775],(.775,.8],(.8,1)\)
use \(C>2.73,\ C>2.519,\ C\ge1+\sqrt2\), respectively.

At \(q\) one of the first four bonds of \(B_{n-2}\)
must have distinct opposites, since no wall can close five
directions. For this bond of local index \(i=1,2,3,4\)
put
\[
 K_i=\sqrt{i/(i+1)},\qquad
 \eta_i=\sqrt{(1-K_i)/(1+K_i)},\qquad
 \lambda_i=\sqrt{1-\eta_i^2}.
\]
Construction (3) gives a feasible displacement at least
\(\lambda_i\) in the local two-axis cone. Use the point
with displacement \(\lambda_i\) by convexity of the segment.
The cone lies on the original coordinates \(3,\ldots,i+3\).
The same functional \(F\) and (11) now require
\[
 F(q)\le\eta_i+\lambda_i\left(.008+\sqrt{(i+1)/D}\right),
 \qquad D=\begin{cases}11&\text{I},\\ 9+2\sqrt2&\text{II}.
 \end{cases}
\]
Here \(D\) is a lower bound on the squared length of the
vector in (12). For all four indices the right sides are
below .901 and .877, respectively. This contradicts both
lower bounds and proves the cutoff.

### The neighbouring dotted interval

The same proof excludes \(1<a\le1+10^{-9}\). Indeed
\(c_n+a n_n=Rp-V\) is now timelike, with all chamber
inequalities satisfied. Its product with \(c_n\) is
\(1-a^2\), that with \(n_n\) vanishes, and all remaining
ones are nonpositive by acuteness. Thus
\[
 x\cdot V\ge R-\sqrt{a^2-1},\qquad
 |x-W|\le\sqrt{2\sqrt{a^2-1}/P}+2(a-1)/a<.006 .
\]
The pure first five is again excluded in this interval.
For \(j=1\) and \(j=2\) in rank nine use \(G(a)<0\).
In rank ten use \(G(a)<0\) at one and \(0<G(a)<1/2\)
at two. For the remaining contacts the unbounded-label
rows of the table for \(G\) give the same strict intervals
using endpoints \(1,1+10^{-9}\). In the omitted rank-ten
case \(j=m,\ b=1/\sqrt2\), use \(C_n>19\) as before.
The table for (12) likewise has the same strict intervals
on \([1,1+10^{-9}]\). Every remaining step uses only
(11) and the first contact. Consequently the actual weight
in the dotted branch is separated from one on both sides
of the chain.

## Uniform bounds on the connected \(B_9,B_{10}\) chart

Use the original centre at full cap \(E<1\). The following
estimates bound all the edge lengths in this chart, including
the case of a common opposite at the last two nodes.

### Both ends at once

Suppose a unit \(W\) satisfies \(x\cdot W\ge l\) and
\(W\cdot U_i\le k<l\), where \(0\le k<1\). Then
\[
 X_i<M(k,l):=kl+\sqrt{(1-k^2)(1-l^2)}
\]
by resolving along \(W\) and using \(|x|<1\).
As before write \(m=n-1\). There exists a unit direction
in the cone on \(U_m,U_n\) with
\[
 x\cdot W\ge l,\qquad l=.768,\ .780
       \quad(n=9,10\ \text{respectively}).
\]
For distinct terminal opposites the comparison (3) at
\(K=\sqrt{m/n}\) gives even \(x\cdot W>.84\).
For a tie use \(W=U_m\) and the
[common-opposite calculation](compact_moved_analytic.md#a-common-terminal-opposite)
before applying any energy cap. With \(a,b,j\) from the
last wall above, it gives
\[
 C_m^2=
 \begin{cases}
 ma^2/(1-a^2) & b=0,\ a\ge c,\\
 2m(b+a/\sqrt2)^2/(1-a^2) & j=m,\ a,b\ge1/2,\\
 2m(a/\sqrt2+(m-1)b/m)^2/(1-a^2-(m-1)/(2m))
    & j=m-1,\ a=b=1/2 .
 \end{cases}
\]
These give \(C_m>3.89,4.12\), respectively, and hence
the stated bounds. Since \(W\) is constant on its first
\(m\) coordinates, one may take \(k=\sqrt{i/m}\) for
each \(i<m\) with \(k<l\).

Conversely the [early comparison](compact_moved_analytic.md#separating-the-ends)
gives a direction supported on the first \(j\) coordinates
with
\[
 (j,l)=(2,.6435),\ (3,.730),\ (4,.786)
\]
according as the first wall is neither a lone seven nor
a lone five, a lone seven, or a lone five. Thus use
\(k=\sqrt{j/i}\) when \(i>j\) and \(k<l\). For the last
axis in the lone-five branch use (10) as well. Substitution
in \(M\) gives the following strict upper bounds.

| Rank | \(X_1\) | \(X_2\) | \(X_m\) | \(X_n\) | \(C_m\) | \(C_n\) |
|---|---|---|---|---|---|---|
| 9 | .872 | .940 | .994 | .981 | 167 | 53 |
| 10 | .851 | .921 | .986 | .974 | 71 | 38 |

Here and below \(C_i\le(1+X_i^2)/(1-X_i^2)\). Thus the
[finite and dotted first-contact bounds](#the-other-long-end-contacts-in-connected-d_9d_10)
apply unchanged in type \(B\). Indeed the same spatial
formula holds at the first wall, and the proof of (7) and
(8) only requires the two walls and the face comparison.
At the last wall \(a\le C_n/\sqrt n\), giving \(a<18,13\).
For a tie \(C_m\ge\sqrt m\cot(\pi/L)\) for the finite
label \(L\) at \(n\). This gives the stronger cutoffs
\(L<200,80\), respectively.

### The lower endpoint on a pure first five

In this paragraph use also the
[unit wall bound](compact_marked_wall.md) and the radius
estimates in dimensions six through eight proved above.
We claim
\[
         X_n>.845,\ .850\qquad(n=9,10)
                                                        \tag{12a}
\]
on the branch of (10). Here \(a>1\). A further contact
other than \(j=1,\ b=1/2\) gives \(C_n>6.55,6.97\)
respectively, by the formula for \(C_n\), proving (12a).
For the remaining cases put \(D=\sqrt n\,a\). We have
\[
       D X_n=R-\sqrt2 b\sum_{i\le j}x_i-F(c_n).
\]
Write \(w=c^2\). When \(c_n\) has a simple bond to
exactly one of \(n_1,c_1\) and is perpendicular to the
other, the three walls form \(H_3\). Projection off
these normals gives
\[
  F(c_n)<\sqrt{(1-b_{n-3})\big(1-1/(4(1-w))\big)}<.335 .
\]
Indeed their face is Coxeter, the squared normal projection
is below \(1-b_{n-3}\), and the indicated factor is the
Schur complement on clearing \(n_1,c_1\). All distances
are positive. This is the [face comparison](compact_face_distances.md#a-distance-matrix-for-each-heavy-pair).

With \(b=0\) one has \(R=\sqrt{D^2-1}\). In rank nine,
\(G(1)>0,\ G(1.10)<1/2,\ G(1.45)<1/\sqrt2\).
At \(G(a)=1/2\) use \(D>3.30\) and the \(H_3\) bound.
Otherwise \(D>4.35\) and use \(F(c_n)<.55\). In rank ten,
\(G(1)>1/2,\ G(1.25)<1/\sqrt2,\ G(1.65)<1\).
For a finite bond use \(D>1.25\sqrt{10}\) and the Coxeter
face on \(c_1,c_n\), giving
\(F(c_n)<\sqrt{(1-b_8)/2}<.354\).
For a dotted bond use \(D>1.65\sqrt{10}\) and \(F(c_n)<.55\).
In each case \((R-F(c_n))/D\) exceeds the claimed bound.

For \(j=1,\ b=1/2\), the increasing function \(G\) is
negative at \(1.30,1.15\) respectively, and below \(1/2\)
at \(1.65\) in both ranks. A positive \(G(a)\) thus implies
\(C_n>6.95\). If \(G(a)=0\), use the \(H_3\) bound again.
Here \(R^2=D^2+\sqrt2 a-1/2\), so \(R>D+.15\) already
at the lower bounds on \(a\) and hence throughout. Finally
\(x_1<T_1<.486\) by interiority at \(c_1\). Thus
\(X_n>1-(.335+.344-.15)/D\), completing (12a).

### A single scale bound for every axis

We show \(|x-U_i|>.01\) for every \(i\). If this fails,
every unit direction with lower bound \(l\) above must
have scalar product at least \(l-.01\) with \(U_i\).
The terminal direction excludes \(i\le4\) in rank nine
and \(i\le5\) in rank ten. The early direction excludes
\(i\ge5,6,7\) respectively in its three cases, since
\(\sqrt{2/5}<.6335,\ \sqrt{3/6}<.720,\ \sqrt{4/7}<.776\).
On the pure-five branch (12a) excludes \(i\le6\) by
\(U_i\cdot U_n\le\sqrt{6/n}\).

It remains to consider \(n=9,\ i=5\) and a lone seven
at one. Here \(\sqrt{5/8}<.791\), so distinct terminal
opposites are impossible. In the common-opposite formulas
all cases give \(C_m^2\ge24\), hence \(X_m>.812\),
except \(b=0,\ a=c\) and \(j=m,\ a=b=1/2\).
In the first case, putting \(\beta=\cos(\pi/7)\), the
negative product of \(c_1,c_n\) would be
\[
 \sqrt{(2\beta^2-1)(9c^2-1)}-\sqrt2\beta c\in(.71,.72),
\]
a gap. In the second let \(d=(1+\sqrt2)/2\). Then
\[
 F(c_n)\ge \sqrt{8d^2-3/4}-d\sqrt5-.01\sqrt{8d^2+1/4}
       >.56
\]
by comparison with \(x=U_5\). This contradicts the unit
wall bound.

Consequently \(X_i<.99995\) because
\(|x-U_i|^2<2(1-X_i)\). In unscaled wall coordinates
\(c_i=s_i p-v_i\) put \(A_i=v_i\cdot U_i\),
\(q_i=|v_i-A_iU_i|^2\). We obtain
\[
 C_i=A_i/\sqrt{1-q_i}<20000,\qquad
    l_i=1/A_i>1/20000,\qquad
    T_i^2<1-1/20000^2 .
\]
In particular the last two inequalities give a linear
lower bound on \(L_i\) and a linear upper bound on the
diagonal time moment \(A_{ii}\) after multiplication
by the corresponding mass. These hold for every
connected \(B_9,B_{10}\) occurrence at the original
farthest vertex, without a label cutoff in the hypothesis.

### All remaining walls on the pure-five branch

In the branch of (10), **every pair of directions among
\(5,\ldots,n\) has distinct opposites**. Every opposite
there has a positive contact at its own node. The only
one-contact walls there have dotted weights. At six even
with other contacts the weight exceeds \(1.10\).

We already have the result at five and at \(n\). A lone
weight \(u\) at a stem position \(i=6,\ldots,m\) must
exceed \(1/2\) by the affine branch test. The product
\[
         h\sqrt{2iu^2-1}-2cu
\]
excludes every finite choice for \(i=6,7,8\) by the
[stem calculation](#the-pure-label-five-wall-at-the-long-end).
At \(i=9\) a double gives an affine \(4,4\) path.
For \(c\le u\le1\) the product lies in \((.51,.68)\)
by monotonicity. A single contact always closes its own
axis, so it must be at the released node.

Now suppose two stem positions \(6\le i<j\le m\) close
on the same wall. As in the fork calculation there are
exactly two contacts, one weakly before \(i\) and the
other weakly after \(j\). On deleting \(i\) the right
component is \(B_{n-i}\) of rank at least two. The right
contact is simple at \(i+1\), or simple at \(n\) if
\(n-i=2,3\). Its cost is at least \(1/2\).

If there were a contact strictly to the left of \(i\),
its retained cost would force a simple bond at one or
\(i-1\). The pair with \(i+1\) gives an affine cycle.
For a right contact at \(n\), the cost \(3/4\) when
\(n-i=3\) is too large. Thus \(i=m-1,\ j=m\).
A left contact at one gives the affine path at \(n\).
At \(i-1=m-2\) deletion of \(m\) gives cost
\((m-2)/m+1/4\ge1\).

This leaves the left contact at \(i\). If the right
contact is at \(i+1\), then \(j=i+1\) and the left
contact is a double by the cycle test and deletion of
\(j\). The product gaps already used for the fork cover
\(i=6,7\). For \(i=8\) the same formula gives
\[
 h\sqrt{16(1/\sqrt2+1/2)^2-1/2}
            -2c(1/\sqrt2+1/2)\in(.70,.706).
\]
If the right contact is at \(n\), deletion of \(j\)
retains at least \(1/4\) on the right and forces the
weight at \(i\) to be simple. Indeed even a double
would cost at least \(i/(i+1)\). For
\(d=(1+\sqrt2)/2\) the product is now
\[
             h\sqrt{i d^2+(n-i)/4-1}-kd\in(.23,.49)
 \qquad (n-i=2,3,\quad n=9,10).
\]
This excludes all ties.

To see positivity at the released node suppose its
weight vanishes. For deletion of \(6\le i<m\) two
contacts left and right give the same cycle or affine
path as above, except for the possible pair at \(i-1,n\)
when \(i=m-1\). This pair is simple on both sides and
is excluded by the last product formula with \(i-1\)
in place of \(i\). For deletion of \(m\) the right
contact at \(n\) has weight at most \(1/\sqrt2\) by
the left cost. A double gives an affine \(4,4\) path.
For a simple only the two ends on the left are possible,
giving the affine terminal path or the same product
formula at \(m-1\).

**The sixth weight.** Write \(v_6=\mu\omega_6+\delta
\omega_j+\epsilon\omega_l\) with the last two contacts
optional on the left and right. Put
\[
 B=\mu+j\delta/6+r,\quad
 q=\delta^2j(6-j)/3+q_R,\quad
 \eta=2c(1-j/6)\delta,\qquad
 \lambda=h\sqrt{12}-2c<.308 .
\]
On the right \((r,q_R)\) is \((0,0),(1/2,1/2)\) or,
only in rank nine, \((1/(2\sqrt2),3/4)\). On the left
only a simple or an end double is possible. The negative
product with the first wall satisfies
\[
       g=h\sqrt{12B^2+q-1}-2cB-\eta<.308 B-\eta .
\]
For \(g>0\) this yields
\[
    \mu>\frac{.5}{.308}-\frac12+
       \left(\frac{2c(6-j)}{6(.308)}-\frac j6\right)\delta
        >1.12 ,
\]
as the coefficient is positive even at \(j=5\).

For \(g=0\) a left contact is necessary. With neither
extra this follows from the one-contact proof. With only
a right contact, even \(\mu=1/2\) gives \(g>0\).
At \(j=1,2\), the inequality
\(\mu>\eta/.308-j\delta/6-r\) gives \(\mu>1.5\), using
\(r=0\) at two. At \(j=3,4\) the weight is simple and
\(r=0\). At three, \(g(1.10)<0\) by substitution.
At four, \(g(1/2)<0<g(1/\sqrt2)\). At five both
possible left weights give \(g(1/2)>0\) even with
no right contact. Here \(g\) increases with \(\mu\)
and also when a right contact is added. Thus
\(\mu>1.10\) in all cases. Moreover
\[
 C_6=\sqrt{12}B/\sqrt{1-q}>5.62,\qquad
 X_6>.835,\quad T_6>.984 .
\]
For the first inequality use \(B>.5/.308\) for \(g>0\)
or \(q\ge5/12,\ B>1.35\) for \(g=0\).

In the linear variables of (10) this strengthens the
distinctness and weight rows to
\[
\begin{aligned}
 \delta_{ij}&\ge p_4 &&(5\le i<j\le n),\\
 X_n&\ge u' p_4 &&(u'=.845,\ .850),\\
 X_6&\ge .835p_4,\quad T_6\ge .984p_4,\quad 2Y_6\ge .822p_4,\\
 1.10\sqrt{12}L_6+\sqrt{30}B_{65}+\sqrt{42}B_{67}
       &\le m_D+1.20\delta_{13}.
\end{aligned}
\]
The \(X_n\) row uses (12a). For the last row the
contact at six is positive even without the pure first
five. With no such contact, a lone retained simple
or double violates the native norm or affine tests.
Two retained contacts must both be simple, with the
right one at seven, giving an affine cycle. Thus one
may use \(\mu\ge1/2\) on the complement as in (10).

### A single finite exception at seven

Still under (10), at seven the own weight \(\mu\) is
dotted unless
\[
                     v_7=c\omega_7+\omega_3/2 .            \tag{13}
\]
This is a necessary alternative only. Write the optional
left weight as \(\delta\) at \(j\). On the right there are
only three choices. Denote absence by \(0\), a simple at
eight by \(S\), and a simple at \(n\) by \(N\). Their
contributions \((r,q_R)\) are
\[
        (0,0),\qquad(1/2,1/2),\qquad
        (1/(2\sqrt2),(n-7)/4).
\]
On the left, a simple at any position or a double at
one or six is possible by the retained cost. Use
\[
 B=\mu+j\delta/7+r,\qquad q=2j(7-j)\delta^2/7+q_R,\qquad
 g(\mu)=h\sqrt{14B^2+q-1}-2cB-2c(1-j/7)\delta .
\]
The last expression is the increasing negative product
with the first wall. The two sides can occur together
only for \(j=1,6,\ \delta=1/2,\ q_R=1/2\).

With \(d=1/\sqrt2,\ a_k=\cos(\pi/k)\), the following
are bounds for \(1/2\le\mu\le1\). In the left column
an unqualified position has weight \(1/2\).
The final column locates the only spectrum value inside
the interval by its preimage under \(g\).

| Left | Right | Range containing \(g\) | Preimage |
|---|---|---|---|
| none | \(S,N\) | \((0,d)\) | \(g=1/2\) in \((a_3,a_4)\) for \(S\), in \((a_4,a_5)\) for \(N\) |
| \(1,2\) or double at one | 0 | \(g<0\) | none |
| \(3\) | 0 | \(g<1/2\) | \(g=0\) at \(a_5\) |
| \(4,5\) | 0 | \((0,1/2)\) | none |
| \(6\) | 0 | \((0,d)\) | \(g=1/2\) in \((a_{12},a_{13})\) |
| double at six | 0 | \((0,d)\) | \(g=1/2\) in \((a_5,a_6)\) |
| \(1\) | \(S\) | \(g<1/2\) | \(g=0\) in \((a_8,a_9)\) |
| \(1\) | \(N\) | \(g<0\) | none |
| \(6\) | \(S\) | \((1/2,c)\) | \(g=d\) in \((a_5,a_6)\) |
| \(6\) | \(N\) | \((0,d)\) | \(g=1/2\) in \((a_3,a_4)\) |

For the strict entries compare \(h^2(14B^2+q-1)\) with
\((2c(B+(1-j/7)\delta)+z)^2\) at the stated endpoints
and target \(z\), using the cosine enclosures of (10).
For example at \(j=6\) with no right contact and
\(\delta=1/2\), the two values at \(a_{12},a_{13}\)
lie in \((.497,.499),(.5001,.501)\). At \(j=3\)
the equality follows from
\[
 h^2(14c^2+6c+1/2)=4c^2(c+1/2)^2 .
\]
The no-contact case on both sides was already excluded
for a finite weight. This proves (13).

In particular one need not add an indicator for (13) to
obtain the following row.
\[
 \sqrt{14}L_7+\sqrt{42}B_{76}+\sqrt{56}B_{78}
             \le m_D+1.28\delta_{13}+1.03 B_{73}.
\]
Indeed the left side before summation is
\(1+\sqrt{14}\,l_7(1-\mu)\). In (13),
\(B_{73}=(2\sqrt6/7)l_7\), enough for the stated
coefficient. Off the pure-five branch, a positive
\(\mu\) gives an upper bound of two as at six. With
\(\mu=0\), a lone contact fails the same norm and
affine tests, and the pair with \(S\) gives an affine
cycle. The pair at one and \(n\) gives the terminal
affine path. The only remaining possibility is \(N\)
with a simple at six in rank nine, when
\(\sqrt{14}l_7=1/(3/7+1/(2\sqrt2))<1.28\).

### A two-dimensional block for the dotted contacts

The weights at \(i=5,6,n\) give a joint restriction on
the two wall distances. It uses no new moment variables,
even without conditioning on the first contact. Set
\[
 r_i=|\omega_i|,\quad
 \begin{aligned}
 P_i&=m_D-\sqrt{i(i-1)}B_{i,i-1}-\sqrt{i(i+1)}B_{i,i+1},\\
 f_i&=(2\sqrt i X_i-\sqrt{i-1}X_{i-1}-\sqrt{i+1}X_{i+1})/\sqrt2
 \end{aligned}
 \qquad(i=5,6)
\]
and \(P_n=m_D-\sqrt{n(n-1)}B_{n,n-1}\),
\(f_n=\sqrt n X_n-\sqrt{n-1}X_{n-1}\).
Write \(D_i=r_i(T_i-X_i-z_i+.14 f_i)\).
The proposed SDP constraint and its LP tests are
\[
 \begin{pmatrix}
     P_i+r_i L_i&D_i\\
     D_i&P_i-r_i L_i+\delta_{13}
 \end{pmatrix}\succeq0,\qquad
 (1+t^2)P_i-(1-t^2)r_i L_i-2tD_i+\delta_{13}\ge0
                    \quad(t\ge0).
\]

To prove this, evaluate all terms at a single occurrence.
Put \(\nu=-n_i\cdot c_i\), \(s=P_i=r_i l_i\nu\),
\(u=r_i l_i\). Then \(f_i=F(n_i)\) and
\(D_i=uF(c_i)+.14r_i F(n_i)\). The expression for \(s\)
is obtained by expanding \(r_i V_i\cdot n_i\) in the old
axes. Write \(l_i^{-1}=r_i(\nu+\rho)\). The correction
\(\rho\ge0\) is below \(1.10\) by the retained contact lists
at these three positions. At five and six one may use
\((i-1)/(i\sqrt2)+1/2\), at \(n\) use \((n-1)/n\).

On the pure-five branch \(l_i\nu=\nu/(r_i(\nu+\rho))>.14\),
using \(\nu>1.022,1.10,1\) at \(5,6,n\) respectively.
The timelike normal \(c_i+\nu n_i\) satisfies all chamber
inequalities. Its products with the two defining normals
are \(1-\nu^2\) and zero, and acuteness checks all other
walls. Normalize and apply \(F\le1\) to obtain
\[
     0\le D_i\le u(F(c_i)+\nu F(n_i))
               \le u\sqrt{\nu^2-1}=\sqrt{s^2-u^2}.
\]
This proves the block when \(\delta_{13}=0\).

On the complement \(\nu\ge1/2\) and
\(.31<s=\nu/(\nu+\rho)\le1\). The marked bound gives
\(D_i\le .55u+.14\) since \(r_i F(n_i)\le X_i<1\)
by inverse positivity. It suffices to prove
\[
        u-s+\frac{(.55u+.14)^2}{s+u}\le1 .
\]
If \(\nu\ge1/\sqrt2\), use \(0\le u\le\sqrt2 s\).
The expression is convex in \(u\) at fixed \(s\), so
the two endpoints suffice. At either endpoint it is
convex in \(s\), and substitution of \(.31,1\) gives
values below .77. If \(\nu=1/2\) an extra contact is
necessary to break the affine branch through
\(n_{i-1},n_i,\ldots,n_n,c_i\) at five or six, or
the affine terminal path at \(n\). Thus \(\rho\ge1/(2\sqrt2)\).
Indeed on the stem the contact must be at the preceding
node or on the right, and at \(n\) it must be at least
as far along as \(n-3\). Now \(u=2s,\ .31<s<.59\);
the two endpoints give values below .95.
This proves the correction by one in the last diagonal
entry. Summation gives the block, and testing against
\((-t,1)\) gives the linear rows.

The first wall gives the same block in **both \(B_n,D_n\)**.
Use
\[
 r_1=\sqrt2,\quad P_1=m_D-\sqrt2 B_{12},\quad
 f_1=\sqrt2 X_1-X_2,\quad D_1=\sqrt2(T_1-X_1-z_1+.47 f_1)
\]
and replace \(\delta_{13}\) by \(.318(m_D-\delta_{12})\).
For the dotted first contact \(\rho=0,1/2\) gives
\(l_1\nu>2/(3\sqrt2)>.47\).
For every finite first contact the pair \(c_1,n_1\)
defines a Coxeter face of dimension \(n-2\), since
the label is at least four. Thus the norm of the
projection of \(p-x\) on the pair is at most
\(\sqrt{1-b_{n-2}}\le\sqrt{.30}\).
Set \(a=\max(s,.47\sqrt2)\). By positivity of \(F(n_1)\)
and Cauchy,
\[
    D_1^2\le F(u c_1+a n_1)^2
          \le .30\big(u^2-s^2+(a-s)^2\big).
\]
At \(\rho=0\), \(s=1\) and \(u\le1/c\). At
\(\rho=1/2\), \(s\ge2-\sqrt2\) and
\(u-s\le(1-1/\sqrt2)/(1/2+1/\sqrt2)<.243\).
Hence in both cases \(s+u>1.17,\ a-s<.080\), giving
\[
    u-s+D_1^2/(u+s)<1.30(.243)+.30(.080)^2/1.17<.318 .
\]

At seven in type \(B\) use the same stem formulas with
.12 in place of .14 and the diagonal correction
\(1.82\delta_{13}+1.34 B_{73}\). Indeed
\(\rho\le6/(7\sqrt2)+1/2<1.11\), so a dotted weight
gives \(l_7\nu>.12\). In (13), \(s=c/(c+3/14)>.12\sqrt{14}\).
The same face argument gives \(D_7^2\le .30(u^2-s^2)\),
so the necessary correction is at most
\[
       1.30(u-s)=1.30(1-c)\sqrt{14}\,l_7<1.34B_{73}.
\]
On the complementary first branch the convex endpoint
test at five and six still works when \(\nu>0\), since
\(s>.31\) and the coefficient on \(f_7\) decreases.
At \(\nu=1/2\) the preceding affine branch again forces
\(\rho\ge1/(2\sqrt2)\). For \(\nu=0\) the exceptional
pair identified after (13) gives \(s=0,\ 1<u<1.28\),
and \(u+(.55u+.12)^2/u<1.82\) by convexity.
