# The seven ridge edges at an exceptional triangle

Assume the remaining [second order-nine branch](compact_order_nine_branch.md)
at a marked \(D_9\) diameter endpoint. Let \(y\) be any vertex maximizing
\(F\) on the ridge \(R\) of \(N,W\), and let \(S\) be its seven other
incident walls. The argument below gives the following restrictions.

* Each ridge facet \(U\) missing \(y\) satisfies \(-y\cdot U>.998\),
  with at most one exception. That exception closes an isolated
  singleton of \(S\) and its distance from \(y\) is determined exactly.
* The spherical diagram \(S\) has at most three connected components.

These restrictions leave the lower component counts open. They use
the same marked vector as the linked proof, including its original-wall
height bound and the radius estimate for compact Coxeter seven-faces.
All terminating decimals below denote rationals.

## The original chamber and the ridge

Write \(L=\operatorname{span}(N,W)\), \(s=\sin(\pi/9)\),
\(g=\cos(\pi/9)\), \(M=1/(2s)\), \(h=\sqrt{M^2-1}\).
Keep \(F(Y)=-rq\cdot Y\) with \(r=\operatorname{sech}d(p,q)\).
Put \(P=\|\Pi_L(rq)\|\) and \(A=F(y)\).
The angular exclusion starting at (1) in the linked proof uses only
the stated upper bound on \(P\), regardless of the configuration at
\(y\). Thus, with \(v=\sqrt{1-3s^2}/g\), we have
\[
 P>\frac{\sqrt{1-v^2}}{\sqrt5-v}>.37334,\qquad
 A\ge\sqrt{5(P^2+r^2)}>.8347.
\]
The exceptional wall has the form \(T=h y+M u\), with \(u\) a unit
vector in \(L\). This follows from the contacts \(1/2,0\) with the
pair and orthogonality to \(S\). Hence
\[
 .42\ge F(T)\ge h A-M P\ge(h\sqrt5-M)P>.344 .
\]
Write \(rq=A(y+X)+\Pi_L(rq)\) with \(X\in\operatorname{span}S\).
It follows that
\[
 E=\|X\|^2=1-\frac{P^2+r^2}{A^2}
 \le 1-\left(\frac{hP}{.42+MP}\right)^2<.831 .                 \tag{1}
\]
For example, \(1.4619<M<1.462\), \(1.0663<h<1.0664\).

All ridge facets have original unit normals perpendicular to \(L\),
as in the [ridge projection argument](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge).
For one missing \(y\) write \(U=b y+u_U\),
\(u_U\in\operatorname{span}S\), \(b>0\).
Let \(n_i\) be the normals in \(S\), \(G\) their Gram matrix,
\(C=G^{-1}\), \(d_i\) the inward unit edge directions of \(R\)
at \(y\), and \(\beta_i=-U\cdot n_i\). Then
\[
 u_U=\sum_i\beta_i\sqrt{C_{ii}}\,d_i,\qquad
 1+b^2=\beta^{\mathsf T}C\beta,\qquad d=-T\cdot U=hb .
\]
Finite orders at least four for \(d\) are excluded by
\(F(T)\le1/\sqrt{10}\) from (3) in the linked proof.
Parallelism is excluded by compactness. Thus either
\(b=b_0=1/(2h)\) or \(d>1\). In the latter case (4) there,
in both orders, gives
\[
 b\ge\frac{1}{h\sqrt{1-F(T)^2}}>.998,\qquad
 F(U)\le f(b)=\sqrt{1-\frac1{h^2 b^2}}-\frac{.344}{hb}.       \tag{2}
\]

## Classification when \(b=b_0\)

In this case
\[
 K=\beta^{\mathsf T}C\beta=1+\frac1{4h^2}
   =\frac34+\frac g2=\frac14+\cos^2(\pi/18).
\]
The identity follows by \(8g^3-6g-1=0\). The degree of \(K\)
over the rationals is three since \(2g\) satisfies the irreducible
cubic \(x^3-3x-1=0\).

We record the small inverse diagonals used below. In a connected
spherical diagram of rank \(n\) every inverse diagonal is at least
\(2n/(n+1)\). In fact the diagram is a tree, and eliminating the
branches at the chosen node gives the reciprocal of
\(1-\sum c_j^2 D_j\), where \(c_j\ge1/2\) are the incident contact
magnitudes and \(D_j\) the inverse diagonals at the branch roots.
Induction gives the bound since
\(\sum n_j/(n_j+1)\ge(n-1)/n\) for the branch sizes \(n_j\).
Two or more branches already give an inverse diagonal at least two.
A multiple bond also gives at least two at its endpoint and this
lower bound propagates back along any simple path by the same
recursion. Thus diagonals below two occur only at ends of simple
paths, including singletons.

As \(1.2198<K<1.2199\) and \(C\) is entrywise nonnegative, any
contact \(\beta_i>1\) must be alone and at an isolated singleton.
We show this is the only possibility. Suppose all contacts are
finite. An active component of \(S\) containing an order at least
seven would have to be a dihedral pair, by positivity of every
three-node path. Its cost would be at least
\(1/(4\sin^2(\pi/7))>K\). The active inverse matrices therefore
have entries in \(\mathbb Q(\sqrt2,\sqrt3,\sqrt5)\).
If all contacts also had orders at most six, \(K\) would lie
in that field, impossible by its degree. There is exactly one
\(\beta_i=\cos(\pi/l)\) of order \(l\ge7\), since two already
cost more than \(K\).

If alone, this contact requires \(C_{ii}\le K/\cos^2(\pi/7)<1.504\).
The only possible diagonals are \(1,4/3,3/2\).
The first gives too small a cost. For \(4/3\) the required order
lies strictly between 10 and 11, and for \(3/2\) strictly between
7 and 8. With another contact, \(i\) must be isolated since
\((4/3)\cos^2(\pi/7)+1/4>K\).
The remaining allowance is less than .409, so just one simple
contact \(j\) remains, with \(C_{jj}<1.636\).
For \(C_{jj}=8/5\) or \(3/2\), the number \(K-C_{jj}/4\)
lies strictly between \(\cos^2(\pi/7)\) and \(\cos^2(\pi/8)\).
For \(4/3\) it lies strictly between the values at orders 9 and 10.
This leaves \(C_{jj}=1\) and \(l=18\). But the two isolated contacts
would give
\[
 .39<b_0 A=F(U)+\beta_i F(n_i)+\tfrac12 F(n_j)
 \le\sin(\pi/18)/\sqrt5+.21<.29
\]
by the order-18 pair bound. This proves the classification.

Consequently the exceptional facet, if present, has the form
\[
              U_0=b_0 y+a d_i,\qquad a=\sqrt K ,
\]
with \(i\) isolated. It closes axis \(i\) since replacing \(n_i\)
by \(U_0\) gives a spherical diagram. Here and below a spherical
replacement gives the actual vertex by the
[strict projection argument](compact_high_second_hub.md#the-wall-closing-the-hub).
Two distinct such facets are impossible since for different singletons
their product magnitude would be \(b_0^2\in(0,1/2)\).

## Edge comparisons

Put \(X_j=X\cdot d_j\). For the actual facet \(U\) closing axis \(j\)
let
\[
 B=\beta_{-j}^{\mathsf T}G_{-j}^{-1}\beta_{-j}<1,\qquad
 D=u_U\cdot d_j=\sqrt{1+b^2-B}.
\]
The subscript \(-j\) deletes position \(j\).
Writing \(\ell_j\) for the edge length, incidence and comparison
with \(F(y)\) give
\[
 \sinh\ell_j=\frac{b}{\sqrt{1-B}},\qquad
 t_j=\tanh\ell_j=\frac bD,\qquad
 X_j\ge J(t_j)=\frac{t_j}{1+\sqrt{1-t_j^2}} .                 \tag{3}
\]
For \(b>.998\), a positive \(B\) is at least \(1/4\), giving
\(X_j>.456\). If \(B=0\), the same conclusion follows from
\[
 X_j=\frac{b-F(U)/A}{\sqrt{1+b^2}}
 \ge\frac{b-\min(.42,f(b))/.8347}{\sqrt{1+b^2}} .
\]
Indeed the expression using .42 increases and exceeds .456
at \(b=1.23\). On \([.998,1.23]\) the expression using \(f\)
decreases since \(f<.42\) and
\[
 f'(b)=\frac{1/\sqrt{h^2 b^2-1}+.344}{hb^2}>.9,
 \qquad (1+b^2)f'(b)>.8347+b f(b).
\]
If \(U_0\) is absent, four components are therefore impossible,
since their spans are mutually orthogonal and \(4(.456)^2>.831\).

For later use, when the actual closers \(U_j,U_k\) are distinct,
\[
                         d_j\cdot d_k\le t_jt_k .              \tag{4}
\]
Indeed \(u_{U_j}-D_j d_j\) is a nonpositive combination of the
retained normals by inverse positivity. Its product with \(u_{U_k}\)
is nonnegative, and the corresponding residual for \(k\) has
nonnegative product with \(d_j\). Thus
\(D_j D_k(d_j\cdot d_k)\le u_{U_j}\cdot u_{U_k}\le b_j b_k\).

## When the isolated singleton is present

Now suppose \(U_0\) exists. Put \(x=X_i\) and
\(t_i=b_0/a\in(.424,.425)\), so \(x\ge b_0/(a+1)>.222\).
Take any \(j\ne i\), and use the notation above for its closer.
Then \(e=-U_0\cdot U=b_0 b-a\beta_i\) is zero or at least \(1/2\).

* If \(\beta_i>0\), then \(b\ge ah\), \(B\ge1/4\).
  When \(B\ge1/2\) or \(e\ge1/2\), (3) gives \(X_j>.528\)
  (in the latter case \(b\ge(a+1)h\)).
  Otherwise \(\beta_i=1/2\) is the sole retained contact and
  \(b=ah,\ B=1/4,\ D=M\). This gives \(X_j>.505\), and
  \(U=ah\,y+\tfrac12 d_i+M d_j\). If it also closes \(k\ne i,j\)
  with \(X_k\le.528\), the same argument forces the displayed form
  with \(d_k\) replacing \(d_j\), which is impossible.
* If \(\beta_i=0\), then \(e>0\). For \(e\ge1/\sqrt2\)
  one has \(b\ge\sqrt2 h\) and \(X_j>.528\).
  For \(e=1/2\), \(b=h\). If \(B=0\), (2) gives \(F(U)<.18\)
  and \(X_j>.528\). Otherwise \(t_j\ge h/\sqrt{h^2+3/4}>.776\)
  and \(X_j>.475\). If \(X_j\le.528\), then \(t_j<.83\).
  In the plane retaining all of \(S\) except \(i,j\), the point
  with Klein coordinates \(t_i d_i+t_j d_j\) is the vertex
  replacing both of these old normals by \(U_0,U\). Indeed this
  vector has squared norm less than one and adding it to \(y\)
  gives zero products with all nine proposed normals. The normals
  are independent by testing against \(d_i,d_j\), hence spherical.
  The point with coordinates \(t_i d_i+.776d_j\) belongs to the
  segment from the singleton endpoint to that vertex. Comparing
  its \(F\) with \(A\) gives
  \[
           .425x+.776X_j\ge 1-\sqrt{1-.424^2-.776^2}>.533 .
                                                               \tag{5}
  \]

Suppose there are at least three components besides \(i\).
There are exactly three since \(.222^2+4(.475)^2>.831\).
At least one, say \(Q\), has two or more nodes.

If \(x\le.285\), (5) forces \(X_j>.528\) in its case.
Thus all \(X_j>.505\) off \(i\), and any one exceeding .528
would contradict \(.222^2+2(.505)^2+.528^2>.831\).
Consequently every such axis has the form \(U=ah\,y+d_i/2+M d_j\).
Two axes in \(Q\) have distinct closers, with \(t_j^2<.66\).
By (4) and Cauchy applied to their sum, \(Q\) contributes at least
\(2(.505)^2/(1+.66)\) to \(E\). Adding \(.222^2+2(.505)^2\)
contradicts (1).

For \(.285<x\le.34\), (5) gives \(X_j>.50\) in its case.
Now \(.285^2+3(.50)^2>.831\).

Finally let \(x>.34\). Every \(X_j\) off \(i\) is less than .52,
since \(.34^2+2(.475)^2+.52^2>.831\). If two axes in \(Q\)
have distinct closers, (4) gives \(d_j\cdot d_k<.671\) since
\(t_j,t_k<2(.52)/(1+.52^2)\). The energy is then at least
\[
           .34^2+2(.475)^2+\frac{2(.475)^2}{1+.671}>.831 .
\]
Thus all axes of \(Q\) have the same closer. The first case
\(\beta_i>0\) is impossible by the distinct displayed forms.
In the second case \(b=h\) and deleting any node of \(Q\) leaves
\(0<B<1/2\) by (3) and \(X_j<.52\). Hence each deletion leaves
exactly one simple contact. There is a contact in \(Q\) since
otherwise deletion would leave \(B=1+h^2\). Counting contacts after
each deletion shows that every node of \(Q\) is contacted and
there are exactly two nodes, both with simple contacts, with none
outside \(Q\). If the pair has order \(l\), its full cost is
\[
       \frac{1}{2(1-\cos(\pi/l))}=1+h^2=M^2 .
\]
The left side crosses \(M^2\) strictly between orders four and five.
This last contradiction proves the component bound.
