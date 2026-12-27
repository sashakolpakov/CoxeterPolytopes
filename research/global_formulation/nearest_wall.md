# A vertex and its nearest missing wall

**Partial result.** In a hypothetical finite-volume Coxeter polytope of
dimension \(n\ge22\), the extremum below must be finite with disconnected
diagram. Its nearest missing wall has negative pairing \(A<4/3\).
The remaining case is open. No accepted bound or solver input has changed.

The idea of comparing vertices comes from Part III of the supplied
Guo–Kolpakov–Zheng manuscript. Here the normalization, proof and checks
use no dimension theorem, branch exclusions, component prices or
certificate data from that paper. We use the standard hyperboloid and
cusp descriptions, Coxeter angle spectrum, and spherical and affine
classifications.

## The picture in the Klein ball

Center the ball at any interior point \(z\). Write each facet inequality
with its unit outward hyperbolic normal. Form the matrix of slacks of
these inequalities at the vertices, including ideal vertices. Choose
the **smallest positive entry**. This picks a vertex and a wall missing
it. Every other positive entry of the same matrix is at least as large.

In Lorentz coordinates, let \(v\) represent a future vertex ray and let
\(f\) range over the wall normals. Put
\[
 \delta(v)=\min_{f:\langle v,f\rangle<0}-\langle v,f\rangle,\quad
 M=\max_v\frac{-\langle z,v\rangle}{\delta(v)},\quad
 F(w)=-\langle z,w\rangle/M.
\]
The Klein section takes \(-\langle z,v\rangle=1\), so its smallest
positive entry equals \(1/M\). Every vertex misses at least one facet.
Rescaling any ray has no effect. Fix the maximizing vertex once.
The only comparison used at other vertices is
\[
          F(v)\le-\langle v,f\rangle\quad(f\text{ misses }v). \tag{1}
\]
At a finite unit vertex, \(\delta\) is the hyperbolic sine of the
distance to the nearest missing hyperplane. At infinity it is the
reciprocal of the largest hemisphere radius.

## Why the minimum cannot occur at a cusp

Send a maximizing cusp to infinity, taking its representative
\(N=(1,0,\ldots,0,1)\) with \(\delta(N)=F(N)=1\). Set
\[
 N_X=((|X|^2+1)/2,X,(|X|^2-1)/2),\quad
 Y(X,t)=N_X/t+tN/2,\quad z=Y(q,z_0).
\]
Then \(2F(N_X)=d(X)=|X-q|^2+z_0^2\). A hemisphere of center \(b\)
and radius \(R\) has outward normal \(N_b/R-RN/2\). Its negative
pairing with \(N\) is \(1/R\), so a largest hemisphere has radius
one. Its center \(b\) lies in the Euclidean link \(L\) cut out by
the vertical walls. Indeed its inward Euclidean distance to each
vertical wall is the negative Gram entry with that wall times the
radius, hence nonnegative. Also \(d(b)>1\) by interiority.

The link is a product of Euclidean Coxeter simplices. In factor \(T\)
normalize the affine kernel marks \(m_j\) to minimum one for the unit
normals. If the marked null sum equals \(h_TN\), pairing with
\(Y(X,1)\) shows the sum of inward distances weighted by the marks
equals \(h_T\). Thus the altitude at node \(j\) is \(h_T/m_j\).

At a product vertex \(X\) the vertical edge ends at \(Y(X,t)\) or,
with \(t=0\), at the ideal point \(N_X\). Either ray is represented
by \(N_X+t^2N/2\). The negative pairing with the omitted wall in
any factor is \(h_T/m_j\). By (1),
\[
 d(X)+t^2\le2h_T/m_j .                                      \tag{2}
\]
The endpoint lies outside or on the radius-one hemisphere, so
\(t^2\ge1-|X-b|^2\). The function \(d(X)+1-|X-b|^2\) is affine.
Its upper bound \(2h_T\) at all product vertices holds at \(b\),
whence \(2<d(b)+1\le2h_T\). In particular every \(h_T>1\).

### Two samples suffice

Choose two vertices in each factor as below. Use just two product
vertices \(X,X'\), the first choices everywhere and then the second.
Let \(V_T\) be a quarter of the squared distance in that factor
at unit height. Orthogonality gives
\[
 \frac{d(X)+d(X')}2=z_0^2+\left|\frac{X+X'}2-q\right|^2+
                           \sum_T V_T h_T^2 .
\]

| Affine type | Pair | \(V_T\) |
|---|---|---:|
| \(A_r\), including the interval | As far apart as possible on the cycle of length \(N=r+1\) | \(\lfloor N^2/4\rfloor/(2N)\) |
| \(B_r\) | A fork leaf and the remote end | \(r/8\) |
| \(C_r\) | Both ends | \(r/4\) |
| \(D_r\) | Leaves at opposite forks | \(r/8\) |
| \(E_6\) | Two leaves | \(2/3\) |
| \(E_7\) | Leaves of the two longest arms | \(3/4\) |
| \(E_8\) | Leaves of arms of lengths two and five | \(1/2\) |
| \(F_4,G_2\) | Both ends | \(1/2,1/3\) respectively |

Multiply row and column \(j\) of the unit Gram matrix by \(m_j\).
This yields a graph Laplacian with bond conductance
\(m_i m_j\cos(\pi/k)\) for label \(k\), using cosine one for
parallel walls. A vertex displacement pairs with the marked normals
as the difference of the corresponding coordinate vectors at unit
height. Solving the Gram equations modulo the kernel shows that
its squared length equals the resistance between those nodes.
On a tree sum the reciprocal conductances along the unique path.
For \(A\) use paths of resistances \(2l,2(N-l)\) in parallel.
The interval has squared length one. For \(B,D\) each fork leaf
step contributes one, the other steps \(1/2\), including the last
double bond of \(B\). For \(C\) each step contributes one. The
checker below supplies the exceptional paths and their marks.

### The scalar LP

Let \(s=\min h_T\) and \(U=\sum V_T h_T^2\).
Averaging (2) gives \(U<2s\) since \(z_0>0\).
Every type except \(E_8\) has \(V_T\ge3r/28\). Without \(E_8\)
we get \(2s>U\ge(9/4)s^2\), impossible since \(s>1\).

If there are \(e\ge1\) copies of \(E_8\), take the shortest one
of height \(h\). Its sampled marks are 2 and 1. Writing
\(r_0=n-1-8e\), we obtain
\[
          3r_0/28+e H/2\le U<3h/2,\qquad H=h^2 .             \tag{3}
\]
Use the linear tangent \(H\ge2ah-a^2\).

* For \(e=1\), \(a=3/2\) gives \(3h/2-H/2\le9/8<39/28\).
* For \(e=2\), \(a=1\) and \(h\ge1\) give \(3h/2-H\le1/2<15/28\).
* For \(e\ge3\), \(H\ge h\) makes (3) impossible even for \(r_0=0\).

Thus no cusp can maximize the ratio. This proof works throughout the
tail without dimension descent or tables of cusp products.

## Finite marks

Normalize the chosen vertex \(p\) to norm squared \(-1\).
Write \(A=F(p)=\delta(p)\) and choose its minimizing wall \(c\).
Then
\[
 z=E(p-x),\quad E=-\langle z,p\rangle,\quad
 \|x\|^2=1-E^{-2}<1,\qquad
 c=Ap-v,\quad v=\sum_i\beta_i\omega_i,\quad
 \|v\|^2=1+A^2 .
\]
Here \(f_i\) are the incident normals, \(\omega_i\) their Euclidean
duals in \(p^\perp\), and \(\beta_i=-\langle c,f_i\rangle\ge0\).
Set \(d_i=\|\omega_i\|,\ u_i=\omega_i/d_i,\ y_i=x\cdot u_i\),
\(b_i=v\cdot u_i\). Interiority gives \(x\cdot v<A\) and
\(x\cdot f_i>0\). The \(i\)-edge ends on the ray \(q_i=p-t_i u_i\),
\(0<t_i\le1\). Apply (1) to \(q_i\) with \(f_i\) omitted, and
with \(c\) whenever \(c\) misses the endpoint. This gives
\[
 y_i\ge \frac1{t_i}-\frac1{A d_i},\qquad
 Ay_i\ge b_i\quad\text{if }c\text{ misses }q_i.               \tag{4}
\]
These rows include ideal endpoints.

The wall \(c\) contains exactly the endpoints indexed by
\(I=\{i:b_i\ge A\}\). If \(b_i<A\), its pairing stays negative.
For every other missing wall \(c'=A'p-v'\), acuteness gives
\(AA'\ge v\cdot v'\ge b_i(v'\cdot u_i)\). The second inequality
follows since the Gram matrix of duals projected off \(u_i\) is
the inverse of the incident diagram with node \(i\) deleted, hence
entrywise nonnegative. Thus if \(b_i\ge A\), at \(t=A/b_i\) all
other missing walls pair nonpositively. Retained incident walls pair
to zero and \(f_i\) pairs negatively. This verifies the segment against
every original wall and gives \(t_i=A/b_i\).

Put \(l_i=d_i(b_i-Ay_i)\). By (4), \(l_i\le1\) on \(I\) and
\(l_i\le0\) elsewhere. Yet
\[
 \sum_i\beta_i l_i=\|v\|^2-Ax\cdot v>1,\qquad
                   \sum_{i\in I}\beta_i>1 .                  \tag{5}
\]
In fact \(\beta_I^\top G_{II}^{-1}\beta_I>1\), where \(G\) is the
incident Gram matrix, by the projection in the [connected proof](nearest_connected.md).
Deleting any node of \(I\) makes the augmented diagram on \(I\)
and \(c\) positive semidefinite since the remaining normals annihilate
a causal endpoint. Deleting \(c\) gives a positive definite diagram.
Thus the augmentation is minimal indefinite. All cut nodes enter this
argument, including those with \(\beta_i=0\).

The [connected proof](nearest_connected.md) eliminates each of
\(A_n,B_n,D_n\) for every \(n\ge22\) from (4), (5) and \(\|x\|<1\).

## Separate the diagram by one energy budget

For a disconnected finite mark, assume \(A\ge4/3\). By (4)
\[
 x\cdot\omega_i\ge d_i-3/4.                                   \tag{6}
\]
Give each connected component \(T\) of rank \(r\) one variable
\(e_T=\|x_T\|^2\) for the orthogonal projection of the original \(x\).
For any nonnegative multipliers, put \(w=\sum_{i\in T}\lambda_i\omega_i\).
One linear row follows from the square \(\|x_T-w\|^2\ge0\),
\[
             e_T\ge2\sum_{i\in T}\lambda_i(d_i-3/4)-\|w\|^2 .
\]
The following prices work uniformly.
\[
 p(1)=1/16,\qquad p(r)=r/22\quad(2\le r\le20),\qquad
 p(r)=15/16\quad(r\ge21).
\]

For the singleton use (6) directly. In rank two an inverse diagonal
is at least \(4/3\), since the bond has cosine at least \(1/2\).
In ranks three and four the middle of a three-node path has inverse
diagonal at least two. Each exceptional \(E\) contains a \(D_4\)
whose central inverse diagonal is four. Extending the diagram or
increasing bond weights only increases inverse diagonals by the
nonnegative inverse series. In each case use \((1-3/(4d_i))^2\).

For \(B,D\) use the first \(k=\min(r-2,19)\) stem prefixes, with
\(r\ge5\). Their required sums are \(\sqrt i-3/(4\sqrt2)\).
Take \(w\) to have as coordinates the successive differences of these
sums starting at zero, followed by zeros. The differences are decreasing
and positive. Summation by parts as in the connected proof gives the
price \(\|w\|^2\), bounded below by
\[
              (1-3/(4\sqrt2))^2+\sum_{i=2}^k 1/(4i-2) .
\]
For \(A_r\) let \(N=\min(r+1,22)\). Use both ends through
\(k=\lfloor N/2\rfloor\), reversing sign at the right.
For \(1\le i\le k\) take partial sums
\(h_i=\sqrt{i(N-i)/N}-3/(4\sqrt2)\) and \(h_0=0\).
These are lower bounds even when the actual rank is larger.
The two blocks are disjoint. The successive differences are decreasing
and nonnegative and give price \(2\sum_{i=1}^k(h_i-h_{i-1})^2\).
The short rational check below verifies both prefix comparisons through
the cutoff rank, with the same multipliers thereafter.

The LP is now \(\sum_T e_T+s=1,\ e_T\ge p(r_T)\), with \(s=E^{-2}>0\).
If all ranks are at most 20 the prices sum to at least \(n/22\).
If one rank is at least 21, disconnectedness supplies at least one
more component and the sum is at least \(15/16+1/16\). Adding with
unit multipliers contradicts \(s>0\). Thus \(A<4/3\).

This is an analytic projection of necessary data. A polytope supplies
one marked vertex, its true endpoint rays, and its original Gram
matrices. Any simultaneous incidence counts can be kept with their
common actual face marginals. All 26 feature coefficients remain free,
with zero multipliers in this argument. For a homogeneous LP multiply
every row by the same positive mass and normalize the total of the
strictly positive slack to one. No fixed-scope solver model was changed.

## A precise gap in this approach

The comparisons at the selected vertex and along its individual edges
cannot finish the proof. Here is a rational obstruction at 22. Use
\(p=(1,0)\), incident unit axes \(f_i\), and the following opposing
unit normals in the convention \(a p-b f_i\).
\[
 (a_1,b_1)=(3/4,5/4),\qquad
 (a_i,b_i)=(4/3,5/3)\quad (2\le i\le22).
\]
Take \(x_1=1/3,\ x_i=1/10\) otherwise, so \(\|x\|^2<1\).
Each vertex normal pair is orthogonal and all other distinct wall
pairings are zero or at most \(-1\). On the \(i\)-edge take
\(q_i=p-(a_i/b_i)f_i\) and \(F(p-w)=\tfrac34(1-x\cdot w)\).
The checker verifies every original wall and every positive slack
comparison (1) at \(p\) and **all** these endpoints. It also checks
the common Gram realization and strict interiority.

This is a local witness only. The resulting Klein box has lengths
\(3/5,4/5,\ldots,4/5\) from the origin. It contains an open patch
of the sphere in its Euclidean interior, for instance about the point
with all coordinates \(1/\sqrt{22}\). It therefore has infinite
hyperbolic volume. Extra walls are required in mixed directions.
A complete proof needs a further consequence of finite volume beyond
the one-edge comparisons. The obstruction concerns precisely these
rows and says nothing about systems that also impose completions at
cusps or the full global incidence constraints.

## A mixed-direction inequality

One extra family detects the example. Suppose the two edges \(i,j\)
end at finite vertices cut off by walls \(g_i,g_j\), respectively.
Suppose these two walls are ultraparallel, so even their closures
do not meet. Their common two-face at \(p\), meaning the polygon
spanned by the two edges, must have a vertex off both axes. Indeed
a triangle would have one common cutting wall, since the two other
vertices are finite and simple. Take such a vertex
\(r=p-a u_i-b u_j\), where \(a,b>0\) and \(\|a u_i+b u_j\|\le1\).
At least one of the two cutting walls misses it. Say it is
\(g_i=A_i p-v_i\), with \(B_i=v_i\cdot u_i\).
Since \(v_i\cdot u_j\ge0\), (1) applied to both \(f_i\) and \(g_i\)
gives
\[
 F(r)\le\min(a/d_i,A_i-a B_i)\le \frac{A_i}{1+d_i B_i}.
\]
The symmetric alternative gives the same conclusion with the larger
of the two caps \(L\). Thus
\[
 \sum_{T\text{ meeting }\{i,j\}} e_T\ \ge\ (1-L/A)_+^2 .        \tag{7}
\]
Use each component once. The estimate follows from Cauchy–Schwarz on
the unit ball and \(F(r)=A(1-x\cdot(a u_i+b u_j))\).
One can also use \(F(r)\le\min(a/d_i,b/d_j)\) to replace \(L\) by
its minimum with \(1/\|\omega_i+\omega_j\|\).

In the example every pair among the last 21 axes has \(L=1/2\).
Their two component energies must sum to at least \(1/9\).
Adding with multiplier \(1/20\) per pair yields total energy
at least \(21/18>1\), ruling out that entire pattern regardless
of the vector \(x\). This uses finite volume to obtain the polygon
vertex. It gives no such exclusion for arbitrary pairs of cutting
walls, in particular when they meet at infinity.

The [arithmetic checker](../../scripts/check_nearest_wall.py) is a
standalone check of the constants and example. The geometric derivations
are written arguments pending source review.
