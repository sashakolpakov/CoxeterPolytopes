# Compact polytopes and simultaneous projections

For dimensions nine and ten the argument below gives **at most
three components** in the diagram at a vertex farthest from an
interior point. If there are three, one has rank one or two.
In dimensions at least nine the general estimate gives at most four.
In the remaining flag cases in dimensions 11 and 12 the upper bound
drops to two. The chain and fork comparisons exclude both dimensions
as a least counterexample.

These are necessary conditions under review. The sharp dimension
question remains open, including the case of a connected diagram.
The accepted bounds and the global solver model are unchanged.

## Scope

An arithmetic compact example in dimension eight is known
([Bugaenko's example, Remark 2.7](https://arxiv.org/pdf/2002.11445#page=5)).
A proof for all compact Coxeter polytopes in dimensions at least nine would
settle both compact maxima.

Take the **least** dimension \(n\ge9\) of a counterexample. If \(n\ge11\),
a pair of meeting facets of angle \(\pi/m,\ m\ge4\), cuts out a compact
Coxeter face of dimension \(n-2\) by
[Borcherds' theorem, Allcock §2](https://web.ma.utexas.edu/users/allcock/research/doubling.pdf#page=8).
Here the spherical diagram \(I_2(m)\) has no component of type \(A\) or
\(D_5\). This contradicts minimality. Thus for \(n\ge11\) all meeting
pairs have labels 2 or 3. A minimal empty intersection is a Lannér diagram, and none of
order at least three has only simple bonds. Hence the polytope is flag,
meaning that pairwise intersecting facets have common intersection.
[Alexandrov, Theorem C and Table 3](https://arxiv.org/pdf/2203.07248)
then gives \(n\le12\).

It suffices to exclude dimensions 9 and 10 without restrictions and
11 and 12 with the flag and angle restrictions. This descent uses no
inheritance of arithmeticity. It does not by itself bound the dimension
of every example by 12.

## One point, one energy budget

We use the conventions of the
[dimension supplement, compact part](../../manuscripts/addenda/dimension_bounds_20261030/main.tex),
in particular its comparisons along adjacent edges. Fix any strict
interior point \(z\) and a vertex \(p\) farthest from \(z\). Write
\(z=E(p-x)\), \(x\in p^\perp\), \(E=-z\cdot p\). Then \(|x|^2<1\).
The maximum of \(-z\cdot q\) on the polytope occurs at a vertex by
convexity along geodesics. Every feasible Klein displacement \(y\),
representing \((p-y)/\sqrt{1-|y|^2}\), therefore satisfies
\[
 x\cdot y\ \ge\ 1-\sqrt{1-|y|^2}.
 \tag{1}
\]
Put \(J(t)=t/(1+\sqrt{1-t^2})\), \(T(e)=4e/(1+e)^2\),
\(H(e)=4e/(1-e)^2\). If \(y\) belongs to a subspace on which the
squared projection of \(x\) is \(S\), (1) gives \(|y|^2\le T(S)\).

The \(n\) incident unit normals \(n_i\) have Gram matrix \(B\), inverse
\(C\), dual vectors \(\omega_i\), and \(U_i=\omega_i/\sqrt{C_{ii}}\).
All principal Gram inverses are entrywise nonnegative by the geometric
series for \(I-B\) (a symmetric nonnegative matrix with spectral radius
less than one). For a component \(D\) put \(e_D=|\operatorname{proj}_D x|^2\).
The components are orthogonal and \(\sum e_D<1\).

Let \(c_i=s_i p-v_i\) be the actual opposite wall along \(-U_i\).
Here \(s_i>0,\ v_i=\sum_j\beta_{ij}\omega_j\) with
\(\beta_{ij}=-c_i\cdot n_j\) either zero or at least \(1/2\). Put
\[
 t_i=\tanh L_i=s_i/(v_i\cdot U_i),\quad h_i=t_i^2/(1-t_i^2),\qquad
 q_i=\beta_{i,-i}^{\,t} B_{-i}^{-1}\beta_{i,-i}.
\]
Deleting \(i\) gives a spherical replacement at the actual endpoint.
In particular \(q_i<1\). Orthogonal projection off the retained old
normals gives \(s_i^2=(1-q_i)h_i\). Also
\(x\cdot U_i\ge J(t_i),\ t_i^2\le T(e_D),\ h_i\le H(e_D)\) for \(i\in D\).
Each nonzero retained contact costs at least \(1/4\) in \(q_i\).

We recall two useful checks on the geometry.

* If \(c_i\ne c_j\), acuteness gives
  \(s_i s_j\ge v_i\cdot v_j\ge(v_i\cdot U_j)(v_j\cdot U_j)\).
  The last difference uses the nonnegative inverse of the Gram with \(j\)
  deleted. Consequently \(v_i\cdot U_j\le s_i t_j\).
* If \(i,j\) are in different components they cannot have a common
  opposite. Project such a wall off all old normals except \(i,j\).
  This adds a nonnegative combination of old normals by inverse positivity.
  The result \(s(p-U_i/t_i-U_j/t_j)\) has negative product with \(z\).
  But \(x\cdot U_i/t_i+x\cdot U_j/t_j>1\) by (1).

In any other component there is at most one contact of \(c_i\), since two
give a cycle in its spherical replacement. A contact at \(j\) there costs
\(w=\beta_{ij}^2 C_{jj}=(v_i\cdot U_j)^2\le s_i^2 t_j^2<s_i^2\).
If that component has rank at least two, \(C_{jj}\ge4/3\) by using just
one neighbour of \(j\), so \(w\ge1/3\). These comparisons apply separately
to each other component.

## Releasing two directions

**Claim.** If \(c_i\ne c_j\) and \(K=U_i\cdot U_j\), then
\[
 |\operatorname{proj}_{\operatorname{span}(U_i,U_j)}x|^2\ \ge J(K).
 \tag{2}
\]

Project each of \(c_i,c_j\) off the old normals other than \(i,j\),
obtaining \(d_l=s_l(p-V_l/r_l)\) for \(l=i,j\), with \(V_l\) unit.
Each projection adds a nonnegative combination of the retained normals.
Thus \(V_l\) has nonnegative products with the two released old normals
and lies in the cone of \(U_i,U_j\). Also \(V_l\cdot U_l/r_l=1/t_l>1\),
so \(0<r_l<1\). The projected product is \(d_i\cdot d_j=c_i\cdot d_j\le0\)
because \(d_j\) is orthogonal to the retained normals and differs
from \(c_j\) by a nonnegative combination of them. Hence
\(K\le k=V_i\cdot V_j\le r_i r_j<1\).

Solve \(V_l\cdot y=r_l\) in this plane. The coefficient of \(V_i\)
is \(\alpha_i=(r_i-kr_j)/(1-k^2)>0\), and likewise for \(V_j\). Put
\[
 R=|y|^2=\sum_l\alpha_l r_l
   =\frac{r_i^2+r_j^2-2kr_i r_j}{1-k^2},\qquad a=\min(1,1/R).
\]
All original wall inequalities hold at \(p-ay\). The old ones follow
from the dual cone, and the two opposite products equal \(s_l(a-1)\).
For every remaining wall use
\[
 p-ay=(1-aR)p+\sum_l a\alpha_l r_l\,d_l/s_l .
 \tag{3}
\]
All coefficients are nonnegative and every summand has nonpositive
product with that wall. If \(R=1\), this would be a feasible future
null ray, contradicting compactness. Otherwise \(ay\) is feasible.

AM–GM gives \(R\ge2k/(1+k)\). The expression for \(R\) increases in each
coordinate on \([k,1]^2\), so \(R\le2/(1+k)\). Thus
\(\min(R,1/R)\ge2K/(1+K)\). Invert (1) to get (2).

An adjacent pair in the old diagram has \(K\ge1/2\). Indeed clearing
the other old normals decreases both diagonal entries and makes the
off-diagonal entry at most \(-1/2\). The normalized inverse of this
two-by-two matrix has correlation at least \(1/2\). Thus if
\(e_D<p_0=J(1/2)=2-\sqrt3\), **all** directions of \(D\) have the same
opposite. For a nonsingleton with this property one can choose a direction
with a retained contact in \(D\). There must be a contact somewhere in
\(D\) for the wall to close an edge, so choose a different direction.

A wall can close at most four directions. Among all old walls and that
wall choose a minimal nonspherical subset. One exists by Lorentz signature
and must include the new wall. It is Lannér by compactness, so has at
most five nodes. It contains every direction closed by the wall, since
deleting any such direction makes the full replacement spherical. For a
flag polytope the same argument gives at most one direction.

### A single wall and a point on a neighbouring edge

There is a useful one-sided proof of (2) which only uses the data
of \(c_i\). Suppose \(c_i\ne c_j\). Let \(W\) be the projection of
\(v_i\) onto the span of \(U_i,U_j\), and put
\[
 M=|W|^2,\quad m=(v_i\cdot U_j)^2,\quad h=s_i^2,\quad
 d=s_i p-W.
\]
We have \(m<h<M\). The first inequality is the shadow estimate, and
the second follows from the actual cut on axis \(i\). Put
\(r=(v_i\cdot U_j)/s_i\). Since \(0\le r\le t_j\), the point
\(Y=p-rU_j\) is feasible in homogeneous coordinates. Project it
off \(d\), obtaining
\[
                 Z=Y+\frac{s_i(1-r^2)}{M-h}\,d .
\]
Indeed \(Y\cdot d=-s_i(1-r^2)\). The retained old products vanish
and the product with \(c_i\) is zero. Every other wall passes since
\(Y\) is feasible and \(d\) adds a nonnegative combination of normals.
The direction of the displacement lies in the cone of \(U_i,U_j\).
After normalization the squared hyperbolic sine of the distance from
\(p\) is exactly
\[
                    D=\frac{h}{M-h}+\frac{m}{h-m}. \tag{3a}
\]
In particular this direction gives a lower comparison
\(x\cdot w\ge J(\sqrt{D/(1+D)})\) for its unit vector \(w\).
No contact assumption between the two opposite walls is needed.
Minimizing in \(h\) gives
\(D\ge 2k/(1-k)\) with \(k=\sqrt{m/M}\ge K\), which again gives (2).
Formula (3a) also detects the cost of a wall which comes close to
closing the neighbouring edge.

### Discarding all other components at once

For a nonincident wall \(c=sp-v\), let \(D\) be any union of old
components and \(F\) its orthogonal complement. Write \(v=v_D+v_F\),
\(b=|v_D|^2,\ Q=|v_F|^2\), so \(b+Q=1+s^2\).

**If \(Q<1\), then \(b>1\).** Indeed \(sp-v_D\) is the orthogonal
projection of \(c\) off the old normals in \(F\). It adds a nonnegative
combination of these normals. Since \(b>s^2\), project \(p\) off this
spacelike vector. This gives a feasible displacement \(s v_D/b\).
The product with \(c\) vanishes, the old \(F\) products vanish and all
other walls pass by acuteness. Hence
\[
 x\cdot v_D\ \ge\ \frac{s}{1+\sqrt{1-s^2/b}}\ >\ s/2 .
\]
If \(b<1\), interchange \(D,F\). Adding contradicts
\(x\cdot v<s\) at the original strict interior point. If \(b=1\),
\(sp-v_F\) itself is a feasible future null vector, again impossible.

In particular take \(D\) to be the component of an edge closed by
\(c\). The replacement is spherical, so \(Q<1\). Thus **the wall and
the old component alone already have indefinite Gram matrix**.
Their minimal nonspherical subset contains every closed direction.
In a simply laced old component at least one native weight must exceed
\(1/2\). For an isolated node the opposite wall is always disjoint
from that node, even without flagness.

There is a further useful upper bound. Since \(b>1\), \(sp-v_F\)
is feasible timelike, as its product with \(c\) is \(1-b<0\).
Applying (1) gives
\[
             x\cdot v_D < \sqrt{b-1}.                 \tag{3b}
\]
The argument has used the same \(x\) throughout.

## Inequalities on different components

Choose directions \(i,j\) of components \(D,F\). Write \(S=e_D+e_F\).

If \(c_i\) contacts \(F\), use the contacted direction as \(j\). If
\(w/(1-q_i)\ge b\), the preceding estimates give \(h_i t_j^2\ge b\).
Consequently
\[
 1\le e_D-e_F+e_De_F+4\sqrt{e_De_F/b}
 \ \le\ \sqrt{1+4/b}\,S+S^2/4 .
 \tag{4}
\]
The second step is Cauchy on \((e_D-e_F,2\sqrt{e_De_F})\).
For \(b=1/3,1/2,4/5\) this forces respectively \(S>p_0\),
\(S>g=\sqrt3-\sqrt2\), \(S>.39\). The same argument works with the
components reversed.

Otherwise suppose neither selected wall contacts the other's component.
Now \(V_i=U_i,V_j=U_j\) in (3), \(R=t_i^2+t_j^2\). If \(R>1\), then
\(1/R\le T(S)\) and \(R\le2T(S/2)\) by concavity. It follows that
\(S\ge(5-\sqrt{17})/2>.438\). If \(R<1\) and \(h_i h_j\ge d^2\) with
\(0<d\le1\), then
\[
 R\ge 2d/(1+d),\qquad S\ge J(d).
 \tag{5}
\]
Indeed \(h_i h_j=u/(1-R+u)\) with \(u=t_i^2t_j^2\le R^2/4\).

If the two opposite walls have negative product, then \(s_i s_j\ge1/2\).
If they are orthogonal, there must be at least two other components
contacted by both. A single shared component contributes at most
\(\sqrt{w_i w_j}<s_i s_j\) to \(v_i\cdot v_j\). Thus in the orthogonal
case \(q_i,q_j\ge1/2\) and \(s_i^2,s_j^2>1/4\). In either case
\(h_i h_j\ge1/4\). Together (4) and (5) give the universal bound
\[
                    e_D+e_F\ge p_0. \tag{6}
\]

### Packing the component energies

Suppose there are at least five components. From (6) each costs less
than \(1-2p_0\), so every \(t_i^2<T(1-2p_0)=\sqrt3/2\).
Consider any group in which each energy is below \(p_0\) and all pair
sums are below \(.39\). Select the direction described after (3) for
each nonsingleton and the only direction of each singleton. Join
components with sum strictly below \(g=J(1/\sqrt3)\).

Every such edge is of one of the following forms.

1. Two singletons with no retained contacts at either wall.
2. A singleton whose wall has just one retained contact, of label 3
   in the other singleton. Direct the edge from the contacting singleton.

In fact a contact to a nonsingleton, or one accompanied by any other
retained contact, gives \(b\ge1/2\) in (4). Without contacts between
the two components, orthogonal opposites require two shared components,
giving \(s_i^2,s_j^2>1/(2\sqrt3)\) and \(h_i h_j>1/3\). Negative
product with even one retained contact gives \(h_i h_j\ge1/3\).
Both conclusions exclude the edge by (5).

This graph has maximum degree two. There are at most two singletons
of the first kind with no retained contacts. Three would give three
pairwise negative wall products, all \(-1/2\) by (5) since a larger
absolute value gives \(h_i h_j\ge1/2\) and the pair sum exceeds \(.39\).
Such an affine triangle is impossible in a compact chamber. A directed
edge has a unique target for each source. Two different sources for
the same target would have \(v_i\cdot v_j=1/4<s_i s_j\), hence
\(s_i s_j\ge3/4\) and \(h_i h_j\ge1\), again impossible. Thus a
singleton can have at most one incoming edge and either one outgoing
edge or one neighbour of the first kind.

The following bounds all use the same \(x\).

* **Four components cost at least \(2-\sqrt2\).** If the sum were
  smaller, every pair would cost less than \(2-\sqrt2-p_0=g\).
  Each individual energy would be below \(2-\sqrt2-3p_0/2<p_0\) by
  (6). The graph would be complete on four vertices.
* **Five components cost more than \(.75\).** Otherwise each energy
  is at most \(.75-2p_0<p_0\) and each pair costs at most
  \(.75-3p_0/2<.39\). In increasing order \(a,b,c,d,e\), the degree
  bound gives \(a+d\ge g\). The sum is at least
  \(2g+b+c-a\ge2g+p_0/2>.75\), since \(b+c\ge\max(2a,p_0)\).
* **Three components cost more than \(.424\).** Otherwise each
  costs at most \(.424-p_0<.157\) and each pair costs at most
  \(2(.424-p_0)<g\). A complete triangle cannot contain an undirected
  edge, since its two endpoints have no outgoing edge and the third
  vertex cannot point to both. Thus there is a directed cycle. Multiply
  the inequalities \(h_i t_j^2\ge1/3\) around it to get
  \(\prod_i 4e_i/(1-e_i^2)\ge 3^{-3/2}\). The logarithm of
  \(4e/(1-e^2)\) is concave for \(0<e<.157\), while the factor at
  \(e=.424/3\) is less than \(1/\sqrt3\). This contradicts Jensen.

## A rank-five threshold

Every component of rank at least five costs at least
\(u=J(1/\sqrt2)=\sqrt2-1\), with arbitrary other components. Suppose
its energy is smaller. By (2), edges with \(K^2\ge1/2\) connect
directions with a common opposite. A connected set of five such
directions is impossible.

Correlations cannot decrease on enlarging a spherical diagram. First
eliminate the other nodes of the smaller diagram by Schur complements.
Each further elimination decreases the two diagonal entries and
makes the off-diagonal entry no larger. The normalized inverse
correlation is the negative off-diagonal entry divided by the geometric
mean of the diagonal entries. Thus it suffices to check the following
subdiagrams, which cover every finite irreducible type in these ranks.

* In \(B_5\) the successive squared correlations are \(i/(i+1)\)
  for \(1\le i\le4\). In \(D_5\) they are \(1/2,2/3,3/5,3/5\)
  along the stem and the two fork edges. Each \(E\) type contains \(D_5\).
* In the chain \(A_r\),
  \(C_{ij}=2i(r+1-j)/(r+1)\) for \(i\le j\) and
  \(K_{i,i+1}^2=i(r-i)/((i+1)(r+1-i))\).
  In \(A_7\) use directions 2 through 6. This also covers all longer
  chains.
* In \(A_6\) directions 2 through 5 have a common opposite \(c\).
  A minimal nonspherical subset must then be exactly these four nodes
  and \(c\). A contact to any of the four has label 3. Indeed delete
  the more distant end of the four, retaining the contacted node and
  both its old neighbours. A connected spherical diagram with a trivalent node
  has only simple bonds. Thus the proposed Lannér diagram has only
  simple bonds, which is impossible.

### The middle of \(A_5\)

Directions 2, 3, 4 have a common opposite \(c=sp-v\).
Every \(t_i^2<T(u)=2u<.8285\) in this component. If there are two
contacts in the chain, their connecting path must include all three
directions, since a cycle cannot survive deletion of any of them.
There can only be two, at \(a\le2\) and \(b\ge4\). Deleting 3 leaves a
five-node path with the two contacts internal. Both labels must be 3
by sphericity, giving a forbidden affine cycle before deletion.

There is therefore one chain contact. Denote its squared weight by
\(b\) and the sum of the other components' contact costs by \(Q\).
Up to reversal the contact is in one of three positions.

1. At 1, deletion of 4 gives \(b\le\cos^2(\pi/5)\). Here
   \(s^2=5b/3+Q-1<.8285b/6\) from direction 4.
   This forces \(Q=0\), ruling out \(b\le1/2\). At
   \(b=(3+\sqrt5)/8\) one has \(5b/3-1>.8285b/6\).
2. At 2, deletion of 4 leaves a trivalent node, so \(b=1/4\).
   There is at most one contact outside the chain, as two would make
   \(c\) a second trivalent node in that spherical component. But
   \(s^2=Q-1/3\) cannot be positive and exceed each outside cost.
3. At 3, \(s^2=3b+Q-1\) and \(t_2^2=s^2/(3b/2)\). For \(b=1/4\)
   there would have to be two outside contacts, the maximum allowed
   by valence. Both would cost more than \(1/4\) since \(s^2=Q-1/4\).
   Hence both cost at least \(1/3\), impossible since deletion of 2
   gives retained cost at least \(3/8+2/3>1\). If \(b\ge(3+\sqrt5)/8\),
   then \(t_2^2\ge2-2/(3b)>.8285\). For \(b=1/2\), any positive
   \(Q\) gives \(t_2^2\ge1\).

In the remaining case \(b=1/2,Q=0\), we have
\(t_2^2=t_4^2=2/3\) and \((v\cdot U_1)^2/s^2=(v\cdot U_5)^2/s^2=3/5\).
The latter ratios are below one, so these directions have other
opposites and \(t_1^2,t_5^2\ge3/5\). Use zero-sum coordinates on
\(A_5\) with old normals \((e_i-e_{i+1})/\sqrt2\). From (1)
\[
 x_1\ge\sqrt{5/6}\,J(\sqrt{3/5})>.432,\qquad
 x_1+x_2\ge\sqrt{4/3}\,J(\sqrt{2/3})>.597.
\]
The same holds for \(-x_6,-x_6-x_5\). For these two lower bounds the
minimum energy of the first two coordinates occurs at equality since
\(.432<.597<2(.432)\). Thus the four coordinates alone cost at least
\(2(.432^2+.165^2)>u\), a contradiction.

## Small components with a common opposite

The remaining local estimates use only (1), the shadow inequalities
and finite spherical classification. The
[common-wall checker](../../scripts/check_compact_common_walls.py)
performs the arithmetic with rational enclosures. Write
\(F(r)=J(\sqrt r)^2\), the inverse of \(T\) on \([0,1]\).

### Ranks three and four

The floors needed are \(.295\) in rank three and \(.309\) in rank four.
Every adjacent correlation in either rank is at least \(1/\sqrt3\)
by the three-node path, so (2) suffices unless a single wall \(c=sp-v\)
closes every direction. In this case all of its contacts to this
component have labels 3, 4 or 5. Retain the contacted node and one
neighbour by deleting a third node. The resulting spherical diagram
contains a connected three-node extension. Two contacts require the
path between them to contain every node, by deleting any node outside
the path. Thus the only multiple contacts are the two ends of a path.

Let \(\beta\) be these contact weights and restrict \(C\) to the component.
Set \(b=\beta^t C\beta\), \(Q\) equal to the sum of the outside costs.
Then \(s^2=b+Q-1\). If \(b>1\) use \(s^2\ge b-1\). Otherwise there
must be at least two outside costs since each is strictly below \(s^2\).
Use \(s^2\ge\max(1/4,b-1/2)\). The simple affine cycle can be discarded.
With \(l\) the corresponding lower bound, put
\(r_i=lC_{ii}/(C\beta)_i^2\le t_i^2\). Discard \(r_i\ge1\).
Apply Cauchy to \(\sum_{i\in I} U_i\) for every nonempty subset \(I\).
This gives
\[
 e_D\ge\max_I
 \frac{\big(\sum_{i\in I}J(\sqrt{r_i})\big)^2}
 {\sum_{i,j\in I}K_{ij}}.
 \tag{7}
\]
Taking the minimum over all allowed single contacts and pairs of
endpoint contacts gives the following certified floors in thousandths
for the common-opposite case.

| Type | \(A_3\) | \(B_3\) | \(H_3\) | \(A_4\) | \(B_4\) | \(F_4\) | \(H_4\) | \(D_4\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Contact assignments before exclusions | 18 | 18 | 18 | 21 | 21 | 21 | 21 | 12 |
| Floor | 303 | 298 | 298 | 309 | 485 | 491 | 309 | 824 |

The checker brackets the positive bond magnitudes and inverts the two
endpoint matrices. Inverse positivity, or the geometric series, gives
entrywise monotonicity. The upper matrix of bond magnitudes still gives
a positive definite Gram, checked by its pivots. For a single contact
the diagonal can be computed by clearing branches using only squared
bond weights, retaining exact rational equalities at \(b=1\).

### Rank two below \(p_0\)

Call a rank-two component low if \(E_D=e_D<p_0\). Here \(T(p_0)=2/3\),
and its two directions have a common opposite. Let \(k\) be the old
label, \(c=\cos(\pi/k)\), and \(a,b\) the contact weights, with zero
for a missing contact. The positive weights have finite labels since
either old node can be retained at an endpoint. Define
\[
 B_0=\frac{a^2+2cab+b^2}{1-c^2},\quad h=s^2=B_0+Q-1,\quad
 f_1=\frac{h(1-c^2)}{(a+cb)^2},\quad
 f_2=\frac{h(1-c^2)}{(b+ca)^2}.
\]
Here \(h\) denotes the squared wall height, distinct from the edge
quantity \(h_i\) above. Writing \(f=\max f_i=\max t_i^2<2/3\)
gives \(h<2(1-\max(a^2,b^2)-Q)\).

The full list of possibilities for this inequality and the energy
cutoff is below. Entries are necessary data only.

| Old label \(k\) | Contact labels | Outside cost \(Q\) |
|---|---|---|
| One of a pair \(\{3,7\},\{3,8\},\{3,9\},\{4,5\}\) | The other label | 0 |
| 3 | 3 and 4 | 0 |
| 4 | 3 and 3 | 0 |
| 7 | 3 | \(1/4,1/3,3/8\) |
| 8 | 3 | \(1/4\) |

To verify completeness, first take one contact of label \(m\).
For \(Q=0\), \(f=(c^2+a^2-1)/(c^2a^2)\) is increasing in the two
squared cosines. Positivity and \(f<2/3\) leave just the four unordered
pairs, since the first excluded upper endpoints are \((3,10),(4,6)\)
and \((5,5)\). This cuts off both infinite label ranges.

For \(Q>0\) and \(B_0\le1\), at least two outside costs are needed.
Thus \(a^2=1/4\) by the retained cost and \(k\le5\) since \(k=6\)
would give the affine \(3,6\) path. Now \(B_0<3/4\). There are at
most two outside contacts by valence. Both must exceed \(1/4\)
since each is below \(h\), hence both cost at least \(1/3\). This
contradicts \(1/4<h<2(1-1/4-2/3)\).
For \(B_0>1\), two outside costs give \(h>1/2\) and \(h<1/2\).
One outside cost rules out \(m\ge5\) by \(h>1/4\) and the upper
bound on \(h\). For \(m=4\) one would need \(k\ge5\), giving
\(h>1/2\) and \(h\le1/2\). Thus \(m=3,\ k\ge7\). Substitution excludes
\(k\ge9\), \(Q\ge2/5\) at 7, and \(Q\ge1/3\) at 8.
The only positive costs below \(2/5\) are simple contacts at a
singleton, an \(A_2\) node or an \(A_3\) endpoint. This follows from
\(C_{jj}\ge8/5\) in rank at least four (take a connected four-node
subdiagram through \(j\) and compare with \(A_4,D_4\)), and the rank
two and three inverse diagonals.

With two contacts the all-simple triangle is affine. Increasing any
weight increases \(h\) and can only decrease its upper bound. Testing
the next excluded cases \((3;3,5),(3;4,4),(4;3,4),(5;3,3)\) leaves
only the two double-contact rows. Adding \(1/4\) of outside cost
already violates the height bound for \((3;3,4)\). For \((4;3,3)\)
it gives \(2F(f)/(1+c)>p_0\) by the two equal edge bounds.

### Two low rank-two components

If two such components coexist, **each has energy greater than \(1/4\)**.
The following is the full pair test implemented in the checker.

* A contact from one to the other requires \(Q=1/3\) and the target
  to be \(A_2\). The target has no outside costs. For a contact at
  its node \(j\), the shadow requires \(h_1 f_{2j}\ge Q\).
  The absolute wall product would be
  \(\sqrt{h_1h_2}-\sqrt{Qh_2/f_{2j}}\).
  For every entry passing the shadow this lies in a forbidden gap.
* Otherwise subtract from \(\sqrt{h_1h_2}\) their shared outside
  product. It is zero on disjoint supports. For a shared singleton
  it is \(1/4\), for a shared \(A_2\) it is \(1/3\) or \(1/6\),
  and for a shared \(A_3\) it is \(3/8\) or \(1/8\). For all four
  choices of directions require
  \(\min(R,1/R)\le T(2p_0)\), \(R=f_{1i}+f_{2j}\), by (3).
  The product and projection tests leave only two copies of the
  last row, \(k=8,\ Q=1/4\). Here \(f=4\sqrt2-5>16/25=T(1/4)\),
  so each costs more than \(1/4\).

Here and below the product test only discards a value strictly between
zero and \(\cos(\pi/6)\) when it misses the three allowed positive
values with labels 3, 4 and 5. In particular the argument allows
distinct singleton targets. A preliminary attempt to infer a shared
target with this test failed. The final check uses only the energy
conclusion, which holds in both cases.

## Excluding five or more components

Suppose \(n\ge9\). Seven components violate the five-component bound
and (6). With six, each costs less than \(.25\) and has rank at most
two by the estimates above. At least three have rank two and are low,
contradicting the two-component test.

With exactly five components the four-component estimate and the
rank-five threshold sum to exactly one, so every rank is at most four.
At most one rank can be three or four since \(2(.295)+.424>1\).
At most two components have energy at least \(p_0\), by \(4p_0>1\)
and (6). If two rank-two components are low, each costs more than
\(.25\). Every other component then costs less than \(.5-p_0<.25\)
by (6), so all three must be singletons, giving total rank seven.
Thus there is at most one low rank-two component.

Without a rank three or four the total rank is now at most eight.
With one such rank and a rank-two component of energy at least \(p_0\),
the total cost is at least \(.309+p_0+.424>1\) if the larger rank
is four. If it is three, dimension nine requires another rank-two
component. It must be low. Both remaining singletons cost less than
\(p_0\). Each costs at least \(g\) together with the low component
since the graph argument excludes an edge involving a nonsingleton
(apply it to the pair if its sum is below \(g\)). Adding the three
pair bounds for this triple and halving gives at least \(g+p_0/2\).
Now \(.295+p_0+g+p_0/2>1\).

### One rank four, one low rank two and three singletons

This is the only remaining rank pattern. Let \(D\) be the low
component, \(E_D=e_D\), and retain \(h,f_i,f\) from its table.
The total for \(D\) and the singletons is at most \(.691\). Thus
\(E_D+e_S<.424\) for every singleton \(S\), by (6) on the other two.

Write \(A\) for the squared height and \(q\) for the retained cost
of the wall opposite \(S\). Whenever neither wall contacts the other
component, (3) gives
\[
 f+\frac{A}{A+1-q}\le T(.424),\qquad A\ge\frac1{4h}.
 \tag{8}
\]
Indeed \(R>1\) costs more than \(.438\). With at most one shared
component the product is negative. If \(Q>0\), its target must be a
singleton, and \(k\ge7\) admits no spherical extension. For a
nontarget singleton even \(f+1/(1+4h)>T(.424)\). Hence \(Q=0\).

Here is the remaining scalar calculation. Put
\(L=\max\{F(f),(J(\sqrt{f_1})+J(\sqrt{f_2}))^2/(2+2c)\}\),
so \(E_D\ge L\).

1. **At most one singleton avoids \(D\).** For one avoiding \(D\),
   write \(a=1/(4h)\). In every row satisfying (8) at \(A=a,q=0\),
   substituting either \(A=2a,q=0\) or \(A=a,q=2/5\) fails (8).
   The product gap gives \(A=a\), and \(q\) is zero or \(1/4\), the
   latter a simple contact to another singleton. Its shadow requires
   \(aT(.691-p_0-L)\ge1/4\), since the target leaves two singletons
   costing at least \(p_0\). This and (8) permit such a contact only
   for \((7;3)\). For two avoiding \(D\), disjoint supports give the
   forbidden product magnitude \(a\). In \((7;3)\) a shared target gives
   \(a-1/4\), and a one-way contact gives \(a-\sqrt{1+a-q}/2\) with
   \(q=0\) or \(1/4\) at the target, also forbidden. Reciprocal contacts
   violate acuteness since \(\sqrt{3/4+a}>a\).
2. **The old label must be 3.** A contacting singleton requires
   \(k\le5\) and has cost \(q\ge w=1/(4(1-c^2))\) and height
   \(A\ge w/f\). Thus its energy is at least
   \(M=F(w/(w+f(1-w)))\). For \(k=4,5\) already \(L+M>.424\).
   For \(k=3\), if one avoids \(D\), its pair with \(D\) costs at
   least \(F(f+a/(1+a))\) by (3), and adding \(2M\) exceeds \(.691\).
3. **All three contact \(A_2\).** The test \(L+3M\le.691\) leaves
   only \((3;8)\) and \((3;9)\). In both, \(w=1/3\). For any one
   of the three singletons, each of the following strengthened lower
   bounds, added to \(L+2M\), exceeds \(.691\).
   * An additional retained contact or a heavier contact gives
     \(q\ge w+1/4\) and energy at least \(F(w/(w+f(1-w-1/4)))\).
   * Contact at the first node gives at least \(F(w/(w+f_1(1-w)))\).
   * A negative wall product gives \(A\ge B=(\sqrt{w/f}+1/(2\sqrt h))^2\)
     and energy at least \(F(B/(B+1-w))\).

   Thus each singleton has just one simple contact at the second node
   and its opposite wall is orthogonal to that of \(D\). All have
   \(A=w/f\). Two of them have forbidden product magnitude \(w/f-w\).

This proves the claimed restriction of **at most four components at any
farthest vertex** for \(n\ge9\), subject to independent geometric review.

## Component estimates in dimensions nine and ten

Here the opposite walls need not be distinct. We work on one arbitrary
component of rank \(r\ge3\), allowing all other components of total
rank at most \(10-r\). The only walls that need individual data are
those which close the two directions of at least one bond. Every
remaining bond contributes (2).

**Possible contacts.** Suppose the wall closes the directions of an
old bond \(ij\). Cut that bond in the old tree. There is at most one
contact in each half. Indeed deletion of \(i\) leaves the entire
\(j\)-half connected, so that two contacts there would give a cycle
in a spherical diagram. Interchange \(i,j\) for the other half.
All native contacts are finite since each survives at least one
of the deletions. At least one is positive, so the sum \(Q\) of the
costs on other components is less than \(3/4\), by retaining a
positive native contact. There are at most two such outside contacts.
Their labels are at most five. In a target of rank two the old label
is at most five as well, since the inverse diagonal at label six or
larger is at least four. For higher ranks use the finite spherical
types. This lists every possible \(Q\), allowing repeated costs from
separate components.

A native contact of label \(m\ge6\) must be at \(i\) or \(j\).
Otherwise it would have to be isolated in the old diagram after
either deletion, which is impossible. If it is at \(i\), deletion
of \(j\) shows \(i\) is a leaf, the only other possible contact is
at \(j\), and \(Q=0\). The tested energy caps \(b\) are at most
\(.7\). For \(m\ge32\), \(\sin^2(\pi/m)<.01\) and
\(h=s^2>1.49\cdot.99-1\) by the old inverse diagonal.
Consequently \(h/(1-q_j)>100(1.49\cdot.99-1)>H(.7)\).
This excludes the entire remaining label range.

**Closed directions.** For any candidate set of native weights
\(\beta\) put \(v=\sum\beta_i\omega_i\) on this component and
\(h=|v|^2+Q-1\). By (3b) require \(|v|^2>1\), and require \(h\) to exceed each
individual outside cost, by the shadow comparison. A simple cycle
or an affine single attachment is impossible by compactness. An
entirely simply laced native union is impossible as well, since a minimal nonspherical subset would have to be Lannér.

For each old node \(j\) let \(M_j=(v\cdot U_j)^2\). If this wall
closes direction \(j\), then \(h/M_j=t_j^2\le T(b)\). Otherwise the
shadow gives \(M_j/h\le t_j^2\le T(b)\). These intervals are disjoint.
Thus the closed set is determined and the respective ratios give
lower comparisons on \(X_j=x\cdot U_j\) after applying \(J\) to their
square roots. At most four directions close. On every bond leaving
this set retain also (3a). Compare the bounds on the native axes
with \(x\cdot v<\sqrt{|v|^2-1}\) from (3b) and reject an
inconsistency.

The closed sets of different walls are disjoint. When combining two
of them, \(v\cdot v'\le\sqrt{hh'}\) is necessary. If either has
zero outside cost, \(\sqrt{hh'}-v\cdot v'\) is their actual negative
product. In this case reject a value strictly between zero and
\(\cos(\pi/10)\) if it misses every allowed label in this range.
These conditions are only used as exclusions.

**Combining directions.** Use one comparison \(x\cdot w_a\ge l_a\)
per node or bond, retaining the largest guaranteed bound on a given
support. On a bond use the corresponding actual direction, which
belongs to its two-axis cone. For distinct disjoint supports an upper
bound \(K^*_{ab}\) for the inner product is the largest old correlation
between the supports, by the factorization in (9). On overlapping
supports use one. Every nonnegative multiplier vector \(u\) gives
\[
        e_D\ \ge\ 2\sum_a l_a u_a-\sum_{a,b} K^*_{ab}u_a u_b
\]
by expanding \(|x_D-\sum_a u_a w_a|^2\). Thus only an explicit
inequality is needed for each choice. The checker includes the single
and pair tests and improves one multiplier at a time on a rational
grid. Every iterate proves its own lower bound. No optimality claim
is used.


[The calculation](../../scripts/check_compact_component.py) with
[cap .70](../../results/compact_component_profiles_20261222.json)
gives the following lower bounds in thousandths. A dash means the
type does not occur. The cap itself is reported when the estimates
exclude all smaller energies.

| Rank | A | B | D | E | F | H |
|---|---:|---:|---:|---:|---:|---:|
| 3 | 313 | 298 | – | – | – | 298 |
| 4 | 309 | 492 | 414 | – | 492 | 309 |
| 5 | 448 | 579 | 517 | – | – | – |
| 6 | 505 | 633 | 577 | 618 | – | – |
| 7 | 560 | 678 | 628 | 700 | – | – |
| 8 | 613 | 700 | 670 | 700 | – | – |
| 9 | 659 | 700 | 700 | – | – | – |
| 10 | 700 | 700 | 700 | – | – | – |

For example, the only rank-four possibilities below \(.388\) are
\(A_4,H_4\), with the same wall closing all four directions. For
\(A_4\) it has label five at one end and for \(H_4\) it has label
three at the end away from the five. Neither has an outside contact.
There is no claim that these data extend to polytopes.

## Restrictions on four components

We now suppose that the four components have total rank nine or ten.
The argument for a triple costing more than \(.424\) still works.
In its proof the three individual costs are below \(.157\), so the
bound used there on the tangents holds on those three components.
For an orthogonal pair sharing two outside targets use instead (3b).
It gives \(s_i^2>Q_i\ge1/2\), already more than needed.
In particular a rank-six or rank-seven component must have type A.

For later use let \(Q\) be the total foreign cost at any opposite,
\(w\) the retained native cost on the selected edge and \(e\) the
energy of its own component. At a contacted direction \(l\) on a
foreign component let \(q_l\) be its cost and \(X_l=x\cdot U_l\).
The native part of \(v\) perpendicular to the selected axis is a
nonnegative combination of retained normals, so its product with
\(x\) is nonnegative. By strict interiority and (1),
\[
 \sum_l\sqrt{q_l}\,X_l
   <s-\sqrt{s^2+1-w-Q}\,J(t)
   =\sqrt{1-w-Q}\,J(t).
\]
By the shadow estimate \(X_l\ge J(\sqrt{q_l}/s)\). Multiply
through by \(s\), using \(J(t)\le\sqrt e\). This yields
\[
 Q<\frac{4e(1-w)}{1+3e}.
\]
When there is just one target the sharper test
\(Q F(Q/s^2)<(1-w-Q)e\) also holds.

### A nonsingleton costs more in a pair

In fact whenever at least one of \(D,E\) is not a singleton,
\[
                         e_D+e_E\ge g.
\]
For a common wall on a nonsingleton use a direction with a retained
native contact. An arrow involving the other component forces the
bound by (4). With no arrow use (5) or the \(R>1\) bound. Indeed
the two foreign parts have norms smaller than their heights by (3b),
so the product is strictly negative.

Suppose instead that the sum is less than \(g\) and the nonsingleton
has distinct opposites somewhere. Some bond has distinct opposites,
so \(e_D\ge p_0\). The other component has \(e_E<g-p_0<.05\)
and must be a singleton by the preceding paragraph and (2).
Its wall is pure by the bound on \(Q\). A connected diagram of rank
at least three has \(K\ge1/\sqrt3\) on each bond, so the nonsingleton
must be \(A_2\). Write \(a=e_E\). Each of its two squared edge tangents
is at least \(t=1/(1+4H(a))\). Indeed an arrow to the singleton gives
squared height at least \(1/(4T(a))\) and otherwise the negative
product gives \(1/(4H(a))\). The two spatial directions after
projection are the old dual axes. A contact to the other node would
give a retained contact as in the common-wall argument applied to
this direction.

By (10) the two projected normals must meet, since the proof there
applies also to projected products of magnitude at least one.
Then (3) gives \(T(e_D)\ge4t/3\). For \(a\le .045\) this implies
\(e_D>g\). For \(.045<a<.05\) it gives \(e_D>g-.045\).
These contradictions prove the bound.

### A shared wall at low energy

Let \(D\) have rank three or four and \(e_D<\sqrt2-1\). Then some
wall closes at least two of its directions. Indeed, if all are
distinct, the component estimates using (2) already suffice (for \(D_4\), use the exact \(K^2=1/2\)) except
in types \(A_3,A_4\).

Take consecutive directions \(i,j\), project \(c_i\) off the other
old normals and normalize it as \(C=\sqrt h\,p-v\). In the plane
write \(l\) for the coefficient of \(v\) along the unit vector
toward \(U_j\) perpendicular to \(U_i\). Put \(K=K_{ij}\). By (3a),
\[
 h+\frac{m}{h-m}\le H(e_D),\qquad
 m=(K\sqrt{1+h-l^2}+l\sqrt{1-K^2})^2.
\]
For fixed \(h\) the last expression increases with both \(K\) and
\(l\) while \(v\) is in the two-axis cone. If \(c_i\) contacts
\(k\ne i\), take the neighbour \(j\) of \(i\) toward \(k\).
Let \(C^-\) denote the old inverse after deleting \(i\), and let
\(q_R\) be the retained cost after deleting both \(i,j\).
Resolving the component along that perpendicular vector gives
\[
 l\ge\frac{C^-_{jk}}{2\sqrt{C^-_{jj}(1-q_R)}}.
\]
In \(A_3\) this gives \(l\ge1/3\) and \(K^2\ge1/3\). In \(A_4\)
it gives \(l\ge1/4\) and \(K^2\ge3/8\). For a contact beyond \(j\)
use \(q_R\ge1/4\) at distance two and \(q_R\ge1/3\) at distance
three. In each case the two bounds above are incompatible. In fact, after inserting the two lower bounds the resulting
expression for \(m\) is concave in \(h\). For \(h\le3/2\) it
exceeds \(7h/8\) by checking the endpoints, and for \(h\ge9/2\)
use \(m\ge h/3\). Between these thresholds check the two endpoints
again to get \(m\ge ah+b\), with \((a,b)=(5/12,.716)\) and
\((7/16,.660)\) respectively. The lower estimate
\[
 h+\frac{m}{h-m}\ge\frac{a+b+2\sqrt b}{1-a}>H(\sqrt2-1)
\]
follows by minimizing the rational expression with \(m=ah+b\).
It follows that every opposite is pure within this component.

Now take three consecutive axes \(a,b,c\) and clear the foreign
components from their opposites, normalizing to unit square.
The resulting normals are
\(C_j=s_j p-\sqrt{1+s_j^2}\,U_j\).
Write \(g_{ij}=-C_i\cdot C_j\). The proof of (10) applies directly
to these three normals in pairs. As \(K_{ac}\ge1/3\) for such a
triple in \(A_3,A_4\), it gives \(g_{ac}<1/2\), and
\(K_{ab},K_{bc}\ge1/\sqrt3\) give \(g_{ab},g_{bc}<1/4\).
Thus the Gram is strictly diagonally dominant and positive definite.
Projection off all three is feasible as before. The squared hyperbolic
sine \(D\) for this projection has the lower bound
\[
 D\ge s_b^2+\frac{s_a^2+s_c^2+2g_{ac}s_a s_c}{1-g_{ac}^2}.
\]
Here inverse positivity permits setting the other two products to
zero in the lower bound.

Set \(y=s_b^2/(1+s_b^2)\). From acuteness
\(s_a^2,s_c^2\ge1/(3y-1)\).
The factorization \(K_{ac}=K_{ab}K_{bc}\) and acuteness give
\(g_{ac}\ge(1-y)s_as_c\), in particular \(y>1/2\). Hence
\[
 D\ge\frac{y}{1-y}+\frac{1}{2y-1}
     \ge 2+2\sqrt2 = H(\sqrt2-1).
\]
This proves the shared-wall assertion.

The [arithmetic](../../scripts/check_compact_light.py) and [record](../../results/compact_light1_20261223.json) include the nonadjacent ties. Cutting any bond on the path between two tied nodes gives at most one contact on either side by deleting the opposite node. A contact of label at least six still requires adjacent tied nodes, since its extension has to be isolated after the other deletion.

### A small total on three components

Suppose three components have total energy at most \(.495\) and the
fourth has rank \(r\ge6\) in dimension 9 or 10. In this paragraph
write \(x_i\) for the scalar on a singleton axis and \(a_i=s_i^2\)
for the squared height of the selected opposite of component \(i\).
By (6) the three energies lie between \(.04\) and \(.228\). A rank
of three or more is too expensive. Thus there are three singletons,
or two and a low dihedral component. For a dihedral use its common
opposite. Write \(f_i\) for the largest squared edge tangent on the
component, and \(q_i\) for the largest retained cost on its directions.
Then \(a_i/(1-q_i)=f_i/(1-f_i)\le H(e_i)\). For a dihedral
\(q_i\ge1/4\) even in the absence of foreign contacts.

Draw an arrow from a component to each other component contacted
by its opposite. We first show there is at most one such arrow
from each of the three, and that the target cost is less than \(1/2\).
This follows from the low dihedral table for the dihedral. For a
singleton \(i\), let \(w_j\) be the cost at a target and \(X_j\)
the projection onto its contacted axis. The strict interior point
condition on its wall gives
\[
 \sum_j\sqrt{w_j} X_j < s_i-\sqrt{1+s_i^2-q_i}\,x_i
          \le \sqrt{1-q_i}\, J(\sqrt{f_i}).
\]
Use \(X_j\ge J(\sqrt{w_j}/s_i)\) by the shadow estimate. Multiplying
by \(s_i\) gives \(q_i/2<(1-q_i)2e_i/(1-e_i)\), so \(q_i<.542\).
Two contacts would have to be to the other two singletons with
cost \(1/4\) each. Then \(x_j+x_k<\sqrt{2e_i}\). But each of
\(x_j,x_k\) is at least \(J(\sqrt{1/(2H(.228))})\), and their
squares sum to at least \(p_0\), a contradiction. With one contact
of cost at least \(1/2\), the same inequalities give
\(e_i>J(\sqrt{1/H(.228)})^2>.228\).

Consequently a singleton points only to another singleton, to an
\(A_2\) node, or to an endpoint of a large \(A_r\). All contacts have
weight \(1/2\). The respective costs are \(1/4,1/3,r/(2(r+1))\).
For this list use the finite inverse diagonals. A reciprocal pair
could only involve two singletons. It would require
\[
 \sqrt{a_i a_j}\ \ge\
  \tfrac12(\sqrt{a_i+3/4}+\sqrt{a_j+3/4})
 \ \ge\ \sqrt{3/4+\sqrt{a_i a_j}}.
\]
This forces \(\sqrt{a_i a_j}\ge3/2\), whereas it is at most
\(3H(.228)/4\).

**An unlinked pair.** If neither points to the other then
\(R=f_i+f_j<1\). Indeed equality gives a null point. For \(R>1\)
use the common perpendicular points in (15) on the two perpendicular
axes. One has loss \((R-1)(1-f_i)/f_j\). This increases separately
in both variables up to \(z=T(.228)<2/3\). Even at \(z,z\) the
required pair energy exceeds \(.456\). Now (5) applies. The two
opposites have strictly negative product since they can share at
most one target. They cannot share one. On any possible common
target of rank \(d\), the cross term is at least \(1/(2(d+1))\)
and the two costs are \(w=d/(2(d+1))\). This gives
\(\sqrt{a_i a_j}\ge1/2+1/(2(d+1))=1-w\), contradicting \(R<1\).

Thus the negative product magnitude is \(\sqrt{a_i a_j}\). If it
exceeds \(1/2\) it is at least \(1/\sqrt2\). Having either
\(q_i\) or \(q_j\) at least \(1/4\) would force a pair energy
at least \(J(\sqrt{2/3})>.495\) by (5). A product of magnitude at
least \(\cos(\pi/5)\) is likewise impossible. So a heavier product
can occur only on two pure singletons and must equal \(1/\sqrt2\),
leaving less than \(.081\) for the third component. This too must
be a pure singleton by the dihedral table and the shadow bounds
\(H(.081)T(.228)<1/3,\ H(.081)<3/7\). Two heavier pairs would
exceed the total by (5) and (6).

If all three are pure singletons, three products of magnitude \(1/2\)
are affine. With one heavier pair the two squared heights on it
equal \(h=1/\sqrt2\) and the other equals \(h/2\). Project the
remaining opposite off that pair. With \(F=2h/(1+h)\) and
\(f=(h/2)/(1+h/2)\) the loss is
\((F+f-1)(1-F)/f\), forcing energy greater than \(.495\).
The sign check is the one used in (15). This proves that on every
remaining unlinked pair \(a_i a_j=1/4\).

**A directed pair.** For an arrow \(i\to j\) of cost \(w\) at a
node of squared tangent \(f_{jl}\), the product magnitude is
\(s_i s_j-\sqrt{w a_j/f_{jl}}\). A nonzero value would give
\[
 s_i\ge\frac{1}{2\sqrt{T(e_j)}}+\frac{1}{2\sqrt{H(e_j)}}
       =\frac{1}{2\sqrt{e_j}} .
\]
Thus \(3H(e_i)e_j\ge1\), forcing both energies above \(.21\).
The third component \(k\) costs less than \(.075\) and cannot point
to \(i\), since \(3H(.075)T(.228)<1\). But an unlinked pair \(i,k\)
costs at least \(J(1/\sqrt3)>.495-.21\), again impossible.
We have proved the exact equations
\[
 \begin{array}{ll}
 a_i a_j=1/4 &\text{on an unlinked pair},\\
 a_i=w/f_{jl} &\text{on }i\to j.
 \end{array} \tag{16}
\]

If there is a dihedral, (16) determines both singleton heights.
For an arrow from the dihedral to a singleton \(i\), use
\(a_i=(1-q_i)/(4a_D-1)\). For an arrow in the other direction
use \(a_i=1/(3 f_{Dl})\). Otherwise use \(a_i=1/(4a_D)\).
Check the equation between the two singletons and the bounds on
each. Here the fourth component has rank six. An arrow to it can
only have cost \(3/7\).

For three singletons suppose one points to the large component.
There is at most one such arrow. An unlinked pair of this singleton
and another with an outgoing arrow would require pair energy at
least \(J(\sqrt{7/12})\), leaving less than \(.04\) for the third.
Thus at most one other arrow occurs and its target must be the
first singleton. It follows from (16) that the squared height of
the first singleton is \(1/2\), or satisfies
\(a_i(4a_i-1)=1-w\) with \(w\ge3/7\). In either case \(a_i<.53\).
The interior point test fails since
\((3/7)J(\sqrt{(3/7)/.53})^2>(4/7)\cdot .228\).

Only three arrow patterns among the singletons remain. Equations
(16) give the following squared heights, up to permutation. The
positive solution on a cycle is constant since iterating the strictly
decreasing map \(t\mapsto1/4+3/(16t)\) three times still gives a
strictly decreasing map.

| Arrows | Squared heights |
|---|---|
| \(1\to2\) | \(a,a,1/(4a)\), \(a=(1+\sqrt{17})/8\) |
| \(1\to2\to3\) | \(1/2,3/4,1/2\) |
| \(1\to2\to3\to1\) | \(d,d,d\), \(d=(1+\sqrt{13})/8\) |

**Testing the other component.** The large component has
type \(A_6\) or \(A_7\).
For a direction in the large component write \(s\) for the height,
\(b_j\) for its opposite's weights toward the three singletons,
\(Q=\sum b_j^2\), \(t\) for the edge tangent and \(X\) for the
projection of \(x\) on that axis. To prove \(X>L\), suppose otherwise.
Then
\[
 s^2\le (1-Q)H(L^2),\qquad
 b_j^2\le s^2 f_j,\qquad
 s\sqrt{a_j}-b_j\sqrt{1+a_j-q_j}-\tfrac12 b_{\mathrm{target}(j)}
 \ \in\ \{0,\cos(\pi/m):m\ge3\}\cup(1,\infty)
\]
with the last term zero when \(j\) has no target. The first two
bounds exclude \(b_j^2\ge3/4\) since all \(f_j\le1/2\). For the
other weights test the three product gaps throughout the interval
for \(s^2\).

In the cycle case with all \(b_j=0\), the product \(1/2\) would give
\(s^2=1/(4d)\). The three singleton opposites are mutually orthogonal.
Any native simple contact now gives the affine four-armed star, and a
native label four gives the affine three-armed star with squared bond
weights \(1/2,1/4,1/4\). Thus all native weights are at least
\(\cos(\pi/5)\). Two such contacts exceed \(1+s^2\) in the spatial
norm, and a single one can only occur at a chain endpoint by its
inverse diagonal. At either rank the required weight falls strictly
between \(\cos(\pi/7)\) and \(\cos(\pi/8)\). Product \(1/\sqrt2\)
gives an affine three-node subdiagram with two singleton opposites,
so the first remaining possibility is at least \(\cos(\pi/5)\).

For a wall with \(Q=0\) the preceding tests give a lower bound on
\(s^2\), and \(s^2/(1+s^2)\le t^2\le T(L^2)\). In the plane of
the large axis and any singleton \(j\) use the two feasible points
with coordinates
\[
 \left(\min\bigl(t,(1-f_j)/t\bigr),\sqrt{f_j}\right),\qquad
 \left(t,\min\bigl(\sqrt{f_j},(1-t^2)/\sqrt{f_j}\bigr)\right).
\]
Indeed the projected walls are pure on the two perpendicular axes.
These are the intersection or the two common perpendicular endpoints.
At either point \((u,v)\), inequality (1) gives
\(x_j\ge (1-\sqrt{1-u^2-v^2}-Lu)/v\). Take the stronger of these
bounds and \(J(\sqrt{f_j})\) on each singleton, and add the squares.


Here are the rational bounds in the
[three-component check](../../scripts/check_compact_three_small.py)
and its [execution record](../../results/compact_three_small_20261222.json).
Use the individual squared tangent bounds and the joint corner bounds
on unlinked pairs for the upper bound on the large component. The
last column bounds the three small energies from below **under**
\(X\le L\), by subdividing the squared tangent into 256 equal intervals.

| Pattern | Large energy at most | \(L\) | \(s^2\) at least if \(Q=0\) | Small sum at least |
|---|---:|---:|---:|---:|
| One arrow | .551134 | .568 | 1.65 | .898 |
| Path | .509512 | .55 | .99 | .850 |
| Cycle | .575652 | .58 | 1.13 | .597 |

Each entry in the last column exceeds \(.495\). Thus \(X>L\) at
both endpoints of the large chain. Their correlation is \(1/r\),
so its energy exceeds \(2L^2/(1+1/r)\ge12L^2/7\). This contradicts
the second column in each row.


### Four nonsingletons

The ranks of four
nonsingletons summing to nine or ten are
\((3,2,2,2),(4,2,2,2),(3,3,2,2)\). There must be exactly one low
dihedral \(D\). If none is low, use the component floors. If at
least two are low, each costs more than \(1/4\) by the low-pair
calculation. Define
\[
           S=1-p_0-.298,\qquad b=S-e_D .
\]
Then \(e_D<S-p_0<.167\). Among the other three components at
least two have energy at most \(b\), and at least one of these
is dihedral. Use the low table. Its surviving entries have no
outside contacts. Write \(h\) for the squared height of the common
opposite and \(f=\max f_i\) for the larger squared tangent.

Consider any opposite of one of the two selected components.
If it has no contact to \(D\), its squared height \(a\) and
squared tangent \(u\) obey
\[
              a\ge1/(4h),\qquad u\le t=T(S)-f.
\]
Indeed the products have magnitude at least \(1/2\), and the
case \(R>1\) costs more than \(.438>S\). If it contacts \(D\)
at a node with squared tangent \(f_j\), the cost \(w\) requires
\[
                 a\ge w/f_j,\qquad
                 e_{\rm source}\ge F(w/(w+(1-w)f_j)).
\]

The scalar comparisons in the checker separate these alternatives.
A contact is possible only at the second node of \(A_2\), with
\(w=1/3\). In those rows avoiding \(D\) is impossible. A nonzero
product with its opposite would require
\(a\ge(\sqrt{w/f_j}+1/(2\sqrt h))^2\), too large. Thus both selected
walls have \(a=w/f_j\). As \(3a>H(b)\), neither can contact any
other component, which would add at least \(1/3\) in retained cost.
Their product magnitude \(a-1/3\) is forbidden.

Otherwise use the selected dihedral \(B\). Since \(t<2/3\), if its
opposite is common its height must occur in the list used for low
dihedrals. The only exception to that list based on energy rather
than \(f<2/3\) has a singleton target, absent here. All allowed
heights violate the product gap with \(D\).
If the two opposites are distinct, \(t\ge1/2\) is necessary and
only \(D=I_2(7)\) with one simple contact survives. Each squared
height is \(a=1/(4h)\) since the next value \(1/(2h)\) exceeds
\(t/(1-t)\). Each needs an extra contact since
\(t a/(1+a)<1/4\) whereas the product of the squared tangents is
at least \(1/4\). Its cost must be below \(3/8\). A contact inside
\(B\) rotates the projected spatial direction toward the other axis
by an angle with sine at least \(1/(2\sqrt{1+a})\). This gives
a mutual cosine greater than \(t\), impossible. Thus both contact
the same remaining \(A_2\), as a rank at least three costs at
least \(3/8\). Their projected contact is at least
\((1/6)/(1-1/3)=1/4\), forcing energy greater than \(b\) by (10)
with the corresponding contact in its proof.


The [dihedral comparison](../../scripts/check_compact_nonsingle.py)
checks these alternatives by outward rational enclosures
([record](../../results/compact_nonsingle_trial1_20261222.json)).

### A component of rank five

The ranks \((5,3,1,1)\) cost more than
\(.448+.298+p_0>1\). For \((5,2,2,1)\) recall that a low dihedral
and any other component cost at least \(g\) together. Choose a
direction with a retained native contact on the low dihedral and
use (4) on an arrow. Without an arrow (3b) gives strictly negative
product by Cauchy on the foreign parts. Use (5) or the \(R>1\)
bound. If either dihedral is low, the other costs at least \(1/4\)
and \(.448+1/4+g>1\). Otherwise the singleton costs less than
\(.017\), so is pure by the bound on \(Q\). Every dihedral wall
has squared height at least \(1/(4H(.017))\), by the shadow
estimate for an arrow to this singleton or the negative product
otherwise. This forces energy above \(.35\) in both dihedrals.


### A dihedral component and two singletons next to rank five

Assume their combined energy is below \(b=.552\). Write \(D\)
for the dihedral component. Its energy is below \(c=.285\) by (6).

**Common opposite.** The pair of \(D\) and either singleton costs
at least \(g\). Indeed choose the direction of \(D\) with the higher
retained cost, at least \(1/4\). Any arrow between the two costs
\(g\) by (4). With no arrow use (5) or the \(R>1\) bound, since
a negative product gives \(h_i h_j\ge1/3\). Orthogonal products would
need two shared contacts, impossible here. To see this last assertion,
write \(Q\) for the total foreign cost on the common opposite and
\(w\ge1/4\) for the higher native retained cost. The interior-point
estimate above gives
\[
 Q<\frac{4c(1-w)}{1+3c}<1/2.
\]


Write \(k\) for the old label and \(l\) for the largest contact
label. The inequalities
\[
 \frac1{4\sin^2(\pi/k)}-1\le s^2\le 3H(c)/4,\qquad
 (4/3)\cos^2(\pi/l)-1\le s^2\le H(c)\sin^2(\pi/l)
\]
give \(k,l\le10\). Use the dihedral formulas with zero foreign cost,
\(1/4\) on a singleton or \(5/12\) on the rank-five target. Only the
first two alternatives survive these scalar tests. Both singleton
energies are below \(.235\). Each singleton therefore has at most
one contact, of cost less than \(1/2\), as before. There is only one
other singleton.

For these finitely many cases use closed intervals for the squared
heights \(a_1,a_2\) of the singleton opposites. With foreign cost
\(q_i\), they lie between \(q_i\) and \(H(.235)(1-q_i)\). Check
the actual wall products, the shadow bounds and the pair energies.
On any unlinked pair with squared tangents \(f,u\), require the
energy to be at least \(F(f+u)\) if \(f+u<1\). Above one, use both
losses in (15), \((f+u-1)(1-f)/u\) and its interchange. At a box
straddling one take the smaller energy floor of the two regimes.
Add each pair floor to the individual bound on the third component,
and sum the three pair floors against \(2b\).

**Distinct opposites.** The old correlation must be \(1/2\) by (2).
The two projected spatial directions are exactly the two old dual
directions. Indeed if either has a contact at the other node it
makes an angle \(\theta\) with its own direction with
\(\sin\theta\ge 1/(2\sqrt{1+H(c)})\). The projected height after
clearing foreign components is at most the full axial hyperbolic sine.
By the angular order in the proof of (10) the mutual cosine is at
least \(\cos(\pi/3-\theta)>.7\), contradicting (2) with this improved
cosine. The projected normals are orthogonal. A nonzero actual
contact would give (10), and any shared retained component contributes
at least \(1/12\) by the finite inverse entries up to rank five.
For projected contact \(G\ge1/12\) below one, the proof of (10) gives
loss at most \((1-G)/(3(1+G))\), also impossible. Thus no retained
target is shared by these two walls.

Write \(f_1,f_2\) for the squared tangents of the two dihedral axes.
Orthogonality gives \(f_1 f_2=1/4\). The two replacements meet at
squared Klein norm \(R=(f_1+f_2-1/2)/(3/4)\le T(c)\).
In particular \(.39<f_i<.641\). Each dihedral opposite can have
singleton contact weights zero, \(1/2\) or \(1/\sqrt2\) by the
shadow bounds \(w\le(1-w) f_i T(c)/(1-f_i)\). Its cost on the
rank-five component is zero or one of
\(5/12,1/2,5/8,2/3,3/4,5/6\) by the spherical inverse diagonals.

The two singletons together cost less than \(c\). If unlinked they
are pure, with actual product \(-1/2\), by (5) and the retained
contact test. Each could share at most one target since the total
foreign cost is less than \(2/3\) and both available targets have
rank at least two. Otherwise (4) forces a single simple outgoing
contact on the source, and \(H(e_i)T(e_j)\ge1/3\). A positive
additional product magnitude between the singleton opposites would
give \(3H(e_i)e_j\ge1\), impossible by splitting at \(e_i=c/2\).
The target energy is less than \(.15\), by checking
\(3H(c-e_j)T(e_j)<1\) on \([.15,c]\). Thus the target can only
be pure or have a simple contact on \(D\).

For the squared tangent \(y\) of the second singleton, the first
squared tangent is therefore \((1-y)/(1+3y)\) in the pure pair case
and \(1/(1+3y)\) when it points to the second. In both cases
\(y>.1\) from the upper bound \(T(c)\) for the first. This leaves
two continuous variables \(f_1,y\). On their intervals check the
product gaps, shadow inequalities and pair energies as before.
When a singleton and the two dihedral opposites are unlinked use
also \(R\) against its squared tangent. The two normalized projected
dihedral normals are orthogonal, so the sum of these normals weighted
by their heights is a positive multiple of the single auxiliary
normal \(p-Y/R\) for the displacement \(Y\) of their intersection.
The two-axis construction applies with \(Y/\sqrt R\) in place of
one axis. Each selected dihedral product is nonpositive because the
coefficient of \(Y\) is at most one, and all remaining inequalities
hold by the positive combination argument.


[Exact subdivisions](../../scripts/check_compact_dihedral_pair.py)
exclude all these intervals. The [bounded run](../../results/compact_dihedral_pair_20261222.json)
has 519 terminal boxes in the common case and 35, 17 and 3 in the
three distinct cases respectively. A box is closed only when one of
the displayed necessary inequalities fails throughout. This accounts
for \((5,2,1,1)\) and completes the rank-five alternatives.

### A shared wall in each of two components

The remaining four-component rank distributions are
\(4411,4311,4321,3321,3331,4221\), where each digit gives a
rank. We first treat all but the last. The following calculation
uses the [component wall list](../../scripts/check_compact_anchors.py)
in ranks three and four. In this calculation call a component of
rank three or four small if its energy is below \(.414\). A shared
wall exists there by the preceding argument.

Run the component comparison with nonadjacent ties included,
retaining every choice of disjoint sets of directions closed
by shared walls. The actual family of all shared walls occurs
in this list. Thus each bond outside these sets has different
opposites and (2) applies. For each choice take the shared wall of
least upper foreign cost, breaking ties by lower height. Keep the
smallest valid component price whenever this same wall recurs.
The small excess in the list cutoff \(.414214\) is harmless.
Every selected wall has zero foreign cost, as checked on the list.
Call it the selected wall of the component. Write \(h_A\) for its
squared height, \(J_A\) for its closed directions, and \(f_i\)
for their squared tangents.

For two small components \(A,B\), require
\(\sqrt{h_A h_B}\) to be an allowed positive product. On each
\(i\in J_A,j\in J_B\), set \(R=f_i+f_j\). Use \(F(R)\)
when \(R<1\), with \(F(u)=J(\sqrt u)^2\). For \(R>1\) the
common perpendicular endpoints give
\[
 e_A+e_B\ge F\left(1-(R-1)
             \min\{(1-f_i)/f_j,(1-f_j)/f_i\}\right).
\]
In this second case also use \(e_A+e_B\ge 2\sqrt5-4\) by
the [pentagon bound](compact_wall_prices.md). These tests on
perpendicular axes apply whenever neither wall contacts the
other component. Indeed removing the other old normals leaves
the projected walls perpendicular to the coordinate directions
of the other component. If \(R>1\) these two sides are disjoint,
so the polygon has at least five sides.

The product and pair tests, even omitting the pentagon bound and
allowing \(e_A+e_B\le 1-p_0\), leave only the following pairs
of types. The [record](../../results/compact_anchors1_20261223.json)
also lists the individual contacts on the two walls.

| Ranks | Pairs |
|---|---|
| 3 and 3 | \(B_3,H_3\) or \(H_3,H_3\) |
| 3 and 4 | \(A_3,H_4\), \(B_3,H_4\) or \(H_3,H_4\) |
| 4 and 4 | \(H_4,H_4\) |

In each row let \(D\) be the last \(H\) type displayed.
Its selected wall closes every direction. Every diagonal of the
old inverse on \(D\) exceeds \(3.60\), so any contact to \(D\)
costs more than \(.90\). The two other components each cost less
than \(1-2(.298)\) in energy. Their walls cannot make that
contact since \(t^2\ge Q\) and \(F(.90)>1-2(.298)\).
Their squared heights are therefore at least \(a=1/(4h_D)\).
The pair price with either of these components is at least
\[
 M_D=\min\{2\sqrt5-4,\ F(\max f_i+a/(1+a))\}
        >1-.298-p_0 .
\]
In \(3331\) all three components of rank three are small by
the pair bounds. Thus \(M_D+2(.298)>1\) gives the contradiction.

For \(4321\) and \(3321\) the components of rank three or four
are again small, since \(.414+.298+g>1\). Now \(M_D\) with
the singleton forces the dihedral to be low. Apply its table,
testing the product and pair price with \(D\) and the other
selected wall. The outside cost \(1/3\) would require an absent
\(A_2\), and \(3/8\) can occur only at the other selected
component if it is \(A_3\). The surviving triple is \(H_4\)
with its simple end contact, \(B_3\) with simple contacts at
both ends, and \(I_2(9)\) with a single simple contact and zero
foreign cost. A singleton cannot contact \(I_2(9)\) since its
minimum cost exceeds one. Its squared height must satisfy all
three product tests. The singleton calculation below excludes it.

### Heights of the remaining singletons

For \(4311,4411\), at least one of the first two components is
small. If one has energy at least \(.414\), keep only this lower
bound and the fact that contacts to it cost at least \(3/8\).
Otherwise use the two selected walls. Denote by \(E\) the resulting
lower bound on the first two energies together, and put \(b=1-E\).

For a singleton write \(a\) for the squared wall height,
\(q\) for the total cost of its contacts, \(f=a/(1+a-q)\),
and \(x\) for its coordinate of the original vector. From
(1), (3b) and the [contact inequality](compact_wall_prices.md),
\[
 q<a\le(1-q)H(b),\quad q< b(3+b)/(1+b)^2,\qquad
 F(f)\le x^2<(a-q)/(1+a-q).
\]
Here \(b<.41\), so \(q<3/4\). A contact with the other singleton
has label at most five. In a specified large component a contact
at \(i\) of weight \(t\) costs \(w=t^2 C_{ii}\). If the selected
wall has spatial part \(V\), require
\[
 \sqrt{a h_A}-t V\cdot\omega_i\in
             \{0\}\cup\{\cos(\pi/k):k\ge3\}\cup(1,\infty).
\]
In the absence of contact omit the subtraction and require a
positive product. For positive \(t\) require \(a t_i^2\ge w\)
at the target. Formula (3a) on these two axes gives a pair
price \(F(L/(1+L))\) with
\(L=a/(1-q+w)+w/(a-w)\). Also
\(\sqrt{w}J(\sqrt{w/a})+\sqrt{1+a-q}\,x<\sqrt a\)
by strict interiority. On an uncontacted selected component
use the perpendicular pair prices.

Use these same comparisons between the two singleton walls.
In their product subtract the contributions of each contact
to the other singleton and any common target. A target with
unknown diagram contributes between zero and \(3/4\) by Cauchy.
A contact to the other singleton contributes its weight times
the other native coefficient \(\sqrt{1+a-q}\). Include either
direction of contact and both simultaneously. Test all possible
labels through eleven in the product conditions, enclosing the
entire tail above \(\cos(\pi/12)\).

To combine the four energies use the larger of each pair price
and the sum of the two individual prices. The sum on two disjoint
pairs is a lower bound. Another is half the sum of three prices
on a triangle plus the fourth individual price. Finally, for a
fixed interval for \(x\), use its upper endpoint \(v\) to infer
a price on every other component by subtraction of \(v^2\)
from a pair price. If the perpendicular axes meet at a common
corner with squared tangents \(f,y\), (1) also gives on that
other component the price
\[
      \frac{\max(0,1-\sqrt{1-f-y}-v\sqrt f)^2}{y}.
\]
For the individual singleton price retain the lower endpoint
squared. This last comparison uses the same \(x\) against
several different corners.

The [checker](../../scripts/check_compact_four_small.py) intersects
the height intervals from the product conditions and subdivides
closed intervals as needed. Every discarded region violates one
of the comparisons above throughout that region. The
[complete check](../../results/compact_four3_20261223.json)
includes the last \(I_2(9)\) case.

### Two dihedral components and a singleton next to rank four

Write \(A\) for rank four, \(D,B\) for the two dihedrals and
\(S\) for the singleton. We give the comparisons for the
[remaining case](../../scripts/check_compact_two_dihedrals.py).

**If \(e_A\ge.414\)**, first consider any low dihedral \(D\).
Then \(e_D+e_S>.32\). An arrow either way gives this by (4)
with \(b\ge1/2\), using the direction of \(D\) with a retained
native contact. Without such an arrow the product of the
opposites is strictly negative by (3b). A squared height \(h\)
in the low table then forces a singleton height squared
at least \(a=1/(4h)\). In each row \(F(\max f_i+a/(1+a))>.32\),
which suffices by the perpendicular comparison and the pentagon
bound. Since \(.414+.32+p_0>1\), both dihedrals must be low.
They would both have type \(I_2(8)\) with cost \(1/4\) at \(S\).
The shadow gives \(t_S^2\ge 1/(4h)\), and the sum of the four
lower bounds now exceeds one.

If neither dihedral is low, then \(e_S<.051\) and its wall is
pure. We need \(e_D+e_S>1-.414-p_0\). If the opposites of
\(D\) are distinct, the old label is three by (2). The
[reciprocal comparison](compact_distance_paths.md) gives, with
\(v=T(.051)\), both \(X_i\ge\sqrt{1+3v}-\sqrt{3v}\).
Taking the two axes together already gives
\(e_D\ge4(\sqrt{1+3v}-\sqrt{3v})^2/3\).
For a common opposite use (4) for an arrow to \(S\).
Otherwise put \(y=t_S^2\le v\). Taking a direction with a
native retained contact gives
\(f_i+y\ge (1-y)/(1+2y)+y\), decreasing up to \(v\).
Use the same perpendicular comparison as before.

**If \(e_A<.414\)**, use its selected pure wall. Suppose first
that neither dihedral is low. Thus \(e_S<1-e_A-2p_0\) and the
contact inequality excludes an arrow to \(A\), which would cost
at least \(2/5\). Applying the gap \(h_A h_S\ge1/4\) to the
selected walls leaves only \(H_4\). Since
\(e_A+e_S<1-2p_0<2\sqrt5-4\) we must have
\[
 f_S\le T(1-2p_0)-\max f_i<.15 .
\]
The only possible product is \(1/2\), so \(h_S=1/(4h_A)\).
Even an outside cost of \(1/3\) would give too large an \(f_S\).
Now \(S\) is pure and \(M=F(f_S+\max f_i)>.445\).
Every opposite from either dihedral has squared height at
least \(b=1/(4h_S)\), by contact or by shadow.

Each dihedral has energy below \(c=1-M-p_0<.29\). Distinct
opposites would require label three. After clearing the other
components a contact to the other dihedral node would tilt a
normal toward the other axis through an angle of sine at least
\(u=1/(2\sqrt{1+H(c)})\). The two spatial directions stay
in order since each wall closes its own axis alone in the pair.
The mutual cosine is therefore at least
\((\sqrt{1-u^2}+\sqrt3\,u)/2\), too large by the proof of (2).
Without tilt the projected contact is at least \((b-1)/2>1/4\).
Indeed \(st-\sqrt{(1+s^2)(1+t^2)}/2\) is increasing for both
heights at least \(\sqrt b\). The proof of (10) then gives at
least \(F(4/5)>c\). So both dihedrals have common walls.
This contradicts \(2F(b/(b+3/4))+M>1\).

Finally take a low \(D\). Its common wall cannot contact \(A\)
since its positive outside costs are at most \(3/8\). A cost
of \(3/8\) has no target. A cost of \(1/4\) necessarily targets
\(S\), and \(1/3\) requires \(B=A_2\). Test the product and
all perpendicular comparisons between the selected walls of
\(A,D\). Let \(C\) denote their joint lower price, including
the sum of their individual prices. Use \(l=p_0\) for \(B\)
unless the low pair table still permits two low dihedrals,
in which case use \(l=1/4\).
The remaining height calculation is one-dimensional, since
\(e_S<1-l-C\). Its contact limit is below \(2/3\).
There is at most one target. A dihedral target costs \(1/3\)
or \(1/2\), so is \(I_2(3)\) or \(I_2(4)\), respectively.
If both \(D\) and \(S\) contact \(B\) their shared contribution
is \(1/3\) or \(1/6\). If \(S\) instead contacts direction \(j\)
of \(D\) at cost \(w\), subtract \(\sqrt{w h_D/f_j}\) from
\(\sqrt{h_D h_S}\). A contact from \(D\) to \(S\) additionally
subtracts half the native coefficient of \(S\). Apply the
height and product interval tests above to all these possibilities.
The [exact check](../../results/compact_two2_20261223.json)
leaves no interval. Thus **four components are impossible in
dimensions nine and ten**.

## Three components of rank at least three

The possible ranks are \(3,3,3\) and \(4,3,3\).
All three have energy below \(.414\) since \(.414+2(.298)>1\).
Take their selected pure walls as above and apply the pair tests,
now with the third individual price as the reserve. We explain
how to use the common corner comparisons simultaneously.

In each of several different components choose an axis \(U_i\)
and a pure wall with spatial part \(V_i\), height \(s_i\).
Let \(t_i=s_i/(V_i\cdot U_i)\), allowing \(t_i>1\) if this
wall does not close that axis. The projection off all other old
normals is \(d_i=s_i(p-U_i/t_i)\). For \(0\le b_i\le1\),
\(\sum b_i t_i^2\le1\), take \(y=\sum b_i t_i U_i\). We have
\[
 p-y=(1-\sum b_i t_i^2)p+\sum b_i t_i^2\,d_i/s_i .
\]
The selected wall products are \(s_i(b_i-1)\). The old
inequalities follow from the dual directions and all other walls
pass by acuteness. A null ray is impossible. Hence (1) gives
\[
       \sum b_i t_i X_i\ge 1-\sqrt{1-\sum b_i^2 t_i^2}.
\]
Use every order of the selected directions. Assign \(b_i=1\)
until the next step would exceed the budget, use the remaining
budget divided by \(t_i^2\) on that direction and stop. If an
interval straddles the change, use the lesser value for the
squared length and an upper bound for the coefficient, stopping
there in either case. This chooses an admissible comparison for
each actual realization.

The [common-vector calculation](../../scripts/compact_axis_prices.py)
adds these linear inequalities with nonnegative rational weights.
For \(\sum Y_i X_i\ge d\) use
\(2d-\sum K_{ij}Y_iY_j\) as a lower bound on the total energy.
The coefficients \(Y_i\) are nonnegative, so upper enclosures of
each \(K_{ij}\) suffice. The [three-component check](../../scripts/check_compact_three_anchors.py)
and [record](../../results/compact_atrip1_20261223.json)
give a value above \(1.001\) in all remaining triples. Thus with
three components at least one has rank one or two.

## Two separated edges in a flag diagram

For dimensions 11 and 12 we can exclude four components as well.
First the triple bound above still holds in a diagram of exactly
four components. In a purported triple of sum at most \(.424\), each
energy is below \(.157\). The only use of the fifth component in the
graph argument was the estimate on \(t_j^2\) in the orthogonal case.
Of two shared components, one must belong to the triple, giving
\(t_j^2<T(.157)<1/2\) there. This suffices for both contacting walls.
All other steps of the triple argument are unchanged.

For an edge \(ij\) in a flag diagram, the proof of (2) supplies a unit
vector \(w\) in the cone of \(U_i,U_j\) with
\(x\cdot w\ge\sqrt{J(K_{ij})}\). Use \(w=y/|y|\) from (3).
For two disjoint edges \(ij,kl\) of a tree let \(u,v\) be their respective
endpoints nearest each other along the joining path. Then for
\(a\in\{i,j\}, b\in\{k,l\}\),
\[
 K_{ab}=K_{au}K_{uv}K_{vb}.
\]
Indeed deleting any separating node makes the remaining inverse block
diagonal, so the Schur identity in the opposite wall comparison gives
factorization through that node. Hence the two unit vectors have product
\((w\cdot U_u)K_{uv}(U_v\cdot w')\le K_{uv}\). Cauchy on their sum yields
\[
 e_D\ \ge\
 \frac{(\sqrt{J(K_{ij})}+\sqrt{J(K_{kl})})^2}{2+2K_{uv}}.
 \tag{9}
\]

Taking the best single edge or two disjoint edges and rounding down gives
the following convenient uniform floors in thousandths. The exact check
uses the Gram of every \(A_r,D_r,E_r\) in the indicated range.

| Rank | 2 | 3 | 4 | 5 | 6 | 7 | 8–12 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Floor | 267 | 317 | 409 | 472 | 513 | 540 | 580 |

For \(k\) nonsingletons of total rank \(s\), minimize the sum by
\(M_0(0)=0,\ M_k(s)=\min_{2\le r\le s}(M_{k-1}(s-r)+f_r)\),
using infinity for unreachable ranks. With four components set
\(s=n-4+k\) and add \(424,267,0,0\) for \(k=1,2,3,4\) respectively,
using the triple and pair bounds for singletons.

| Dimension | 1 nonsingleton | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| 11 | 1004 | 1074 | 1043 | 1218 |
| 12 | 1004 | 1114 | 1074 | 1268 |

Thus a least counterexample in 11 or 12 has **at most three components**
at a farthest vertex. The argument uses all ranks and every allowed
irreducible type. The only enumeration in (9) is of pairs of bonds
inside one finite type.

If there are three components, at least one is a singleton. Indeed,
three ranks at least three require one rank at least four, costing
at least \(2(.317)+.409>1\) in total. Two ranks equal to two require
a third of at least seven, giving \(2(.267)+.540>1\). With exactly
one rank two the remaining ranks sum to at least nine. Their cost
is at least the minimum of \(.317+.513,\ .409+.472,\ 2(.472)\),
again too much together with \(.267\).

## Reducing the remaining flag cases to one large component

Here we use the flag condition throughout. All nonright angles between
meeting facets are \(\pi/3\) in these two terminal dimensions. The
[tree calculation](../../scripts/check_compact_tree.py) and
[exact record](../../results/compact_tree_20261222.json) give the
arithmetic for this refinement. It is a pointwise inequality on every
finite simply laced type. No population LP is needed.

### When two opposite walls meet at a nonright angle or are disjoint

For distinct opposites with product at most \(-1/2\), (2) strengthens to
\[
 P_{ij}=|\operatorname{proj}_{U_i,U_j}x|^2\ \ge\
 F\left(1-\frac{1-K_{ij}}{3(1+K_{ij})}\right).
 \tag{10}
\]
Use the same projections as in (3) and normalize the projected normals
to \(C=sp-\sqrt{1+s^2}\,V,\ D=tp-\sqrt{1+t^2}\,W\).
Projection subtracts a nonnegative Gram correction and normalization
divides by factors at most one. Thus \(g=-C\cdot D\ge1/2\).
Writing \(k=V\cdot W\ge K_{ij}\), we have
\(st\ge(g+k)/(1-k)\) by \(\sqrt{(1+s^2)(1+t^2)}\ge1+st\).
If \(g<1\), project \(p\) off both. The squared hyperbolic sine of
the distance to the resulting point is
\((s^2+t^2+2gst)/(1-g^2)\ge2st/(1-g)\), giving (10).
If \(g=1\), \(C+D\) is a feasible null ray. Otherwise order
\(s\ge t\) and use \(C+D/g\). Its Klein displacement has
\[
 1-|y|^2=\frac{g^2-1}{(gs+t)^2}\le
 \frac{(g-1)(1-k)}{(g+1)(g+k)}\le\frac{1-k}{3(1+k)}.
\]
Here \(gs+t\ge(g+1)\sqrt{st}\). Every displayed vector is a
nonnegative combination of \(p\) and actual normals. The selected
products vanish or are nonpositive, the old products follow from
the dual cone as in (3), and acuteness checks every omitted wall.

When (10) fails the two opposite walls are orthogonal. More generally,
for a set \(I\) of mutually orthogonal opposites, retain the old
walls outside \(I\). These walls and the new ones meet pairwise, so
flagness gives a vertex. Write \(w_i\) for the cost of the contacts
of \(c_i\) with the retained walls, computed using their inverse Gram.
With \(G\) the Gram of the projected new normals, the squared hyperbolic
sine for the projection of \(p\) is
\[
 D=s^tG^{-1}s\ \ge\sum_{i\in I} s_i^2/(1-w_i),\qquad
 D\le H\big(|\operatorname{proj}_{\{U_i:i\in I\}}x|^2\big).
 \tag{11}
\]
The first bound uses inverse positivity and the inverse diagonal
estimate, the second follows from (1). In particular for a pair
\(D\le H(P_{ij})\). The subscript denotes projection onto the span.

### Adding the bounds along a tree

Write \(D_i=C_{ii}\) for the old inverse diagonal, \(X_i=x\cdot U_i\).
The opposite of \(i\) is disjoint from the removed wall by flagness,
so \(\beta_{ii}>1\). If there is an additional contact at \(l\) in
this component, put \(d_l^{(I)}\) equal to the inverse diagonal of
the old diagram after deleting \(I\), or zero for a deleted node.
Then
\[
 t_i^2\ge1-\frac{D_i(1-d_l^{(\{i\})}/4)}{(D_i+C_{il}/2)^2},
 \qquad
 \frac{s_i^2}{1-w_i}\ge
 \frac{D_i-1+C_{il}+D_l/4}{1-d_l^{(I)}/4}.
\]
These follow by retaining just the two indicated contacts in the
nonnegative quadratic forms. A nonpositive denominator is impossible.
Take the minimum separately over all possible \(l\).

Otherwise clear all other components and normalize. The normal is now
\((\sqrt{D_i-b}\,p-\omega_i)/\sqrt b\) for \(0<b<1\), since the
effective contact exceeds one. Then \(t_i^2=1-b/D_i\) and the
summand of (11) is \(t_i^2/(1-t_i^2)\). The two endpoints of the
common perpendicular with \(n_i\) give
\[
 X_i\ge t_i-\sqrt{(1-b)/D_i},\qquad
 X_i\ge t_i-\sqrt{b(1-b)/D_i}.
\]
Indeed add \(n_i\) or \(b n_i\) to \(\sqrt{D_i-b}\,p-\omega_i\).
The two resulting squared norms are \(-(1-b)\) and \(-b(1-b)\).
The products with the two selected walls are nonpositive, as are
all remaining products by the projection signs. Apply (1) and drop
the positive \(x\cdot n_i\) terms. Thus for \(a=1-1/D_i\) and an
upper bound \(u\) on \(X_i\), we have \(t_i\ge(a+u^2)/(2u)\)
when \(u^2<a\), and \(t_i\ge\sqrt a\) always. The checker also
takes the second bound and \(X_i\ge J(t_i)\) on all 256 closed
equal intervals of \(b\) covering \([0,1]\).

On a tree the exact energy is
\[
 e_T=\sum_i\left(1-\sum_{j\sim i}\frac{K_{ij}}{1+K_{ij}}\right)X_i^2
    +\sum_{ij\ {\rm edge}}\frac{K_{ij}}{1-K_{ij}^2}(X_i-X_j)^2.
\]
Indeed root the tree and subtract from each \(U_i\) its projection
onto its parent direction. The residuals are orthogonal by the
factorization used in (9). Expanding their squared projection costs
gives the identity.

Cover each \(X_i\) by the 384 closed intervals of length \(1/384\)
in \([0,1]\). Each interval must allow one of the two contact cases
above. On a bond with correlation \(K\), require \(X_i\ge K X_j\)
and the reverse inequality with indices exchanged, by Schur positivity.
Evaluate
\[
 P_{ij}=\frac{X_i^2+X_j^2-2KX_iX_j}{1-K^2}
\]
at the upper endpoints to obtain an upper bound. On the allowed
cone this expression increases in both coordinates. If the upper
corner is outside, the maximum on the allowed portion is at most
the larger upper endpoint squared, still bounded by the formula.
Require (2) and either (10) or (11), using the smaller allowed cost
at each endpoint. For the energy sum minimize each term separately
on its interval or rectangle. Negative coefficients require the
upper endpoint. Round coefficients down in units of \(10^{-8}\)
and round test thresholds outwards. Starting at the leaves, for each
parent interval add the minimum of the child cost plus the bond cost
over compatible child intervals. The result bounds every actual
assignment by induction. The computation gives the following floors
in thousandths, using (9) for rank four and the next argument for
\(A_5\).

| Rank | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Floor | 410 | 500 | 554 | 622 | 683 | 737 | 788 | 808 | 831 |

### The middle three directions of a flag \(A_5\)

Suppose \(e_T<1/2\). For \(I=\{2,3,4\}\) all pair correlations
are at least \(1/2\), so (10) forces the three opposites to be
orthogonal. In (11), \(D<8\) and the three summands exceed
\(5/3,2,5/3\), respectively. Clearing just node direction \(U_3\)
in the spatial product of \(v_2,v_4\) leaves at least
\(s_2s_4(1-t_3^2)>0\). By the Schur identity these walls contact
a common component after deleting 3.

If \(c_2\) contacts 4 or 5, or symmetrically \(c_4\) contacts 1 or 2,
its summand is at least \(11/3\) by the contact formula. Any additional
contact on either of the other two walls increases that wall's base
cost by at least \(8/9\), giving \(D>8\). Without additional contacts
those two walls are pure. Their orthogonality gives \(t_3t_4=K_{34}\)
up to reversal, so their cost is at least
\(2K_{34}/(1-K_{34})\) with \(K_{34}=1/\sqrt2\), again too much.

Otherwise there is a shared outside component. For rank at least two,
both outside costs are at least \(1/3\), giving summands greater
than three each. For a shared singleton each summand exceeds \(23/9\),
and the normalized projected negative product is at least \(1/3\)
by the Schur correction. Keeping also the linear term in the geometric
series for the normalized inverse gives
\(D>2+46/9+46/27>8\). This proves the missing floor.

### Eliminating three components and two nonsingletons

For two nonsingletons with total rank at least 11 the table, \(p_0\)
and \(g\) give a contradiction. The closest split is \(3+8\),
with \(g+.683>1\). For three components we already know there must
be a singleton. Two singletons leave rank at least nine and cost
\(p_0+.737>1\). With exactly one singleton, the table excludes all
splits except \(1+2+8,\ 1+3+7,\ 1+4+6\).

Write \(e\) for the singleton energy and \(r\) for the smaller
nonsingleton rank. In these cases \(e+e_r\) is at most
\(.317,.378,.446\), respectively, so \(e<.05,.061,.036\).
The singleton opposite has no other contacts, as \(H(.061)<1/3\).
Each other opposite has squared height at least
\(\alpha=1/(4H(e))\) by its product with this singleton wall.
Indeed without a contact this follows from the product gap, and with
a contact the shadow gives the stronger bound \(1/(4T(e))\).

Take both nodes in rank two, all three in rank three, or three along
a path in rank four. Their least correlations are at least
\(1/2,1/3,1/\sqrt6\). Thus (10) forces mutually orthogonal opposites
and (11) costs at least \(\min(r,3)\alpha\). For ranks two and three
at least one of these walls must have another contact. Otherwise
orthogonality in rank two requires \(t_1t_2=1/2\), impossible since
\(\alpha>1\). In rank three the three equations \(t_it_j=K_{ij}\)
force the middle tangent to be one. An internal extra contact costs
at least \(4/3\) in (11) by the inverse matrices of \(A_2,A_3\),
and an external one gives at least \(4\alpha/3\). Increase one term
to at least \(\max(\alpha,\min(4/3,4\alpha/3))\).

For each of the three sums \(b=.317,.378,.446\) this lower bound
exceeds \(H(b-e)\). To check by monotonicity split the three
ranges of \(1000e\) at \(40\), at \(40,55\), and at \(30,35\),
respectively. Compare the lower bound at the right endpoint with
\(H(b-e)\) at the left. This contradicts (11).

Consequently a least counterexample in dimension 11 or 12 must have
diagram \(A_n,D_n,A_{n-1}+A_1\) or \(D_{n-1}+A_1\) at the farthest
vertex. These are necessary alternatives only.

### Three consecutive pure walls cannot have two right contacts

Here *pure* means that \(c_i\) has no contact with any old wall
except \(n_i\), including walls on other components. Consider three
consecutive nodes \(i=j-1,j,k=j+1\) on \(A_{N-1}\), \(N\ge11\),
or on the stem of \(D_r\), numbered from the long end up to and
including the trivalent node. If the three opposites are pure, at
least one of \(c_i\cdot c_j,c_j\cdot c_k\) is strictly negative.

Indeed put \(d_l=C_{ll}-1\), \(b_l=\beta_{ll}^{-2}\),
\(\delta_l=1-b_l\). Flagness and compactness give \(0<b_l<1\).
We have
\[
 c_l=(\sqrt{d_l+\delta_l}\,p-\omega_l)/\sqrt{b_l}.
\]
Use \(C_{lm}=2l(N-m)/N\) for \(l\le m\) in type \(A\) and
\(C_{lm}=2l\) on the \(D\) stem. Put \(\alpha=1-2/N\) or \(1\)
respectively. If both products vanish, then for \(l=i,k\)
\[
 (d_l+\delta_l)(d_j+\delta_j)=C_{lj}^2=d_ld_j+\alpha .
\]
In particular \(0<\delta_j<\alpha/\max(d_i,d_k)\), and
\(b_l=C_{ll}-C_{lj}^2/(d_j+\delta_j)\) increases with \(\delta_j\).
Since \(C_{ij}C_{jk}=C_{ik}C_{jj}\), the outer contact is
\[
 g=-c_i\cdot c_k
   =\frac{C_{ik}(1-\delta_j)}{(d_j+\delta_j)\sqrt{b_i b_k}} .
\]
It decreases strictly from one at \(\delta_j=0\), where
\(b_i=b_k=1-\alpha/d_j\) and \(C_{ik}=d_j-\alpha\).

In type \(A\) reverse the chain so \(u=j-1\le v=N-j-1\).
Then \(d_k\ge d_i\). At \(\delta_j=\alpha/d_k\) substitution gives
\(b_k=1\) and \(g=u(v-1)/(v(u+1)\sqrt{b_i})\).
For \(u\ge2\), \(v\ge5\), so this is at least
\((2/3)(4/5)>1/2\). For \(u=1\) one has \(v\ge8\),
\(b_i=(3v^2+1)/(4v^2)\) and
\(g=(v-1)/\sqrt{3v^2+1}>1/2\).
On the \(D\) stem the endpoint gives
\(g=(j-1)/(j\sqrt{b_i})\ge1/2\). In both cases the actual
contact satisfies \(1/2<g<1\), impossible here because the only
permitted positive contact of intersecting walls is \(1/2\).

In particular, for every such triple with both adjacent projection
energies below their respective bounds in (10), at least one opposite
has an additional contact. This is a constraint on all triples in the
given components, independent of the positions of any other walls.

### One end of a large flag chain must have an extra contact

Consider a component \(A_{N-1}\), \(N\ge12\), with the angle and flag
restrictions above. Realize its tangent space as the zero-sum
subspace of \(\mathbb R^N\). Reverse the chain and negate the reversed
coordinates if necessary so that the energy in the first
\(\lfloor N/2\rfloor\) spatial coordinates is below \(1/2\).
Then \(c_1\perp c_2\) and \(c_2\perp c_3\). By the preceding argument
these three walls cannot all be pure.

Here are the estimates, including the borderline case \(N=12\).
Write \(p_l=\mathbf 1_{[1,l]}\) and let a bar denote centering.
Thus \(\omega_l=\sqrt2\,\bar p_l\).
For \(j=i+1\), \(i=1,2\), every vector in the two-direction span is
the centering of some \(w\) supported on the first \(j\) coordinates.
Cauchy applied before centering shows
\[
 \frac{(x\cdot\bar w)^2}{|\bar w|^2}
 \le \frac{\sum_{a=1}^j x_a^2}{1-m/N},\qquad
 m=\frac{(\sum_a w_a)^2}{|w|^2}\le j.
\]
Hence \(P_{ij}<N/(2(N-j))\). For \(N\ge13\) even (10) at the
smaller correlation \(K=K_{ij}\) of \(N=12\) contradicts this.
We are left with \(N=12\).

Suppose a selected pair has nonzero contact and use \(s,t,k,g,V,W\)
from (10), with \(s,V\) indexed by \(i\). If \(g>1\), the bound there
can be sharpened by maximizing in \(g\) at \(1+\sqrt{2(1+k)}\).
It gives
\[
 1-|y|^2\le\frac{1-K}{(\sqrt2+\sqrt{1+K})^2}
\]
and already \(F(|y|^2)>6/(12-j)\). The case \(g=1\) is impossible.
For \(1/2\le g<1\) project \(p\) off both new projected normals as in
(10). Put \(D_*=H(6/(12-j))\), equal to 15 or 24. Then
\[
 D=\frac{s^2+t^2+2gst}{1-g^2}\le D_*,
 \qquad st\ge\frac{g+k}{1-k}.
\]
In particular \(k\le k_*=(D_*-2)/(D_*+4)\) and for
\(r=\max(s/t,t/s)\) we have
\[
 r+1/r\le\frac{3D_*(1-K)}{4(1/2+K)}-1.
\]
This gives \(r<1.42,1.54\) respectively.

The projected point has spatial direction
\[
 (s+gt)\sqrt{1+s^2}\,V+(t+gs)\sqrt{1+t^2}\,W .
\]
The ratio of the second coefficient to the first is at most
\(r(2r+1)/(r+2)\). The two unit vectors lie between \(U_i,U_j\)
in angular order. Indeed the cut and the other wall comparison give
\(V\cdot U_i>V\cdot U_j\) and \(W\cdot U_j>W\cdot U_i\).
Thus \(V\cdot U_j\le k\). In \(V=aU_i+bU_j\) this gives
\(a\ge A=\sqrt{(1-k_*^2)/(1-K^2)}\), \(b\le k_*-KA\).
The coefficient of \(U_j\) in \(W\) is at most one.
Consequently the spatial direction is proportional to the centering
of \(w=p_i+q p_j\) with
\[
 0\le q\le
 \sqrt{\frac{i(12-i)}{j(12-j)}}
 \frac{r(2r+1)/(r+2)+k_*-KA}{A}.
\]
The two upper bounds are below \(1.24,1.61\), respectively.
Now \(m=j-i/(i(1+q)^2+q^2)\). Apply (1) to this very direction,
which realizes the lower bound in the proof of (10). The uncentered
Cauchy bound gives
\[
 \sum_{a=1}^j x_a^2\ge
 (1-m/12)F\left(1-\frac{1-K}{3(1+K)}\right).
\]
The [rational bounds](../../scripts/check_compact_prefix.py) give
at least \(.502567,.500794\), respectively, contradicting the
choice of end. See the [execution record](../../results/compact_prefix_20261222.json).

### A uniform exclusion of the four flag chain cases

Consider \(A_{N-1}\) with either no other node (\(N=12,13\)) or
one isolated node \(f\) (\(N=11,12\)). We use just the three
opposites \(c_1,c_2,c_3\) at one end, and one scalar inequality from
\(c_f\) when present. This calculation works independently of the
pure triple and right-angle tests above. It subsumes the earlier
[connected chain calculation](../../scripts/check_compact_chain_end.py)
and its [execution record](../../results/compact_chain_end_20261222.json).

Write \(e=e_f\), or \(e=0\) without \(f\). Orient the chain so the
first \(\lfloor N/2\rfloor\) coordinates of \(x\) use at most
\((1-e)/2\). For a displacement proportional to \(\bar w\) with
\(w\) supported there, use the preceding uncentered Cauchy estimate
with
\[
 m=\frac{(\sum w_l)^2}{\sum w_l^2},\qquad
 P(m,e)=\frac{(1-e)N}{2(N-m)},\qquad
 R(m,e)=\left(\frac{1-P(m,e)}{1+P(m,e)}\right)^2.
\]
Thus (1) gives \(1-|y|^2\ge R(m,e)\), or equivalently squared
hyperbolic sine at most \(H(P(m,e))\). We use only \(m\le4\).

**The three released weights.** Write
\(v_i=\beta_i\omega_i+\tfrac12\sum_{l\in L_i}\omega_l\)
with \(\beta_i>1\). The set \(L_i\) may include \(f\) and at most
one node on each side of \(i\) since the replacement is spherical.
Use \(C_{ij}=2\min(i,j)(N-\max(i,j))/N\) on the chain and a unit
block for \(f\). Define
\[
 D_i=C_{ii},\quad a_i=\sum_{l\in L_i}C_{il}/(2D_i),\quad
 q_i=\tfrac14\sum_{l\in L_i}(C_{ll}-C_{il}^2/D_i).
\]
The retained contacts are in separate components after deletion,
which accounts for the last formula. On the axis \(i\), (1) gives
\[
 1-t_i^2=\frac{1-q_i}{D_i(\beta_i+a_i)^2}\ge R(i,e). \tag{12}
\]
Use \(e=0\) first to enclose each released weight in a bounded
interval and discard empty intervals. Reapply (12) after obtaining
a lower bound on \(e\).

**The isolated node.** Put
\(u_i^2=s_i^2-\tfrac14\mathbf1_{f\in L_i}>0\). If \(e<.13\),
the wall \(c_f\) has no other contact. Indeed such a contact costs
\(q_f\ge(N-1)/(2N)\) and the shadow gives \(s_f^2>q_f\), so
\(H(e)\ge s_f^2/(1-q_f)>(N-1)/(N+1)\), impossible.
Consequently
\[
                  s_f u_i\in\{1/2\}\cup(1,\infty). \tag{13}
\]
Without a contact to \(f\) this is the actual product gap.
With a contact, \(s_i s_f-\sqrt{1+s_f^2}/2\) is zero or at least
\(1/2\). Squaring gives (13) in both cases.

In a box for the three weights, let \([\ell_i,r_i]\) enclose
\(u_i^2\) by endpoint evaluation. Start with \(r=4\min r_i\).
For any disjoint pair of intervals, the two equalities in (13)
cannot both hold, so replace \(r\) by \(\min(r,\max(r_i,r_j))\).
Then \(s_f^2\ge1/r\) if \(e<.13\), hence always
\[
       e\ge\min\bigl\{.13,(\sqrt{1+r}+\sqrt r)^{-2}\bigr\}.
\]

**A second test on one wall.** Project \(c_i\) off the old normals
beyond \(i+1\) and off \(n_f\) if present. Call the result \(d\)
and put \(h=d^2>0\). Its product with \(n_i\) is still \(-\beta_i\).
The common perpendicular endpoint \(d+(h/\beta_i)n_i\) has square
\(-h(1-h/\beta_i^2)\), zero product with \(c_i\) and negative product
with \(n_i\). Every omitted wall passes by acuteness. Its time
coefficient is \(s_i\), and the spatial direction uses only the
first \(i+1\) prefixes. Thus
\[
              h(1-h/\beta_i^2)\ \ge\ s_i^2 R(i+1,e). \tag{14}
\]

**Two or three walls.** For \(I\subseteq\{1,2,3\}\) project off
all old normals except those in \(I\). The Gram \(B\) of the resulting
normals is the actual Gram minus the retained contact correction.
For chain indices \(l\le k\) in the same open gap \((a,b)\) of
\(\{0,N\}\cup I\), the retained inverse is
\(2(l-a)(b-k)/(b-a)\). Else it is zero. The isolated node gives its
own unit block. In the spatial part, replace the corresponding
\(\omega_l\) by \(((b-l)\omega_a+(l-a)\omega_b)/(b-a)\), with
\(\omega_0=\omega_N=0\). This interpolation follows by taking products
with all \(\omega_i,\ i\in I\). Keep those duals fixed and send
\(\omega_f\) to zero.

The actual contact \(g_{ij}=s_i s_j-v_i\cdot v_j\) is zero, \(1/2\)
or greater than one. Its ratio to
\((\beta_i+a_i)(\beta_j+a_j)\) increases separately in both weights.
Indeed \(s_i/(\beta_i+a_i)\) increases by (12), and the residual
\((v_i-(\beta_i+a_i)\omega_i)\cdot v_j\) is independent of
\(\beta_i\) and nonnegative by the Schur formula. Thus for any
nonnegative target the lower and upper corners suffice to test if
the box can attain the target.

If all selected contacts are finite, flagness gives a vertex, so
\(B\) must be positive definite. Project \(p\) off its walls as in
(11). Its squared hyperbolic sine is \(D=s^tB^{-1}s\), and the spatial
direction is the sum of the projected spatial parts with weights
\(B^{-1}s\). Compute \(w\) by replacing each remaining \(\omega_i\)
by \(p_i\). Every coefficient and \(D\) increase with the weights
\(\beta_i\). For \(j=\max I\) use
\[
 D\le H(P(m,e)),\qquad m=j-
 \frac{\sum_{1\le a<b\le j}(w_a-w_b)^2}{\sum_{a\le j}w_a^2}.
\]
The differences in the numerator are sums of nonnegative coefficients.
Use the lower corner for them and \(D\), and the upper corner for
the denominator.

For a disjoint pair write \(B_{11}=a,B_{22}=b,B_{12}=-G\) in
the pair order, with heights \(s,t\). If \(d_1,d_2\) are the projected
normals, then \(Gd_1+a d_2\) is feasible after normalization, by
exactly the signs used in (10). Its loss gives
\[
                  R(j,e)\le\frac{a(G^2-ab)}{(Gs+at)^2}. \tag{15}
\]
Interchange the two walls as well. The fraction increases with \(G\)
and decreases with either height, so use the upper bound on \(G\)
and both lower heights.

**Exact check.** The [checker](../../scripts/check_compact_chain_singleton.py)
applies (12)–(15), the pair vertex tests and, when all three pairs meet,
the triple vertex test. It allows every surviving pair choice and
bisects the longest interval into two closed halves if needed. Any
unresolved box at depth 36 fails the check. Square roots are enclosed
outwards at scale \(10^{12}\) and some bounds further rounded outwards
at scale \(10^8\). The [record](../../results/compact_chain_singleton_20261222.json)
gives the following counts.

| Diagram | Initial products after (12) | Excluded leaves |
|---|---:|---:|
| \(A_{10}+A_1\) | 504 | 3570 |
| \(A_{11}\) | 60 | 783 |
| \(A_{11}+A_1\) | 315 | 1547 |
| \(A_{12}\) | 60 | 392 |

This leaves \(D_n\) and \(D_{n-1}+A_1\) in the two flag dimensions.

### Two parts of a \(D_r\) diagram

Use coordinates with simple roots
\((e_i-e_{i+1})/\sqrt2\) for \(1\le i\le r-1\) and
\((e_{r-1}+e_r)/\sqrt2\) at \(r\). The duals along the stem through
\(r-2\) are \(\sqrt2 p_i\), and the two leaf duals are
\((p_{r-1}\pm e_r)/\sqrt2\). A singleton, if present, has its own
unit block. Use the same \(\beta_i,L_i\) as in the chain test,
with at most one extra contact on each connected piece after
deletion. Formula (12) for \(1-t_i^2\) still holds.

The first coordinates constrain the long arm, but they also occur
in both leaf duals. For \(k\) initial coordinates and a positive
rational \(\lambda\), split the energy exactly as
\[
 L=e+\sum_{a\le k}(x_a-\lambda)^2,\qquad
 B=2\lambda\sum_{a\le k}x_a-k\lambda^2+\sum_{a>k}x_a^2.
\]
Here \(e\) is again the energy of the singleton or zero and both
sums involve just the \(D_r\) coordinates. As \(L+B<1\), for a chosen
number \(p_*\) it suffices to exclude \(L\le p_*\) and separately
\(B\le1-p_*\). We impose no independence condition on the two sets
of wall data. In each test we allow every choice on that side.

For a feasible displacement parallel to \(W\), let
\(x\cdot W\ge f|W|\) be (1) with \(f=J(|y|)\) or a lower bound.
Two types of spatial direction suffice.

* If \(W\) uses only the first \(k\) coordinates, the first test
  gives a vector of squared norm at most \(p_*-e\), with projection
  onto \(W/|W|\) at least \(a=f-\lambda\sum W_i/|W|\).
  Ignore nonpositive bounds. For two positive lower bounds \(a,b\)
  and a norm limit \(\sqrt M\), we must have \(a^2,b^2\le M\) and
  \[
   M\,U\cdot V\ \ge\ ab-\sqrt{(M-a^2)(M-b^2)}
  \]
  for their unit directions \(U,V\). This follows by decomposing
  the unit directions along the same vector of length \(\sqrt M\),
  padding the vector by an orthogonal coordinate if needed.
* If the first \(k\) entries of \(W\) all equal \(c>0\), put
  \(z=|W|^2/c^2\). Completing the square in the second test gives
  \[
   \left|x_{>k}-\lambda W_{>k}/c\right|^2+
           2\lambda f\sqrt z-\lambda^2 z\le 1-p_*.
  \]
  Each such ball must be nonempty and every pair must intersect.
  To lower bound the last two terms it suffices to check the endpoints
  of an interval for \(z\), by concavity.

In particular the axial comparisons give \(J(t_i)\le\sqrt{p_*}
+\lambda\sqrt i\) on the first part, and
\(J(t_i)\le (1-p_*+\lambda^2 z)/(2\lambda\sqrt z)\)
on the second, where \(z=i\) on the stem and \(z=r\) at either
leaf. All the bounds used are below one. As in (12) these give
finite upper ends for every interval starting at \(\beta_i=1\).

**Which points are checked.** The two tests use the first or last
three or four opposites, respectively. For a selection \(I\) release
their old nodes, sometimes also releasing other old contacts on
that side of the split. In the second test all released indices
are at least \(k\). In the first they are at most \(k\).
For any release set \(J\), project each chosen opposite off the
retained old normals, writing the results \(d_i=s_i p-W_i\).
In terms of the old inverse \(C\), projecting the old duals onto
the released span uses coefficient matrix \(C_{JJ}^{-1}C_{J,*}\).
Its entries are nonnegative by the Schur identity. The correction
to the Gram is the contact pairing for
\(C-C_{*,J} C_{JJ}^{-1}C_{J,*}\).
Use the following instances of the projection argument.

1. The axis, and both perpendicular endpoints for \(d_i,n_i\)
   when all neighbours of \(i\) are released as well. With
   \(h=d_i^2\) use \(d_i+t n_i\) at \(t=h/\beta_i,\beta_i\).
   Their losses are \(h(1-h/\beta_i^2)/s_i^2\) and
   \((\beta_i^2-h)/s_i^2\).
2. For a mutually meeting selection project \(p\) off its projected
   normals. If the neighbours of a released \(i\) are also released,
   project \(n_i\) off the same set. The projected Gram \(G\) is
   positive definite by flagness. In the second construction put
   \(b_j=-n_i\cdot d_j\). The point is
   \(n_i+\sum_j (G^{-1}b)_j d_j\), with squared norm
   \(1-b^tG^{-1}b<0\) since \(b_i=\beta_i>1\) and
   \((G^{-1})_{ii}\ge1\).
3. Use (15) for both orders of a disjoint pair. Also project one
   new normal off two mutually meeting ones when it is disjoint
   from at least one. Here \(b\) is the pair of negated products with
   the source. As the disjoint entry exceeds one, the squared norm
   after projection is negative by the same inverse diagonal bound.

All selected vectors before projection are nonnegative combinations
of actual normals and possibly \(p\). The projected source has
nonpositive product with itself before projection by its negative
resulting square. The retained old products vanish, and all omitted
walls pass by acuteness. In particular a tested perpendicular
endpoint is in the original polytope.

**Bounds on intervals.** The single-wall comparison uses the two
endpoint losses above, taking upper numerators and lower denominators.
For projections onto a set of meeting walls, all coefficients
involving \(G^{-1}\) and the negated products increase with the
released weights. In the projection of \(n_i\), subtract the
fixed vector \(n_i=\omega_i-\tfrac12\sum_{j\sim i}\omega_j\)
from the spatial part. The resulting dual coefficients are still
nonnegative since the coefficient at \(i\) before subtraction is
at least \(\beta_i^2\). For a dotted contact use the two corners
of the weight box and the monotonicity following (14). In every
case it suffices to enclose the spatial coefficients from below and
above and round \(f\) down.

For the long arm use the estimate on \(m=(\sum W_i)^2/|W|^2\)
from the chain calculation to bound the sum of the entries of
the unit direction. For a fork direction the only possibly negative
coordinate is the last. Bound that difference by opposite endpoints,
taking account of its sign when dividing by the common prefix value.
The ratio \(z\) is at most \(r\), and its lower bound includes one
per entry in the common prefix and the squared minimum absolute
ratios in its remaining entries. The coordinate intervals give a
lower bound on squared distance by adding squared gaps. For unit
vectors the scalar product is one minus half this squared distance.
For a pair of balls compare the distance to the sum of the two upper
radii. All comparisons use rational inequalities after enclosing
radicals at scale \(10^{12}\) and rounding bounds outwards at scales
\(10^8\) or \(10^{16}\).

The singleton comparison (13) is needed only on the long arm.
For \(D_r\) a foreign target costs at least \(1/2\), so again the
wall opposite the singleton is pure below \(.13\). A convenient
form of (13) sets \(\alpha=1/(4s_f^2)\). Each squared adjusted
height belongs to \(\{\alpha\}\cup(4\alpha,\infty)\).
Start an upper bound for \(\alpha\) at the smallest upper endpoint
of the adjusted intervals. If an interval lies wholly above this
bound, replace the bound by its minimum with a quarter of the upper
endpoint and repeat until stable. Inverting the resulting inequality
gives a lower bound for \(e\).

The [two-part checker](../../scripts/check_compact_fork.py) first
splits each weight interval into 16 equal closed pieces and takes
the hull of those surviving the individual comparisons. It tests
pairs and larger selections with every possible contact, bisecting
a longest interval whenever the current tests do not suffice.
Failure to close a box is an error. The
[dimension 12 calculation](../../results/compact_fork_d12first_20261222.json)
uses \(k=4,\lambda=1/5\) and three opposites on each part.

| Diagram | \(p_*\) | Long arm leaves | Fork leaves |
|---|---:|---:|---:|
| \(D_{12}\) | .255 | 277 | 3402 |
| \(D_{11}+A_1\) | .300 | 5030 | 980 |

This excludes dimension 12 as the **least** counterexample. The
calculation uses no assumption about which diagrams can be realized
away from the farthest vertex.


### A second pair of edges at a replacement vertex

The same estimates with three opposites leave small intervals in
dimension 11. A useful extra inequality comes from two more edges,
with no new parameters. Let \(q\) be an actual vertex obtained by
some of the replacements at the fork, \(U,W\) the unit dual directions
at \(q\) corresponding to the last two nodes of the retained stem,
and \(K=U\cdot W\). Define the original linear functional
\(A(Y)=-(p-x)\cdot Y\). Although \(q\) need not be farthest,
\(A(q)\le1\). Flagness makes the two new opposites distinct.
The construction (3) at \(q\) therefore gives a feasible point
\((q-\rho w)/\sqrt{1-\rho^2}\) with \(\rho^2\ge 2K/(1+K)\)
and \(w\) a unit vector in the cone of \(U,W\).
Consequently
\[
 A(q)\le\sqrt{1-\rho^2}+\rho A(w)
 \le\sqrt{\frac{1-K}{1+K}}
      +\frac{2\sqrt K}{1+K}\max\{A(U),A(W)\}.
\]
Indeed \(|A(w)|<A(q)\le1\) by timelikeness. The first right side
decreases for \(\rho^2\ge2K/(1+K)\) since \(K\ge1/2\).
For the last bound use positivity at both dual directions and
\(\|aU+bW\|\ge(a+b)\sqrt{(1+K)/2}\) for \(a,b\ge0\).
The [coordinate calculation](compact_fork_bridge.md) gives the two
alternatives in the original frame, including contacts to the retained
stem. The fork estimate must exclude both. In particular no second
farthest vector is introduced.

For disjoint projected sides one can also use the first and last
intervening sides of the compact polygon. Their products with both
released old walls are strictly below \(-1\) by flagness. The
[polygon calculation](compact_fork_bridge.md) checks the existence
of the intervening sides using only necessary inequalities, allowing
arbitrary contacts to the retained walls. Neither comparison assumes
a bound on the total number of sides.

The [long arm](../../results/compact_fork_moved2_20261222.json)
and [fork](../../results/compact_fork_moved1_20261222.json)
runs with these comparisons use the same \(k=4,\lambda=1/5\)
as above. For each row the two budgets sum to one.

| Diagram | \(p_*\) | Long arm leaves | Fork leaves |
|---|---:|---:|---:|
| \(D_{11}\) | .262 | 536 | 35502 |
| \(D_{10}+A_1\) | .300 | 5058 | 11381 |

Thus **the least dimension of a compact counterexample to eight
would be nine or ten**, subject to review of the arguments above.
This conclusion uses the classification at the selected farthest
vertex only in the two flag dimensions.

## Reducing simultaneous tests to projections

For a fixed collection of **actual** wall normals one can check every
nonnegative combination used in (3) by finitely many projections.
Adjoin \(p\) to the collection, write \(G\) for its Lorentz Gram and
consider the cone
\[
 \alpha\ge0,\qquad G\alpha\le0.
\]
If the associated vector is \(v\), every omitted wall has nonpositive
product with \(v\) by acuteness. Moreover \(v^2=\alpha^tG\alpha\le0\).
For nonzero coefficients, \(p\cdot v<0\). Equality would leave only
old walls in the support, contradicting positive definiteness. Thus
\(v\) is future and compactness excludes a null ray.

On an extreme ray with support \(I\), at least one row of \(G\alpha\)
in \(I\) is strict since \(v^2<0\). At most one can be strict. Outside
rows are redundant on this support by the off-diagonal signs, and
fewer than \(|I|-1\) tight rows inside would leave a two-sided
perturbation. The other \(|I|-1\) vectors are actual wall normals
through the normalized point \(v\), hence independent by simplicity.
The ray therefore projects the one remaining vector orthogonally off
this spherical set. Conversely, projecting one vector off a spherical
set adds a nonnegative combination of the set by inverse positivity.
If the result is future timelike it also has negative product with
the projected source, equal to its squared norm, so it passes all rows.

The farthest-point inequality is preserved by sums of future timelike
vectors by the reverse triangle inequality for their Lorentz lengths.
Thus checking these projections suffices for the whole cone. This
reduces the coefficient search for fixed walls. The choice of actual
opposite walls still has to be controlled uniformly.

## Why separate edge checks can miss a contradiction

Here is a local regression, with no assertion of compact realizability.
In \(A_9\) let all nine trial walls be
\(c_i=(t_i p-U_i)/\sqrt{1-t_i^2}\) and take
\[
 t_1=t_9=3/4,\quad t_2=t_8=8/9,\quad t_3=\cdots=t_7=.98,\qquad
 x=(45,40,34,9,3,-3,-9,-34,-40,-45)/100 .
\]
The old contacts at the released nodes are dotted. Among the new walls
the first two and last two are orthogonal pairs, all other pairs dotted.
The vector has norm squared \(.9742\), positive old products and
\(J(t_i)<x\cdot U_i<t_i\) for every \(i\). Even the two mixed finite
intersections from the orthogonal pairs satisfy (1). At the left one,
\(y=(17/60)U_1+(7/10)U_2\) and \(|y|^2=601/720\). These walls alone
leave a feasible ideal direction along \(U_4+U_5\).

A simultaneous inequality actually excludes any compact completion
having this farthest vertex, even with \(x\) free. Only the four pure
walls at \(2,3,7,8\) are needed, throughout the intervals
\(t_2,t_8\in[.885,.895]\) and \(t_3,t_7\in[.968,.981]\).
Let \(y=.35U_2+.70U_3\) and let \(y'\) be its reversal.
The selected wall inequalities \(y\cdot U_i\le t_i\) for \(i=2,3\)
follow from \(K_{23}^2=7/12\). Also \(.35t_2+.70t_3\le1\), so
\[
 p-y=(1-.35t_2-.70t_3)p+
 .35\sqrt{1-t_2^2}\,c_2+.70\sqrt{1-t_3^2}\,c_3 .
\]
Every unselected actual wall has nonpositive product with this vector.
The same holds after reversal. But \(1-.12^2<|y|^2=|y'|^2<1\), so (1)
gives \(x\cdot(y+y')>1.76\), contradicting \(|y+y'|^2<2.8\) and
\(|x|^2<1\). This cuts an interval of local data. The full connected family remains open.

## Can the known eight-dimensional chamber be a facet?

There is a separate obstruction to constructing a compact nine-dimensional
example by extending the [eleven-facet Bugaenko chamber](../../data/known_examples/bugaenko_compact_h8.json).
Any compact Coxeter nine-polytope with a facet isometric to that chamber
would need **at least sixteen facets**. This argument allows arbitrary
Coxeter labels. It only applies to this specified facet.

Let \(r\) be its outward unit normal. The
[sidewall calculation](../../results/fresh_h9_h8_side_tilts_20261014.md)
forces the eleven adjacent walls to be perpendicular to \(r\). Write
their normals as \(u_i\) of square two. Every other wall is disjoint
from the base, by the face criterion for an acute-angled polytope and
compactness. Its normal of square two has the form
\[
             c=p-\sqrt{2+\kappa^2}\,r,\qquad
             p\perp r,\quad p^2=-\kappa^2<0 .
\]
The sign follows by acuteness and \(p\) is future by pairing with a
relative interior point of the base. Its center \(Y=p/\kappa\) is in
the closed chamber, since \(p\cdot u_i=c\cdot u_i\le0\).

For each point \(X\) of the base the ray \(X\cosh t-r\sinh t\)
satisfies the base and all eleven sidewall inequalities. Some other
wall must cut this ray at finite \(t\). Thus the base is covered by
the **open** balls with centers \(Y\) and radii
\(\operatorname{arsinh}(\sqrt2/\kappa)\), since a cut requires
\(\kappa\cosh d(X,Y)<\sqrt{2+\kappa^2}\).

Put \(a=(\sqrt5-1)/4\). The contacts \(-p\cdot u_i\) are zero or
at least one. By the [all-label source lemma](../../results/fresh_h9_h8_facet_cover_20261014.md),
either \(\kappa^2\ge4a\) or \(Y\) is one of the vertices \(A,B,C\)
numbered 0, 32, 33, with \(\kappa^2\ge a\). Put \(M\) at the
midpoint of \(BC\), and set \(D=\operatorname{arcosh}(2+\sqrt5)\).
The [source distances](../../results/fresh_h9_h8_global_cap_gap_20261014_radial.md)
give \(\cosh d(A,B)=\cosh d(A,C)=\cosh^2 D\) and
\(d(B,C)=2D\). As \(M=(B+C)/(2\cosh D)\) in unit coordinates,
each of \(A,B,C\) is at distance \(D\) from \(M\).

These four points are pairwise at distance at least \(D\).
For \(\kappa^2\ge4a\) the diameter bound for the open ball is
\(2\operatorname{arsinh}(1/\sqrt{2a})=D\), so it covers at most
one of them. The other balls are centered at one of the four points
and have radius at most \(\operatorname{arsinh}\sqrt{2/a}<D\).
Thus at least four further walls are needed, giving \(1+11+4=16\).
This leaves extensions with more walls and constructions with different
facets open.

## Verification and remaining gap

The [first arithmetic checker](../../scripts/check_compact_projection.py)
uses rational operations with outward square-root enclosures. Its
[bounded execution record](../../results/compact_projection_20261222.json)
checks the scalar comparisons, the flag table and the local regression.
The [second check](../../results/compact_common_walls_20261222.json)
covers the common walls and singleton bounds. Its script imports the
first checker's rational functions. For labels 7 and 9 it bisects
\(8x^3+4x^2-4x-1\) and \(8x^3-6x+1\), respectively, on
\([1/2,1]\). The unique roots there are \(\cos(2\pi/m)\) by the
multiple-angle identities. These are checks of the arithmetic. The
geometric implications and cited results require separate review.
Run serially from the repository root with fresh ledger names.

~~~sh
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_projection_replay.json \
  -- scripts/check_compact_projection.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_common_walls_replay.json \
  -- scripts/check_compact_common_walls.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_tree_replay.json \
  -- scripts/check_compact_tree.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_prefix_replay.json \
  -- scripts/check_compact_prefix.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_chain_end_replay.json \
  -- scripts/check_compact_chain_end.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_chain_singleton_replay.json \
  -- scripts/check_compact_chain_singleton.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_fork_d12_replay.json \
  -- scripts/check_compact_fork.py --case 12,.255 --case 11+1,.30
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_fork_11_replay.json \
  -- scripts/check_compact_fork.py --bridge --lookahead \
  --case 11,.262 --case 10+1,.30
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_component_replay.json \
  -- scripts/check_compact_component.py --cap .70
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_three_small_replay.json \
  -- scripts/check_compact_three_small.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_nonsingle_replay.json \
  -- scripts/check_compact_nonsingle.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_dihedral_pair_replay.json \
  -- scripts/check_compact_dihedral_pair.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_anchors_replay.json \
  -- scripts/check_compact_anchors.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_four_small_replay.json \
  -- scripts/check_compact_four_small.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_two_replay.json \
  -- scripts/check_compact_two_dihedrals.py
python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
  --parent-lock --ledger results/compact_three_anchors_replay.json \
  -- scripts/check_compact_three_anchors.py
~~~

The unresolved step is to exclude the surviving components with all
their compatible opposite walls, including connected diagrams and
nonflag common opposites in 9 and 10. A feasible relaxation would not
give a realized example. No dimension change follows at this stage.
