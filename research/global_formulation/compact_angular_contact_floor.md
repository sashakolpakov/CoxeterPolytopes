# The walls of a largest inscribed ball in dimension at least nine

Proposed strengthening of the [inradius estimate](compact_inradius_moments.md),
pending independent review. Let \(P\subset\mathbb H^n\) be a compact
hyperbolic Coxeter chamber with nonempty interior and \(n\ge9\). If
\(r_P\) is its inradius, then
\[
                         \sinh^2 r_P\ge 1/70.                    \tag{1}
\]
The proof uses all labels. It does not assume a counterexample of
least dimension. The last step checks the clearance of every wall
after moving the centre of the ball.

## Contact signs

Use the future unit hyperboloid with time square negative. Let \(n_i\)
be the outward unit wall normals, so \(x\cdot n_i\le0\) on \(P\).
Write \(c_{ij}=-n_i\cdot n_j\) for distinct walls.

Orthogonal projection of a point of \(P\) onto a supporting hyperplane
\(n_i^\perp\) lies in the corresponding facet. Indeed, project \(x\)
by normalizing \(x-(x\cdot n_i)n_i\). This preserves all inequalities
of facets adjacent to \(i\), by nonobtuseness. These inequalities
cut out the facet in its hyperplane since they supply every side of
that facet. Applying this to a relative interior point of any other
facet \(j\) shows \(c_{ij}\ge0\).

At a common point the incident normals are independent in the
Euclidean tangent space. A positive combination cannot vanish by
taking its product with an interior point. A dependence with both
signs would equate two nonzero vectors with nonpositive mutual
product. Thus intersecting facets share a ridge, and their contact
is \(\cos(\pi/m)\), with integer \(m\ge2\). For disjoint facets take
a closest pair \(x,y\) in facets \(i,j\) at distance \(d>0\).
Each projects to the other. Hence
\(\cosh(d)x=y+\sinh(d)n_i\) and \(x\cdot n_j=-\sinh d\), giving
\(c_{ij}=\cosh d\). In particular every positive contact is at least
\(1/2\). Draw an edge for each such contact. A simple edge has label
three.

No principal Gram matrix admits a strictly positive null vector.
Otherwise the corresponding combination \(w\) of normals is null
and satisfies all wall inequalities by the contact signs. Its
product with an interior point \(x\) is strictly negative. Normalizing
\(x+tw\) for \(t\ge0\) would give points in \(P\) tending to infinity.
Below we call this the null vector test.

## The equations at the centre

Choose a future unit point \(o\) maximizing
\(\min_i(-o\cdot n_i)=s=\sinh r_P>0\). A wall is active when its
height equals \(s\). The active height gradients positively span
\(o^\perp\). Otherwise some unit tangent \(v\) has all active
derivatives nonnegative. Along \(o\cosh t+v\sinh t\) the active
heights are at least \(s\cosh t\), and all others stay above \(s\)
for small positive \(t\). This contradicts maximality.

Let \(M\) have the \(N\) active normals as columns and \(G\) be their
Lorentz Gram matrix. Zero lies in the interior of the convex hull
of the gradients. Thus it has a convex representation with strictly
positive coefficients \(\lambda_i\) on all gradients, by first
assigning sufficiently small equal weights to them. Projecting off
\(o\) gives \(M\lambda=s o\). The normals therefore span the full
Lorentz space, so \(N\ge n+1\), \(G\) has rank \(n+1\) and exactly
one negative eigenvalue. With \(t=\lambda/s^2\) we have
\[
               o=sMt,\qquad Gt=-\mathbf1,\qquad t>0.             \tag{2}
\]
The active graph is connected since every block would have a
negative quadratic form on its own entries of \(t\).

Projecting \(Mv\) to \(o^\perp\) gives the useful inequality
\[
       s^2\left(\sum_i v_i\right)^2\ge -v^\top Gv
       =2\sum_{i<j}c_{ij}v_i v_j-\sum_i v_i^2.                  \tag{3}
\]
We take nonnegative weights, so we may keep only specified edges.

## A short list of possible active graphs

Suppose \(s^2<1/70\). Put \(\phi=(1+\sqrt5)/2\) and
\(a=\cos(\pi/5)=\phi/2>809/1000\).

* A contact of at least \(9/10\) is impossible. Start with its
  two ends, add a neighbor of the pair and then a neighbor of the
  triple. Assign weights \(3,4,2,1\), with the third node adjacent
  to the end of weight four. The right side of (3) is at least
  \(24(9/10)+8+2-30=8/5>10^2/70\). This excludes disjoint pairs
  and all labels at least seven. Indeed \(\cos(\pi/7)>9/10\)
  since it is a root of \(8x^3-4x^2-4x+1\), increasing for
  \(x\ge\sqrt3/2\) and negative at \(9/10\).
* A six with an adjacent simple edge and no third edge has a
  positive null vector, with middle entry one and end entries
  the two contacts. Otherwise a neighbor of the six contributes
  total contact at least \(1/\sqrt2\) to its ends. Unit weights
  give \(2(866/1000+707/1000)-3>9/70\).
* A five cannot be adjacent to a four or another five. Weights
  \(3,4,3\) give \(24(809/1000+707/1000)-34>10^2/70\).
  A triangle containing a five gives \(2a-1>9/70\) with unit
  weights. If the two ends of a five together have two distinct
  external neighbors, put weight four on each end and two on
  each neighbor. Add a fifth node of weight one adjacent to
  this set. The right side of (3) is at least
  \(32a+16+2-41>13^2/70\). Consequently every five has a leaf
  at one end and a node of degree two at the other.
* Follow such a five from its leaf to its second and third nodes.
  If the third has two further neighbors, add a sixth node adjacent
  to this five-node set. It must attach to the third node or one
  of the two further neighbors. Use weights \(29,38,33,15,18,7\).
  Assign 18 to the attachment node if it is one of the two
  neighbors. The right side of (3) is at least
  \[
       2204a+1254+495+594+126-3972
       >280.036>140^2/70.
  \]
  Thus the third node also has degree two, since \(N\ge10\).

Delete the leaf at each five. The remaining graph is connected
with labels three and four. Each deleted leaf has its own attachment
at a leaf of this remaining graph. We show directly that the
remaining graph is spherical.

On a shortest cycle all edges cannot be simple, by the null
vector test with unit weights. A cycle of length \(q\le5\) with
a four gives \(\sqrt2-1>q^2/70\) in (3). A longer shortest cycle
contains an induced path of five nodes with a four on an internal
edge. Two fours on the path give a subpath with fours at both
ends and simple edges between, with null vector one at its ends
and \(\sqrt2\) inside. With just one internal four, split the
path into simple chains of orders two and three at the four.
This too has a positive null vector. Indeed a simple chain of
order \(k\) has endpoint inverse diagonal \(2k/(k+1)\), by
successive elimination. The product of the two diagonals times
the squared contact is \((4/3)(3/2)/2=1\), and the inverse
endpoint columns are positive by the linear chain recurrence.

In a tree two fours give the same forbidden subpath. A four and
a branch give a path from the four to the nearest branch with
two further leaves there. Put value two on the path except for
the outer end of the four, of value \(\sqrt2\), and one on the
leaves. This is a positive null vector. A single four on a path
must therefore be terminal or split the path into two chains of
order two, by the preceding five-node test. Both possibilities
are positive definite by the endpoint formula.

In a simple tree a four-leaf star or two forks joined by a path
give null vectors of value two on the centre or joining path
and one on the four leaves. For one fork with arm lengths
\(p\le q\le r\), elimination at the centre gives pivot
\[
            \tfrac12\big((p+1)^{-1}+(q+1)^{-1}+(r+1)^{-1}-1\big).
\]
The triples \((2,2,2),(1,3,3),(1,2,5)\) give positive null
vectors by linear interpolation down the arms. Avoiding these
subtrees leaves \((1,1,r)\) for \(r\ge1\) and \((1,2,r)\) for \(2\le r\le4\),
all with positive pivot. A simple path is positive definite.

Thus the remaining graph has at most three leaves and order at
least seven. At least one five was deleted by the negative
eigenvalue of \(G\). A five cannot extend a short arm of length
one, since its third node would be the fork. On a path with
a terminal four it can extend only the opposite end. This leaves
the following possibilities.

## Two terminal fives

On a simple path extended at both ends put
\(b=2a^2-1=1/(2\phi)\). Eliminate the two new leaves. Twice the
remaining quadratic form on \(k=N-2\) nodes is
\[
            \sum_{i=1}^{k-1}(x_i-x_{i+1})^2-b(x_1^2+x_k^2).
\]
It is negative on constants and on the linear interpolation
from \(1\) to \(-1\), since \(4/(k-1)<2b\) for \(k\ge8\).
These two vectors are orthogonal for the form by reversal.
This contradicts the single negative eigenvalue.

Of the forks \((1,2,r)\), only \((1,2,4)\) can reach ten nodes,
and both longer arms must be extended. The resulting arms have
lengths \(1,3,5\). Their inverse diagonals at the ends next to
the centre are \(1,\phi+2,-1/\phi\). Indeed, starting at the
outer tip of a five, the inverse diagonal at each new end is
\(u\mapsto(1-c^2u)^{-1}\) with the next contact \(c\), starting
at one. For the first four steps the contacts are \(a,1/2,1/2,1/2\)
and the values are \(1/(1-a^2),\phi+2,4\phi^2,-1/\phi\).
The three diagonals sum to four, so the central pivot vanishes.
This contradicts rank \(n+1\ge10\) on ten nodes.

## One terminal five

Number the stem from the new leaf \(1\) through its neighbor
\(2\). Along its simple part (2) gives
\[
       t_1=a t_2-1,\qquad d=t_2-t_3=bt_2-2-2a,\qquad
       t_{2+j}=t_2-jd+j(j-1).                                   \tag{4}
\]
The recurrence holds up to the last stem node before a terminal
four or through the fork centre.

For a simple tail set \(m=N-1\). The last equation is equivalent
to adjoining \(t_{N+1}=0\). Thus \(d=t_2/m+m-1\) and
\((b-1/m)t_2=m+1+2a\). Positivity of \(t_N\) requires
\(t_2>m(m-1)\), impossible since \(bm(m-1)>2m+2a\) for \(m\ge9\).

For a terminal four, \(t_N=t_{N-1}/\sqrt2-1\) and
\(t_{N-2}-t_{N-1}=2+\sqrt2\). Hence
\[
        d=2N-6+\sqrt2,\qquad
        t_{N-1}=t_2-(N-3)(N-2+\sqrt2)<0.
\]
Indeed at \(N=10\) the first term is less than 62 and the
subtracted term exceeds 65. Each increment in \(N\) adds
\(2/b<7\) to the first term and more than 15 to the second.

For a fork the two leaves have value \(t_{N-2}/2-1\) and the
preceding stem value exceeds \(t_{N-2}\) by four. Thus
\[
            d=2N-6,\qquad t_{N-2}=t_2-(N-4)(N-1).
\]
At \(N=11\) the first term is less than 64 and the second is
70, with the second again increasing faster. Only \(N=10\)
and \(n=9\) remain.

## Moving the centre in the last case

Relabel the active graph as a \(D_9\) with stem \(1,\ldots,7\)
and leaves \(A,B\) at node seven, and an extra leaf \(h\)
attached by a five to node one. In this numbering (4) gives
\[
 t_h=18\phi+16,\qquad t_i=34\phi+2-14(i-1)+(i-1)(i-2)
 \quad(1\le i\le7),\qquad t_A=t_B=17\phi-27 .
\]
Let \(C=G^{-1}\) and \(c=\phi^3=2\phi+1\). The entries for stem
indices \(i,j\) and either leaf \(L=A,B\) are
\[
\begin{aligned}
 C_{hh}&=-2\phi,& C_{hi}&=-2\phi^2,& C_{hL}&=-\phi^2,\\
 C_{ij}&=2\min(i,j)-2c,& C_{iL}&=i-c,\\
 C_{LL}&=9/2-c/2,& C_{AB}&=7/2-c/2 .
\end{aligned}
\]
Indeed the \(D_9\) inverse has the displayed stem and leaf
entries with \(c=0\), as direct multiplication shows. Its
first column has entries two along the stem and one at the
leaves. Adjoining \(h\) gives pivot \(1-2a^2=-b\), yielding
the displayed inverse by the block inverse formula.

Set \(W=MCe_A\), where \(e_A\) selects the first fork leaf.
Then \(n_i\cdot W=\mathbf1_{i=A}\) on the active walls,
\(W^2=C_{AA}>0\), and \(o\cdot W=s t_A\). Put
\[
             R=2t_A/C_{AA},\qquad o'=o-sR W .
\]
This is a future unit point, by reflection in a spacelike
normal. All active heights are unchanged except the height at
\(A\), which has increased.

For any inactive unit wall normal \(w\) put \(u_i=-n_i\cdot w\)
on the active set. These contacts are nonnegative, with positive
entries at least \(1/2\). Since the ten active normals form a
basis, \(w=-MCu\). Consequently
\[
       u^\top C u=1,\qquad -o'\cdot w=s\,d^\top u,\qquad
       d=t-RCe_A.                                                \tag{5}
\]
We prove \(d^\top u>1\) uniformly over the possible contacts.
The bounds \(1.618<\phi<1.6181\) give
\(0.50<t_A<0.51\), \(0<R<0.43\).

Let \(E\) be the sum of the entries of \(u\) on \(h,1,2,3,4\)
and \(L\) their sum on \(5,6,7,A,B\). All entries of \(C\)
exceed \(-7\), and on the second block they exceed \(3/4\).
If \(E>0\), then \(E\ge1/2\) and
\[
                   1\ge (3/4)L^2-14EL-7E^2 .
\]
Thus \(L<20E\), since the right side at \(20E\) is
\(13E^2>1\) and increases thereafter. On the first block
\(d_i\ge21\) by \(t_4>21\) and \(C_{iA}<0\). On the second
block \(d_i\ge-0.51\), since \(d_A=-t_A\), \(C_{BA}<C_{AA}\)
and the three remaining stem entries are positive in \(d\).
Hence \(d^\top u\ge21E-0.51L>1\).

If \(E=0\), two positive entries already cost more than one
in (5). The smallest two diagonal terms are \(C_{55}>1.52\)
and \(C_{AA}=C_{BB}>2.38\), and the cross entry exceeds
\(3/4\). A single entry on a leaf would have to equal
\(1/\sqrt{C_{AA}}\), strictly between \(1/2\) and \(1/\sqrt2\),
which is no Coxeter contact. An entry on seven alone costs more
than one since \(C_{77}>4\). For five or six we have \(d_i>5\)
by the displayed formulas, proving \(d^\top u>1\) also here.

Every inactive wall therefore has height strictly above \(s\)
at \(o'\). Replace \(R\) by \(R+\epsilon\) with \(\epsilon>0\)
small. These strict inequalities persist since there are only
finitely many walls. The active heights remain at least \(s\),
and the new square is
\(-1+s^2 C_{AA}(R+\epsilon)\epsilon\), strictly between
\(-1\) and zero. Normalization increases every height strictly.
This contradicts maximality and proves (1).

## Consequence for the common centre

With \(z=\sqrt\delta\,o\) and \(f_i=-z\cdot n_i\), inequality
(1) gives \(f_i f_j\ge\delta/70\) for every pair of original
walls, including equal indices. This uses the same centre at
every vertex. The argument requires \(N\ge10\), so the
dimension-eight control retains its earlier \(1/232\) bound.
This estimate alone gives no dimension exclusion or positive
lower bound on the normalized ordinary mass.
