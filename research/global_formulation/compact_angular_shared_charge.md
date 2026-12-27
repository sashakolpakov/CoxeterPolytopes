# Heights of the common walls at the ends of an edge

Use the [angular observations](compact_angular_model.md) of a compact
hyperbolic Coxeter chamber in dimension nine or ten, or the same
observations on the eight-dimensional control. The [rows](compact_angular_shared_charge.py)
use the parent incenter and every original wall, preserve all parent
measurements and leave the 26 feature coefficients free. All sums
omit a common divisor \(M=\sum_p H_p^2\) and the optional overall
conic scale. The comparison uses no bound on the number of walls,
on distances or on the labels of meeting walls. It is proposed for
review and gives no exclusion by itself.

## What both ends see

Write \(z\) for the common interior vector, \(\delta=-z^2>0\),
\(H_p=-z\cdot p\) at unit vertices and \(f_j=-z\cdot n_j>0\) for
outward unit wall normals. In any spherical set of walls \(A\)
let \(C_A\) be the inverse of the unit normal Gram matrix, and set
\[
 e_A=f_A^\top C_A f_A,\qquad
 D_j(A)=\frac{(C_A f_A)_j}{\sqrt{(C_A)_{jj}}}.
\]
These heights are positive by inverse positivity. For an edge
leaving \(p\) by releasing node \(i\) of its incident diagram \(I\)
put \(K=I-\{i\}\), \(X_i=D_i(I)\), and \(d_j=D_j(K)\) for \(j\in K\).
The same retaining diagram \(K\) occurs at the other end \(p'\).
The number \(r\) of its components and all \(d_j\) agree at both
ends, even if the entering wall and the leaving wall have different
contacts with \(K\).

Let \(W=\delta+e_K=H_p^2-X_i^2\). Project \(z\) off the span of
the normals in \(K\). This adds the nonnegative combination with
coefficients \(C_K f_K\) of these normals to \(z\). The result
has square \(-W\), is future pointing and still satisfies every
other wall inequality strictly by the nonpositive products of
distinct wall normals. Its normalization lies on the open edge.
Its distances \(s,s'\) to the two ends sum to the edge length
\(L\), and \(X_i=\sqrt W\sinh s,\ X_{i'}=\sqrt W\sinh s'\).
Indeed \(H_p=\sqrt W\cosh s\), and similarly at \(p'\).
Convexity gives
\[
                  X_i+X_{i'}\ge 2\sqrt W\sinh(L/2).
\]

For four nonnegative numbers \(h_0,\ldots,h_3\) put
\[
 \Phi_K=\sum_{j\in K}h_{\deg_K j}d_j,\qquad
 \gamma_A=\min_{l\in A}\sum_{j\in A}h_{\deg_A j}
      \frac{(C_A)_{jl}}{\sqrt{(C_A)_{jj}(C_A)_{ll}}}.
\]
Take \(A\) over individual components of \(K\). Then
\[
 \sqrt W\,\Phi_K\ \ge\ \sum_{A\subseteq K\ {\rm component}}\gamma_A e_A .
                                                               \tag{1}
\]
In fact put \(a_l=\sqrt{(C_A)_{ll}}f_l\) and denote the normalized
inverse matrix in this display's definition of \(\gamma_A\) by \(B\).
The heights on \(A\) are \(Ba\) and \(e_A=a^\top B a\).
The vector \(a\) is nonnegative and \(B\) is a Gram of unit vectors,
so \(\sum a_l\ge\sqrt{e_A}\). The part of \(\Phi_K\) from \(A\)
is at least \(\gamma_A\sum a_l\), and \(W\ge e_A\).

Choose nonnegative endpoint prices with
\(b_i+b_{i'}\le2\sinh(L/2)\). Multiply the length comparison by
\(\Phi_K\) and use (1) on each edge. Summing both ends at fixed
\(r\) gives
\[
 \boxed{\quad
 \sum_{p,i:\,r}X_i\Phi_K \ \ge\
 \sum_{p,i:\,r} b_i \sum_{A\subseteq K\ {\rm component}}\gamma_A e_A .
 \quad}                                                        \tag{2}
\]
Neither side needs an ordinary counting factor \(\delta\).

## Two choices of prices

Use the [endpoint calculation](compact_angular_transport_moments.md#the-price-of-one-shared-edge)
on the component \(T\) containing \(i\). For clarity, in each oriented
minimal empty intersection containing the two exchanged walls, first
clear the other walls of that intersection. Let \(a,a'\) be lower
estimates of the inverse squared projection lengths of the two
exchanged normals and \(q\) a lower estimate of their negative product
after projection. Use \(\ell=q\sqrt{aa'}\) rounded down as in the
parent table. Its entries have \(\ell\ge1\), with \(a=a'=q=1\)
allowed for disjoint walls. Clearing the remaining walls of \(K\)
can only increase that negative product and decrease the two squared
lengths by inverse positivity. Thus for the actual entry,
\[
 a\le c_i=(C_T)_{ii},\qquad a'\le c_{i'},\qquad
 \cosh L\ge q\sqrt{c_i c_{i'}}.
\]
Here the normalized projected normals are the two endpoint normals
in the hyperbolic line. Retain the same necessary rooted pattern
test and upper bound test on \(a\) as in the parent table. These
include the true marking at either end. Write \(c_i^-\le c_i\)
for the lower inverse diagonal of the observed component. Minimize
over the surviving entries independently at each end,
\[
 u_i=\min \ell\max(1,c_i^-/a),\qquad
 v_i=\min \ell^2\max(1,c_i^-/a).
\]
Using the actual entry and its reverse proves
\(u_i u_{i'}\le\cosh^2 L\) and \(v_i\le\cosh^2 L\).
For the whole dihedral pool from label five upwards use the label
five lower inverse diagonal and no upper bound. The rooted test
allows all label ranges of the pool.

For the separate \(r\) rows use \(b_i=b(u_i)\), where
\[
 b(u)=
 \begin{cases}
     \sqrt{(u-1)/2},&1\le u\le 2,\\
     (1+\log(u/2))/\sqrt 2,&u\ge 2 .
 \end{cases}
\]
Indeed the second derivative of \(g(x)=\sqrt{(e^x-1)/2}\) on
\(x>0\) has the sign of \(e^x-2\). Its tangent at \(\log 2\)
has value and slope \(1/\sqrt2\) there. Hence \(b(e^x)\) is
increasing, concave and at most \(g(x)\) on the nonnegative axis.
Jensen's inequality and the product estimate give
\[
 (b_i+b_{i'})/2\le b(\sqrt{u_i u_{i'}})\le
    \sqrt{(\cosh L-1)/2}=\sinh(L/2).
\]

For a second comparison sum over all \(r\) and first use the true
charge \(\sinh(L/2)\) at each end. A lower bound at the individual
end is \(a_i^*=\sqrt{(\sqrt{v_i}-1)/2}\). In components of rank
at least two raise this to at least \(w(1/5)\), where
\[
       w(t)=\sqrt{\big((1-t^2)^{-1/2}-1\big)/2}.
\]
This uses the [short edge alternative](compact_angular_ears.md#a-short-edge-forces-long-transverse-edges).
Let \(\beta=w(1/2)\) and
\[
 t_1=200/1000,\quad t_2=280/1000,\quad
 t_3=413/1000,\quad t_j=1/2\quad (j\ge4).
\]
At a vertex take any \(k\ge1\) of its directions. Then
\[
 \sum_{i\ {\rm chosen}}\sinh(L_i/2)
 \ \ge\
 B(k)+\sum_{i\ {\rm chosen}}(a_i^*-\beta)_+,\qquad
 B(k)=\min\left((k-1)\beta,\ \sum_{j=1}^k w(t_j)\right).        \tag{3}
\]
To see this, cap each true charge at \(\beta\). Either one edge
has speed \(\tanh L<1/5\), in which case all the others have speed
above \(9/10\), or the ordered speeds are at least the \(t_j\)
by the [ordered speed bounds](compact_angular_speed_bins.md#a-simultaneous-length-constraint).
This proves the comparison for the capped sum. The remaining excess
on each edge is at least the stated positive part. In the rational
implementation choose the rounded-down cap \(\beta\) itself for this
split and use the same rounding for \(w(t_j)\). These rounded prices
increase weakly with \(t_j\) and never exceed the rounded cap.

## Linear forms in the parent coordinates

At a vertex with \(c\) components an edge releasing \(i\in T\)
has \(r=c-1+\deg_T i\), since each component is a tree.
Use the four unit vectors for \(h\) and the indicator of positive
degrees, omitting empty rows and the last indicator when the only
possible positive degree is one.

* For \(j\) in a different component \(A\) of the vertex,
  \(d_j=X_j\) and its degree is unchanged. For a released degree
  \(a\) and retained degree \(b\), add \(h_b\) times the column
  \(\mathrm{dot\_out}(c,\min(a,b),\max(a,b))\) to the left of
  (2) at \(r=c-1+a\). When \(a\ne b\), visit the opposite order
  too, with \(h_a\) at \(r=c-1+b\). At equal degrees the column
  already counts both orders.
* For this same outside component \(A\), the right side uses
  \(\gamma_A b_i\) times \(\mathrm{charge}(c,A,T)\), the sum of
  \(e_A\) over ordered pairs of distinct occurrences, including
  both orders for equal types. In the comparison over all \(r\)
  apply (3) to all \(n-|A|\) directions outside the occurrence
  \(A\) at once. Use \(\gamma_A B(n-|A|)\) times the energy
  column of \(A\), plus \(\gamma_A(a_i^*-\beta)_+\) times the
  same ordered charge column for each \(i\in T\). An occurrence
  with no outside directions contributes nothing here.
* Within a nonpooled \(T\) write \(C=C_T\). On the remaining
  nodes put \(P_{jk}=C_{jk}-C_{ji}C_{ik}/C_{ii}\). This is the
  inverse for the deletion by block inversion. Each branch \(A\)
  of the deletion is a component of \(K\). Use
  \(d_j=(P f)_j/\sqrt{P_{jj}}\) and
  \(\deg_K j=\deg_T j-\mathbf1_{i\sim j}\). The products \(X_i d_j\)
  on the left and the energies \(f_A^\top P_{AA}f_A\) on the right
  are quadratic forms on the existing wall products within \(T\).
  Add the two coefficients of each off-diagonal entry before
  using the stored unordered pair. For the comparison over all
  \(r\) charge each branch the single price \(a_i^*\).
* If \(T\) is pooled, its deletion leaves one singleton. Its
  energy is \(e_T-X_i^2=d_j^2\) by projection. Use
  \(X_i d_j\le X_i^2/6+3(e_T-X_i^2)/2\) on the left and the
  exact difference on the right. When a retained component \(A\)
  is pooled, \(\gamma_A\ge h_1(1+\cos(\pi/5))\). No finite
  upper inverse estimate is needed there.

These identities hold before averaging over any component labellings
or taking a common mixture of the parent tags. For (2) round the
left coefficients up and the right coefficients down. In the
nonpooled deletion use the [inverse enclosures](compact_angular_dual.md)
and outward rounding on the subtraction defining \(P\), taking
entrywise lower bounds at least the identity and setting entries
between branches to zero. The original wall heights are positive,
so entrywise bounds suffice. The logarithm of \(u/2\) is bounded
below by removing powers of two and using
\(\log x\ge2\sum_{j=0}^9 y^{2j+1}/(2j+1)\) at \(1\le x\le2\),
\(y=(x-1)/(x+1)\), including \(x=2\) for each removed factor.
This follows by integrating the geometric series. Square roots
use rational bounds by integer squaring. After combining terms
round every coefficient of the left minus the right side upwards
on the grid \(10^{-7}\), valid since all measured columns are
nonnegative.

For example, at a vertex of nine isolated components the ordered
row for \(h_0=1\) uses the contribution
\(\sum_{i\ne j}X_iX_j\) on the left and at least
\(B(8)\sum_j X_j^2=B(8)(H_p^2-\delta)\) on the right.
This is one contribution to a sum over all vertices. The positive
coefficient of the energy remains when ordinary mass tends to zero.
No claim that such vertices separately satisfy the row is needed.

## Eight-dimensional control

Use the [stored chamber](../../data/known_examples/bugaenko_compact_h8.json)
at the [exact incenter](compact_incenter_example.py) and check all
original wall signs. With the stored roots of squared norm two
divide the root Gram by two and the raw products of their heights
by two. At both ends of every edge recover all seven retaining
dual squares by deleting the departing node. Compare these squares,
their degrees, the retaining component counts and \(W\) exactly.
Check both individual prices and the mean of the two separable
prices against the actual squared hyperbolic cosine by squaring
\(1+2b^2\). Check the ordered speed alternatives at all vertices.
For every generated row evaluate the actual wall products, ordered
charges, energies and axial squares in the original quadratic
field. The mixed products have nonnegative coefficients. Use lower
square-root brackets with denominator \(2^{80}\) for these products,
then require the resulting lower bound on the row to be nonnegative.
