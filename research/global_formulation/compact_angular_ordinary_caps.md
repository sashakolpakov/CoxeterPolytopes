# Counting maxima with ordinary face incidences

The [proposed rows](compact_angular_ordinary_caps.py) compare \(f_q\)
with vertex counts decorated by one or two spherical components.
They apply for \(3\le q<n\) in every compact hyperbolic Coxeter
chamber of dimension \(n=8,9,10\), without a bound on labels or
distances. They preserve the [parent measurements](compact_angular_model.md)
and all 26 feature coefficients. The proof awaits independent review.

Fix the common interior vector \(z\) and put \(\delta=-z^2\).
At each vertex \(p\) release a set \(L\) of \(q\) incident directions.
Let \(Q\) be that face and \(S\) its retained walls. Write \(H=-z\cdot p\)
and \(f_i=-z\cdot n_i\) for unit wall normals. If \(C_S\) is the
inverse wall Gram on \(S\), define
\[
             x_L=\frac{\delta+f_S^\top C_S f_S}{H^2}.
\]
This is in \((0,1]\) by orthogonal projection. The numerator is the
squared height of \(Q\). We use the ratio locally and then sum the
probabilities of maxima with ordinary counting measure. In particular
each \(q\)-face pays exactly one unit, even when its squared height is
small compared with the height of a vertex.

## From a tangent cone to the Klein chart

Put \(b=(q-1)/2\). In the tangent space of \(Q\) at \(p\) let \(P\)
be the spherical probability of all \(q\) inward edges pointing
downhill. This is the probability that a random functional lies in
the polar cone of the edges. Use the pair and quartet marks \(a_A\)
from the [sign calculation](compact_angular_higher_signs.md#lower-bounds-for-the-uniform-sphere).
For each occurrence of a spherical component \(T\) of the vertex,
count the marks contained in its released directions. We have
\[
       2^q P\ge\eta_L=1+
             \sum_T\sum_{k=2,4}\ \sum_{\substack{A\subseteq T\cap L\\|A|=k}}a_A .
\]
Indeed the indicator multiplied by \(2^q\) is the product of one
minus each sign. Odd moments vanish, all even moments are nonnegative,
and a quartet has moment at least the largest of the three products
of its pair lower bounds. These statements use the original wall
Gram. The projected face need not be Coxeter.

For clarity we give the comparison with the chart. Write \(x=x_L\).
The [change of direction](compact_angular_higher_signs.md#how-the-orientation-changes)
leaves the transverse Gaussian coordinates unchanged and multiplies
one axial coordinate by \(\sqrt x\), up to a common scale. Its density
relative to the uniform sphere increases with \(u=\sin^2\theta\),
where \(\theta\) is the angle to the axis. The case \(x=1\) permits
any axis. Among sets of spherical measure \(2P\) the two axial caps
therefore minimize the new probability. Apply this to the union of
the polar cone and its negative, disjoint except on a null set.

For the uniform sphere let \(F\) be the distribution function of
\(u\), with beta density proportional to \(u^{b-1}(1-u)^{-1/2}\).
Set \(h(t)=F(1/(1+t))^{-1/b}\) for \(t\ge0\). Then \(h(0)=1\)
and \(h\) is concave. Indeed substitution in the beta integral gives
\[
 h(t)^{-b}=\int_0^1
    \left[(1+t)^{1-1/(2b)}(1+t-v)^{1/(2b)}\right]^{-b}
                              \frac{v^{b-1}\,dv}{B(b,1/2)} .
\]
The bracket is concave by the weighted geometric mean. The functional
\((\int g^{-b})^{-1/b}\) is increasing and concave on positive
functions. For concavity normalize two functions to have value one.
Any convex combination then has value at least one by convexity of
the negative power. Homogeneity gives the general assertion.

Choose \(t\) with \(h(t)^{-b}=2P\). Under the axial rescaling the
preimage of the caps has threshold \(\cot^2\theta\ge t/x\).
Concavity gives \(h(t/x)\le(h(t)-1+x)/x\), and
\(h(t)\le4\tau\) for \(\tau=\eta_L^{-1/b}\in[1/4,1]\).
Consequently the chart probability of the maximum at this vertex
satisfies
\[
 2^q P_{\rm chart}\ \ge\
 \left(\frac{x}{\tau-(1-x)/4}\right)^b
 \ \ge\ \eta_L\,\Phi(x),\qquad
 \Phi(x)=\left(\frac{x}{1-\alpha+\alpha x}\right)^b,\quad
 \alpha=\min\left(\frac14,\frac{q-3}{q+1}\right).
\]
The last step uses \(\tau\alpha\le1/4\).
The function \(\Phi\) is increasing and convex on \([0,1]\).
In the interior its second derivative has the sign of
\((b-1)(1-\alpha)-2\alpha x\), nonnegative since
\(\alpha\le(b-1)/(b+1)\). In dimension three it is linear.
Every generic linear functional on a bounded Klein face has a unique
maximum. A vertex is this maximum precisely when all its incident
edges in the face point downhill. Hence
\[
                  2^q f_q\ge\sum_{p,L}\eta_L\Phi(x_L).           \tag{1}
\]

## Averaging the releases of one component

At a vertex \(H^2=\delta+\sum_T e_T\) with \(e_T=f_T^\top C_T f_T\).
On retaining \(S\), the part of this energy from \(T\) becomes
\(f_T^\top C_{T\cap S} f_T\), padding inverses with zeros. We bound
its average from below by \(c_T(n,q,k)e_T\) under two distributions.
For \(k=0\) all \(N=\binom nq\) releases have unit weight. For
\(k=2,4\) the weight of a release is the sum of the \(k\)-marks
in \(T\cap L\). Skip zero total weights. For a support \(J\subseteq T\)
the total weight of releases avoiding it equals
\[
     B(J)=\binom{n-|J|-k}{q-k}
            \sum_{\substack{A\subseteq T\setminus J\\|A|=k}}a_A ,
\]
with empty mark of weight one and impossible binomials zero.
Indeed first require the \(k\) marked directions and then choose
the remaining releases. For a distinct occurrence \(D\), given the
mark, this is the unmarked calculation \(c_D(n-k,q-k,0)\), since
the \(k\) fixed directions lie outside \(D\).

By the [walk expansion](compact_angular_walks.md#the-common-weights-on-subfaces),
the averaged inverse is a sum of walk matrices on connected \(J\)
with multipliers \(B(J)/B(\varnothing)\). No ambient vertex diagram
list is needed. Use the entrywise lower walk bounds and an entrywise
upper bound for \(C_T\). Round the first matrix down and the second
up on a common integer scale. A positive definite difference between
the former and \(c\) times the latter proves the desired inequality
on nonnegative wall heights. The implementation uses positive pivots
of exact fraction-free elimination, keeping only verified positive
prices in the bisection. The single-node walks alone give the alternative
\[
             c=\frac{\min_i B(\{i\})}{B(\varnothing)\max_i\sum_j C^+_{ij}},
\]
where the maximum row sum of the symmetric upper matrix bounds its
largest eigenvalue. This is strictly positive for unmarked finite
types when \(q<n\).

With no directions released take \(c=1\). If the mark uses the
entire component take zero. For a single node use \((n-q)/n\).
For the dihedral pool use \(\binom{n-2}q/N\) in the unmarked case
by retaining both nodes, valid for arbitrarily large labels.
All its ordinary label bins use identical prices.

## Ordinary rows

Write \(\phi_T\) for \(\Phi(c_T(n,q,0))\), rounded down by integer
square roots, and use the same downward convention for every price.
The mean of \(x_L\) is at least the smallest retained fraction among
the components present, since \(\delta\) is retained in full. Jensen
therefore gives, for any threshold \(d\),
\[
       \sum_L\Phi(x_L)\ge N\min_T\phi_T
            \ge N\left[d-\sum_T(d-\phi_T)_+\right].          \tag{2}
\]
The sums at a vertex count occurrences, including repeated types.
There is a correction using just pairs. Set \(a_T=(d-\phi_T)_+\).
In (2) we may add to the final lower bound
\[
             \frac{N}{n}\sum_{T<D} (|T|+|D|)\min(a_T,a_D)
\]
over unordered pairs of occurrences. Indeed, at level \(u>0\) call
the occurrences with \(a_T\ge u\) active. If there are \(m\ge1\),
the sum of their ranks over all pairs is at most \((m-1)n\).
Integrating over \(u\) bounds the correction by
\(N(\sum_T a_T-\max_T a_T)\), precisely the excess subtracted
when bounding the maximum by a sum. For equal types halve the
coefficient on the ordered pair column.

For a marked occurrence \(T\) and size \(k\) let \(w=B(\varnothing)\),
\(\phi_*=\Phi(c_T(n,q,k))\) and \(\phi'_D=\Phi(c_D(n-k,q-k,0))\).
The weighted Jensen bound adds at least
\[
              w\left[t-\sum_{D\ne T}(t-\phi'_D)_+\right],
                        \qquad 0\le t\le\phi_* ,              \tag{3}
\]
to the right of (2) for that part of (1). Use (2) at each distinct
unmarked price and (3) at \(t=\min(d,\phi_*)\). At the smallest
unmarked price use the minimum of \(\phi_*\) and all possible
\(\phi'_D\), so no pair penalty is needed there.

Summing (2) and (3) in (1) uses just the [ordinary incidence columns](compact_angular_links.md).
The pair penalty counts ordered distinct occurrences, with a shared
column for the two orders of different types. Multiply everything
by the common factor \(\delta/\sum_p H_p^2\). For \(3\le q\le n-2\)
the first row guarantees a strictly positive lower bound on
\(f_q/f_0\), independent of how small the normalized vertex count
\(\sigma\) is. The generator checks positivity after rounding.
For \(q=n-1\) the dihedral pool can have zero price. These homogeneous
rows alone do not prevent the ordinary counts from vanishing together
in a limiting LP assignment.

The control uses one common centre of the stored eight-dimensional
chamber. It computes the ratio for every release by direct projection,
checks its unmarked and marked averages in the exact quadratic field,
and encloses the sum in (1) by rational intervals. It checks the
measured count against the upper endpoint and each row's demand
against the lower endpoint.
