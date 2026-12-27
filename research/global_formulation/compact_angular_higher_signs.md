# Random orientations on faces of every dimension

These [proposed rows](compact_angular_higher_signs.py) extend the
[sign variance calculation](compact_angular_signs.md) for compact
hyperbolic Coxeter chambers in dimensions nine and ten. The
eight-dimensional control uses the same formulas. They keep the
parent lift, all 26 feature potentials and the same normalization.
No upper limit on labels, lengths or facet counts enters. Independent
review is pending.

Choose the same interior centre \(z\) as in the [angular LP](compact_angular_model.md).
At a unit vertex \(p\) put \(H=-z\cdot p\), and let the matrix \(K\)
be the Gram of the unit outward dual directions there. Choose \(q\)
directions \(L\) to release, with \(3\le q\le n\). The resulting
face \(Q\) has squared projection height \(W_Q\). We compare two
random orientations of the edges at \(p\), one in the hyperbolic
tangent space and one in the Klein chart \(-z\cdot x=1\).
Only the second is used to count the faces.

## How the orientation changes

In the tangent \(q\)-plane let \(u_i\) be the unit inward edge
directions. They have Gram \(K_L\). Write \(v\) for the orthogonal
projection of \(z\) into this plane divided by \(H\). Then
\[
        \lambda=1-\|v\|^2=W_Q/H^2\in(0,1].
\]
Indeed projecting \(z\) onto the Lorentz span of \(Q\) retains
\(Hp+Hv\). The derivative of passage to the chart takes \(u\)
to \((u+(v\cdot u)p)/H\). After a common rescaling the resulting
metric is \(I-vv^\top\). Thus a random linear functional of
isotropic Gaussian law in the chart pulls back, up to scale, to
a Gaussian of covariance \(I-vv^\top\) in the original plane.
Restricting a single isotropic Gaussian of the full chart gives
this law on every incident face.

In direction \(\xi\) on the unit sphere the density relative to
uniform measure is
\[
 \lambda^{(q-1)/2}
    \big(1-(1-\lambda)\sin^2\theta\big)^{-q/2},                  \tag{1}
\]
where \(\theta\) is the angle to \(v\). If \(v=0\) the density
is one. To see (1), integrate the Gaussian along the ray. The
determinant contributes \(\lambda^{-1/2}\) and the radial
integral contributes \((\xi^\top(I-vv^\top)^{-1}\xi)^{-q/2}\).

Write \(s_i=\operatorname{sign}(\xi\cdot u_i)\) and let \(a\)
count positive signs. We use the three nonnegative functions
\[
        g_0(a)=2^q{\bf 1}_{a=0},\qquad
        g_r(a)=(2a-q)^{2r}\quad (r=1,2).
\]
The first counts a maximum with a factor \(2^q\). Minima give
the same count by reversing signs.

## Lower bounds for the uniform sphere

Under uniform measure the signs are those of a centered Gaussian
with covariance \(K_L\). Its precision matrix \(K_L^{-1}\) has
nonpositive off-diagonal entries. Indeed the full \(K^{-1}\)
is a positive diagonal rescaling of the wall Gram. Elimination
of the other directions by Schur complements preserves these
signs. This uses only the original chamber.

For any set \(A\) let \(s_A=\prod_{i\in A}s_i\). Conditional
on the absolute Gaussian coordinates, the probabilities of the
signs are proportional to
\(\prod_{i<j}\exp(J_{ij}s_i s_j)\) with \(J_{ij}\ge0\).
Factor each exponential as
\(\cosh J_{ij}(1+\tanh J_{ij}\,s_i s_j)\). In the sum against
\(s_A\) all terms vanish unless every sign has even exponent.
The surviving terms are nonnegative. Thus every sign monomial
has nonnegative expectation, including conditionally.

We also have \(\mathbb E(s_A s_B)\ge\mathbb E(s_A)\mathbb E(s_B)\).
Take independent copies \(Y,Y'\) of the Gaussian with signs
\(s,s'\). Then \(U=(Y+Y')/\sqrt2,\ V=(Y-Y')/\sqrt2\) are
independent copies as well. Given \(|U|,|V|\), each \(s_i\)
is the sign of the larger absolute coordinate at \(i\). The sign
\(s'_i\) agrees if this is the coordinate of \(U\), and reverses
otherwise. Ties have probability zero. Hence
\((s_A-s'_A)(s_B-s'_B)\) is either zero or four times a product
of sign monomials in \(U,V\). Its expectation is nonnegative
by conditional independence and the preceding expansion. Dividing
by two proves the assertion.

Within a spherical component set \(a_{ij}\) to a rational lower
bound for \(\mathbb E(s_i s_j)=(2/\pi)\arcsin K_{ij}\) from
the [angular enclosures](compact_angular_dual.md), rounding down
to thousandths. In the dihedral pool use \(3/5\), the value at
label five. For four nodes in a single component take \(a_A\)
to be the largest product \(a_{ij}a_{kl}\) over the three pairings.
All other nonempty sets can use zero. These bounds are independent
of the other directions released.

In the multilinear sign expansion of \(g=g_r\), all coefficients
of even degree are nonnegative. For \(r>0\) expand the even power of
the sum, and for \(r=0\) use \(\prod_i(1-s_i)\). Odd monomials
have expectation zero. The coefficient on a given \(k\)-subset is
\[
 \beta_k=2^{-q}\sum_{i=0}^k\sum_{j=0}^{q-k}
     (-1)^{k-i}\binom ki\binom{q-k}j g(i+j).
\]
The uniform expectation is therefore at least
\(\beta_0+\sum_{k=2,4}\beta_k\sum_{A\subseteq L,\,|A|=k}a_A\),
omitting \(k>q\).

## A contribution from the two extreme orientations

The event that all signs are positive contains an orthant.
Indeed in \(K_L^{-1}=TT^\top\) the lower triangular Cholesky
factor has nonpositive entries below the positive diagonal by
the same elimination rule. Its inverse is entrywise nonnegative
by forward substitution. The columns of \(T^{-1}\) have Gram
\(K_L\), so they realize the \(u_i\) up to an orthogonal map.
The opposite orthant has all signs negative.

On either of these orthants the conditional second moment matrix
of the uniform sphere has diagonal \(1/q\) and off-diagonal
\(2/(\pi q)\). This follows by taking absolute coordinates of
independent standard normals and using independence from the
radius after normalization. The largest eigenvalue is
\((1+2(q-1)/\pi)/q\). Thus the mean of \(\sin^2\theta\) there
is at least \((q-1)/(3q)\).

Apply \((1-x)^{-q/2}\ge1+qx/2\) in (1), using the extra term
only on these two orthants. Put \(b=(q-1)/2\) and
\(u=(g(0)+g(q))(q-1)/(6\cdot2^q)\). The chart expectation obeys
\[
 \mathbb E_{\rm chart} g(a)\ \ge\
 \lambda^b \left[\beta_0+u(1-\lambda)+
       \sum_{k=2,4}\beta_k\sum_{\substack{A\subseteq L\\|A|=k}}a_A\right].
                                                                    \tag{2}
\]

## The linear rows

Suppress the common normalization. Write \(w_J\) for the
[walk weights](compact_angular_walks.md) of the supporting faces
\(P_J\). Each \(Q\) has
\(W_Q=\sum_{J:\,P_J\supseteq Q}w_J\), including
\(w_\varnothing=-z^2\). Choose any subset of supporting
dimensions, and optionally restrict to \(q\)-faces with at
least \(2q\) facets. Write \(W'_Q\) for the selected part
of \(W_Q\), setting it to zero on excluded faces.

First drop the marked terms in (2). Its remaining right side
is increasing in \(\lambda\), since \(0\le u\le b\beta_0/3\).
Multiply by \(W'_Q\) and replace \(\lambda\) by \(W'_Q/H^2\).
The result is \(H^2\psi(W'_Q/H^2)\), with
\[
                \psi(x)=x^{b+1}(\beta_0+u(1-x)).
\]
It is convex on \([0,1]\), since the sign of its second
derivative in the interior is the sign of
\(b(\beta_0+u)-(b+2)ux\). Use its tangent \(s x-d\)
at any rational square \(t^2\), giving rational \(s,d\).
With \(h_i(Q)\) the count of vertices of outdegree \(i\)
in a generic linear orientation, put
\(A_g(Q)=\sum_i h_i(Q)g(i)\). The counts are independent
of the orientation by binomial inversion. Summing gives
\[
 \sum_Q W'_Q A_g(Q)\ \ge\
          s\sum_Q W'_Q f_0(Q)-d\binom nq \sum_p H_p^2.         \tag{3}
\]
The negative term uses all \(q\)-subsets at every vertex, even
when \(W'_Q=0\). The baseline in (2) is at most \(\beta_0\).
Thus on known products of one or two simplices the left side
can use \(\min(A_g(Q),\beta_0 f_0(Q))\), since the tangent
lower bound is no larger than either value after weighting.

For the full set of supports, when \(r=0\), (3) already tests
the weighted number of \(q\)-faces against
\(\sum_{m\ge q}\binom mq V_m\). This term can stay positive
when the ordinary mass \(\sigma=V_n\) tends to zero. For
example a formal mass \(V_8=1\) in dimension nine still pays
for every choice of five directions in that eight-face.

To evaluate (3), let \(S_{m,j}=\sum_{J:\dim P_J=m}w_J f_j(P_J)\).
These are the [weighted counts](compact_angular_weighted.md)
with \(S_{m,0}=V_m,\ S_{m,1}=mV_m/2\). For each selected \(m\)
the untrimmed score and the vertex count are respectively
\[
 \sum_{j=0}^q \binom{m-j}{q-j} S_{m,j}
           \sum_{i=0}^j(-1)^{j-i}\binom ji g(i),
 \qquad \binom mq V_m .
\]
Indeed a \(j\)-face lies in \(\binom{m-j}{q-j}\) incident
\(q\)-faces and \(h_i\) is the binomial inverse of the face
counts. For the pooled class use its own [\(g\)-vector columns](compact_angular_links.md).
Its difference at index \(j\) contributes one unit to each
\(h_i\) with \(j\le i\le q-j\).

## Adding the marked terms

Use all supports and all \(q\)-faces, with no product cap. For
each \(k=2,4\) with \(\beta_k>0\) take another tangent \(s_k x-d_k\)
to \(\beta_k x^{b+1}\). Add to the right of (3)
\[
      \sum_{p,L}\sum_{\substack{A\subseteq L\\|A|=k}}
                       a_A(s_k W_Q-d_k H_p^2).
\]
Here \(Q\) is the \(q\)-face at \(p\) specified by \(L\).
Each marked subset of a component \(T\) occurs
\(\binom{n-k}{q-k}\) times in the negative term. Use the same
multiplicity with the ordinary component count for the empty
support of the positive term.

For a nonempty walk support \(J\) disjoint from \(A\) the
multiplicity in the positive term is exactly
\(\binom{n-|J|-k}{q-k}\), taken as zero when the upper index
is too small. Within \(T\), multiply this coefficient by the
mark sum avoiding \(J\) and the lower walk matrix on \(J\).
Sum these matrices against the original wall-height products,
rounding nonnegative coefficients down to five decimal places.
There is no internal contribution from a pooled dihedral since
the only eligible mark uses both nodes. For a distinct component
\(D\) use \(|J|\le |D|\) in the binomial and the full energy
of \(D\) on the ordered occurrence pair \((D,T)\). This gives
a lower bound and includes repeated types.

The control reconstructs the \(h\)-vectors by a single lexicographic
orientation of the stored chamber in a bounded chart, which is
realized by a sufficiently small generic linear perturbation.
It computes the projection heights and supporting weights in the
quadratic field, compares the marked formulas with direct incidences
and checks the generated inequalities. These checks address one
example and do not by themselves establish a dimension exclusion.
