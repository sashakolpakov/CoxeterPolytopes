# What the full Gale condition adds to the Gram minors

Consider two candidate nine-wall vertex frames, both of type \(D_9\).
Let \(A\) denote the positive definite unit Gram of the frame, put
\(J=\mathbf 1\mathbf 1^\top\), and use the following common Gram on
18 distinct walls:
\[
 G=\begin{pmatrix}A&A-3J\\ A-3J&A\end{pmatrix}.
\]
All entries between the frames are at most \(-2\). Each cross-frame
pair is ultraparallel in a Lorentz realization. Write \(s=\mathbf
1^\top A^{-1}\mathbf 1\). The two orthogonal copy-sum and
copy-difference spaces reduce \(G\) to \(2A-3J\) and \(3J\).
Since \(3s>2\), the first block has eight positive and one negative
eigenvalue by a rank-one congruence; the second has one positive
eigenvalue. The inertia of \(G\) is \((9,1,8)\).

Every subset from one frame is spherical. Every mixed subset contains
a cross-frame pair of negative determinant, so has exactly one
negative direction by interlacing. The minimal indefinite subsets are
precisely the 81 cross-frame pairs, there are no parabolic subsets,
and every minor of order at least eleven vanishes. This satisfies
the principal sign and rank rules on the proposed two-frame nerve.
It cannot be the full wall list of a compact chamber.

Here is a certificate of the failure visible in the Gale transform.
The entire kernel of \(G\) consists of \((v,-v)\) with
\(\mathbf1^\top v=0\). Fix \(i\) and take \(h_i=0\), \(h_j=1\) for
\(j\ne i\). The vector \((h,h)\) is perpendicular to this kernel.
For a Gale matrix whose columns span the kernel, this gives strictly
positive coefficients on every Gale row outside the pair
\(\{i,i'\}\), and zero on exactly those two rows. Thus the full
positive-complement test declares the pair a face. Its Gram entry is
\(-2\), so its principal determinant is \(-3\). In a compact
chamber the Gale and spherical tests must agree. Equivalently the
proposed nerve leaves every eight-wall ridge of a vertex simplex with
only one completion, whereas the polar boundary requires two. The
calculation treats the 18 walls as the whole configuration. Omitted
walls can change the Gale test and supply missing completions in an
endpoint window.

The full-chamber implication uses projective normalization. For a
strict interior point \(o\), scale each outward normal \(n_i\)
by the positive factor \((-\langle o,n_i\rangle)^{-1}\). They
give an affine configuration of points of the projective polar;
their homogeneous dependencies are the kernel of the rescaled
Gram. A positive vector on the complement of \(S\), zero exactly on
\(S\), lies in the row space precisely when the polar has an exposed
face with those labels. Polarity, compactness and simplicity identify
this with the indicated original facets meeting in a face. Reversing
the positive normal scalings merely rescales the coefficients in a
Gale dependence and leaves its support and signs unchanged.

The [all-subset control](../../results/compact_vinberggale_examples_20261225.json)
tests equality of the Gale and Gram predicates on two complete compact
examples. It also records which disjoint pairs of Lannér diagrams have
nonsingular unions. McLeod uses the complete face hypergraph for each
admissible type before requiring consistent labels and testing the full
Gram. [McLeod, §§2–5, 7.3](https://arxiv.org/html/2608.02894v2)

## Gale exchange signs determine which wall closes an edge

Take all \(d\) incident walls \(Q\) of one vertex \(q\) and two distinct
exterior facets \(u,v\). The \(d+2\) normals have a single dependence
\(\sum_{k\in Q}a_k e_k+a_u n_u+a_v n_v=0\) up to scale. The finite
point \(q\) pairs strictly negatively with each exterior normal, so
\(a_u,a_v\) are nonzero and have opposite signs. At the other endpoint
of the edge releasing \(k\), if \(u\) closes it, simplicity gives
strictly negative products with \(e_k\) and \(n_v\) and zero with
the other normals in the dependence. Thus \(a_k\) has the sign of
\(a_u\). If \(v\) closes it, \(a_k\) has the sign of \(a_v\).

More generally, let \(B\) be the unit Gram of \(Q\), \(C=B^{-1}\),
\(f_u=-r\langle q,n_u\rangle>0\), and
\(Z_{uj}=-r\langle e_j,n_u\rangle\), with the same positive scale
\(r\) throughout. Choosing \(a_u=r f_v\) and \(a_v=-r f_u\) gives
\[
     a_k=f_v(CZ_u)_k-f_u(CZ_v)_k .
\]
The sign therefore orders the exterior walls by the score
\((CZ_u)_k/f_u\) at fixed \(k\). The physical closer is the unique
maximum among *all* exterior facets. In an endpoint window it strictly
beats each other observed exterior wall whenever it is present. No
observed winner need be the physical closer if that closer is omitted.
For comparison indicators \(b^k_{uv}=1\) when the first score is strictly
larger, the clauses for transitivity are
\(b^k_{uv}+b^k_{vw}-b^k_{uw}\le1\). Ties can occur away from the
maximum. The same physical pair and the same sub-Gram must determine
every exchange sign. A conditional degree-two moment can encode the
closure implication by localizing \(a_k\ge0\) on the event that
\(u\) closes edge \(k\); the strict sign belongs to the single chamber
before taking a closed relaxation.

The exact control used the kernel of each selected sub-Gram to compute
the exchange signs. They identify the unique closer in all 186 directed
edge incidences of the six-dimensional example and all 328 of the
eight-dimensional example. Among competitors the same comparisons record
140 and 216 ties, respectively. These circuit-order conditions go beyond
the projected edge-capacity inequalities in the registered endpoint SDP.
[Exchange checks and the eighteen-wall example](../../results/compact_edge_gale_order_data_20261225.json)
