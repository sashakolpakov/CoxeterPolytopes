# Which walls of one diameter frame can close an edge of the other?

Fix the two finite diameter vertices and the original wall normals of the
[joint compact model](compact_diameter_pair.md). Write \(Q\) for the nine
walls at the remote vertex, \(P\) for the nine walls at the other vertex.
Coincident walls carry one physical label. Suppose \(w\in P\setminus Q\).
Define \(\mathcal B(w)\) to consist of the inclusion-minimal \(T\subseteq Q\)
such that \(T\cup\{w\}\) has empty intersection in the chamber.
This is a nonempty antichain because \(Q\) meets only at its vertex.
Every proper subset of \(T\cup\{w\}\) is spherical. Compactness excludes
parabolic subdiagrams. The minimal indefinite diagram on these walls is
Lannér, so \(1\le |T|\le4\). These are statements about original facets.
The 255 possible nonempty supports of size at most four in a nine-frame
cover all possibilities, regardless of the total number of facets.

For any \(I\subseteq Q\), \(I\cup\{w\}\) is spherical exactly when it
contains none of these obstructions. Positive definiteness is equivalent
to intersection for the original walls of an acute compact chamber
(project an interior point using the nonnegative inverse Gram matrix).
In particular \(w\) closes the edge releasing \(k\) exactly when every
\(T\in\mathcal B(w)\) contains \(k\). Its entire set of closed directions
is therefore \(\bigcap_{T\in\mathcal B(w)}T\), including when this
intersection is empty. Each physical edge has exactly one closing exterior
wall. The same subset \(T\) controls every link containing it. In a Boolean
test, positive definiteness at one link cannot be selected independently of
whether that same collection of walls obstructs another link.

This uses the missing-face condition of [McLeod, §3](https://arxiv.org/abs/2608.02894)
and the [existing omission-graph argument](compact_angular_gale_stars.md).
An affirmative Gale test on a partial set of walls alone would be
insufficient. The spherical test here uses actual original normals and
their inequalities against all remaining chamber walls.

## Inequalities on the existing diameter moments

Use \(B=\operatorname{Gram}(Q)\), \(C=B^{-1}\),
\(r=\operatorname{sech}\Delta\), \(Z_{ij}=-r\langle n_i,e_j\rangle\) in
the parent ordering. For every \(k\in Q\) put \(I=Q\setminus\{k\}\) and set
\[
 D_{ik}=r^2-Z_{iI}B_I^{-1}Z_{iI}^{\mathsf T}.
\]
For \(n_i\notin Q\), positivity of \(D_{ik}\) is precisely the Schur
test for the spherical vertex across edge \(k\). For a shared wall
\(n_i=e_j\) the value is zero if \(j\ne k\), and \(r^2/C_{kk}\) if \(j=k\).
Every \(D_{ik}\le r^2\). Thus the following two families hold for all
subsets \(L\subseteq P\), \(J\subseteq Q\):
\[
 \sum_{i\in L}D_{ik}\le (1+1/C_{kk})r^2,\qquad
 \sum_{k\in J}D_{ik}\le4r^2 .
\]
For the first inequality the two possible positive contributors are the
shared \(e_k\) and the genuine opposite. For the second, an exterior wall
can close at most four directions and a shared wall contributes at most
one term, of size at most \(r^2\). At a \(D_9\) long tip or an
\(E_8+A_1\) singleton the old facet and its known opposite are disjoint,
so a single proximal vertex cannot contain both. This improves the first
right-hand side to \(r^2\). Both endpoint orientations and all four
ordered type pairs are covered.

### The simply laced frame gives \(7/4\) in place of four

Take any \(T\in\mathcal B(w)\), \(s=|T|\), and set
\(\beta_j=-\langle w,e_j\rangle\). For \(k\in T\), the Schur pivot
\(u_k=1-\beta_{T-k}^{\mathsf T}B_{T-k}^{-1}\beta_{T-k}\) is positive,
since \(T-k\) together with \(w\) is spherical. Projection onto a
larger Euclidean span only increases squared projection, so
\(D_{ik}/r^2\le u_k\). Every positive \(D_{ik}\) occurs at a member
of \(T\). Thus it suffices to bound \(\sum_{k\in T}u_k\).

If \(s=1\) the bound is one. In all other cases a compact Lannér
diagram cannot have only simple bonds: a connected indefinite
simply laced diagram contains an induced affine subdiagram. See the
[affine-subdiagram argument](compact_walls/joint_returns.md#testing-the-contact-with-an-exterior-wall).
The old frame is simply laced, so at least one contact to \(w\) has
\(\beta_j^2\ge1/2\). With two or more positive contacts,
\(\sum\beta_j^2\ge3/4\). All inverse Gram entries are nonnegative
and the inverse diagonals are at least one. Hence
\(\sum u_k\le s-(s-1)\sum\beta_j^2\le7/4\) for \(s\le4\).

With a single contact at \(j\), \(T\) is connected by the
minimality of the indefinite diagram. For \(s=2\) the bound
\(2-\beta_j^2\le3/2\) suffices. For \(3\le s\le4\), \(T\) is
\(A_3,A_4\), or \(D_4\). Attaching a sole four-bond to the tip of
a path gives a finite \(B\)-diagram. At an interior point of a path
or the hub of \(D_4\), the four-bond and the first two simple
neighbors give an affine fork. At a \(D_4\) leaf the affine fork
continues to its hub and both other leaves. These are impossible
for a Lannér diagram. Thus \(\beta_j^2\ge\cos^2(\pi/5)>13/20\).
The \(s=3\) sum is at most \(3-2(13/20)<7/4\).
For \(s=4\) pick a neighbor of \(j\). Among the three deletions
different from \(j\), at least two retain this neighbor, so the
corresponding inverse diagonal at \(j\) is at least \(4/3\)
by the two-wall \(A_2\) Schur complement. The remaining diagonal
is at least one. Hence the sum does not exceed
\(4-(11/3)(13/20)<7/4\). This proves the stronger wall capacity
for either endpoint type.

All displayed quantities are linear in the existing degree-two moments.
The inequalities can be screened together at a proposed moment point:
for each fixed row or column sum select the indices with positive
**evaluated** Schur values. This returns its largest subset sum. It
implements every projected subset inequality without assuming that this
maximizing subset was selected at the original geometric observation.
The extended SDP uses 486 variables \(t_{ik}\), each at least zero and
at least \(\mathbb E[D_{ik}]\), with the corresponding row and column
sum bounds. On an actual chamber take \(t_{ik}=\mathbb E[(D_{ik})_+]\)
with the parent orientation measure. To test or extend a given parent
moment assignment use \(t_{ik}=\max(0,\mathbb E[D_{ik}])\). This
coordinatewise minimum is feasible precisely when every subset bound holds.
The complete shared Boolean labelling, its consistency with the chamber's
Gale diagram, and simultaneous Gram realization impose further conditions
beyond these projected inequalities.
