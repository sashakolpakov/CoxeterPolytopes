# A component test for all flag vertices

Consider a flag chamber of dimension \(9\le n\le12\) with
labels two or three at all meeting wall pairs. Thus all finite
components are of type \(A,D,E\). This is the scope needed in
dimensions 11 and 12 after [descent](README.md#why-only-two-unrestricted-dimensions-remain).
In dimensions 9 and 10 it is only a restricted test.

For every vertex and every pair of released nodes \(i,j\), let
\(e\) indicate a bond, \(c\) count the components of the full
vertex diagram and \(d=\mathbf1_{c>1\ \text{or}\ e=1}\).
At a parameter \(0\le t\le1\) use
\[
               h=(1+t e+(1-t)d/2)/5 .
\]
Indeed every polygon has \(\sum h\ge1\). Flagness rules out
triangles, the [alternation test](compact_alternating.md) gives
\(\sum e\ge1,\ \sum d\ge2\) on a quadrilateral, and each
larger polygon has at least five corners.

Use the [angular inequality](compact_angular_dual.md) with
weight one and an arbitrary positive rational tangent parameter
at each corner. The sum over all corners of
\[
                   (a-\pi h) Z^2-b D                         \tag{1}
\]
is nonpositive. Here \(a,b\) refer to that tangent. We give a
sufficient test for strict positivity when the terms are
grouped by vertex. Its only matrix sizes are the ranks of the
irreducible spherical components.

## What one component contributes

Write \(C_T\) for its inverse Gram, \(f_T\) for its wall heights,
\(e_T=f_T^\top C_T f_T\), \(v_i=(C_T)_{i,*}/\sqrt{(C_T)_{ii}}\)
and \(N_T=\sum_{i\in T}v_i^\top v_i\).
For a component \(T\) itself compute \(A_T,B_T\) by summing
(1) on its internal pairs, with the enclosed coefficients in
the angular calculation. In an ambient vertex with height
\(H\) this contributes at least
\[
               A_T(H^2-e_T)+f_T^\top B_T f_T .
\]
This is because \(H^2-e_T=\delta+\sum_{U\ne T}e_U\) takes
the place of the constant term. At rank \(n\) use \(d=e\).
At every smaller rank the diagram at the vertex is
disconnected and \(d=1\). Occurrences are distinguished in all
sums even if their component types agree.

For a pair from different components, \(Z^2=H^2-X_i^2-X_j^2\)
and \(D=Z^2+2X_iX_j\). Use a single parameter \(u>0\)
for these pairs. With \(\beta\) an upper bound on \(b(u)\)
and \(\alpha\) a lower bound on \(a(u)-\pi h-\beta\),
(1) is at least
\[
       \alpha H^2-(\alpha+\beta)(X_i^2+X_j^2).
\]
Indeed \(Z^2\ge0\), \(X_iX_j\ge0\), and
\(2X_iX_j\le X_i^2+X_j^2\).

## The rank recurrence

Let \(M_0=0\) and
\[
 M_m=\min_{T:\ 1\le r=|T|\le m,\ r<n}
    \left(M_{m-r}+A_T-\alpha\binom r2\right).
\]
This is the minimum for all ways of spending total rank \(m\),
by removing any one occurrence. In particular all multiplicities
are allowed. For each component \(T\) of rank \(r\) set
\[
 L_T=\alpha\left(\binom n2-\binom r2\right)+M_{n-r},
 \qquad K_T=B_T+L_T C_T-(n-r)(\alpha+\beta)N_T .
\]
For a vertex containing \(T\), the sum of the constants of all
other components plus \(\alpha\) times the number of cross pairs
is at least \(L_T\). Thus the coefficient of \(\delta\) in the
combined lower bound is at least \(A_T+L_T\), and the coefficient
matrix of \(f_T\) is at least \(K_T\) in positive semidefinite
order before the final entrywise rounding. Both conclusions hold
also for a connected vertex where \(r=n\) and \(L_T=0\).

It suffices to have \(A_T+L_T>0\) and \(K_T\) positive
semidefinite or entrywise nonnegative for **every** \(T\).
Rounding the final coefficients down entrywise is allowed
because the heights are positive. A check of individual types
without all these conditions cannot prove the exclusion.
The calculation is a prescribed dual test of the angular
inequality, with exact rational pivots. It does not call an
optimizer. Trial tangents can only affect success of this test.
