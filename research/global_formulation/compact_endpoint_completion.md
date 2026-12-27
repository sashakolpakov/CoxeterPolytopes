# Testing the two-endpoint conditions with an exact moment assignment

Consider a unit occupation of one frame at both marked endpoints in the
[diameter model](compact_diameter_pair.md). Write \(A\) for its unit-normal
Gram matrix, \(h\) for the vector of first height moments,
\(Q\) for the matrix of second moments and
\(e=\operatorname{tr}(A^{-1}Q)\). The old height block gives
\(Q-hh^\top\succeq0\). Suppose \(0<e<1\) and let \(a=1-e\).
The following construction makes an explicit candidate which can be
checked against every original row. Its unrestricted random variables are
only a convenient way to prove positivity of the constructed moment
matrix.

Take independent real random vectors \(F,G\) with mean \(h\) and second
moment \(Q\), and set \(L=A-Q/e\). This is positive semidefinite because
the largest eigenvalue of \(A^{-1/2}QA^{-1/2}\) is at most its trace \(e\).
Take an independent centered random matrix \(W\) with covariance
\[
   \mathbb E[W_{ij}W_{kl}]
       =\frac{a}{n-1}L_{ik}L_{jl}.
\]
Such a covariance exists because \(L\otimes L\succeq0\).
Set \(Z=FG^\top/e+W\). Since
\(\operatorname{tr}(A^{-1}L)=n-1\), direct multiplication gives
\[
  \mathbb E[ZA^{-1}Z^\top]
    = Q/e+aL=Q+aA,\qquad
  \mathbb E[ZA^{-1}G]=h .
\]
Both identities also hold with endpoints exchanged. For \(a\le1/121\),
take an independent \(r\) with values \(0,1/11\), assigning probability
\(121a\) to \(1/11\). Then \(\mathbb E[r^2]=a\) and
\(\mathbb E[r]=11a\). All first and second moments of \((1,r,F,G,Z)\)
are rational when the input moments and \(A\) are rational, even when the
auxiliary realization used to establish positivity has real entries.

This construction satisfies the averaged projection equations and has a
positive semidefinite joint moment matrix. The signed facet inequalities
and discrete height inequalities still require individual checks. The
[completion checker](../../scripts/complete_compact_diameter_pair.py)
substitutes the resulting rational coordinates in the original arrays,
verifies every matrix, and reads the saved point back for a second replay.
The assignment permits mass at \(r=0\), while every individual compact
chamber has positive reciprocal diameter cosine. Feasibility, when it
holds, explains a limitation of this relaxation.
