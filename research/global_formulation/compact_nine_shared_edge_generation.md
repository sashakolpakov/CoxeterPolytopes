# Fitting one mirror to two exposed edges

The input is the [83-mirror pool](compact_finite_pool_cycle.md). A nine-wall frame is a finite vertex if its actual unit-scaled Gram matrix is positive definite and the walls lie in a compatible chamber with strict interior. For an eight-wall subset of such a vertex, the absence of a second even *possible* finite frame in the full pool certifies an open edge in that chamber. A possible frame for the initial screen is any nine-clique in the overestimate of finite Coxeter contacts with determinant not strictly negative. This screen can retain extra frames. Its use here certifies absence when the conservative list has only the original endpoint.

Choose two certified open edges \(T,U\) sharing seven walls, with different finite endpoints and a common compatible parent. Their union \(S\) has nine elements. Discard singular unions. Use row matrix \(N\) of their realized normals, metric \(g\), and \(Q=NgN^t\). For a column \(h\) specifying the nine new products the forced component of the new normal is
\[
 v=h^tQ^{-1}N .
\]
With the archived squared length two, the candidates are
\[
 n=v\pm u\sqrt{\frac{2-\langle v,v\rangle}{\langle u,u\rangle}},
 \qquad u=e-egN^tQ^{-1}N,
\]
where \(e\) is a coordinate vector with nonzero orthogonal projection. The defining equations impose the prescribed contacts exactly. On the seven shared walls the worker imposes right angles. On the two other walls it tests orders \(2,3,4\) independently. The two strict Schur inequalities \(2-h_T^tG_T^{-1}h_T>0\) and \(2-h_U^tG_U^{-1}h_U>0\) give actual distinct new finite endpoints: the nine rows of \(S\) are independent and an accepted normal has nonzero perpendicular component. Strict inequalities against the remaining walls of both old endpoints and a common timelike interior point ensure that both old endpoints are retained in the joint configuration. The complete set of old walls retained as a chamber may be larger.

Proposed normals are added as alternatives. A repeated peeling test and the full binary boundary kernel on the residual frames check the enlarged pool. Every genuine compact choice requires a nonzero mod-two cycle of finite frames; an empty kernel rules out all choices from these particular walls, even if some of the upper-bound frames are geometrically spurious. A relaxation cycle requires its full Gram and compatibility checks before it could certify existence.
[Joint normal construction and boundary computation](../../scripts/search_compact_nine_shared_edge_cycle.py)
