# Exact finite contacts in the two-length moment tables

The existing dimension-nine tables cover all triples consisting of a full-rank \(B_9\) or \(D_9\) link, two prefix positions \(i,j=i+2\), and a terminal-wall state. Both indices start at zero. There are seven pairs in \(B_9\) and five in \(D_9\). This calculation uses each of their five finite, pure/pure states. The tilted states and the grouped tail retain their original constraints. The source of the partition and the geometric normalization is the [joint-angle lift](compact_joint_angles.md#the-conditional-gram-matrices).

At one occurrence, write the two actual opposite-wall normals as \(h_i c_i=t_i p-U_i\), \(h_j c_j=t_j p-U_j\). Here \(p^2=-1,\ p\cdot U_i=p\cdot U_j=0,\ t_i=\tanh L_i,\ h_i=\operatorname{sech}L_i\). The unit dual prefix vectors have inner product \(K=\sqrt q\) for \(q=(i+1)/(j+1)\). Indeed the first \(i+1\) and first \(j+1\) coordinates of their respective unnormalized vectors are ones and the remaining coordinates vanish. Taking the Lorentz product and using \(c_i\cdot c_j=-\gamma\) gives
\[
    X=K+\gamma Z,\qquad X=t_i t_j,\quad Z=h_i h_j,\quad
    \gamma=\cos(\pi/m).
\]
All identities below integrate separately over the angular class, with its original mass. They therefore include classes of mass zero. The [original compiler](compact_joint_angles.py) encloses \(K\) between rational constants and computes lower and upper angular localizers with those constants. The strict gap between the rational endpoints and \(K\) is checked for all twelve pairs. Exact point prices can distinguish a genuine strengthening even if there are other sources of equalities.

## Rational affine rows

Write \(M_{ab}\) for the original conditional moments in the ordered single-edge basis \(1,t,h,t^2,th\) at either end. Thus the integrals of \(1,X,Z,X^2,XZ,Z^2\) are respectively
\[
 M_{00},\ M_{11},\ M_{22},\ M_{33},\ M_{44},
 \ M_{00}-M_{30}-M_{03}+M_{33}.
\]
The last expression uses \(h^2=1-t^2\) twice.

* For \(m=2,3\), integrate \(X^2-2\gamma XZ+\gamma^2 Z^2-q=0\). The squared coefficient \(q\) is exact even when \(K\) is irrational. This gives 24 rows.
* For \(m=4,6\), put \(g=\gamma^2=1/2,3/4\) respectively. If \(qg\) is a rational square, integrate \(X^2-q-2\sqrt{qg}\,Z-gZ^2=0\). For \(m=4\) the eligible start is \(i=1\) in both diagrams. For \(m=6\) the eligible starts are \(i=0\) in both diagrams and \(i=5\) in \(B_9\). This gives five further rows.

Each row is linear in the moments. In particular, \(M_{33}\) is the integral of a square, and its value need not equal \(M_{11}^2\). For each row the checker records whether it already occurs up to scalar in the original equations and whether substituting the verified prepared coordinates makes it identically zero. A nonzero value on an exactly feasible previous point proves the row is new for that model.

## Both signs of the same radical

For each of the 29 classes above take \(w\) to be any product of \(1,t_i,h_i\) with \(1,t_j,h_j\). Each of these nine functions is nonnegative. All of \(\int w,\int wX,\int wZ\) are original table entries or linear combinations of them. Write \(U=\int w(X-\gamma Z),V=\int w\) for labels 2 and 3. In the remaining eligible classes take \(U=\int wX,\ V=\int w(1+(\sqrt{qg}/q)Z)\). The geometric identity gives \(U=\sqrt q\,V,\ V\ge0\).

Two rational symmetric pencils recover this equality exactly over the reals:
\[
  \begin{pmatrix}qV&U\\U&V\end{pmatrix}\succeq0,\qquad
  \begin{pmatrix}U&qV\\qV&qU\end{pmatrix}\succeq0.
\]
Their determinants are \(qV^2-U^2\) and \(-q(qV^2-U^2)\). Their diagonal signs select the positive square root, including the origin. For irrational \(\sqrt q\), a rational point satisfying both pencils necessarily has \(U=V=0\). With positive class mass, the unit test \(w=1\) therefore requires algebraic data in at least one of the original coordinates if the old coordinates were all to be rational. A rejection due only to that arithmetic fact says nothing about real infeasibility.

The construction extends to each of the remaining finite contacts. For \(m=4,6\), take \(A=\sqrt q\int w,\ B=\sqrt g\int wZ\), with each equality imposed by its own pair of rational pencils. Then impose \(\int wX=A+B\). For \(m=5\) take \(A=\sqrt q\int w,\ B=\sqrt5\int wZ\) and impose \(\int wX=A+(\int wZ+B)/4\). These two additional nonnegative coordinates per test suffice even if the two radicals lie in distinct quadratic fields. Their values are uniquely fixed for any real original moments with \(\int w,\int wZ\ge0\). This is an explicit real lift and does not assert rational recovery.

## Exact prices and outer supporting rows

The [pricing worker](../../scripts/check_compact_pure_angle_exact.py) takes a source-bound exact original point. For all 60 finite angular classes and all nine weights, it computes the sign of \(\int wX-\sqrt q\int w-\gamma\int wZ\) by rational arithmetic, comparing signs before squaring. For any nonzero residual, it also generates an original-coordinate rational halfspace with strictly negative price. It brackets the algebraic coefficients at successively finer dyadic precision. For an upper contact bound it increases both coefficients, and for a lower bound it decreases both. These directions are valid because the actual integrals of \(w\) and \(wZ\) are nonnegative. Signed rational pseudo-moments also admit a separating row when their residual differs from zero, since the two coefficients converge to their exact values. Passing the tests checks the specified contact identities only.
