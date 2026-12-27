# One line for every point of six continuous normal fibres

The [129-point test](../../results/compact_three_face_corner_line_20261226.json) found two distinct rational points \(p,q\) on the ideal sphere. They determine a complete line \(\ell\) in the Klein model. Consider the tube about \(\ell\) through the original \(D_6+3A_1\) vertex \(v\). At a Klein point \(x\) its closed-tube inequality is
\[
  (p+q)\cdot x-\|x\|^2-(p\cdot x)(q\cdot x)\ \ge 0.
\]
The tube is convex in the hyperbolic and Klein models. The [checker](../../scripts/verify_compact_three_face_continuum_line.py) tests two lines, the saved line and a rational perturbation crossing the interior of the thirteen-wall chamber.

Let \(F\) be its [compact three-face](compact_positive_singleton_face_line.md) and \(Y_k\) its ten vertices on the unit future hyperboloid. Write \(\Pi\) for the Lorentz-orthogonal projection onto the spacelike complement of the two-plane spanned by \((1,p),(1,q)\). The Euclidean norm of \(\Pi Y\) is \(\sinh d(Y,\ell)\). Set \(R=\|\Pi v\|\).

Fix a unit tangent \(d_j\) orthogonal to the span of \(F\), with displacement parameter \(f_j=\tanh L_j\) supplied by the [uniform D6 wall bound](compact_thirteen_wall_d6_fibres.md). For any \(Y\in F\), normalized on the hyperboloid, there are \(\lambda_k\ge0\) with \(Y=\sum_k\lambda_kY_k\). Indeed this follows by rescaling a Klein convex combination. Moreover
\[
  1=-Y\cdot Y \ \ge\ \Big(\sum_k\lambda_k\Big)^2
\]
since \(-Y_i\cdot Y_k\ge1\). The displaced vector at \(Y\) has projection
\[
 \Pi(\cosh L_j\,Y+\sinh L_j\,d_j)
  =\sum_k\lambda_k\Pi(\cosh L_j\,Y_k+\sinh L_j\,d_j)
    +(1-\sum_k\lambda_k)\Pi(\sinh L_j\,d_j).
\]
This is a Euclidean convex combination. Thus the entire displaced copy of \(F\) lies in the tube if its ten shifted corners and the last auxiliary vector have projection norms at most \(R\). The auxiliary vector is used solely in the projection space. Direct projection gives
\[
 (1-p\cdot q)\big(R^2-\|\Pi(\sinh L_j\,d_j)\|^2\big)
 =1+p\cdot q-\frac{f_j^2}{1-f_j^2}
        \big(1-p\cdot q+2(p\cdot d_j)(q\cdot d_j)\big).
\]
Here \(p\cdot d_j,q\cdot d_j\) are ordinary Euclidean spatial dot products. The checker bounds this expression from below for all six directions.

The central height estimate also supplies all points \(z+(1-t\cdot z)c_jd_j\), with \(z\in F\) in the Klein chart. This map is affine in \(z\), so checking the ten image corners suffices. The six exact central estimates are \(c_0=\sqrt{\sqrt2-1}\), \(c_j=\sqrt{2-\sqrt2}\) for \(j>0\). At the polar face \(1-t\cdot z=0\). The checker uses the actual algebraic face vertices and ray directions, and the six fixed rational lower bounds \(f_j\) of the wall calculation. It also checks the sixty individually improved [corner endpoints](compact_three_face_corner_collars.md) at their exact face coordinates. Convexity includes all intermediate displacements and the convex hull of the verified sets. The original vertex is on the tube boundary.

For \(0<b<1\) a Klein point on the saved line has coordinates \((1-b)p+bq\). At \(b=1/2,2/3\) both points satisfy the thirteen wall inequalities. The fourth and fifth \(D_6\) spatial coordinates coincide along this line, putting it in one old wall. To obtain strictly interior finite points, rotate those two coordinates of \(q\) by the rational cosine and sine \((1-r^2)/(1+r^2),2r/(1+r^2)\) with \(r=1/10000\), increasing the fourth coordinate. Recheck the full tube proof and both finite chord points. All thirteen wall inequalities are then strict at these two points. The ideal pair specifies each line; the two indicated finite points demonstrate incidence with the given chamber. The tube conditions concern this three-face, its six transported displacement bounds and its individual corner bounds. A diameter of a compact completion and the remaining chamber vertices require additional data.
