# Bounded lengths on all first edges at both diameter endpoints

Choose the diameter endpoints of the fixed-nine model. Its endpoint reduction allows \(D_9\) and \(E_8+A_1\). Every edge of length \(L\) incident to either endpoint satisfies \(\sinh L<16384\). This bound is uniform in the facet count and in all finite or dotted Coxeter labels.

For \(D_9\), write \(d_k\) for its nine inward unit edge tangents (zero-based from the long tip) and \(x\) for the Klein coordinate of the opposite endpoint. The [directional test](compact_diameter_axis_neighborhood.md) at \(\eta=1/64\) excludes the entire closed \(\eta\)-neighborhood of \(d_k\) for \(k=0,1,2,3,6,7,8\). For the fourth node it begins with 4,170 first-wall profiles, retains 469 on localization and exhausts those profiles by simultaneous comparisons on the other eight edges. The same test retains compatible tuples for indices 4 and 5. [Original counts and both compact eight-dimensional controls](../../results/compact_d9_all_axis_neighborhoods_20261226.json)

The [compulsory two-face](compact_d9_compulsory_face_probe.md) handles the two remaining directions. In its orthonormal Klein chart the point \((t,(1-t^2)/t)\) belongs to the chamber, where \(1/2<t^2\le79/128\). The farthest-point inequality \(x\cdot y\ge 1-\sqrt{1-\|y\|^2}\) and the first wall's inequality \(x_2\le x_1\) imply
\[
 x\cdot d_0=x_1\ge \sqrt B-\sqrt{(1-B)(2B-1)},\qquad B=t^2 .
\]
This expression decreases on the stated interval. Indeed \(B(3-4B)^2\ge(3-4\cdot79/128)^2/2>(2\cdot79/128-1)/2\ge(1-B)(2B-1)\). Its value at \(79/128\) exceeds \(12/25\), as checked in the [two-face calculation](../../results/compact_d9_long_opening_escape_20261226.json). But \(d_0\cdot d_4=1/\sqrt5\) and \(d_0\cdot d_5=1/\sqrt6\), both less than \(12/25-1/64\). Hence \(\|x-d_k\|>1/64\) on these two directions also.

For each edge, \(\tanh(L/2)\le x\cdot d_k<1-1/(2\cdot64^2)\). The double-angle formula gives \(\sinh L<4\cdot64^2=16384\). For \(E_8+A_1\) the [two-ray argument](compact_e8_bounded_star.md) gives the stronger bounds 5408 on the eight component edges and 10 on the singleton. Thus all nine entering walls at each of the two endpoints have bounded Lorentz height \(-p\cdot w\le\sinh L\), and bounded spatial norm \(\sqrt{1+(-p\cdot w)^2}\). The [released-order bound](compact_sixteen_thousand_order.md) independently limits the number of arbitrarily large finite old-to-new contact orders. These estimates concern the two endpoint neighborhoods. Other vertices of a putative chamber still require a compactness argument.
