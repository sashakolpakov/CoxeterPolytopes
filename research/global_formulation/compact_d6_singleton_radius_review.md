# Independent review of the strict transverse bound 589

I checked the [refined geometric proof](compact_d6_singleton_radius.md), [replay worker](../../scripts/check_compact_d6_singleton_radius.py) and [recorded result](../../results/compact_d6_singleton_radius_20261226.json) against the [reviewed common-vector argument](compact_close_line_energy_review.md). Their respective SHA-256 digests are

~~~
68c88ac12f62cbd3f46962af793616eeb2660b65d53a297b2e37623b16335fcb
2e98e0299ee76d8b2293935485a0628e7b76ad601f7cfb3da19e430c897e2340
c1f869e2389798bc20963225825a0e3ae11ba02dd5accd3827c272e8d520df3b
~~~

If the native \(D_6\) cost \(K\) lies below one, the positivity of the inverse Gram and its diagonal \(2,3,3,4,6,8\) force just one simple contact. Its cost is \(1/2\) or \(3/4\). The three remaining old walls are isolated, hence their squared cost \(Q\) is a sum of three nonnegative squares from the Coxeter spectrum. After \(1/4\), the minimum strictly higher value is \(1/2\); after \(1/2\), it is \((3+\sqrt5)/8\). A larger or dotted bond can only increase these floors. Since \(h^2=K+Q-1>0\), this proves \(h^2/4\ge(\sqrt5-1)/32\) or \(h^2/4\ge1/16\), respectively. Both exceed the new foot error \(1/589\).

The geometric noncoincidence and native \(K=1\) arguments require no further change. The worker recomputes the native catalogue with the adjusted upper error in both relevant rejection tests; the old fixed module threshold enters neither the catalogue initializer nor the other inherited prunes. It checks the true-foot inequalities at \(589/590\). The recorded 43 native wall candidates and 64 compatibility visits give \(e_{D_6}\ge5773501/10^7\).

The refined singleton budget \(4243489/10^7\) preserves the individual bound \(e_i<.157\) by subtracting the lower pair cost \(2-\sqrt3\). Consequently the original exclusions on pairs of total energy below .314 carry through. The worker checks the clipped-corner inequality and Jensen's strict cyclic inequality at the new budget. The shared-wall and native-energy argument for singletons still has \(h^2/4\ge .105^2/4>1/589\). Thus the triple requires strictly more than \(4243489/10^7\).

At a transverse radius with \(\sinh^2R\ge589\), the one virtual vector has squared norm at most \(590/589\). Its two orthogonal projections would exceed this by at least
\[
 \frac{5773501+4243489}{10^7}-\frac{590}{589}
 =\frac{711}{589000000}>0 .
\]
This recovers the strict upper bound on \(\sinh^2R\) for this link at a transverse maximum whose perpendicular foot belongs to the chamber. It holds for arbitrary numberings and endpoint orientations. I found no gap in the refinement.
