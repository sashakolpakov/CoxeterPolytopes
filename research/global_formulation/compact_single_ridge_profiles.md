# The complete first-wall domain with one large finite released bond

Fix a selected diameter endpoint \(p\), its remote endpoint with Klein coordinate \(x\), and an entering wall \(w=h p+v\) closing edge \(i\). Suppose its contact with the released old wall \(n_i\) has finite order \(m\ge M\). Write \(\beta_j=-w\cdot n_j\), \(\gamma=\beta_i\), \(h^2=\beta^TC\beta-1\), where \(C=G^{-1}\). The nearest point to \(p\) on the ridge of \(w,n_i\) belongs to the chamber and has tangent direction
\[
 e=(v+\gamma n_i)/\sqrt{h^2+1-\gamma^2}.
\]
Its distance \(d\) satisfies \(\sinh d=h/\sin(\pi/m)\), and \(x\cdot e\ge\tanh(d/2)\) by diametrality. In particular \(\|x-e\|^2\le2\pi/(Mh)\). [Projection proof and known compact control](compact_e8_bounded_star.md)

For each possible owner in the complete original profile catalogue, the [checker](compact_single_ridge_profiles.cpp) narrows \(\gamma\) to the interval from \(1-(22/(7M))^2/2\) to 1. The original intervals for its retained contacts remain in use. The direct heights of \(e\) are \((\beta_j-\gamma G_{ij})/\sqrt{h^2+1-\gamma^2}\), with exact zero at \(i\). Linear transformation gives its nine unit-dual projections. Each of the 18 unit-vector projections of \(x\) differs from its counterpart for \(e\) by at most the computed norm bound. A box without a positive lower enclosure on \(h\) is retained as unresolved. The worker checks that the proposed owner itself and a compatible set of all other first-edge owners obey the same intervals. It allows any number of other chamber facets. A surviving case has passed a necessary profile test and need not possess an actual compact extension.
