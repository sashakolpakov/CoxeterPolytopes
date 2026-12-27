# A triangular \(A_2\) face with seven singleton directions

At an \(A_2+A_1^7\) transverse maximum, suppose the two \(A_2\) edges close on the same wall \(W\). Then \(W\) must make a non-right angle with **both** old \(A_2\) walls. This result allows arbitrary Coxeter angles on all the other walls. It does not assume the seven-dimensional section of the \(A_2\) face is Coxeter.

Indeed, let \(b_1,b_2\ge0\) be the two contacts of \(W\) and \(S\) the sum of its squared singleton contacts in the outward wall coordinates of the [two dihedral proofs](compact_transverse_small_dihedral_links.md). The dihedral inverse Gram has diagonal \(4/3\) and off-diagonal \(2/3\). The spatial projection of \(W\) onto this plane cannot vanish at a closure on either dihedral edge. Suppose there is just one positive contact \(b\). Its value is a finite-angle cosine because that wall meets \(W\) at the opposite endpoint on the other dihedral edge. Write \(a=-v\cdot W\). Then
\[
 T=\tfrac43 b^2,\qquad a^2=T+S-1>0,\qquad
 S<1-b^2,\qquad x_E^2=\frac{a^2}{1-S-b^2}
\]
for the larger of the two squared hyperbolic sines.

If \(b=1/2\), then \(2/3<S<3/4\); if \(b=1/\sqrt2\), then \(1/3<S<1/2\). Neither open interval contains a sum of squared Coxeter contacts. For the first interval the only nonzero single values below \(3/4\) are \(1/4,1/2,\cos^2(\pi/5)<2/3\); two or more values give \(1/2\) or at least \(3/4\). If \(b=\sqrt3/2\), the three-wall diagram consisting of the old \(A_2\) pair and \(W\) is affine and compactness excludes it.

If \(b=\cos(\pi/5)\), the only possible sum is \(S=1/4\). Here \(a^2=(2\sqrt5-3)/12\), between \(3/25\) and \(1/8\). The singleton bond on axis \(k\) has entry \(1/2>a\) and closes its edge. To justify ownership, pair \(W\) with any competing closer \(U=dv+u\). All spatial cross terms are nonnegative by inverse positivity, so the singleton entry of \(U\) on \(k\) is at most \(2ad<d\) and cannot close \(k\). Hence \(x_k^2=a^2/(1/4-a^2)>12/13\). The dihedral squared length exceeds \(5/4\), as follows by substituting \(b^2=(3+\sqrt5)/8\).

For a different singleton edge \(j\), let the dihedral contacts of its closer \(U\) be \(h\) and its singleton entries be \(t_i\). If \(h\ne0\), then \(h^\top C h\ge1/3\), where \(C\) is the dihedral inverse Gram, and \(ad\ge b/3\) by acuteness of \(W,U\). Thus \(x_j\ge d/\sqrt{1-h^\top C h}\ge b/(\sqrt6 a)>4/5\). If \(h=0\) and \(W\cdot U<0\), then \(d\ge1/(2a)>4/5\). Otherwise \(d=t_k/(2a)\) with \(t_k\ge1/2\), so \(x_j\ge t_k/(2a\sqrt{1-t_k^2})\ge1/(\sqrt{12}a)>4/5\). The common cost of the seven orthogonal singleton directions and the one dihedral direction now exceeds \(6g(4/5)+g(\sqrt{12/13})+1/5>1\). Here \(g\) is the [orthogonal-edge cost](compact_transverse_orthogonal_edges.md).

If \(b=\cos(\pi/l)\) with \(l\ge7\), then \(1-b^2<1/4\) forces \(S=0\), and \(A=a^2=\tfrac43 b^2-1\) is in \((0,1/3)\). Each singleton closer with no dihedral contact has \(ad\ge1/2\). If it has any such contact, \(ad\ge b/3\) and its retained-diagram correction in \(x_j\) gives \(x_j\ge b/(\sqrt6a)\) as before. Since \(1/2\ge b/\sqrt6\),
\[
 x_j^2\ge\frac{1+A}{8A}\quad(1\le j\le7),\qquad
 x_E^2=\frac{4A}{1-3A}.
\]
The first floor decreases and the second increases with \(A\). For \(A\le3/20\) the singleton contribution alone is at least \(7g(\sqrt{23/24})>1\). For \(3/20\le A\le1/4\), the joint lower bound is \(7g(\sqrt{5/8})+g(\sqrt{12/11})>1\). For \(1/4\le A<1/3\), it is \(7g(1/\sqrt2)+1/3>1\). All integer labels have been covered.

The case of two positive dihedral contacts and the case of different closing walls remain open for unrestricted \(A_2+A_1^7\).

There is a further requirement if the two closing facets are distinct. At least one of the seven singleton closers must attach to the \(A_2\) pair. Indeed, if all seven are orthogonal to the pair, their normals, products and complete singleton edge lengths obey the hypotheses of the [seven-axis local proof](compact_transverse_small_dihedral_links.md). Therefore \(E_7>4/5\), without passing to an intrinsic Coxeter face. On the \(A_2\) plane the [two-direction projection construction](compact_projection.md#releasing-two-directions) supplies a genuine chamber point with squared Klein displacement at least \(2K/(1+K)=2/3\), since \(K=1/2\). Its squared distance sine is at least two. The [single-vector theorem](compact_tube_two_centres.md#a-single-tangent-vector-for-all-comparisons-at-a-coxeter-vertex) now requires the squared norm of the projection of its common vector onto this plane to be at least \(g(\sqrt2)=2-\sqrt3\), while the singleton directions require at least \(E_7\) on its orthogonal complement. These sum to more than one.
