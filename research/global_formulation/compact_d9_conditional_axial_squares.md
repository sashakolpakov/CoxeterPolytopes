# Conditional axial squares on the shared-wall event

The original diameter pair provides a matrix \(H=\int f f^T\) of unnormalized \(D_9\) directional height moments. In the tested assignment the \(D_9\) mass is one and the full shared second/third wall mass \(m\) is on label four. Write \(h_1,h_0\) for the original integrals of \(f\) on this event and its complement. Only these observed masses and means enter here. The calculation allows every representing measure for \(H\). [Endpoint occupations](compact_shared_wall_laws.md)

For each rational test direction \(v\), the certified ball-dual estimates in the axial support check give a lower and upper bound for \(v^T f\) on each of the two parts. The base constraints hold on both, while the shared label also obeys its actual prism containment constraints. Test wall heights, unit-dual axes up to scale, Euclidean tangent coordinates, the compulsory prism supports, the nine principal directions of the pooled within-part covariance, the difference of the observed conditional means, and the discriminant direction obtained by applying the inverse total covariance to that difference. All numerical directions are replaced by rational vectors before certification. [Linear support bounds and atom pricing](compact_d9_axial_atom_support.md)

For two such directional variables \(X,Y\) with interval bounds \([a,b],[c,d]\), and unnormalized means \(v,w\) on a part of mass \(m\), the four products of the interval-end differences yield
\[
 \max(aw+cv-acm,bw+dv-bdm)\le \int XY\le\min(aw+dv-adm,bw+cv-bcm).
\]
For \(X=Y\), the lower bound is at least \(v^2/m\). The integrals on both parts sum to the observed mixed moment. Thus its value must lie between the sums of the two lower and the two upper bounds. Subtracting the complementary bounds from the total gives further bounds on each shared moment.

The fixed value of \(r\) at the observed point requires \(\operatorname{tr}(C H_1)=m(1-r^2)\). The checker bounds this trace twice. One expansion uses the direct heights and \(C\). The other writes \(C=\tfrac12\sum_i w_iw_i^T\), where \((w_i)_j=C_{0j}-2\mathbf 1_{j<i}\) for \(0\le i,j<9\). The checker verifies this matrix identity. A negative product slack or incompatible trace would separate the original moments even if all 52 atoms were discarded and replaced by new ones.
