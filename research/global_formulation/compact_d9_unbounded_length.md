# Where a first edge of unbounded length could occur in the \(D_9\) family

Number the old normals from zero at the long tip. At a selected \(D_9\) diameter endpoint the lower bound on \(d_0\cdot x\) from the [compulsory two-face](compact_d9_compulsory_face_probe.md) is

\[
 H(B)=\sqrt B-\sqrt{(1-B)(2B-1)} .
\]

Here \(B=79/128\) on every branch, \(B=439/800\) on a finite second opening, and \(B=1-(98/100)^2/2\) on a finite fork attachment. These give \(H(B)>.48,.53,.58\), respectively. An unbounded sequence of lengths on axis \(i\) forces \(x\to d_i\), by \(\|x-d_i\|^2\le2(1-\tanh(L_i/2))\). The old first wall is pure and its length bounded. The second axis has old normalized height \(f_1\le.42\), whereas at \(d_1\) this height is \(1/2\). On the stem \(d_0\cdot d_i=1/\sqrt{i+1}\), and the fork leaves each give \(1/3\). Consequently only axes 2 and 3 can have unbounded lengths. On a finite second opening only axis 2 remains, and the finite fork attachment excludes it also. A long-tip second wall which also closes axis 2 has its length fixed at either of the two [shared atom](compact_d9_shared_opening_atoms.md) values.

The scope left for unbounded length is therefore a dotted second opening with axis 2 or 3, or a finite second opening attaching at the retained long tip with a separate closer on axis 2. At a retained old contact of order at least six, its isolated dihedral factor at the new vertex requires the old receiving node to be a leaf whose unique old neighbor has been released. This excludes a high bond to the old long tip by perpendicularity of the second opening there. At a fork leaf it requires release of the hub 6. There \(d_0\cdot d_6=1/\sqrt7<.38\), so even the weaker first probe \(d_0\cdot x>.41\) gives \(\|x-d_6\|>.03\), \(\sinh L_6<4445\). Since an external wall height exceeds \(1/3\), projection to the ridge in the [two-type tail proof](compact_e8_bounded_star.md) bounds that retained order by 42000. This gives a finite retained-contact catalogue for every \(D_9\) closing wall.

If any released order at a \(D_9\) axis \(j\) is at least \(100000\), each old neighbor \(l\) of \(j\) satisfies \(-x\cdot n_l>.04\). Indeed, in the two-type tail proof the ridge direction differs from \(x\) by at most \(1/70\), and its height on \(n_l\) is at least \(.99/(2\sqrt{57})\). This bounds all lengths on axes other than \(l\), since \(d_k\cdot n_l=0\) for \(k\ne l\). A node \(j\) with at least two neighbors bounds all axes this way. The long tip has a dotted opening, and a fork leaf need only supplement this argument by the hub bound just proved. Thus all first lengths have \(\sinh L_k<4445\) whenever a released finite order is this high. When all finite orders are bounded, at most one length can diverge at once: otherwise the same vector \(x\) approaches two distinct, fixed old unit dual rays.

## A finite test for the long-tip, separate-closer branch

The finite second wall \(w\) has old contacts \(\gamma=\cos(\pi/m)\) at node 1 and \(1/2\) at node 2. Orders four and five give the shared closer. Order six gives an affine triple with old nodes 0 and 1. For \(m\ge7\), put \(h^2=4\gamma^2+4\gamma+1/2\) and \(A_2=(4\gamma+3)/\sqrt6\). The closest point of the ridge of \(n_1,w\) to \(p\) is compulsory. In the potential long-edge direction \(x=d_2\) its diameter inequality requires

\[
A_2\ \ge\ \frac{h\sqrt{h^2+1-\gamma^2}}{\sqrt{h^2+1-\gamma^2}+\sin(\pi/m)}
\ \ge\ h-\sin(\pi/m).
\]

For \(m\ge64\), \(\sin(\pi/m)<1/20\), \(\gamma>799/800\), \(h>291/100\); thus \(h-\sin(\pi/m)>2.86>7/\sqrt6\). The violation is uniform on the entire tail. This reduces the remaining finite long-tip case to the 57 explicit orders from 7 through 63. For each such order the old nine walls and the first two entering walls have fixed Gram and heights.

For any elliptic subset \(S\) of these eleven normals and any omitted normal \(n_j\), put \(b=-G_{Sj}\), \(c=G_S^{-1}b\), \(Q=n_j+\sum c_a n_a\) and \(z=b^Tc-1\). If \(z>0\), this is a future timelike vector in the chamber cone. Acuteness and \(c\ge0\) check every wall, including any further facets. The normalized \(Q/\sqrt z\) must have height at most one at the limiting ideal vector \(k=p+d_2\). Thus \((-k\cdot Q)^2>z\) excludes that limiting direction. Every positive result of the finite checker records an actual subset, omitted normal and strict interval bounds. A surviving order in this test has no such strict obstruction among the checked projections; realization would require all other faces and walls of a compact chamber.
