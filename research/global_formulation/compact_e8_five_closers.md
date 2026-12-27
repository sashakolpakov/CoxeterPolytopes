# At least five exterior facets close the sixteen axes of an \(E_8\) edge

At each end of an \(E_8\) edge in a hypothetical compact nine-dimensional Coxeter polytope, follow the eight edges that retain the corresponding singleton wall and omit one node of \(E_8\). At least five distinct exterior facets occur among their sixteen opposite facets. Additional original facets may occur anywhere else in the chamber. The [one-end proof](compact_e8_two_closers.md) already requires three among each eight; the [two-end cover](compact_e8_exterior_cover.md) requires four in the union. Here are the contradictions for exactly four.

Use the hub and arm numbering \(0;(1,2,3,4);(5,6);(7)\). An integer mask encodes the sum of \(2^j\) over its member axes. Each physical wall has an actual mask at both endpoints. Sphericity of \((K-j)+s_e+w\) is equivalent to \(w\) being the opposite facet at the endpoint \(e\) in direction \(j\). Accordingly the four masks on each side must partition \(255\). The [complete simultaneous check](../../results/compact_e8_four_closers_20261225.json) gives these five partitions up to interchanging the endpoints. Each table entry is the pair of endpoint masks for one physical wall.

| | First long-arm wall | Second long-arm wall | Middle-arm wall | Fourth wall |
|---|---|---|---|---|
| 1 | \((24,30)\) | \((6,0)\) | \((96,96)\) | \((129,129)\) |
| 2 | \((24,30)\) | \((6,0)\) | \((97,96)\) | \((128,129)\) |
| 3 | \((24,30)\) | \((6,0)\) | \((96,97)\) | \((129,128)\) |
| 4 | \((30,0)\) | \((0,30)\) | \((96,96)\) | \((129,129)\) |
| 5 | \((30,0)\) | \((0,30)\) | \((97,96)\) | \((128,129)\) |

The finite part of that calculation tracks 62 old contact arrays, including symbolic representatives for unbounded families. Dropping all metric data for any wall that serves only one axis across both ends enlarges the search. The partition count and the common-length exclusions survive this relaxation. See the [coverage argument and exact arithmetic](compact_e8_four_closers.md).

The full mask 30 is the pure bond of order five at the long tip \(4\), as also follows from the [unique pair covering eight axes](compact_e8_two_closers.md). The wall carrying mask 96 in this table has unrestricted mask 97, a pure bond of order five at the middle tip \(6\). Indeed the previous mask table gives no larger allowed mask with paid mask 96 except 97. A wall with unrestricted 96 would require orthogonality to both ends to give \((96,96)\), which is impossible. To classify unrestricted 97, delete the middle tip. This retains \(D_7\), permitting only a perpendicular new wall or one simple attachment at the long tip \(4\) or a fork leaf \(5,7\). Some old bond must be heavy, by the [compact \(E_8\) extension rule](compact_walls/joint_returns.md#displacement-from-a-face-retaining-e_8), so that bond is at \(6\). A heavy order at least six cannot give three deletions. A sole bond four at \(6\) gives an affine subdiagram: keep the chain from the new node to the hub and one node on each remaining arm. With coefficients one at the new node, \(\sqrt2\) on the chain through the hub, and \(1/\sqrt2\) on the remaining leaves, the Gram has a positive null vector. If an extra simple bond is at \(5\), deleting the hub leaves a cycle. At \(4\), deleting the hub leaves a connected diagram of order above four with an interior heavy bond. At \(7\), deleting the hub gives the path with labels \(3,m,3\), requiring \(m=4\). Deleting \(7\) would then give \(B_8\), making the mask larger than 97. This leaves the pure bond five.

Put \(\varphi=(1+\sqrt5)/2\), let \(h=\cosh L\), and use \(D=\beta^{\mathsf T}C\beta-1\). The long- and middle-tip inverse diagonals are 4 and 8. Thus the pure five-walls have \(D_L=\varphi\), \(D_M=2\varphi+1=\varphi^3\). The unrestricted masks occur only at an orthogonal end. When the long wall has mask 24 or the middle wall has mask 96, the end contact is \(1/2\): deleting the old neighbor of the heavy tip leaves the five-bond and its end-wall neighbor, whose only possible nonorthogonal spherical extension is by a simple bond. A pure long wall having empty mask must have a dotted end contact, because deleting its tip leaves the end pair as a separate component.

For an exterior wall with end contacts \(b,b'\), the [common-edge determinant identity](compact_e8_two_end.md) gives
\[
 h=\frac{bb'+\sqrt{(D+b^2)(D+{b'}^2)}}{D}.
\]
In rows 1–3 the long wall yields \(h^2=1+1/(4\varphi)\); in rows 4–5 a long wall yields \(h^2\ge1+1/\varphi\). Independently the middle wall gives \(h^2=1+1/(4\varphi^3)\) when one end is orthogonal. With two simple end contacts it gives \(h=1+1/(2\varphi^3)=\sqrt5/2\). The four relevant thresholds satisfy
\[
 1+\frac{1}{4\varphi^3}
 <1+\frac{1}{4\varphi}
 <\frac54
 <1+\frac{1}{\varphi}.
\]
Hence no row admits a common edge length. This proves the five-facet lower bound on the specified rays. It does not exclude compact nine-dimensional chambers with more active exterior facets.

## At fifteen facets the two long-tip opposites are shared or both dotted

With exactly fifteen facets, the eight retainers and the two singleton walls leave precisely five exterior facets. All five must close at least one of the sixteen axes. If either long-tip opposite \(w\) has an ordinary bond to the old long tip \(\ell\), the [seven-dimensional section argument](compact_e8_fifteen_facets.md) makes this a pure label-five bond. In particular \(w\) is perpendicular to the retained \(E_7=K-\ell\). The section \(F=P(\ell,w)\) has at least twelve sides, so at most one of the other thirteen ambient facets can miss \(F\).

Suppose a different facet \(w'\) closes the long-tip axis at the other end, whose singleton is \(s'\). If \(s',w\) had an ordinary bond, \(E_7+s'+w\) would be spherical and would give the unique opposite vertex on that same axis. Therefore \(s',w\) are disjoint, and \(s'\) misses \(F\). The distinct wall \(w'\) also misses \(F\). If \(w',\ell\) are disjoint this is immediate. Otherwise their bond must again have label five. The Gram on \(w,\ell,w'\) has determinant at most \(1-2\cos^2(\pi/5)<0\), since the remaining outward wall product is nonpositive. Two missed facets contradict the side count.

Thus either the same pure label-five wall closes the long-tip axis at both endpoints, or both endpoints have a dotted long-tip opening. In the latter case the two closing facets may coincide. This restriction leaves the fifteen-facet case open.
