# A bounded domain for every first opening at an \(E_8+A_1\) diameter end

Choose one of the marked diameter ends \(p\), with remote end \(q\), and assume its link is \(E_8+A_1\). The endpoint reduction elsewhere admits this case and \(D_9\). These estimates apply to every compact chamber in the \(E_8+A_1\) case and to every realization of its closing facets. Write \(x\) for the Klein coordinate of \(q\) at \(p\), \(d_i\) for each inward unit edge direction, and \(X_i=x\cdot d_i\). Write \(s=\tanh L_9\) for the singleton edge and \(t_i=\tanh L_i\) for a component edge. Diametrality gives \(\tanh(L_i/2)\le X_i\); the same \(x\) occurs on all nine rays.

The [opening inequalities](compact_e8_opening_rows.md) give \(t_i^2\ge1/\varphi\) and \(t_i^2\ge (1-s^2)/(1+3s^2)\) on all eight \(E_8\) axes. Therefore \(\operatorname{sech} L_i\le 2s/\sqrt{1+3s^2}\). Suppose \(s\le1/26\). Every \(E_8\) ray would have

\[
 X_i^2\ge\tanh^2(L_i/2)=\frac{1-\operatorname{sech}L_i}{1+\operatorname{sech}L_i}\ge\frac67 .
\]

The long-arm and middle-arm tips of \(E_8\) have inverse unit-Gram diagonals 4 and 8 and off-diagonal 4. Their unit duals have product \(1/\sqrt2\). Their average has squared norm \((1+1/\sqrt2)/2<6/7\), contradicting Cauchy–Schwarz for \(x\), whose norm is less than one. Thus \(s>1/26\) and \(X_9\ge\tanh(L_9/2)>1/52\). Since all eight \(d_i\) are perpendicular to the singleton, \(X_i^2<1-1/52^2\). Applying \(\sinh L=2\tanh(L/2)/(1-\tanh^2(L/2))\) now gives the uniform finite bounds

\[
 \sinh L_i<5408\quad(i\text{ in }E_8),\qquad
 \sinh L_9<10 .
\]

For the second bound, \(t_i^2\ge1/\varphi>3/5\) implies \(\tanh^2(L_i/2)>1/5\). Hence \(X_9^2<4/5\). The bounds suffice to put every actual wall normal closing any of the nine edges in a bounded coordinate region at \(p\), independent of the diameter and the number of facets. For example \(-p\cdot w\le\sinh L_i\) and the squared spatial norm of \(w\) is \(1+(-p\cdot w)^2\).

## The discrete labels that become finite

Let \(w\) close \(E_8\) axis \(i\), let \(n\) be an old wall with a finite bond of order \(m\) to \(w\), and put \(h=-p\cdot w\). The opening's \(E_8\) projection norm bound gives \(h\ge\sqrt\varphi>5/4\). The ridge \(F=n^\perp\cap w^\perp\) is a chamber face. The nearest point \(z\) to \(p\) on its span is an actual chamber point, since the projection adds a nonnegative combination of \(n,w\) by inverse positivity. Direct projection off this two-by-two Gram gives

\[
 \sinh d(p,z)=h/\sin(\pi/m) .
\]

If \(n\) is retained at the other end of any edge closed by \(w\), that end lies on \(F\). Thus \(\sinh d(p,z)<5408\). This covers every old wall except possibly the wall released by a closer that closes exactly one edge. It includes the old singleton in all cases.

If \(w\) is perpendicular to the singleton and \(n\) is an \(E_8\) wall, the entire projection lies in the old singleton hyperplane. Its direction \(e\) at \(p\) is perpendicular to \(d_9\). The farthest-point test at this compulsory point gives \(\tanh(d(p,z)/2)\le x\cdot e\le\sqrt{1-X_9^2}\). Thus again \(\sinh d(p,z)<2/X_9^2<5408\), even when \(n\) is the sole released wall.

Consequently in all these cases \(m\le13600\), by \(\sin(\pi/m)\le\pi/m\), \(h>5/4\) and \(\pi<22/7\). On the branches with finite long-tip opening the [mask proof](compact_e8_first_masks.md) gives \(s^2\ge1/49\), so \(X_9>1/14\) and 5408 may be replaced by 392. If the finite long-tip wall is perpendicular to the retained \(E_7\) and has a nonright singleton contact, its mask-1 bound \(s^2\ge1/13\) gives 104 in place of 5408.

The complete finite-angle domain between the nine old walls and the first closers therefore has an explicit finite list of labels except for one type of entry. That exception is the bond between an \(E_8\) node and a wall closing only that node's edge with a nonorthogonal contact to the old singleton. Dotted entries are continuous but bounded. Mutual entries between the entering mirrors are separate variables. An a priori bound on their magnitudes follows from the bounds on their spatial norms and heights.

## A compulsory comparison for every order in the remaining tail

For the unbounded released label, put \(w=hp+u,\ \gamma=-n_i\cdot w=\cos(\pi/m)\), and \(\delta=1-\gamma^2\). The tangent projection \(u+\gamma n_i\) is orthogonal to \(n_i\), with square \(h^2+\delta\). The point just constructed has outgoing unit direction \(e=(u+\gamma n_i)/\sqrt{h^2+\delta}\). The same diameter comparison yields the exact necessary inequality

\[
 x\cdot(u+\gamma n_i)\ \ge\ 
 \frac{h\sqrt{h^2+\delta}}{\sqrt{h^2+\delta}+\sqrt{\delta}} .
\]

In particular, as \(m\) increases without bound, \(x\) must approach \(e\). More precisely,

\[
 \|x-e\|^2 \le 2\big(1-\tanh(d(p,z)/2)\big)
 \le \frac{2\sqrt\delta}{h} .
\]

The last bound follows from \(\tanh(d/2)=(\sqrt{h^2+\delta}-\sqrt\delta)/h\). If \(n_j\) is an \(E_8\) neighbor of \(n_i\), then \(-e\cdot n_j\ge \gamma/(2\sqrt{h^2+\delta})\), while a large released label at \(j\) would force \(x\) close to a vector perpendicular to \(n_j\). Thus tails at adjacent \(E_8\) nodes cannot tend to infinity simultaneously. The checker supplies one explicit uniform threshold for this last assertion. The remaining tails must lie in an independent set of the \(E_8\) graph, of size at most four by a perfect matching.

## Simultaneous tails at either diameter endpoint

For either core type consider a finite released contact, with old inverse diagonal \(C_{ii}\). The projection of the spatial part of its incoming wall onto the eight retained old normals has squared norm less than 1, by positive definiteness of the new vertex Gram. The absolute component along the unit dual \(d_i\) is at most \((\gamma+1)\sqrt{C_{ii}}\), by resolving the old \(n_i\) along \(d_i\) and the retained span. Therefore \(h^2<4C_{ii}\le240\) in \(E_8\) and \(h^2<4C_{ii}\le56\) in \(D_9\). From the [external-wall height gap](compact_diameter_pair.md), \(h>1/3\) in \(D_9\). At order at least 22000, \(\gamma>99/100\). For two adjacent old nodes with such released orders the norm discrepancy would have to be both at least \((99/100)/(2\sqrt{4\max C_{ii}+1})\) and at most twice \(\sqrt{2\pi/(22000\,\min h)}\). The latter is strictly smaller for each core.

At order at least \(M=100000\), even the complete pattern of positive old contacts has a joint restriction. Normalize \(n_i+w_i=h_i(p+u_i^*)\) using its own height. Its Euclidean tangent vector differs from \(e_i\) by norm at most \((1-\gamma_i)/h_i+(1-\gamma_i^2)/(2h_i^2)\). Thus each \(u_i^*\) is within \(1/70\) of the same \(x\), by the previous estimate, \(\sin(\pi/m)\le\pi/M\), \(1-\cos(\pi/m)\le(\pi/M)^2/2\), and \(h_i>1/3\). Since \(\|u_i^*\|^2=1+2(1-\gamma_i)/h_i^2\), the Lorentz product \((p+u_i^*)\cdot(p+u_j^*)\) is at least \(-2/70^2\). Each of the four cross entries between the two pairs is nonpositive and any nonzero one is at most \(-1/2\). Equal entering walls are impossible for two distinct core nodes with large released contacts: at either replacement any neighbor of its old high mate would give a nonspherical triple. This would require the two nodes to form an isolated two-node component, which neither core contains. Hence all four cross entries vanish, since \(h_i h_j<240\).

For each remaining old normal \(n_k\), the products of \(p+u_i^*,p+u_j^*\) with it differ by at most \(2/70\). A nonzero product has magnitude at least \(1/(2\sqrt{240})>2/70\), since the two contributing old and new contacts have the same sign. Therefore the old neighbors of \(i\), together with the positive retained contacts of \(w_i\), give exactly the same support as for \(j,w_j\). The accompanying finite checker enumerates every compatible support at both types, replacing positive retained bonds by simple bonds in the Schur complement for each new vertex. This is a necessary relaxation, including all original finite labels. It reports the surviving pairs explicitly. None of these assertions exclude an arbitrary chamber merely from its endpoint type.
