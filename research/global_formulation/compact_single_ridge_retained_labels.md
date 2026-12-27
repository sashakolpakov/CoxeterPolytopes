# Retained labels at a large released angle

Fix a selected diameter endpoint \(p\) in dimension nine, with old outward unit normals \(n_j\), spherical Gram \(G\), inverse \(C\), and remote Klein coordinate \(x\). Let \(w=hp+u\) close edge \(i\) and let its finite released order be \(m\ge16000\). Put \(\beta_j=-n_j\cdot w\), \(\gamma=\beta_i\), \(D_i=h^2+1-\gamma^2\), where \(h^2=\beta^\top C\beta-1\). The compulsory direction is \(e_i=(u+\gamma n_i)/\sqrt{D_i}\), and

\[
 -e_i\cdot n_j=\frac{\beta_j-\gamma G_{ij}}{\sqrt{D_i}},\qquad
 e_i\cdot d_j=\frac{(C\beta)_j-\gamma\delta_{ij}}{\sqrt{C_{jj}D_i}},\qquad
 \|x-e_i\|\le\rho_i=\sqrt{2\pi/(mh)}.
\]

These formulas give all nine old heights and all nine edge heights from a single retained row. Here \(x\) is the actual remote Klein point, with Euclidean norm less than one. [Ridge projection](compact_e8_bounded_star.md)

## Using the same incoming wall in two ridge projections

Each retained node \(j\ne i\) gives another finite order \(k\) with \(b=\beta_j=\cos(\pi/k)\). Define \(s=\sin(\pi/k)\) and \(D_j=h^2+s^2\). Its ridge direction is \(e_j=(u+b n_j)/\sqrt{D_j}\), and the comparison there gives

\[
 x\cdot(u+b n_j)\ge\frac{h\sqrt{D_j}}{\sqrt{D_j}+s}.
\]

Since the remote endpoint belongs to the chamber, \(x\cdot u\le h\). Subtraction and the bound on \(\|x-e_i\|\) show

\[
 \frac{b(b-\gamma G_{ij})}{\sqrt{D_i}}
 \le \frac{h s}{\sqrt{D_j}+s}+b\rho_i \le s+b\rho_i. \tag{1}
\]

This applies to every retained finite order, including an order at a node orthogonal to \(n_i\).

## The two possible large retained rows

For \(k\ge6\) the finite diagram at the neighboring vertex contains an isolated \(I_2(k)\). Adding a bond of order at least three at either end gives a three-node principal Gram with a nonpositive direction, since \(\cos^2(\pi/k)+1/4\ge1\). Hence \(b\) is the only positive retained contact of \(w\), and \(j\) is isolated upon removal of \(i\).

* At \(E_8+A_1\), a released order above 13600 can occur only for an \(E_8\) edge with a positive old singleton contact. Hence \(j\) is that singleton, \(G_{ij}=0\), and \(D_i=(C_{ii}-1)\gamma^2+b^2\le C_{ii}\le60\). Also \(h^2\ge C_{ii}\gamma^2-1>(17/10)^2\). For \(m\ge16000\), suppose \(k\ge27\). Then \(b>993/1000\), \(s<22/(7\cdot27)\). If \(C_{ii}\le32\), use \(\sqrt{D_i}<6,\ \rho_i<16/1000\). Otherwise \(h>11/2\), so \(\rho_i<85/10000\) and \(\sqrt{D_i}<31/4\). In both cases (1) fails. For \(m\ge100000\), if \(k\ge26\) use \(b>9926/10000,\ \sqrt{D_i}<7746/1000,\ \rho_i<61/10000,\ s<22/(7\cdot26)\). Again the lower bound on the left exceeds the upper bound on the right. [Bounded-star estimate](compact_e8_bounded_star.md)
* At \(D_9\), a node isolated upon deletion is an old leaf attached to \(i\). Number from zero at the long tip. If \(j=0\), then \(i=1\), and the second-opening analysis gives \(w\perp n_0\). The other possibilities are \(i=6\) with \(j=7\) or \(8\), exchanged by the diagram symmetry. Here \(G_{ij}=-1/2\), \(C_{ii}=14,C_{ij}=7,C_{jj}=9/2\). Hence \(D_i=13\gamma^2+14\gamma b+(9/2)b^2\le63/2\) and \(h>7/2\). For every \(m\ge16000\), (1) excludes \(k\ge13\). In that range \(b>9707/10000,\ \gamma>999/1000,\ \sqrt{D_i}<562/100,\ \rho_i<11/1000,\ s<22/(7\cdot13)\). [Second-opening analysis](compact_d9_opening_rows.md)

The cosine bounds follow from \(\pi<22/7\) and \(\cos z\ge1-z^2/2\). Thus at the threshold 16000 every retained entry either takes an order in \(2,3,4,5\), or is the sole positive retained entry, with \(k\le26\) at \(E_8+A_1\) and \(k\le12\) at \(D_9\). At the threshold 100000 the two upper labels are 25 and 12. On the low-label rows the precise retained test is \(\beta_{-i}^\top G_{-i}^{-1}\beta_{-i}<1\). It preserves exactly the positive definite replacement on that edge. The profile of other edges reached by this wall still requires its other replacements. These retained ranges leave the released angle and the other entering walls to the [profile coverage test](compact_single_ridge_profiles.md).

## Filtering each retained row

A large finite released order at \(D_9\) also has a sole closing mask. If the same wall closes another edge \(k\), the finite Gram there retains both \(n_i\) and \(w\). Their dihedral component has to be isolated, so \(i\) is an old leaf whose only old neighbor is \(k\). The long-tip opening is dotted. For either fork leaf \(k=6\), the first two-face estimate \(d_0\cdot x>41/100\) and \(d_0\cdot d_6=1/\sqrt7<38/100\) imply \(\|x-d_6\|>3/100\) and \(\sinh L_6<4445\). But \(h^2\ge C_{ii}\gamma^2-1>1\), and that edge ends on the intersection of \(n_i,w\), whose distance from \(p\) has hyperbolic sine \(h/\sin(\pi/m)>4445\). At \(E_8+A_1\) the earlier 13600 bound already covers every shared mask. [Diameter estimates](compact_d9_unbounded_length.md)

For a subset \(S\) of the retained old normals, let \(c=G_S^{-1}\beta_S\), \(P=\beta_S^\top c\), \(a=\sum_{j\in S}c_jn_j\). Then \(c\ge0,\ \|a\|^2=P\). If \(P<1\), the common face of those walls and \(w\) contains the normalized projection of \(p\). Its distance and direction are given by the same ridge formulas with \(s=\sqrt{1-P}\) and \(u+a\) replacing \(u+b n_j\). Indeed, projection first orthogonally removes the component along the old normals and then projects off the spacelike \(w+a\), whose square is \(1-P\). The projected vector before normalization is \(p+(h/(1-P))(w+a)\). This has nonpositive product with every other wall, by positivity of \(c\), and has square \(-1-h^2/(1-P)\). The remote wall inequality and the distance comparison therefore give

\[
 \sum_{j\in S}c_j(-e_i\cdot n_j)
 \le \frac{h\sqrt{1-P}}{\sqrt{h^2+1-P}+\sqrt{1-P}} +\rho_i\sqrt P .
\]

The [finite filter](../../scripts/check_compact_single_ridge_retained_labels.py) tests individual retained contacts and the full retained set using outward intervals after splitting each remaining retained order. It preserves the parent profile's joint compatibility result. At \(D_9\) it intersects the first-face and second-height bounds. At \(E_8+A_1\) it uses the upper bound on \(\tanh(L_9/2)\) from the same remote singleton projection to lower-bound the eight core times through their common opening inequality. The complete list of retained-label rows is recorded for each surviving high-order profile. [Native profile test](compact_single_ridge_profiles.md) [Opening inequalities](compact_e8_opening_rows.md)
