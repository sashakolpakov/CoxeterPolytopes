# Only one released order can remain unbounded at a selected diameter endpoint

At either selected \(D_9\) or \(E_8+A_1\) diameter endpoint in dimension nine, at most one old core edge may have a closing facet whose finite contact order against its released wall exceeds a universal constant. This assertion concerns the entire local family. It gives no comparable upper bound on a single exceptional order or on the diameter.

Use \(h_i=-p\cdot w_i\), \(\gamma_i=-n_i\cdot w_i\), and \(C\) and the Klein direction \(x\) of [the compact-star estimates](compact_e8_bounded_star.md). First suppose the finite released order is at least \(100000\). Its ridge direction \(e_i\) satisfies \(e_i\cdot n_i=0\) and \(\|x-e_i\|<1/70\). Meanwhile the true edge direction satisfies \(d_i\cdot n_i=-1/\sqrt{C_{ii}}\le-1/\sqrt{60}\). Thus

\[
\|x-d_i\|>1/\sqrt{60}-1/70>1/9,\qquad x\cdot d_i<1-1/162 .
\]

The endpoint comparison implies \(\sinh L_i<324\). Every one of the other eight old walls meets \(w_i\) at its neighbor on this edge. For its order \(k\) the compulsory ridge formula gives \(\sin(\pi/k)\ge h_i/\sinh L_i>1/972\). Hence \(k<3055\) even at \(D_9\). This makes the other contact entries a finite set. The spatial part of an incoming wall with finite released order has norm less than \(\sqrt{241}<16\), and \(1/3<h_i<\sqrt{240}\).

Suppose a sequence has two released orders tending to infinity. Fix the two indices \(i,j\), their two retained rows and the endpoint type on a subsequence. By the joint-tail test all four cross entries between \(\{n_i,w_i\}\) and \(\{n_j,w_j\}\) vanish for sufficiently large orders. Put

\[
 n_i+w_i=h_i(p+U_i),\qquad
 \|U_i\|^2=1+2(1-\gamma_i)/h_i^2 .
\]

The covector of the spatial part of \(w_i\) in the incident basis depends linearly on \(\gamma_i\), with every retained contact constant. Its norm determines \(h_i\) by a positive square root, bounded away from zero. Thus \(U_i\) is Lipschitz up to \(\gamma_i=1\). Its limit is a unit vector. The estimates \(\|U_i-x\|\to0\) and \(\|U_j-x\|\to0\) give identical limits. Writing \(\epsilon_i=1-\gamma_i,\ \epsilon_j=1-\gamma_j\), this implies \(\|U_i-U_j\|=O(\epsilon_i+\epsilon_j)\). But \((n_i+w_i)\cdot(n_j+w_j)=0\) gives the exact identity

\[
 \|U_i-U_j\|^2=2\epsilon_i/h_i^2+2\epsilon_j/h_j^2
 \ \ge\ (\epsilon_i+\epsilon_j)/120 .
\]

This is a contradiction. It proves a universal bound on the smaller of the two orders. In particular an attempt to exclude the full endpoint family need only control one unbounded discrete released order at a time. Small orders can still have many simultaneous patterns.

## One explicit bound and a finite alternative

The constants in the preceding compactness argument can be made effective. Write \(v_i(\gamma)\) for the spatial part of \(w_i\). Increasing \(\gamma\) to one increases the norm of \(v_i\), because the old inverse has nonnegative entries. The retained Schur pivot stays positive. Throughout this interval \(h_i>1/3\), \(\|v_i\|<16\), and \(\|v_i'\|=\sqrt{C_{ii}}<8\). Therefore

\[
 \left\|\frac{d}{d\gamma}\frac{v_i(\gamma)+n_i}{h_i(\gamma)}\right\|
 \le 24+17\cdot16\cdot8\cdot27 <60000.
\]

Let \(m\) be the smaller released order and \(U_i^0=U_i(1),\ U_j^0=U_j(1)\). If \(U_i^0=U_j^0\), the squared identity already forces \(m<3000000\), since \(\epsilon_i+\epsilon_j<10/m^2\). Otherwise, for \(m\ge3000000\) the same identity and the derivative bound yield \(\|U_i^0-U_j^0\|\le\sqrt{180}/m+600000/m^2<15/m\).

To bound the nonzero separation let \(\beta_i,\beta_j\) be the two old contact columns with their released cosines set to one. Then \(H_i=\beta_i^TC\beta_i-1\) is the squared limiting height, and \(B=\beta_i^TC\beta_j\). The four cross zeros show \(U_i^0\cdot U_j^0=B/\sqrt{H_iH_j}\). This inner product is nonnegative. Thus the two limits are distinct exactly when \(\mathcal D=64(H_iH_j-B^2)>0\). This is an algebraic integer: \(2C\) has integer entries and every \(2\cos(\pi/k)\) is an algebraic integer.

All retained orders are at most 3054. Each row has at most one exceptional order \(k\ge6\), since two positive bonds adjoining such a bond form a nonpositive three-node principal Gram. More precisely a bond of order at least six is an isolated component in the new spherical link; in particular it is the only positive retained contact of that incoming wall. All remaining orders are at most five and belong to \(\mathbb Q(\sqrt2,\sqrt5)\). A field containing both retained rows therefore has degree \(d\le4\cdot3055^2\), by the Chebyshev polynomial for each of the at most two additional cosines. All conjugates of a finite Coxeter cosine have magnitude at most one. Each conjugate of \(8H_i,8H_j,8B\) consequently has magnitude less than \(40000\), using the nine-element frame and \(|C_{ab}|\le60\). From the nonzero integer norm of \(\mathcal D\),

\[
 \|U_i^0-U_j^0\|^2\ge 1-(U_i^0\cdot U_j^0)^2
 \ge \frac{(4000000000)^{-(d-1)}}{64\cdot240^2} .
\]

In particular \(m<(4000000000)^{4\cdot3055^2+1}\) is an explicit universal bound. Its numerical size makes it unsuitable for enumeration. For a given pair of retained rows the formula for \(\mathcal D\) instead requires only their actual cosines. Testing equality exactly or separating that one positive value gives a row-specific bound. The finite support catalogue in the preceding checker is a preliminary filter before that calculation.
