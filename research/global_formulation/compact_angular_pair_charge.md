# A lower bound after deleting two retaining walls

This [helper](compact_angular_pair_charge.py) gives a coefficient for
the pair term in a polygon comparison. It applies to every compact
hyperbolic Coxeter chamber in dimensions nine and ten and to the
eight-dimensional control. It uses the original walls and the common
interior vector \(z\) of the [height model](compact_angular_model.md).
It adds no variables and makes no dimension exclusion by itself.

Let \(S\) be the walls retaining a polygon, of rank \(r=n-2\) with
\(c\) connected components. For a subset \(J\subseteq S\) let
\(G_J\) be the Gram matrix of the unit normals, \(f_j=-z\cdot n_j\),
\(\delta=-z^2\), and
\[
      e_J=f_J^\top G_J^{-1}f_J,\qquad W_J=\delta+e_J,
      \qquad e_\varnothing=0 .
\]
These are the [same squared heights](compact_angular_long_sections.md)
on all incident faces. Write \(C=G_S^{-1}\),
\[
     k_{ij}=C_{ij}/\sqrt{C_{ii}C_{jj}},\qquad
     \rho_{ij}=2\arcsin(k_{ij})/\pi .
\]
The rational number \(b=\mathrm{lower}(r,c)\) satisfies
\[
        \sum_{\{i,j\}\subseteq S}\rho_{ij}W_{S-\{i,j\}}
                      \ \ge\ bW_S .                         \tag{1}
\]
Pairs are unordered. This assertion concerns the height and angle
factor only. It needs no assumption that the polygon is Coxeter.

## Two prices for an irreducible component

Write \(T\) for a component and \(C_T=G_T^{-1}\). We compute
nonnegative rational numbers \(R(T),\lambda(T)\) such that
\[
    \sum_{i<j\text{ in }T}\rho_{ij}\ \ge\ R(T)\ \ge\ \lambda(T),
    \qquad
    \sum_{i<j\text{ in }T}\rho_{ij} e_{T-\{i,j\}}
                           \ \ge\ \lambda(T)e_T .             \tag{2}
\]
In rank one take both zero. In rank two take \(\lambda=0\).
For bond label \(m\), the dual cosine is \(\cos(\pi/m)\), so
\(\rho=1-2/m\). Use \(R=1/3,1/2,3/5\) for \(A_2,B_2\) and the
entire dihedral pool \(m\ge5\), respectively. Thus no upper bound
on a label is needed.

For rank at least three use the [outward enclosures](compact_angular_dual.md)
for the inverse and dual cosines. If \(l_{ij}\le k_{ij}\) is the
nonnegative lower endpoint, use twice the lower bound for
\(\arcsin(l_{ij})/\pi\) from the angular model. Denote this
coefficient by \(q_{ij}\) and take \(R(T)=\sum q_{ij}\).
The bound follows by writing the arcsine as the arctangent of
\(l_{ij}/\sqrt{1-l_{ij}^2}\), using an upper bound for the square
root and for the final divisor \(\pi\).

For each pair take the entrywise lower matrix \(L^{ij}\) for the
inverse after deleting \(i,j\), with zeros on deleted rows and
columns. The two successive deletions use the identity
\[
 (G_{J-\{i\}}^{-1})_{ab}
   =(G_J^{-1})_{ab}
       -\frac{(G_J^{-1})_{ai}(G_J^{-1})_{ib}}{(G_J^{-1})_{ii}} .
\]
These inverses have nonnegative entries by the Neumann series for
the spherical Gram matrix, so the subtracted term is bounded above
using upper numerators and a lower denominator. Put
\[
            B=\sum_{i<j} q_{ij}L^{ij}
\]
and let \(U\) be an entrywise upper bound for \(C_T\), rounded up
to the grid of step \(10^{-11}\). For each rational \(\lambda\)
in \([0,R(T)]\) with \(B-\lambda U\) positive definite,
\[
 \sum_{i<j}\rho_{ij}e_{T-\{i,j\}}-\lambda e_T
                 \ \ge\ f_T^\top(B-\lambda U)f_T\ \ge\ 0 .
\]
The first inequality uses \(f_a f_b\ge0\) for every pair of original
wall heights. Entrywise bounds alone would not justify that step on
arbitrary signed vectors.

The generator tests positive definiteness by exact rational Schur
complements using successive positive leading pivots. It checks
\(U\) and \(B\) first. Since \(U\) is positive definite the tests
are monotone in \(\lambda\). Integer bisection on the grid of step
\(10^{-7}\) selects a price, with a final direct check of the
chosen matrix and the inequality \(\lambda\le R(T)\).

## Recombination

Use the full spherical component schema through rank eight. Let
\(M(r,c)\) be the least sum of \(R\) over \(c\) components of
total rank \(r\). Start at \(M(0,0)=0\) and take
\[
       M(r,c)=\min_T \{R(T)+M(r-|T|,c-1)\},\qquad
       b=\min_T \{\lambda(T)+M(r-|T|,c-1)\}.
\]
Both minima allow repeated types and require the remaining rank and
component count to be simultaneously zero or \(1\le c-1\le r-|T|\).
In particular \(0\le b\le M(r,c)\).

Distinct components are orthogonal, so their mixed dual cosines
vanish. In the sum on the left of (1), \(\delta\) has coefficient
at least \(M(r,c)\). Fix a component occurrence \(T\). Pairs in
that occurrence leave at least \(\lambda(T)e_T\) by (2). Pairs
in every other occurrence \(U\) leave the entire \(e_T\) and
contribute at least \(R(U)e_T\). Thus the total contribution from
the energy of \(T\) is at least \(b e_T\). Adding these bounds
proves (1), including the case of repeated isomorphic components.

## Control

The control constructs the three rational tables for \(r=6,7,8\).
On the stored eight-dimensional chamber it visits every distinct
rank-six retaining set. Using the exact incenter and inversions
in the fixture field, it checks the lower cosine endpoints in
ranks at least three by squaring, recomputes the twice-deleted
heights, and tests (1) with the lower angular coefficients. The
raw Gram matrix and raw wall heights use the same root scaling,
which cancels in both energies and dual cosines. This is a local
implementation check. The general bound follows from the component
argument.
