# Arithmetic fillings of the golden ten-mirror chain in dimension nine

In the one-cusped Conway nine-face delete walls 1 and 3. Keep walls
\(8,6,0,9,2,11,7,4,10\) fixed in this order along their
\(A_9\) diagram. Move the remaining wall 5 to make angle \(\pi/5\)
with wall 8 and right angles with the other eight. These ten
walls span the ambient Lorentz space. No compact arithmetic Coxeter
polytope can have all ten as facet mirrors with these inward
half-spaces. This result concerns the indicated deformation. Compact
nonarithmetic fillings and deformations that change the core have
separate existence questions.
[Original nine-face](../../results/conway_nine_a14_a2_20261225.json)

## The two integral lattices

Write \(K=\mathbb Q(\sqrt5)\), \(\phi=(1+\sqrt5)/2\), and
\(O=\mathbb Z[\phi]\). Use squared length two for the ten core normals.
Their Gram matrix \(B\) has diagonal 2 and successive off-diagonal
entries \(-\phi,-1,\ldots,-1\). Let \(L\) be their \(O\)-span, and put
\[
 M=E_8(O)\perp
 \begin{pmatrix}-2\phi&-1\\-1&4+2\phi\end{pmatrix}.
\]
Both carry the integral quadratic form \(q(x)=B(x,x)/2\), using the
corresponding polar matrix on each lattice. The leading \(A_9\) minor
of the reordered chain has determinant 10 and inverse first diagonal
entry \(9/10\). Hence
\[
 D_L=20-9\phi^2=11-9\phi,\qquad
 D_M=-5-12\phi=\phi^4D_L .
\]
The norm of \(D_L\) is \(-59\). It generates the prime \(\mathfrak p\)
with residue field \(\mathbb F_{59}\) and \(\phi\equiv34\bmod\mathfrak p\).
Both spaces have signature \((9,1)\) at the displayed embedding and
are positive definite at its conjugate.

## An explicit integral change of basis

The first seven new basis vectors are the old chain vectors with
zero-based indices \(3,4,\ldots,9\). The eighth vector \(u\) attaches
to old node 5 only, with product \(-1\) and squared length two,
completing an \(E_8\) Cartan matrix. The last two vectors \(v,c\)
are orthogonal to this \(E_8\), with \(c=-\alpha_1\) and binary Gram
\[
 \begin{pmatrix}-2\phi&-1-2\phi\\-1-2\phi&2\end{pmatrix}.
\]
Replacing \(c\) by \(c-v\) recovers exactly the displayed matrix
of \(M\). All ten vectors have integral coefficients. After the
seven original standard columns are removed, the determinant reduces
up to sign to the first three coordinates of \(u,v,c\). Expanding
in the column \((0,-1,0)^t\) gives
\[
 (9+15\phi)(48+80\phi)-(91+147\phi)(5+8\phi)
 =1+\phi=\phi^2 .
\]
The determinant is a unit, so this is an isometry of the literal
lattices. The witness establishes the identification independent of
the search cutoff and of the alternative genus argument below.
[Ten integral vectors and exact products](../../results/conway_golden59_host_b600_20261225.json) · [Basis construction](../../scripts/test_conway_golden59_host.py)

## Alternative proof through the genus

At odd primes different from \(\mathfrak p\) both lattices are
unimodular. Nonsingular quadratic forms of given rank over a finite
field of odd characteristic are classified by their determinant square
class. An isometry of the reductions lifts over the complete local
ring by successive linear corrections, since the polar form is
invertible and 2 is a unit.

At \(\mathfrak p\), split off the unimodular \(A_9\) tail of \(L\).
In \(M\), split off \(E_8\) and the binary-block vector \((1,1)\)
of squared length 2. The rank-nine unimodular summands have respective
determinants 10 and 2. Their ratio is \(5=8^2\bmod 59\). The remaining
rank-one summands have the same valuation and determinant square class,
by the determinant identity above. Both summands are therefore locally
isometric.

At the inert prime 2 the reductions of \(q\) over \(\mathbb F_4\)
are nonsingular quadratic forms. In \(L\), write the even- and odd-index
nodes of the chain in two groups. The polar pairing from the even to
the odd nodes is lower bidiagonal, with diagonal
\((\phi,1,1,1,1)\) and subdiagonal ones. In characteristic two its
inverse has first column constantly \(1/\phi\), and its other
lower-triangular entries equal 1. The odd-node basis dual to the
even nodes is given by its columns. Every original basis vector has
\(q=1\), and the odd nodes are mutually polar-orthogonal. Thus the
Arf invariant in this symplectic basis has representative
\((5/\phi+10)^2=\phi\) in \(\mathbb F_4\).
For \(M\), the \(E_8\) form is defined over \(\mathbb F_2\), so the
absolute trace of its Arf invariant over \(\mathbb F_4\) is zero.
The two binary basis vectors form a symplectic pair and both have
\(q=\phi\) in \(\mathbb F_4\). The binary Arf representative
\(\phi^2\) has absolute trace one, as does \(\phi\). The reductions
are isometric. To lift an isometry modulo \(2^k\) for \(k\ge1\),
correct it by a substitution \(x\mapsto x+2^k A x\) in its source.
The correction to the divided error modulo 2 is \(B(x,Ax)\).
Every homogeneous quadratic polynomial is of this form, by choosing
an upper triangular coefficient matrix and using the invertibility
of \(B\). Successive corrections converge to an integral local isometry.

The real and finite local identifications first give a common
quadratic space over \(K\) by Hasse–Minkowski. The two lattices in
this space belong to the same genus.

## Why this genus has a single class

At each finite prime the local lattice splits off an integral
hyperbolic plane. Reduce its nonsingular summand of rank at least
nine over the residue field. Choose a nonzero isotropic vector
there, and a vector pairing nontrivially with it. Hensel lifting
along the latter direction makes the first vector exactly
isotropic. Adjust the other vector first to have pairing one and
then to have quadratic value zero by subtracting its value times the
first. In the resulting plane the isometry
\(\operatorname{diag}(u,u^{-1})\) has spinor norm \(u\) modulo
squares, for any local unit \(u\). This follows by expressing it as
the product of two reflections in vectors of quadratic values 1
and \(u\).

The narrow class number of \(K\) is one. The Minkowski bound for the
ordinary class group is \(\sqrt5/2<2\); the units \(-1,\phi\)
realize all sign patterns. Every totally positive \(a\in K^\times\)
is a global spinor norm. Indeed both 1 and \(a\) are represented
everywhere locally by the preceding hyperbolic planes and by the real
forms. Hasse–Minkowski applied to the form with one additional
coefficient \(-a\) gives a global representation of \(a\), and
likewise for 1. The extra coordinate in a nonzero isotropic vector
must be nonzero since the original form is anisotropic over \(K\),
as follows from its positive definite conjugate. The product of the
two reflections realizes the global spinor norm.

For any adelic spinor norm choose a totally positive generator of the
fractional ideal of its finite components. Dividing by this global
spinor norm leaves local units at every finite place. At infinity the
stabilizers have the full local spinor norm image. Thus the adelic
quotient counting proper spinor genera is trivial. Indefiniteness
at the physical real place lets Eichler's theorem identify this
proper spinor genus with a single proper isometry class. In
particular \(L\cong M\) integrally.
[Schulze-Pillot, Theorems 9.18 and 9.21](https://www.math.uni-sb.de/ag/schulze/rsp_lecturenotes_quadraticforms.pdf#page=135)

## Why arbitrary arithmetic caps also fail

Suppose a compact arithmetic Coxeter polytope has the ten specified
walls. Normalize all facet normals to squared norm two, and denote the
complete polar matrix by \(C\); it is twice the conventional unit Gram.
The field \(k\) of cycles of \(C\) contains \(\phi^2\) from the
first edge, hence contains \(K\). Vinberg's criterion makes the field
of all entries totally real. If \(k\supsetneq K\), a nonidentity
embedding of \(k\) fixing \(K\) extends to a real embedding of the
entry field. It fixes the indefinite principal submatrix \(B\),
contradicting the required positive semidefiniteness of the conjugate.
Therefore \(k=K\), and every closed walk product of entries of \(C\)
is in \(O\). Walks with repeated indices factor into simple cycles.
[Dotti, Vinberg's arithmeticity criterion](https://homeweb.unifr.ch/kellerha/pub/Dotti_arXiv.pdf#page=5)

Let \(\Gamma\) be generated by the reflections in all the facet
normals, and let \(X=\sum_{\gamma\in\Gamma}\gamma L\). For any two
old simple normals \(\alpha_i,\alpha_j\) expand
\(B(\gamma\alpha_i,\alpha_j)\) by the reflection formula
\(s_\alpha x=x-B(x,\alpha)\alpha\). Each term is a signed product
along a walk from \(i\) to \(j\). Close it by the fixed chain path
from \(j\) back to \(i\); this multiplies the product by a unit of
\(O\). The original product thus belongs to \(O\). The nonsingular
old Gram matrix then gives \(\gamma\alpha_i\in K L\), and the same
pairings give \(\gamma\alpha_i\in L^\#\). It follows that
\[
              L\subseteq X\subseteq L^\# .
\]
The quotient \(L^\#/L\) has 59 elements, as seen by restriction
of scalars and the norm of the determinant. It has no nonzero proper
subgroup. Thus \(X=L\) or \(X=L^\#\). In either case the whole group
preserves \(L\), since \((L^\#)^\#=L\).

The archived nonreflectivity certificate gives infinite index of the
group generated by all integral reflections in \(O^+(M)\). That
arithmetic orthogonal group has finite covolume. Hence the full
integral reflection group has infinite covolume, and every subgroup
generated by the proposed mirrors has infinite covolume as well.
A compact Coxeter fundamental polytope would give finite covolume,
a contradiction. The argument also rules out any finite-volume
arithmetic filling retaining this core.
[Reviewed host proof and executable checks](../../results/compact_h9_golden59_nonreflectivity_20261020_freeze.json)

## Moving the same wall to an angle of π/8

Set \(s=\sqrt2\). Scale wall 5 to have squared length \(2-s\)
and keep the nine old squared lengths equal to 2. With adjacent
products \(-1\), the first two-cycle is \(2/(2-s)=2+s\), giving
\(\pi/8\). The determinant is
\[
       D=10(2-s)-9=11-10s=(1-s)(9-s),\qquad N(D)=-79 .
\]
The conjugate is positive definite by the same Schur complement as
above. Odd valuation of \(D\) at the prime \((9-s)\) distinguishes
this space up to similarity over \(\mathbb Q(s)\) from the previously
examined unit, dyadic and norm-31 silver hosts. The archived
discriminant-79 golden host is defined over \(\mathbb Q(\sqrt5)\).
[Earlier hosts and fields](../../results/compact_h9_construction_reentry_frontier_20261020.md) · [Earlier golden norm-79 host](../../results/compact_h9_nonunit_coupling_prime79_full_base_and_first_transverse_20261021.md)

For a primitive integral reflecting normal \(r\) of squared length
\(n\), integrality of all reflection coefficients implies
\(n\mid 2 B r\) coordinatewise. Multiply by the adjugate and use
primitivity to obtain \(n\mid 2D\). Both archimedean values of
\(n\) are positive. The totally positive units of \(\mathbb Z[s]\)
are squares, and \(2-s\) generates the dyadic prime.
The divisibility condition gives the six candidates
\(\{1,2-s,2\}\cdot\{1,9-s\}\) up to unit squares. In fact
every diagonal of the Gram matrix and every mixed term in
\(B(x,x)\) is divisible by \(s\). The two odd classes \(1,9-s\)
are therefore empty.

Let \(e\) be the first root, let \(\omega_i\) denote the fundamental
weights of the fixed \(A_9\), and put \(z=e+\omega_1\).
Then \(10z^2=-H\) where \(H=10s-11\). Write
\(W_{ij}=10(\omega_i,\omega_j)=\min(i,j)(10-\max(i,j))\).
A candidate \(r=kz-\sum b_i\omega_i\) has \(k\in\mathbb Z[s]\)
and \(b_i=-(r,\alpha_i)\in\mathbb Z[s]\). For a wall on the
far side of the fixed corner, \(k>0\) and all \(b_i\ge0\). The
norm equation and native lattice condition are
\[
 b^T W b=10n+Hk^2,\qquad W(ke_1-b)\in10\mathbb Z[s]^9 ,
\]
where \(e_1\) in this display is the first coordinate vector.
The conjugate equation bounds \(k'\) and \(b'_i\). Since \(W\)
is positive definite with inverse equal to the \(A_9\) Cartan
matrix divided by ten, each conjugate row satisfies
\(10(b'_i)^2\le2(10n'+H'(k')^2)\). Bounding
\(k/\sqrt n\) therefore gives a finite exact enumeration.

For each accepted wall the projective slice \(x=z-\sum t_i\omega_i\)
has wall inequality \(t^TWb\le kH\). The old \(A_9\) walls give
\(t_i\ge0\) and a light point satisfies \(t^TWt=H\). In particular
a reported nonnegative direction \(d\ne0\) gives the actual light point
\(t=d\sqrt{H/(d^TWd)}\). The wall inequalities there are equivalent
to the recorded nonnegative squared margins
\(k^2H(d^TWd)-(d^T Wb)^2\). An interior light point in the projective
cone gives infinite volume. When a trial direction does not settle
compactness, the checker enumerates the vertices of the bounded linear
slice from the support of \(t\) and all independent active wall rows.
The first moved wall has \(b=e_1\) and all entries of its row are
strictly positive, which bounds the slice. Strict timelikeness of
every vertex would imply compactness by convexity of \(t^TWt\).
[Silver reflector and boundary checker](../../scripts/search_conway_silver79_reflectors.py)

### Integral hosts for the π/8 core

An arithmetic Coxeter completion of this core has Vinberg field
\(\mathbb Q(s)\) by the indefinite-core argument above. Its group
\(\Gamma\) preserves a full \(\mathbb Z[s]\)-lattice in the native
quadratic space. For a direct construction, take
\(X_0=\sum_{\gamma\in\Gamma}\gamma L\) and use the directed Cartan
coefficients \(c_{ji}=2(\alpha_i,\alpha_j)/(\alpha_j,\alpha_j)\).
Their cycle products coincide with the cycles of the doubled unit
Gram matrix because rescaling the normals conjugates the Cartan
matrix diagonally. Each term of
\(2(\gamma\alpha_i,\alpha_j)/(\alpha_j,\alpha_j)\) is a product along
a walk from old \(i\) to old \(j\). Closing it by the fixed old chain
gives a product in \(O=\mathbb Z[s]\). The closing factor is a unit or
a unit times \(2+s\), so the native pairings have bounded denominators.
The inverse old Gram converts these into bounded denominators in native
coordinates. Consequently \(X_0\) is a full invariant \(O\)-lattice.

For any such lattice write \(I_j=\{a\in K:a\alpha_j\in X_0\}\).
The reflection formula shows that the nine ideals on the \(A_9\) tail
are identical. Their common ideal is principal, so rescale \(X_0\)
to \(X\) with all nine equal to \(O\). The asymmetric first bond gives
\((2+s)O\subseteq I_0\subseteq O\); thus \(I_0=O\) or \(sO\).
Let \(L_s\) be the span of \(s\alpha_0,\alpha_1,\ldots,\alpha_9\).
In the first case the rank-one reflection formulas give
\(L\subseteq X\subseteq (L_s)^\#\);
in the second they give \(L_s\subseteq X\subseteq L^\#\).
Both quotient indices are \(158=2\cdot79\).

At the prime \((9-s)\) these flags reduce to the pair \(L,L^\#\),
whose local stabilizers are identical. At the dyadic prime \(L=L^\#\)
locally because its determinant is a unit there. The two flags
then reduce respectively to \(L,(L_s)^\#\) and \(L_s,L\).
Each quotient has order two, so the possible local stabilizers are
exactly among those of \(L,L_s\); the dual of \(L_s\) has the same
stabilizer as \(L_s\). At every other prime the endpoint lattices
are identical. An integral lattice is the intersection of its local
lattices in the rational space. Thus the arithmetic group preserves
\(L\) or \(L_s\). The displayed mirror sweep works in \(L\).

These two stabilizers coincide. The sublattice \(L_s\) is
\(\{x\in L:B(x,x)\in2O\}\) because the first diagonal is the
only one having dyadic valuation one and all cross terms are in
\(2O\). Thus an isometry of \(L\) preserves \(L_s\). For the
converse, localize at the dyadic prime. The discriminant module
\((L_s)^\#/L_s\) has order four, with representatives
\[
 0,\qquad a=\alpha_0,\qquad
 w=(\alpha_1+\alpha_3+\alpha_5+\alpha_7+\alpha_9)/s,\qquad a+w .
\]
All four pair integrally with \(L_s\) and are distinct modulo that
lattice. The last three have squared lengths \(2-s,5,7-2s\).
Squared length modulo \(s\) is well defined on these cosets since
adding a vector of \(L_s\) changes it by an element of \(2O\).
The class of \(a\) is the unique nonzero class of squared length
zero modulo \(s\). Every local isometry must stabilize the subgroup
\(\{0,a\}\) whose inverse image is precisely the local lattice \(L\).
Away from this prime \(L_s=L\) locally. Consequently
\(O(L)=O(L_s)\) globally. Every arithmetic filling retaining the
silver core would use integral mirror symmetries of the single
specified lattice \(L\).

### The first wall of the full silver arrangement

At height zero the normal belongs to \(A_9(O)\), so its squared length
lies in \(2O\). Of the four possible classes only \(2,2p\) remain,
where \(p=9-s\). A normal of norm \(2p\) has all its \(A_9\) pairings
divisible by \(p\). The determinant 10 is a unit at this prime, so
all nine coefficients are divisible by \(p\), contrary to primitivity.
Use the ten-coordinate sum-zero model of \(A_9\) for norm 2. The
trace of \(\sum_j(u_j+s v_j)^2=2\) gives
\(\sum_j(u_j^2+2v_j^2)=2\). The sum-zero condition leaves exactly
the ordinary roots with two nonzero entries 1 and \(-1\). Therefore
the nine old walls give the full vertex germ of the integral mirror
arrangement.

Put \(\delta=2-s\). The moved wall has \(k=1,n=\delta\). Consider
any first wall at no greater distance from the vertex, oriented so
\(k>0\). A first wall has nonpositive inner products with the
outward normals of the finite corner chamber, so \(b_i\ge0\).
Its normalized distance is controlled by \(k/\sqrt n\);
\(k^2\le n/\delta\). Since \(10\delta+H=9\), the norm equation
bounds \(b_i^2\le n/\delta\). At the other embedding the bounds are
\((b_i')^2\le2n'\) and \((k')^2\le10n'/(-H')\).

If \(n\in\{\delta p,2p\}\), reflection integrality gives
\(b_i/p\in O\). Physically
\((b_i/p)^2\le2/(p\delta)<1\), while at the conjugate
\((b'_i/p')^2\le 2(2+s)/p'<1\). The integer field norm would
have absolute value less than one unless \(b_i=0\) for each \(i\).
Zero spatial covector contradicts the positive norm equation. For
\(n=2\), we have \(0<k<1.85\) and \(|k'|<0.9\), forcing
\(k\in\mathbb Z\) by \(|k-k'|<2s\), inconsistent with \(|k'|<1\).
For \(n=\delta\), the bounds \(0<k\le1\) and \(|k'|<1.2\)
give \(k=1\). Now \(b^TWb=9\) at both embeddings, so
\(0\le b_i\le1\) and \(|b_i'|\le\sqrt{1.8}\). Again
\(|b_i-b_i'|<2s\) makes \(b_i\) an ordinary integer. The only
possibilities are \(b=e_1\) and \(b=e_9\); the first coordinate
of \(W(e_1-e_9)\) is 8, excluding the latter by the native mod-10
condition. Thus the moved \(\pi/8\) mirror is the unique first wall
of the full arrangement relative to this finite corner.

At \(k/\sqrt n\le8\), the exact sweep found three additional
compatible mirrors beyond the moved wall, giving thirteen facets.
Two have \((k,n)=(4+3s,2)\); the third has
\((k,n)=(3+2s,2-s)\). The first three of the nine edges from the
\(A_9\) vertex acquire finite endpoints. The direction
\(d=(1,1,1,101,1,1,1,1,1)\) gives a strict light point for
all thirteen half-spaces, so this finite stage has infinite volume.
[Exact Gram, walls and light margins](../../results/conway_silver79_reflectors_h8_20261225.json) · [Bounded execution](../../results/conway_silver79_reflectors_h8_run_20261225.json)
