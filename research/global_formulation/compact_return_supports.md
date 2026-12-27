# A second signed wall circuit for every return of the \(D_7\) polygon

Let \(P\) be a hypothetical compact hyperbolic Coxeter nine-polytope in
the retained \(D_9\) opening. Its marked old walls are \(n_1,\ldots,n_9\).
The fork has leaves \(n_8,n_9\) attached to \(n_7\). Put
\(K=\{n_3,\ldots,n_9\}\), \(\ell=n_3\), and \(F=P\cap K^\perp\).
The side order in \(F\) is \(n_1,n_2,w_1,v_1,\ldots,v_{m-3}\).
Fix any return wall \(v\) in the latter list, including \(w_2\). Write
\(W_v=K\cup\{n_1,w_1,n_2,v\}\). Each wall name refers to one physical
facet of \(P\). [Opening and polygon-side classification](compact_d7_polygon_return.md)

## A bounded negative support with prescribed walls

The sides \(n_2,v\) are nonconsecutive, so \(K\cup\{n_2,v\}\) is a
nonface. Both \(K\cup\{n_2\}\) and \(K\cup\{v\}\) are spherical, as
they bound sides. Every minimal nonface \(T\) inside their union therefore
contains both \(n_2,v\), and contains at most three members of \(K\).
Indeed every compact minimal nonface is Lannér of order at most five.
[McLeod, Proposition 2.2 and Corollary 2.3](https://arxiv.org/html/2608.02894v2#S2)

In fact \(T\) can be chosen by a label test. The label \(p\) below is the
finite **ambient** Coxeter label on \(n_2,v\), so
\(g=-n_2\cdot v=\cos(\pi/p)\). For a divergent pair take
\(T=\{n_2,v\}\) in every side type. For finite \(p\), the following table
lists the surviving possibilities and one specific missing face. The
membership and diagram tests refer to original walls.

| Side extension \(K+v\) | Finite \(p\) | One possible \(T\), in path order where applicable |
|---|---|---|
| \(D_7+A_1\) | \(5\) | \(v,n_2,n_3,n_4,n_5\), with labels \(5,3,3,3\) |
| \(D_7+A_1\) | \(p\ge7\) | \(v,n_2,\ell\), with labels \(p,3\) |
| \(D_8\) | \(p\ge4\) | \(n_2,v,\ell\), a triangle with labels \(p,3,3\) |
| \(E_8\) | \(5\) | \(\ell,n_2,v,f\), with labels \(3,5,3\), where \(f\) is the attached fork leaf |
| \(E_8\) | \(p\ge7\) | \(v,n_2,\ell\), with labels \(p,3\) |

To check completeness, write \(C=G_K^{-1}\),
\(\delta_z=(-n_k\cdot z)_{k\in K}\),
\(s_z^2=1-\delta_z^{\mathsf T}C\delta_z\), and
\(c_v=\delta_{n_2}^{\mathsf T}C\delta_v\). The Schur complement of \(K\)
on the two side walls has diagonal \(s_{n_2}^2,s_v^2>0\) and
off-diagonal \(-g-c_v\). Its determinant is strictly negative. A
positive determinant gives a spherical face and zero determinant gives a
positive semidefinite singular diagram, which compactness excludes.
Thus \(g+c_v>s_{n_2}s_v\). Since \(s_{n_2}^2=1/2\), the three
side types give \(g>1/\sqrt2,\ g>0,\ g>0\), respectively, from the
values \((s_v^2,c_v)=(1,0),(1/2,1/2),(1/8,1/4)\).
[Computed \(D_7\) inverse entries](compact_d7_polygon_return.md#side-types-and-transitions)

For a perpendicular or \(E_8\)-attached \(v\), the three-node path
\(v,n_2,\ell\) has determinant \(3/4-g^2\). It is parabolic for \(p=6\)
and Lannér for \(p\ge7\). For the \(D_8\) extension, the triangle has
determinant \((1+g)(1/2-g)\). It is parabolic for \(p=3\) and Lannér
for \(p\ge4\). For an \(E_8\) extension with \(p=3\), the simple
cycle through \(n_2,n_3,n_4,n_5,n_6,n_7,f,v\) is induced and affine.
For \(p=4\), the induced path \(n_4,\ell,n_2,v,f\) has labels
\(3,3,4,3\), with leading principal determinants \(1,3/4,1/2,1/8,0\).
This too is parabolic. For \(p=5\) the two longer paths in the table
have respective determinants \((2-\sqrt5)/16\) and \((3-2\sqrt5)/16\).
Their proper connected subpaths are spherical of type \(A,H\) or
\(I_2(5)\). These determinant formulas follow from
\(D_0=D_1=1,\ D_{i+1}=D_i-\cos^2(\pi/p_i)D_{i-1}\) for a unit path
with consecutive labels \(p_i\). This argument uses every finite label
and imposes no upper bound on \(p\).

## One positive support serves every separating direction

Apply the full-chamber Gale circuit theorem to any such \(T\). Its
complement contains \(n_1,w_1\), so is nonempty. For distinct original
walls in some \(U\) disjoint from \(T\) there are coefficients
\(a_t,b_u>0\) with
\[
 \sum_{t\in T} a_t n_t=\sum_{u\in U} b_u n_u,\qquad
 2\le |U|\le 11-|T|.
\]
Here \(n_t\) denotes the original normal of the indexed wall, including
when its name is \(v\). The common vector is timelike, hence the lower
bound. The support is minimally dependent, of rank \(|T|+|U|-1\le10\).
Both normalized coefficient families can be recorded with the single
normalization \(\sum_t a_t+\sum_u b_u=1\).
[Signed missing-face circuit theorem](compact_missing_face_circuits.md)

Let \(A=T\cap K\) and set \(d_j=N_K C e_j\) for \(j\in K\), where
\(N_K\) has the original \(K\) normals as columns. Then
\(d_j\cdot n_k=\mathbf1_{j=k}\) and
\(d_j\cdot z=-(C\delta_z)_j\) for an external wall \(z\). The connected
spherical inverse \(C\) is strictly positive and
\(\delta_{n_2}=\tfrac12 e_\ell\). Pairing the circuit with all seven
\(d_j\) gives the common-support identities
\[
 \sum_{u\in U\setminus W_v} b_u(C\delta_u)_j
   =\tfrac12 a_{n_2} C_{j\ell}+a_v(C\delta_v)_j
      +\mathbf1_{j\in U} b_j-\mathbf1_{j\in A} a_j
               \qquad(j\in K).
\]
A coefficient outside its support is read as zero. The only candidates
in \(W_v\setminus(K\cup T)\) are \(n_1,w_1\), both perpendicular to
\(K\). For every \(j\in K\setminus A\) the right side is strictly
positive. There are at least four such coordinates. Thus \(U\) contains
a wall \(u\notin W_v\) with a strictly negative inner product against
at least one \(K\) normal. The *same* positive support and the same
coefficients satisfy every one of the seven identities. A single
external contact may contribute to all of them through \(C\).

The first return circuit has negative side \(\{n_1,w_1\}\) and positive
side \(K\cup\{n_2,v\}\). Its positive side therefore contains the second
circuit's entire negative side \(T\). A finite support encoding can record
these two circuits on at most \(11+(11-|T|)\le20\) original walls per
return observation. Whenever walls reappear, both circuits and the
spherical-link tests read the same pair label and Gram entry.
The positive support may use other sides of \(F\) attached to \(K\). If
\(F\) has four sides, every wall outside \(W_v\) misses \(F\). Its Schur
test is then \(\delta_u^{\mathsf T}C\delta_u>1\) by the compact face
criterion. [Eleven-wall quadrilateral](compact_d7_lambert.md)

These are necessary conditions on each actual return, with common wall
identities wherever several returns are present. Projecting them to an
SDP requires a registered actual-polytope lift and a separate certificate
check on its original input.
