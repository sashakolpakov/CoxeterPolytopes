# Coupling a short component to all its neighbours

The [first SDP](compact_distances.md) admits the limiting length zero
on an isolated direction while all other lengths stay bounded. This
cannot happen geometrically. This extension uses the same selected
vertex, the same old Gram matrices, and all the earlier equations and
cones. The dimensions nine and ten are treated separately.

## One distinguished component

Call a component of rank one or two short if its energy is below
\(.077\) times its rank. The pair bound shows that at most one is
short. Partition the measure according to its type \(S\), including
the possibility of no short component. The predicates are applied to
an actual vertex before averaging. No rank decomposition of the
complement is chosen.

Let the mass of a state be \(p\), the distinguished rank \(s\), and
its total energy \(B\), with \(s=B=0\) for the empty state.
For every other type \(D\) take the conditional count \(m_D\), energy
\(e_D\), and sum \(v_D\) of distinguished energies with multiplicity
equal to the number of partners of type \(D\). Then
\[
 \sum_D r_D m_D=(n-s)p,\qquad \sum_D r_D v_D=(n-s)B.
\]
All undiscounted rank-one and rank-two partners meet the threshold
\(.077 r_D\). The other lower and upper bounds are the corresponding
pointwise component and pair bounds of the parent. The distinguished
pairs are included in the old ordered pairs. When the two types
coincide, both orders count and their first energies sum to the two
different energies. Summing the state counts and energies, including
the distinguished component, gives the old counts and energies.

## Distances on the two sides

Suppose \(S=A_1\) and \(r_D\ge2\). Let \(u=\tanh(L_S/2)\),
\(w=\tanh(L_i/2)\) for any direction \(i\) of \(D\). Then
\[
                       8uw\ge(1-u^2)(1-w^2).                 \tag{1}
\]
Indeed \(u^2\le e_S<.077\). If the opposite of the singleton
contacted \(D\), its outside cost \(Q\) would be at least \(1/3\).
Its squared height \(a\) exceeds \(Q\) by the component restriction
in [the projection argument](compact_projection.md). Thus
\(\tanh^2 L_S=a/(a+1-Q)>Q\), giving \(u^2\ge(\sqrt3-\sqrt2)^2>.077\).

In the other direction a contact to the singleton implies
\(s_i\tanh L_S\ge1/2\) by the shadow comparison. Here \(s_i\)
denotes the wall height, the hyperbolic sine of its distance to
the vertex. The singleton height \(s_S=\sqrt a\) exceeds \(\tanh L_S\).
If neither wall contacts the other component, their spatial product
is strictly less than \(s_i s_S\) by Cauchy on the foreign parts.
The actual negative contact therefore has magnitude at least \(1/2\).
In either case \(s_i s_S\ge1/2\). The edge lengths are at least
the respective perpendicular distances. Substituting their half-angle
variables proves (1).

The same argument gives \(Z_i+Z_S\ge1\) in the notation of the
first SDP. In fact \(Z_i^2\ge(1-Z_S^2)/(1+3Z_S^2)\ge(1-Z_S)^2\).
Consequently \(Z_i+2u\ge1\). This is one way to see explicitly
what the earlier zero-length solution missed.

For each rational slope \(a\ge1\) in the checker use \(w+au\ge b\).
For \(0\le u\le b/a\) it suffices to prove
\[
 (1-(b-au)^2)(1-u^2)-8u(b-au)\ge0
\]
since the left side of (1) increases in \(w\) and its right side
decreases. Substitute \(u=tb/a\) and test the degree-four Bernstein
coefficients on \([0,1]\), bisecting at midpoints if necessary.
Every retained line has a nonnegative coefficient proof. The grid
of intercepts affects only the strength of the bound.

For each type \(D\) integrate \(u\) over the marked pairs, giving
\(U_D\). Its sum weighted by \(r_D\) is \(n-1\) times the marked
singleton half-angle total. Take the marked portions of each of
\(X_i,W_i,Z_i\) on \(D\). Every remainder is between zero and the
corresponding unmarked count. The SDP applies the same direction
Gram block to the marked part and uses
\(\left(\begin{smallmatrix}v_D&U_D\\U_D&m_D\end{smallmatrix}\right)\succeq0\),
by \(u^2\le e_S\). It also uses this inequality on the single counted
copy of the distinguished component.

## Exact lower and upper checks

For each state and partner, bound \(e_D+\rho v_D\) below by a
multiple of \(m_D\), where \(\rho=r_D/(n-s)\).
The two rank equations turn these into bounds on total energy.
For the direction Gram block a nonnegative vector \(y\) of sum one
gives \(C=y^t K^+ y\). Writing \(X\) for the vector of marked
projections, use the quadratic forms
\[
 e_D-2t y^t X+t^2 C m_D,\qquad
 v_D-2z U_D+z^2 m_D.
\]
Use weight \(\xi\) on the first and \(1-\xi\) on the individual
energy floor. Add the second with weight \(\rho\). The distance
line cancels \(U_D\) when \(\xi ta=\rho z\). The LP uses only
its available finitely many scalar planes. These are proposals for
multipliers. The checker expands every quadratic form and equality
on the frozen original arrays and verifies the exact coefficient
identity for total energy minus the stated bound. A separately
checked rational point gives the upper endpoint. Neither the
smallest local price nor a feasible moment assignment demonstrates
a geometric example.
