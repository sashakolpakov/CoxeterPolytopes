# Keeping the same retaining forest at both ends

An edge has a single number \(t\) of connected components among its
retaining walls. The [overlap comparisons](compact_angular_overlap.md)
can be made separately for each \(t\) if we also assign the cost of
meeting exchanges to the appropriate edges. The
[new rows](compact_angular_carriers.py) use the existing
[matching table](compact_angular_matching.md), with no new columns.
All parent coordinates, normalizations, inequalities and 26 free
feature potentials are retained. The scope is every compact Coxeter
chamber in dimensions nine and ten, with dimension eight as a control.

## What averaging loses

Consider a small LP whose variables are masses on local flag vertices
of height one in dimension nine. Require total mass one and maximize
the mean \(\delta\). Use only the angular bound \(A\le0\) and
the two global edge bounds
\[
 E+\frac{\rho}{2}\sum_{t\in T}U_t\le0,\qquad
 S+\frac14\sum_{t\in T}U_t\le0,\qquad
 S=\sum_i\left(1-X_i^2-\frac{1+X_i^2}{c_i}\right)
\]
for all subsets \(T\). These are inequalities on means, with
\(A,E,U_t,\rho=93/500\) as in the overlap proof. The empty set is
allowed. The following single local observation attains positive slack.

Take \(A_3^2+A_2+A_1\) and wall heights \(1/5\) on both paths
of rank three, \(1/\sqrt{40}\) on the pair and \(1/\sqrt{10}\)
on the singleton. Multiply all heights by \(\sqrt{\tau}\) with
\(\tau=999/1000\). The squared tangent norm is
\(\tau(2\cdot10/25+4/40+1/10)=\tau\), so \(\delta=1/1000\).

| Released node | Count | \(c_i\) | \(X_i^2/\tau\) | \(t\) | \(u_i\) |
|---|---:|---:|---:|---:|---:|
| Path end | 4 | \(3/2\) | \(6/25\) | 4 | \(-1\) |
| Path middle | 2 | \(2\) | \(8/25\) | 5 | \(1\) |
| Pair | 2 | \(4/3\) | \(3/20\) | 4 | \(0\) |
| Singleton | 1 | \(1\) | \(1/10\) | 3 | \(0\) |

Only \(U_5=2(1-8\tau/25)\) is positive. Direct substitution gives
\[
 A<-1/10,\quad E+\rho U_5/2<-3/25,\quad S+U_5/4<-1/10 .
\]
For the angle check, the within-component pairs have squared dual
cosines \(1/3,1/9,1/4\) for adjacent path nodes, opposite path ends
and the pair, respectively. All cross cosines vanish. The function
local_example checks rational upper bounds for the eleven resulting
arcsine arguments by squaring with their signs fixed. For \(0\le x<1\)
it uses
\[
 0\le\arcsin x-x-x^3/6-3x^5/40\le 5x^7/(112(1-x^2))
\]
by decreasing Taylor coefficients, and oddness for negative arguments.
The other bounds use the [outward logarithms](compact_angular_length.md).
Yet the middle nodes alone contribute
\(2(1-8\tau/25-(1+8\tau/25)/2)>0\) to \(S\) at \(t=5\).
This shows why an edge comparison at fixed \(t\) is useful. The example
concerns only this small LP. No realization or feasibility for the full
model is asserted.

## Assign the cost to the ends where it is visible

Fix one interior vector as in the parent lift. At an edge let \(h\)
be the common squared projection height, \(L\) its length, \(c_i,c_j\)
the two inverse diagonals, and \(s\) the negative product of its
exchanged normals after projection, before normalization. The
[chosen minimal empty intersection](compact_angular_groups.md) gives
\(s_0,q_0,a,b,m_0,\kappa\) as in the overlap proof. Write \(m\)
for the number of shared isolated retaining nodes. In the oriented
cell \(g=(K,d)\), \(K\) marks the entering and leaving walls in
this intersection and \(d=(D,i)\) is the rooted component of the
leaving wall at the vertex, up to isomorphism. Let \(\underline s_g\)
be the matched lower bound on \(s\) from the
[component extension](compact_angular_extension.md) and
[second missing set](compact_angular_intersection.md).

The actual \(m\) is at most the number of singleton fragments of
\(D-i\). For each integer \(j'\) from zero to that bound set
\[
 \Delta_{j'}=(j'-m_0)_+/4,\qquad
 s_{j'}=\max(s_0+\Delta_{j'},\underline s_g).
\]
Retain \(q_0+\Delta_{j'}<1\) and \(\max(a,b)\Delta_{j'}<1\).
The overlap proof gives both restrictions at \(m\) and \(s\ge s_m\).
For \(\epsilon=0,1\) take the separate minima over this range of
\[
 \kappa+\log(s_{j'}/s_0)-\epsilon\rho j',\qquad
 2(s_{j'}-1)-\epsilon j'/2 .                                      \tag{1}
\]
The logarithm is a lower bound for the increase of length over the
core estimate, since the derivative of \(\operatorname{arcosh}(e^x)\)
is at least one. Thus (1) bounds from below the two whole-edge costs
\[
 L-B(c_i)-B(c_j)-\chi\rho(u_i+u_j)/2,\qquad
 2(s-1)-\chi(u_i+u_j)/4,
\]
whenever \(0\le\chi\le\epsilon\), using \(u_i+u_j\le2m\).
For a disjoint exchange use zero for both bounds, as proved there.

A finite minimal intersection has a heavy bond (label at least four)
by the [minimal intersection classification](compact_endpoint_reach.md).
Mark an end eligible when the exchange itself is heavy or the component
of its leaving wall in the core after removing the entering wall
has a heavy bond. At least one end is eligible. Indeed any component
left after deleting both exchanged nodes is attached to at least
one of them by connectedness of the core. This covers a heavy bond
in the retaining diagram as well as bonds incident to the exchanged
nodes. Give zero to ineligible ends and divide each eligible end's
own bound (1) by the number of eligible ends. Their sum still bounds
the whole-edge cost from below, by averaging. Call these oriented
prices \(p_g\), separately for the two comparisons. Round prices and
the logarithm argument down. Neither step requires a sign restriction
on \(p_g\).

## Use the two known margins

Choose a set \(T\) of retained counts. Group cells by \(d\) and by
the bit indicating a heavy exchange. For this group let \(M_T\) be
the mass \(h\) of the selected ends. At an occurrence with \(c\)
vertex components, \(t=c+\deg i-1\). Thus \(M_T\) sums the
heavy_exchange column for the heavy bit, and copies minus axis minus
heavy_exchange otherwise, over the selected occurrences of that root.
Let \(z_g\) be the cellz column, which sums \(h\) over all \(t\)
in cell \(g\). Its unknown selected part \(y_g\) satisfies
\(0\le y_g\le z_g\) and \(\sum_g y_g=M_T\) in this group.

The possible counts for a cell lie in the intersection of its root's
counts and the union of the root counts of its reverse marking. Also
\(t\le n-1-e\) when the core retains \(e\) bonds, since a forest on
\(n-1\) nodes has component count equal to its order minus its number
of bonds. Use these necessary conditions only. A cell missing \(T\)
has \(y_g=0\). A remaining cell entirely in \(T\) is forced and has
\(y_g=z_g\). Call the rest flexible. For any real \(\theta\),
\[
 \sum_g p_g y_g \ \ge\
 \theta M_T+\sum_{\rm forced}(p_g-\theta)z_g
                  +\sum_{\rm flexible}\min(0,p_g-\theta)z_g .
\]
This follows by subtracting \(\theta\) from each price. Use the
minimum flexible price and the midpoint of the flexible price range,
or zero when none is flexible. Sum the right sides over groups and
call the result \(P\).

The length row requires the sum over selected ends of
\(h(\operatorname{artanh}(X_i/H)-B(c_i))\) to be at least
\(P+(\rho/2)\sum_{t\in T}\chi_t U_t\). The Schur row uses
\((H^2+X_i^2)/c_i-h\) and \(P+\tfrac14\sum_{t\in T}\chi_t U_t\).
These follow by adding the distances to one projection and by
the two-product inequality of the overlap proof, respectively.
Both ends are selected together. Use the same lower \(B\) and upper
\(1/c_i\) as there, including the entire dihedral pool.

Use the whole range and every singleton \(1\le t<n\). For the
signed comparisons take \(\chi_t=\epsilon=1\) in the range
\(2\le t\le\lfloor(n+4)/2\rfloor\), and \(\chi_t=0\) elsewhere.
For the plain comparisons both vanish. The control uses the measured
eight-dimensional chamber to check the masks, both margins and each
price against the directly selected ends. As before, a lower distance
enclosure strengthens these checks. This proposed lift awaits review.
