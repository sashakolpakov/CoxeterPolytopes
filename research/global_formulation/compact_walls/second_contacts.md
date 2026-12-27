# Returning the contact equation to an earlier edge

This is a research refinement of the [comparison on several
edges](shared_returns.md). All rows use one interior centre and one
initial maximum. These arguments and their implementation are
pending independent review.

## The reciprocal restriction

Take a trial wall \(x\) in scale \(z>0\) as in the
[complete second-step disjunction](turn_projection.md). It differs
from every recorded wall. In the original frame write
\(zx=s p-NC\beta\), where \(C=G^{-1}\). Then
\[
          s^2=\beta^\top C\beta-z^2,\qquad s>0 .
\]
Fix an earlier disjoint opening at \(i\), closed by the unit
normal \(w\). Put \(D=C_{ii}\), \(S=\{1,\ldots,n\}\setminus\{i\}\).
For the retained contacts \(b\) of \(w\) put \(R=G_{SS}^{-1}b\)
extended by zero at \(i\), and \(K=1-b^\top R>0\). In the
[original parameter](coverage.md) the scaled wall is
\[
       y w=\sqrt{D-Ky^2}\,p-N(C e_i+yR).
\]
Writing \(P=(C\beta)_i,\ L=R^\top\beta,\ g=-w\cdot x\), the
same contact, evaluated with both original scales, gives
\[
 s\sqrt{D-Ky^2}=P+(L+zg)y.
\]
The quantities on the right are nonnegative by inverse positivity
and acuteness. Thus \(y\) must solve
\[
 \bigl(Ks^2+(L+zg)^2\bigr)y^2+2P(L+zg)y
       = Ds^2-P^2
       = D\bigl(\beta_S^\top G_{SS}^{-1}\beta_S-z^2\bigr).
\]
The last equality follows by deleting row and column \(i\) in
the inverse formula. The positive root decreases with either
coefficient and increases with the right side. The latter is
strictly positive at an actual solution. If \(P=L=0\), the
unsquared equation forces \(g>0\).

Take all cosine labels allowed by the product interval and include
the whole high-label and disjoint tail. Use the least possible
contact for an upper root and a finite upper contact for a lower
root. With an unbounded tail the latter restriction is omitted.
Intersect only **within this trial** with the earlier interval,
and re-evaluate the earlier wall comparisons on that intersection.
The [implementation](reverse_contact.hpp) also allows the limit
\(z=0\) in enclosing intervals. No division by \(z\) is required.
The [control](example.hpp) widens actual disjoint parameters before
using the other measured walls to bound them again.

## Propagating the height in the second LP

Consider a first move along direction \(i\) to a point \(q\)
with \(\rho=\operatorname{sech} d(p,q)\), \(t=\sqrt{1-\rho^2}\).
Use \(X=F(U_i)\), \(H=F(q)\) and \(Y=(t-X)/\rho\).
Then \(H=(1-tX)/\rho\) and \(F(w)=\sqrt K\,Y-R^\top\xi\).
A second-edge row \(cH+\alpha^\top f\le h\) uses the heights of
the incident unit normals at \(q\), where \(f_i=F(w)\) and
\(f_j=\xi_j\) elsewhere. Set \(u=-\alpha_i\). Replacing \(u\)
by an upper bound is valid since \(F(w)>0\). The row becomes
\[
 cH-u\sqrt K\,Y\le h+(-\alpha_{-i}-uR)^\top\xi.
\]
The coefficient at \(i\) in the parenthesized vector is zero.
Use the [lower chord](chord.hpp) on the whole possible interval
of \(X\). At fixed \(\rho\) the left side is affine in \(X\), so
its infimum over \(\rho\) is concave. The interval calculation
includes the endpoint minima and the possible stationary minimum.
This is an additional comparison in [the second LP](continuation_lp.hpp).

Active rows from a successful price may help price the next
interval. Only rows in the common parent are transferred, with
their original integer coefficients. A row depending on a
particular trial interval is never transferred to a sibling.
A previously successful edge may be tested first, always with
its present wall data and fresh exact prices.

## The height cap on a section

Consider the five-dimensional Coxeter face obtained by removing
a terminal \(D_4\) at a maximum in dimension nine. The new
comparison uses the [uniform marked bound](../compact_height_certificates.md#dimension-nine)
on actual ambient unit normals, with \(h=21/50\). The old
projection-only comparison continues to have no uniform height
premise on all projected unit normals.

If an ambient wall \(w\) has contacts \(b\) with the removed set,
write \(D_0\) for that set's inverse Gram matrix, \(\eta\) for
the original heights on it, and \(\sigma\) for the length of the
projection. The projected unit wall \(w'\) satisfies
\[
           \sigma F(w')=F(w)+b^\top D_0\eta,\qquad
           0<F(w)\le h .
\]
A perpendicular wall has \(b=0,\ \sigma=1\). In all other cases
the correction must be retained. In particular the coefficient
of the ambient unit wall on a reverse edge tangent is \(\sigma\)
times the corresponding projected coefficient. Use this value
in the [endpoint estimate](projections.md#pricing-an-edge-with-the-height-of-its-ambient-wall).
All joint height estimates using the two individual upper bounds
use the same \(h\) on the two ambient normals. A bound on the
projected norm remains unchanged.

The launch prints a separate statement of the ambient hypothesis
on these sections. The [dimension-nine registration](../../../scripts/run_compact_energy_nine.py)
checks the statement against the verified marked ledger and the
source version. The [fixture](example.hpp) checks the distinction
between the domains. The measured chamber tests use their own
wall heights throughout.
