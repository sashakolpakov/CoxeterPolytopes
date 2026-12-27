# A gap for small nearest-wall distances

Use \(A=\delta(p)\) at a finite marked vertex as in the
[nearest-wall argument](nearest_wall.md). This note reduces the entire
small-\(A\) range without listing any vertex forests.

**Claim.** If \(0<A\le1/100\), the minimizing wall has exactly one
contact with the incident diagram. This contact exceeds one and
the incident node is isolated. In fact this description holds for
*any* missing wall in this range, even away from the mark.

## A gap by scalar recursion

Let \(D\) be any diagonal of the inverse of a spherical unit Gram
matrix. Call \(b^2D\) a term, where \(b\) is a positive Coxeter
contact at most one, allowing the parallel value one. In particular
\(b^2\) is \(1/4,1/2,(3+\sqrt5)/8,3/4\), or in
\([\cos^2(\pi/7),1]\). For the last interval it suffices to use
\(\cos^2(\pi/7)>4/5\). For example \(\pi<22/7\) gives
\(\cos(\pi/7)>1-(22/49)^2/2\).

At a node in a spherical tree, Schur complementation gives
\[
                   D=1/(1-P)
\]
where \(P<1\) is a sum of terms in smaller diagrams. This includes
\(P=0\). Thus \(D>1\) implies \(D\ge4/3\).
The following elementary facts start the recursion.

* Every term less than \(1/2\) equals \(a_m=(m-1)/(2m)\)
  for some integer \(m\ge2\). Indeed it requires \(b=1/2\)
  and \(P<1/2\), hence at most one smaller term. The recursion
  \(1/(4(1-a_m))=a_{m+1}\) starts with \(a_2=1/4\).
* A sum greater than \(1/2\) is at least \(7/12\).
  For two or more terms use \(1/4+1/3\) or \(3/4\).
  For one term with \(b=1/2\), the smaller sum \(P>1/2\)
  gives \(P\ge7/12\) by induction and the term is at least \(3/5\).
  For \(b^2=1/2\) use \(D\ge4/3\) when \(D>1\).
  Larger labels already exceed \(3/5\). Thus a **single** term
  above \(1/2\) always reaches \(3/5\).

Set \(\varepsilon=1/10000\). We show successively that no sum lies
in \((L,L+\varepsilon]\) for
\[
                   L=3/5,\ 5/8,\ 2/3,\ 3/4,\ 1 .
\]
For one term use the necessary interval
\[
              1-b^2/L<P\le1-b^2/(L+\varepsilon).
\]
For \(b^2=1/4\) its left endpoints in order are
\(7/12,3/5,5/8,2/3,3/4\). The interval length is less than
\(\varepsilon\). The first gap follows because after \(7/12\)
a sum reaches at least \(3/5\) by the two facts above, and the other
gaps are earlier steps. For \(b^2=1/2\) the left endpoints are
\(1/6,1/5,1/4,1/3,1/2\). The next possible sums are bounded below
by \(1/4,1/4,1/3,3/8,7/12\), respectively. For label 5 and
\(D=1\) the term lies strictly between \(5/8+\varepsilon\) and
\(2/3\). For \(D>1\) it exceeds \(3/4+\varepsilon\), and at
\(L=1\) the required interval for \(P\) lies strictly between
\(1/3\) and \(3/8\). Label 6 gives \(3/4\) for \(D=1\),
and at \(L=1\) the interval begins at \(1/4\) and ends before
\(1/3\). Larger labels give either a value in \((4/5,1]\) or
one at least \(16/15\).

For two terms at most \(1/2\) each, use \(a_\infty=1/2\).
For the first four \(L\), exceeding \(L\) means
\(1/m+1/n<2(1-L)\). The following bounds apply in order.
They follow by taking \(m\le n\), increasing \(m\) from 2 and
using the least allowed \(n\) until \(2/m\) is below the bound.

| \(2(1-L)\) | \(4/5\) | \(3/4\) | \(2/3\) | \(1/2\) |
|---|---:|---:|---:|---:|
| Upper bound for the strict reciprocal sum | \(3/4\) | \(7/10\) | \(9/14\) | \(10/21\) |

If a term exceeds \(1/2\) the total is at least \(3/5+1/4\).
Only \(L=1\) remains. The smaller term must be one of
\(1/4,1/3,3/8,2/5\) since \(5/12+3/5>1+\varepsilon\).
Their complements are precisely the earlier thresholds.

Three terms start at \(3/4\) and any increase gives at least
\(5/6\). For \(L=1\), a term above \(1/2\) already gives a total
at least \(11/10\). Otherwise, to exceed one requires
\(1/m+1/n+1/k<1\), whose maximum is \(41/42\).
Indeed in increasing denominator order, first denominator 2 gives
the bounds from \((2,3,7),(2,4,5),(2,5,5)\). First denominator 3
gives at most \(1/3+1/3+1/4\), and larger ones give at most \(3/4\).
So the total is at least \(1+1/84\). Four or more terms give one
or at least \(1+1/12\). This completes the scalar recursion.

## Return to the wall

Write the wall as \(Ap-v\) with contact vector \(\beta\).
Then \(1<\beta^\top C\beta=1+A^2\le1+\varepsilon\).
A contact above one must be alone on an isolated node by the
diagonal bounds. Assume all contacts are at most one.

Two contacts on one connected component would cost at least one.
To see the gap here, take the path between them and take a vector
\(w\) with entries one along that path and zero elsewhere.
The identity
\[
         \beta^\top C\beta\ge2\beta\cdot w-w^\top G w
\]
gives one for half contacts and simple bonds. A stronger bond or
endpoint contact increases the lower bound by at least
\(2(1/\sqrt2-1/2)\), and a third path contact adds at least one.
At a node adjacent to the path outside it, setting \(w_a=1/2\)
adds at least \(1/4\). The same choice works for any outside contact.
In the remaining case the whole component is a simple path with
half contacts only at its ends, and \(Gw=\beta\) gives exact cost
one. Thus each component carries at most one contact.

The cost is now a sum of terms of the scalar recursion. Its gap at
one proves the claim.

## Consequences for arbitrarily many components

The [polygon proof](nearest_polygon.md) extends with every other
component retained unchanged. At a finite endpoint, the additional
components only add nonnegative cost, at least \(1/4\) if touched.
At an ideal endpoint there is still one omitted wall per affine factor,
and the extra retained components contribute nonnegatively to the
comparison of the two spatial parts. All extra incident equations
force zero displacement on those components at the constructed vertices.

The same calculation applies on a \(D_l\) component with tail \(D_r\)
of rank \(r=l-i\ge15\), using \(j=r-9,\ k=r-2\) and
\(\|\omega'_j+\omega'_k\|^2=8r-58\). Here are the changes.

* Deleting \(j\) leaves a right \(D_9\). For deletion of \(k\)
  at the finite polygon the left chain still has \(k\ge13\),
  and the gap argument remains valid at rank 15. The tail
  directions through \(k\) are the same normalized prefixes.
* The fork diagonals \(r/2>4\) exclude contacts there. The possible
  tail parts of \(v\) are the same as for \(B\). At a finite endpoint
  the long component must have type \(D\) with the same fork. At an
  ideal endpoint it lies in an affine \(D\) or \(B\) with that fork.
  In the latter polygon the left component after deleting \(k\) is
  a \(D\) or \(B\) of rank at least \(k\), so the proof at infinity
  applies unchanged.

For \(B_l\) of rank \(l\ge21\) or \(D_l\) of rank \(l\ge24\)
the first nine estimates (13) of the polygon proof all apply,
since \(8(24-i)-58\ge8(21-i)-38\). They contradict the energy
budget. Already one prefix gives \(x\cdot u_1>3/4\) on any \(B_l\)
with \(l\ge13\) or \(D_l\) with \(l\ge16\). Indeed its squared
dual sum is at least 58, and the right side of (13) at \(3/4\)
is less than \(1-10^{-4}-\sqrt{3/58}\). Thus at most one such
component is possible.

The [checker](../../scripts/check_nearest_gap.py) checks the scalar
bounds and transfers the nine rational prefix inequalities.
The argument still leaves smaller components, other types and the
larger values of \(A\) open.
