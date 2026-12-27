# Counting the chamber once

Take the complete registered angular LP for a compact chamber of
dimension nine or ten. The [face counts](compact_angular_links.md)
already include a coordinate for the chamber itself. In the lift
with a single interior centre \(z\) put
\[
 M=\sum_{p\in V}(-p\cdot z)^2,\qquad
 d=\frac{-z^2}{M}>0,\qquad S_j=d\,f_{n-j}.
\]
Here \(f_i\) counts the \(i\)-faces of the chamber, including
\(f_n=1\). In particular \(S_0=d\), \(S_1=d\) times the number of
facets and \(S_n=\sigma\). The input columns are called
\(\mathtt{face\_units\_}j\). The scale can be reduced in the
relaxation. The actual chamber always permits the full scale.
These statements do not depend on a bound on the number of facets,
on the labels or on the lengths of the edges.

For the geometric question it suffices to prove \(S_0=0\).
The equation \(S_n=\#V\,S_0\) holds before taking averages, but
the number of vertices is unknown and need not be uniformly bounded.
Thus the linear relaxation may lose the implication from \(S_0=0\)
to \(S_n=0\). For example the normalized pairs \((1/N,1)\) have
limit \((0,1)\). Both objectives are worth testing.

## A smaller LP for the proof

Use the rows of the frozen input in the form \(A_i x\ge0\)
or \(A_i x=0\), setting the price of the inhomogeneous normalization
row to zero. Reserve one explicit nonnegativity row for each
coordinate. For two unit coordinate vectors \(c,t\) solve
\[
       \min b,\qquad b\ge0,\quad
       b t-c-\sum_{i\in F} y_i A_i^\top\ge0.
\]
The price \(y_i\) is nonnegative for an inequality and free for an
equation. In particular all 26 original feature prices are free.
The [search](../../scripts/solve_compact_angular_counts.py) selects
rows by the coordinates they involve. It includes count rows and
optionally the population and energy rows. Other rows may have
price zero. This is a restriction on the proofs sought, with no
restriction on the model or on which diagrams the chamber uses.
The small LP can omit comparisons whose terms are all nonnegative
multiples of nonnegative prices. Reconstruct the remainders on
these columns too.

Apply the resulting vector inequality to any \(x\) in the input.
One gets \(c^\top x\le b\,t^\top x\). To check the identity,
add the nonnegative remainder in each coordinate to the price
on its reserved row. Release the search arrays, reread the
original input and the sparse price list, and verify the signs
and the exact cancellation of every coefficient and the constant.
Each price index refers to the original scalar inequalities,
followed by the equations. The proof needs no optimum of the
smaller LP. Its dual point may fail the original constraints.

## What the comparisons imply

* With \(c^\top x=S_0\) and \(t^\top x=S_n\) or \(S_1\), a
  positive \(b\) implies a lower bound \(\lceil1/b\rceil\)
  on the number of vertices or facets respectively. A zero
  bound excludes all chambers in this fixed dimension.
* With \(S_1\) on the left and \(S_n\) on the right one obtains
  an upper bound for the ratio of facets to vertices.
* At the whole chamber the existing
  [surplus bins](compact_angular_surplus.md) have count
  \(\mathtt{link\_g\_}n\mathtt{\_}k\mathtt{\_0}\). Use this count
  on the left and \(S_0\) on the right. In an actual chamber the
  ratio is one if the number of facets is \(n+k\), and zero
  otherwise. The final bin \(k=n\) covers all \(2n\) or more
  facets. Thus a price strictly below one would exclude that
  entire bin. No arithmetic rounding of a numerical proposal
  resolves a bin.

The check works directly on the registered LP, after exact reduction
replay and conditioned preflight. A count identity does not by itself
establish geometric correctness of the parent lift. Independent
source review remains necessary.
