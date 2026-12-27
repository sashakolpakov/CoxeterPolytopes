# Finite replacements in a continuation

The [next-edge disjunction](turn_projection.md) is taken over
all contacts of the new wall with the retained \(n-1\) incident
normals of the original chamber. The following two consequences
use the same data, centre and LP as that comparison.

## A necessary test for the retained contacts

For each possible replacement, take the graph on the retained
normals and the proposed new one. Keep a bond only if the lower
endpoint of its contact interval is positive. Give it order at
least three. Raise the order to four, five, or six only when the
lower endpoint is strictly above the upper bound for the cosine
at the preceding order. These tests refer to the unprojected
unit normals.

The symmetric matrix of nonnegative edge weights is entrywise
no larger than the true one. The latter has largest eigenvalue
less than one because the true Gram is positive definite. Testing
the former on a nonnegative top eigenvector shows that it too
has largest eigenvalue less than one. In particular the graph
with all retained bonds temporarily simple is a union of finite
\(A,D,E\) diagrams. This can be tested by the
[arm calculation](linear_program.md#descending-two-dimensions).

A component with a multiple bond and at least three nodes must
be a path. In the finite classification the possibilities are
\(B_j,F_4,H_3,H_4\). There is a single multiple bond. For order
five it is terminal and there are at most four nodes. For order
four it is terminal or the middle edge of a four-node path.
An order at least six requires a two-node component. It suffices
to check the component containing the new node. The
[implementation](continuation_lp.hpp) only discards a proposed
replacement when these necessary tests fail.

## One point before a possible endpoint

Let \(z\in[l,h]\) enclose the hyperbolic secant of an actual step
from \(q\) in direction \(-U_i\). For \(h<1\) the subsegment of
length \(\operatorname{arcosh}(1/h)\) is contained in the actual
edge. Thus
\[
              F(q)-\sqrt{1-h^2}F(U_i)\le h .
\]
For a marked maximum require the step to retain the mark and
use the normalization on that facet. The same point belongs to
the facet. This proof checks all original walls at once by
containment of the edge. It also explains why the two coefficients
can use the same endpoint of the interval.

In addition, when only one of two known closers has a continuous
distance, the [split routine](split.hpp) may put a pivot between
the possible distance intervals for successive contact labels.
It visits both closed children, with no interval deleted by this
choice. The actual entry tests and the treatment of the whole
infinite label tail are unchanged.

The [positive control](../../../results/compact_cwgale5_20261225.json)
tests both actual farthest vertices in the eight-dimensional
example. For each it retains all 328 directed edges in the
continuation calculation. The additional spherical check rejects
1,782 of 11,886 proposed alternatives at each centre. This
calibration alone gives no higher-dimensional exclusion.
