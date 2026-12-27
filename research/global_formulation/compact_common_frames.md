# Using the two full Gram frames on a short diameter

Work in compact dimension nine with the [selected diameter pair](compact_diameter_pair.md).
Suppose that both links have type \(D_9\), write \(d=\cosh\Delta\),
and assume \(d^2\le375/2\). We test all identifications of the
common physical normals at once, conditional on the cited geometric
bounds. This test has no hypothesis on the other walls of the polytope.

## Two resolutions of the same normals

Let \(I,J\) index the walls missing from the other end in each frame,
using [one-based stem numbering](compact_d9_overlap.md), and let \(f\)
identify the shared walls. The two sets have equal size. At each end
at least one of nodes \(1,2,3\) and at least one of \(5,\ldots,9\)
must be missing by the [two support conditions](compact_mixed_overlap.md#the-two-diagrams-and-the-common-heights)
on the \(D_9\) frame alone. In fact \(X_2>.716\) excludes a constant
first four coordinates. Support on just those four coordinates would
give \(X_7\le\sqrt{4/7}\) and \(X_8,X_9\le 2/3\), contradicting
the [fork comparison](compact_second_pair.md#the-long-attachment).
The [large support argument](compact_d9_overlap.md#at-least-five-missing-nodes)
excludes five or more missing walls. Thus we need sizes 2, 3, 4.

Let \(n_i,m_j\) be the original unit normals and \(C\) the inverse
unit Gram of either ordered frame. Write
\[
 h_i=-q\cdot n_i,\qquad k_j=-p\cdot m_j,\qquad
 b_{ij}=-n_i\cdot m_j\quad(i\in I).
\]
Both heights are zero on shared indices. In row \(i\), the entries at
shared columns \(f(s)\) are \(1/2\) when \(s\) is adjacent to \(i\),
zero otherwise. The \(I\times J\) rectangle is unknown. Exactly the
same rectangle, transposed, enters the computation from the other end.

Writing \(M\) for the matrix of columns \(m_j\), the two resolutions
\(n_i=h_iq-MCb_i\), \(p=dq-MCk\) give
\[
\begin{aligned}
 d^2 &=1+h^\top Ch=1+k^\top Ck,\\
 h_i^2 &= b_i^\top Cb_i-1,\qquad
 d h_i=b_i^\top Ck,\\
 h_i h_l&=b_i^\top C b_l+
           \tfrac12\mathbf1_{\{i\sim l\}}\qquad(i\ne l).
\end{aligned}
\]
The last equality uses the product of the two physical normals at
the *same* vertex, including the case of a simple bond between them.
All sums used to bound the right sides have nonnegative coefficients
apart from the displayed constant. We also impose these identities with
the roles of the two ends reversed.

## Bounds for an entire box of contacts

* Each missing wall has a heavy contact in the rectangle. Otherwise
  the indefinite extension of the opposite frame would be simply
  laced, hence contain a forbidden affine subdiagram. The
  [height estimates](compact_d9_overlap.md#at-most-one-small-height)
  give \(h_i>1\) and \(h_i>1.72\) whenever the missing wall has a
  shared neighbor. If the row has a positive contact outside column
  1, acuteness with the opposite pure first closer gives
  \(h_i^2\ge (64/79)(2\sum_{j\le 7}b_{ij}+b_{i8}+b_{i9})^2\).
  The closer itself has no such contact.
* The [marked bound](compact_surviving_openings.md) gives
  \(h_i\le .42d\). Since \(C_{jj}\ge2\), every entry satisfies
  \(2 b_{ij}^2\le1+.42^2(375/2)\), so \(b_{ij}<4.2\).
  For a finite heavy entry the [projection onto the pair](compact_d9_second_bond_gap.md#projection-onto-the-physical-ridge)
  gives \(5h_i^2\le d^2(1-b_{ij}^2)\), using \(q\cdot m_j=0\).
  This is applied only to intervals contained in the finite heavy
  region, allowing the lower rounding of \(1/\sqrt2\).
  Parallel walls are impossible in a compact chamber.
* We use \(d>11\) from the [diameter estimate](compact_jung_contact_gap.md).
  The [first opening](compact_d9_opening_rows.md) and
  [second-axis comparison](compact_high_second_hub.md) give
  \(X_1<.786,\ .716<X_2<.917\). The fork requires \(X_7>.790\)
  or a leaf projection above \(.740\). All use
  \(X_j=(Ch)_j/(d\sqrt{C_{jj}})\).

## Exhaustion and arithmetic

The [checker](../../scripts/check_compact_common_frames.py) takes all subsets
of the requested sizes satisfying the two support conditions. It uses
the independent exchanges of the two leaves and the exchange of the
endpoints. The recursion on shared columns requires preservation of
adjacency **and** nonadjacency. The degree test only removes impossible
images. There is no presumed matching between missing nodes.

Use units of \(10^{-6}\) for contacts and heights, and integer \(2C\).
The allowed contact intervals cover \(0,1/2,\cos(\pi/m)\) for
\(m=4,5,6\), the interval \([.9,1]\) for all higher finite orders,
and \([1,4.2]\) for all dotted entries. Here \(\cos(\pi/7)>.9\),
for example by the alternating cosine series through degree six at
\(22/49>\pi/7\). The three isolated heavy values are enclosed using
integer square roots. Branching first covers the location of a heavy
entry in every row and column. In a branch on the first such entry,
all preceding entries under consideration must be zero or simple.
Subsequent splits cover the remaining intervals, including their
boundaries. A width or node limit leaves the identification unresolved.

To bound one coordinate from above in a nonnegative quadratic
form \(x^\top A x\le B\), keep all others at their lower bounds
\(z\) and increase \(z_j\) by \(u\). Then
\[
 A_{jj}u^2+2(Az)_j u\le B-z^\top A z.
\]
The code takes the floor by integer square root and division, then
adds one if substitution gives strict inequality. This gives the
ceiling of the nonnegative root. The energy and contact bounds use
this rule separately. Intersections and interval products retain
every possible solution. A complete exclusion applies only to the
requested support sizes and the stated diameter interval. It does
not change the registered SDP or a published dimension bound.
