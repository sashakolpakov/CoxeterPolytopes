# Proving that a set of coordinates vanishes

The [angular LP](compact_angular_model.md) has nonnegative coordinates.
Sign propagation already forces a coordinate to vanish if it is bounded
by a sum of coordinates known to vanish. A cycle can give the same
conclusion even without a starting zero. For example, if
\(0\le x\le 2y\) and \(0\le y\le x/3\), then both vanish.
The following test uses only existing scalar rows. It also works on
an exactly reduced scalar model, in its own coordinates.

## The witness

Choose a nonempty set \(S\) of coordinates and a positive integer
\(b_i\) for each \(i\in S\). For each such \(i\), choose one homogeneous
row \(\sum_j a_j x_j\ge0\) of the input. An equation can be used in
either orientation. Require explicit positive multiples of
\(x_j\ge0\) in the input for **all** coordinates of every chosen row.
The tests for the row witnessing \(i\) are
\[
        a_i<0,\qquad \{j:a_j>0\}\subseteq S,\qquad
        \sum_{a_j>0} a_j b_j < -a_i b_i .
\]
To prove the implication, take \(i\) maximizing \(x_i/b_i\) on
\(S\) and call this maximum \(m\). If \(m>0\), then
\[
   -a_i b_i m=-a_i x_i
      \le \sum_{a_j>0}a_j x_j
      \le m\sum_{a_j>0}a_j b_j
      < -a_i b_i m .
\]
The first inequality drops other negative terms because the
corresponding variables are nonnegative. Thus \(m=0\), and every coordinate of
\(S\) vanishes on every feasible assignment. In the example
one may take \((b_x,b_y)=(5,2)\).

This argument allows the same row to witness several variables.
Each bound uses all the positive terms of that row. It requires
neither a guess of the support of a chamber nor an upper bound
on the number of faces, on a label or on a distance.

## Finding a small certificate

The [search](compact_angular_contract.py) starts with \(b_i=1\).
For each retained row having \(a_i<0\), its proposed bound on
\(b_i\) is \(\sum_{a_j>0}a_j b_j/(-a_i)\). Take the minimum of
the current value and all such bounds. Move halfway from the
current value to this minimum, simultaneously for all coordinates.
For a cycle, damping allows strict improvements on different
coordinates to persist together.

Each row giving a strict improvement is a candidate witness.
If a coordinate has no candidate, discard all uses of rows
depending positively on it. Repeat until every surviving candidate
depends only on coordinates that have candidates. Select one row
per surviving coordinate. Scale the proposed weights by a common
power of two to obtain positive integers. Check the inequalities
over the rationals, discarding any failed choice and all choices
that depend on it. The final verifier rereads the selected rows
and the sign witnesses independently of the search arithmetic.

The number of rounds, elapsed search time, row width and stored
term count limit the proposal only. The search skips constant
rows, rows touching unsigned coordinates and rows with coefficients
that cannot be represented by finite nonzero proposals. No
coefficient is omitted from a certified row. The elapsed search
budget leaves the final selection and exact checks to complete
under the enclosing watchdog. A resource stop or an empty witness
proves no obstruction and gives no completeness claim.

## Replaying and interpreting a witness

The certificate has schema `compact-angular-positive-contraction-v1`.
Coordinates are numbered from zero. Row numbers start at one,
with all inequalities first and the equations following them.
A negative row number reverses an equation. The `bounds` list
stores \([i,b_i,\text{signed row}]\). The `units` list stores
\([j,\text{positive sign row}]\) for exactly the union of the
chosen row supports. The caller binds the input digest, ordering,
inequality count and cap index. Replay uses that same input.

On the original variables a forced zero on a
[mandatory positive observation](compact_angular_positive.md)
would exclude a chamber, subject to the geometric inputs. For a
mandatory sum every summand must vanish to reach that conclusion.
A certificate in reduced coordinates requires the exact reduction
and reconstruction map to interpret it on the original observations.
In either case, zeros already implied by previous reductions may
reappear. Counting them again gives no further reduction. This
test leaves the scientific input, including all feature equations,
unchanged. It supplies neither a presolve fixed point nor permission
to run a solver.
