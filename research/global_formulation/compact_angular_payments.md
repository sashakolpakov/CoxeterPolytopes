# Adding the third-edge length constraints without new variables

Use the same vertices, scale, groups and pairs as in
[the paired observations](compact_angular_margins.md).
Keep all the older constraints and features. Fix one of the
two domains of groups. At a vertex \(p\) write \(t_i=\tanh L_i\)
and choose one nonnegative increasing function \(f\).
We want a lower bound for the single sum
\(\sum_i f(t_i)\). For a group \(s\) let \(C_s\)
be the sum on its marks, which have known speeds. For each
unmarked axis take the [common speed lower bound](compact_angular_slope.md)
and let \(L_s\) be the sum of the resulting prices on those
axes. For a pair with record \(r=(s,t,\ldots)\), compute
\(L_r\) in the same way on the axes marked by neither group,
using both contacts. An occurrence with a lower bound of
one on a tangent is impossible. Use zero mass on it.

## One rule for any number of groups

Reduce each \(L_r\) to a possibly negative \(L'_r\) so that
every possible triple \(s,t,u\) satisfies
\[
          L'_{st}+L'_{su}+L'_{tu}\le L_s+L_t+L_u .           \tag{1}
\]
Here each pair subscript means any record for the indicated
types. It suffices to take all pairwise compatible triples whose
total number of marks does not exceed the dimension.
Occurrences may have the same type. For each possible pair of
types use the greatest \(L_r\) for this pair. For each triple
with a positive deficit in (1) charge one third of that deficit
to all three pairs. A pair pays the largest charge it receives,
which covers the deficit of every triple. Decreasing a charge
while retaining all the triple inequalities gives another
admissible choice.

The desired inequality at a single vertex is
\[
 \sum_i f(t_i) \ \ge\
       \sum_s(C_s+L_s)+\sum_{\{s,t\}}(L'_{st}-L_s-L_t).       \tag{2}
\]
For zero groups it is nonnegativity. For one or two groups it
is exactly the single or paired bound, possibly decreased.
For \(k\ge3\) groups sum (1) over triples. Each pair occurs
\(k-2\) times, each single group \(\binom{k-1}2\) times.
Consequently \(\sum L'_{st}\le (k-1)\sum L_s/2\le(k-2)\sum L_s\).
The right side of (2) is then at most the price on the marked
axes. Those sets of axes are disjoint.

## Available upper bounds

Multiply (2) by the squared vertex height \(m=H_p^2\) and
sum over vertices. The prices \(f(t)=t,t^2\) have sums
given by [turn](compact_angular_turn.md) and
[speed](compact_angular_speed.md) observations. For
\(f(t)=\min(t^2,c)\) subtract the observed surplus
\(\max(t^2-c,0)\) on all recorded groups from the speed sum.
Even groups outside the chosen domain can pay this surplus
when their marks have determined speeds.

Write \(z\) for the squared height on an edge with endpoints
\(p,q\) and \(x=H_p^2-z,\ y=H_q^2-z\). Adding the distances
to the common projection gives \(x+y\ge z(\cosh L-1)\).
It follows that
\[
 \tanh^2(L/2)(H_p^2+H_q^2)\le x+y,\qquad
                  \delta(\cosh L-1)\le x+y .
\]
Thus the sum of all squared axis heights is an upper bound
both when \(f(t)=\tanh^2(L/2)\) is charged with vertex
weight, and when \(f(t)=(\cosh L-1)/2\) is charged with
ordinary weight \(\delta\) at both ends. All directed rounding
precedes the addition and subtraction in (2). In particular
a repeated term \(L_s\) is always the same rational number.

Only rows in the existing single and paired moments are
added. The [driver](../../scripts/run_compact_angular_payments.py)
checks them on the same measured lift as the parent model.
A geometric conclusion would require exact verification and
independent review.

The measured pairs in dimension eight touch all the old
components. To exercise a nonzero untouched energy, place the
same vertex stars in a hyperplane, add its orthogonal unit
normal as one more wall and give the centre a negative height
\(-e\) in the new coordinate, with \(0<e^2<\delta\).
The old vertices and edges remain, and every observed pair
acquires an untouched component. The ordinary weight is now
\(\delta-e^2\), the common projection weight is again
\(\delta\), and every old vertex height stays fixed. The
control checks the paired common heights and transport rows
again with these weights. This wedge is only a local test.
There is no new compact chamber.
