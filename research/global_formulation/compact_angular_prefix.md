# Comparing the first few short groups

Use the complete [contacts below one half](compact_angular_half.md)
and write \(y_i=\tanh^2L_i\). This is a bound on all the
simultaneously allowed positions. It does not assume that the
bounds on distinct edges can be attained together.

## Price the rest before adding another group

Each record \(a\) is an enclosure for one arriving wall with
some \(y_i<1/2\). Let \(b_a\) be the minimum of its lower prices
on all possible marks, decreased to \(1/2\) if necessary.
Sort the records in order of increasing \(b_a\), breaking ties
by the permanent index. Use all possible repetitions. At a
given initial segment \(S\) the candidates for the next record
must

* occur at or after the last position used,
* be permitted by every pair test with \(S\),
* avoid three compulsory simple bonds on a triangle, and
* leave enough room for their compulsory marks.

The calculation can allow extra candidates. Every future
member of the actual list must also appear among these
candidates. Thus every direction acquired by any unlisted
wall has price at least
\[
             t=\min(\{1/2\}\cup\{b_a:a\text{ still allowed}\}).
\]
For the walls in \(S\), use every compulsory mark, every optional
mark and all the estimates outside the group in the
[sorted comparison](compact_angular_order.md). In the sorted
list of mark prices allow \(n\) extra entries at \(t\). For
a list ending exactly at \(S\), use \(1/2\) in place of \(t\).

Apply the increasing functions \(\sqrt y,\ y,\ \tanh^2(L/2)\)
to the sorted lower bounds. If each sum already reaches the
corresponding best lower price among the finished lists, then
every extension can be discarded. Indeed the current comparison
is valid for every actual list beginning with \(S\), and the
best price from finished lists can only decrease. This argument
does not require any comparison of a bound at a child with the
bound at its parent. One may also stop at a fixed depth by
including the prices with \(t\) in the minimum there. This is
a relaxation covering the whole remaining family.

## Arithmetic

Each lower estimate of a squared speed uses integer units of
\(10^{-10}\), rounded down. The square roots and the function
\((1-\sqrt{1-y})/(1+\sqrt{1-y})\) are rounded down with explicit
polynomial sign checks. At a measured vertex the sorted envelope
must be below the sorted observations. For that initial segment
the [checker](../../scripts/check_compact_angular_prefix.py) also
checks all pair permissions and each exclusion of three simple
bonds, following the actual choices as far as the first
discarded segment. The traversal itself uses no optimization solver.
These inequalities address arbitrary labels in dimensions nine
and ten and await independent geometric review.
