# Sharing the two endpoint masses when an edge has no triangle

Keep the whole [common census](compact_angular_census.md),
including the squared lengths and the side matrices. On edges
outside triangles whose exchanged walls meet, use the
[admissible pairing relation](compact_angular_strips.md).
A disjoint exchange keeps its previous constraints, with all
distances allowed.

## Reversal

Fix a directed marked template and its reverse. Let \(t\) run
over possible rooted components at one end, \(u\) at the other
end. Write \(B_t\) for the possible partners of \(t\). Denote
the three observations of the two parts of the matching table
by \(z_t,x_t,y_t\) and \(z'_u,x'_u,y'_u\). For every set \(B\)
of partner types one has
\[
   \sum_{t:B_t\subseteq B}(z_t,x_t,y_t)
             \ \le\ \sum_{u\in B}(z'_u,y'_u,x'_u)
\]
coordinatewise. Indeed each occurrence on the left has exactly
one reverse with the same measurements in this order. This
includes the case of a template isomorphic to its reverse.
Use the empty set and each individual neighborhood for \(B\).
This requires no additional variables.

## Distance costs

For a possible pair let \(\ell_{tu}\le\cosh^2 L\le h_{tu}\)
with an infinite upper end allowed. At a single edge put
\(x=z\sinh^2 v,\ y=z\sinh^2 w\), where \(v+w=L\). For any
positive \(a,b\),
\[
 a x+b y\ge C(\ell_{tu},a,b)z,\qquad
 C(\ell,a,b)=\frac{\sqrt{(a+b)^2+4ab(\ell-1)}-a-b}{2}.
\]
Indeed \(a\cosh(2v)+b\cosh(2w)\) is at least
\(\sqrt{a^2+b^2+2ab\cosh(2L)}\), by expansion of the square.
Use ratios \(1,3,1/3\) on each row with its smallest lower
end. Use also \(x+y\le (h-1)z\) with the largest upper end
in that row when finite. The squared tangent observation in
the [length comparison](compact_angular_speed.md) is at least
\((1-1/\ell)(z+x)\) with the row lower end \(\ell\).

There is also a joint use of the costs on the two sides.
For positive \(a_t,b_u\) choose any numbers \(\alpha_t,\beta_u\)
with
\[
      \alpha_t+\beta_u\le C(\ell_{tu},a_t,b_u)
                         \qquad (u\in B_t).
\]
Summing the single-edge inequality over all occurrences gives
\[
    \sum_t a_t x_t+\sum_u b_u x'_u
       \ge\sum_t \alpha_t z_t+\sum_u \beta_u z'_u.
\]
The program uses constant prices or prices derived from the
inverse diagonal of the rooted component. Starting from a
trial vector on the first side, take the minimum permitted
difference on the other side and then on the first side again.
Every resulting inequality on a possible pair is checked in
rational arithmetic. The choices only supply inequalities.
All the original 26 feature coefficients remain free.
