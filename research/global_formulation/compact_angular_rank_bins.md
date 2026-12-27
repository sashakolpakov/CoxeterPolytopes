# Keeping the two component prices together

Use the [rank-one test](compact_angular_schur.md). A component
with a small coefficient \(A_T\) of the squared height and a
component with a large inverse quadratic \(b_T\) could be
different. It helps to keep a lower estimate of the first
coefficient during the recurrence for the second.

Take a common rational offset \(u\), a positive integer \(B\),
and attach the integer
\[
                   w_T=\lfloor B(A_T-u)\rfloor
\]
to every component. An admissible collection with \(c\) members
and total integer weight \(w\) has \(A\ge cu+w/B\). Use the
rounded lower value \(A_0\) of this estimate in the matrices
\(P_T\) for this value of \(w\).

Compute all reachable triples of count, rank and integer weight,
starting with rank zero and requiring the first addition to be
of the largest rank. At every step the new rank must permit
completion by ranks between one and this largest rank. For
each final weight \(w\), work backward from the resulting
triple. Give the last state value zero and all preceding
states the maximum over possible next components of the value
at the next state plus \(b_T\), evaluated with the fixed
\(A_0\). Use only transitions that reach the chosen terminal
state. Induction gives the largest such sum starting at the
empty state for this final weight.

For a successful test all \(A_0\) must be positive and all
required matrices must pass the same positive pivot test.
Then all initial values must be at most one, by the same
Cauchy comparison. The [checker](../../scripts/check_compact_angular_rank_bins.py)
covers every type and count in the simply laced scope. Its
prices have to agree on the chamber as in the original test.
A failed comparison is inconclusive.
