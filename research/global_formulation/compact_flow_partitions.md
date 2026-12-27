# Joint second moments of the original wall heights

Choose the centre and farthest vertex from the [finite-radius model](compact_nine_strict.md).
For a frame of positive mass use its full partition of the wall opposite each edge.
At a single vertex exactly one group in that partition occurs. A wall closing
several edges has the same group and coordinates wherever it occurs, as in
the [wall flow construction](compact_wall_flow.md). Both remaining frames use
every edge. The parent assigns zero mass to the other 29 frames.

Write \(f_i\) for the original wall heights. For a fixed edge, let \(I_a\)
indicate the opposite belongs to group \(a\). Then \(\sum_a I_a=1\)
in this frame and \(I_aI_b=0\) for distinct groups. The parent already
records \(Q_{ik}=\int f_i f_k\), \(z_{a,i}=\int I_a f_i\) and
\(m_a=\int I_a\) on the frame. The Gram matrix of \((f_1,\ldots,f_n,(I_a)_a)\)
has blocks \(Q,Z,Z^\top,\operatorname{diag}(m_a)\). Its quadratic form
is the integral of a square for every choice of test vector.

Each group also has the parent's validated coordinate intervals.
Pick either endpoint \(v_{a,i}\) and \(w_{a,k}\) of the intervals
for heights \(i,k\). The integral of
\(\sum_a I_a(f_i-v_{a,i})(f_k-w_{a,k})\) is
\[
 Q_{ik}-\sum_a\big(w_{a,k}z_{a,i}+v_{a,i}z_{a,k}-v_{a,i}w_{a,k}m_a\big).
\]
Two lower or two upper endpoints make this nonnegative. One lower and
one upper endpoint make it nonpositive. This holds on every edge
partition simultaneously using the same \(Q\).

The new conditions use the parent variables, including the chosen centre
throughout. For an actual chamber the integrals evaluate at its single
marked vertex. Both the Gram and product conditions survive averaging
over actual chambers. All parent constraints and all 26 free feature
multipliers are retained.
