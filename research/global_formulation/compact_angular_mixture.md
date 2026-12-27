# A single linear combination with unknown contacts

Use the hypotheses and notation of the
[quadratic maximum](compact_angular_quadratic.md).
For now all meeting labels are two and three.
Within one component \(T\) of rank at least two we have
one vector \(y\ge0\) with \(y^\top G^{-1}y\le1\).
For each node \(i\) there is a contact \(a_i\) for which
\[
                         W_{i,a_i}y\ge1 .
\]
To obtain \(W\), divide the vector \(v\) from the quadratic
comparison by \(\sqrt{g_T}\). This is positive since the dotted
contact has been reduced to one and \(C_{ii}>1\).
Round all coordinates up. An isolated direction can be
given zero charge.

## Centre the comparison at a reference choice

Give each direction a nonnegative weight \(s_i\), with
\(S=\sum s_i>0\). At \(i\) mark the row \(w_i\) with no
additional contact. Its existence among the tests is all
that is needed. Put
\[
 V=\sum_i s_i w_i,\qquad
 D_{ia}=s_i(W_{ia}-w_i),\qquad
 [u,v]=uGv^\top.
\]
For each ordered pair, compute
\(m_{iaj}=\max_b [D_{ia},D_{jb}]\).
We have
\[
 \left[\sum_i s_i W_{i,a_i},\sum_i s_i W_{i,a_i}\right]
 \le [V,V]+\sum_i\max_a
 \left(2[V,D_{ia}]+[D_{ia},D_{ia}]+\sum_{j\ne i}m_{iaj}\right)
 =:U .
\]
This follows by expanding the square, then forgetting first
the contact at the other end and then the contact at the
current node. In particular no individual mixed product has
been assumed nonnegative. Even when no reference contact can
occur, this estimate holds.

One can improve this bound by charging arbitrary functions
\(b_{ij}(a),b_{ji}(b)\) to the two ends of a pair provided
\[
           2[D_{ia},D_{jb}]\le b_{ij}(a)+b_{ji}(b)
           \quad\text{for every }a,b .
\]
For example, let \(L(a),R(b)\) be the two endpoint expressions
with their current pair prices subtracted. Use integer units.
Form \(q(a,b)=L(a)+2[D_{ia},D_{jb}]+R(b)\). Take as new totals
at these endpoints \(\lceil\max_b q(a,b)/2\rceil\) and
\(\lfloor\max_a q(a,b)/2\rfloor\). Their sum is at least \(q(a,b)\)
for every \(a,b\). Subtract \(L,R\) respectively for the new pair
prices. The sum of the two maximum totals is exactly \(\max q\),
which cannot exceed the previous sum. All such inequalities are
checked on the original arrays.

The resulting row is \(y^\top G^{-1}y\ge S^2/U\) by Cauchy.
Equality is not assumed. Thus the weights can be proposed from the
reference rows alone. Their effect is measured against all the
contacts. The [checker](../../scripts/check_compact_angular_mixture.py)
uses integer weights, rounds all normalized rows onto one integer
grid and uses \(2G\), an integer matrix. Only the trial weights
use decimal approximations. As in the quadratic comparison, energy
on the other components requires the same rescaling before applying
the rank recurrence. No result about meeting labels greater than
three is obtained by this calculation. Independent review is pending.
