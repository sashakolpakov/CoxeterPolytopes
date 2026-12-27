# All eight lateral speeds on one marked \(E_8+A_1\) star

Use the [marked edge bounds](compact_half_edge_support.md) in scalar component order. If \(l_i\le w_i=\tanh(L_i/2)\le u_i\), monotonicity gives

\[
 a_i=\frac{2l_i}{1+l_i^2}\le t_i=\tanh L_i\le b_i=\frac{2u_i}{1+u_i^2}.
\]

Set \(y_i=(t_i-a_i)/(b_i-a_i)\). The original eight first moments and 28 mixed second moments, together with the type mass, determine the integrals of \(1,y_i,y_i y_j\) for \(i<j\). All eight coordinates belong to one and the same marked occurrence.

For any \(y\in[0,1]^8\), conditionally draw eight independent Bernoulli variables with success probabilities \(y_i\). The conditional weight at \(\epsilon\in\{0,1\}^8\) is the product of \(y_i\) on the one bits and \(1-y_i\) on the zero bits. It sums to one. The conditional expectation of \(\epsilon_i\) equals \(y_i\), and the conditional expectation of \(\epsilon_i\epsilon_j\) equals \(y_i y_j\) for distinct indices. Integrating these 256 weights proves that the 37 measured moments must be a nonnegative combination of the 256 Boolean moment columns. Conversely, any such combination gives a probability measure on the speed box with exactly these means and distinct-pair moments when the type mass is one. The square moment of a single speed and the hyperbolic angle restrictions require further comparisons.

The [fixed-point checker](../../scripts/check_compact_e8_boolean_speeds.py) first verifies the Bernoulli identities on an exact interior point and reports any negative two-coordinate cell mass. For a positive certificate it solves for at most 37 weights over the rationals and substitutes them in all 37 equations. For a negative certificate it exhibits a rational multilinear quadratic with nonnegative values on **every** corner and strictly negative measured integral. The same polynomial is nonnegative throughout the box by the Bernoulli representation. Its expanded row in the original scalar coordinates uses \(N_{E_8}\) for the constant and therefore applies also to a mixed endpoint occupation. The numerical LP only proposes columns or a direction. An inconclusive proposal gives no conclusion about the model.
