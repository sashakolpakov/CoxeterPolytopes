# Review of the compressed all-numberings radius inequalities

Reviewed the [geometric lift](compact_all_label_radius.md), [row construction](compact_all_label_radius.py) and [registration and witness replay](../../scripts/register_compact_all_label_radius.py) at the following SHA-256 digests, respectively.

~~~
9b7f93a933cc0507458871dfa0e4a724b06592015262b87740686785a363075a
48cddd14586125b6506cd056662271c8d35518c36794c467a0b3fce656646340
fc4ddbb06cc45656d6135234d85dfd7b681994498c0193e257c0b111403a3b56
~~~

For any fixed numbered spherical \(D_6+3A_1\), the five target magnitudes are \(1/2\). The off-pattern term \(200\sum(C_{ij}-C^*_{ij})^2\) pays at least two on every differing spherical Gram, since the positive Coxeter gaps above and below \(1/2\) exceed \(1/10\). The true Lorentz identity \(rW=2ab-r(a^2+b^2+1-u)\) gives \(rW\le2\). On matching Grams it is the radius theorem that supplies the inequality. Expansion gives mass coefficient \(250\), square coefficient \(200\), and five linear coefficients \(-200\) in the existing moments. The terms involving \(r,ru,rW\) use the original ordering and are unchanged by endpoint exchange.

The trivalent node is unique. The unordered three vertices in its long arm can be chosen in \(\binom83\) ways, and their six orders give distinct paths. Independently the two short tips can be any unordered pair among the other five vertices. Hence the 504 groups contain each of the 30,240 numbered diagrams exactly once. The independent injection enumeration has multiplicity two from exchange of the short tips. In one group the inequalities on the path variable impose its six lower bounds and ten upper bounds. Their feasibility is equivalent to every sum from the six-by-ten Cartesian product being bounded by the same total. For arbitrary mixtures the peak must be chosen after taking the individual path expectations; this agrees with the implementation.

The three cell totals, 1,512 peaks and 24,192 scalar rows therefore encode all 90,720 literal rows exactly. The registration code compares the projected minima with direct enumeration on the old point, checks all old model objects for retention, and replays each proposed extended point against the original frozen child. The H8 control tests the Lorentz identity and location of the feet on its actual diameter segment. Its role does not require applying the rank-nine exclusion to dimension eight. I found no discrepancy between the equations, compression and geometric family scope.
