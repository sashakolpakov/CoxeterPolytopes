# An empty interval in the tilted second-edge length law

At a marked \(D_9\) diameter endpoint let \(T\) be the mass of second-edge occurrences whose entering wall has a nonzero transverse part, and let \(R,S\) be their integrals of \(\rho=\operatorname{sech} L\) and \(\rho^2\), respectively. These are existing conditional angle moments. The pure opening contributes zero to all three. [Coordinates of the tilted law](compact_d9_ridge_marginals.md)

On either tilted attachment the wall height at the endpoint is \(h=k\sinh L\), with \(k=\sqrt{1-u}\). Since \(h^2=4(\gamma+c)^2-k^2\), we have \(\rho=k/[2(\gamma+c)]\) for the actual contact \(\gamma=-n_2\cdot W\). This uses the same unit normal on the finite and disjoint branches. The long-tip data have \((k,c)=(1/\sqrt2,1/2)\), and the fork data have \((k,c)=(1/\sqrt8,1/4)\). [Three replacement types](compact_d9_second_disjoint_gap.md#all-possible-replacements)

Set \(l=2357/10000\), \(v=943/4000\), so \(l<v\). All finite openings have \(\gamma\ge1/\sqrt2\), and every disjoint opening has \(\gamma>1\). Hence on a fork attachment \(\rho\le1/[2\sqrt8(1/\sqrt2+1/4)]<l\). A long disjoint opening satisfies \(\gamma>1+1/26112\), so \(\rho<l\) by \(2l^2(3+2/26112)^2>1\). A long finite opening has \(\gamma<1-1/2048\), hence \(\rho>v\) by \(2v^2(3-2/2048)^2<1\). Every tilted observation lies outside \([l,v]\). [Two-sided gap in the second contact](compact_d9_second_disjoint_gap.md)

Integrating the nonnegative product \((\rho-l)(\rho-v)\) over this same tilted law yields the necessary linear row on the original coordinates

\[
 S-(l+v)R+lvT\ge0.
\]

Zero tilted mass gives equality. The rational cutoff check includes the interval endpoints and the three resulting coefficients. [Checker](../../scripts/check_compact_d9_second_disjoint_gap.py)
