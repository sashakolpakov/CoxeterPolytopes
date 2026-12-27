# Finite supported marginal for the second edge

Let \(m,s\) be the first two moments of the normalized second-edge
projection \(x\). On the rational interval \([l,h]=[627/1000,199/200]\),
put \(v=s-m^2\). The pairs
\((l,m+v/(m-l))\) and \((m-v/(h-m),h)\), with weights fixed by their
mean \(m\), both have variance \(v\). Their fourth moments bound the
attainable fourth moment on the interval. For instance, at the upper
pair's internal node \(c\), the nonnegative polynomial
\((h-x)(x-c)^2(x+h+2c)\) has leading term \(-x^4\) and no cubic term.
It proves the maximizing property from the fixed first and second
moments. The lower pair has the same proof with the left endpoint.

If the old fourth moment lies between these values, mix the two
two-point laws with rational weights to reproduce it exactly. Otherwise
select the nearer endpoint law. Under each abscissa \(x\), use the
[transverse sphere moments](compact_isotropic_endpoint_repair.md) with
conditional mean \(kx\), variance \(V(1-x^2/E)/8\) and centered
fourth moment \(12/5\) times its squared variance. This determines
the complete Bessel moment registry and its localizers and preserves
every inherited moment of degree at most two.

Releasing the second wall gives the complementary face energy
\(z=E-x^2\). Its second moment is set to \(E^2-2E\mathbb E[x^2]
+\mathbb E[x^4]\). Check the tube inequality directly at every new
abscissa. For the seventh edge use the midpoint of the [certified sharp
fourth-moment envelope](compact_axial_fourth_envelope.md). This value
comes from the equal mixture of the two extremal moment laws. Convert
it back to the squared complementary face energy by the corresponding
inverse-Gram diagonal. Check all 18 envelopes and the original
averaged tube inequality on the changed seventh-edge coordinate.

These are marginal constructions. The archived 52 axial vectors yield
the previous seventh-edge fourth moment, so they cannot realize the
updated one. Feasibility of the full frozen relaxation is tested by
exact substitution of the assembled moment vector.
