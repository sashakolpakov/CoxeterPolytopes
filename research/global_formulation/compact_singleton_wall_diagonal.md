# A compulsory diagonal vertex rejects the three-singleton mirror configuration

In the [twelve-wall configuration](compact_three_singleton_walls.md), the two singleton mirrors \(w_7,w_8\) have identical \(s=2^{-1/4}\), \(c=\sqrt{1+s^2}\), and \(\tau=s/c=\sqrt{\sqrt2-1}\). The diagonal Klein ray
\[
 y=v+\tau(d_7+d_8)=(1-2\tau^2)v+(\tau/c)(w_7+w_8)
\]
is future timelike, with squared norm \(-(1-2\tau^2)\). The two new walls have zero product with \(y\), as do the seven retained old walls. These nine normals are independent: the new pair has positive definite two-wall Gram and is perpendicular to all the retained normals. Every further chamber wall that preserves \(v,w_7,w_8\) has nonpositive product with \(y\) by the second expression. Hence \(v_*=y/\sqrt{1-2\tau^2}\) is an actual vertex of every Coxeter completion retaining this configuration. It is the fourth vertex of the two-face on axes 7 and 8.

With equal endpoint distances \(a=b\), set \(P=X_7+X_8, Q=Y_7+Y_8\). Write \(D(z)=\sinh^2 d(z,pq)\) for distance to the complete diameter line. Orthogonal Lorentz projection gives
\[
 D(v_*)-D(v)=\frac{\tau}{r(1-r^2)(1-2\tau^2)}
 \left[\tau\{4a^2(1-r)+2PQ-r(P^2+Q^2)\}
                   -2a(1-r)(P+Q)\right].
\]
For example, expand the projection of \(y=v+x\) with \(x=\tau(d_7+d_8)\), using \(x^2=2\tau^2\), \(r p\cdot x=\tau P\) and \(r q\cdot x=\tau Q\). Normalize the resulting squared norm by \(1-2\tau^2\).

In the two proposed signed laws with singleton basis of denominator 97, \(P,Q\) each have mean \(m=120\alpha t/97\), where \(\alpha=7/11\) or \(367/601\). Each differs from \(m\) by at most \(47\sqrt{r(1-r)}/97\). Direct rational bounds give the bracket strictly larger than \(1/30\) and \(D(v_*)-D(v)>1100\) in each of the eight atoms of each law. The adjacent edges individually satisfy the comparison, whereas their shared diagonal violates it.

There is a moment-level obstruction for these *specified joint* closers. The bracket has degree at most two in \(P,Q\) once \(r,a,b\) are fixed. Zero variances certify these three fixed values in the marked SDP witnesses. The checker uses the literal first moments, both second moments and the mixed moment when the corresponding complete witness is available. The positive expected violation excludes every representation of that same mark in which both of these prescribed closing mirrors are present almost surely. Other closing lengths, normals or joint branch probabilities are separate geometric possibilities. [Exact diagonal checker](../../scripts/check_compact_singleton_wall_diagonal.py)
