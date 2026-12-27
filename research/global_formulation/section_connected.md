# Connected finite charts for the Part III height

[section_connected.py](section_connected.py) supplies conditional local
inequalities for terminal dimensions 22 through 25. Call `charts(work)`
after the [pinned source check](../../scripts/replay_extremal_inputs.py).
The working directory contains the extracted Part III data and the
previous serial replay of the second implementation. The generator
does no optimization. Each chart represents
\[
      u_i\cdot x\ge b_i,\qquad G_{ij}=u_i\cdot u_j,\qquad
      \|x\|^2+d\le1 .
\]
Use a single marked finite vertex \(p\) maximizing the Part III height
\(-z\cdot p/2\) against both finite vertices and normalized cusps.
In \(z=E(p-x)\) the actual slack \(d=E^{-2}\) is positive.
All directions use this same \(x\). Even a dual yielding exactly one
for the energy lower bound would suffice.

The geometric inputs are Guo, Kolpakov and Zheng, supplied
`main_2.tex`, Part III §15.1 and Appendix F. At these ranks a connected
finite diagram has type \(A,B,D\). For \(B,D\) assume the local
eliminations in the pinned `second/connected/audit.py`, including the
quadratic product cases at \(D_{22}\). Their only residual alternatives
are the two \(D_{25}\) supports interchanged by the fork symmetry.
Those eliminations are external premises of this projection.

## Whole chains

Use the contact spectrum, support bound, directional inequalities and
pair alternatives of the manuscript, with the integer conventions of
`second/chain_ref.py`. The generator reconstructs possibilities with one
to three contact sites, labels \(3,4,5,6\), and tests the projections
at both ends of each interior pair. Twice each contact lies between
consecutive multiples of \(1/S\), where \(S=10^{12}\). Schur residuals
using all contacts equal to \(1/2\) give the first rejection test.
For every remaining candidate retain all admissible endpoint cases
when choosing the lower floor. The half-angle function
\(J(t)=t/(1+\sqrt{1-t^2})\) is increasing. The implementation rounds
its argument down and the square root in its denominator up.

For adjacent directions of cosine \(k\), the default mean floor is
\((1+k)(1+k-\sqrt{2-2k})/(4k)\). An eligible wall with endpoint
floors \(a,b\) can lower it to
\(\max(a+b,(1+k)\max(a,b))/2\).
Take the minimum over the default and all possible discounts. In a
branch requiring a particular wall, impose its individual floors too
and discard only incompatible discounts using the source contact test.

Only wall identifiers in `second/chain_ref.json` select the subdivision.
No stored margin or multiplier enters a row. Given an actual vertex,
choose the first layer containing a present wall and any such wall
within it. The whole layer remains eligible for discounts until all
its charts are emitted. The last chart assumes absence of every wall
in the earlier layers and keeps **all** unassigned discounts. It has
zero individual floors. This gives coverage for any grouping of the
listed wall identifiers. The grouping needs no prior exclusion proof.

Put \(N=n+1\) and \(v_r=N{\bf1}_{[1,r]}-r{\bf1}\), \(1\le r\le n\).
The unit dual is \(v_r/\sqrt{Nr(N-r)}\). Its projection on \(x\)
is nonnegative by the chamber inequalities. Replacing its positive
scalar by
\[
       \frac{1+\lfloor S/\sqrt{Nr(N-r)}\rfloor}{S}
\]
therefore preserves each lower bound. The Gram matrix uses these
rational vectors and their arithmetic means, in order of singletons
then pairs \(r,r+1\) with \(2\le r\le n-2\). Its entries follow from
\(v_r\cdot v_s=N\min(r,s)(N-\max(r,s))\). This rounding preserves
one common system of vectors, even though the Gram matrix is singular.

## The last fork

After a possible interchange of tips the remaining supports have
additional walls labelled \(3,11,1.15,18,1.25\). Assume the local
forcing argument for walls 31 through 38, including the alternate
last wall, from Appendix F and `second/cone_ref.py`. In the time-one
chart a wall \((t,a)\) imposes \(a\cdot w\le t\). For each of the
25 active sets in entry 9 (zero based) of `partIII/cone25.json`,
solve the 25 equalities over the rationals. Check every one of the
38 inequalities and strict timelikeness.

To check the other original walls, let \(q\) be the future unit
normalization of a resulting point and \(a_i\) its 25 active normals.
The nonsingular solve makes these a basis of the Euclidean space
\(q^\perp\). Their Gram matrix \(H\) is positive definite with
nonpositive off-diagonal entries. Hence \(H^{-1}\) is entrywise
nonnegative, as follows by expanding in powers of \(I-H/c\) for
\(c\) larger than the top eigenvalue. For any other original outward
normal \(a=tq+\sum c_i a_i\), the acute-angle inequalities give
\((c_i)=H^{-1}(a_i\cdot a)\le0\). Pair with the interior point \(z\).
Since \(a\cdot z<0\), \(a_i\cdot z<0\) and \(q\cdot z<0\), we get
\(t>0\). Thus \(a\cdot q<0\) and \(q\) is an actual finite vertex.

Each point contributes its own row
\[
     w\cdot x\ge1-\sqrt{1-w\cdot w}.
\]
The right side follows by comparing the marked height with the
normalized time-one point. Both numerator and denominator of each
reduced radicand are exact squares, checked by squaring the computed
root. The matrix consists of the pairwise products of the 25 points.
Neither the final tangent vector nor its coefficients are inputs.
