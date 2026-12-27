# Counting mixed missing faces and testing a single connecting edge

Two rules in Felikson and Tumarkin's work apply to original wall
labels in every compact dimension. They can be imposed alongside
the [fifteen-facet determinant equations](compact_fifteen_vertex_extension.md).

**A mixed missing face.** Let \(X_A\) indicate that a set of original
walls \(A\) is a minimal nonface. Fix disjoint \(A,B\) with sizes
between three and five and with at least one of size four or five. Then
\[
 X_A+X_B-1\ \le\!
 \sum_{\substack{T\subseteq A\cup B,\ 2\le |T|\le5\\
                   T\cap A\ne\varnothing,\ T\cap B\ne\varnothing}} X_T.
\]
Indeed if \(A,B\) are missing faces their original diagrams are
Lannér. In the absence of a mixed missing face the induced diagram on
their union would realize exactly two disjoint Lannér supports. It is
admissible as a subdiagram of the chamber. This would be the 0-lifting
forbidden by Proposition 3.1, attributed there to Esselmann. Every
minimal nonspherical subset of an actual compact chamber has at most
five walls. The inequality also holds after taking a common weighted
sum of observations. Its terms must refer to the same original union.
[Definitions of liftings](https://arxiv.org/pdf/math/0510238#page=11)
· [Proposition 3.1](https://arxiv.org/pdf/math/0510238#page=13)

For example, the six-dimensional control has disjoint missing faces
\(\{6,9,10\}\) and \(\{1,2,3,4,5\}\). Their union also contains the
missing faces \(\{3,4,5,6,10\}\) and \(\{3,4,5,9,10\}\). The
eight-dimensional control has disjoint missing faces
\(\{1,2,3,4,10\}\) and \(\{5,6,7,8,9\}\). Their union contains
\(\{1,2,3,4,5\}\). [Exact missing-face lists](../../results/compact_vinberggale_examples_20261225.json)

**A determinant inequality for the connecting weight.** Suppose two
disjoint Lannér diagrams \(A,B\) have a unique nonorthogonal cross
pair \(a,b\), of Gram weight \(-z\). Write
\(\delta_A=\det G_A/\det G_{A-a}\), and similarly for \(B,b\).
The denominators are positive and both local determinants are negative.
Eliminating the two elliptic remainders leaves the matrix
\[
    \begin{pmatrix}\delta_A&-z\\-z&\delta_B\end{pmatrix}.
\]
It must have at most one negative eigenvalue, so
\(z^2\ge\delta_A\delta_B\). This rejects a proposed ordinary
label whose squared cosine is too small and gives a lower bound on the
distance weight of a proposed dotted connector. Disconnected Lannér
blocks are excluded by the same inertia argument. With multiple
cross pairs the off-diagonal Schur term has to be computed using the
full contact data. [Felikson–Tumarkin, Propositions 1.1–1.3, quoting Vinberg](https://arxiv.org/pdf/math/0510238#page=3)
