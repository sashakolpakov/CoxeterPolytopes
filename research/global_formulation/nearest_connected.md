# Connected finite diagrams under the nearest-wall normalization

This is a conditional geometric argument for the finite branch of the
uncapped nearest-wall comparison. The choice of the maximizing vertex
and the direction inequalities are inputs. The proof below uses no wall
catalogue or numerical optimization. Independent review is pending.

## Statement and inputs

Let \(p\) be a finite vertex in dimension \(n\ge22\), with outward
unit incident normals \(f_i\), Gram matrix \(G\), inverse \(C\), dual
basis \(\omega_i\), \(d_i=\sqrt{C_{ii}}\) and \(u_i=\omega_i/d_i\).
Write the original interior point as \(z=E(p-x)\) in the hyperboloid
model, so \(x\in p^\perp\), \(\|x\|<1\), and put \(y_i=x\cdot u_i\).
All projections below use this same \(x\).

Choose a wall missing \(p\) which minimizes the negative pairing with
\(p\) among **all** missing walls. Its unit normal has the form
\[
 a=Ap-v,\qquad A=\delta(p)>0,\qquad
 v=\sum_i\beta_i\omega_i,\qquad
 M=\|v\|^2=\beta^\top C\beta=1+A^2.
\]
Here \(\beta_i=-\langle a,f_i\rangle\) is zero, a cosine
\(\cos(\pi/m)\) for an integer \(m\ge3\), or at least one.
Set \(b_i=v\cdot u_i\) and \(I=\{i:b_i\ge A\}\), including equality.
Assume the following inequalities from the nearest-wall comparison.
\[
 y_i\ge 1-\frac1{A d_i}\quad\text{for every }i,\qquad
 A y_i\ge b_i\quad(i\notin I),\qquad
 \sum_{i\in I}\beta_i>1 .
\]
Under these assumptions the diagram at \(p\) cannot be connected.
In this rank range the connected elliptic types are \(A_n,B_n,D_n\).

Two consequences will be useful. Deleting index \(i\) gives the cost
\[
 F_i=\beta_{-i}^{\top}G_{-i,-i}^{-1}\beta_{-i}=M-b_i^2,
 \qquad i\in I\ \Longleftrightarrow\ F_i\le1.
\]
Indeed the expression on the left is the squared norm of the
projection of \(v\) onto \(u_i^\perp\), spanned by the retained normals.
Also \(b_i\ge0\) because every elliptic inverse Gram matrix here is
entrywise nonnegative. This follows by expanding the inverse in powers
of the nonnegative matrix \(\mathrm{Id}-G\), whose spectral radius is less than
one by symmetry, nonnegativity and positive definiteness of \(G\).

We also have
\[
                  \beta_I^\top G_{II}^{-1}\beta_I>1.             \tag{1}
\]
In fact let \(J\) be the complement of \(I\) and project \(v\) onto
the span of the \(u_j\) for \(j\in J\). The projection \(V\) is
\(v-\sum_{i\in I}(G_{II}^{-1}\beta_I)_i f_i\). In the dual basis
its coefficients on \(J\) are
\(\beta_J-G_{JI}G_{II}^{-1}\beta_I\ge0\), with the other coefficients
zero. Thus \(A x\cdot V\ge v\cdot V=\|V\|^2\). Since \(\|x\|<1\),
we get \(\|V\|^2<A^2\), also when \(V=0\). Subtracting from \(M\)
proves (1). Enlarging \(I\) can only increase the left side, since it
is the squared norm of the projection onto the corresponding normals.

For lower bounds on prefix sums we use one elementary LP calculation.
If \(\sum_{j\le i}x_j\ge\sum_{j\le i}h_j\) for \(1\le i\le r\),
where \(h_1\ge\cdots\ge h_r\ge0\), multiply by \(h_i-h_{i+1}\)
with \(h_{r+1}=0\) and sum. This gives \(x\cdot h\ge\|h\|^2\),
so the sum of the first \(r\) squares is at least \(\|h\|^2\).

## Types \(B_n\) and \(D_n\)

Use an orthonormal basis \(\epsilon_1,\ldots,\epsilon_n\), and write
\(T_i=\epsilon_1+\cdots+\epsilon_i\). Take
\(f_i=(\epsilon_i-\epsilon_{i+1})/\sqrt2\) for \(i<n\).
The last normal is \(\epsilon_n\) in type \(B\) and
\((\epsilon_{n-1}+\epsilon_n)/\sqrt2\) in type \(D\).
On the stem the duals are \(\sqrt2 T_i\), through \(n-1\) in type \(B\)
and \(n-2\) in type \(D\). The remaining duals are \(T_n\) in type
\(B\) and \((T_{n-1}\pm\epsilon_n)/\sqrt2\) in type \(D\).

If \(A\ge3/2\), then for \(1\le i\le20\) the direction inequalities
give \(x\cdot T_i\ge\sqrt i-\sqrt2/3\). Take
\(h_1=1-\sqrt2/3\) and \(h_i=\sqrt i-\sqrt{i-1}\) thereafter.
They decrease and give
\[
 \|x\|^2\ge(1-\sqrt2/3)^2+\sum_{i=2}^{20}(\sqrt i-\sqrt{i-1})^2>1.
\]
Indeed each summand is at least \(1/(4i-2)\). Grouping the indices
as \(2,3,[4,5],[6,7],[8,11],[12,15],[16,20]\), convexity of the
reciprocal gives a sum at least
\(1/6+1/10+1/8+1/12+1/9+1/13+1/14>73/100\).
The first square exceeds \(27/100\). Hence \(M<13/4\).

A terminal contact in type \(B\) costs at least \(n/4\), too much.
A fork contact in type \(D\) costs at least \(n/8\). Even one further
contact costs at least \(1/2\), and the cross terms are nonnegative.
A lone fork contact would have to exceed one and is also impossible.
Three positive stem contacts cost at least
\(2((3/2)^2+1^2+(1/2)^2)=7\). With two stem contacts their sum
must exceed one. One is therefore at least \(1/\sqrt2\), so their
cost is at least
\[
 2((1/2+1/\sqrt2)^2+1/4)=2+\sqrt2>13/4 .
\]
This leaves one contact exceeding one. Its diagonal cost forces it
to be at node 1.

Now \(v=\sqrt{1+A^2}\,\epsilon_1\) with \(A>1\), so
\(b_2=\sqrt{1+A^2}/\sqrt2<A\). The uncut comparison at 2 and the
universal comparison at 20 give
\[
 y_2+y_{20}
 \ge 1+\frac{\sqrt{1+A^{-2}}}{\sqrt2}-\frac{1}{\sqrt{40}\,A}
 \ge 1+\sqrt{1/2-1/40}
 >\sqrt{2+2/\sqrt{10}}=\|u_2+u_{20}\|.
\]
The middle inequality uses
\(a\sqrt{1+t^2}-bt\ge\sqrt{a^2-b^2}\) for \(a>b\ge0,\ t\ge0\).
This contradicts \(\|x\|<1\).

## Type \(A_n\)

Put \(N=n+1\ge23\) and realize the diagram by the same successive
differences in the zero-sum subspace of \(\mathbb R^N\). For \(i\le j\),
\[
 C_{ij}=2i(N-j)/N,\qquad
 K_{ij}=u_i\cdot u_j=\sqrt{\frac{i(N-j)}{j(N-i)}} .
\]
Indeed the dual is \(\sqrt2(T_i-iT_N/N)\). If \(A\ge\sqrt2\), then
\[
 x\cdot T_i\ge\sqrt{i(N-i)/N}-1/2 .
\]
The same bound holds for the sum of the last \(i\) coordinates with
sign reversed, by using node \(N-i\). For \(i\le6\) the right side
dominates the successive partial sums of
\((47,37,26,20,16,12)/100\). This follows by squaring at \(N=23\),
where the six partial sums are \(47,84,110,130,146,158\) in hundredths.
The two disjoint sets of six coordinates give
\(\|x\|^2\ge2\cdot5054/10000>1\). Hence \(M<3\).

### Size of the support

For fixed positive coefficients at positions \(i_1<\cdots<i_s\), the
cost
\[
 2\sum_{a,b}\beta_{i_a}\beta_{i_b}\min(i_a,i_b)
 -\frac2N\left(\sum_a i_a\beta_{i_a}\right)^2
\]
is concave in the positions on this ordered region. The first term
is linear there. With unit minimum spacing and endpoints between
1 and \(N-1\), a minimum occurs with all spare space in one gap,
including either end gap. This follows by writing the nonnegative
excess gaps as coordinates of a simplex.

Three half contacts therefore cost at least \(3-2/N\). In fact
the triples to check up to reversal are \((1,2,3)\) and
\((1,2,N-1)\), with costs \(7-18/N\) and \(3-2/N\).
Adding any contact or increasing any of the three to the next label
adds at least \((N-1)/(2N)\) just from the diagonal. Thus the only
possible support of size at least three is exactly three half contacts.
All three must lie in \(I\). Deleting either extreme leaves the other
two in one chain. Two half contacts in a chain of length \(r\ge2\)
cost at least one, with equality only at opposite ends, by the
diagonal minimum \(2r/(r+1)\) and off-diagonal minimum \(2/(r+1)\).
For indices \(i<j<k\), deletion of \(i\) forces \(j=i+1,\ k=N-1\),
while deletion of \(k\) forces \(i=1,\ j=k-1\). This is impossible.

### Two contacts at most one each

Both must lie in \(I\), and by reversal we may put the larger contact
at \(i<j\), with \(\beta_i\ge1/\sqrt2\). Adjacent positions are
impossible. With these minimum labels the cost at adjacent positions
is concave in \(i\) and is smallest at \(1,2\), since the larger
coefficient then has smaller diagonal. The minimum is
\[
 2+\sqrt2-\frac2N(1+1/\sqrt2)^2>3 .
\]
Deleting \(j\) requires \(i(j-i)/j\le1\). Since \(j-i\ge2\), either
\(i=1\) or \(i=2,\ j=4\). The latter already costs at least
\(4+2\sqrt2-2(\sqrt2+2)^2/N>3\) by the two minimum labels.

Write \(i=1,\ j=N-k\). The minimum labels give
\[
 M\ge 1+k/2-\frac{(k-\sqrt2)^2}{2N}.
\]
The right side exceeds three at both ends of \([5,N-2]\) and is
concave, so \(k\le4\). Thus \(j\ge19\), and
\(F_j=2(1-1/j)\beta_1^2\le1\) forces \(\beta_1=1/\sqrt2\).
If \(\beta_j=1/\sqrt2\) also, reversal gives \(k=1\).
Then \(F_l=2-1/l-1/(N-l)>1\) at every interior node.
Hence \(I=\{1,N-1\}\) and the cost in (1) equals one, a contradiction.

Otherwise \(\beta_j=1/2\). For \(1<l<j\),
\[
 F_l=1-1/l+\frac{k(N-l-k)}{2(N-l)} .
\]
It is concave in \(l\) and exceeds one at \(3\) and \(j-1\).
Indeed the second term after \(1-1/l\) is at least \(19/40\)
at \(3\), and is \(k/(2(k+1))\) at \(j-1\).
For \(l>j\) the diagonal terms alone give
\(F_l\ge1-1/l+j(l-j)/(2l)>1\).
Thus \(I\subseteq\{1,2,j\}\). The cost in (1) is at most
\((4/3)/2+1/4=11/12\), again impossible.

### One contact exceeding one

Its diagonal cost forces the index to be an endpoint. Reverse so
\(\beta_1>1\). If it is the sole contact, then
\[
 b_2^2=\beta_1^2(N-2)/N<A^2,\qquad
 b_2^2/(1+A^2)=(N-2)/(2(N-1)).
\]
The same two-direction argument as in type \(B\) gives
\[
 y_2+y_{N-4}\ge
 1+\sqrt{\frac{N-2}{2(N-1)}-\frac{N}{8(N-4)}}
 >\sqrt{2+2K_{2,N-4}} .
\]
For the strict step the difference inside the radical exceeds
\(3/10\) and \(K_{2,N-4}<3/20\) throughout. This contradicts
Cauchy–Schwarz.

If there is a second contact at \(j=N-k\), then
\[
 M>2+k/2-\frac{(k-2)^2}{2N}.
\]
The right side is at least three for \(2\le k\le N-2\) by concavity
and the endpoint values, so \(k=1\). Deleting 2 gives \(F_2>1\)
from the first contact alone, and
\(b_2\ge(N-1)/\sqrt{N(N-2)}>1\).
Put \(l=\lfloor N/2\rfloor\). We obtain
\[
 y_2+y_{N-3}+\tfrac12 y_l
 \ge \frac32+\frac{1-1/d_{N-3}-1/(2d_l)}{A}
 >\frac{179}{100}.
\]
Indeed \(1/d_{N-3}\le\sqrt{23/120}<438/1000\) and
\(1/(2d_l)\le\sqrt{23/1056}<148/1000\), while \(A<\sqrt2\).
But \(K_{2,N-3}<120/1000\), \(K_{2,l}<323/1000\) and
\(K_{l,N-3}<378/1000\). For the last two use
\((N-l)/l\le12/11\) and \(l/(N-l)\le1\), checking the last bound
at \(N=23\) directly. The squared norm of
\(u_2+u_{N-3}+u_l/2\) is therefore less than
\(3191/1000<(179/100)^2\), the final contradiction.

The argument rules out a connected diagram at the chosen finite
maximum under the stated inputs. Disconnected finite maxima and the
ideal alternative require their own arguments.
