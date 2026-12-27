# Twelve edges leaving the shared-wall triangular prism

At a \(D_9\) diameter endpoint in dimension nine, suppose the same wall \(w\) closes the second and third edges. The six old facets \(S=\{n_4,\ldots,n_9\}\) meet in a compact triangular prism. Its shape is fixed by the Coxeter label \(m\in\{4,5\}\) of \(n_2,w\). At two of its vertices, six actual chamber edges leave the prism in the normal directions of \(D_6\). Their common-center comparisons apply for every number of additional walls. [Shared-wall labels and edge lengths](compact_d9_shared_opening_atoms.md)

## The prism and its vertices

Use the Klein chart at the diameter endpoint \(p\), with unit Euclidean coordinates \(e_1,\ldots,e_9\). The stem normals are \((-e_i+e_{i+1})/\sqrt2\). The last two normals are \((-e_8+e_9)/\sqrt2,(-e_8-e_9)/\sqrt2\). The plane of \(S\) has coordinates \((x,y,z,0,\ldots,0)\). Write \(g=\cos(\pi/m)\), \(H=\sqrt{4g^2+4g+1/2}\), \(B=\sqrt2(g+1/2)\), \(b=1/\sqrt2\) and \(t=(2g+1)/(\sqrt2 H)\). The old \(n_1,n_2,n_3\), the pure first opposite \(w_1\), and \(w\) give the five inequalities
\[
  0\le z\le y\le x\le t,\qquad B(x+y)+bz\le H .
\]
The formula for the last one follows from the three spatial components \(B,B,b\) and time component \(H\) of \(w\). Its contact column in the old unit Gram is \((0,g,1/2,0,\ldots,0)\). The six vertices are
\[
  (0,0,0),\ (t,0,0),\ (u,u,0),\ (t,H/B-t,0),\
  (v,v,v),\ (t,s,s),
\]
where \(u=H/(2B)\), \(v=H/(2B+b)\) and \(s=(H-Bt)/(B+b)\). Equivalently, omit one wall from each of the two sets \(\{n_1,w_1\}\) and \(\{n_2,n_3,w\}\). The remaining nine walls are elliptic. In the two cases where \(n_3\) is omitted together with \(n_1\) or \(w_1\), the vertex links are \(D_6+I_2(m)+A_1\) and \(D_6+B_3\) or \(D_6+H_3\), respectively. The other four cases give \(D_9\) or \(D_8+A_1\). Every one of these vertices belongs to the full chamber. Project an interior vector orthogonally off its nine-wall support and normalize. The inverse spherical Gram is nonnegative, so projection adds a nonnegative combination of the support normals and preserves every other wall inequality. The five halfspaces bound precisely the convex hull of these vertices in the face plane. Thus an additional chamber wall cannot truncate this three-face.

## A lower bound uniform over every other wall

For another wall \(u\) outside these eleven, let \(\beta_i=-u\cdot n_i\) on \(S\) and let \(C\) be the inverse unit \(D_6\) Gram. Then \(K=\beta^\top C\beta>1\). If \(K<1\), the enlarged support \(S+u\) is elliptic and defines a two-face of the prism by the same interior-point projection. Simplicity gives one extra facet per side of the three-face, and all five sides already have their extra facet. If \(K=1\), \(u_\perp=u+\sum_i(C\beta)_i n_i\) is null. This vector is nonzero since it pairs negatively with an interior point. It satisfies every chamber inequality and is future null, contradicting compactness. For \(K>1\) the same pairing makes \(u_\perp\) future timelike, of norm square \(1-K\).

At least one contact on \(D_6\) is heavy, of magnitude at least \(1/\sqrt2\). If there were two or more contacts and all were simple, join two contacts at smallest graph distance in the \(D_6\) tree. They and \(u\) give a chordless cycle of simple bonds, hence a forbidden affine diagram. With a lone simple contact, \(K=C_{ii}/4\). The diagonal is \(2,4,6,8,3,3\) from the long tip. Only the third and fourth positions can give \(K>1\). Attaching a simple leaf at the third gives two adjacent trivalent nodes, which with their two nearest off-path leaves at each end form affine \(D_5\). Attaching at the fourth gives a four-armed star containing affine \(D_4\).

Let \(V_k\) be the inward unit dual to the \(k\)-th normal of \(S\). It has product \((C\beta)_k/\sqrt{C_{kk}}\) with \(u\). At either prism vertex \(Z\) off \(n_3\), the three incident prism walls are orthogonal to \(S\). Thus \(V_k\) is the actual edge direction there on releasing that \(D_6\) facet. For the point \((Z+aV_k)/\sqrt{1-a^2}\), reverse Lorentz Cauchy gives \(-u\cdot Z\ge\sqrt{K-1}\). Consequently this point satisfies the wall inequality if
\[
  \beta^\top\!\left(C-a^2 C_{\cdot k} C_{k\cdot}/C_{kk}\right)\beta\ge1.
\]
For \(0\le a\le1\), the matrix in parentheses is entrywise nonnegative. Indeed \(C-C_{\cdot k} C_{k\cdot}/C_{kk}\) restricted off \(k\) is the inverse unit Gram of the spherical subdiagram with \(k\) deleted. Hence the test is monotone in the contacts. Six singleton lower contact vectors and 30 ordered pairs suffice. Use \(g=\cos(\pi/5)\) for a singleton at the long tip, since magnitude \(1/\sqrt2\) there gives \(K=1\); at other singletons use \(1/\sqrt2\). For the pairs use \(1/\sqrt2\) at the heavy contact and \(1/2\) at any other contact. This allows every Coxeter label and every dotted edge.

The resulting rational lower bounds on the six outgoing hyperbolic tangents, ordered as \(D_6\), are
\[
 0.485868,\quad 0.687121,\quad 0.816496,\quad
 0.707106,\quad 0.577350,\quad 0.577350 .
\]
For the five known prism walls, the first four inequalities involving \(x,y\) and the shared facet retain their signs along the edge, since \(V_k\) has zero first three components. The remaining wall \(n_3\) requires \(a(V_k)_4\le Z_3\) in hyperboloid coordinates. The checker enforces this inequality separately at each point and each label. All walls of \(S\) have the correct sign because \(V_k\) is an inward dual. [Exact checker](../../scripts/check_compact_shared_wall_prism_edges.py)

## Original-coordinate pricing

Write a compulsory unit point as \(X=c p+U\). For the opposite diameter endpoint \(q\), put \(r=\operatorname{sech}\Delta\), \(h=rq-p\), \(f_j=-h\cdot n_j\). Then \(d(q,X)\le\Delta\) gives \(h\cdot U\ge c-1\). Expand \(h\cdot U\) as a linear form in \(f\) using \(h_1=(C_{D_9}f)_1/\sqrt2\) and \(h_{i+1}=h_i-\sqrt2 f_i\) on the chain. Since the original chamber contains \(X\), \(U\) is a nonnegative combination of the inward normal negatives in this expansion. One can also take the coordinatewise maximum of zero and each computed upper coefficient, which preserves the necessary inequality on \(f\ge0\).

With \(h_M=\int_M f\) and \(a_m\) the original label masses, upper coefficient vector \(c_m\ge0\) and lower right side \(b_m\) yield \(c_m^\top h_M\ge b_m a_m\). For corresponding points on both labels one also has \(\max(c_4,c_5)^\top h_M\ge b_4a_4+b_5a_5\). The reported computation tests 56 rows, including the two far-end containment rows, with no sign failures on the repaired assignment. Its entire shared mass \(505072142087687/2250154559897956\) has label four. The twelve outward paths at each label therefore give additional two-vertex geometry while preserving feasibility at this point. [Original rational rows and slacks](../../results/compact_shared_wall_prism_edges_20261226.json) · [Execution receipt](../../results/compact_shared_wall_prism_edges_run_20261226.json)
