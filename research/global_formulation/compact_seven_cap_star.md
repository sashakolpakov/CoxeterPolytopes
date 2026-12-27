# A finite vertex across two edges of a transverse mark

Fix a marked vertex \(v\) in \(\mathbb H^9\) with the nine incident unit outward normals \(\nu_i\) of \(D_6+3A_1\). The \(D_6\) chain starts \(0,1,2,3\), and nodes 4 and 5 attach to 3. The three singleton nodes are 6, 7 and 8. Write \(G=(\nu_i\cdot\nu_j)\), \(C=G^{-1}\), and \(d_i=-\sum_j C_{ij}\nu_j/\sqrt{C_{ii}}\). A specific set of proposed additional normals is

\[
w_i=s_i v+c_i d_i,\qquad c_i^2=1+s_i^2,\qquad
i\in\{0,2,4,5,6,7,8\}.
\]

Take positive square roots, with \(s_0^2=s_7^2=s_8^2=\sqrt2/2\), \(s_6^2=\sqrt2/4\) and \(s_2^2=s_4^2=s_5^2=2+3\sqrt2/2\). Their mutual products satisfy \(-w_i\cdot w_j=s_i s_j-c_i c_j C_{ij}/\sqrt{C_{ii}C_{jj}}\). The checker classifies each pair by an identity in \(\mathbb Q(\sqrt2)\), squaring after checking signs. All sixteen halfspaces contain an open set obtained by moving \(v\) slightly into the old chamber. The resulting finite vertices test the two proposed diameter lines. A hypothetical compact polytope with this vertex link can have different closing normals.

## The compulsory corner

Only the old and new walls on axes 7 and 8 matter for the opposite corner in the two-dimensional face through \(v\). In the Klein model based at \(v\), put \(x=t d_7+t d_8\), with \(t=s_7/c_7=s_8/c_8=\sqrt{\sqrt2-1}\). The two new support equations hold since the singleton directions are orthogonal. Its squared Klein norm is \(2t^2<1\). The corresponding hyperboloid vector is \(V=(v+x)/\sqrt{1-2t^2}\), and its time coefficient is \(1+\sqrt2\) because \(1-2t^2=(\sqrt2-1)^2\). In this face \(v\) is a right-angle corner and the angle between the two new mirrors is \(\pi/4\).

The seven old walls other than 7 and 8 together with \(w_7,w_8\) have positive definite Gram of type \(D_6+A_1+I_2(4)\). This proves the corner persists upon adjoining any Coxeter walls that keep those nine walls as facets. Indeed, project a future timelike interior point orthogonally off the nine normals. Their Gram is a positive-definite matrix with nonpositive off-diagonal entries, so its inverse is entrywise nonnegative. The projection adds a nonnegative combination of the nine normals. Its product with each other wall stays strictly negative, and the projected vector stays future timelike. Normalization gives their unique finite vertex. This argument applies also to the other rank-nine elliptic supports checked below.

## Vertex and tube tests

The checker examines all \(\binom{16}{9}=11{,}440\) choices. Finite vertices have elliptic supports, since the normals at a finite vertex lie in a positive-definite space and their Coxeter chamber is simple. A dotted pair or a cycle excludes ellipticity. An order-eight edge with any third adjacent node has an indefinite three-node principal submatrix since \(\cos^2(\pi/8)+1/4>1\). On the remaining forests, leaf elimination using rational squared cosines certifies positive definiteness exactly.

For a support, let \(J\) be the old walls released and \(I\) the set of new axes entering. Put \(y_j=-\nu_j\cdot x\) and \(y_j=0\) off \(J\). The unique intersection solves

\[
 C_{I,J}y_J=(\sqrt{C_{ii}}s_i/c_i)_{i\in I},\qquad
 V=(v-\sum_i(Cy)_i\nu_i)/\sqrt{1-y^TCy}.
\]

Every inactive wall is checked strictly by rational outer enclosures, as is the timelike norm. The finite adjacent vertices correspond to exiting axes 0,1,2,4,5,6,7,8. On axis 1 the first facet encountered is \(w_0\). Axis 3 has no finite exit among these normals because \(C_{3i}^2/(C_{33}C_{ii})\leq s_i^2/c_i^2\) for every closing mirror.

The two mark laws 11 and 601 use \(r=1/10000, a=(1+r)/2, t_0=(1-r)/2\). Write \(p=(av-\sum X_i\nu_i)/r\), \(q=(av-\sum Y_i\nu_i)/r\). The \(D_6\) components of \(GX,GY\) are identical. For law 11 there is a single nonzero entry \(3t_0/11\) at node 3. Law 601 has entries \(66t_0/601,132t_0/601\) at nodes 1 and 3. The common singleton mean has magnitude \(7t_0/11\) or \(367t_0/601\), respectively, in the direction \((47,60,60)/97\). The two orthogonal signed singleton error directions have length \(\sqrt{r(1-r)}\), as in the three-singleton checker. The \(601\) norm identity is \(396^2+264^2+367^2=601^2\). These formulas give \(-p\cdot q=1/r\) and \(p^2=q^2=-1\).

Put \(a_V=-r p\cdot V=(a-X^T y)/\sqrt{1-y^TCy}\), and define \(b_V\) using \(Y\). Orthogonal projection to the timelike plane of \(p,q\) gives the exact transverse test

\[
 2a^2(1-r)-[2a_Vb_V-r(a_V^2+b_V^2)]\geq0.
\]

A negative value means that \(V\) is farther from the complete diameter line than the marked \(v\). The receipt classifies every finite vertex for all eight signed/exchanged atoms of each law and checks endpoint containment and diameter independently. A violated corner rules out this marked realization of the prescribed mirrors. A uniform new model row would have to condition on the two actual entering walls or cover the other allowed contacts.

## A forced mirror on the earlier mark

Keep the three proposed singleton walls in law 11, and consider any first closing wall on axis 0 of a compact chamber with this transverse maximum. Write its normal \(w=dv+u\), \(d>0\), and its old contact cosines \(\beta_j=-w\cdot\nu_j\geq0\). Its foot need not lie on the edge, but \(d\leq\sinh L\) for the actual edge length \(L\). Along axis 0 the endpoint directions agree. If \(f=X_0/(a\sqrt{C_{00}})\), the tube test requires \(\tanh L\leq 2f/(1+f^2)\), hence \(d<23/25\). Against wall 6 the contact is \(d s_6-c_6\beta_6\geq0\), forcing \(\beta_6=0\) as its least possible positive value is \(1/2\). Consequently \(0<d s_6<1/\sqrt2\), so \(d s_6=1/2\). Against walls 7 and 8, a positive old cosine could then only equal \(1/2\), but \(d s_7-c_7/2\) lies strictly between zero and \(1/2\). Thus \(\beta_7=\beta_8=0\).

The residual norm is \(\beta^TC\beta=1+d^2=1+1/\sqrt2<7/4\). Two nonzero \(D_6\) contacts cost at least \(\min_{i<j}(C_{ii}+2C_{ij}+C_{jj})/4\geq7/4\). For a single positive contact, the candidate square \((1+d^2)/C_{ii}\) is an allowed squared cosine only at node 0, with label 8. This recovers \(w_0\) uniquely. Its additional adjacent vertex on axis 1 lies beyond the tube for law 11. The square-corner test uses fewer fixed mirrors and also tests the separate 601 law.
