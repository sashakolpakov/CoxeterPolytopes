# Three supporting components of rank at least three in dimension 57

This proposed refinement first treats a face whose three supporting components are the entire white diagram and whose corners all have a connected finite vertex diagram. The last section extends the argument to three fixed supporting components in a proper host. The accepted dimension bound does not use these inequalities.

Write $n=57$ and let the three white ranks be at least three. At every corner the native tree is $A_n,B_n$ or $D_n$. Deleting the two marked nodes from such a tree and obtaining exactly three white components forces both marks to be nonadjacent nodes of degree two. Indeed deleting the $D$ fork leaves at least one isolated leaf even after a second deletion. A leaf or a pair of adjacent degree-two nodes would leave at most two pieces. Removing the inner node of a $B$ double bond would leave a singleton. Thus marks are simple bridges between white components, along the path or the long stem. At each corner the two distinct bridges share exactly one white component, a path of type $A$ met at opposite tips.

Use simple roots of square two. For an admissible attachment $i$ to a white component $T$, put $\delta_i=1-(G_T^{-1})_{ii}$. At an ordinary $A_r$ tip put $p=1/(r+1)$, so $\delta_i=p\le1/4$. At the middle of $A_3$ one has $\delta_i=0$. This attachment occurs when cutting the stem just before a $D$ fork. The other allowed tips are the end opposite the double bond of $B$, or a long-arm tip of $D$, with $\delta_i=0$. In $D_4$ any leaf can be used in different completions. These are all admissible attachments by the preceding path description. A middle attachment to $A_3$ is terminal: consecutive bridges share a path with two opposite ordinary tips. Projection off the white normals gives each bridge $i$ squared length $\alpha_i$ equal to the sum of its two $\delta$'s, and consecutive bridges have inner product $-p$ for their common white path.

For two allowed attachments $i,j$ on $T$, put $k=(G_T^{-1})_{ij}$. Then $2k\ge\delta_i+\delta_j$, with equality precisely for opposite ordinary tips on $A_r$. In fact the inverse entries on $A_r$ are $\min(i,j)(r+1-\max(i,j))/(r+1)$. On $B,D$ the permitted tip diagonal is one, and two distinct $D_4$ leaves have inverse entry $1/2$. These exhaust the cases.

Triangles use all three distinct bridge types (the three possible pairs of white components). Every component is shared by consecutive bridges and is therefore a path. The projected Gram is the weighted three-cycle Laplacian with positive weights $p$, inconsistent with the indefinite Gram of the side normals of a hyperbolic triangle.

### Quadrilaterals with two bridge types

Denote the projected normals cyclically by $a,b,c,d$. Consecutive types differ, so two types must alternate. Their shared central component is $A_m$. Bridges $a,c$ attach to the same tip there and $b,d$ to the opposite tip. Put $p=1/(m+1)$. Each opposite pair also shares the third or the second white component, respectively. With $S=a+c$, $T=b+d$, the Schur products give

$$
S^2,T^2\le4p-2,\qquad (S,T)=-4p .
$$

For example, the common central tip contributes $-(1-p)$ to $(a,c)$, and the other common component contributes $-k$. The raw opposite product is nonpositive. The bound follows from $2k\ge\delta_i+\delta_j$. When $p<1/4$ the $2\times2$ Gram of $S,T$ is negative definite, impossible in index one. At $p=1/4$ even one strict inequality gives the same contradiction. Equality requires $m=3$, zero raw opposite products and opposite ordinary tips on both outer components. Write these components as $A_s,A_t$, so that $s+t+3=n-2$.

In this remaining case, omitting the central white node $w$ of $A_3$ gives two orthogonal affine cycles. One consists of $A_s$, marks $a,c$ and their common central tip. The other consists of $A_t$, marks $b,d$ and the opposite tip. Their affine ranks $s+2$ and $t+2$ sum to $n-1$. Orthogonal future null rays coincide in signature $(n,1)$. Vinberg's cusp criterion identifies a cusp with both cycles as whole factors, and the rank sum exhausts its horospherical dimension. See Theorem 3.2, Proposition 3.2 and §4 of [Vinberg's survey](https://www.mathnet.ru/eng/rm2140).

Each of the four finite corner diagrams is a full $A_n$ path. Its $n-1$ nodes other than $w$ belong to the cusp. They define the edge connecting the finite vertex to the cusp: the common spherical subdiagram defines a one-face and both distinct endpoints satisfy its defining equalities in the closed polytope. The edge also determines the two marks at that corner. On its native path these are the nodes at distance two from the missing $w$ in the two opposite directions. Consequently each exceptional corner charges a distinct physical finite–ideal edge. The finite deletion role on that edge is $A_n-w=A_{s+2}+A_{t+2}$, with both ranks at least five.

### Quadrilaterals with three bridge types

After cycling the word, $a,c$ are the repeated type. Denote their two shared components by $A,B$ and the remaining component by $C$. Then $b$ uses $A,C$, and $d$ uses $B,C$. Both $A$ and $B$ are ordinary paths, each shared by consecutive bridges. Bridges $a,c$ meet the same tip on each. Write $q=p_A+p_B\le1/2$ and

$$
K=2|(b,d)|-\delta_{b,C}-\delta_{d,C}.
$$

Now $S^2\le4q-4$, $T^2=q-K$ and $(S,T)=-2q$. Thus $K>q/(1-q)$ implies two negative directions since the determinant is at least $4[K(1-q)-q]$.

To check this last strict inequality, a nonzero native $b,d$ product contributes at least one in magnitude, giving $K\ge2$. Otherwise the entire product comes from $C$. Ordinary opposite tips of $C=A_r$ contribute only $p_C$, too small for the strictly indefinite opposite pair: $\alpha_b=p_A+p_C$, $\alpha_d=p_B+p_C$. Strict indefiniteness of the two opposite normals after projection follows from the manuscript's lemma on opposite sides and minimal cores. The remaining possible values are as follows.

| Attachments in $C$ | $K$ |
|---|---|
| Same ordinary $A$ tip | $2-4p_C\ge1$ |
| One middle and one tip of $A_3$ | $3/4$ |
| Same middle of $A_3$, or same admissible $B,D$ tip | $2$ |
| Distinct leaves of $D_4$ | $1$ |

For $K\ge1$ and $q<1/2$ the strict inequality follows immediately. At $q=1/2$ the ranks of $A,B$ are both three, so $C$ has rank $49$ and every remaining possibility gives $K>1$. For $K=3/4$ the rank of $C$ is three, and the other two ranks sum to $52$. Convexity of $1/(r+1)$ on $3\le r\le49$ gives $q\le1/4+1/50<3/7$, which again suffices.

### Proposed incidence inequality

For a full connected native vertex the number of unordered mark pairs leaving three ranks at least three is $\binom{n-9}{2}=1128$. The ordered three ranks along its path or stem are exactly the compositions of $n-2$ into three parts of size at least three. In $D_n$ the terminal piece of size three is the two fork leaves and their center.

Write $V_C$ for the number of connected finite vertices, $R$ for the number of residual finite acute corners on faces of at least five sides, $E$ for the number of edges with exactly one connected finite endpoint, and $M$ for the number of finite–ideal edges having the $A_n$ deletion role above. Mixed small faces have at most three connected finite corners and at least two boundary sides. An edge at a simple finite endpoint has $n-1$ two-face incidences. With the exceptional cases charged as above this gives the candidate

$$
1128V_C\le R+\tfrac32(n-1)E+M .
$$

### A fixed triple in a proper spherical component

Fix any three distinct white components of ranks at least three in a common face, allowing arbitrarily many further white components. At a tagged corner require the three fixed components and the two marks to be a whole native component of rank $r\ge13$. Suppose a triangle or quadrilateral carries the tag at every corner. All spectator whites are then orthogonal to every mark and to every tagged white. They contribute zero to the projected Gram. The computations above hold with $r$ in place of $n$. In the three-type case, $q=1/2$ forces $C$ to have rank $r-8\ge5$, giving $K>1$. When $C$ has rank three, $q\le1/4+1/(r-7)\le5/12<3/7$. These are the only numerical steps that used the host's full rank $57$.

In the two-type equality case the two cycles of total affine rank $r-1$ determine the same cusp. Every spectator white normal $h$ is orthogonal to each node of the first cycle, hence to the positive null vector $u$ of that cycle. Therefore its wall contains the cusp, independently of any additional affine factors there. At every tagged corner all $n-1$ walls other than $w$ pass through this cusp. Deleting $w$ still gives the physical mixed edge, and its native $A_r$ component recovers the marks uniquely. Thus a physical mixed edge pays at most one exceptional corner over all eligible tags and ranks.

In the boundary argument of [the rank-five tagged transport](tagged_bridge_transport.py), take the tagged ranks from any subset of $13,\ldots,57$. At rank $r$, the demand becomes $\binom{r-9}{2}$ per native component. For a shared edge split of ranks $x,y$, the upper bound on retained marks is zero if $\min(x,y)<3$ and otherwise $(x-6)_++(y-6)_+$. Indeed the retained mark must cut one part into two pieces of ranks at least three; the $A,B,D$ path and stem descriptions give this count. The same boundary and residual allowances apply with those weights and thresholds. Add one unit of allowance for each actual finite–ideal edge whose active deletion is in an $A_r$ component of one of the selected ranks and leaves two paths of ranks at least five. This supplies precisely the additional exceptional case permitted by the weaker rank threshold.
