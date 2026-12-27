# Cubical faces in the dimension-57 incidence LP

Let \(C_d\) and \(J_d\) denote the numbers of compact and noncompact combinatorial cubical \(d\)-faces divided by the total number of two-faces. Each tesseract contributes one unit before normalization, eight cube facets and sixteen vertices.

## How cubes force tesseracts

Fix a compact cubical \(d\)-face \(F\) in a \((d+1)\)-face \(G\). If two opposite ridges of \(F\) and a third ridge have compact cubical neighbors, their opposite ridges lie in a common facet of \(G\). Each vertex of \(F\) then has its transverse edge ending in that facet. The two sets of vertices already have all their neighbors in the graph of a \((d+1)\)-cube. Consequently \(G\) is a compact cube. [Common-facet proof](cubical_ridge_growth.py)

For each compact \((d-1)\)-cube \(R\), let \(r_R\) count the compact \(d\)-cubes containing it. Each unordered pair belongs to a unique \((d+1)\)-face because the transverse link is a simplex. Within a coface other than a compact cube, each cubical facet has at most \(d\) cubical neighbors. For integers \(0\le k\le n-d\), summing \(\binom{r_R}{2}\ge k r_R-\binom{k+1}{2}\) gives

\[
 d(d+1)C_{d+1}\ge \bigl(2dk-d(n-d)/2\bigr)C_d-\binom{k+1}{2}C_{d-1}.
\]

At the previous exact positive-size assignment there must be at least 3.9847658838 compact cubes per two-face. Taking \(d=3,k=31\) gives \(12C_4\ge105C_3-496C_2\), forcing at least 3.8359011181 compact tesseracts per two-face. The same assignment sets its eight-facet four-face count to zero. Every tesseract belongs in that bin. [Exact parent-point replay](../../results/global_cubical_parent_separation_native_20261203/result.json)

## Dimension of a cubical face

The intrinsic hyperplanes of opposite facets of a finite-volume cubical face are ultraparallel. For an elliptic pair the acute-angled face intersection criterion gives a common face. For a parallel pair the sum of normalized normals gives a common ideal point in the closed chamber. Each contradicts the disjoint closures of opposite facets. Two opposite pairs cannot have all four cross dihedrals right, since that would give orthogonal indefinite planes in a space of negative index one. Hence each pair of axes has an acute crossing. [Vinberg, Hyperbolic reflection groups, §3](https://www.mathnet.ru/eng/rm2140)

Choose one acute crossing per pair of axes. For either facet of a given axis, the signs of all other axes it serves can be chosen simultaneously at a single cube vertex. Here a mark denotes a facet of the cubical face through the vertex. The supporting nodes denote ambient facets containing the entire face. At a finite vertex two marks form an acute dihedral exactly when a path in the spherical diagram joins them through supporting nodes. Indeed, in the projected Gram matrix \(D-C^\top B^{-1}C\), each connected component of the supporting spherical Gram matrix \(B\) has positive inverse entries. All off-diagonal native bonds are nonpositive, so contributions to a projected bond cannot cancel. From a fixed mark at most three other marks can be visible in this way. They are the first marks encountered along different branches of a spherical tree, which has at most three leaves.

At an ideal vertex the simplex link of the cubical face varies in one affine factor. An affine cycle gives at most two visible marks from any one mark. The only affine trees with four leaves are of type \(\widetilde D\). Seeing four requires the terminal leaves, the chosen mark on the central path, and no other mark on that path. This accounts for all marks and would give \(d=5\). For \(d\ge6\) either sign of each axis therefore serves at most three other axes, giving \(d-1\le6\). [Proof and flag counts](hypercube_direction_supply.py)

For a seven-cube, each of the two opposite facets of an axis must account for exactly three of the six other axes. Their two sets are disjoint. The same is true at the other end of each axis pair, so there is exactly one acute crossing for that pair. Its two facet signs specify one edge between signed axes. A vertex of the cube chooses one sign from each pair. Its induced graph gives the acute dihedrals at that vertex.

There are ten unordered \(3+3\) splits at each axis. Relabelling fixes the first split, leaving \(10^6\) cases. A visible graph from a native spherical tree consists of edge or triangle blocks. The same holds for seven marks in an affine tree. A four-mark block in an affine \(D\) tree would use its four terminal tips and leave no place for the other three marks. A native affine cycle gives the full seven-cycle. It follows that any cycle of length four, five or six using distinct axes at a single sign vertex rules out the partition. Only 672 partitions survive. The final test at each sign vertex asks whether its visible graph is obtained by eliminating the supporting nodes in a spherical or affine diagram. [Signed-axis algorithm](cubical_axis_partitions.py) · [Exact partition census](../../results/global_cubical_axis_partition_result_20261203.json)

A separate implementation eliminates supporting nodes directly in the classified diagrams and generates all labellings of the resulting finite and affine graphs. It tests all \(672\cdot128=86{,}016\) sign vertices. Every remaining partition has exactly eight vertices with no allowable graph, ruling out a seven-dimensional cubical face. A higher-dimensional cube contains a seven-dimensional cubical face. Thus the argument gives **dimension at most six for a cubical face** of a finite-volume hyperbolic Coxeter polytope, allowing ideal vertices. The dimension of the ambient polytope does not enter the enumeration. This research conclusion awaits source-bound geometric review. [Independent implementation](cubical_seven_oracle.py) · [Independent census and forbidden-vertex counts](../../results/global_cubical_seven_oracle_result_20261203.json)

One obstruction suffices to explain the final step. In **every one** of the 672 surviving partitions, exactly two sign vertices have a triangle with a pendant vertex on each of its three vertices, together with a seventh, isolated vertex. In a spherical diagram the triangle requires a supporting branch node. The three pendant vertices then require three arms of length at least two at that branch. The spherical classification admits no such tree. At an ideal vertex the active marks lie in one affine component, and eliminating the supporting nodes gives a connected graph, ruling out the isolated vertex. The other six bad vertices belong to one or both of two further graph types. [Exact obstruction types and counts per partition](../../results/global_cubical_seven_shapes_result_20261203.json)

At dimension six the same vertex condition admits an explicit pattern of 15 acute crossings, one per pair of axes, for which all 64 sign vertices pass the finite-diagram test. The receipt gives the 15 signed crossings themselves. A shared Gram realization of those crossings would require further conditions. [Six-axis local witness](../../results/global_cubical_six_witness_result_20261203.json)

This argument treats cubical faces with projected dihedral angles. Jacquemet and Tschantz's classification establishes the ceiling of five for hyperbolic cubes that are themselves Coxeter polytopes. [Jacquemet and Tschantz, All hyperbolic Coxeter n-cubes](https://arxiv.org/abs/1803.10462)

## Face populations

A compact \(d\)-cube consumes \(2^d\) finite vertex flags. A noncompact \(d\)-cube requires an ideal flag and has at least \(d\) noncompact facets. A cusp supplies \(\prod_i(r_i+1)\sum_i\binom{r_i}{d-1}/d\) simple \(d\)-face flags, where \(r_i\) are its factor ranks. Both kinds of tesseracts share the eight-facet bin. The dihedrals of a tesseract also consume angle incidences in its eight cube facets. [Count definitions](cubical_face_counts.py) · [Tesseract angle constraints](cubical_lambert_surplus.py)

Every triangle belongs to a unique maximal simplex class of at most ten vertices. It therefore lies in at most \(\binom{7}{2}=21\) four-simplices, while every four-simplex contains ten triangles. Thus \(10h_5\le21T\). The cube-only comparison omits this inequality and the other rows involving tetrahedra and four-simplices. [Competing four-face incidences](cubical_vertex_flags.py)

The positive-size section attained exactly its previous excess, approximately 0.123938747218474. Its rational optimizer assigns the following counts per two-face. [Full rational assignment](../../results/global_cubical_positive_native_20261203/full-exact.json) · [Section optimum and full feasibility check](../../results/global_cubical_positive_native_20261203/result.json)

| Face dimension | Compact cubes | Cubes with ideal vertices |
|---:|---:|---:|
| 3 | 3.984765884 | 0 |
| 4 | 3.835901118 | 0 |
| 5–7 | 0 | 0 |

The preceding point assigned 19.198859726 to the five-facet bin and 45.461595542 to the nine-facet bin, with zero in the seven- and eight-facet bins. The new point assigns 12.444937163 to seven-facet four-faces and 52.254262296 to eight-facet four-faces, with zero in the five- and nine-facet bins. Only 3.835901118 of the eight-facet mass is cubical in this assignment. This gives an explicit adjustment of the four-face populations at fixed excess. [Preceding assignment](../../results/global_triangle_edge_positive_native_20261203/full-exact.json)

## How many cubical faces can the repaired assignment support?

Fix all the preceding incidence coordinates at their values in the new positive-size witness and allow the ten cube counts to vary. For each objective the LP optimizes over all ten counts together. Each displayed endpoint has matching rational primal and dual certificates. The separate endpoint optimizers may assign different values to the other cube counts. The table gives rounded counts per two-face. [All exact endpoints](../../results/global_cubical_ranges_native_20261203/result.json)

| Dimension | Minimum compact | Maximum compact | Minimum total | Maximum total |
|---:|---:|---:|---:|---:|
| 3 | 3.984766 | 4.819532 | 3.984766 | 5.166429 |
| 4 | 3.835901 | 12.680748 | 3.835901 | 13.838483 |
| 5 | 0 | 39.746960 | 0 | 42.814059 |
| 6 | 0 | 28.826724 | 0 | 35.434580 |
| 7 | 0 | 0 | 0 | 0 |

The witness simultaneously attains zero in dimensions five and six. Thus these inequalities force some four-dimensional cubes at this assignment, while permitting them to occur without any cubical five-face. A geometric bound on how many compact tesseracts can have exclusively noncubical five-dimensional cofaces would address this precise freedom.

The final dimension-57 model has 142,469 variables, 19,704 equalities and 176,428 scalar inequalities. Both the positive-size primal and the earlier rational upper certificate replay on this model. All 26 feature coefficients remain free. [Model registration](../../results/global_projected_families_20261202/cubical_face_counts_six/registration/result.json) · [Full primal and dual checks](../../results/global_projected_families_20261202/cubical_face_counts_six/result.json)

For the auxiliary LP used to certify the full upper, solving the cube-count rows alone retained the previous optimum exactly. The direct joint SoPlex run with the ten competing four-face inequalities reached its time allowance. A smaller rational feasibility LP then fixed the objective coordinates of the cube-only optimizer and released its incidence, height and cube counts. The resulting assignment and dual attained **the same exact auxiliary optimum** with all 404 new rows, including the two seven-cube exclusions. The rational upper is \(0.154311609605866\ldots\) on the full LP, whose positive-size witness gives \(0.123938747218474\ldots\) from below. Equality of the two auxiliary optima does not determine the optimum of the full incidence LP. [Cube-only comparison](../../results/global_cubical_upper_native_20261203/cube_only.json) · [Original-row upper certificate check](../../results/global_cubical_upper_native_20261203/result.json) · [Repaired auxiliary optimum with seven-cubes excluded](../../results/global_cubical_outer_repair_native_20261203/result.json)
