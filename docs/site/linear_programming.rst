Linear programming and the dimension bounds
===========================================

The :download:`LP manuscript <../../arxiv/linear_programming_dimension_bounds/main.pdf>`
uses the geometry at one vertex to bound dimension. In the local working
revision of 25 December 2026, §3 compares heights in finite volume and
§§4–6 combine inequalities on squared projection norms in the compact cases.

.. list-table:: Dimension bounds in the working revision
   :header-rows: 1
   :widths: 31 19 50

   * - Coxeter polytopes
     - Dimension bound
     - Scope
   * - Finite volume
     - 21
     - Sharp by Borcherds’ example. Independent author review is pending.
   * - Compact
     - 17
     - Reviewed at the stated geometric and finite-data inputs.
   * - Compact arithmetic
     - 15
     - Reviewed at the stated geometric, arithmetic and finite-data inputs.

The separate :doc:`geometric finite-volume proof <finite_volume>` gives
the reviewed ceiling of 57. The working revision has not been submitted.

.. _lp-maximum-height:

Finite volume at a vertex of maximum height
-------------------------------------------

Fix an interior point :math:`z` and choose one vertex of maximum height.
The height is :math:`-\langle z,p\rangle/2` at a finite unit vertex
:math:`p` and :math:`-\langle z,\nu\rangle` at a cusp, where :math:`\nu`
is the least affine null sum after each component's smallest mark has
been scaled to one. Section 3 derives the geometric comparisons and uses
pinned arithmetic inputs for the case reductions. The final LP is symmetric.
Projection onto a cone at a finite vertex or a convex hull at a cusp
puts the inequalities into the same form.

* **Lemmas 3.1–3.2** treat the two allowed Coxeter faces. If neither
  occurs, cusp variance or the sum of projection bounds along chains
  excludes a least counterexample in every dimension at least 26.
* **Lemma 3.4** assigns a remaining maximum to a system of simultaneous
  comparisons. For an intermediate upper bound, failure of the bound
  gives the positive gap in the corresponding test. If it holds, the
  geometric argument continues. At a final comparison the original
  height supplies strict positivity. The 98 shared systems can be used
  in any of dimensions 22–25.

At a finite vertex all projection bounds constrain the same vector.
At a cusp the squared-distance bounds constrain one point of the Euclidean
link. For example, in dimension 23 two centres :math:`u,v` have squared
separation 8. The squared distance from :math:`x` to each centre must be
at most :math:`2-d`. Averaging gives

.. math::

   0<d\le d+\left\|x-\tfrac12(u+v)\right\|^2
   \le 2-\tfrac14\|u-v\|^2=0.

In general, the comparisons in one system give

.. math::

   d+\|x\|^2\le B+2\sum_i w_i(u_i\cdot x-b_i).

Here the weights are nonnegative. At a cusp, translate one centre to the
origin and give it the remaining weight :math:`1-\sum_i w_i\ge0`.
With :math:`K_{ik}=u_i\cdot u_k`, a solution of :math:`Kw=b` with the
required signs gives

.. math::

   d+\left\|x-\sum_i w_i u_i\right\|^2\le B-b^Tw.

Write :math:`h_j` for this upper bound in system :math:`j`. A
counterexample would put unit mass on a system with :math:`h_j\ge d>0`.
Allowing mixtures gives the LP and its dual

.. math::

   \max_{m\ge0,\ \sum_jm_j=1}\sum_jh_jm_j
       =\min\{U:U\ge h_j\text{ for all }j\}.

The :ref:`projection check <repro-lp-maximum-height>` verifies that
:math:`U=0` works for all 259 connected finite, 313 disconnected finite
and 5,134 ideal systems. Five systems attain zero, four at cusps in
dimension 22 and one at a finite vertex in dimension 25. The
:download:`dependency list <../../research/global_formulation/section_results.md>`
identifies the geometric reductions that still require review.

One compact configuration
-------------------------

Fix a vertex diagram and the additional facet conditions required by the
local theorems. Choose a vertex farthest from a fixed interior point. The
construction gives a tangent vector :math:`x` with :math:`\|x\|^2<1`.
The connected components of the vertex diagram span mutually orthogonal
subspaces :math:`W_j`. Set

.. math::

   e_j=\|\operatorname{proj}_{W_j}x\|^2.

These nonnegative scalars are the LP variables. Every inequality uses
the same original vector :math:`x`, and
:math:`\sum_j e_j=\|x\|^2<1`.
The local inequalities have the form :math:`Ae\ge c`. Each row specifies
which component contributions are summed and their rational lower bound.
The primal problem is

.. math::

   m=\min\{\mathbf 1^Te:e\ge0,\ Ae\ge c\}.

Infeasibility or :math:`m\ge1` excludes this configuration. A feasible
vector with total below one does not establish geometric realizability.

The dual certificate
--------------------

Find nonnegative multipliers :math:`\alpha` such that

.. math::

   A^T\alpha\le\mathbf1,
   \qquad c^T\alpha\ge1.

The first condition keeps each component's coefficient at most one,
including when several inequalities involve it. Consequently,

.. math::

   \mathbf1^Te\ge\alpha^TAe\ge\alpha^Tc\ge1,

contradicting the geometric upper bound. Exact rational checks verify
these multipliers. The manuscript combines configuration classes into a
homogeneous feasibility problem; scaling expresses the strict upper bound
without choosing a fixed numerical tolerance.

In the revised proof the vertices of a graph are the local inequalities
applicable to a configuration. Two vertices are adjacent when their
inequalities use a common coordinate. The selected vertices form an
independent set whose lower bounds sum to at least one. Giving the selected
inequalities multiplier one proves the desired contradiction. The
:download:`witness file <../../repro/lp_dimension_bounds/disjoint_supports.json>`
records these choices for 678 compact and 72 additional arithmetic classes,
and the local theorems that exclude the other 167. The
:download:`verification guide <../../repro/lp_dimension_bounds/README.md>`
explains how to check each choice against the catalogue.

.. _lp-retained-certificates:

Coverage and verification
--------------------------

Section 7 explains the exclusion in all higher dimensions. Finite volume
uses descent. The compact programs cover dimensions through 29 and use
Vinberg's theorem above that range. Section 8 describes exact verification,
and Appendix A identifies the sources and reproduction steps.

.. list-table:: Exact evidence for the LP calculations
   :header-rows: 1
   :widths: 20 38 42

   * - Bound
     - Covered configurations
     - Retained records
   * - Finite volume 21
     - 5,706 distinct systems in dimensions 22–25, covered by Lemma 3.4.
     - :download:`Earlier LP optima <../../results/section_lp_20261221/optima.json>`, :download:`replay <../../results/section_lp_20261221/replay.json>` and :download:`projection check for §3 <../../results/section_final_independent_20261222.json>`.
   * - Compact 17
     - 829 classes in dimensions 18–29, including 151 local exclusions; Vinberg's theorem above 29.
     - :download:`Rational dual certificate <../../results/existing_proof_compact17_energy_master01_20261118/candidate.json>`; :download:`separate regeneration and verification <../../results/existing_proof_compact17_energy_master01_20261118/verified.json>`.
   * - Compact arithmetic 15
     - 917 classes: arithmetic ranks 16/17 and the compact classes at 18–29, with 167 local exclusions in total.
     - :download:`Rational dual certificate <../../results/existing_proof_arithmetic15_energy_master01_20261118/candidate.json>`; :download:`separate regeneration and verification <../../results/existing_proof_arithmetic15_energy_master01_20261118/verified.json>`.

``EXACT_LP_FEASIBLE`` in the compact execution files refers to the capacity
dual. Its rational point proves the normalized strict-budget primal
infeasible. A numerical solver status alone is not the certificate.

The compact calculations use a
:download:`common assembler <../../scripts/run_existing_proof_energy_lp_20261118.py>`.
Two checks of the graph certificates ran in a clean checkout. The
:download:`witness replay <../../results/lp_graph_v2_witness_replay_20261203.json>`
verified the selected inequalities. The
:download:`catalogue reconstruction <../../results/lp_graph_v2_catalogue_reconstruction_20261203.json>`
found the selections again and reproduced the published certificate byte for byte.

.. _compact-dimensions-nine-and-ten-under-investigation:

The compact dimension-ten exclusion and the case of dimension nine
------------------------------------------------------------------

The separate compact distance models ask whether the known example
in dimension eight is maximal. In a least counterexample of dimension
at least eleven, a bond of label at least four would cut out a compact
Coxeter face two dimensions lower. If there is no such bond, the flag
argument applies. The working argument excludes dimension ten. Whether
a compact nine-polytope exists remains open. An example would raise the
known lower bound to nine. The least-counterexample reduction uses
minimality above eight, so sharpness at nine would require an exclusion
of all higher dimensions.

In dimension ten an earlier estimate gives :math:`\tanh^2 R(c)\ge19/20`
for every interior centre :math:`c`, where :math:`R(c)` is the greatest
vertex distance. At the centre of a smallest enclosing ball it gives
:math:`\cosh\Delta\ge219/10`. Each hypothetical chamber therefore
admits an interior centre :math:`z` near a diameter endpoint with
:math:`E=\tanh^2 R(z)>9979/10000`. For this centre and one fixed
farthest vertex the 30 geometric cases force :math:`E\ge1`, contrary
to finite distance. The scaled LP is exactly infeasible. The inherited
rank and radius estimates and the geometric rules in 19 archived checker
versions await full independent review.
:download:`Centre selection and geometric proof <../../research/global_formulation/compact_ten_height_review.md>` ·
:download:`Exact LP verification <../../results/compact_ten_height_source_review_20261225.json>`

What remains in dimension nine
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The working argument covers **29 of 31 types** at a selected diameter
endpoint. The :download:`order-four argument <../../research/global_formulation/compact_nine_prism_results.md>`
removes the last finite second opening at :math:`D_9`. The two remaining
types are :math:`D_9` with two pure disjoint openings and :math:`E_8+A_1`.
Independent author review of the geometric reductions remains pending.

The priority is an inequality valid across the entire pure :math:`D_9`
branch. With diameter :math:`\Delta`, the required contradiction is
:math:`D=1-\tanh^2\Delta\le0`. The
:download:`exact interpolation argument <../../research/global_formulation/compact_nine_pure_results.md>`
puts all mass on :math:`D_9` and satisfies the linear constraints,
matrix diagonals and two radius matrices for every :math:`0<D<2/375`.
This leaves no way to close that test by reweighting its rows or by
restricting only the exceptional type. The saved numerical point failed
the full matrix checks. The full SDP and the existence of a compact
nine-polytope are both undecided.

Earlier distance models
~~~~~~~~~~~~~~~~~~~~~~~

Choose a farthest vertex from one interior centre and write :math:`R`
for its distance. The strict budget is :math:`\tanh^2 R<1`. At that
vertex two edge directions may end on the same wall. If they end
on different walls, their projected normals and their lengths have to
give an allowed Coxeter angle or disjoint walls. Keeping projections
and lengths together raises the exact minimum energy from
:math:`17/20` to :math:`9/10` in the LP and SDP in each dimension.

The :download:`dimension nine certificate <../../results/compact_distance_20261223/n9/terminalsdp/result.json>`
and :download:`dimension ten certificate <../../results/compact_distance_20261223/n10/terminalsdp/result.json>`
refer to rational moment assignments. Two further angle inequalities
each exclude those assignments. The LP also has other optimizers,
with component ranks 4 and 5 in dimension nine and ranks 2, 4 and 4
in dimension ten. Exclusion of either dimension by this
method requires a lower bound of one on the entire relaxation.
See the :download:`geometric comparisons <../../research/global_formulation/compact_terminal_distances.md>`
and :download:`replay guide <../../research/global_formulation/compact_distance_replay.md>`.
The next models include the :download:`component comparisons <../../research/global_formulation/compact_small_side.md>`
and :download:`joint angle tables <../../research/global_formulation/compact_joint_angles.md>`.
They leave a connected diagram or a large component alongside
a singleton or a dihedral component. The small component's opposite
is perpendicular to all old normals of the large component.
These geometric reductions still require review.

These constraints remove the earlier assignments. The
:download:`exact minimum <../../results/compact_distance_20261223/jointbounds/result.json>`
remains :math:`9/10` in both LPs and both SDPs. The
:download:`checker <../../scripts/check_compact_joint_optima.py>`
uses a connected chain and tests all original matrices with rational
arithmetic. SoPlex also found LP solutions on :math:`B_9` and
:math:`B_{10}`. None of these moment assignments proves the
existence of a polytope.

The next models add tests of the angles with the walls being
replaced. On all six connected diagrams, the first two edge
lengths must avoid the same rectangle. The
:download:`geometric check <../../results/compact_endrect2_20261223.json>`
allows every tilt of the opposite walls. The
:download:`new checker <../../scripts/run_compact_retained_angles.py>`
retains every earlier constraint and tests a rational mixture.
One constituent fails the chain end test, the other fails the
rectangle test. Their mixture passes all the tests together.

The exact minimum is still :math:`9/10` in the
:download:`nine-dimensional LP <../../results/compact_distance_20261223/n9/retainedlp/result.json>`
and :download:`SDP <../../results/compact_distance_20261223/n9/retainedsdp/result.json>`,
and in the :download:`ten-dimensional LP <../../results/compact_distance_20261223/n10/retainedlp/result.json>`
and :download:`SDP <../../results/compact_distance_20261223/n10/retainedsdp/result.json>`.
Excluding a dimension requires a lower certificate of one.

A :download:`further comparison <../../results/compact_distance_20261223/mixtures/result.json>`
uses the product of the two edge times and separates every mixture
of the two chain assignments when combined with the tilt bound.
The separate SoPlex solutions on :math:`B_9` and :math:`B_{10}`
each assign :math:`-1/4` to the expectation of a square.
The corresponding SDP already requires that square to be
nonnegative. These tests exclude every convex combination of the
three displayed LP points. A
:download:`different mixture <../../results/compact_distance_20261223/spread/result.json>`
still attains :math:`9/10` in all four programs. It passes the
additional comparisons even when their two reference values vary
within the stated family. The compact sharpness question remains open.

Simultaneous distances at one vertex
---------------------------------------

In dimension ten, a stronger comparison keeps one distance for
each distinct opposite wall. If several edges end on that wall,
the distance has to satisfy the comparisons on all those edges
at once. All comparisons use one fixed centre. The
:download:`geometric audit <../../results/compact_cwscope3_20261223.json>`
covers the 30 cases for the three remaining rank patterns.
The input includes the proposed radius comparisons in
:download:`dimension seven <../../results/compact_cwscope1_20261223.json>`
and :download:`dimension eight <../../results/compact_cwscope2_20261223.json>`.

Write :math:`m_R` for the mass of each pattern and :math:`s_R`
for its total energy. The geometric comparison gives the three
linear inequalities :math:`s_R\ge(19/20)m_R` before averaging.
The exact minimum rises to :math:`19/20` in both the
:download:`strengthened LP <../../results/compact_distance_20261223/n10/wall95lp/result.json>`
and :download:`strengthened SDP <../../results/compact_distance_20261223/n10/wall95sdp/result.json>`.
The :download:`LP reduction <../../results/compact_distance_20261223/n10/wall95lp/ready/solver_ready.json>`
and :download:`SDP reduction <../../results/compact_distance_20261223/n10/wall95sdp/ready/solver_ready.json>`
include the audit after conditioning.
The :download:`SoPlex check <../../results/compact_wall95n10lpsoplex_20261223.json>`
gives the same LP optimum. The
:download:`scaled certificate <../../results/compact_distance_20261223/n10/wall95lp/scaled.json>`
gives :math:`\cosh^2 R\ge20` for every interior centre. This is the
estimate used to select the centre for the dimension-ten exclusion.

The next two radius calculations cover
:download:`486 cases in dimension seven <../../results/compact_rad7scope1_20261223.json>`
and :download:`551 in dimension eight <../../results/compact_rad8scope1_20261223.json>`.
They give proposed floors :math:`4/5` and :math:`17/20` for
:math:`\tanh^2 R`. When two walls meet at angle :math:`\pi/m` with
:math:`m\ge4`, their intersection is a Coxeter face. Projecting the
centre onto that face leaves at most :math:`E-4/5` for the squared
normal projection in dimension nine and :math:`E-17/20` in dimension ten.
The audits use the same :download:`compact example <../../results/compact_cwe24_20261223.json>`
as a positive control.

In dimension ten, two perpendicular pairs with both labels at least
seven determine a six-dimensional Coxeter face. The
:download:`six-dimensional audit <../../results/compact_rad6scope1_20261223.json>`
covers 684 cases at :math:`E<143/200`. The proposed lower bound
constrains the projection onto the span of all four normals together.
The :download:`example check <../../results/compact_cwe31_20261223.json>`
uses the same version of the geometric code as this audit.

Choosing the centre for a strict test
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The previous bounds hold for every interior centre. They give a
stronger comparison if we can choose the centre once. Let :math:`b`
denote the lower bound on the squared hyperbolic tangent of the enclosing
radius. If :math:`\Delta` denotes the diameter, then

.. math::

   \cosh\Delta\ \ge\ \frac{(n+1)/(1-b)-1}{n}.

Indeed the unit directions to the vertices on a smallest enclosing
sphere have zero in their convex hull. Choose positive weights on
at most :math:`n+1` directions with sum one and weighted direction
zero. Their sum of squared weights is at least :math:`1/(n+1)`.
Taking the Lorentz square of the weighted sum of the corresponding
vertices gives the inequality.

For :math:`b=9/10` in dimension nine and :math:`b=19/20` in
dimension ten the hyperbolic cosines of the diameters are at least :math:`11` and
:math:`219/10`. Choose one interior point sufficiently close to a
diameter endpoint. Its farthest vertex gives energy strictly above
:math:`9917/10000` and :math:`9979/10000`, respectively. The
:download:`proof and comparisons <../../research/global_formulation/compact_walls/projections.md>`
use this centre throughout. A lower-dimensional face has a separate
energy estimate.

The :download:`common LP <../../research/global_formulation/compact_wall_flow.md>`
counts a wall once even when it closes several edges. Each edge
must recover the same total mass and mean centre, with compatible
second moments. The exact minima in
:download:`dimension nine <../../results/compact_distance_20261223/n9/flow1lp/soplex/original_check.json>`
and :download:`dimension ten <../../results/compact_distance_20261223/n10/flow1lp/soplex/original_check.json>`
equal the initial rounded estimates from the diameter. Both optimal
solutions give a negative value to an average of a square. The
:download:`variance inequality <../../research/global_formulation/compact_wall_transport.md>`
excludes these two solutions.
The :download:`edge-length tests <../../research/global_formulation/compact_edge_squares.md>`
then exclude two further optima. Testing the
:download:`angles between two closing walls <../../research/global_formulation/compact_contact_spectrum.md>`
also removes the next saved solutions. A uniform change to
the mean half tangents in the LP or the mean wall scales in the
SDP restores the same minima in both dimensions.

The :download:`polygon calculation <../../research/global_formulation/compact_polygon_heights.md>`
uses the angles at the projection of the centre onto a two-face.
It keeps both endpoint heights of the two sides at the maximum.
The larger LP still attains the initial estimates in
:download:`dimension nine <../../results/compact_prpypoly1lpn9x1_data_20261223.json>`
and :download:`dimension ten <../../results/compact_prpypoly1lpn10x1_data_20261223.json>`.
A change to the mean half tangents of less than nine billionths
suffices in both cases.
For the SDP, a :download:`four-node calculation <../../scripts/check_compact_length_variation.py>`
keeps the first two moments of the tangents fixed and changes
the correlations between the edges. The same optima pass
exact checks in :download:`dimension nine <../../results/compact_prcvpoly1sdpn9x1_data_20261223.json>`
and :download:`dimension ten <../../results/compact_prcvpoly1sdpn10x1_data_20261223.json>`.

In dimension nine the conditional edge LP also admits an
:download:`exact optimum <../../results/compact_prcscone1lpn9x1_data_20261223.json>`
with the same energy. A complementary
:download:`comparison over all vertices <../../research/global_formulation/compact_all_vertices.md>`
uses one projection height per polygon. The
:download:`edge and face checks <../../results/compact_allv1_data_20261223.json>`
and :download:`alternating corner checks <../../results/compact_qalt1_data_20261223.json>`
use the compact example in dimension eight. No compact bound changes.

The :download:`angular LP <../../research/global_formulation/compact_angular_model.md>`
uses these common heights to compare all vertices at once.
Its :download:`verified dimension-nine optimum <../../results/compact_distance_20261223/n9/ang1lp/soplex/original_check.json>`
is about 0.904754. A chamber has a strictly positive value, so a zero upper
bound would exclude it. The
:download:`exact regression <../../results/compact_angctrl1_data_20261223.json>`
checks the full system including the positive semidefinite extension
on the known example in dimension eight. The
:download:`weighted face count <../../research/global_formulation/compact_angular_walks.md>`
uses the same heights.

Grouping the edges ending on one wall gives
:download:`simplex constraints <../../research/global_formulation/compact_angular_groups.md>`.
One inequality alone
:download:`excludes the previous optimizer <../../results/compact_distance_20261223/n9/grp1lp/separation.json>`.
The :download:`new exact optimum <../../results/compact_distance_20261223/n9/grp1lp/soplex/original_check.json>`
is about 0.792906, which still allows positive mass.
The :download:`direct angular constraints <../../research/global_formulation/compact_angular_perspective.md>`
and :download:`edge distance comparisons <../../research/global_formulation/compact_angular_length.md>`
have :download:`exact controls <../../results/compact_arcctrl2_data_20261223.json>`
in dimensions four and eight.

The infinite tail has a uniform LP with two inequalities.
Take a least compact counterexample above dimension eight.
From dimension 11 onward a meeting label of four or more
would give a smaller counterexample on a face of codimension two.
Write :math:`x=q/v` for the number of quadrilaterals divided
by the number of vertices. With only meeting labels two and three,
the two constraints are

.. math::

   x \le n-1, \qquad 8x>n(n-6)+5(n\bmod 2).

The multipliers 8 and 1 eliminate x at every dimension. The
resulting contradiction starts at 13, including 13 itself by
the strict inequality.

For a least counterexample in dimensions 11 and 12, the simply
laced angular LP has verified maximum zero. The
:download:`integer check <../../scripts/check_compact_angular_bound.py>`
replays sums of original rows in
:download:`dimension 11 <../../results/compact_arc1n11slim2_data_20261223.json>`
and :download:`dimension 12 <../../results/compact_arc1n12slim2_data_20261223.json>`.
In each sum the coefficient of the strictly positive slack is
negative and every other coefficient is nonpositive.

The :download:`common angular comparison <../../research/global_formulation/compact_angular_uniform.md>`
uses corner charge :math:`(1+e)/5` and edge weight
:math:`1/2` in both dimensions. Here :math:`e` is one
at a bond and zero otherwise. Its
:download:`arithmetic check <../../results/compact_agunif1_data_20261223.json>`
covers all 39 and 49 pairs of component count and largest
rank in the two dimensions, then checks the counting
polynomials for both parities above them.

There is also a :download:`single angular proof <../../research/global_formulation/compact_angular_tail.md>`
with those weights at every rank from eleven on. In dimensions
thirteen and higher a fork would contain four walls of type
:math:`D_4` giving a smaller compact counterexample. On paths the
:download:`first pass <../../results/compact_agtail1_data_20261223.json>`
left eight largest ranks in dimensions 13 through 16.
Keeping the :download:`component count <../../research/global_formulation/compact_angular_gap.md>`
closed all :download:`54 remaining checks <../../results/compact_aggap1_data_20261223.json>`.
For :math:`n\ge32` let :math:`u=n-32` and let :math:`k` count
the directions outside one longest path. The normalized
contribution at each vertex is at least

.. math::

   \frac9{160}+\frac{801}{1280}u+\frac{31}{80}k+\frac3{160}(u+k)^2.

The :download:`combined checker <../../scripts/check_compact_angular_gap.py>`
records the exact coefficients.

A shorter verification uses :download:`one matrix test <../../research/global_formulation/compact_angular_profile.md>`
throughout dimensions 11 to 31. It takes one largest component,
giving :math:`D_4` priority over :math:`A_4` for ties.
This resolves both remaining cases of the
:download:`initial comparison <../../results/compact_agprofile2_data_20261223.json>`.
The :download:`replay <../../scripts/check_compact_angular_ties.py>`
reconstructs the rank ranges and verifies
:download:`all 570 supports and the polynomial <../../results/compact_agties1_data_20261223.json>`.
The least-counterexample argument reduces the question of an upper
bound of eight to the unrestricted cases in dimensions nine and ten.

The
:download:`labelled incidence <../../research/global_formulation/compact_angular_incidence.md>`,
:download:`polar <../../research/global_formulation/compact_angular_polar.md>` and
:download:`two-edge <../../research/global_formulation/compact_angular_turn.md>`
comparisons for general labels have
:download:`measured controls <../../results/compact_polarctrl1_data_20261223.json>`.
Geometric review is pending.

The :download:`matching table <../../research/global_formulation/compact_angular_matching.md>`
and :download:`size partition <../../research/global_formulation/compact_angular_sizes.md>`
use the same edge observations and separate the contributions
of triangles, quadrilaterals and longer polygons. A
:download:`common matrix on the sides <../../research/global_formulation/compact_angular_covariance.md>`
has order at most five. Its
:download:`exact test <../../results/compact_agcov1_data_20261223.json>`
covers the 430 measured weights on all 18 maximal simplexes of
dimension at least two in the compact example.

The :download:`polygon size LP <../../results/compact_distance_20261223/n9/size1lp/upper1/result.json>`
gives a verified upper bound of 0.58756086 on the slack in
dimension nine. The target is zero. Its numerical proposal violates
:download:`141 endpoint comparisons <../../results/compact_agmatch1_data_20261223.json>`.
The :download:`strengthened matching test <../../research/global_formulation/compact_angular_transport.md>`
passes on the :download:`known chamber <../../results/compact_hlctrl1_data_20261223.json>`
in dimension eight.

The :download:`group constraints <../../research/global_formulation/compact_angular_network.md>`
give a :download:`verified upper bound <../../results/compact_distance_20261223/n9/nt1lp/cover1/result.json>`
of 0.578571274903. The :download:`rational correction <../../results/compact_distance_20261223/n9/nt1lp/cover1/cover.json>`
covers all 53,805 columns. The solver stopped with row violations,
so its candidate near 0.46924 gives no lower bound.
The :download:`two-sided comparison <../../research/global_formulation/compact_angular_balances.md>`
has passed a :download:`separate regression <../../results/compact_balctrl1_data_20261223.json>`
on the known chamber. On this extension the
:download:`checked upper bound <../../results/compact_distance_20261223/n9/bal1lp/cover1/result.json>`
is 0.473347619994. The
:download:`four layers <../../results/compact_distance_20261223/n9/bal1lp/cover1/cover.json>`
and the total cover all 61,267 columns. The solver's proposed
point near 0.4624 violates some inequalities.
Varying 2,108 multipliers and one common scale gives a
:download:`verified upper bound <../../results/compact_distance_20261223/n9/bal1lp/refit2/result.json>`
below 0.47099553 on the same input.
On the :download:`larger model <../../research/global_formulation/compact_angular_bounds.md>`
the :download:`exact check <../../results/compact_distance_20261223/n9/whole1lp/cover1/result.json>`
gives an upper bound of 0.488906926808. The previous certificate
remains stronger. The proposed point near 0.45925 fails some rows.
In dimension ten the :download:`rational certificate <../../results/compact_distance_20261223/n10/whole1lp/cover2/result.json>`
gives an upper bound of 0.593363251993808513. The
:download:`second check <../../results/compact_distance_20261223/n10/whole1lp/repair1/result.json>`
uses spare slack in the original rows to lower the upper bound to
0.579339087396384284. Varying 2,613 multipliers and one scale gives
a :download:`verified upper bound <../../results/compact_distance_20261223/n10/whole1lp/refit2/result.json>`
below 0.52022399. In both dimensions the certified interval
contains zero and positive values.

The :download:`ordered length test <../../research/global_formulation/compact_angular_order.md>`
gives :download:`pointwise estimates <../../results/compact_agorder1_data_20261223.json>`
for the sum of the squared hyperbolic tangents of half the
edge lengths. They exceed one in both dimensions. This rules out
a farthest vertex with orthogonal edge directions. For general
directions the :download:`two projected normals <../../research/global_formulation/compact_angular_projection.md>`
give constraints for every subset of the walls retained along an edge.
The :download:`control <../../results/compact_agproject1_data_20261223.json>`
checks all 20,992 projections on the known example.
Keeping :download:`up to three short groups <../../research/global_formulation/compact_angular_prefix.md>`
gives :download:`lower bounds <../../results/compact_agprefix1_data_20261223.json>`
of 1.0740573071 and 1.2010739608 in dimensions nine and ten.
The :download:`shared face counts <../../research/global_formulation/compact_angular_links.md>`
pass a :download:`check on the 1,411 nonempty faces <../../results/compact_aglinks2_data_20261223.json>`
of the known eight-dimensional chamber. A separate
:download:`test at maximum height <../../research/global_formulation/compact_angular_feet.md>`
uses one length for all projections of a given edge. Its two matrices
of order three describe the feet of a common perpendicular.
The :download:`combined face and edge test <../../research/global_formulation/compact_angular_subsets.md>`
passes the :download:`example check <../../results/compact_subsetcontrol1_data_20261223.json>`
on 10,127 sets of two or more incident directions. The
:download:`nine-dimensional extension <../../results/compact_distance_20261223/n9/sub1lp/result.json>`
has 90,011 variables, 9,350 equations and 424,342 inequalities.
After reordering the columns, the
:download:`exact reduction <../../results/compact_distance_20261223/n9/ordsub1lp/pass1/result.json>`
leaves 77,091 variables and 388,067 inequalities. The
:download:`rational correction <../../results/compact_distance_20261223/n9/ordsub1lp/repair1/result.json>`
of the time-limited proposal gives no improvement on the previous bound.
The :download:`surplus argument <../../research/global_formulation/compact_angular_surplus.md>`
counts how the number of facets in excess of the dimension changes
between incident faces. It adds no variables. The
:download:`local check <../../results/compact_surcontrol1_data_20261224.json>`
uses all 1,411 faces of the eight-dimensional example.

The next calculation selects violated rows of the original LP and
allows their multipliers to vary independently. Checking the resulting
certificates on every original column gives
:math:`0\le\max\sigma<0.46524216` in
:download:`dimension nine <../../results/compact_distance_20261223/n9/more1lp/grid1/result.json>`
and :math:`0\le\max\sigma<0.51481461` in
:download:`dimension ten <../../results/compact_distance_20261223/n10/sur1lp/gen2/result.json>`.
Every surplus row has zero weight in the latter certificate.

The :download:`chamber count <../../research/global_formulation/compact_angular_counts.md>`
is positive for every actual chamber. Its ratio to the total
vertex weight equals the reciprocal of the number of vertices.
The corresponding ratio for facets works the same way. Under
the proposed lift the
:download:`dimension-nine identities <../../results/compact_distance_20261223/n9/inc2lp/counts1/result.json>`
require at least 77 vertices and 13 facets. The
:download:`dimension-ten identities <../../results/compact_distance_20261223/n10/sur1lp/counts1/result.json>`
require at least 116 vertices and 14 facets. Both calculations
leave the :math:`n+4` facet case open.

The :download:`new incidence constraints <../../research/global_formulation/compact_angular_endpoint_prices.md>`
use both ends of one edge and all the corners of one polygon.
The :download:`example check <../../results/compact_inccontrol2_data_20261224.json>`
covers 328 oriented edges and 1,148 corners in dimension eight.
The proposed :download:`ridge inequality <../../research/global_formulation/compact_angular_ridges.md>`
requires at least :math:`d` nonright ridges on every face of
dimension :math:`d\ge5`. The :download:`control <../../results/compact_agridges2_data_20261224.json>`
found equality on a five-dimensional face. It also tested the
:download:`length comparison <../../research/global_formulation/compact_angular_coshes.md>`
on 168 quadrilaterals and 16 longer polygons.
The :download:`dimension-nine calculation <../../results/compact_distance_20261223/n9/ridge1lp/cold1/round1.json>`
uses 41 of the length comparisons and no ridge comparisons.
Its smaller LP has a maximizing point that violates 14,347
original rows, so the full optimum remains undetermined.

In dimension nine the number of vertices must be even, so the
vertex bound rises to 78. The proposed
:download:`eleven-facet lemma <../../research/global_formulation/compact_angular_eleven.md>`
and :download:`nine-face count <../../research/global_formulation/compact_angular_disjoint_child.md>`
raise the required facet counts to 14 and 16 respectively in
dimensions nine and ten. The two published disjoint-pair results
used here apply to the entire chamber. The
:download:`product count <../../research/global_formulation/compact_angular_product_counts.md>`
tracks disjoint seven-faces and their associated vertices.
The :download:`sector argument <../../research/global_formulation/compact_angular_sectors.md>`
and :download:`sign calculation <../../research/global_formulation/compact_angular_signs.md>`
give inequalities for every number of facets.
The :download:`four controls <../../results/compact_agchildren1_data_20261224.json>`
use the known eight-dimensional chamber. The extensions in
:download:`dimension nine <../../results/compact_distance_20261223/n9/child1lp/registration/result.json>`
and :download:`dimension ten <../../results/compact_distance_20261223/n10/child1lp/registration/result.json>`
retain all earlier constraints.

After the :download:`dimension-nine replay <../../results/compact_distance_20261223/n9/child1lp/verified/result.json>`
and the :download:`audit after conditioning <../../results/compact_distance_20261223/n9/child1lp/ready/solver_ready.json>`,
76,610 variables and 414,793 inequalities remained. The
:download:`rational price calculation <../../results/compact_distance_20261223/n9/child1lp/grid1/round1.json>`
uses 151 new sector comparisons. It repairs rounding errors using
the original rows and checks the full identity on all 90,011 columns.
Its auxiliary maximizing point violates 14,428 original rows.

The :download:`next comparison <../../research/global_formulation/compact_angular_polar_cost.md>`
counts the directions making a vertex the maximum of a face. The
:download:`local controls <../../results/compact_agmore1_data_20261224.json>`
test 10,127 vertex and face choices in dimension eight. The
registered extensions add
:download:`1,078 inequalities in dimension nine <../../results/compact_distance_20261223/n9/more1lp/registration/result.json>`
and :download:`1,235 in dimension ten <../../results/compact_distance_20261223/n10/more1lp/registration/result.json>`.
The :download:`full dimension-nine check <../../results/compact_distance_20261223/n9/more1lp/grid1/result.json>`
improves the upper endpoint by less than :math:`1.6\cdot 10^{-12}`.
It leaves the eight-place decimal bound unchanged.

The :download:`two local tests <../../research/global_formulation/compact_angular_overlap.md>`
require incompatible price ratios for a pointwise extension of
the tail argument to dimension nine. A correction using shared
isolated walls restores the required sign in both tests. The
:download:`checks <../../results/compact_agproj2_data_20261224.json>`
also cover 328 directed edges of the eight-dimensional example.
The :download:`dimension-nine registration <../../results/compact_distance_20261223/n9/proj2lp/registration/result.json>`
adds 191 inequalities. The
:download:`dimension-ten registration <../../results/compact_distance_20261223/n10/proj2lp/registration/result.json>`
adds 247. The :download:`dimension-nine reduction <../../results/compact_distance_20261223/n9/proj2lp/pass1/result.json>`
leaves 76,610 variables and 416,062 inequalities.
The :download:`replay from the original input <../../results/compact_distance_20261223/n9/proj2lp/verified/result.json>`
and :download:`preflight after conditioning <../../results/compact_distance_20261223/n9/proj2lp/ready/solver_ready.json>`
passed.

Each vertex of a facet has one edge leaving it. At the other end
all edges entering that facet acquire the same wall. They belong to
one simplex group, so at most four arrive there. The
:download:`section argument <../../research/global_formulation/compact_angular_sections8.md>`
uses the original normals to improve this count when a facet
is a product or a marked eight-face. Together with the earlier
disjoint-pair results this gives the following proposed minima.

.. list-table::
   :header-rows: 1

   * - Dimension
     - Vertices of an arbitrary face
     - Vertices of a compact Coxeter chamber
   * - 8
     - 40, or 60 with at least twelve facets
     - 41
   * - 9
     - 88, or 108 with at least fourteen facets
     - 120
   * - 10
     - No further claim
     - 212

The :download:`face polynomial <../../research/global_formulation/compact_angular_face_series.md>`
uses the same component counts to compute incidence and angle sums
in all degrees. The :download:`dimension-eight check <../../results/compact_agordm1_data_20261224.json>`
uses all 1,411 faces and 69,871 nested pairs of the example.
The enlarged models in
:download:`dimension nine <../../results/compact_distance_20261223/n9/ordm1lp/registration/result.json>`
and :download:`dimension ten <../../results/compact_distance_20261223/n10/ordm1lp/registration/result.json>`
retain all previous rows. The chamber counts alone do not exclude larger
examples. Independent geometric review is pending.

The :download:`next volume comparison <../../research/global_formulation/compact_angular_divergence.md>`
applies the divergence theorem twice. It relates the volume of each
even face of dimension at least four to the volumes of its ridges.
All faces sharing a ridge use projections of the same gradient.
An :download:`exact check <../../results/compact_agflux1_data_20261224.json>`
found a rational assignment satisfying the 4,114 new rows on the
eight-dimensional example's counts and volumes. The comparison is
separate from the two registered inputs above.

For polygons the same calculation bounds a sum over the vertices
by the area plus an energy integral. The
:download:`two-centre check <../../results/compact_agplane1_data_20261224.json>`
uses the actual wall moments and auxiliary energy values on 316
polygons. The registrations in
:download:`dimension nine <../../results/compact_distance_20261223/n9/plane1lp/registration/result.json>`
and :download:`dimension ten <../../results/compact_distance_20261223/n10/plane1lp/registration/result.json>`
include both comparisons and retain all earlier rows.

For polygons with the same retaining type, a triangle needs two
corners with short paths in the diagram, and a quadrilateral needs
one. Summing over the polygons gives a lower bound of five times
the number of polygons minus the number of corners. The same
counts give two linear lower bounds on total area. The
:download:`polygon check <../../results/compact_agptype1_data_20261224.json>`
tests 358 inequalities on 316 polygons of the known example.
The :download:`dimension-nine registration <../../results/compact_distance_20261223/n9/flagjoint1lp/registration/result.json>`
includes these inequalities and checks that the previous equations
and inequalities survive unchanged.

Group the edges at a vertex by the wall entering at the other
end. Passing to a facet through that vertex removes one direction
from the groups. A second calculation along complete flags gives
lower bounds on volumes using the same wall heights. The
:download:`joint check <../../results/compact_agflagjoint1_data_20261224.json>`
covers 10,455 incidences of vertices with positive-dimensional
faces of the eight-dimensional example. In rank four it also
compares all 24 orders of projecting walls to a recurrence on subsets.
The geometric arguments await independent review.

The :download:`inverse formulas <../../research/global_formulation/compact_angular_partition_projection.md>`
recover every partition with a singleton group from the remaining
partitions and vertex counts. Euler's relation recovers all ordinary
odd-dimensional face counts from the even-dimensional ones.
The :download:`dimension-nine check <../../results/compact_agprojection9v1_data_20261224.json>`
tests the substitution in every row of the proposed assembly.
It removes 2,863 variables and makes 4,429 equations automatic.
It preserves the signs as inequalities on the reconstructed
coordinates. This is an equivalent description of the same constraints.

For an additional constraint choose the centre of a largest
inscribed ball. A lower bound on its radius applies to the heights
of every wall simultaneously. This gives inequalities between
three moments of the distance to a vertex with two marked
components. The :download:`incenter check <../../results/compact_agincenter1_data_20261224.json>`
uses all eleven walls of the known chamber. It tests 7,684 rows,
with auxiliary values for the energy integrals. The proposed
extensions in dimensions nine and ten await registration and a solve.

The wall heights can also be recorded in a matrix for each
connected component of the retaining walls. Following two marked
walls through the face incidences gives a matrix version of
Euler's equation. The :download:`incidence check <../../results/compact_agfacemom1_data_20261224.json>`
compares 2,205 formulas with direct counts on the example.

For an independent estimate take the convex hull of a vertex and
its neighbours on a two-face or four-face. The volumes of these
simplices, with a correction for overlap, give a lower bound on
the volume per vertex. The :download:`edge check <../../results/compact_agears1_data_20261224.json>`
uses all 328 directed edges. Neither test changes a dimension bound.

An :download:`independent arithmetic check <../../results/compact_ageardet2_data_20261224.json>`
uses inverse Gram matrices in quadratic fields to verify 3,383
finite determinant factors. In the
:download:`combined check <../../results/compact_agspeedjoint1_data_20261224.json>`
the two ends of each edge also share their length interval.
The :download:`dimension-nine extension <../../results/compact_distance_20261223/n9/speedjoint1lp/registration/result.json>`
retains all 14,511 earlier equations and 491,246 inequalities.
The :download:`exact reduction <../../results/compact_distance_20261223/n9/speedjoint1lp/pass1/result.json>`
leaves 86,259 variables and 480,167 inequalities. The
:download:`audit <../../results/compact_distance_20261223/n9/speedjoint1lp/pass1/fixed_point_audit.json>`
finds no further reductions in its scope. The
:download:`first trial <../../results/compact_distance_20261223/n9/speedjoint1lp/positive1/round1.json>`
reached the solver time limit. A
:download:`smaller trial <../../results/compact_distance_20261223/n9/speedjoint1lp/positive2/round1.json>`
encountered numerical trouble. The
:download:`three separate comparisons <../../results/compact_distance_20261223/n9/speedjoint1lp/bounded1/result.json>`
gave no verified identity.

The :download:`ratio certificate <../../results/compact_distance_20261223/n9/speedjoint1lp/ratio1/result.json>`
uses the original inequalities to pay for every rounding error in a
proposed price vector. It bounds the mean of
:math:`1/\cosh^2 d(o,p)` over vertices by 0.809026
for the incenter :math:`o` in the proposed dimension-nine model.
The :download:`new geometric comparisons <../../results/compact_agtransfer1_data_20261224.json>`
include 64 lower bounds for polygon area from the change of the
interior angles in one Klein chart. These use no energy integral.

The :download:`count using disjoint facets <../../research/global_formulation/compact_angular_min_vertices.md>`
gives proposed lower bounds on the number of vertices in dimension nine.
With 14 facets the minimum is at least 130, and with more facets it
is at least 144. The :download:`polygon comparisons <../../research/global_formulation/compact_angular_jensen.md>`
weight each corner both by a constant and by the squared height of
the polygon. The :download:`example check <../../results/compact_agvertexturn1_data_20261224.json>`
uses the actual incenter and 1,148 corners. The new counts for
eight-faces with at least twelve facets vanish in this example.
The :download:`combined comparison <../../results/compact_distance_20261223/n9/vertexturn1lp/ratio1/result.json>`
improves the mean estimate to 0.808481. The
:download:`rational count check <../../results/compact_distance_20261223/n9/vertexturn1lp/counts1/result.json>`
verifies the 130-vertex bound and the upper bound
:math:`259457/1942056` on the number of facets per vertex.
A :download:`second rational identity <../../results/compact_distance_20261223/n9/vertexturn1lp/ratio3/result.json>`
gives normalized vertex mass below 0.456953. The numerical
solver reported an unknown status. The identity was checked
on every original column.

In dimension ten the :download:`small-face argument <../../research/global_formulation/compact_angular_small_facets.md>`
excludes a seven-face of type :math:`\Delta^4\times\Delta^2\times\Delta^1`.
It gives a lower bound of 226 vertices for the whole chamber.
The :download:`active graph <../../research/global_formulation/compact_angular_active_loads.md>`
counts ridges of labels three and five. A tree component develops
into a nine-chamber, which must have at least 130 vertices.
The :download:`example check <../../results/compact_agsmall10v1_data_20261224.json>`
tests one such tree in dimension eight. The
:download:`joint input <../../results/compact_distance_20261223/n10/small1lp/result.json>`
has 147,790 variables, 723,358 inequalities and 23,653 equations.
The :download:`exact reduction <../../results/compact_distance_20261223/n10/small1lp/pass1/progress.jsonl>`
leaves 123,113 variables and 670,058 inequalities.
The :download:`conditioned matrix <../../results/compact_distance_20261223/n10/small1lp/ready/result.json>`
passed the second fixed-point audit and native preflight.
The :download:`count identities <../../results/compact_distance_20261223/n10/small1lp/counts1/result.json>`
recover at least 226 vertices and 16 facets.
The :download:`distance comparison <../../results/compact_distance_20261223/n10/small1lp/ratio1/result.json>`
gives a mean of :math:`1/\cosh^2 d(o,p)` below 0.783243.

A separate :download:`facet count <../../research/global_formulation/compact_angular_facet_transfer.md>`
gives proposed minima of 132 and 232 vertices for whole chambers
in dimensions nine and ten. A :download:`nine-face with thirteen facets <../../research/global_formulation/compact_angular_nine_links.md>`
requires at least 96 vertices. The new
:download:`area and perimeter comparison <../../research/global_formulation/compact_angular_isoperimetry.md>`
is sharp for a regular right pentagon viewed from its centre.
The :download:`two-end comparison <../../research/global_formulation/compact_angular_reversal_costs.md>`
uses both endpoints of edges at large forks. The
:download:`eight-dimensional check <../../results/compact_agjoint10v1_data_20261224.json>`
uses 164 edges and 16 polygons with five or more sides.
Independent geometric review of these measurements remains open.

The :download:`joint edge measurements <../../research/global_formulation/compact_angular_strip_transfer.md>`
give two ends of an edge the same projected height. The
:download:`mixed products <../../research/global_formulation/compact_angular_mixed_square.md>`
compare directions in different components of one vertex.
The :download:`seven-dimensional face counts <../../research/global_formulation/compact_angular_prism_rigidity.md>`
use the incidence between prisms and eight-faces with eleven facets.
The :download:`updated example check <../../results/compact_agflow9v2_data_20261224.json>`
tests all 164 edge lengths and records 74 edges in the new variables.
In dimension nine the :download:`rational certificate <../../results/compact_distance_20261223/n9/twoend1lp/profile2/result.json>`
improves the upper bound on normalized vertex mass to 0.456725.
The :download:`selected count test <../../results/compact_distance_20261223/n9/twoend1lp/slice1/result.json>`
still allows fourteen facets. The higher-dimensional inputs
require independent review.

The :download:`check of the trial point <../../research/global_formulation/compact_angular_projection_cuts.md>`
eliminates unmeasured coordinates from combinations of original
rows. Even after this elimination the recorded trial violates
3,171 distinct comparisons. The
:download:`rank partition equations <../../research/global_formulation/compact_angular_rank_parts.md>`
count all the partners of a component at the same vertex. In
dimension nine, for instance, if one of three components has
rank three, each rank-two partner comes with a rank-four partner.
These checks leave the dimension bound open.

The :download:`proposed inradius estimate <../../research/global_formulation/compact_angular_contact_floor.md>`
uses the walls touching a largest ball. In the exceptional
nine-dimensional case a displacement of the centre improves
the clearance from every wall. This gives a candidate lower
bound of :math:`1/70` on :math:`\sinh^2 r_P` for :math:`n\ge 9`.
The :download:`inverse-height constraints <../../research/global_formulation/compact_angular_contact_moments.md>`
use one centre for all vertices. The example in dimension eight
uses the earlier constant :math:`1/232`.
On the strengthened dimension-nine model the
:download:`exact price check <../../results/compact_distance_20261223/n9/ball1lp/profile1/result.json>`
gives normalized vertex mass below 0.434819. It checks all 119,000
coordinates even though the numerical solver returned unknown.
In dimension ten the solver also returned unknown. The
:download:`rational correction <../../research/global_formulation/compact_angular_routes.md>`
uses the original rows to cancel residuals in an order chosen
to limit the cost of each cancellation. The
:download:`verified identity <../../results/compact_distance_20261223/n10/ball1lp/routes1/result.json>`
checks all 167,520 coordinates and gives normalized vertex mass
below 0.510031. A :download:`smaller LP <../../research/global_formulation/compact_angular_residual.md>`
then uses the residuals themselves as its objective. The
:download:`resulting identity <../../results/compact_distance_20261223/n10/ball1lp/residual2/result.json>`
gives an upper bound of 0.426723 after checking the full input again.
This count bound remains positive in dimension ten.

An edge retains the same walls at its two ends. The
:download:`rank comparison <../../research/global_formulation/compact_angular_rank_prices.md>`
uses their component ranks to bound how much weight can arrive
at each end. It gives 13,974 inequalities in dimension nine
and 23,473 in dimension ten without introducing variables for
the edge table. The
:download:`projection check <../../results/compact_edge_projection9v1_data_20261224.json>`
finds 147 violated inequalities at an approximate dimension-nine
trial. This tests the trial only. The
:download:`long polygon argument <../../research/global_formulation/compact_angular_outer_polygon.md>`
gives a separate proposed lower bound on the weighted number
of corners of polygons with at least five sides. Both geometric
arguments await independent review.

The :download:`replay in dimension nine <../../results/compact_distance_20261223/n9/rprice1lp/streamverified2/result.json>`
reconstructs all 122,654 original coordinates from a reduction to
97,184 variables and 571,265 inequalities. After the
:download:`conditioning audit <../../results/compact_distance_20261223/n9/rprice1lp/ready/result.json>`,
the previous price identity still gives an upper bound of 0.434819
on the enlarged model. The :download:`correction of the next proposal <../../results/compact_distance_20261223/n9/rprice1lp/residual3/result.json>`
gave only 0.481497, so the previous upper bound stands.

When deleting the end wall of an :math:`A_5` leaves an
:math:`A_4`, the opposite vertex must supply that component.
The :download:`branch comparisons <../../research/global_formulation/compact_angular_branch_prices.md>`
track its type as well as its rank. The
:download:`trial check <../../results/compact_branch_trial9v1_data_20261224.json>`
found 127 violations where the earlier comparison at the same
prices and threshold passed. This rules out one trial only.

The :download:`joint comparison <../../research/global_formulation/compact_angular_outside_prices.md>`
uses one incenter to measure every component that survives an edge
exchange. The :download:`column check <../../results/compact_tubecheck9v1_data_20261224.json>`
finds all coordinates for 53,795 proposed dimension-nine rows
in the existing model. The
:download:`dimension-ten check <../../results/compact_tubecheck10v1_data_20261224.json>`
does the same for 86,385 rows. The
:download:`saved trial in dimension nine <../../results/compact_tubecheck9v2_data_20261224.json>`
fails 846 proposed rows with measured coordinates. That trial
also fails some earlier constraints. The
:download:`example check <../../results/compact_agtube9v1_data_20261224.json>`
uses a mixture of balls for the radial moments at the actual face
volumes. The geometric implications remain under review.

The :download:`dimension-nine reduction <../../results/compact_distance_20261223/n9/tube1lp/pass1/progress.jsonl>`
including the 53,795 rows reached a fixed point at 97,184 variables
and 624,915 inequalities. The
:download:`independent replay <../../results/compact_distance_20261223/n9/tube1lp/streamverified1/result.json>`
reconstructed every original coordinate. The
:download:`conditioned matrix <../../results/compact_distance_20261223/n9/tube1lp/ready/result.json>`
passed the second audit and preflight with 33,528,820 nonzero
coefficients. The
:download:`simplex search <../../results/compact_distance_20261223/n9/tube1lp/subprice1/result.json>`
reached its time limit. The
:download:`interior-point proposal <../../results/compact_distance_20261223/n9/tube1lp/subprice2/result.json>`
gave a weaker bound after exact correction. Starting the
:download:`next search <../../research/global_formulation/compact_angular_increments.md>`
at the checked identity produced a small numerical improvement.
The :download:`exact check <../../results/compact_distance_20261223/n9/tube1lp/increment1/result.json>`
gave 0.434825 rounded up for its better step. The best checked
upper bound on normalized vertex mass stayed at 0.434819.

A :download:`direction search <../../research/global_formulation/compact_angular_tangent.md>`
followed by an exact step improved the
:download:`checked upper bound <../../results/compact_distance_20261223/n9/tube1lp/tangent1/result.json>`
from 0.43481805068 to 0.43481804791, both rounded up. The check
reads one row of the original matrix at a time. The decrease
leaves the six-decimal bound unchanged.

The
:download:`four-face comparison <../../research/global_formulation/compact_angular_weighted_four.md>`
separately relates polygon areas and four-face volumes through the
same projected center. All 45 rows passed on the
:download:`eight-dimensional example <../../results/compact_agfour9v2_data_20261224.json>`
even with adverse choices of the radial moments at the measured
volumes. The
:download:`dimension-nine trial <../../results/compact_fourcheck9v1_data_20261224.json>`
violates 22 of 50 rows. The
:download:`dimension-ten check <../../results/compact_fourcheck10v1_data_20261224.json>`
matches all 55 rows to existing variables. Neither dimension is excluded.

The :download:`combined comparison <../../research/global_formulation/compact_angular_flux_balance.md>`
includes the four-face rows and relates faces of dimensions two,
four, six and eight through the same center. On the
:download:`eight-dimensional example <../../results/compact_agflux9v1_data_20261224.json>`,
vertex heights certify 698 of 705 comparisons. Integrating along
the sides of the 316 polygons certifies the remaining seven.
The :download:`dimension-nine trial <../../results/compact_fluxcheck9v1_data_20261224.json>`
violates 166 of 848 inequalities, all on measured coordinates.
The :download:`dimension-ten check <../../results/compact_fluxcheck10v1_data_20261224.json>`
matches 1,033 inequalities to existing measurements. These rows
are separate from the registered reduction above and await review.

The :download:`side lengths <../../research/global_formulation/compact_angular_corner_lengths.md>`
and :download:`corner sectors <../../research/global_formulation/compact_angular_sector_variance.md>`
give further comparisons. All 975 inequalities passed on the
:download:`eight-dimensional chamber <../../results/compact_agfc9v1_data_20261224.json>`.
The :download:`same trial in dimension nine <../../results/compact_fccheck9v1_data_20261224.json>`
satisfied all 300 additional rows. It still fails 166 of the
1,148 inequalities. In
:download:`dimension ten <../../results/compact_fccheck10v1_data_20261224.json>`
all 1,378 rows use existing variables.

The :download:`angle of parallelism <../../research/global_formulation/compact_angular_parallelism.md>`
and the :download:`product estimate <../../research/global_formulation/compact_angular_shortened.md>`
give 396 further inequalities on the
:download:`eight-dimensional example <../../results/compact_agsp9v1_data_20261224.json>`.
All pass. The
:download:`dimension-nine trial <../../results/compact_spcheck9v1_data_20261224.json>`
satisfies all 462 such rows. In
:download:`dimension ten <../../results/compact_spcheck10v1_data_20261224.json>`
all 528 rows use existing columns.

The :download:`enclosing ball <../../research/global_formulation/compact_angular_contact_balance.md>`
relates the supporting vertices to heights from the original
incenter. Two additional comparisons count possible diameter
endpoints and account for the common energy of a singleton pair.
The :download:`control <../../results/compact_agcb9v1_data_20261224.json>`
checks the measurements on 41 vertices and five branch inverses.
The :download:`dimension-nine trial <../../results/compact_cbcheck9v1_data_20261224.json>`
fails the two comparisons just described. All five rows match
existing columns in
:download:`dimension ten <../../results/compact_cbcheck10v1_data_20261224.json>`.
Their geometric inputs await independent review.

Applying the same argument to
:download:`Coxeter sections <../../research/global_formulation/compact_angular_section_balance.md>`
uses the lower bounds for the enclosing radii in dimensions six
through eight. The
:download:`control <../../results/compact_agsectbal9v1_data_20261224.json>`
covers 46 incidences on two six-faces of label five.
The :download:`dimension-nine trial <../../results/compact_sectbalcheck9v1_data_20261224.json>`
passes all four rows. The
:download:`dimension-ten check <../../results/compact_sectbalcheck10v1_data_20261224.json>`
matches all eight rows to existing columns.

The :download:`diameter argument <../../research/global_formulation/compact_angular_diameter_edges.md>`
puts the two endpoints on distinct eligible edges. Counting both ends
of both edges gives at least four vertices of the eligible types.
The :download:`paired comparisons <../../research/global_formulation/compact_angular_paired_balance.md>`
also share the projected height between endpoints. The
:download:`example check <../../results/compact_agpairbal9v1_data_20261224.json>`
covers eight incidences on four edges.
In dimension nine the :download:`selected count LP <../../results/compact_distance_20261223/n9/tube1lp/edgecount1/result.json>`
attains chamber count :math:`1/132` at unit vertex count.
The :download:`exact evaluation <../../results/compact_diampoints1_data_20261224.json>`
shows that all four new count comparisons hold there. The point
with unused coordinates set to zero violates the three new height
comparisons. In ten dimensions both direct searches timed out. The
:download:`dual calculation <../../results/compact_distance_20261223/n10/ball1lp/diamprice1/result.json>`
on the same rows attains :math:`1/232`. Its
:download:`maximizer <../../results/compact_dpricepoints10v1_data_20261224.json>`
also passes all four counts. In each selected LP a second point has
zero chamber count and all four face counts positive. Mixing the
two points permits arbitrarily large minimum counts per chamber.
Neither dimension has been excluded.

The :download:`joint dimension-nine check <../../results/compact_agencl9v1_data_20261224.json>`
reproduces 1,626 proposed inequalities. The
:download:`registered model <../../results/compact_distance_20261223/n9/enclosure1lp/result.json>`
incorporates these rows on the same 122,654 variables. The
:download:`verified reduction <../../results/compact_distance_20261223/n9/enclosure1lp/pass1/result.json>`
leaves 97,184 variables and 626,538 inequalities. The
:download:`independent replay <../../results/compact_distance_20261223/n9/enclosure1lp/streamverified1/result.json>`
checks all the original coordinates and congruences.
In dimension ten the
:download:`comparison on polygons and three-faces <../../research/global_formulation/compact_angular_nested_balance.md>`
adds 12 inequalities to the 1,926 common comparisons.
The :download:`example check <../../results/compact_agencnest10v2_data_20261224.json>`
uses the original normals for 28 incidences on six faces.
The :download:`combined dimension-ten comparisons <../../results/compact_jointheightcheck10v1_data_20261224.json>`
use only the existing columns of the model with rank partitions.

The separate
:download:`fourteen-facet argument <../../research/global_formulation/compact_angular_fourteen.md>`
would require at least 15 facets and 144 vertices in dimension nine.
It uses the
:download:`three Gale possibilities <../../research/global_formulation/compact_angular_fourteen_intersections.md>`
for a seven-face without assuming its projected angles are Coxeter
angles. The
:download:`arithmetic argument <../../research/global_formulation/compact_bugaenko_extensions.md>`
excludes specified orthogonal additions to Bugaenko's lattice.
Both arguments await source review. Neither excludes dimension nine
or ten.

The :download:`Gale comparison <../../research/global_formulation/compact_angular_gale_stars.md>`
recovers all 31 vertices of the six-dimensional example in
:download:`210 exact tests <../../results/compact_agmcface9v1_data_20261224.json>`.
For arbitrary facet counts it uses the actual vertices on a
subset of walls. The :download:`three-face comparison <../../research/global_formulation/compact_angular_three_face_edges.md>`
counts short paths in the diagram on the walls through an edge.

Counting unions of facets gives proposed vertex minima of
:download:`164 in dimension nine <../../research/global_formulation/compact_angular_pair_union.md>`
and :download:`240 in dimension ten <../../research/global_formulation/compact_angular_pair_union_ten.md>`.
The :download:`local checks <../../results/compact_agpair9v1_data_20261224.json>`
verify the polynomial identities on 21 facets of two known chambers.
The counts would exclude the previous maximizers of the selected
ordinary-count LPs. Independent geometric review is pending.

Both :download:`dimension nine <../../results/compact_distance_20261223/n9/gale2lp/result.json>`
and :download:`dimension ten <../../results/compact_distance_20261223/n10/gale2lp/result.json>`
retain the original variables and constraints.
The :download:`exact comparison <../../results/compact_galesegment1_data_20261224.json>`
uses one count for each of the small facet classes. In dimension
nine the old maximizer puts positive mass on fourteen facets. In
dimension ten it assigns 232 vertices per chamber separately at
sixteen and seventeen facets. Adding a direction with zero chamber
count cannot change these classes. The test leaves other possible
distributions of chamber counts open.

The :download:`nine-dimensional reduction <../../results/compact_distance_20261223/n9/gale2lp/pass1/result.json>`
and :download:`independent replay <../../results/compact_distance_20261223/n9/gale2lp/streamverified1/result.json>`
leave 97,166 variables and 627,615 inequalities.
After :download:`preflight <../../results/compact_distance_20261223/n9/gale2lp/ready/result.json>`
the :download:`selected LP <../../results/compact_distance_20261223/n9/gale2lp/edgecount1/result.json>`
has exact maximum chamber count :math:`1/164` per vertex.
The :download:`full-model certificate <../../results/compact_distance_20261223/n9/gale2lp/gain1/result.json>`
gives :math:`V/M\le0.434817907410`, rounded up. The two objectives
use different normalizations.

The :download:`dimension-ten reduction <../../results/compact_distance_20261223/n10/gale2lp/pass1/result.json>`
and :download:`replay <../../results/compact_distance_20261223/n10/gale2lp/streamverified1/result.json>`
check all 983,988 original inequalities. They leave 137,826
variables and 919,564 inequalities.
After :download:`preflight <../../results/compact_distance_20261223/n10/gale2lp/ready/result.json>`
the :download:`selected LP <../../results/compact_distance_20261223/n10/gale2lp/edgecount1/result.json>`
has exact maximum :math:`1/240` chambers per vertex. The
:download:`transferred identity <../../results/compact_distance_20261223/n10/gale2lp/pool1/result.json>`
gives :math:`V/M\le0.426722955897`, rounded up. Larger price
searches in :download:`nine <../../results/compact_distance_20261223/n9/gale2lp/gain2/result.json>`
and :download:`ten <../../results/compact_distance_20261223/n10/gale2lp/gain2/result.json>`
reached their time limits without improving the verified bounds.

The separate :download:`integer growth argument <../../research/global_formulation/compact_angular_integer_growth.md>`
excludes the new count maximizer by counting each chamber first.
The proposed bounds of
:download:`166 vertices in dimension nine <../../research/global_formulation/compact_angular_equal_nine.md>`
and :download:`244 in dimension ten <../../research/global_formulation/compact_angular_equal_union.md>`
still require independent review. Neither was used in these two LPs.

The :download:`packing argument <../../research/global_formulation/compact_angular_pooled_growth.md>`
also applies to the single class of faces with arbitrarily many facets.
The :download:`chamber calculation <../../research/global_formulation/compact_angular_graded_growth.md>`
and :download:`exact checks <../../results/compact_agpg9v2_data_20261224.json>`
give :math:`G_4\le174G_3` in dimension nine and
:math:`G_4\le343G_3` in dimension ten.
Both saved zero-chamber directions violate these inequalities.
The perpendicular edge test
compares the same edges with the available disjoint facet pairs
in every containing face. Its auxiliary edge table is absent from
the registered LPs. The projected comparison
uses the available endpoint totals.

The :download:`two-column comparisons <../../research/global_formulation/compact_angular_component_growth.md>`
count facets perpendicular to the same set of walls. In dimension
nine the inequality :math:`M_{4,B_2}\le537M_{3,B_2}` cuts both
the exact count maximizer and its saved zero-chamber direction.
The :download:`affine stress method <../../research/global_formulation/compact_angular_face_stresses.md>`
and :download:`facet rank proof <../../research/global_formulation/compact_angular_separating_faces.md>`
bound growth from below in classes with no facet cutoff.
The :download:`first control <../../results/compact_agset9v1_failure_20261224.json>`
missed a common factor of two. After normalizing coefficients, the
:download:`nine-dimensional controls <../../results/compact_agset9v2_data_20261224.json>`
and :download:`ten-dimensional controls <../../results/compact_agset10v2_data_20261224.json>`
passed. The next registered extensions add
:download:`909 inequalities <../../results/compact_distance_20261223/n9/gale3lp/registration/result.json>`
and :download:`1,763 inequalities <../../results/compact_distance_20261223/n10/gale3lp/registration/result.json>`
without adding columns. The :download:`exact separation test <../../results/compact_agsegmentsv1_data_20261224.json>`
finds 13 and 29 violations at the respective positive solutions.
It uses only coordinates measured in the earlier count experiments.
These proposals await independent review. Neither dimension
has been excluded.

On each face a random linear function almost surely has one maximum.
The :download:`marked-face comparison <../../research/global_formulation/compact_angular_retained_polar.md>`
weights this maximum by a projection height common to all vertices of
the face. All 235 comparisons hold on the
:download:`dimension-eight example <../../results/compact_agmarkcap9v1_data_20261224.json>`.
In dimension nine the :download:`trial check <../../results/compact_markcapcheck9v1_data_20261224.json>`
finds eight violations involving only coordinates that were assigned.
For polygons a :download:`direct calculation of the angle <../../research/global_formulation/compact_angular_polygon_polar.md>`
passes the :download:`checks at 3,648 marked corners <../../results/compact_agpolygonpolar9v1_data_20261224.json>`.
It finds :download:`41 violations on the trial <../../results/compact_polygonpolarcheck9v1_data_20261224.json>`
using only assigned coordinates.
The full problem remains open.

Each edge in the :download:`endpoint LP <../../research/global_formulation/compact_walls/end_program.hpp>`
has one length shared between its two ends and its contacts with the
other walls. The :download:`local check <../../results/compact_cwe41_20261223.json>`
tests two actual farthest vertices of the eight-dimensional example.

The same lower bound on :math:`E` can be used at a second vertex
:math:`q`. Let :math:`H` be its height and :math:`f` the vector of heights
on its incident walls. If :math:`C` is their inverse Gram matrix, the
norm identity reads

.. math::

   f^\top C f = H^2 + E - 1.

The :download:`linear comparisons <../../research/global_formulation/compact_walls/vertex_energy.hpp>`
bound products on intervals. The :download:`example check <../../results/compact_cwe52_20261223.json>`
tests both forms of the comparison at 40 vertices for each of two
choices of maximum.

In dimension nine consider the incident type :math:`E_7+I_2(7)`.
The :download:`face bound <../../results/compact_cw198_20261223.json>`
gives at least :math:`239/250` on the five-dimensional face.
Less than :math:`11/250` remains for the orthogonal four-space.
The :download:`ambient calculation <../../results/compact_cw199_20261223.json>`
closes 13,958 boxes over both orientations of the pair. This excludes
one incident type at a chosen maximum. The
:download:`scope audit <../../results/compact_energy9audit20_20261223.json>`
identifies the remaining cases at that stage. The geometric arguments
await independent review.

Historical finite-volume certificates
---------------------------------------

The earlier v2 manuscript used corner weights for 57. Its
:download:`exact computation <../../audit/joint58_complete_lp_execution_20261110.json>`
and :download:`subsequent verification <../../audit/lp_rerun_report_execution_20261115.json>`
give the restricted minimax value 377. The
:download:`matrix checker <../../scripts/finite_volume_lp_matrix_20261106.py>`
requires retained data outside the public checkout. The
:download:`recovery records <../../notes/lp/existing_proof_lp_recovery_results_20261118.md>`
and :download:`completion acceptance <../../audit/existing_proof_lp_recovery_completion_root_acceptance_20261118.json>`
cover 57, 17 and 15. Their scope excludes the new height argument.
