# Compact distance calculations

The [results directory](../../results/compact_distance_20261223) contains
one tree per dimension. The `jointlp` and `jointsdp` models are
parents of the retained-angle extension at the end of this guide.
Each model retains the registration, exact input, local checks, fixed
point, replay and conditioning receipts. The joint models use
`scales.json` for conditioning. These numbers are units only. The
[matching lower and upper certificates](../../results/compact_distance_20261223/jointbounds/result.json)
refer to the original arrays.

## Replay on retained inputs

Run each job serially from the root under the repository watchdog.
Use a fresh name for each replay. These examples launch one worker at
a time. The LP replay checks the stored SoPlex vectors without invoking
the binary. The path checker bounds both objectives, including a fresh
primal check on all original SDP entries. For the rank, face and terminal extensions
the local check reconstructs both sets of arrays, verifies the input
records and checks a matching rational point and lower certificate.

~~~sh
root=results/compact_distance_20261223
run_compact_check() {
    record=$1
    shift
    python3 -B scripts/run_bounded_scientific_long_10gb_20261123.py \
      --parent-lock --ledger "results/$record.json" -- "$@"
}
for n in 9 10
do
    run_compact_check "compact_replay_lp$n" scripts/solve_compact_distance_lp.py \
        --model "$root/n$n/pathslp" --replay || break
    run_compact_check "compact_replay_sdp$n" scripts/check_compact_path_prices.py \
        --parent "$root/n$n" --output replay || break
    run_compact_check "compact_rank_replay$n" scripts/run_compact_distance_marginals.py \
        --parent "$root/n$n" --label replay --check-only || break
    run_compact_check "compact_rank_lp$n" scripts/solve_compact_distance_lp.py \
        --model "$root/n$n/marginallp" --replay || break
    run_compact_check "compact_face_replay$n" scripts/run_compact_face_model.py \
        --parent "$root/n$n" --label facereplay --check-only || break
    run_compact_check "compact_face_lp$n" scripts/solve_compact_distance_lp.py \
        --model "$root/n$n/facelp" --replay || break
    run_compact_check "compact_terminal_replay$n" scripts/run_compact_terminal_model.py \
        --parent "$root/n$n" --label terminalreplay --check-only || break
    run_compact_check "compact_terminal_lp$n" scripts/solve_compact_distance_lp.py \
        --model "$root/n$n/terminallp" --replay || break
    run_compact_check "compact_joint_lp$n" scripts/solve_compact_distance_lp.py \
        --model "$root/n$n/jointlp" --replay || break
done
run_compact_check compact_joint_replay scripts/check_compact_joint_optima.py \
    --root "$root" --output jointbounds --replay
~~~

Independently run `run_compact_check compact_time_test scripts/check_compact_time_rectangle.py`
to check the two stricter inequalities against the four retained rational points.
This local test uses the retained paths and makes no new optimization claim.

The LP maximizes \(1-\sum E_D\). The displayed minimum subtracts
the verified objective from one. The SDP proof expands explicit
nonnegative scalar multipliers and matrix quadratic forms, then
compares their sum with \(\sum E_D-b\) on the original arrays.
For the upper endpoint the checker tests a rational feasible point
in the relaxation. No native SDP result is used.

## Rebuild in a fresh results tree

Use the same watchdog function as above. Choose a new root and create
its two dimension directories with the model driver. Run the following
steps in order, stopping on errors. Every command in this section
denotes the arguments following the fresh record name in
`run_compact_check`. Substitute 9 and 10 separately for N.

1. Run `scripts/run_compact_distance_model.py --dimension N --output ROOT/nN`.
   This constructs the counts, LP and SDP inputs, then checks exact
   parent retention and the common optimal value.
2. Run `scripts/run_compact_distance_coupling.py --parent ROOT/nN`
   to form the coupled LP and SDP.
3. After both dimensions are present, run
   `scripts/check_compact_distance_prices.py --root ROOT --output ROOT/prices2`.
   The last model uses these checked upper bounds for its separation
   test. Its registration binds this record as well as its own inputs.
4. Run `scripts/run_compact_distance_paths.py --parent ROOT/nN`.
5. Run `scripts/run_compact_distance_marginals.py --parent ROOT/nN`.
   This binds the [local prices](compact_distance_marginals.md) and
   the saved source and calculation records for those inputs.

6. Run `scripts/run_compact_face_model.py --parent ROOT/nN`.
   It verifies the [shared distance inputs](compact_face_distances.md),
   including the angle and interval tests, and checks the original
   matrix equalities and inequalities for the two exact certificates.

7. Run `scripts/run_compact_terminal_model.py --parent ROOT/nN`.
   This checks the [terminal comparisons](compact_terminal_distances.md),
   including the connected and singleton interval covers. The lower
   and upper certificates agree on both original models.

8. Run `scripts/run_compact_joint_angles.py --parent ROOT/nN --role lp`,
   then `scripts/run_compact_joint_sdp.py --parent ROOT/nN`.
   The latter verifies the identities between the LP rows and the
   diagonal entries of the larger matrices and keeps both explicitly.
   Use the separate SDP driver. The
   [initial combined driver](../../results/compact_joint9sdpreg1_failure_20261223.json)
   failed the literal retention test, and an
   [intermediate check](../../results/compact_joint9sdpreg2_failure_20261223.json)
   assumed equal variable lists despite the extra parent SDP variables.
   The successful driver checks inclusion and the full cone comparison.
   Once both dimensions are present, run
   `scripts/check_compact_joint_optima.py --root ROOT --output jointbounds`.
   It checks both sides directly, including every PSD block.

For each of the fourteen registered models per dimension, put F equal to
its directory. The separately validated counts input has its own direct
check. Follow the [constraint workflow](CONSTRAINT_WORKFLOW.md) with
the following arguments.

~~~text
scripts/prepare_conic_model_20261125.py --original F/model.json --registration F/registration/result.json --output F/pass1
scripts/verify_conic_reduction_chain_20261125.py --prepared F/pass1 --output F/verified
scripts/export_ready_global_sdp_20261125.py --prepared F/pass1 --verified F/verified --reference F/reference.json --output F/ready
~~~

Use `--reference F/scales.json` instead for the two joint models.
Resume an incomplete reduction in a fresh directory and replace
the pass number in the later commands. A checkpoint by itself does
not certify a fixed point. The scalar solver checks the final gate
and then reads the exact original arrays for SoPlex. Run
`scripts/solve_compact_distance_lp.py --model F`
on the path LPs, sorted rank LPs, face LPs, terminal LPs, joint LPs and the ten-dimensional coupled LP.
Finish by running the path checker above with the rebuilt
root and output name `tight`. Preserve earlier
[open or failed trials](../../results/compact_open_trials_20261223.json).
The [geometric inputs](compact_projection.md) have separate proof
and review requirements. None of these calculations changes an
accepted dimension bound.

## Why two time thresholds leave the minimum unchanged

Here we test the [terminal arrays](compact_terminal_distances.md#checking-the-lp-and-sdp)
before adding the [joint tables](compact_joint_angles.md).
The [first modified point](../../results/compact_obstruction2_20261223.json)
survives the comparisons (T) on positions 1 and 3 and (F) on
the first five positions. Using (T) on positions 1 and 2 separates it.
There is a stronger obstruction. The
[eight-atom mixture](../../results/compact_allrect2_20261223.json)
and a [second mixture](../../results/compact_spreadtimes1_20261223.json)
pass **every** comparison (T), even if the thresholds, scale ratio
and forbidden gap can vary separately for every pair. Both have
energy \(9/10\) in all four terminal arrays and pass (F).
Only the connected \(D_n\) mass is positive. The second also passes
the six-position comparisons and the bound on the first residual.
The atoms describe selected distance moments. No claim of an
underlying chamber or even a joint law for all the moments is needed.

Here is the continuum check. For a fixed pair write \(m,n'\) for the
two means, \(s,v\) for the variances and \(p,q\) for the mean squared
scales. In the notation of
[(T)](compact_terminal_distances.md#separating-a-trial-point-by-two-time-thresholds),
take \([k,k']\) enclosing the correlation, \(a_-\le a\) and \(b_+\ge b\)
for the gap and put
\[
  \rho=\frac{\mathbb E(tu-B)-k-a_-\sqrt{pq}}{1-k'}.
\]
Round the square root down. By the arithmetic and geometric mean
inequality a violation of (T) requires the sum of the two mean
squared penalties to be strictly less than \(\rho\). When
\(\rho\le0\) this stops the test, also for all larger left endpoints.
Otherwise the programs check \(\rho<1\). For \(T\le m\) the first
penalty is at least one. For \(T>m\) completing a square gives
\[
 \frac{s+(m-x)^2}{(T-x)^2}\ge\frac{s}{s+(T-m)^2}.
\]
Split \(\rho\) into two positive shares exceeding the respective
penalties. If the first share lies in \([L,H]\), then necessarily
\[
 T\ge X=m+\sqrt{s(1-H)/H},\qquad
 U\ge Y=n'+\sqrt{v(1-\rho+L)/(\rho-L)}.
\]
This interval of shares is excluded if \(X\ge1\) or \(Y\ge1\),
or if
\[
 XY-k'\ge b_+\sqrt{(1-X^2)(1-Y^2)}.
\]
Indeed this contradicts the strict rectangle condition on \(T,U\).
The [checker](../../scripts/check_compact_all_rectangles.py) bisects
\([0,\rho]\) at most eight times. It checks successive gaps starting
at labels 2 through 11 and covers the remaining infinitely many gaps
using the lower endpoint for label 12 and upper endpoint one.
This suffices for all forbidden subintervals as well. Zero masses
contribute zero in every row.

### A scalar comparison that sees two separated bands

For each of two positions choose half-length values \(0<a<b<1\)
as in the [first check](../../scripts/check_compact_two_bands.py)
or [second check](../../scripts/check_compact_shifted_bands.py).
Write \(\delta=1/50000\) and
\[
 P(w)=\frac{(1+\lambda w)(w-a)^2(w-b)^2}{(1+w^2)^2},\qquad
 \lambda=\frac{2(a+b)(1-ab)}{(a+b)^2+2ab-a^2b^2-1}.
\]
For these choices \(\lambda>0\). The numerator coefficients satisfy
\(g_3=g_1+g_5\), so \(P\) is a linear combination of
\(1,t,wt/2,t^2,w\) with \(t=2w/(1+w^2)\). Thus a single row can use
\[
        C(w)=16P(w)/((b-a)^2\delta^2).
\]
Outside both bands of radius \(\delta\) it is at least one since
the farther root is at distance at least \((b-a)/2\).

With the respective choices on the two positions the row is
\[
 C_i(w_i)+C_j(w_j)+100(|R_i|^2+|R_j|^2)+t_i\ge\tau .
\]
Take \((i,j,\tau)=(2,4,.896)\) or \((3,5,.930)\). It remains
to check the bands. Here both times are below \(.97\), so any
nonzero residual costs at least \((1-.97^2)/3>.01\). With zero
residuals the upper band at \(i\) already gives \(t_i>\tau\).
The lower band at \(i\) puts the required angle in a forbidden
gap for either band at \(j\), by monotonicity of
\((t_i t_j-K)/(h_i h_j)\) where positive. The
[first enclosure](../../results/compact_twoband1_20261223.json)
uses the gaps after labels 3 and 5. The
[second](../../results/compact_shiftband1_20261223.json) uses
those after labels 3 and 6. They separate the respective mixtures.
The scalar comparisons are diagnostics. The registered joint SDP
uses the [matrix argument](compact_joint_angles.md#what-the-matrix-adds).
That two-point argument assumes \(h>0\) at both prescribed values
on each axis, as holds in the displayed applications. At \(h=0\)
the tilt test could admit a positive exceptional mass.

Replay these local checks with the same serial function and fresh
record names, using the scripts
`check_compact_terminal_obstruction.py`, `check_compact_all_rectangles.py`,
`check_compact_spread_times.py`, `check_compact_two_bands.py` and
`check_compact_shifted_bands.py` in `scripts/` with no arguments.
They use the retained inputs. The earlier
[first point](../../results/compact_obstruction1_failure_20261223.json)
and [path binding error](../../results/compact_allrect1_failure_20261223.json)
supply no certificate.

## A path test using the angle with the old wall

The following is a local comparison on the original coordinates.
Its role is to identify a defect of a moment solution. Its effect
on the optimum would need a separate proof.

Use the [same vertex and scales](compact_joint_angles.md#geometry-and-scope)
and write \(C\) for the inverse old Gram matrix. For any path \(P\)
of six nodes in a component of rank at least seven form
\[
 S(P)=\sum_{i\in P}|R_i|^2+
 \sum_{ij\ {\rm successive}}\big(t_i t_j-K_{ij}
                                  +2(1-\delta_{ij})\big).
\]
For a repeated opposite the summand exceeds one. For distinct
opposites the product bound \(t_i t_j\ge K_{ij}\) follows by
acuteness and positivity on the retained normals. Thus \(S(P)<e\)
forces distinct successive opposites, adjacent products between
\(K_{ij}\) and \(K_{ij}+e\), and every residual square below \(e\).

There is a simple extra test when the intervals force \(R_i=0\).
The scalar product of the old and opposite unit normals is then fixed
\[
       -c_i\cdot n_i=\frac1{\sqrt{C_{ii}(1-t_i^2)}}.          \tag{N}
\]
Indeed \(U_i\cdot n_i=1/\sqrt{C_{ii}}\) and the scale of the
opposite wall is \(\sqrt{1-t_i^2}\). This comparison applies to
disjoint walls as well. Every positive product below one in (N)
must be \(\cos(\pi/m)\) for an integer \(m\ge3\).

For clarity, here is the interval proof. Start with an interval
for the first squared time. Propagate the adjacent product bounds
after squaring, intersecting each new interval with \([0,1]\).
For a node with upper endpoint at most \(1-3e\), the residual
vanishes. Otherwise a retained contact would imply
\(1-t_i^2\le3|R_i|^2<3e\). On two consecutive such nodes the
opposite product divided by the scales is below \(1/3\), hence
zero. So the product of the squared times is exactly \(K_{ij}^2\).
Propagate again, in both directions, and apply (N) on all nodes
where it is available. For nonconsecutive pairs use the
[two-sided bounds](compact_joint_angles.md#six-successive-positions).
The check retains separate angles through label 32 and the entire
interval from \(\cos(\pi/33)\) to infinity. It subdivides only the
initial squared time. Endpoints of every bisection belong to both
children.

The simple types use \(K_{ij}^2=C_{ij}^2/(C_{ii}C_{jj})\) with
a rational inverse. In \(B_r\), take normals
\((e_i-e_{i+1})/\sqrt2\) followed by \(e_r\), with signs chosen
consistently. The duals are \(\sqrt2\) times the successive prefix
sums except for the final full sum. Thus \(C_{ii}=2i\) except
\(C_{rr}=r\) and \(K_{ij}^2=i/j\) for \(i<j\). All of these
calculations still hold with other components present. Averaging
and using the lower enclosure for \(K\) makes \(S(P)\ge e\)
a scalar LP row. The constant term \(e\) and each constant
in \(S(P)\) are multiplied by the occurrence mass.

The same idea yields a row for an individual node. If \(0\le a<b<1\)
is an interval of times excluded by (N) for a zero residual, then
\[
 (t_i-a)(t_i-b)+\frac{3(b-a)^2}{4(1-b^2)}|R_i|^2\ge0 .
\]
Outside the interval the product is nonnegative. Inside, the
residual square is at least \((1-b^2)/3\) while the negative
part of the product is at most \((b-a)^2/4\).

### Why the extra angle matters

The first
[two](../../results/compact_chainsep1_failure_20261223.json)
[checks](../../results/compact_chainsep2_failure_20261223.json)
using only angles between opposite walls left an interval inside
\(A_9\). The obstruction is exact. On the seven middle positions
2 through 8 set
\[
 t_5^2=r=\frac{89+\sqrt{1441}}{162},\qquad
 t_i t_{i+1}=K_{i,i+1},\qquad R_i=0 .
\]
This gives \(t_3^2=t_7^2=27r/28\). The contacts on pairs 3,5
and 5,7 are \(1/2\), since \(r>2/3\) and
\(81r^2-89r+20=0\). The other nonsuccessive pairs are all
disjoint by direct substitution. The opposite angles alone thus
permit score zero on this interval. But at the central node
the square in (N) is \(1/(5(1-r))\), strictly between the squares
of the cosines for labels 11 and 12. Consequently no actual
vertex can supply these data.

### Results and scope

The [full path check](../../results/compact_chainsep4_20261223.json)
proves \(S(P)\ge1/500\) on all 46 paths of six nodes, up to path
reversal, in \(A_r,B_r,D_r\) for \(7\le r\le10\) and \(E_7,E_8\).
These are all the large components left by the proposed component
reduction. It verifies the central calculation above. In the four
registered \(A_n\) assignments every six-node score is below
\(1/10^6\), including the outward rounding allowance. In the
\(B_n\) assignments from the LP solver the mean square of
\(t_8-1/2\) in rank nine is \(-1/4\), and that of
\(t_1-171/250\) in rank ten is below \(-.099\). The time Gram in
the SDP already rules out these last two defects.
Run [the checker](../../scripts/check_compact_joint_separation.py)
without arguments under the watchdog. The
[five-node trial](../../results/compact_chainsep5_failure_20261223.json)
left a central interval in \(A_7\). No uniform five-node claim is made.

## What even simultaneous angle data miss

In both dimensions there is a stronger obstruction than independent
marginal laws. One rational list of half-lengths passes the original
joint LP and SDP, including the unmodified objective and all cones,
at \(9/10\) in dimension nine and \(23/25\) in dimension ten. It
also passes the six-position tests. Its angle intervals are
compatible on **all** pairs simultaneously. This is an upper
certificate in each relaxation. Only the nine-dimensional one is
asserted here to be optimal. The [full check](../../results/compact_pureangles3_20261223.json)
uses [one reproducible construction](../../scripts/check_compact_chain_angles.py).
Run that script with no arguments under the serial watchdog.

Here is the construction. Use \(A_n\), no transverse parts and
distinct opposites on all axes. Use the labels below on the first
five positions and reflect them about the middle.

| Rank | 12 | 23 | 13 | 34 | 45 |
|---|---:|---:|---:|---:|---:|
| 9 | 2 | 3 | 7 | 4 | 3 |
| 10 | 2 | 3 | 5 | 4 | 6 |

Every remaining opposite pair has product strictly below \(-1\).
So does each opposite with the old wall it replaces. All other
old-to-new products vanish. With \(x\) the time at one end of a
prescribed contact of magnitude \(g\) and old correlation \(k\),
the time at the other end is
\[
 L(x;k,g)=\frac{kx+g\sqrt{(1-x^2)(x^2+g^2(1-x^2)-k^2)}}
                 {x^2+g^2(1-x^2)}.
\]
Indeed on \(k<x<1\) this is the unique solution of
\(xy-k=g\sqrt{(1-x^2)(1-y^2)}\). The left side increases with
\(y\) and the right side decreases. Thus \(L\) decreases with
\(x\) and increases with \(k,g\).

Choose the second time, compute the first and third from it,
and bisect to satisfy the contact on 13. This determines the
fourth and fifth times by the same formula. The rational checker
rounds the half-length parameters and verifies all products against
the outward correlation enclosures. In particular the time and angle
part alone could be put on one atom of each pair table with the
appropriate label. The other part of the assignment gives the
centre projections from the concave majorant of the partial sums
required by the edge and height rows. Only direct substitution into
the original matrices is used to certify it.

There is also a nearby **exact** list of times satisfying the actual
pair products, without rounding the correlations. On either side of
the proposed second time, at distance \(10^{-9}\), the computed
contact on 13 brackets the target strictly. The map is continuous
throughout that bracket. The checker encloses the remaining times
by monotonicity, checks every dotted product and proves the times
change by less than \(10^{-6}\). This gives a local list of normals
\(c_i=(t_i p-U_i)/\sqrt{1-t_i^2}\). It does not show that the
listed walls bound a compact chamber. In fact the next check rules
out those data at a farthest vertex.

### A short exclusion using a common centre

Fix bands of radius \(10^{-4}\) around the rational times
\(\tau_i\) just constructed. Write \(L_i,H_i\) for the resulting
lower and upper bounds on \(t_i\) and \(a_i,b_i\) for the bounds
on \(h_i=\sqrt{1-t_i^2}\). Assume also that every \(|R_i|\le10^{-4}\).
Then every \(R_i\) vanishes by \(h_i^2\le3|R_i|^2\) for a tilt.
Use \(X_i=x\cdot U_i\) and \(F_i=(t_i-X_i)/h_i\). For a pair of
opposites take bounds \(g\le -c_i\cdot c_j\le G\) by interval
substitution. By the
[two wall comparisons](compact_terminal_distances.md#disjoint-walls-and-scaled-heights),
\[
 \frac{X_i}{b_i}+\frac{X_j}{b_j}\ \ge\
 \frac{L_i}{b_i}+\frac{L_j}{b_j}
 -\sqrt{\max\{2(1-g),4(G-1)/(G+1)\}}.
\]
Indeed the subtracted quantity bounds \(F_i+F_j\) in both cases.
Meeting walls use the projection to their common face. Disjoint
walls use both feet of their common perpendicular. All other wall
inequalities hold by acuteness, since the projected point adds
nonnegative multiples of the two normals and each foot is a positive
combination of them. No estimate on a heavy Coxeter face is needed.

The following nonnegative multipliers on the pairs suffice. Indices
start at one. The checker rounds the square roots outwards.

| Rank | Pairs and multipliers |
|---|---|
| 9 | \((1,3),(7,9)\) each 13010, \((1,9)\) 9140, \((3,4),(6,7)\) each 365 |
| 10 | \((1,10)\) 23711, \((3,4),(7,8)\) each 3218, \((5,6)\) 6273 |

If their sum gives \(x\cdot V\ge d>0\), then
\(\|x\|^2\ge d^2/\|V\|^2\), with an upper enclosure on the
squared norm obtained from the old correlations. This gives
**more than 1.13 and 1.18** respectively. The checker also tests
optional stronger estimates on heavy faces. Only integer multipliers
and exact inequalities enter the proof.

Consequently a valid linear cut on the original moments, in
either connected event, is
\[
 \sum_i \big((t_i-\tau_i)^2+|R_i|^2\big)\ge 10^{-8}.
\]
If this failed the preceding argument would apply. In the averaged
row the right side and the constant terms carry the event mass.
The exclusion is local to the prescribed bands. The exact optimum
of the registered models is unchanged by this diagnostic.

## Four walls at the lighter end of a chain

This gives a comparison on the original transverse moments which
does not require the trial times above. It is a proposed geometric
input, separate from the registered programs. For a connected
\(A_n\) at the original farthest vertex, \(n=9,10\), let \(I\)
consist of the first four and last four positions. Then
\[
       \sum_{i\in I}|R_i|^2\ \ge\
       \begin{cases}1/363& n=9,\\[1mm]3/625& n=10.\end{cases}       \tag{P}
\]
In particular the scalar cut excludes **all** zero-residual
assignments on a full chain. After averaging, multiply the right
side by the mass of \(A_n\). The time and angle models would have
to retain occurrences with a nonzero residual.

### The geometric reduction

Use \(N=n+1\) coordinates of sum zero with old normals
\((e_i-e_{i+1})/\sqrt2\). Write \(X_i=x\cdot U_i\).
By reversal, the squared norm of the first four coordinates of
\(x\) is less than \(1/2\). Indeed the first and last four
coordinates are disjoint and \(|x|^2<1\). Since \(x\) has sum
zero we can use the vectors
\[
 P_i=\sqrt{\frac{N}{i(N-i)}}\,(e_1+\cdots+e_i),\qquad
 X_i=x\cdot P_i,\qquad
 P_i\cdot P_j=\frac{N\min(i,j)}{\sqrt{ij(N-i)(N-j)}}.
\]
Only this last Gram changes on dropping the centering term.
In all wall calculations use the true correlations
\(K_{ij}^2=i(N-j)/(j(N-i))\) for \(i<j\) and
\(d_i=C_{ii}=2i(N-i)/N\).

Assume first that all four \(R_i\) vanish. The opposite walls
are distinct, with
\[
 c_i=(t_i p-U_i)/h_i,\quad F_i=(t_i-X_i)/h_i>0,\qquad
 \beta_i=-c_i\cdot n_i=\frac1{h_i\sqrt{d_i}},\quad
 \gamma_{ij}=-c_i\cdot c_j=\frac{t_it_j-K_{ij}}{h_ih_j}.
\]
The function \(F\) is the same normalized interior functional
throughout. Both types of contact belong to
\(\{\cos(\pi/m):m\ge2\}\cup(1,\infty)\). The initial interval
for \(t_i\) has lower endpoint \(\max_{j\ne i}K_{ij}\) on the four
positions. For its upper endpoint use
\(t_i^2\le T(N/(2(N-i)))\) from \(J(t_i)\le X_i\) and Cauchy,
with [the edge functions \(J,T\)](compact_projection.md#one-point-one-energy-budget).
In particular each upper endpoint is strictly less than one.

### The comparisons on each interval

Take a closed box of the four times. Enclose the native contacts
and pair contacts by their displayed formulas. Intersect each
enclosure with the allowed spectrum and keep the hull. For the
infinite part keep the whole interval starting at label 33.
Empty intersections are impossible. Contract the times by the
inverse of (N) and the monotone formula \(L\) above. In the
latter formula if the input could be at or below \(k\), one
remains a valid upper endpoint. Inconsistent lower endpoints
eliminate the box. The checker repeats this contraction three
times using outward rational enclosures. Each step retains any
actual times in the box.

The following rows use the [marked height bound](compact_marked_wall.md)
and, for a bond of label at least four, the
[face distance estimate](compact_face_distances.md#a-distance-matrix-for-each-heavy-pair)
with [the raised floors](compact_terminal_distances.md#the-same-radius-bound-on-every-coxeter-face)
\(b_7=.607,\ b_8=.6975\). Use \(b=0\) on all other
meeting pairs. These inputs remain under review.

* Use \(X_i\ge J(t_i)\), \(F_i\le11/20\). For meeting unit
  walls \(c,d\) with \(\gamma=-c\cdot d\), use
  \[
       sF(c)+tF(d)\le
       \sqrt{(1-b)(s^2+t^2-2st\gamma)},\qquad s,t\ge0 .
  \]
  This follows by projection onto the span of the two normals
  and the face bound, or by Cauchy at a common vertex if \(b=0\).
  For disjoint walls use both foot inequalities
  \(\gamma F(c)+F(d)\le\sqrt{\gamma^2-1}\) and its reverse.
  Use their summed bound from the preceding section if the
  interval straddles one.

* For a native pair take \(d=n_i\). For a meeting pair this
  gives \(F_i+\beta_i F(n_i)\le
  \sqrt{(1-b)(1-\beta_i^2)}\). For a disjoint pair it gives
  \(F_i+F(n_i)/\beta_i\le\sqrt{1-1/\beta_i^2}\).
  When only the first four coordinates are used, drop the
  nonnegative old height at position four. Elsewhere expand
  \[
  F(n_i)=\sqrt{d_i}X_i-\tfrac12\sum_{j\sim i}\sqrt{d_j}X_j .
  \]
  In the meeting case one may replace \(\beta_i\) by its
  lower bound in the first inequality since \(F(n_i)>0\).

* For a pair of meeting opposites let \(k=K_{ij}\). The
  plane point with products \(t_i,t_j\) on \(U_i,U_j\) is
  feasible in Klein coordinates. In fact its displacement is
  \(y=((t_i-kt_j)U_i+(t_j-kt_i)U_j)/(1-k^2)\).
  The coefficients are positive and \(1-|y|^2=
  h_i^2h_j^2(1-\gamma_{ij}^2)/(1-k^2)>0\).
  The old wall tests follow from duality, the two opposite
  products vanish and all other walls pass by the positive
  combination in [formula (3)](compact_projection.md#releasing-two-directions).
  Therefore
  \[
  (t_i-kt_j)X_i+(t_j-kt_i)X_j\ge
        1-k^2-h_i h_j\sqrt{(1-k^2)(1-\gamma_{ij}^2)}.
  \]

* For a third opposite \(c_f\) project it off a meeting pair
  \(c_i,c_j\). With \(g=\gamma_{ij}, l=\gamma_{if}, m=\gamma_{jf}\)
  use the [projection comparison](compact_schur_distances.md)
  \[
  F_f+cF_i+dF_j\le\sqrt{|1-cl-dm|},\qquad
  c=(l+gm)/(1-g^2),\quad d=(m+gl)/(1-g^2).
  \]
  If the residual square is positive all three walls meet
  and Cauchy applies. If it is negative the projected normal
  normalizes to a feasible point. Its products with the two
  base walls vanish, the third product is negative and every
  other wall passes by acuteness and the positive combination.
  A zero square would give a forbidden null ray. If \(g=0\)
  and \(l^2+m^2<1\), also use
  \[
   F_f+(l+s)F_i+(m+t)F_j\le\sqrt{1-l^2-m^2+s^2+t^2}.
  \]
  This is Cauchy at the common vertex on the same linear
  combination of normals.

All the lower rows have nonnegative coefficients on the \(X_i\).
The conversion of an upper bound on the heights uses their
positivity and \(F_i\ge (L_i-X_i)/b_i\), where \(L_i\) is the lower
time endpoint and \(b_i\) the upper bound on \(h_i\). Negative
coefficients after expanding an old height may always be increased
to zero. Round the coefficients up and the demands down.

### The small LP certificates and the tilt bound

For any nonnegative sum of these lower rows write
\(\sum w_i X_i\ge d>0\). Use
\[
                   2d^2\ge\sum_{i,j}w_i w_j P_i\cdot P_j .
\]
This contradicts the strict half budget. It is the same
projection certificate as in the maximum-height argument, with
a budget of \(1/2\). The checker uses a single row when possible,
otherwise it proposes weights by coordinate ascent and checks
the final integer combination exactly against an upper bound
on the Gram. If the comparison fails, split a longest time interval
into two closed halves. Both children must pass.

Run [the prefix checker](../../scripts/check_compact_pure_prefix.py)
with `--size 4 --heavy` under the watchdog. The
[complete check](../../results/compact_prefend5_20261223.json)
visited 1,005 boxes in dimension nine, with 490 terminal price
comparisons and 13 empty boxes. In dimension ten there were
589 boxes, 282 terminal price comparisons and 13 empty boxes.
Thus at least one of the first four residuals at the lighter end
is nonzero. For that index
\[
 |R_i|^2\ge(1-t_i^2)/3\ge
       \tfrac13\left(\frac{1-N/(2(N-4))}{1+N/(2(N-4))}\right)^2.
\]
This proves (P). The argument used only a local axial hypothesis.
It excludes no whole connected type with arbitrary tilted walls.

The [earlier three-wall comparison](../../results/compact_lightprice4_20261223.json)
requires a perpendicular first opposite pair and a nonperpendicular
second pair. Run [its checker](../../scripts/check_compact_light_triple.py)
without flags. It uses the same projection argument on three
positions, without the heavy-face or marked height estimates.
The [right second pair](../../results/compact_lightprice6_failure_20261223.json)
was unresolved with only those positions. The earlier
[large search](../../results/compact_allpure1_trace_20261223.jsonl)
reached the [time limit](../../results/compact_allpure1_failure_20261223.json).
The [first](../../results/compact_prefend1_failure_20261223.json),
[second](../../results/compact_prefend2_failure_20261223.json),
[third](../../results/compact_prefend3_failure_20261223.json)
and [fourth](../../results/compact_prefend4_failure_20261223.json)
prefix attempts are retained as open calculations. None is used
to establish (P).

### Three walls in dimension ten

For \(n=10\), take the first and last **three** positions. The same
argument uses \(11/16\) in place of \(11/14\) for the bound on
\(J(t_i)^2\). Thus \(h_i\ge5/27\) at the lighter end. The
[three-position run](../../results/compact_prefend9_20261223.json)
with `--size 3 --ranks 10 --heavy` visited 217 boxes. There were
107 terminal price comparisons and two incompatibilities. This gives
\[
 \sum_{i\in\{1,2,3,8,9,10\}} |R_i|^2\ge25/2187 .
\]
[Three in dimension nine](../../results/compact_prefend6_failure_20261223.json)
and the attempts without the heavy face bounds
[in nine](../../results/compact_prefend8_failure_20261223.json)
and [in ten](../../results/compact_prefend7_failure_20261223.json)
did not close. Use the four-position result in nine dimensions.

## Measuring a tilt by the retained walls

At a farthest vertex, the length of the part of an opposite normal
perpendicular to its edge cannot be large if all its projections
on the old walls are small. There is a linear way to express this
on the original coordinates.

Write \(G\) for the Gram matrix of **all** old unit normals, \(C=G^{-1}\),
and \(\omega_j=\sqrt{C_{jj}}U_j\) for their dual basis. Remove normal
\(i\) and project the other duals to the span of the retained normals.
The vectors
\[
 D_j=\omega_j-(C_{ij}/C_{ii})\omega_i,\qquad
 d_j=|D_j|^2=C_{jj}-C_{ij}^2/C_{ii}\quad(j\ne i)
\]
are the dual basis there. Indeed, they are perpendicular to \(U_i\)
and have the required products with the retained normals. The
residual \(R_i\) belongs to this span. Its coordinates are
\(b_j=R_i\cdot n_j=-\ell_i c_i\cdot n_j\ge0\) by acuteness.
The triangle inequality gives
\[
  \ell_i-h_i \ \le\ |R_i|\ \le
  \sum_{j\ne i}\sqrt{d_j}\, b_j,\qquad
  b_j=\sum_k G_{jk}\sqrt{C_{kk}}\,(R_i\cdot U_k).             \tag{U}
\]
Here \(\ell_i^2=h_i^2+|R_i|^2\) and \(R_i\cdot U_i=0\).
There is no upper bound on a dotted label in this proof.

Retain just the inequality between the two ends of (U). For a
connected diagram, summation uses the existing transverse coordinates,
the wall scale and the sum of \(h_i\), which is the mass minus
\(2Y_i\). For a split diagram the sum must include the other
components too. One cannot discard their terms. On a connected
chain, bound the positive diagonal term of \(b_j\) upwards and
the two subtracted neighbor terms downwards. This is valid because
the products \(R_i\cdot U_k\) are nonnegative by the inverse positivity
of the retained Gram. Then multiply by upper bounds on \(\sqrt{d_j}\).

There is also a first-moment consequence of the end calculation.
Take the same index set as in (P) for nine and the six indices
above for ten. The nonzero residual found at the lighter end
has \(\ell_i\ge2h_i/\sqrt3\). Thus
\[
 \sum_{i\in I}(\ell_i-h_i)\ge(2/\sqrt3-1)
 \begin{cases}1/11& n=9,\\5/27& n=10.\end{cases}
\]
Both comparisons survive averaging with the mass of the connected
chain on the right of this last display.

### A diagnostic at the exact minimum

Run [the tilted moment checker](../../scripts/check_compact_tilted_moments.py)
under the watchdog with no flags. Its
[four checks](../../results/compact_tiltpoint6_20261223.json)
use rational assignments supported on \(A_9,A_{10}\) and verify
every entry of the original LPs and SDPs, the matching lower
certificates and energy \(9/10\). The times have zero variance.
The wall scales are \(6h_i/5\) and the diagonal residual moments are
\(11h_i^2/25>1/20\) at every position. Consequently these points
pass (P), the three-position refinement and all six-node path tests.
For the latter, each edge term is nonnegative since all the distinctness
indicators are one and every time product is at least its lower
correlation endpoint. The zero-residual hypothesis of (N) never holds.

They also pass every rectangle comparison (T). For each pair the
checker verifies \(B\ge0\) and uses \([L,U]\) enclosing the true
correlation. A rectangle missing the deterministic times has penalty
at least \(1-k\), which suffices. For one containing both times,
its gap endpoint \(b\) has to exceed \((tu-U)/(h_i h_j)\).
If this last quotient is at least one there is no such gap. Otherwise
the checker exhibits an integer \(m\) with
\[
   \frac{tu-L-B}{\ell_i\ell_j}\le\cos(\pi/m)
                    \le\frac{tu-U}{h_i h_j}.
\]
This cosine is below \(b\), so it is at most \(a\). The arithmetic
and geometric mean inequality proves (T) for every scale ratio.
The rational endpoint choices construct moment data only. They do
not assert that any wall has an exact specified angle.

The left endpoint of (U) exceeds even the rounded
upper bound on the right by **more than \(1/50\)** at every
position. This rules out these assignments. The frozen arrays do
not include (U). Their optimum is unchanged, and the optimum with
(U) remains to be determined.

The [first trial](../../results/compact_tiltpoint1_failure_20261223.json)
failed, the [second](../../results/compact_tiltpoint2_20261223.json)
checked only the SDP arrays, and the [third](../../results/compact_tiltpoint3_failure_20261223.json)
and [fourth](../../results/compact_tiltpoint4_20261223.json) identified
a rounding problem at an exact correlation. The
[fifth](../../results/compact_tiltpoint5_failure_20261223.json)
failed the stronger rectangle test. Only the sixth is used here.

## Which wall data must be kept together

Here is a sequence of exact tests at the same energy. All use the
connected chain in dimensions nine and ten. A comparison that only
looks at the distribution of the scale of **one** opposite, even with
its edge length, misses a compatibility condition with the old wall.

| Mean scale divided by \(h\) | What passes | What fails |
|---|---|---|
| \(6/5\), [first point](../../results/compact_tiltpoint6_20261223.json) | Path, (P) and (T) comparisons | (U) |
| \(6/5\), [changed projections](../../results/compact_rescale3_20261223.json) | Also (U) | (V) |
| \(28/25\), [changed mean](../../results/compact_scalevar1_20261223.json) | Also every (V) | The central bound (C) |
| \(57/50\), [last point](../../results/compact_scalesupp2_20261223.json) | Also a distribution on the allowed retained extensions at every position | The end comparison (E) |

All four rows pass every original joint LP and SDP constraint at
\(9/10\). The table describes diagnostics on those arrays. Each
separation concerns the indicated assignments only.

### Controlling the second moment

At one position put \(r=|R_i|\), \(h=h_i\), \(\ell=\ell_i\)
and \(A=\sum_{j\ne i}\sqrt{d_j}b_j\) from (U).
For every \(s\ge0,\ \epsilon>0\),
\[
 (1-\epsilon)r^2\le s A+\frac{(\ell-s)^2}{4\epsilon}.         \tag{V}
\]
Indeed \(r^2\le r\ell\le s A+r(\ell-s)\), and completing a
square suffices. This is a linear test since the second scale
moment is the sum of \(1-t_i^2+r^2\). Use the same outward
rounding of \(A\) as in (U).

Run [the projection checker](../../scripts/check_compact_residual_scales.py)
without flags. It moves the second target time from .855 to .856
on both sides. In the transverse columns it uses the projected dual
of the remote endpoint, with length \(.201 h\) before rounding.
It computes (U) and checks all the path and rectangle comparisons
as before. At \(s=6h/5\) the square in (V) has expectation zero.
With \(\epsilon=1/4\) the deficit after multiplying by four is
greater than \(1/50\) at every position. The
[first](../../results/compact_rescale1_failure_20261223.json)
and [second](../../results/compact_rescale2_failure_20261223.json)
attempts had insufficient room in one adjacent pair in ten dimensions.

In the last two rows of the table only the mean scale changes.
The edge times, the second scale moments and all the residual
moments stay fixed. Thus (T) still holds. In units of \(h\) the
new means are \(y=28/25,57/50\), the second moment is \(w=36/25\),
the residual second moment is \(p=11/25\), and the upper expression
used in the rounded (U) is at least \(a=1/5\). For both means
\[
 p>a^2,\qquad p(y-a)^2<(w-p)(p-a^2).
\]
Hence \(p(w-2uy+u^2)>(p-ua)^2\) for every real \(u\), by
the discriminant. Take \(u=s/h\) and use the arithmetic and
geometric mean inequality on the two terms containing
\(\epsilon\) to get (V) for every \(s,\epsilon\).

### The shorter calculation in the middle

The retained Gram after dropping a central position is \(A_4+A_4\)
or \(A_4+A_5\). In a retained \(A_k\) the inverse diagonal at
position \(j\) is \(2j(k+1-j)/(k+1)\). There is at most one
nonzero contact per chain. Indeed, the inverse on the interval
between two contacts has diagonal \(2m/(m+1)\) at both ends
and cross entry \(2/(m+1)\), where \(m\) is the interval size.
Even two contacts of magnitude \(1/2\) cost one. Enlarging the
interval cannot decrease this cost, by orthogonal projection.

Write \(q=r^2/\ell^2<1\). It is the sum, over the two chains,
of the inverse diagonal times the squared contact magnitude
\((b_j/\ell)^2\). Labels at least five are impossible since
\((8/5)\cos^2(\pi/5)>1\). The nonzero costs below one are
\(2/5,3/5,4/5\) on \(A_4\) and \(5/12,2/3,3/4,5/6\) on \(A_5\).
Thus \(q\le5/6\) and \(\ell\le\sqrt6\,h\). For any \(h_0\ge0\)
and \(\epsilon>0\), one obtains
\[
 (1-\epsilon)r^2 \le
 \frac{69}{20}h_0(\ell-h)
     +\frac{(69/20)^2}{4\epsilon}(h-h_0)^2.                    \tag{C}
\]
Use \(r^2=(\ell-h)(\ell+h)\le(69/20)h(\ell-h)\),
\(\ell-h\le r\) and complete the square. In the
[variance checker](../../scripts/check_compact_scale_variance.py)
take \(\epsilon=1/100\) and the deterministic \(h\) for \(h_0\).
At \(y=28/25\) the deficit is greater than \(1/500\).

### Why the last mean passes the scale tests

Fix a position and let \(k\ge4\) be the size of the longer retained
chain. The ratios \(\ell/h\) allowed by positive definiteness of the
retained extension include
\[
              1,\quad a=\sqrt{2(k+1)/(k+2)},\quad b=\sqrt{k+1}.
\]
These correspond to no contact and to labels three and four at
the remote end. They make no assertion on the old deleted wall.
For \(y=57/50\) and \(w=36/25\),
\[
  a<\frac{w-1}{y-1}-1=\frac{15}{7}<b,\qquad w-1<a^2-1 .
\]
Split \(w-1\) between \(a^2-1\) and \(b^2-1\) by taking two
nonnegative contributions whose sum is \(w-1\) and whose quotients
by \(a+1,b+1\) sum to \(y-1\). This is possible by the first
inequality. Divide those contributions by \(a^2-1,b^2-1\) to get
the two masses. The second inequality leaves room for the remaining
mass at one. This matches both moments with the same fixed \(h\).

Consequently every necessary inequality in the displayed scale and
time moments which follows just from these retained extensions passes
at each position. This does not match the transverse columns to that
distribution, couple different positions, or impose the old angle.

### A comparison using the wall that was removed

At either end of a connected \(A_n\), \(n=9,10\), a nonzero residual
requires \(t_i\) to be **outside** \([.7999,.8001]\). Consequently
\[
            (t_i-4/5)^2\ge\frac{10^{-8}}{n-1}|R_i|^2 .          \tag{E}
\]
In fact the retained chain has length \(n-1\). Index its nodes
by \(j=1,\ldots,n-1\) starting at the deleted end. For a nonzero
residual there is just one contact with magnitude \(z\), and
\[
 q=\frac{2j(n-j)}{n}z^2<1,\quad D=\frac{2n}{n+1},\quad
 -c_i\cdot n_i=\sqrt{\frac{1-q}{D(1-t_i^2)}}-z\frac{n-j}{n}.
\]
The formula follows by projecting the retained dual off \(U_i\)
in (U). The cost of any label at least five exceeds one even
at the end. Label three permits \(j=1,2,n-2,n-1\), and label
four permits \(j=1,n-1\). In particular \(q\le(n-1)/n\), so
\(r^2=q h^2/(1-q)\le n-1\).

The [support checker](../../scripts/check_compact_scale_support.py)
uses the endpoints of the time interval in the last formula.
In all six cases in each dimension the result is either strictly
negative or strictly between consecutive allowed cosines below one.
This covers every possible label and all disjoint old walls.
Thus the residual vanishes in the band. Outside it the stated
bound on \(r^2\) proves (E). Averaging is linear in the original
time and residual moments.

Run all three checkers in this section separately under the
watchdog with no flags. In the last run the intermediate messages
about (V) and (C) concern the two earlier means. The lines labelled
`supported` verify the final point on each original array. The
[initial request for a deficit above \(10^{-9}\)](../../results/compact_scalesupp1_failure_20261223.json)
failed. The [completed check](../../results/compact_scalesupp2_20261223.json)
gives a strict deficit above \(10^{-10}\) in (E) at both ends.
Neither a complete exclusion of tilted walls nor a new dimension
bound follows from this calculation.

## Two opposite walls at the same vertex

The calculation above leaves out the distance to each opposite
wall. There is a quick way to see why this matters. Put
\(Z=\tanh d(p,c_i)=t/\sqrt{1+r^2}\). At a central position the
bound \(q\le5/6\) gives \(r^2\le5(1-t^2)\). Consequently
\[
  t-Z+2000(t-.927)^2\ge r^2/4 .
\]
For \(t\ge.9\) the identity
\(t-Z=tr^2/(\sqrt{1+r^2}(1+\sqrt{1+r^2}))\) proves this,
since \(\sqrt{1+r^2}\le\sqrt{1.95}<1.4\). Otherwise the square
term exceeds \(5/4\). The four assignments above set
\(t-Z=r^2/5\) and have a deterministic central time within
\(10^{-9}\) of .927. Thus the distribution at the last mean
does not match the distance moment.

### Matching the angle and distance of each wall separately

The [one-wall calculation](../../scripts/check_compact_single_wall_laws.py)
gives an exact obstruction to using only these individual data.
At every position \(i\) of \(A_n\) independently use two atoms.
Both have the same edge time \(t_i\). With probability \(27/50\)
take \(R_i=0\). Otherwise take
\[
 \ell_i^2=\frac{h_i^2}{1-d_j/4},\qquad
 R_i=\tfrac12\ell_i D_j,
\]
where \(j\) is the remote end of the longer retained chain
and \(D_j,d_j\) are as in (U). The retained contacts are all
right except for a single label three in the second atom. This is
a spherical extension because \(d_j/4<1\). In the tilted atom
the removed wall has product
\[
       -c_i\cdot n_i=
       \frac{1}{\sqrt{C_{ii}}\ell_i}-\frac{C_{ij}}{2C_{ii}}>1.
\]
The program checks this by squaring positive quantities. In the
first atom the product is even larger. Thus the removed wall is
disjoint in each atom. Average the actual \(Z_i\), the scales,
their squares, the residuals and their products. Products across
two positions use independence.

From either end the target times are
\((.853,.921,.942,.951,.954)\). Convert each time \(t\) to
\(w=t/(1+\sqrt{1-t^2})\), using the lower square root rounded to
36 decimal places, round \(w\) down to 12 decimal places and use
the resulting \(2w/(1+w^2)\). The centre projections are
\((.563,.663,.708,.738,.756)\). The centre entries and energy are
relaxation variables. No realization of the centre with these data
is asserted.

The verification handles irrational moments directly. Each varying
coordinate is a rational constant plus a sum of terms \(a\sqrt b\).
Rounding the root down to 36 decimal places gives absolute error at
most \(|a|10^{-36}\) per term. For each matrix entry bound the total
error by the sum of the input radii times the absolute coefficients.
Subtract the row sums of these error bounds from the diagonal and
check the resulting rational matrix by exact elimination. The
difference from that lower matrix is symmetric diagonally dominant
with nonnegative diagonal. The equalities and objective have zero
error. This proves feasibility for the algebraic moments themselves.

The [first attempt](../../results/compact_walllaw1_failure_20261223.json)
failed the height inequalities. The [next](../../results/compact_walllaw2_20261223.json)
tested the two SDPs. The [complete verification](../../results/compact_walllaw3_20261223.json)
checks every original LP and SDP block, the inherited lower
certificates and energy \(9/10\). It includes 1,136 and 1,200
blocks with nonzero error bounds in dimension nine and 1,390 and
1,466 in dimension ten. The new assignments pass the path and
end estimates. They still do not give a simultaneous law of
Coxeter walls.

### Charging a tilt to a retained contact

Suppose that for two positions \(i\) in a set \(I\) the intervals
\([\tau_i-w_i,\tau_i+w_i]\subset(0,1)\) make two zero residuals
impossible. For example, the two perpendicular opposites would
be distinct and their mutual product would be in a forbidden gap.
Take \(0<H_i\le\sqrt{1-(\tau_i+w_i)^2}\). Then
\[
  \sum_{i\in I}\left(
    \frac{(t_i-\tau_i)^2}{w_i^2}+
    \frac1{H_i}\sum_{j\ne i,\ d_j<4}\sqrt{4-d_j}\, b_j
  \right)\ge1 .                                               \tag{L}
\]
Here \(d_j,b_j\) always refer to the deletion of \(i\). Outside
the intervals a square pays one. Inside, some \(b_j\ge\ell_i/2\).
By nonnegative entries in the retained inverse,
\[
 h_i^2=\ell_i^2-|R_i|^2\le(4-d_j)b_j^2.
\]
This forces \(d_j<4\), and the term for this \(j\) pays one.
The same reasoning holds for any set \(I\) on which the residuals
cannot all vanish inside the intervals. Only connected components
of full rank use this row here. For the general statement one
needs all the retained contacts.

In (L) take the first two positions, \(\tau_1=.853,\tau_2=.921\)
and \(w_1=w_2=.002\). In type \(A\) the zero-residual product
lies in \((1/2,1/\sqrt2)\) throughout this rectangle. The
[one-wall checker](../../results/compact_walllaw3_20261223.json)
verifies this by squaring, computes the outward-rounded row and
includes the algebraic errors in its evaluation. All four points
violate (L) by more than \(3/50\). Constants in this and the
following row multiply the mass of the connected type on averaging.

### A rectangle excluded even with arbitrary tilts

In fact the same rectangle is empty for **every** connected
type \(A_n,B_n,D_n\), \(n=9,10\), with positions numbered from
the simple end. The resulting LP inequality is
\[
        (t_1-.853)^2+(t_2-.921)^2\ge1/250000 .                  \tag{R}
\]
It uses only two first and two second moments. Here is the complete
local argument. It works at any such vertex without a height bound.

Delete 1, or delete 2 and for now consider only its right component.
As above each retained component permits at most one nonzero
contact. For a chain this follows from the inverse on the interval
joining two contacts. The same lower bound holds on a path with
a heavier bond by inverse monotonicity. If \(i\) is the deleted
position, and \(j\) carries a contact of magnitude \(z\), write
\[
 \rho=C_{ij}/C_{ii},\quad d_j=C_{jj}-\rho C_{ij},\quad
 \ell_i=h_i/\sqrt{1-z^2d_j},\quad
 -c_i\cdot n_i=1/(\ell_i\sqrt{C_{ii}})-z\rho .
\]
This formula for the whole residual assumes no contact to the
left. We justify that assumption for position 2 below. Include
\(z=0\) for no contact. Only \(d_j<4\) permits a nonzero contact,
and even the smallest diagonal times \(\cos^2(\pi/5)\) exceeds
one. Thus only \(z=1/2,1/\sqrt2\) need be tested.

For the retained \(A\) chain use every position. In \(B_k\)
the inverse diagonals are \(2j\) along the stem and \(k\) at the
end. In \(D_k\) they are \(2j\) along the stem and \(k/2\) on
the two short arms. Thus for \(B,D\) use the first position
and include either equivalent short arm in \(D_7\) after
deleting 2 from \(D_9\). The full inverse on the stem has
\(C_{ij}=2\min(i,j)\). Against a short arm the entry is \(i\)
at stem position \(i\), and its full diagonal is \(n/2\).

Apply the removed-wall test to position 1. Write \(K=U_1\cdot U_2\).
The surviving first walls all satisfy
\(K+R_1\cdot U_2<t_1/t_2\), so the opposite walls are distinct.
By acuteness, \(K+R_2\cdot U_1\le t_1t_2\), as in the
[projection calculation](compact_projection.md#one-point-one-energy-budget).
If the second opposite contacted old wall 1, that isolated
direction would cost at least \(1/4\) in its retained squared norm
divided by \(\ell_2^2\). Thus
\[
 R_2\cdot U_1\ge h_2/\sqrt{3C_{11}}>t_1t_2-K
\]
throughout the rectangle. This excludes the left contact, even
with arbitrary further right contacts. Now apply the same
removed-wall test to position 2.

In \(A_n\) the only remaining alternatives at either position are
zero residual and a label three at the remote end. In \(B_n,D_n\)
only zero remains. Put \(R_1=mD_j^{(1)},R_2=pD_v^{(2)}\), allowing
zero coefficients. Then \(R_2\cdot U_1=0\) and
\[
 R_1\cdot R_2=mp(C_{jv}-C_{j2}C_{2v}/C_{22}),\qquad
 -c_1\cdot c_2=\frac{t_1t_2-K-R_1\cdot U_2-R_1\cdot R_2}{\ell_1\ell_2}.
\]
The [exact interval check](../../results/compact_endrect2_20261223.json)
gives the following alternatives in both ranks.

| Type | Neither tilted | Exactly one tilted | Both tilted |
|---|---|---|---|
| \(A\) | \((1/2,1/\sqrt2)\) | \((0,1/2)\) | Negative |
| \(B,D\) | \((0,1/2)\) | Already excluded | Already excluded |

None is allowed, proving (R). The
[first run](../../results/compact_endrect1_20261223.json) omitted
the short arms of \(D_7\) and supplies no coverage claim.
Run [the corrected checker](../../scripts/check_compact_end_rectangle.py)
and the one-wall checker separately without arguments under the watchdog.
The calculation excludes a region of time pairs. It leaves other
times and the split diagrams open.

## Retained angles in the fixed-dimensional programs

The [extension](compact_retained_angles.py) has the same scope
as the joint model in dimensions nine and ten and uses its
original variables. The same occurrence map applies, including
all rank events, all 26 feature potentials and all unbounded
labels. None of the comparisons asserts that the marginal
measures come from a polytope. This part describes the input.
The [research overview](README.md#the-angle-with-the-old-wall)
records the execution status.

For every axis include two gaps of the ratio \(\ell/h\).
Indeed \(q=r^2/\ell^2\) is either zero or at least \(1/4\).
If \(q<1/3\) and is positive, there is only one retained contact
and it is simple. Its retained node must be isolated. A single
neighbor forces the inverse diagonal to be at least \(4/3\)
by projecting on those two normals. Thus the only such positive
value is \(1/4\). This proof includes all components other than
the one containing the deleted axis. It gives the rational gaps
\[
             (a,b)=(1,15/13),\qquad(7/6,11/9).
\]
For each of them the matrix
\[
 \begin{pmatrix}
 1 & h+\ell\\
 h+\ell & (1+2/(a+b))\ell^2+(1+2ab/(a+b))h^2
 \end{pmatrix}
\]
is positive semidefinite since its determinant is
\(2(\ell-ah)(\ell-bh)/(a+b)\). Add matrices over the
occurrences, using \(\ell^2=1-t^2+r^2\).
The LP tests the quadratic form on \((-j/4,1)\) for \(1\le j\le8\).
The SDP keeps those tests as well as the full matrices.

For every component of rank at least seven use the six-position
paths above. For every connected type use (R), in both orientations
for \(A\). In particular (R) includes the squared time terms in (L)
for that rectangle, so those (L) tests need no separate rows.
Only full chains use (P), its three-position refinement in ten,
the first-moment version with \(3/20<2/\sqrt3-1\), (U), (V)
at \(\epsilon=1/4\), and (E). At central positions of those
chains also include (C) at \(\epsilon=1/100\), the central distance
inequality and \(A\ge3(\ell-h)/2\). The last follows from
\(A\ge r\), \(r^2=(\ell-h)(\ell+h)\) and
\(\ell\le\sqrt6\,h<13h/5\).
For (V) and (C) take the ten anchors \(j/10,\ 1\le j\le10\).
All of these rows are evaluated before averaging, including the
squares. All constants use the relevant occurrence mass.

To reproduce, after the joint stage run
`scripts/run_compact_retained_angles.py --parent ROOT/nN --role lp`
and then the same command for `--role sdp`. This step tests local
identities, registers retention and checks the reference vector
and inherited dual certificate directly on each original array.
Use the preparation, replay and export commands above for
`retainedlp` and `retainedsdp` with their own `reference.json`.
Separate source review of the underlying geometric prices is
still required.
