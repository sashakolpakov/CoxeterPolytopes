# A single positivity test in ordinary units

The [ordinary model](compact_angular_face_series.md) is homogeneous
apart from the choice of scale. Each actual chamber has all of the
following quantities strictly positive.

* The ordinary vertex mass \(\sigma\) and the mass \(S_0\) of the
  chamber itself are positive by definition.
* If present, the [inverse height moment](compact_angular_transport_moments.md)
  \(\theta\) is a sum of positive terms.
* In the [volume extension](compact_angular_divergence.md), for each
  even \(m=2,4,\ldots,2\lfloor n/2\rfloor\), sum \(V_m(U)\) over the
  retaining types \(U\). Do the same for \(E_m(U)\). There is an
  \(m\)-face in a complete face flag. It has nonempty relative interior
  and positive intrinsic volume. The energy integrand is everywhere
  positive. The tag weights of each face sum to one.

An individual retaining type may be absent. Only the sums are required
to be positive. There is no lower bound on a normalized volume in this
argument. Use the quantities defined on the registered model, without
adding any new geometric variables.

## The auxiliary LP

Call the listed linear forms \(g_i\) and choose any rational \(b_i>0\).
Remove the upper bound on total height in this auxiliary problem, retain
nonnegativity and any subset of the homogeneous rows, and maximize \(t\)
subject to
\[
        0\le t\le 1,\qquad g_i(x)\ge b_i t \quad\text{for all }i.
\]
If one assignment has all \(g_i(x)>0\), scaling all its entries by
\(\max_i b_i/g_i(x)\) gives \(t=1\). The converse holds for any
positive \(t\). Thus the optimum is zero or one. The different scales
only set numerical units. A chamber of any size or diameter gives
one simultaneous positive assignment. Every original feature
equation retains a free price. No coordinates outside the selected
rows are required to vanish in a chamber.

An exact dual of value zero gives a nonnegative combination of
original scalar inequalities, a free combination of original equations
and a combination of the \(g_i\) with coefficients \(d_i\ge0\), whose
sum is identically zero. The cap on \(t\) has price zero, and the
coefficient of \(t\) gives \(\sum_i b_i d_i\ge1\). At least one
strictly positive measurement must vanish. The
[checker](../../scripts/solve_compact_angular_positive.py) reads back
the prices and tests this identity on the entire original column set.
That conclusion would exclude the chamber subject to the geometric
inputs. It need not force \(\sigma=0\) in the closed relaxation.

For a proposed positive point, set the coordinates absent from this
auxiliary problem to zero and evaluate every original homogeneous
constraint. Add violated rows, always taking their complete supports.
Only a point passing all rows, rescaled to the original height cap
and checked again with every \(g_i>0\), proves compatibility with all
these LP constraints. Neither an auxiliary point nor a full point
proves geometric realization. The [first selection](compact_angular_bounded.md)
uses the sign closure at \(\sigma=0\). It only selects rows for
pricing. An incomplete solve or checkpoint gives no exclusion.
