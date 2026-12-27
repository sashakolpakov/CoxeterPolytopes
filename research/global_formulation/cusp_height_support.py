"""Complete rank-dependent cusp-height supports in fixed dimension57.

Write X_r for uniform {-r,-r+2,...,r}, H=E|sum X_ri| and sum r_i=R=56.
Two complementary upper bounds are imposed in the existing full rank bins.

1. With m_r the absolute mean of r fair signs and u_r=E|X_r|,
   H <= m_R + sum_i(u_ri-m_ri). Central binomial concentration couples
   |X_r|>=|S_r| with the same independent fair sign; triangle inequality
   proves this bound. Symmetric convex order also gives H>=m_R.

2. Put h_r=E|X_r+X_(R-r)|, allowing X_0=0. The other factors' convolution
   is symmetric unimodal on the entire rank-(R-r) lattice interval. Its
   absolute value is stochastically dominated by the uniform on that interval:
   any centered interval comprises the largest probabilities, whose average
   is at least the overall average. Conditional expectation over X_r is an
   even convex function of the remainder. Thus H<=h_r for EVERY factor.
   Multiply these inequalities by r_i/R and sum to get

       H <= sum_i (r_i/R)*h_ri.

   This additive bound is exact for EVERY one-factor and two-factor rank
   partition. It need not be sharp for more factors. Closure of symmetric
   unimodality under convolution follows by expressing each symmetric
   unimodal sequence as a positive mixture of centered uniform sequences;
   convolution of two such uniforms is a symmetric unimodal trapezoid.

Full rank bins, not selected cusp diagrams, enter every row. Fixed type
counts and long rank-bin weights have units count/n. Therefore b=H/n is
bounded by the same additive coefficients times these counts. All rows use
the parent's common positive ideal measure scale. No independence of first
moments or realizability of arbitrary rank-bin populations is assumed.

knapsack_support additionally prices ANY additive factor cost over ALL
integer rank partitions. It does not mistake a DP with adaptive random-sum
states for exact product-height pricing. No scientific work runs on import.
"""

from fractions import Fraction as F
from hashlib import sha256
from math import comb
from pathlib import Path

from . import conic, data
from .moments import Program


ROOT = Path(__file__).resolve().parents[2]
N, R = 57, 56
IDEAL = "projected_ideal_vertices"
FAMILIES = ("A", "B", "C", "D")
SOURCES = ("research/global_formulation/cusp_height_support.py",
    "research/global_formulation/cusp_rank_lift.py", "research/global_formulation/data.py",
    "research/global_formulation/conic.py", "research/global_formulation/moments.py")


def uniform_height(rank):
    if type(rank) is not int or rank < 0:
        raise ValueError("A uniform rank must be a nonnegative integer")
    return (F(rank+1, 2) if rank % 2 else F(rank*(rank+2), 2*(rank+1)))


def sign_height(rank):
    if type(rank) is not int or rank < 0:
        raise ValueError("A sign-walk rank must be a nonnegative integer")
    return F(sum(comb(rank, j)*abs(2*j-rank) for j in range(rank+1)), 2**rank)


def two_uniform_height(left, right):
    """Exact conditioning formula; the larger uniform contains the remainder."""
    if any(type(r) is not int or r < 0 for r in (left, right)):
        raise ValueError("Two uniform ranks must be nonnegative integers")
    large, small = max(left, right), min(left, right)
    correction = int((left+right) % 2 == 0)
    return F(large+1, 2)+(F(small*(small+2), 3)-correction)/(2*(large+1))


def _factor_slots(parent):
    meta = parent["metadata"]
    if data.AFFINE_MINIMUM != 25:
        raise ValueError("The source complete affine fixed/tail split changed")
    if (meta.get("threshold"), meta.get("upper_dimension"), meta.get("parity")) != (N, N, "odd"):
        raise ValueError("The height-support family has fixed dimension57 scope")
    lift = meta.get("cusp_rank_lift", {})
    if (lift.get("n"), lift.get("minimum_rank"), lift.get("maximum_rank")) != (N, 25, R):
        raise ValueError("First attach the COMPLETE long-affine rank lift")
    slots = {tuple(m): name for m, name in meta["moment_coordinates"][IDEAL]}
    scale = F(meta["measure_mass_scales"][IDEAL])
    if scale <= 0 or F(lift["shared_mass_scale"]) != scale:
        raise ValueError("The ideal and rank-bin measure scales differ")
    records = []
    for kind, rank in data.affine_types():
        records.append(dict(family=kind, rank=rank, variable=slots[(f"u_{kind}{rank}",)],
                            source="fixed complete affine type"))
    seen = set()
    for entry in lift["weights"]:
        kind, rank, variable = entry["family"], entry["rank"], entry["variable"]
        if ((kind, rank) in seen or kind not in FAMILIES or type(rank) is not int or not 25 <= rank <= R
                or F(entry["coefficients"]["count"]) != 1
                or F(entry["coefficients"]["rank"]) != rank):
            raise ValueError("A complete rank-bin count has incorrect scope or units")
        seen.add((kind, rank))
        records.append(dict(family=kind, rank=rank, variable=variable, source="complete long rank bin"))
    if seen != {(kind, rank) for kind in FAMILIES for rank in range(25, R+1)}:
        raise ValueError("At least one complete long-family rank bin is missing")
    names = set(parent["variables"])
    if (not {item["variable"] for item in records} <= names
            or slots[()] not in names or slots[("absolute_height",)] not in names):
        raise ValueError("A declared ideal factor/height/mass coordinate is absent")
    return records, slots[()], slots[("absolute_height",)], scale


def extend(parent):
    """Retain the parent literally and add three complete height-support rows."""
    if "cusp_height_support" in parent["metadata"]:
        raise ValueError("This complete height-support family is already attached")
    factors, mass, height, scale = _factor_slots(parent)
    walk = sign_height(R)
    rows = dict(
        cusp_height_exact_rank_coupling={mass: scale*walk/N, height: -scale},
        cusp_height_rank_weighted_two_uniform={height: -scale},
        cusp_height_sign_lower={height: scale, mass: -scale*walk/N})
    coefficient_records = []
    for item in factors:
        rank, variable = item["rank"], item["variable"]
        loss = uniform_height(rank)-sign_height(rank)
        conditioned = F(rank, R)*two_uniform_height(rank, R-rank)
        for name, coefficient in (("cusp_height_exact_rank_coupling", loss),
                                  ("cusp_height_rank_weighted_two_uniform", conditioned)):
            rows[name] = conic.plus(rows[name], conic.form(**{variable: scale*coefficient}))
        coefficient_records.append(dict(item, sign_height=sign_height(rank),
            uniform_height=uniform_height(rank), coupling_loss=loss,
            rank_weighted_two_uniform_coefficient=conditioned))
    program = Program()
    for name, row in rows.items():
        program.ge(name, row)
    old = parent["metadata"]
    details = dict(n=N, total_factor_rank=R, ideal_measure=IDEAL,
        common_positive_mass_scale=scale, raw_mass_slot=mass, raw_height_slot=height,
        complete_factor_coordinates=coefficient_records, original_unit_rows=rows,
        added_scalar_rows=len(program.blocks), added_coordinates=0,
        exact_sign_walk_height=walk, parent_rows_and_coordinates_literally_retained=True,
        product_height_characterized_exactly=False,
        two_uniform_bound_sharp_on="every complete one-factor and two-factor rank partition",
        coupling_bound_sharp_on="all rank-one factors, and a single factor of total rank56",
        actual_polytope_lift="research/global_formulation/cusp_height_support.py module derivation",
        independent_full_global_separation="NOT_ESTABLISHED")
    extended = conic.model(parent["variables"], [*parent["blocks"], *program.blocks],
        parent["equations"], dict(old, cusp_height_support=details))
    if (extended["variables"] != parent["variables"] or extended["equations"] != parent["equations"]
            or extended["blocks"][:len(parent["blocks"])] != parent["blocks"]):
        raise ValueError("The height supports changed an original row or coordinate")
    return extended, details


def knapsack_support(cost_by_rank, total_rank=R):
    """Exact support of additive cost on ALL positive-integer rank partitions.

    Supply a cost for every rank1..total_rank, after maximizing over all
    allowed affine types at a common rank if their costs differ. Predecessor
    paths are ordered compositions; their additive maxima equal those of
    unordered partitions. Bellman inequalities plus an attaining path form
    an independently replayable exact certificate.
    """
    if type(total_rank) is not int or not 1 <= total_rank <= R:
        raise ValueError("Use a complete finite rank interval through56")
    if set(cost_by_rank) != set(range(1, total_rank+1)):
        raise ValueError("Every positive rank in the complete pricing interval is required")
    costs = {r: F(c) for r, c in cost_by_rank.items()}
    if any(isinstance(c, float) for c in cost_by_rank.values()):
        raise ValueError("Additive pricing costs must be exact rationals")
    values, predecessors = [F(0)], [0]
    for rank in range(1, total_rank+1):
        value, negative_step = max((values[rank-r]+costs[r], -r) for r in range(1, rank+1))
        values.append(value)
        predecessors.append(-negative_step)
    proof = dict(total_rank=total_rank, costs={str(r): str(c) for r, c in costs.items()},
                 values=list(map(str, values)), predecessors=predecessors, support_value=str(values[-1]),
                 scope="all integer rank partitions; additive factor cost only, not product height")
    verify_knapsack_support(proof)
    return proof


def verify_knapsack_support(proof):
    total = proof["total_rank"]
    if type(total) is not int or not 1 <= total <= R:
        raise ValueError("Malformed pricing rank")
    costs = {int(r): F(c) for r, c in proof["costs"].items()}
    values = list(map(F, proof["values"]))
    previous = proof["predecessors"]
    if (set(costs) != set(range(1, total+1)) or len(values) != total+1
            or len(previous) != total+1 or values[0] or previous[0] != 0):
        raise ValueError("Incomplete exact knapsack certificate")
    for rank in range(1, total+1):
        if any(values[rank] < values[rank-r]+costs[r] for r in range(1, rank+1)):
            raise ValueError("A pricing Bellman upper inequality fails")
        step = previous[rank]
        if (type(step) is not int or not 1 <= step <= rank
                or values[rank] != values[rank-step]+costs[step]):
            raise ValueError("A pricing predecessor does not attain its bound")
    if F(proof["support_value"]) != values[-1]:
        raise ValueError("Wrong exact additive support value")
    return dict(exact_additive_support_verified=True, total_rank=total,
                bellman_inequalities=total*(total+1)//2)


def _bindings():
    return {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}


def local_checks():
    """Arithmetic regressions only; caller owns the scientific watchdog."""
    before = _bindings()
    for rank in range(R+1):
        other = R-rank
        literal = F(sum(abs((2*i-rank)+(2*j-other))
            for i in range(rank+1) for j in range(other+1)), (rank+1)*(other+1))
        if two_uniform_height(rank, other) != literal:
            raise ValueError("Two-uniform exact conditioning formula failed")
        if (F(rank, R)*two_uniform_height(rank, other)
                +F(other, R)*two_uniform_height(other, rank)) != literal:
            raise ValueError("The rank-weighted bound is not sharp on a two-factor partition")
        if uniform_height(rank)-sign_height(rank) < 0:
            raise ValueError("Uniform/binomial absolute concentration has the wrong sign")
    # Build a complete arithmetic slot schema, independently of the parent
    # moment compiler. It is not a geometric realization or a global witness.
    mass, height = "fixture_ideal_mass", "fixture_ideal_height"
    registry, names, weights = [[[], mass], [["absolute_height"], height]], [mass, height], []
    for kind, rank in data.affine_types():
        variable = f"fixture_u_{kind}{rank}"
        names.append(variable); registry.append([[f"u_{kind}{rank}"], variable])
    for kind in FAMILIES:
        for rank in range(25, R+1):
            variable = f"fixture_bin_{kind}{rank}"
            names.append(variable)
            weights.append(dict(family=kind, rank=rank, variable=variable,
                                coefficients=dict(count=1, rank=rank)))
    parent = conic.model(names, [], (), dict(threshold=N, upper_dimension=N, parity="odd",
        moment_coordinates={IDEAL: registry}, measure_mass_scales={IDEAL: N},
        cusp_rank_lift=dict(n=N, minimum_rank=25, maximum_rank=R, shared_mass_scale=N, weights=weights)))
    extended, details = extend(parent)
    records = {(entry["family"], entry["rank"]): entry["variable"]
               for entry in details["complete_factor_coordinates"]}
    populations = []
    # All two-factor rank partitions, plus all equal-rank factorizations of
    # total56, test the complete coefficient family and genuine convolutions.
    ranks_list = [(rank, R-rank) for rank in range(1, R)]
    ranks_list += [(d,)*(R//d) for d in range(1, R+1) if R % d == 0]
    for ranks in ranks_list:
        polynomial, order = [1], 1
        for rank in ranks:
            next_polynomial = [0]*(len(polynomial)+rank)
            running = 0
            for j in range(len(next_polynomial)):
                if j < len(polynomial): running += polynomial[j]
                if j-rank-1 >= 0: running -= polynomial[j-rank-1]
                next_polynomial[j] = running
            polynomial, order = next_polynomial, order*(rank+1)
        actual_height = F(sum(abs(2*j-R)*c for j, c in enumerate(polynomial)), order)
        point = dict.fromkeys(names, F(0)); point[mass] = 1; point[height] = actual_height/N
        for rank in ranks:
            point[records["A", rank]] += F(1, N)
        if any(conic.value(b["entries"][0][0], point) < 0 for b in extended["blocks"]):
            raise ValueError("A complete product population violates a proposed height support")
        populations.append(dict(factors=len(ranks), height=str(actual_height)))
    # A local height-envelope separator with a GENUINE rank population.
    # All rank moments can come from two equal rank28 factors, while the
    # old height boxes/variance envelopes still allow the false height20.
    # This is not asserted to extend to the complete parent incidence LP.
    fake = dict.fromkeys(names, F(0))
    fake[mass], fake[height], fake[records["A", 28]] = 1, F(20, N), F(2, N)
    if (4*20**2 > 2*28*(28+2) or F(20, N) > F(1, 2)
            or sign_height(R)+2*(uniform_height(28)-sign_height(28)) < 20):
        raise ValueError("The proposed local separator fails an existing height envelope")
    row_slacks = {name: conic.value(row, fake) for name, row in details["original_unit_rows"].items()}
    if (row_slacks["cusp_height_rank_weighted_two_uniform"] != -F(20, 29)
            or row_slacks["cusp_height_exact_rank_coupling"] < 0
            or row_slacks["cusp_height_sign_lower"] < 0):
        raise ValueError("The new conditioned support failed its exact local separation fixture")
    priced = knapsack_support({r: F(r, R)*two_uniform_height(r, R-r) for r in range(1, R+1)})
    if _bindings() != before:
        raise ValueError("A source changed during the height-support regressions")
    return dict(status="COMPLETE_CUSP_HEIGHT_SUPPORT_LOCAL_CHECKS_PASSED",
        all_two_uniform_rank_splits_checked=R+1, complete_population_regressions=populations,
        source_bindings=before, added_scalar_rows=details["added_scalar_rows"], added_coordinates=0,
        two_rank28_local_separator=dict(false_unscaled_height=20, exact_height="560/29",
            integrated_original_row_slacks=row_slacks,
            old_height_boxes_variance_and_complete_coupling_pass=True,
            extension_to_full_parent_incidence_system_claimed=False),
        additive_knapsack_check=verify_knapsack_support(priced), accepted_bounds_changed=False,
        scope="exact conditioning formulas, complete rank coefficients, units and literal retention; no global solve")
