"""Upper supporting hyperplanes for the exact height of a product cusp.

At total rank R=n-1 write H=E|sum X_ri|, with independent uniform X_r
on {-r,-r+2,...,r}.  Let A be the ranks with positive count at the
point being separated.  For each integer partition P of R using A, the
entire product distribution, and hence H(P), is obtained by convolution.
The pricing LP minimizes sum a_r * observed_count_r over unrestricted
costs satisfying sum_{r in P} a_r >= H(P) for *every* such partition.
There is no need for a constant term: sum r_i/R=1 at each cusp.

Extend the chosen costs to every absent rank.  For each active subtotal
q<R with a representation, compute M(q), the least active cost at q.
The absolute sum of independent symmetric-unimodal factors of rank q
is stochastically dominated by the absolute uniform of rank q. Applying
this to both the active and inactive groups gives H <= h(q,R-q), the
height of two uniforms (conditioning gives an even, increasing function
of the absolute argument at each replacement).  For each inactive r use
    max_{q<=R-r, feasible} r*(h(q,R-q)-M(q))/(R-q).
The costs of the inactive ranks in any mixed product then sum to at
least h(q,R-q)-M(q).  This covers every actual cusp, including products
with several inactive ranks.  These costs have zero objective at the
separated point. Thus the exact restricted pricing optimum also gives
the globally best additive upper height bound at the given counts.

If the active-support partition count exceeds the row budget, or pricing
is inconclusive, a variance support still covers every partition. For
even R, H^2 <= 3V/4 (the parent's symmetric-unimodal second-moment
inequality), V=sum r_i(r_i+2)/3. Hence H <= t/2+3V/(8t). If r>R/2
occurs it is unique, H<=h(r,R-r) and the remaining variance is at least
R-r. We deduct the positive part of t/2+3*(V_r+R-r)/(8t)-h(r,R-r).
All costs are multiplied by the parent's common ideal measure scale;
counts are raw integrated count/n, and the height is raw integrated H/n.
No scientific execution occurs on import.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from itertools import product
from math import prod
from pathlib import Path

from . import conic, projected_lp_solver as solver
from .cusp_height_pricing import _checked_point, _observations
from .cusp_height_support import N, R, two_uniform_height
from .moments import Program

ROOT = Path(__file__).resolve().parents[2]
PARTITION_BUDGET = 2048
SOURCES = ("research/global_formulation/cusp_partition_height.py",
           "research/global_formulation/cusp_height_pricing.py",
           "research/global_formulation/cusp_height_support.py",
           "research/global_formulation/cusp_rank_lift.py",
           "research/global_formulation/projected_lp_solver.py",
           "research/global_formulation/conic.py", "research/global_formulation/moments.py",
           "research/global_formulation/data.py")


def _bindings():
    return {s: sha256((ROOT/s).read_bytes()).hexdigest() for s in SOURCES}


def _digest(value):
    return conic.digest_bytes(conic.canonical(value))


def _partition_count(ranks, total):
    ways = [1] + [0]*total
    for r in ranks:
        for q in range(r,total+1):
            ways[q] += ways[q-r]
    return ways[total]


def _partitions(ranks, total):
    """Enumerate each unordered partition once; prune unreachable suffixes."""
    @cache
    def reachable(i, remaining):
        if remaining == 0:
            return True
        if i == len(ranks) or remaining < ranks[i]:
            return False
        return reachable(i+1, remaining) or reachable(i, remaining-ranks[i])

    def visit(i, remaining, prefix):
        if remaining == 0:
            yield prefix
        else:
            for j in range(i, len(ranks)):
                r = ranks[j]
                if r > remaining:
                    break
                if reachable(j, remaining-r):
                    yield from visit(j, remaining-r, prefix+(r,))
    yield from visit(0, total, ())


def _height(parts):
    """Convolve uniform integer coordinates with a rolling window."""
    counts = [1]
    for r in parts:
        expanded = []
        window = 0
        for j in range(len(counts)+r):
            if j < len(counts):
                window += counts[j]
            if j > r:
                window -= counts[j-r-1]
            expanded.append(window)
        counts = expanded
    mass, total = prod(r+1 for r in parts), sum(parts)
    if sum(counts) != mass or counts != counts[::-1]:
        raise ValueError("Height convolution lost mass or symmetry")
    return F(sum(abs(2*j-total)*c for j,c in enumerate(counts)), mass)


def _pricing_model(active, observed, count):
    variables = {r: f"cost_rank_{r}" for r in active}
    p = Program()
    for j, parts in enumerate(_partitions(active, R)):
        row = {variables[r]: c for r,c in Counter(parts).items()}
        row[""] = -_height(parts)
        p.ge(f"rank_partition_{j}", row)
    if len(p.blocks) != count:
        raise ValueError("Partition census disagrees with independent coin recurrence")
    model = conic.model(list(variables.values()), p.blocks, (), dict(
        role="dual upper support for product height at prescribed rank occupations",
        active_ranks=list(active), total_rank=R, complete_partition_count=count))
    objective = {variables[r]: -observed[r] for r in active}
    return model, objective, variables


def _extend_costs(active_cost, total=R):
    """All integer active subtotals are priced by the unbounded-knapsack recurrence."""
    minimum = [F(0)]+[None]*total
    for q in range(1,total+1):
        choices = [minimum[q-r]+cost for r,cost in active_cost.items()
                   if r<=q and minimum[q-r] is not None]
        minimum[q] = min(choices, default=None)
    costs = dict(active_cost)
    for r in range(1,total+1):
        if r not in costs:
            costs[r] = max(F(r,total-q)*(two_uniform_height(q,total-q)-minimum[q])
                           for q in range(total-r+1) if minimum[q] is not None)
    return costs


def _variance_costs(t, total=R):
    if t <= 0 or total % 2:
        raise ValueError("An even total and a positive tangent are required")
    row = {}
    for r in range(1,total+1):
        variance = F(r*(r+2),3)
        coefficient = F(t*r,2*total)+3*variance/(8*t)
        if 2*r > total:
            correction = F(t,2)+3*(variance+total-r)/(8*t)-two_uniform_height(r,total-r)
            coefficient -= max(0, correction)
        row[r] = coefficient
    return row


def _cost(costs, observed):
    return sum((value*observed[r] for r,value in costs.items()),F(0))


def _row(factors, height, scale, costs):
    result = {height: -scale}
    result.update({item["variable"]: scale*costs[item["rank"]] for item in factors if costs[item["rank"]]})
    return result


def _choose(observed, result, model_data):
    tangent = min(range(1, R+1), key=lambda t: _cost(_variance_costs(t), observed))
    costs = _variance_costs(tangent)
    chosen, optimum = "variance", False
    if result is not None:
        model, objective, names = model_data
        checked = solver.verify_solution(model, objective, result)
        optimum = checked["exact_optimum_verified"]
        if checked["exact_primal_verified"]:
            active = {r: F(result["primal"]["values"][name]) for r,name in names.items()}
            complete = _extend_costs(active)
            cost = _cost(complete, observed)
            if -cost != F(result["primal"]["objective"]):
                raise ValueError("Pricing cost has inconsistent integration units")
            if optimum and cost > _cost(costs, observed):
                raise ValueError("Verified optimum exceeds a valid competing support")
            if cost <= _cost(costs, observed):
                chosen, costs = "exact_partition_cover", complete
    return costs, dict(method=chosen, variance_tangent=tangent, pricing_optimal=optimum)


def _registry(parent, point):
    exact = _checked_point(parent, point)
    factors, mass, height, scale, observed = _observations(parent, exact)
    if sum(r*x for r,x in observed.items()) != F(R,N)*exact[mass]:
        raise ValueError("The raw ideal and rank populations have inconsistent units")
    active = tuple(r for r,x in observed.items() if x)
    count = _partition_count(active, R)
    return exact, factors, height, scale, observed, active, count


def verify_pricing(parent, point, details):
    """Rebuild all active partitions, recheck the cover, and certify inactive ranks."""
    exact, factors, height, scale, observed, active, count = _registry(parent, point)
    if (details["source_bindings"] != _bindings() or details["parent_sha256"] != _digest(parent)
            or details["source_point_sha256"] != _digest(exact)
            or details["active_ranks"] != list(active) or details["active_partition_count"] != count):
        raise ValueError("The priced source point or complete partition census changed")
    result = details["pricing_result"]
    model_data = None
    if result is not None:
        if not 0<count<=PARTITION_BUDGET:
            raise ValueError("Pricing result outside the declared complete support budget")
        model_data = _pricing_model(active,observed,count)
    costs, method = _choose(observed,result,model_data)
    if {int(r):F(v) for r,v in details["costs_by_rank"].items()} != costs or details["method"] != method:
        raise ValueError("The verified global costs differ from the selected proposal")
    row = _row(factors,height,scale,costs)
    slack = conic.value(row,exact)
    if ({n:F(v) for n,v in details["original_unit_row"].items()} != row
            or slack != F(details["source_point_integrated_slack"])
            or slack != scale*(_cost(costs,observed)-exact[height])):
        raise ValueError("The height cut or its exact violation changed")
    no_separation = slack>=0 and (method["pricing_optimal"] or not active and exact[height]==0)
    status = ("EXACT_PARTITION_HEIGHT_SEPARATION" if slack<0 else
              "EXACT_PARTITION_HEIGHT_NO_UPPER_SEPARATION_AT_POINT" if no_separation else
              "PARTITION_HEIGHT_NONVIOLATED_SUPPORT_ONLY")
    if status != details["status"]:
        raise ValueError("The reported separation status is unsupported")
    return dict(exact_global_cover_verified=True, separating_row_verified=slack<0,
                no_upper_separation_within_additive_rank_family_proved=no_separation,
                source_point_integrated_slack=str(slack))


def extend(parent, point, seconds=40):
    before = _bindings()
    exact, factors, height, scale, observed, active, count = _registry(parent,point)
    model_data, result = None, None
    if 0<count<=PARTITION_BUDGET:
        model_data = _pricing_model(active,observed,count)
        result = solver.solve_lp(model_data[0],model_data[1],seconds=seconds)
    costs, method = _choose(observed,result,model_data)
    original = _row(factors,height,scale,costs)
    slack = conic.value(original,exact)
    no_separation = slack>=0 and (method["pricing_optimal"] or not active and exact[height]==0)
    status = ("EXACT_PARTITION_HEIGHT_SEPARATION" if slack<0 else
              "EXACT_PARTITION_HEIGHT_NO_UPPER_SEPARATION_AT_POINT" if no_separation else
              "PARTITION_HEIGHT_NONVIOLATED_SUPPORT_ONLY")
    details = dict(status=status,parent_sha256=_digest(parent),source_point_sha256=_digest(exact),
        source_bindings=before,active_ranks=list(active),active_partition_count=count,
        partition_budget=PARTITION_BUDGET,pricing_result=result,method=method,
        costs_by_rank={str(r):str(v) for r,v in costs.items()}, original_unit_row=original,
        source_point_integrated_slack=slack, units="common ideal scale times integrated (sum a_r count_r-H)/57",
        complete_inactive_coverage="two-uniform bound at every mixed active subtotal",
        accepted_bounds_changed=False)
    details["independent_replay"] = verify_pricing(parent,point,details)
    if _bindings() != before:
        raise ValueError("A support source changed while pricing")
    if slack>=0:
        return parent,details
    p = Program()
    registry = parent["metadata"].get("cusp_partition_height",[])
    p.ge(f"cusp_exact_partition_height_upper_{len(registry)}",original)
    record = {k:details[k] for k in ("parent_sha256","source_point_sha256","active_ranks",
        "active_partition_count","method","costs_by_rank","original_unit_row","source_bindings")}
    child = conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],
                        dict(parent["metadata"],cusp_partition_height=[*registry,record]))
    return child,details


def local_checks():
    """Independent direct distributions and exhaustive mixed subtotal tests at small ranks."""
    before = _bindings()
    enumerated, mixed = 0,0
    for total in (2,4,6,8,10):
        ranks = tuple(range(1,total+1))
        parts = list(_partitions(ranks,total))
        if len(parts) != _partition_count(ranks,total) or len(set(parts)) != len(parts):
            raise ValueError("The independent partition-count dynamic program disagrees")
        sample_cost = {r:F(total+2*r,5) for r in (1,3) if r<=total}
        # With a negative rank-one price, mixed profiles exercise the sign
        # and cancellation of the inactive-rank extension. Active-only
        # profiles use LP coverage separately in production.
        sample_cost[1] = F(-3,2)
        extended = _extend_costs(sample_cost,total)
        if any(extended[r]!=v for r,v in sample_cost.items()):
            raise ValueError("Extending inactive prices changed an active price")
        for parts_ in parts:
            exact = _height(parts_)
            direct = [abs(sum(xs)) for xs in product(*(range(-r,r+1,2) for r in parts_))]
            if exact != F(sum(direct),len(direct)):
                raise ValueError("Convolution disagrees with direct signed coordinates")
            enumerated += 1
            if any(r not in sample_cost for r in parts_):
                if sum(extended[r] for r in parts_) < exact:
                    raise ValueError("Inactive-rank extension failed a mixed partition")
                mixed += 1
            for t in (1,3,7):
                coeff = _variance_costs(t,total)
                if sum(coeff[r] for r in parts_) < exact:
                    raise ValueError("The fallback variance support fails a partition")
    for r in range(R+1):
        parts = tuple(x for x in (r,R-r) if x)
        if _height(parts)!=two_uniform_height(r,R-r):
            raise ValueError("A full rank56 split has the wrong height")
    profile = (10,10,10,10,16)
    if _height(profile)**2 > F(3,4)*sum(F(r*(r+2),3) for r in profile):
        raise ValueError("The variance control fails on the rank56 five-factor profile")
    if _bindings()!=before:
        raise ValueError("Height sources changed during local checks")
    return dict(status="CUSP_PARTITION_HEIGHT_LOCAL_CHECKS_PASSED", source_bindings=before,
                complete_small_rank_partitions=enumerated, mixed_cost_checks=mixed,
                rank56_two_uniform_checks=R+1, exact_five_factor_height=str(_height(profile)))
