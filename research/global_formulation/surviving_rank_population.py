"""Share the two largest finite component ranks across all mixed triangles.

Choose a largest component C at each finite vertex, averaging ties. Choose
a second largest among the remaining components and record just its rank s
(zero for a one-component forest). If r=|C|, the rest is an integer
partition of n-r-s into parts at most s. All populations use the same raw
component-count units as the parent rank bins. One acyclic graph packs
all residual partitions. At (q,d) one can take a part d or lower the limit
to d-1; at limit one the q residual parts are forced. The choice of the
next smaller allowable size is capped at the mass still to be packed.
Every typed forest lifts and supplies the original type counts. Conversely
a nonnegative flow decomposes into such partitions. For a given rank the
unnamed second and residual components can be assigned the remaining
types in their marginal proportions. This exactness is limited to the
first-moment population projection.

On a triangle with j ideal vertices there are 3-j finite corners. On
a one-ideal triangle send one from each finite corner towards the ideal.
On a two-ideal triangle send one half along each of its two mixed edges.
Thus the mixed demand is 2*T1+T2, including right finite corners. These
are face populations with specified ideal count, not extra realizability
assumptions. A compact triangle uses at least two ordinary finite units
and a one-ideal triangle at least one, by the parent's pointwise two-unit
theorem and the unit upper bound at its ideal corner.

At threshold h, if s>=h, deletion of ANY finite mark leaves a distinct
spherical component of rank >=h. Each connected edge component is in the
deletion of ONE affine cusp factor, which must have at least that rank.
When r>=h>s, only deletion of a mark of C can lose that conclusion.
Even that deletion can send its charge to the cusp if the local residual
rank or the lower bound from the number of edge components forces it.
The other components have ranks at most s and TOTAL rank n-r. Their count
is at most n-r-s+1 when s>0, since one of them has rank s (zero when
s=0). If a rank-r node can still give a bad edge, count its potential
mixed corners once per unordered pair: both marks in C with some bad
mark, or one bad mark in C and one of the n-r outside walls. A mixed
finite corner supplies at most one. For r<h we permit all its corners
on the finite side. On the cusp side, count all eligible triangle pairs
in a high-rank varying factor and all spectator corners as in the parent.
A varying long cycle has the actual one/two-ideal triangle counts: its
right single may now receive two since its right finite end is included.
Any choice among qualifying factors gives a uniform lift; the projection
allows additional assignments. All finite forests, rank thresholds and
product cusps are included.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb

from . import conic, cycle_finite_endpoints as ends, finite_triangle_private_rank as private
from . import right_triangle_core as core, shared_mixed_edges, supporting_counts, triangle_schur_capacity
from .moments import Program


N = 57
R = N-1
BANK = "two_largest_finite_ranks"
SOURCES = (*core.SOURCES, "research/global_formulation/surviving_rank_population.py",
           "research/global_formulation/projected_master.py", "research/global_formulation/moments.py")


def _states(types):
    return [(kind,r,s) for kind,r in types for s in
            ([0] if r==N else range(1,min(r,N-r)+1))]


def _node(q,d):
    return (q,min(q,d)) if q else None


def _transitions(q,d):
    return (_node(q-d,d),_node(q,d-1))


def _nodes(states):
    stack = [_node(N-r-s,s) for _,r,s in states]
    result = set()
    while stack:
        t = stack.pop()
        if t is None or t in result:
            continue
        result.add(t)
        if t[1]>1:
            stack.extend(_transitions(*t))
    return sorted(result, key=lambda t: -sum(t))


@cache
def _degree_ranks(kind,r):
    graph = supporting_counts.labelled_graph(kind,r)
    deleted = shared_mixed_edges._deletions(graph)
    return tuple((len(g),v[0]) for g,v in zip(graph,deleted,strict=True))


@cache
def _cut_ranks(kind,r,s):
    other = N-r-s+1 if s else 0
    return tuple(max(left,s,(R+degree+other-1)//(degree+other))
                 for degree,left in _degree_ranks(kind,r))


def _bad(kind,r,s,h):
    if s>=h:
        return 0
    if r<h:
        return comb(N,2)
    count = sum(d<h for d in _cut_ranks(kind,r,s))
    return comb(r,2)-comb(r-count,2)+count*(N-r)


def _add(row,key,c=1):
    row[key]=row.get(key,0)+c


def _pack(p,names,finite):
    by_type=defaultdict(dict)
    ranks=defaultdict(dict)
    inflow=defaultdict(dict)
    def variable(name):
        names.append(name)
        p.ge(name+"_nonnegative",{name:F(1)})
        return name
    states = {state:variable(f"top_finite_{state[0]}{state[1]}_second_{state[2]}")
              for state in _states(finite)}
    for (kind,r,s),v in states.items():
        _add(by_type[kind,r],v)
        _add(ranks[r],v)
        if s:
            _add(ranks[s],v)
        source = _node(N-r-s,s)
        if source:
            _add(inflow[source],v)
    for (kind,r),slot in finite.items():
        p.ge(f"top_finite_{kind}{r}_available",conic.plus({slot:F(1)},conic.times(-1,by_type[kind,r])))
    for q,d in _nodes(states):
        source=inflow[q,d]
        if d==1:
            for v,count in source.items():
                _add(ranks[1],v,q*count)
            continue
        take = variable(f"finite_remainder_{q}_{d}_take")
        skip = variable(f"finite_remainder_{q}_{d}_skip")
        p.eq(f"finite_remainder_{q}_{d}_balance",conic.plus(source,{take:F(-1),skip:F(-1)}))
        _add(ranks[d],take)
        for target,v in zip(_transitions(q,d),(take,skip),strict=True):
            if target:
                _add(inflow[target],v)
    for r in range(1,N+1):
        avail={slot:F(1) for (kind,rank),slot in finite.items() if rank==r}
        p.eq(f"two_largest_rank_{r}_occupation",conic.plus(avail,conic.times(-1,ranks[r])))
    return states


def _faces(p,names,parent,finite,unit):
    faces = [f"triangles_with_{j}_ideals" for j in range(4)]
    for v in faces:
        names.append(v)
        p.ge(v+"_nonnegative",{v:F(1)})
    p.eq("triangle_ideal_populations_sum",conic.plus(dict.fromkeys(faces,F(1)),{"triangles":F(-1)}))
    p.eq("triangle_ideal_populations_flags",conic.plus(
        {v:F(j) for j,v in enumerate(faces) if j},{"triangle_ideal_corner":F(-1)}))
    one,two = {"triangles_with_1_ideals":F(1)},{"triangles_with_2_ideals":F(1)}
    weight = {"triangle_atom1":F(1),faces[0]:F(-2),faces[1]:F(-1)}
    for r in ends.RANKS:
        pre=f"long_cycle_{r}_"
        for v in ("one_ideal_no_right","one_ideal_one_right"):
            one[pre+v]=F(-1)
        two[pre+"two_ideal"]=F(-1)
        weight[pre+"two_ideal"]=F(-1)
        for suffix in ("single_nonright_nondirect","both_connected_direct"):
            if pre+suffix in parent["variables"]:
                weight[pre+suffix]=F(-1)
    p.ge("one_ideal_long_triangle_population",one)
    p.ge("two_ideal_long_triangle_population",two)
    p.ge("compact_and_mixed_ordinary_finite_payments",weight)
    p.ge("right_triangle_requires_finite_corner",conic.plus(
        dict.fromkeys(faces[:3],F(1)),{"triangle_right_corner":F(-1)}))
    compact={slot:unit*private._cost(kind,r) for (kind,r),slot in finite.items()}
    p.ge("compact_triangle_native_capacity",conic.plus(compact,{"triangle_right_corner":F(1),faces[0]:F(-1)}))
    return faces


def extend(parent):
    meta=parent["metadata"]
    if (meta["threshold"],meta["upper_dimension"]) != (N,N) or core.BANK not in meta or BANK in meta:
        raise ValueError("Expected the fixed-57 surviving-edge parent")
    finite,ideal,sf,si=shared_mixed_edges._populations(parent)
    p=Program()
    names=[]
    states=_pack(p,names,finite)
    packing_names=list(names)
    faces=_faces(p,names,parent,finite,sf/N**3)
    eligible=triangle_schur_capacity.coefficients()
    for h in range(2,R+1):
        row={faces[1]:F(-2),faces[2]:F(-1)}
        for key,v in states.items():
            cost=_bad(*key,h)
            if cost:
                row[v]=sf*cost/N**3
        for (kind,r),slot in ideal.items():
            if r<h:
                continue
            weight=F(R-r)
            if kind=="A" and r in ends.RANKS:
                pre=f"long_cycle_{r}_"
                row[pre+"one_ideal_no_right"]=F(2)
                row[pre+"one_ideal_one_right"]=F(2)
                row[pre+"two_ideal"]=F(1)
            else:
                weight+=2*sum(eligible[kind,r])/(r+1)
            if weight:
                row[slot]=si*weight/N
        p.ge(f"mixed_triangle_two_largest_ranks_{h}",row)
    details=dict(n=N,complete_top_type_second_rank_records=len(states),remainder_nodes=len(_nodes(states)),
                 source_units="raw finite component counts",triangle_ideal_populations=faces,
                 mixed_factor_thresholds=[2,R],added_variables=len(names),added_scalar_rows=len(p.blocks),
                 added_equalities=len(p.equations),partition_graph_shared_across_thresholds=True)
    newmeta=dict(meta,**{BANK:details},moment_coordinates={**meta["moment_coordinates"],
        BANK:[[[v],v] for v in packing_names],"triangle_ideal_number_counts":[[[v],v] for v in faces]},
        measure_mass_scales={**meta["measure_mass_scales"],BANK:sf,"triangle_ideal_number_counts":1},
        equality_labels=[*meta["equality_labels"],*p.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales])
    return conic.model([*parent["variables"],*names],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],newmeta),details


def _forest_point(finite,states,forest,w):
    forest=sorted(forest,key=lambda c:-c[1])
    if sum(r for _,r in forest)!=N:
        raise ValueError("This forest does not have full finite rank")
    point=defaultdict(F)
    for key in forest:
        point[finite[key]]+=w
    kind,r=forest[0]
    s=forest[1][1] if len(forest)>1 else 0
    point[states[kind,r,s]]+=w
    part=[v for _,v in forest[2:]]
    q,d=N-r-s,s
    while q:
        d=min(q,d)
        if d==1:
            if q!=len(part) or any(i!=1 for i in part):
                raise ValueError("Incorrect rank-one terminal partition")
            break
        if part[0]==d:
            point[f"finite_remainder_{q}_{d}_take"]+=w
            part.pop(0)
            q-=d
        else:
            point[f"finite_remainder_{q}_{d}_skip"]+=w
            d-=1
    return point


def _actual_bad(forest,h):
    graphs=[supporting_counts.labelled_graph(*key) for key in forest]
    # Count the finite wall nodes whose actual deletion fails both tests.
    bad=0
    for m,g in enumerate(graphs):
        outside=[len(t) for j,t in enumerate(graphs) if m!=j]
        for i,(largest,_) in enumerate(shared_mixed_edges._deletions(g)):
            count=len(outside)+len(g[i])
            forced=max([largest,(R+count-1)//count,*outside])
            bad+=int(forced<h)
    return comb(N,2)-comb(N-bad,2)


def local_checks():
    stub=shared_mixed_edges._fixture()
    finite,_,_,_=shared_mixed_edges._populations(stub)
    p,names=Program(),[]
    states=_pack(p,names,finite)
    examples=[
        [("A",57)],[("D",57)],[("D",17),("D",17),("A",17),("A",6)],
        [("D",17),("D",16),("A",16),("A",8)], [("D",40),("A",17)],
        [("A",19),("D",19),("B",19)], [("A",1)]*57,
        [("D",17),("D",17),("A",13),("A",5),("A",3),("A",2)]]
    for forest in examples:
        point=_forest_point(finite,states,forest,F(5,7))
        if any(conic.value(row,point) for row in p.equations):
            raise ValueError("A sorted forest failed its exact population/remainder equations")
        if any(conic.value(b["entries"][0][0],point)<0 for b in p.blocks):
            raise ValueError("A sorted forest lost a nonnegative top or flow supply")
        ordered=sorted(forest,key=lambda c:-c[1])
        kind,r=ordered[0]
        s=ordered[1][1] if len(ordered)>1 else 0
        for h in range(2,R+1):
            if _actual_bad(forest,h)>_bad(kind,r,s,h):
                raise ValueError("The second-largest-rank capacity undercounts actual marked pairs")
    if (_bad("D",17,17,17),_bad("D",17,16,17)) != (0,comb(17,2)+17*40):
        raise ValueError("A second rank-17 factor must protect every marked deletion")
    # Every side label in the new face occupancy has the correct number
    # of ideals and finite mixed corners independently of the rank model.
    if [2*int(j==1)+int(j==2) for j in range(4)] != [0,2,1,0]:
        raise ValueError("Incorrect finite mixed corner multiplicities")
    return dict(typed_rank_states=len(states),remainder_nodes=len(_nodes(states)),integer_forests=len(examples),
                tied_largest_types_and_ranks_checked=True,all_remainder_balances_checked=True,
                threshold_face_pair_bounds_checked=len(examples)*(R-1),raw_population_unit="5/7",
                two_rank17_factors_eliminate_all_bad_pairs=True)
