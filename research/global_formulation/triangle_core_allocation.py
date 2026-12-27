"""Joint occupation LP for all seven triangular face statuses at dimension 57.

Use the complete marked-core grammar and small varying cusp exception of
all_triangle_core_embeddings. Assign each triangle to its number of ideal
corners and its right-angle status. If a varying cusp factor has rank <=8,
choose one such eligible actual corner and charge it once to the common small
factor pool. Every other triangle chooses one minimal indefinite core and one
complete colored deletion pattern. Each of its connected marked deletions
consumes one compatible actual native pair. The physical number of copies is
one per pair of a finite component occurrence and V/(r+1) per pair in a
varying affine factor of rank r. Each copy defines a unique two-face corner.

All statuses use common supplies. At a finite corner of a triangle with j
ideal vertices, exactly j of its two selected edge directions are finite-to-
ideal. For every native mask bound its total mixed incidences between the
minimum and maximum node degrees in each registered deletion role, multiplied
by that role's actual mixed count. Thus the j-weighted total usage cannot
exceed the upper mixed count and the (2-j)-weighted usage cannot exceed twice
the full pair supply minus the lower mixed count. This includes the compact
mixed-endpoint rebate and handles 1- and 2-ideal triangles in the same pool.
At a large ideal corner all statuses share the one varying-factor pair pool.

The network represents the complete mask-to-descriptor allocation. Merge
descriptors of the same endpoint type iff the sets of native masks that
admit them agree on the entire classified type range. A regular pattern with
a descriptor having zero compatible native masks cannot occur. Keep every
other pattern up to these exact identifications with its multiplicities.
Recursively partition each native mask into two disjoint proper subsets;
flow may reach exactly its constituent singleton descriptors. Identical
subset nodes merge within each channel. Every ordinary allocation routes
along these paths, and any feasible subset flow decomposes into ordinary
allocations because the network is finite and acyclic.

The parent constraints and all 26 manuscript potentials are retained.
A solution to the auxiliary coordinate fiber can certify that an exact parent
point lifts to this LP. A failed restricted solve gives no geometric bound.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache

from . import all_triangle_core_embeddings as shared, conic, finite_core_embeddings as compact
from . import shared_mixed_edges as mixed
from .moments import Program


BANK = "triangle_core_allocation"
IDEAL = 3
SOURCES = (*shared.SOURCES,"research/global_formulation/triangle_core_allocation.py")


@cache
def _schema():
    finite_types = mixed._types(False)
    ideal_types = mixed._types(True)
    native = [{m for t in finite_types for m in compact._inventory(*t)},
              {m for t in ideal_types for m in shared._affine_pairs(*t)[0]}]
    k = len(compact._cores()[0])
    maps,classes = [],[]
    for masks in native:
        hosts = defaultdict(list)
        for i,mask in enumerate(sorted(masks)):
            for d in compact._members(mask):
                hosts[d].append(i)
        keys = sorted({tuple(host) for host in hosts.values()})
        ids = {key:i for i,key in enumerate(keys)}
        descriptor = {d:ids[tuple(host)] for d,host in hosts.items()}
        def reduce(mask):
            result = 0
            for d in compact._members(mask):
                result |= 1<<descriptor[d]
            return result
        maps.append({mask:reduce(mask) for mask in masks})
        classes.append(descriptor)
    patterns = {}
    inaccessible = Counter()
    for cls,options in shared._colored().items():
        j,_ = cls
        keep = set()
        for duties in options:
            route = []
            for d in duties:
                at_ideal,index = divmod(d,k)
                if index not in classes[at_ideal]:
                    break
                route.append((IDEAL if at_ideal else j, classes[at_ideal][index]))
            else:
                keep.add(tuple(sorted(route)))
                continue
            inaccessible[cls] += 1
        patterns[cls] = tuple(sorted(keep))
    return maps,classes,patterns,inaccessible


def _budgets(parent):
    maps,_,_,_ = _schema()
    finite,ideal,sf,si = mixed._populations(parent)
    all_pairs,lower,upper = defaultdict(dict),defaultdict(dict),defaultdict(dict)
    small = {}
    for key,slot in finite.items():
        counts = Counter()
        for mask,copies in compact._inventory(*key).items():
            counts[maps[0][mask]] += copies
        for b,copies in counts.items():
            all_pairs[0,b][slot] = sf*copies/mixed.N**3
        for variable,group in compact._mixed_roles(*key).items():
            degrees = []
            for native in group:
                total = Counter()
                for mask,copies in native.items():
                    total[maps[0][mask]] += copies
                degrees.append(total)
            for b in set().union(*degrees):
                low = min(d[b] for d in degrees)
                high = max(d[b] for d in degrees)
                if low:
                    lower[b][variable] = F(low)
                upper[b][variable] = F(high)
    for key,slot in ideal.items():
        counts,exception = shared._affine_pairs(*key)
        unit = si/(mixed.N*(key[1]+1))
        merged = Counter()
        for mask,copies in counts.items():
            merged[maps[1][mask]] += copies
        for b,copies in merged.items():
            all_pairs[1,b][slot] = unit*copies
        if exception:
            small[slot] = unit*exception
    return all_pairs,lower,upper,small


def _split(mask):
    low = (mask & -mask).bit_length()-1
    high = mask.bit_length()-1
    if low==high:
        return ()
    span = 1<<((low^high).bit_length()-1)
    boundary = (high//span)*span
    left = mask & ((1<<boundary)-1)
    return left,mask^left


def _dag(roots):
    children = {}
    def visit(mask):
        if mask not in children:
            children[mask] = _split(mask)
            for child in children[mask]:
                visit(child)
    for root in roots:
        visit(root)
    return children


def _write(patterns,demands,budgets):
    all_pairs,lower,upper,small = budgets
    program = Program()
    added = []
    def variable(name):
        added.append(name)
        program.ge(name+"_nonnegative",{name:F(1)})
        return name
    balances = defaultdict(dict)
    exceptions = {}
    pattern_count = 0
    for (j,right),options in sorted(patterns.items()):
        used = {}
        for i,duties in enumerate(options):
            v = variable(f"triangle_core_pattern_{j}_{right}_{i}")
            used[v] = F(1)
            for (channel,d),number in Counter(duties).items():
                balances[channel,1<<d][v] = -F(number)
        pattern_count += len(options)
        if j:
            v = variable(f"triangle_core_exception_{j}_{right}")
            exceptions[v] = F(-1)
            used[v] = F(1)
        program.eq(f"triangle_core_class_{j}_{right}",
                   conic.plus(used,conic.times(-1,demands[j,right])))
    program.ge("triangle_core_single_small_cusp_pool",conic.plus(small,exceptions))

    root_count = 0
    arc_count = 0
    for ideal in range(2):
        roots = sorted(mask for color,mask in all_pairs if color==ideal)
        channels = (IDEAL,) if ideal else range(3)
        graph = _dag(roots)
        ids = {b:i for i,b in enumerate(sorted(graph))}
        for b in roots:
            source = all_pairs[ideal,b]
            assignments = {}
            uses_mixed,uses_same = {},{}
            for channel in channels:
                v = variable(f"triangle_core_native_{channel}_{ids[b]}")
                root_count += 1
                balances[channel,b][v] = F(1)
                assignments[v] = F(-1)
                if not ideal:
                    uses_mixed[v] = F(-channel)
                    uses_same[v] = F(channel-2)
            label = f"triangle_core_{ideal}_{ids[b]}"
            program.ge(label+"_supply",conic.plus(source,assignments))
            if not ideal:
                program.ge(label+"_mixed_directions",conic.plus(upper.get(b,{}),uses_mixed))
                program.ge(label+"_finite_directions",conic.plus(conic.times(2,source),
                           conic.times(-1,lower.get(b,{})),uses_same))
        for channel in channels:
            for b in sorted(graph):
                for child in graph[b]:
                    v = variable(f"triangle_core_flow_{channel}_{ids[b]}_{ids[child]}")
                    arc_count += 1
                    balances[channel,b][v] = F(-1)
                    balances[channel,child][v] = F(1)
            for b in sorted(graph):
                program.eq(f"triangle_core_balance_{channel}_{ids[b]}",balances.pop((channel,b),{}))
    if balances:
        raise ValueError("A demand descriptor has no native singleton in its channel")
    details = dict(pattern_mass_coordinates=pattern_count,exception_classes=len(exceptions),
                   native_bucket_channels=root_count,subset_network_arcs=arc_count,
                   native_compatibility_masks=len(all_pairs))
    return program,added,details


def extend(parent):
    meta = parent["metadata"]
    registry = meta["moment_coordinates"]
    if BANK in registry or shared.status.BANK not in registry or compact.transport.BANK not in registry:
        raise ValueError("Require registered polygon counts and mixed edge roles")
    _,classes,patterns,inaccessible = _schema()
    p,added,details = _write(patterns,shared._demands(),_budgets(parent))
    if set(added)&set(parent["variables"]):
        raise ValueError("A new occupation coordinate already belongs to the parent")
    details.update(n=mixed.N,uniform_lift=__doc__,
        classification_reference=compact.short.REFERENCE,pooled_small_max_rank=8,
        native_equivalence_classes=[len(set(d.values())) for d in classes],
        complete_pattern_counts=[[j,r,len(shared._colored()[j,r]),inaccessible[j,r],len(patterns[j,r])]
                                 for j,r in sorted(patterns)],
        new_variables=len(added),new_equalities=len(p.equations),new_scalar_rows=len(p.blocks),
        physical_unit="per two-face",parent_constraints_retained=True,accepted_bounds_changed=False)
    updated = dict(meta,moment_coordinates={**registry,BANK:[[[v],v] for v in added]},
        measure_mass_scales={**meta["measure_mass_scales"],BANK:1},
        equality_labels=[*meta["equality_labels"],*p.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales],
        **{BANK:details})
    return conic.model([*parent["variables"],*added],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],updated),details


def _audit(model,point):
    if set(point)!=set(model["variables"]):
        raise ValueError("Incomplete point for exact scalar LP replay")
    for i,row in enumerate(model["equations"]):
        if conic.value(row,point):
            raise ValueError(f"Nonzero original equality {i}")
    minimum = None
    for block in model["blocks"]:
        if len(block["entries"])!=1 or len(block["entries"][0])!=1:
            raise ValueError("Expected a scalar allocation LP")
        value = conic.value(block["entries"][0][0],point)
        if value<0:
            raise ValueError("Violated original cone "+block["name"])
        minimum = value if minimum is None else min(minimum,value)
    return dict(equalities=len(model["equations"]),scalar_blocks=len(model["blocks"]),
                minimum_scalar_slack=minimum)


def fixed_parent_fiber(parent,child,point):
    """Fix an exactly feasible parent point, remove forced zeros, retain all other rows.

    Call a native rational LP backend on the returned program with objective
    {}. A feasible primal is sufficient; pass that vector to lift_fiber.
    Constant contradictory constraints are preserved.
    """
    raw = {v:F(x) for v,x in point.items()}
    _audit(parent,raw)
    n,ne,nb = len(parent["variables"]),len(parent["equations"]),len(parent["blocks"])
    if (child["variables"][:n]!=parent["variables"] or child["equations"][:ne]!=parent["equations"]
            or child["blocks"][:nb]!=parent["blocks"] or BANK not in child["metadata"]):
        raise ValueError("Fixed-parent recovery needs the exact registered allocation append")
    added = child["variables"][n:]
    def specialize(row):
        constant = F(row.get("",0))
        free = {}
        for v,c in row.items():
            if v in raw:
                constant += c*raw[v]
            elif v:
                free[v] = c
        if constant:
            free[""] = constant
        return free
    equations = [specialize(row) for row in child["equations"][ne:]]
    inequalities = [(b["name"],specialize(b["entries"][0][0])) for b in child["blocks"][nb:]]
    positive = {next(iter(row)) for _,row in inequalities if len(row)==1 and "" not in row
                and next(iter(row.values()))>0}
    if not set(added)<=positive:
        raise ValueError("Every allocation coordinate must have a registered nonnegative cone")
    # In a homogeneous row of like signs, zero follows coordinatewise from
    # nonnegativity. Repeat after each wave of deductions (including the
    # network levels from zero buckets and the inactive triangle statuses).
    zero = set()
    while True:
        found = set()
        def check(row,equality):
            if "" in row:
                return
            active = [(v,c) for v,c in row.items() if v not in zero]
            if active and (all(c<0 for _,c in active) or (equality and all(c>0 for _,c in active))):
                found.update(v for v,_ in active)
        for row in equations:
            check(row,True)
        for _,row in inequalities:
            check(row,False)
        if not found:
            break
        zero.update(found)
    def cleaned(row):
        return {v:c for v,c in row.items() if v not in zero}
    p = Program()
    for i,row in enumerate(equations):
        p.eq(f"fiber_equation_{i}",cleaned(row))
    for name,row in inequalities:
        r = cleaned(row)
        if set(r)=={""} and r[""]>=0:
            continue
        p.ge(name,r)
    fiber = conic.model([v for v in added if v not in zero],p.blocks,p.equations,
                        dict(role="exact fiber over one checked original parent point",
                             parent_point_sha256=conic.digest_bytes(conic.canonical(raw))))
    return fiber,dict(append_variables=len(added),proved_zero=len(zero),remaining_variables=len(fiber["variables"]),
                      scalar_blocks=len(p.blocks),equalities=len(p.equations))


def lift_fiber(child,parent_point,fiber_point):
    """Zero-fill omitted auxiliary coordinates, then verify every equation and cone."""
    names = set(child["variables"])
    if set(parent_point)&set(fiber_point) or not (set(parent_point)|set(fiber_point))<=names:
        raise ValueError("Overlapping or unknown coordinates in allocation lift")
    values = dict.fromkeys(child["variables"],F(0))
    values.update({v:F(x) for v,x in parent_point.items()})
    values.update({v:F(x) for v,x in fiber_point.items()})
    return values,_audit(child,values)


def local_checks():
    # One shared finite bucket of three copies supplies two compact incidences
    # and one mixed incidence. Three large ideal copies and one small exception
    # cover the rest. The two uses of descriptor zero in a pattern are distinct.
    patterns = {(0,0):(((0,0),(0,0)),), (1,0):(((1,1),(3,0)),),
                (2,1):(((3,0),(3,1)),)}
    demands = {(0,0):{"":F(1)},(1,0):{"":F(1)},(2,1):{"":F(2)}}
    budgets = ({(0,3):{"":F(3)},(1,3):{"":F(3)}},{3:{"":F(1)}},
               {3:{"":F(1)}},{"":F(1)})
    p,added,_ = _write(patterns,demands,budgets)
    fixture = conic.model(added,p.blocks,p.equations)
    point = dict.fromkeys(added,F(0))
    for j,r in patterns:
        point[f"triangle_core_pattern_{j}_{r}_0"] = F(1)
    point["triangle_core_exception_2_1"] = F(1)
    for channel,zero,one in ((0,2,0),(1,0,1),(3,2,1)):
        point[f"triangle_core_native_{channel}_2"] = F(zero+one)
        point[f"triangle_core_flow_{channel}_2_0"] = F(zero)
        point[f"triangle_core_flow_{channel}_2_1"] = F(one)
    _audit(fixture,point)
    # The exact allocation must fail if one ideal pair is used a second time.
    duplicate = dict(point,triangle_core_native_3_2=F(4))
    try:
        _audit(fixture,duplicate)
    except ValueError:
        pass
    else:
        raise ValueError("The same native ideal pair could be overspent")
    for mask in range(1,128):
        graph = _dag([mask])
        leaves = {x for x,children in graph.items() if not children}
        if leaves!={1<<i for i in compact._members(mask)}:
            raise ValueError("Descriptor transport changed the native eligibility mask")
        if any(parts and (parts[0]&parts[1] or parts[0]|parts[1]!=node)
               for node,parts in graph.items()):
            raise ValueError("A routed mask was not partitioned into disjoint pieces")
    _,_,options,inaccessible = _schema()
    if set(options)!=set(shared.CLASSES) or not options[0,0]:
        raise ValueError("Incomplete projected status coverage")
    if any(any(channel!=IDEAL for channel,_ in option) for option in options[2,1]):
        raise ValueError("A finite right vertex acquired a connected internal marked pair")
    return dict(status="TRIANGLE_CORE_ALLOCATION_LOCAL_CHECKS_PASSED",binary_mask_fixtures=127,
                repeated_descriptor_and_shared_status_supply_checked=True,
                finite_mixed_direction_counts_checked=True,small_cusp_exception_checked=True,
                complete_class_grammar=[[j,r,len(options[j,r]),inaccessible[j,r]] for j,r in sorted(options)],
                accepted_bounds_changed=False)
