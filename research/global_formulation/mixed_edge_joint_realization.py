"""Joint matched-forest cone for the native, affine and spectator edge roles.

On a physical mixed edge take the type of its native finite component and
the multiset D obtained by deleting the marked wall. Each other finite
component is an unchanged spectator. At the ideal end, one wall is deleted
in every affine factor. Match the occurrences in D injectively to equal
pieces among the affine deletions; all other pieces are the spectators.

Starting with (n-1,D), an affine role of rank s assigns a submultiset T
of its pieces to D and moves to (q-s,D-T). While D is nonempty, use next
the factor assigned its largest remaining piece, ordered by rank then type,
and consume all marks assigned to that factor. Once D is empty, use the
remaining factors in any order. Reordering factors preserves the edge, and
this rule retains a path for every geometrically lifted configuration.

Conversely, decompose a feasible flow in the finite decreasing-rank DAG
into weighted paths, dividing sources among the native roles of the same D.
For each arc label (s,T), the role-option weights sum to precisely the mass
of all traversals of that label. Assign options to those traversals in these
proportions, splitting paths as needed. Any option of this label fits every
such traversal. Then each path carries a matched D, its leftover pieces form
its finite spectators, and their aggregate counts equal the original parent
spectator coordinates by the parent's spherical-type balances. Conversely
each matching configuration lifts by the ordered path rule. This characterizes
the joint cone in these role marginals, with the parent's I2(m>=5) grouping.
It does not characterize geometric realization of pairs of endpoint stars or
the joint distribution with additional parent coordinates such as rank arcs.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache

from . import conic, edge_completion_pricing as pricing, mixed_edge_forest_transport as transport
from . import shared_mixed_edges as mixed
from .moments import Program


N, R = transport.N, transport.R
BANK = "mixed_edge_joint_realization"
SOURCES = tuple(sorted(set((*pricing.SOURCES,
    "research/global_formulation/mixed_edge_joint_realization.py"))))


def _roles(types, affine):
    roles = {}
    for key in sorted(types):
        for i,(sig,_) in enumerate(pricing._profiles(key,affine)):
            roles[transport._name(affine,key,i)] = (key[1],sig)
    return roles


def _network(rank, native, affine):
    """Prune using exact backward rank masks then forward source reachability."""
    targets = {sig for _,sig in native.values()}
    if any(len(d)>3 for d in targets):
        raise ValueError("A native spherical deletion has more than three pieces")
    states = pricing._states(targets)
    all_targets = set(states)
    options, steps = {}, defaultdict(set)
    for role,(s,pieces) in affine.items():
        if s != sum(r for _,r in pieces) or not 1<=s<=rank:
            raise ValueError("An affine deletion does not preserve its positive rank")
        choices = tuple(sorted((s,t) for t,_ in pricing._splits(pieces) if t in all_targets))
        options[role] = choices
        for _,t in choices:
            steps[t].add(s)
    for s,pieces in native.values():
        if s-1!=sum(r for _,r in pieces) or not 1<=s<=rank+1:
            raise ValueError("Incorrect native spherical deletion rank")
    transitions = {}
    masks = {}
    cap = (1 << (rank+1))-1
    for target in states:
        if not target:
            transitions[()] = [(s,(),()) for s in sorted(steps[()])]
            mask = 1
            for q in range(rank):
                if mask & (1 << q):
                    for s in steps[()]:
                        mask |= 1 << (s+q)
        else:
            largest = max(target,key=lambda t: (t[1],t[0]))
            transitions[target] = [(s,t,left) for t,left in pricing._splits(target)
                                   if largest in t for s in sorted(steps[t])]
            mask = 0
            for s,_,left in transitions[target]:
                mask |= masks[left] << s
        masks[target] = mask & cap

    at = [set() for _ in range(rank+1)]
    at[rank] = {d for d in targets if masks[d] & (1 << rank)}
    arcs = []
    labels = set()
    for q in range(rank,0,-1):
        for d in sorted(at[q]):
            for s,t,left in transitions[d]:
                if s<=q and masks[left] & (1 << (q-s)):
                    tail,head,label = (q,d),(q-s,left),(s,t)
                    arcs.append((tail,head,label))
                    labels.add(label)
                    at[q-s].add(left)
    options = {role: tuple(lab for lab in choices if lab in labels)
               for role,choices in options.items()}
    return dict(rank=rank,native=native,affine=affine,options=options,
        nodes=tuple((q,d) for q in range(rank,-1,-1) for d in sorted(at[q])),
        arcs=arcs,labels=tuple(sorted(labels)))


@cache
def _full_network(rank):
    if not 1<=rank<=R:
        raise ValueError("The registered finite and affine schemas cover ranks 1 through 56")
    native = _roles((key for key in mixed._types(False) if key[1]<=rank+1),False)
    affine = _roles((key for key in mixed._types(True) if key[1]<=rank),True)
    return _network(rank,native,affine)


def _counts(net):
    choices = net["options"].values()
    # For a unique surviving option its weight is the original affine role.
    # A role without a surviving option is set to zero by its role equation.
    split = sum(len(v) for v in choices if len(v)>1)
    live = set(net["nodes"])
    return dict(total_affine_rank=net["rank"],native_roles=len(net["native"]),
        affine_roles=len(net["affine"]),live_states=len(live),live_arcs=len(net["arcs"]),
        distinct_arc_labels=len(net["labels"]),split_option_variables=split,
        single_option_roles=sum(len(v)==1 for v in choices),
        dead_affine_roles=sum(not v for v in choices),
        dead_native_roles=sum((net["rank"],d) not in live for _,d in net["native"].values()),
        new_nonnegative_coordinates=len(net["arcs"])+split,
        exceeds_100000_arcs=len(net["arcs"])>100000)


def census(rank=R):
    """Construct the combinatorial DAG only; allocate no LP rows or solver state."""
    return _counts(_full_network(rank))


def _write(net):
    """One scalar per live arc and per genuine affine-role split; no flow-state × role array."""
    p,added = Program(),[]
    one = F(1)
    def nonnegative(name):
        added.append(name)
        p.ge(name+"_nonnegative",{name:one})
        return name

    by_state,by_label = defaultdict(dict),defaultdict(dict)
    for role,(_,sig) in net["native"].items():
        by_state[net["rank"],sig][role] = one
    for i,(tail,head,label) in enumerate(net["arcs"]):
        a = nonnegative(f"joint_edge_arc_{i}")
        by_state[tail][a] = -one
        by_state[head][a] = one
        by_label[label][a] = -one
    for i,(state,row) in enumerate(sorted(by_state.items())):
        if state!=(0,()):
            p.eq(f"joint_edge_state_{i}",row)

    for i,(role,choices) in enumerate(net["options"].items()):
        if len(choices)==1:
            by_label[choices[0]][role] = one
            continue
        split = {role:-one}
        for j,label in enumerate(choices):
            z = nonnegative(f"joint_edge_split_{i}_{j}")
            by_label[label][z] = one
            split[z] = one
        p.eq(f"joint_edge_affine_role_{i}",split)
    for i,label in enumerate(net["labels"]):
        p.eq(f"joint_edge_common_label_{i}",by_label[label])
    return p,added


def _check_parent(parent,net):
    """Verify the literal type identities used to recover spectator counts."""
    registry = parent["metadata"]["moment_coordinates"]
    if BANK in registry or transport.BANK not in registry:
        raise ValueError("Attach the joint cone once, after mixed-edge forest transport")
    finite,_,_,_ = mixed._populations(parent)
    names = set(parent["variables"])
    equations = dict(zip(parent["metadata"]["equality_labels"],parent["equations"],strict=True))
    rows = defaultdict(dict)
    for key in finite:
        if key[1]<N:
            rows[key][transport._spectator(key)] = 1
    for sign,record in ((1,net["native"]),(-1,net["affine"])):
        for role,(_,sig) in record.items():
            if role not in names:
                raise ValueError("A required typed parent role is missing")
            for key,number in Counter(sig).items():
                rows[key][role] = sign*number
    for (kind,r),row in rows.items():
        normalized = conic.times(F(1,max(map(abs,row.values()))),row)
        if equations.get(f"mixed_edge_type_{kind}{r}")!=normalized:
            raise ValueError("A parent spherical edge balance changed")


def extend(parent):
    net = _full_network(R)
    _check_parent(parent,net)
    p,added = _write(net)
    stats = _counts(net)
    if len(added)!=stats["new_nonnegative_coordinates"]:
        raise ValueError("The joint cone census and allocated roles differ")
    meta = parent["metadata"]
    details = dict(**stats,dimension=N,new_equalities=len(p.equations),new_scalar_rows=len(p.blocks),
        complete_role_projection="native deletion, each affine deletion, each finite spectator",
        uniform_lift=__doc__,normalization="mixed edges per two-face; parent role units",
        accepted_bounds_changed=False)
    updated = dict(meta,moment_coordinates={**meta["moment_coordinates"],BANK:[[[v],v] for v in added]},
        measure_mass_scales={**meta["measure_mass_scales"],BANK:1},
        equality_labels=[*meta["equality_labels"],*p.labels],
        equality_positive_divisors=[*meta["equality_positive_divisors"],*p.equality_scales],
        **{BANK:details})
    return conic.model([*parent["variables"],*added],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],updated),details


def _witness(net,edges):
    """Lift concrete matched edges to the written scalar rows in their original units."""
    p,added = _write(net)
    variables = [*net["native"],*net["affine"],*added]
    point = dict.fromkeys(variables,F(0))
    arc_index = {arc:i for i,arc in enumerate(net["arcs"])}
    option_index = {role:i for i,role in enumerate(net["options"])}
    for weight,role,assignments in edges:
        point[role] += weight
        source = net["rank"],net["native"][role][1]
        for factor,t in assignments:
            s = net["affine"][factor][0]
            left = next(left for used,left in pricing._splits(source[1]) if used==t)
            target,label = (source[0]-s,left),(s,t)
            point[f"joint_edge_arc_{arc_index[source,target,label]}"] += weight
            point[factor] += weight
            choices = net["options"][factor]
            if len(choices)>1:
                point[f"joint_edge_split_{option_index[factor]}_{choices.index(label)}"] += weight
            source = target
        if source!=(0,()):
            raise ValueError("The constructive edge does not terminate")
    model = conic.model(variables,p.blocks,p.equations)
    conic.check_point(model,point)
    return point


def local_checks():
    a1,b2 = ("A",1),("B",2)
    target = (a1,b2)
    # Verify each diagram against the complete deletion table, including
    # the affine-D4 valence-four case and the double bonds of affine C4.
    for key,ideal,sig in ((("B",4),False,target),(("D",4),True,(a1,)*4),
            (("C",4),True,(b2,)*2),(("C",3),True,target),(a1,True,(a1,))):
        if sig not in dict(pricing._profiles(key,ideal)):
            raise ValueError("The expected native or affine marked fixture diagram changed")
    native = {"B4_mark":(4,target)}
    bad = _network(4,native,{"D4_center":(4,(a1,)*4),"C4_center":(4,(b2,)*2)})
    if Counter(target+target+(a1,a1))!=Counter((a1,)*4+(b2,)*2):
        raise ValueError("The mismatched fixture lost equal spherical first moments")
    # Two rank-four factors, one per edge, cannot supply either mixed target.
    p,_ = _write(bad)
    if bad["arcs"] or {"B4_mark":F(1)} not in p.equations:
        raise ValueError("The joint cone failed to force the unsupported native role to zero")
    # The good affine pair has the same rank sum. C3 can consume both pieces
    # and A1 can fill the rank, or C3 can consume B2 and A1 can carry A1.
    good = _network(4,native,{"C3_mark":(3,target),"A1_mark":(1,(a1,))})
    _witness(good,[(F(2,3),"B4_mark",[("C3_mark",target),("A1_mark",())]),
                   (F(1,3),"B4_mark",[("C3_mark",(b2,)),("A1_mark",(a1,))])])
    # When both target pieces coincide they can come from a common factor or
    # two copies of the same factor. The order must preserve both possibilities.
    repeated = _network(4,{"native_A5":(5,(("A",2),)*2)},
        {"A2_mark":(2,(("A",2),))})
    _witness(repeated,[(F(1),"native_A5",[("A2_mark",(("A",2),))]*2)])
    return dict(status="MIXED_EDGE_JOINT_REALIZATION_LOCAL_CHECKS_PASSED",
        rank_four_same_first_moments_unmatchable=True,
        positive_control_exact_rational_path_mixture=True,
        multiple_identical_target_and_affine_occurrences_checked=True,
        fixture_rank_four_balances={"A1":4,"B2":2},accepted_bounds_changed=False)
