"""Match typed spherical components on finite-to-ideal edges, per two-face.

Orient each physical mixed edge from its finite vertex to its cusp. If a
finite component C of rank r contains the removed node i, the edge forest is
(C-i) together with all other finite components. At a physical copy of C a
particular i can be removed on just one edge; the same C can be an unchanged
spectator on at most n-r edges. Finite raw component slots multiplied by
scale_F/n^3 are component occurrences per two-face.

At the other end, one node is removed in EVERY affine factor, since the
endpoint is a vertex of the product-of-simplices link. On a factor T of
rank s a specified deleted node occurs on V/(s+1) edges at a cusp with V
link vertices. Thus an ideal raw type slot times scale_I/[n(s+1)] bounds
occurrences of that deletion per two-face. Equal deletion signatures are
pooled with their true multiplicities. We use every spherical type and rank.
Finite I_2(m), m>=5, is one parent bin; surviving bonds of labels 5,6 or
higher share that bin. Simple and double bonds retain A2 and B2 separately.

One rank DAG starts with n-r units of rank still to consume after the
finite deletion role is chosen. An arc removes one whole spectator rank.
Another DAG packs all affine factor ranks to n-1 on each ideal endpoint,
sharing the parent's reflected cusp rank paths: choose its same path and
reverse-path average for the mixed subset. Its arc occupations are at most
the parent arc occupations after conversion to V per cusp. Match these two
rank accounts to the corresponding typed occurrences, then match the full
multiset of surviving labeled component types in the aggregate. Each actual
edge has identical forests on both sides, so matches every type coordinate
at once. The LP relaxes possible correlations between different components
on *the same* edge. It does not infer forest-by-forest matching from equal
first moments. The rank DAGs have O(n^2) arcs and enumerate no vertex forests.

Both one-ideal and two-ideal triangles have exactly TWO distinct mixed
sides. An original edge lies in n-1 two-faces. Consequently 2(T1+T2)
is at most (n-1) times the number of mixed edges. All quantities use the
same f2 normalization. The formulas are rank uniform, instantiated at 57.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import prod

from . import conic, cycle_edge_companions as deletions, shared_mixed_edges as mixed
from . import cusp_rank_packing as cusp_packing
from .moments import Program


N, R = mixed.N, mixed.N-1
BANK = "mixed_edge_forest_transport"
MASS = "mixed_forest_edges"
SOURCES = tuple(sorted(set((*mixed.SOURCES,*deletions.SOURCES,*cusp_packing.SOURCES,
    "research/global_formulation/cycle_edge_companions.py","research/global_formulation/surviving_rank_population.py"))))


def _type(name):
    kind,r = name
    if kind not in ("A","B","D","E6","E7","E8","F4","H3","H4","I2"):
        raise ValueError("Unknown surviving component class "+kind)
    return kind[0],r


def _profiles(key,affine):
    kind,r = key
    result = Counter()
    for signature,multiplicity in deletions._deletions(kind,r,affine).items():
        typed = tuple(sorted(_type(t) for t in signature))
        if sum(s for _,s in typed)!=r-1+int(affine):
            raise ValueError("A deletion has the wrong total spherical rank")
        result[typed] += multiplicity
    if sum(result.values())!=r+int(affine):
        raise ValueError("Grouped deletion multiplicities lost a node")
    return sorted(result.items())


def _name(affine,key,index):
    return f"mixed_{'ideal' if affine else 'finite'}_delete_{key[0]}{key[1]}_{index}"


def _spectator(key):
    return f"mixed_finite_spectator_{key[0]}{key[1]}"


def _finite_arc(q,s):
    return f"mixed_finite_path_{q}_{s}"


def _ideal_arc(start,s):
    return f"mixed_ideal_path_{min(start,R-s-start)}_{s}"


def _ideal_orbits():
    for s in range(1,R+1):
        for q in range((R-s)//2+1):
            yield q,s,R-s-q


def extend(parent):
    meta = parent["metadata"]
    if BANK in meta["moment_coordinates"]:
        raise ValueError("The mixed-edge transport is already registered")
    finite,ideal,sf,si = mixed._populations(parent)
    packed = meta["cusp_rank_packing"]
    if packed["total_factor_rank"]!=R or F(packed["shared_mass_scale"])!=si:
        raise ValueError("The parent cusp paths use a different total rank or scale")
    parent_arcs = {(v["start"],v["rank"]):v for v in packed["arcs"]}
    if set(parent_arcs)!={(q,s) for q,s,_ in _ideal_orbits()}:
        raise ValueError("Incomplete parent cusp path registry")
    p,added = Program(),[]
    def variable(name):
        added.append(name)
        p.ge(name+"_nonnegative",{name:F(1)})
        return name

    variable(MASS)
    p.ge("mixed_edge_two_sides_per_mixed_triangle",{MASS:F(R),"triangles_with_1_ideals":F(-2),
                                                    "triangles_with_2_ideals":F(-2)})
    starts = defaultdict(dict)
    spectator_ranks,ideal_ranks = defaultdict(dict),defaultdict(dict)
    balances = defaultdict(dict)
    role_count = {MASS:F(-1)}
    for affine,slots in ((False,finite),(True,ideal)):
        for key,slot in sorted(slots.items()):
            kind,r = key
            if not affine and r<N:
                spectator = variable(_spectator(key))
                spectator_ranks[r][spectator] = F(1)
                balances[key][spectator] = F(1)
                p.ge(spectator+"_supply",{slot:sf*F(N-r,N**3),spectator:F(-1)})
            unit = si/F(N*(r+1)) if affine else sf/F(N**3)
            for index,(signature,copies) in enumerate(_profiles(key,affine)):
                name = variable(_name(affine,key,index))
                p.ge(name+"_supply",{slot:unit*copies,name:F(-1)})
                if affine:
                    ideal_ranks[r][name] = F(1)
                else:
                    starts[N-r][name] = F(1)
                    role_count[name] = F(1)
                for t,number in Counter(signature).items():
                    if t not in finite:
                        raise ValueError("Unregistered spherical edge type "+str(t))
                    balances[t][name] = F(-number if affine else number)
    p.eq("mixed_one_finite_deletion_per_edge",role_count)
    for t,row in sorted(balances.items()):
        p.eq(f"mixed_edge_type_{t[0]}{t[1]}",row)

    # Conservation above zero suffices: all paths strictly descend and
    # an edge with a full-rank finite host has an empty spectator path.
    finite_balance = [dict(starts[q]) for q in range(R+1)]
    for q in range(1,R+1):
        for s in range(1,q+1):
            arc = variable(_finite_arc(q,s))
            finite_balance[q][arc] = F(-1)
            finite_balance[q-s][arc] = F(1)
            spectator_ranks[s][arc] = F(-1)
    for q in range(1,R+1):
        p.eq(f"mixed_finite_remaining_rank_{q}",finite_balance[q])
        p.eq(f"mixed_finite_spectator_rank_{q}",spectator_ranks[q])

    ideal_balance = [{} for _ in range(R+1)]
    ideal_balance[0][MASS] = F(-1)
    for q,s,mirror in _ideal_orbits():
        parent_entry = parent_arcs[q,s]
        members = {q,mirror}
        if parent_entry["reflected_start"]!=mirror or parent_entry["orbit_size"]!=len(members):
            raise ValueError("Incorrect parent reflected arc")
        arc = variable(_ideal_arc(q,s))
        p.ge(arc+"_available_in_parent",{parent_entry["variable"]:si/N,arc:F(-1)})
        ideal_ranks[s][arc] = F(-1)
        for start in members:
            weight = F(1,len(members))
            ideal_balance[start][arc] = ideal_balance[start].get(arc,0)+weight
            end = start+s
            ideal_balance[end][arc] = ideal_balance[end].get(arc,0)-weight
    for q in range((R+1)//2):
        p.eq(f"mixed_ideal_path_conservation_{q}",ideal_balance[q])
    for s,row in sorted(ideal_ranks.items()):
        p.eq(f"mixed_ideal_factor_rank_{s}",row)
    details = dict(dimension=N, normalization="physical mixed edges per two-face",
        finite_type_count=len(finite),affine_type_count=len(ideal),matched_edge_types=len(balances),
        finite_rank_arcs=R*(R+1)//2,ideal_rank_arc_orbits=len(parent_arcs),
        new_coordinates=len(added),new_equalities=len(p.equations),new_inequalities=len(p.blocks),
        uniform_lift=__doc__, type_matching="all surviving first moments on the common mixed-edge population")
    updated = dict(meta,moment_coordinates={**meta["moment_coordinates"],BANK:[[[v],v] for v in added]},
        measure_mass_scales={**meta["measure_mass_scales"],BANK:1},
        equality_labels=[*meta.get("equality_labels",[]),*p.labels],
        equality_positive_divisors=[*meta.get("equality_positive_divisors",[]),*p.equality_scales],
        **{BANK:details})
    return conic.model([*parent["variables"],*added],[*parent["blocks"],*p.blocks],
                       [*parent["equations"],*p.equations],updated),details


def _fixture():
    stub = mixed._fixture()
    old = stub["metadata"]
    arcs = [dict(start=q,rank=s,reflected_start=mirror,orbit_size=1+int(q!=mirror),
                 variable=f"fixture_rank_arc_{q}_{s}") for q,s,mirror in _ideal_orbits()]
    names = [*stub["variables"],*(a["variable"] for a in arcs),
             "triangles_with_1_ideals","triangles_with_2_ideals"]
    return conic.model(names,stub["blocks"],stub["equations"],dict(old,
        cusp_rank_packing=dict(total_factor_rank=R,shared_mass_scale=N,arcs=arcs),
        equality_labels=[],equality_positive_divisors=[]))


def _lift_fixture(parent,child,host,kept,spectators,affines):
    """One physical edge, with every original component copy counted."""
    finite,ideal,sf,si = mixed._populations(parent)
    values = dict.fromkeys(child["variables"],F(0))
    values[MASS] = F(1)
    # Each side supplies half its triangle to the face count. Split the
    # R incident flags evenly between one- and two-ideal face modes.
    values["triangles_with_1_ideals"],values["triangles_with_2_ideals"] = F(R,4),F(R,4)
    def take(key,affine,signature):
        table = _profiles(key,affine)
        index = next(i for i,(sig,_) in enumerate(table) if sig==tuple(sorted(signature)))
        values[_name(affine,key,index)] += 1
    take(host,False,kept)
    r = host[1]
    q = N-r
    values[finite[host]] += F(N**3)/sf
    for t in spectators:
        values[finite[t]] += F(N**3)/sf
        values[_spectator(t)] += 1
        values[_finite_arc(q,t[1])] += 1
        q -= t[1]
    if q!=0:
        raise ValueError("Bad finite fixture rank")
    V = prod(s+1 for (_,s),sig in affines)
    start = 0
    for t,sig in affines:
        s = t[1]
        take(t,True,sig)
        values[ideal[t]] += F(V*N)/si
        code = min(start,R-s-start)
        values[_ideal_arc(start,s)] += 1
        values[f"fixture_rank_arc_{code}_{s}"] += F(V*N)/si
        start += s
    if start!=R:
        raise ValueError("Bad ideal fixture rank")
    return values


def local_checks():
    parent = _fixture()
    child,details = extend(parent)
    A1,A2,B2,A52,A54 = ("A",1),("A",2),("B",2),("A",52),("A",54)
    d12,d16 = ("D",12),("D",16)
    cases = [
        (("A",57),(("A",56),),[],[(("A",56),(("A",56),))]),
        (A1,(),[d12,d12,d16,d16],[(t,(t,)) for t in (d12,d12,d16,d16)]),
        (("A",5),(A2,A2),[A52],[(t,(t,)) for t in (A2,A2,A52)]),
        (A1,(),[("I",2),A54],[(("G",2),(("I",2),)),(A54,(A54,))]),
    ]
    for args in cases:
        point = _lift_fixture(parent,child,*args)
        conic.check_point(child,point)
    # Read back the unscaled full endpoint supplies, including the
    # V/(s+1) unit for EVERY ideal node group, independent of row scaling.
    by_name = {block["name"]:block["entries"][0][0] for block in child["blocks"]}
    finite,ideal,sf,si = mixed._populations(parent)
    groups = 0
    for affine,slots in ((False,finite),(True,ideal)):
        for key,slot in slots.items():
            r = key[1]
            unit = si/F(N*(r+1)) if affine else sf/F(N**3)
            for i,(_,multiplicity) in enumerate(_profiles(key,affine)):
                role = _name(affine,key,i)
                row = by_name[role+"_supply"]
                if row[slot]/(-row[role])!=unit*multiplicity:
                    raise ValueError("An original-unit node supply differs")
                groups += 1
            if not affine and r<N:
                v = _spectator(key)
                row = by_name[v+"_supply"]
                if row[slot]/(-row[v])!=(N-r)*unit:
                    raise ValueError("Incorrect finite spectator reuse")
    # Same total rank, path and endpoint supplies; only the proposed
    # A2 versus B2 edge-type equality can detect this corrupted pairing.
    corrupt = _lift_fixture(parent,child,A1,(),[B2,A54],[(A2,(A2,)),(A54,(A54,))])
    labels = child["metadata"]["equality_labels"]
    broken = {label for label,row in zip(labels,child["equations"],strict=True) if conic.value(row,corrupt)}
    if broken!={"mixed_edge_type_A2","mixed_edge_type_B2"}:
        raise ValueError("The labeled near-miss did not isolate the expected rows")
    if any(conic.value(block["entries"][0][0],corrupt)<0 for block in child["blocks"]):
        raise ValueError("Unrelated inequalities failed on the equal-rank control")
    if (child["variables"][:len(parent["variables"])]!=parent["variables"]
            or child["blocks"][:len(parent["blocks"])]!=parent["blocks"]
            or child["equations"][:len(parent["equations"])]!=parent["equations"]):
        raise ValueError("A frozen parent coordinate or row changed")
    return dict(status="MIXED_EDGE_FOREST_TRANSPORT_LOCAL_LIFT_CHECKED",
        matching_complete_edges=len(cases),corrupt_rank_preserving_labels=sorted(broken),
        multiple_identical_components_checked=True,nonsimple_cusp_and_grouped_I2_checked=True,
        full_original_unit_node_groups_checked=groups,finite_and_ideal_rank_arcs=(
            details["finite_rank_arcs"],details["ideal_rank_arc_orbits"]))
