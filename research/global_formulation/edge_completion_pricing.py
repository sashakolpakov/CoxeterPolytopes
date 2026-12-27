"""A support-priced mixed-edge inequality from exact typed diagram matching.

Choose ANY finite spectator alphabet F and affine alphabet I. Mark a node in
the native finite component of one mixed edge and write D for the multiset
left by deleting it. The remaining finite components are unchanged. A cusp
edge deletes one node in EACH affine factor. Thus its spherical pieces must
be partitionable into exactly D and spectators from F, with factor ranks
summing to n-1. Conversely these conditions construct matching multisets at
the classified type/rank resolution (the I2 bin pools bond labels >=5).
This tests equality of the two edge forests at that resolution, without
asserting that an arbitrary pair of matching stars is geometrically realized.

At a mixed edge either its mark passes this test, or it has an outside
spectator, or it has an outside cusp factor. The indicator of each edge is
at most the sum of these three counts, also when more than one pays. At
one finite component of rank r, each passing native mark has one edge, and
the same component is a spectator on n-r edges. An outside affine factor
occurrence pays on all V edges at its cusp. In units per two-face, raw finite
occurrences have scale sf/n^3 and raw V-weighted ideal occurrences si/n.
There are two mixed sides per triangle having one or two ideal vertices and
at most n-1 incident two-faces per edge. If mixed transport coordinates
exist, also use the counts of the specific paying roles ON the mixed edges.

Pricing chooses the two alphabets from one exact parent point, retaining
positive coefficients for the complete complements as the incidence bound
requires. The proof works for empty, full, or intermediate alphabets.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from pathlib import Path

from . import conic, cusp_height_pricing, mixed_edge_forest_transport as transport
from . import shared_mixed_edges as mixed
from .moments import Program


N, R = transport.N, transport.R
BANK = "edge_completion_pricing"
ROOT = Path(__file__).resolve().parents[2]
SOURCES = tuple(sorted(set((*transport.SOURCES, *cusp_height_pricing.SOURCES,
    "research/global_formulation/edge_completion_pricing.py",
    "research/global_formulation/mixed_edge_forest_transport.py",
    "research/global_formulation/shared_mixed_edges.py"))))


def _bindings():
    return {name: sha256((ROOT/name).read_bytes()).hexdigest() for name in SOURCES}


def _digest(obj):
    return conic.digest_bytes(conic.canonical(obj))


@cache
def _profiles(key, affine):
    return tuple(transport._profiles(key, affine))


@cache
def _splits(signature):
    """All distinct ordered two-bin splits of the occurrences, including repeats."""
    splits = {((), ())}
    for item in signature:
        splits = {(left+(item,), right) for left,right in splits} | {
            (left, right+(item,)) for left,right in splits}
    return tuple(sorted(splits))


def _grammar(finite, ideal):
    ranks = defaultdict(set)
    for key in ideal:
        for signature,_ in _profiles(key, True):
            for consumed,spectators in _splits(signature):
                if len(consumed) <= 3 and all(t in finite for t in spectators):
                    ranks[consumed].add(key[1])
    return ranks


def _replay_grammar(finite, ideal):
    ranks = defaultdict(set)
    for key in ideal:
        for signature,_ in _profiles(key, True):
            mandatory = tuple(t for t in signature if t not in finite)
            optional = tuple(t for t in signature if t in finite)
            for choices in range(1 << len(optional)):
                chosen = mandatory+tuple(t for j,t in enumerate(optional) if choices & (1 << j))
                if len(chosen) <= 3:
                    ranks[tuple(sorted(chosen))].add(key[1])
    return ranks


def _states(targets):
    return sorted({()} | {part for target in targets for part,_ in _splits(target)},
                  key=lambda s: (len(s),s))


def _masks(grammar, states, rank):
    """Bit q is true precisely when q remaining affine rank can fill the target."""
    limit = (1 << (rank+1))-1
    # Factors consuming zero target pieces commute to the end of any path.
    filler = 1
    for q in range(rank):
        if filler & (1 << q):
            for step in grammar.get((), ()):
                if q+step <= rank:
                    filler |= 1 << (q+step)
    masks = {(): filler}
    for target in states:
        if not target:
            continue
        bits = 0
        for consumed,left in _splits(target):
            if consumed:
                for step in grammar.get(consumed, ()):
                    bits |= masks[left] << step
        masks[target] = bits & limit
    return masks


def _replay(masks, grammar, rank):
    """The original Bellman equation, including steps that consume no target.

    Every step has positive rank. The boundary at q=0 determines the unique
    answer for successively larger q, so equality checks rejected states too.
    """
    limit = (1 << (rank+1))-1
    for target,bits in masks.items():
        rhs = int(not target)
        for consumed,left in _splits(target):
            for step in grammar.get(consumed, ()):
                rhs |= masks[left] << step
        if (rhs & limit) != bits:
            raise ValueError("A complete typed edge Bellman identity failed")


def _observations(parent, point):
    finite,ideal,sf,si = mixed._populations(parent)
    if any(point[slot] < 0 for slot in (*finite.values(),*ideal.values())):
        raise ValueError("Negative finite or ideal component count")
    return finite,ideal,sf,si, {t for t,slot in finite.items() if point[slot]}, {
        t for t,slot in ideal.items() if point[slot]}


def _build(parent, point, *, replay):
    finite,ideal,sf,si,allowed_f,allowed_i = _observations(parent, point)
    profiles = {key: _profiles(key,False) for key in finite}
    targets = {signature for table in profiles.values() for signature,_ in table}
    if any(len(sig)>3 for sig in targets):
        raise ValueError("The native finite component has degree exceeding three")
    states = _states(targets)
    grammar = _grammar(allowed_f,allowed_i)
    masks = _masks(grammar,states,R)
    if replay:
        alternate = _replay_grammar(allowed_f,allowed_i)
        if grammar != alternate:
            raise ValueError("Optional spectator assignments differ in the rank grammar")
        _replay(masks,alternate,R)

    with_transport = transport.BANK in parent["metadata"].get("moment_coordinates",{})
    bound = ({transport.MASS: F(-1)} if with_transport else {
        "triangles_with_1_ideals": F(-2,R), "triangles_with_2_ideals": F(-2,R)})
    supply = dict(bound)
    roles = {transport.MASS: F(-1)}
    marks = []
    for key,table in sorted(profiles.items()):
        accepted = 0
        for index,(sig,number) in enumerate(table):
            if masks[sig] & (1 << R):
                accepted += number
                if with_transport:
                    roles[transport._name(False,key,index)] = F(1)
        marks.append([*key,accepted])
        outside = N-key[1] if key not in allowed_f else 0
        if accepted+outside:
            supply[finite[key]] = sf*(accepted+outside)/N**3
        if outside and with_transport:
            roles[transport._spectator(key)] = F(1)
    for key,slot in ideal.items():
        if key not in allowed_i:
            supply[slot] = si/N
            if with_transport:
                for index in range(len(_profiles(key,True))):
                    roles[transport._name(True,key,index)] = F(1)
    rows = {"population":supply}
    if with_transport:
        rows["mixed_roles"] = roles
    if any(set(row)-set(parent["variables"]) for row in rows.values()):
        raise ValueError("Unregistered mixed-edge population or transport coordinate")
    proof = dict(finite_spectator_support=sorted(allowed_f), affine_support=sorted(allowed_i),
        passing_native_marks=marks, stop_rank=R, submultiset_states=len(masks),
        counted_rank_states=(R+1)*len(masks),
        rank_bitsets_sha256=_digest([(s,masks[s]) for s in sorted(masks)]),
        original_unit_rows=rows, original_unit_slacks={
            name:conic.value(row,point) for name,row in rows.items()})
    return rows,proof


def verify_pricing(parent, point, details):
    point = cusp_height_pricing._checked_point(parent,point)
    if (_digest(parent)!=details["parent_sha256"] or _digest(point)!=details["source_point_sha256"]
            or _bindings()!=details["source_bindings"]):
        raise ValueError("The source parent, point or checked pricing module changed")
    _,proof = _build(parent,point,replay=True)
    if _digest(proof)!=_digest(details["pricing_proof"]):
        raise ValueError("The exact edge completion proof or rows failed replay")
    return dict(status="COMPLETE_EDGE_COMPLETION_PRICING_REPLAYED",
        rank_states_checked=proof["counted_rank_states"],
        all_original_rows_and_slacks_replayed=True,
        original_unit_slacks=proof["original_unit_slacks"])


def extend(parent, point):
    point = cusp_height_pricing._checked_point(parent,point)
    rows,proof = _build(parent,point,replay=False)
    previous = parent["metadata"].get(BANK,[])
    p = Program()
    labels = []
    for key,row in rows.items():
        label = f"edge_completion_{len(previous)}_{key}"
        labels.append(label)
        p.ge(label,row)
    details = dict(status="EXACT_EDGE_COMPLETION_SUPPORT_ROWS_REGISTERED",
        parent_sha256=_digest(parent),source_point_sha256=_digest(point),
        source_bindings=_bindings(),pricing_proof=proof,added_scalar_rows=len(labels),
        added_row_labels=labels,added_coordinates=0,uniform_lift=__doc__,
        source_point_separated=any(value<0 for value in proof["original_unit_slacks"].values()),
        accepted_bounds_changed=False)
    details["exact_pricing_check"] = verify_pricing(parent,point,details)
    updated = dict(parent["metadata"],**{BANK:[*previous,details]})
    child = conic.model(parent["variables"],[*parent["blocks"],*p.blocks],parent["equations"],updated)
    return child,details


def local_checks():
    a1,a56,d4,d12,d16 = ("A",1),("A",56),("D",4),("D",12),("D",16)
    finite,ideal = set(mixed._types(False)),set(mixed._types(True))
    tests = (
        (set(),set(),0,(),True), (finite,set(),R,(),False),
        (set(),{a56},R,(a56,),True), (set(),{a56},R,(),False),
        ({a56},{a56},R,(),True), ({a56},{a56},R,(a56,),True),
        (set(),{a1},3,(a1,)*3,True), (set(),{a1},3,(a1,)*2,False),
        ({a1},{a1},3,(a1,)*2,True),
        ({a1},{d4},4,(a1,)*3,True), (set(),{d4},4,(a1,)*3,False),
        ({d12,d16},{d12,d16},R,(),True),
        (finite,ideal,R,(),True), (finite,ideal,R,(("H",3),),False))
    for f,i,r,target,expected in tests:
        grammar = _grammar(f,i)
        if grammar != _replay_grammar(f,i):
            raise ValueError("A complete role grammar differs on the local fixture")
        masks = _masks(grammar,_states([target]),r)
        _replay(masks,grammar,r)
        if bool(masks[target] & (1 << r))!=expected:
            raise ValueError(f"Unexpected typed mixed-edge completion for {r}, {target}")
    return dict(status="TYPED_EDGE_COMPLETION_LOCAL_FIXTURES_PASSED",cases=len(tests),
        outside_types_always_pay=True,empty_and_full_alphabets_checked=True,
        repeated_components_optional_spectators_and_degree_four_affine_deletion_checked=True,
        compatible_four_fork_control=True,accepted_bounds_changed=False)
