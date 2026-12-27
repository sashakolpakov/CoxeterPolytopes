"""Rank obstructions on the full signed wall graph of a cubical d-face.

The 2d projected spacelike facet normals belong to a Lorentz space of
dimension d+1 in every ambient dimension n>=d. Their Gram matrix has
nullity at least d-1. Its off-diagonal support consists of the d dotted
opposite pairs and the actual acute crossings between distinct axes.

Color a set B black. When black u has exactly one white neighbor w, the
u-th Gram row forces x_w=0 for every kernel vector x vanishing on the
black set. Thus an initial set that forces all walls bounds nullity by
|B|. A forcing set of size <=d-2 contradicts the rank condition,
uniformly and without making any assumption on bond magnitudes or on
finite versus ideal vertices. These are the usual zero-forcing equations.

A certificate only fixes edges u-w and forbids u-z for the other white
z at each step. If P and A are the resulting required and absent *cross*
bonds, every actual cube must satisfy
     (|P|-1) mass - sum_{e in P} mass_with_e + sum_{e in A} mass_with_e >= 0
on populations with the same jointly marked signed walls. The dotted
opposite pairs always exist and require no marginal. Extra edges outside
these two lists do not destroy the certificate.
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
import json
from pathlib import Path

from . import cubical_six_witness as six


ROOT = Path(__file__).resolve().parents[2]
WITNESSES = "results/global_cubical_six_witness_result_20261203.json"
SOURCES = tuple(sorted({*six.SOURCES, WITNESSES,
                        "research/global_formulation/tail_cubical_rank_forcing.py"}))


def _positions(mask):
    while mask:
        first = mask & -mask
        yield first.bit_length()-1
        mask ^= first


def signed_graph(d, crossings):
    """Each axis pair has a 4-bit mask indexed by 2*sign_i + sign_j."""
    pairs = tuple(combinations(range(d), 2))
    if len(crossings) != len(pairs) or any(not 0 <= m < 16 for m in crossings):
        raise ValueError("Invalid list of signed wall crossings")
    rows = [1 << (v ^ 1) for v in range(2*d)]
    for (i, j), mask in zip(pairs, crossings, strict=True):
        for s in _positions(mask):
            a, b = 2*i+s//2, 2*j+s%2
            rows[a] |= 1 << b
            rows[b] |= 1 << a
    return tuple(rows)


def _close(rows, black, steps=None):
    white = ((1 << len(rows))-1) ^ black
    while white:
        before = white
        for u in _positions(black):
            remaining = rows[u] & white
            if remaining and remaining & (remaining-1) == 0:
                white ^= remaining
                black |= remaining
                if steps is not None:
                    steps.append((u, remaining.bit_length()-1))
        if white == before:
            return False
    return True


@cache
def _starts(d):
    return tuple(sum(1 << v for v in vs) for vs in combinations(range(2*d), d-2))


def forcing_proof(d, crossings):
    """A size d-2 set suffices; any smaller forcing set can be padded to it."""
    rows = signed_graph(d, crossings)
    for initial in _starts(d):
        if _close(rows, initial):
            steps = []
            if not _close(rows, initial, steps):
                raise ValueError("The deterministic forcing order failed replay")
            return dict(initial=list(_positions(initial)), steps=steps)
    return None


def _pair(u, v):
    return (u, v) if u < v else (v, u)


def forcing_row(d, proof):
    """Replay an abstract forcing sequence and extract its Boolean pattern cut."""
    black = set(proof["initial"])
    if len(black) != len(proof["initial"]) or len(black) > d-2:
        raise ValueError("Too many or repeated initially black walls")
    vertices = set(range(2*d))
    if not black <= vertices:
        raise ValueError("Invalid signed wall")
    required = set()
    absent = set()
    for u, w in proof["steps"]:
        if u not in black or w not in vertices-black:
            raise ValueError("A force must run from black to white")
        if u ^ 1 != w:
            required.add(_pair(u, w))
        for z in vertices-black-{w}:
            if z == u ^ 1:
                raise ValueError("A forcing pattern forbids a dotted opposite pair")
            absent.add(_pair(u, z))
        black.add(w)
    if black != vertices or required & absent:
        raise ValueError("Incomplete or inconsistent forcing pattern")
    return dict(flag_mass=len(required)-1, required_crossings=sorted(required),
                absent_crossings=sorted(absent), required_coefficient=-1, absent_coefficient=1)


def _verify_proof(d, masks, proof):
    rows = signed_graph(d, masks)
    cut = forcing_row(d, proof)
    if any(not rows[u] & (1 << v) for u, v in cut["required_crossings"]):
        raise ValueError("A required crossing in the rank certificate is absent")
    if any(rows[u] & (1 << v) for u, v in cut["absent_crossings"]):
        raise ValueError("A forbidden crossing in the rank certificate is present")
    return cut


def _local_type(masks):
    compact = True
    for word in six._words(masks):
        finite, ideal = six._local(word)
        if not (finite or ideal):
            return None
        compact &= finite
    return "all_finite_possible" if compact else "ideal_vertex_required"


@cache
def _renamings():
    result = []
    for p in permutations(range(6)):
        shift = tuple(sum(1 << p[j] for j in _positions(mask)) for mask in range(64))
        result.append((p, shift))
    return result


def _seed_orbits():
    seeds = set(six._bases())
    if len(seeds) != 10452:
        raise ValueError("The signed cycle census changed")
    while seeds:
        seed = min(seeds)
        orbit = set()
        for perm, shift in _renamings():
            renamed = [0]*6
            for i in range(6):
                renamed[perm[i]] = shift[seed[i]]
            if renamed[0] == 6:
                orbit.add(tuple(renamed))
        if not orbit <= seeds:
            raise ValueError("The normalized axis permutations disagree with the surviving seeds")
        seeds.difference_update(orbit)
        yield seed, len(orbit)


def completions(parts):
    """Enumerate all supergraphs of this seed obeying the signed 3-partner cap.

    The seed assigns three partners to sign 0, two to sign 1 at each axis.
    Sign 0 is saturated. Sign 1 can additionally serve at most one of
    the original three partners of sign 0. Having chosen this extra
    partner (or none) at each axis, every permitted crossing is fixed
    except on mutually augmented pairs. There exactly five edge sets
    cover both new sign/partner incidences. Each resulting graph has a
    unique extra-partner choice relative to this seed.
    """
    original = six._original(parts)
    options = [[None, *(j for j in range(6) if j != i and not parts[i] & (1 << j))]
               for i in range(6)]
    if any(len(row) != 4 for row in options):
        raise ValueError("Expected two small-side and three large-side partners per axis")
    for augment in product(*options):
        masks = [1 << s for s in original]
        mutual = []
        for k, (i,j) in enumerate(six.PAIRS):
            a, b = augment[i] == j, augment[j] == i
            old = original[k]
            if a and b:
                if old:
                    raise ValueError("Mutual augmentation requires original crossing 00")
                mutual.append(k)
            elif a:
                masks[k] |= 1 << (old | 2)
            elif b:
                masks[k] |= 1 << (old | 1)
        # Old 00 always present: {01,10}, {11}, {01,11}, {10,11}, {01,10,11}.
        for extra in product((7, 9, 11, 13, 15), repeat=len(mutual)):
            for k, m in zip(mutual, extra, strict=True):
                masks[k] = m
            yield tuple(masks)


def _screen(counts, examples, parts, masks, weight=1):
    counts["tested"] += weight
    local = _local_type(masks)
    if local is None:
        counts["vertex_shape_rejected"] += weight
        return
    proof = forcing_proof(6, masks)
    status = "rank_rejected" if proof else "survives_rank_test"
    label = local + "_" + status
    counts[label] += weight
    if label not in examples:
        record = dict(parts=parts, crossings=masks, vertex_status=local, forcing=proof)
        if proof:
            record["cut"] = _verify_proof(6, masks, proof)
        examples[label] = record


def _source_witness(record):
    parts = tuple(record["small_side_axis_masks"])
    masks = [0]*15
    for i, a, j, b in record["acute_crossings"]:
        k = six.PAIRS.index((i, j))
        masks[k] |= 1 << (2*a+b)
    if tuple(masks) != tuple(1 << s for s in six._original(parts)):
        raise ValueError("Retained six-dimensional source ceased to be a one-crossing seed")
    return parts, tuple(masks)


def completion_batch(start, stop):
    """Optional exact tranche of six-axis seed orbits, with bounded index range."""
    orbits = list(_seed_orbits())
    if not 0 <= start < stop <= len(orbits):
        raise ValueError("Invalid complete source orbit range")
    counts, examples = Counter(), {}
    for parts, weight in orbits[start:stop]:
        for masks in completions(parts):
            _screen(counts, examples, parts, masks, weight)
    return dict(orbit_range=[start, stop], all_orbits=len(orbits), counts=dict(counts),
                weighting="counts labelled seed/completion pairs; completions can occur for multiple seeds",
                examples=examples)


def local_checks():
    prior = json.loads((ROOT/WITNESSES).read_text())["checks"]
    reports = {}
    for name in ("all_vertex_witness", "compact_witness"):
        parts, base = _source_witness(prior[name])
        local = _local_type(base)
        if local is None or (local == "all_finite_possible") != (prior[name]["finite_count"] == 64):
            raise ValueError("The retained local witness failed its vertex replay")
        proof = forcing_proof(6, base)
        counts, examples = Counter(), {}
        for masks in completions(parts):
            _screen(counts, examples, parts, masks)
        reports[name] = dict(vertex_status=local, forcing=proof, base_rank_rejected=bool(proof),
                             cut=_verify_proof(6, base, proof) if proof else None,
                             completion_counts=dict(counts), examples=examples)
    counts, examples = Counter(), {}
    num_orbits = 0
    for parts, weight in _seed_orbits():
        num_orbits += 1
        _screen(counts, examples, parts, tuple(1 << s for s in six._original(parts)), weight)
    if counts["tested"] != 10452:
        raise ValueError("Six-axis one-crossing census incomplete")
    # A path forces from one endpoint; closing it into a cycle prevents this.
    if not _close((2, 5, 10, 4), 1) or _close((10, 5, 10, 5), 1):
        raise ValueError("Zero-forcing propagation failed a path/cycle fixture")
    return dict(native_kernel_dimension_required=5, excluded_when_forcing_set_size_at_most=4,
                source_witnesses=reports, base_orbits=num_orbits, all_one_crossing_seeds=dict(counts),
                one_crossing_examples=examples, all_six_axis_completions_examined=False,
                dimension_six_exclusion_claimed=False)
