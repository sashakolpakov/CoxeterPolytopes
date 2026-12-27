"""Check a D9 silver wall list using exact homogeneous rays in dimension ten."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock

sys.path.insert(0, str(ROOT / "src"))
from coxeter_polytopes.exact.silver import SQRT2, Silver


ALPHA = 5 + 4 * SQRT2
ZERO, ONE = Silver(0), Silver(1)


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True) if a and b), ZERO)


def square(ray):
    return dot(ray[1:], ray[1:]) - ALPHA * ray[0]**2


def slack(wall, ray):
    # Input is an outward wall (time, spatial). A ray represents (tau, -h).
    return ALPHA * wall[0] * ray[0] + dot(wall[1:], ray[1:])


def encode(ray):
    return [x.to_json() for x in ray]


def rank(rows):
    basis = {}
    for row in rows:
        current = list(row)
        for pivot in sorted(basis):
            if current[pivot]:
                scale = current[pivot]
                current = [a-scale*b for a, b in zip(current, basis[pivot], strict=True)]
        pivot = next((i for i, x in enumerate(current) if x), None)
        if pivot is not None:
            basis[pivot] = [x/current[pivot] for x in current]
    return len(basis)


def d9_basis(walls):
    wanted = []
    for i in range(8):
        row = [0]*9
        row[i], row[i+1] = 1, -1
        wanted.append(tuple(row))
    wanted.append((0,)*7+(1, 1))
    indices = {}
    for i, w in enumerate(walls):
        if w[0]:
            if w[0] < 0:
                raise ValueError("Every added wall must contain the D9 vertex in its open halfspace")
            continue
        lead = next((x for x in w[1:] if x), ZERO)
        if lead <= 0:
            raise ValueError("Incorrect D9 normal orientation")
        normalized = tuple(x/lead for x in w[1:])
        if normalized not in wanted or normalized in indices:
            raise ValueError("Expected exactly the nine through-vertex D9 simple walls")
        indices[normalized] = i
    if len(indices) != 9:
        raise ValueError("Incomplete D9 simple system")
    return [indices[r] for r in wanted]


def strict_interior(walls):
    h = tuple(map(Silver, range(9, 0, -1)))
    while True:
        ray = (ONE, *h)
        if square(ray) < 0 and all(slack(w, ray) > 0 for w in walls):
            return ray
        h = tuple(x/2 for x in h)


def escape(walls, ray, interior):
    assert ray[0] >= 0 and all(slack(w, ray) >= 0 for w in walls)
    norm = square(ray)
    assert norm >= 0
    record = dict(homogeneous_ray=encode(ray), ray_square=norm.to_json())
    if not norm:
        assert ray[0] > 0
        return dict(record, status="EXACT_FEASIBLE_IDEAL_RAY")
    eps = ONE
    while True:
        z = tuple(a + eps*b for a, b in zip(ray, interior, strict=True))
        if square(z) > 0:
            assert z[0] > 0 and all(slack(w, z) > 0 for w in walls)
            return dict(record, status="EXACT_STRICT_SPACELIKE_ESCAPE",
                        strict_homogeneous_ray=encode(z), strict_square=square(z).to_json())
        eps /= 2


def axis_endpoints(walls, basis, directions):
    """Certify the first stopping wall and its position relative to the light cone."""
    endpoints = []
    escape_ray = None
    for direction in directions:
        slopes = [dot(w[1:], direction) for w in walls]
        release, = (i for i in basis if slopes[i] > 0)
        caps = [ALPHA*w[0]/(-d) for w, d in zip(walls, slopes, strict=True) if d < 0]
        k = min(caps) if caps else None
        endpoint = ((ONE, *(k*x for x in direction)) if k is not None else (ZERO, *direction))
        slacks = [slack(w, endpoint) for w in walls]
        assert all(s >= 0 for s in slacks)
        active = [i for i, s in enumerate(slacks) if not s]
        norm = square(endpoint)
        position = ("uncapped" if k is None else
                    "inside" if norm < 0 else "on" if not norm else "beyond")
        finite = norm < 0
        # A cap beyond the light cone and an uncapped ray have an ideal end
        # before any positive-time wall. Its coordinates can require a square
        # root outside the silver field. The radicand represents them exactly.
        if finite or not norm:
            geometric_endpoint = dict(homogeneous_ray=encode(endpoint), active_walls=active,
                                      square=norm.to_json())
        else:
            geometric_endpoint = dict(time=1, klein_direction=encode(direction),
                                      positive_parameter_squared=(ALPHA/dot(direction, direction)).to_json(),
                                      active_walls=[i for i in basis if not slopes[i]],
                                      square=ZERO.to_json())
        endpoints.append(dict(released_wall=release, direction=encode(direction),
                              finite_hyperbolic_endpoint=finite, cap_position=position,
                              klein_cap_parameter=k.to_json() if k is not None else None,
                              projective_endpoint=encode(endpoint), projective_square=norm.to_json(),
                              projective_active_walls=active, geometric_endpoint=geometric_endpoint))
        if norm >= 0 and (escape_ray is None or (norm > 0 and square(escape_ray) == 0)):
            escape_ray = endpoint
    assert len({row["released_wall"] for row in endpoints}) == 9
    return dict(axis_endpoints=endpoints, finite_axis_count=sum(
        row["finite_hyperbolic_endpoint"] for row in endpoints)), escape_ray


def cut(vertices, wall, facet, budget):
    """Edges are exactly the pairs alone on their smallest common face."""
    points = list(vertices)
    values = [slack(wall, p) for p in points]
    pos = [i for i, s in enumerate(values) if s > 0]
    neg = [i for i, s in enumerate(values) if s < 0]
    kept = {p: (vertices[p] if s else vertices[p] | 1 << facet)
            for p, s in zip(points, values, strict=True) if s >= 0}
    checks = len(pos)*len(neg)
    if checks > budget:
        return None, checks
    # For each old supporting hyperplane record the set of all its vertices.
    masks = list(vertices.values())
    all_vertices = (1 << len(points))-1
    members = [sum(1 << i for i, mask in enumerate(masks) if mask & (1 << k))
               for k in range(max(masks).bit_length())]
    for i in pos:
        for j in neg:
            face = masks[i] & masks[j]
            if face.bit_count() < 8:
                continue
            common = all_vertices
            pending = face
            while pending:
                bit = pending & -pending
                common &= members[bit.bit_length()-1]
                pending ^= bit
            if common != (1 << i) | (1 << j):
                continue
            t = values[i]/(values[i]-values[j])
            x = tuple(a+t*(b-a) for a, b in zip(points[i], points[j], strict=True))
            assert x[0]+x[1] == 1 and slack(wall, x) == 0
            kept[x] = face | (1 << facet)
    return kept, checks


def check_walls(walls, *, complete=False, pair_budget=2000000):
    """Accept outward wall vectors (time, spatial) in diag(-ALPHA,1,...,1)."""
    if not walls or any(len(w) != 10 for w in walls):
        raise ValueError("Expected a nonempty list of ten-coordinate outward normals")
    walls = [tuple(Silver.from_json(v) if isinstance(v, dict) else Silver.coerce(v) for v in w)
             for w in walls]
    basis = d9_basis(walls)
    norms = [square(w) for w in walls]
    assert all(q > 0 for q in norms)
    interior = strict_interior(walls)
    directions = [(ONE,)*k+(ZERO,)*(9-k) for k in range(1, 8)]
    directions += [(ONE,)*8+(Silver(s),) for s in (-1, 1)]
    origin = (ONE,) + (ZERO,)*9
    axes, axis_escape = axis_endpoints(walls, basis, directions)
    if not complete and axis_escape is not None:
        return dict(escape(walls, axis_escape, interior), method="D9_axis", **axes,
                    chamber_compact=False, walls=len(walls), strict_interior=encode(interior))

    # In the nonnegative-time D9 cone the section tau+h_1=1 is a bounded
    # simplex. Its vertices consist of the origin in Klein space and the
    # nine spatial rays. The extra time-zero face is indexed after all walls.
    points = [origin] + [(ZERO, *d) for d in directions]
    vertices = {p: sum(1 << i for i in basis if not slack(walls[i], p)) |
                (0 if p[0] else 1 << len(walls)) for p in points}
    active_walls = set(basis)
    checked = 0
    for i, wall in enumerate(walls):
        if i in active_walls:
            continue
        vertices, work = cut(vertices, wall, i, pair_budget-checked)
        if vertices is None:
            result = dict(**axes, enumeration_status="PAIR_LIMIT", next_wall=i,
                          completed_crossing_pairs=checked, needed_next_pairs=work)
            if axis_escape is not None:
                return dict(result, **escape(walls, axis_escape, interior), chamber_compact=False,
                            strict_interior=encode(interior))
            return dict(result, status="PAIR_LIMIT_INCONCLUSIVE", chamber_compact=None)
        checked += work
        active_walls.add(i)
    assert vertices
    rays = []
    worst = max(vertices, key=square)
    for p, mask in vertices.items():
        values = [slack(w, p) for w in walls]
        assert p[0] >= 0 and all(s >= 0 for s in values)
        expected = sum(1 << i for i, s in enumerate(values) if not s)
        assert mask == expected | (0 if p[0] else 1 << len(walls))
        rays.append(dict(homogeneous=encode(p), square=square(p).to_json(), incidence=hex(mask)))
    summary = dict(method="homogeneous_double_description", walls=len(walls), rays=rays, **axes,
                   ray_signs=dict(Counter(square(p).sign() for p in vertices)),
                   strict_interior=encode(interior), crossing_pairs=checked)
    if square(worst) >= 0:
        return dict(summary, **escape(walls, worst, interior), chamber_compact=False)
    assert all(p[0] > 0 for p in vertices)
    facets = [i for i in range(len(walls)) if rank(p for p, mask in vertices.items() if mask & 1 << i) == 9]
    spectrum = {Silver(0): 2, Silver(1): 3, Silver(2): 4, Silver(3): 6, 2+SQRT2: 8}
    failures = []
    for i, j in combinations(facets, 2):
        g = dot(walls[i][1:], walls[j][1:]) - ALPHA*walls[i][0]*walls[j][0]
        cost = 4*g*g/(norms[i]*norms[j])
        if g > 0 or (cost <= 4 and cost not in spectrum):
            failures.append([i, j, g.to_json(), cost.to_json()])
    status = ("EXACT_COMPACT_COXETER_CHAMBER" if not failures else "EXACT_COMPACT_HALFSPACE_INTERSECTION")
    return dict(summary, status=status, chamber_compact=True, actual_facets=facets,
                unverified_coxeter_pairs=failures, maximum_square=square(worst).to_json())


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the scientific watchdog with assertions")
    inherited_lock()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--complete", action="store_true")
    parser.add_argument("--pair-budget", type=int, default=2000000)
    args = parser.parse_args()
    source = (ROOT / args.input).resolve()
    output = (ROOT / args.output).resolve()
    if not output.is_relative_to(ROOT/"results") or output.exists() or args.pair_budget < 0:
        raise ValueError("Use a fresh result and nonnegative pair budget")
    data = source.read_bytes()
    obj = json.loads(data)
    walls = obj["best"]["normals"] if isinstance(obj, dict) and "best" in obj else obj
    if isinstance(walls, dict):
        walls = walls["normals"]
    report = check_walls(walls, complete=args.complete, pair_budget=args.pair_budget)
    report["source_sha256"] = sha256(data).hexdigest()
    report["checker_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
    with output.open("x") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")
    print(report["status"], "compact", report["chamber_compact"], flush=True)


if __name__ == "__main__":
    main()
