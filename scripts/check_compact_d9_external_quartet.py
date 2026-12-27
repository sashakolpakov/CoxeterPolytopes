"""Exact box packing for four orthogonal external facets at equal D9 endpoint height."""

from argparse import ArgumentParser
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json
import os


def twice_inverse(rank):
    def entry(i, j):
        if i >= rank - 2:
            return rank if i == j else rank - 2
        return 2 * (i + 1) if j >= rank - 2 else 4 * (i + 1)
    return [[entry(min(i, j), max(i, j)) for j in range(rank)] for i in range(rank)]


def form(v, matrix):
    return sum(x * y * matrix[i][j] for i, x in enumerate(v) if x
               for j, y in enumerate(v) if y)


def spatial_bounds(lo, hi):
    # sqrt(2) times the nine orthonormal D9 Weyl coordinates.
    def coordinates(v):
        return tuple(2 * sum(v[i:7]) + v[7] + v[8] for i in range(8))
    return coordinates(lo) + (lo[8] - hi[7],), coordinates(hi) + (hi[8] - lo[7],)


def contact_bins(maximum, grid):
    # Outward bounds follow from cos(pi/4)>0.70, cos(pi/5) in (0.80,0.82)
    # and cos(pi/6)>0.86. We include every number >=0.86 at the upper end.
    base = {(0, 0), (grid // 2, grid // 2)}
    for lower, upper in ((70, 71), (80, 82), (86, None)):
        low_index = lower * grid // 100
        high_index = maximum if upper is None else min(maximum, (upper * grid + 99) // 100)
        base.update((i, i + 1) for i in range(low_index, high_index + 1))
    return sorted(pair for pair in base if pair[0] <= maximum)


def catalogue(grid, lower, upper, dotted, whole_link):
    matrix = twice_inverse(9)
    retained = twice_inverse(8)
    scale = 2 * grid * grid
    min_norm = (1 + lower**2) * scale
    max_norm = (1 + upper**2) * scale
    out = []
    possible = [contact_bins(isqrt(int(max_norm / matrix[i][i])), grid) for i in range(9)]
    def extend(lo, hi, energy):
        i = len(lo)
        if i == 9:
            if dotted and max(hi) < grid:
                return
            top = form(hi, matrix)
            if top < min_norm:
                return
            # A wall hitting the D8 link has retained energy >= phi^2 > 2.61.
            if not whole_link and any(hi[1:]) and 100 * form(hi[1:], retained) < 261 * scale:
                return
            if not whole_link and not any(hi[1:]) and (7 * lo[0] > 8 * grid or hi[0] < grid):
                return
            a, b = spatial_bounds(lo, hi)
            assert sum((y-x)**2 for x, y in zip(a, b)) < 2 * scale
            out.append((int(max(energy, min_norm)), min(top, max_norm), a, b, lo, hi))
            return
        cross = 2 * sum(matrix[i][j] * c for j, c in enumerate(lo))
        for x, y in possible[i]:
            updated = energy + x * (cross + matrix[i][i] * x)
            if updated > max_norm:
                break
            extend(lo + (x,), hi + (y,), updated)
    extend((), (), 0)
    return out


def compatible(a, b, target, allowed_high):
    lo_a, hi_a = a[2:4]
    lo_b, hi_b = b[2:4]
    lower = upper = 0
    for x, y, u, v in zip(lo_a, hi_a, lo_b, hi_b):
        l, h = x-v, y-u
        lower += max(0, l, -h)**2
        upper += max(abs(l), abs(h))**2
    return lower <= allowed_high and target <= upper


def pack(grid, lower, upper, dotted, width, whole_link):
    boxes = sorted(catalogue(grid, lower, upper, dotted, whole_link))
    graph = [set() for _ in boxes]
    target = 4 * grid * grid
    # Norms are in units of 2*grid^2. The spread in squared heights is
    # at most 2*upper*width; the exact squared pair distance is
    # 2+(d-d')^2 for orthogonal walls.
    norm_gap = 4 * grid * grid * upper * width
    distance_high = target + 2 * grid * grid * width**2
    for i, a in enumerate(boxes):
        neighbors = graph[i]
        for j in range(i+1, len(boxes)):
            b = boxes[j]
            if b[0] > a[1] + norm_gap:
                break
            if compatible(a, b, target, distance_high):
                neighbors.add(j)
    cliques = 0
    first = None
    for i, ni in enumerate(graph):
        for j in ni:
            common = ni & graph[j]
            for k in common:
                for l in common & graph[k]:
                    cliques += 1
                    if first is None:
                        first = [[boxes[z][4], boxes[z][5]] for z in (i,j,k,l)]
    return dict(grid=grid, lower=str(lower), upper=str(upper), height_spread=str(width), require_dotted=dotted,
                retained_d8_opening=not whole_link,
                boxes=len(boxes), compatible_pairs=sum(map(len,graph)), possible_quartets=cliques,
                first_possible_quartet=first)


if __name__ == "__main__":
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--grid", type=int, default=32)
    ap.add_argument("--lower", type=Fraction, default=Fraction(0))
    ap.add_argument("--upper", type=Fraction, default=Fraction(5,2))
    ap.add_argument("--dotted", action="store_true")
    ap.add_argument("--width", type=Fraction, default=Fraction(0))
    ap.add_argument("--whole-link", action="store_true",
                    help="Use only the spherical D9 frame and its Coxeter contacts")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    assert args.grid >= 32 and args.grid % 2 == 0 and 0 <= args.lower <= args.upper and args.width >= 0
    assert not args.out.exists()
    result = pack(args.grid, args.lower, args.upper, args.dotted, args.width, args.whole_link)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k:v for k,v in result.items() if k != "first_possible_quartet"}), flush=True)
