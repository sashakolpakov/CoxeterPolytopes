"""Construct compatible silver H9 walls and clip their exact Klein polytope."""

import argparse
from collections import Counter
from dataclasses import dataclass
from functools import lru_cache
import json
import os
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock

sys.path.insert(0, str(ROOT / "src"))
from coxeter_polytopes.exact.silver import Silver, SQRT2


Q = 3 + SQRT2
ALPHA = 5 + 4 * SQRT2
ONE = Silver(1)
ZERO = Silver()
FINITE = {Silver(0): 2, Silver(1): 3, Silver(2): 4, Silver(3): 6, 2 + SQRT2: 8}
NORMS = tuple(Silver.coerce(x) for x in (1, 2 + SQRT2, 2, Q, (2 + SQRT2) * Q, 2 * Q))


def dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True) if x and y), ZERO)


@dataclass(frozen=True)
class Wall:
    # The actual spatial normal is minus g. The Klein coordinates use
    # h = -spatial/time, so a wall reads g.h <= ALPHA*time.
    time: Silver
    g: tuple
    square: Silver

    @classmethod
    def make(cls, time, g):
        time = Silver.coerce(time)
        g = tuple(map(Silver.coerce, g))
        square = dot(g, g) - ALPHA * time**2
        assert square > 0 and square.conjugate() > 0
        assert all((2 * value / square).is_integral for value in (ALPHA * time, *g))
        return cls(time, g, square)

    def product(self, other):
        return dot(self.g, other.g) - ALPHA * self.time * other.time

    def slack(self, h):
        return ALPHA * self.time - dot(self.g, h)


def angle(a, b):
    product = a.product(b)
    if product > 0:
        return None
    value = 4 * product**2 / (a.square * b.square)
    return "disjoint" if value > 4 else FINITE.get(value)


def start():
    simple = []
    for i in range(8):
        g = [0] * 9
        g[i], g[i + 1] = -1, 1
        simple.append(Wall.make(0, g))
    simple.append(Wall.make(0, [0] * 7 + [-1, -1]))
    w = Wall.make(1, [Q] + [0] * 8)
    v = Wall.make(1, [1 + SQRT2, 1 + SQRT2, 1] + [0] * 6)
    assert w.square == 2 * Q and v.square == 2 and not w.product(v)
    assert all(angle(a, b) is not None for j, a in enumerate(simple + [w, v])
               for b in (simple + [w, v])[:j])
    return simple, w, v


def generate(height, limit, seed):
    pairs = [Silver(a, b) for a in range(-limit, limit + 1)
             for b in range(-limit, limit + 1)]
    times = sorted(x for x in pairs if ZERO < x <= height)
    nonnegative = sorted(x for x in pairs if x >= 0)
    found = {}
    counters = Counter()
    for time in times:
        for square in NORMS:
            target = ALPHA * time**2 + square
            if target.conjugate() < 0 or not (2 * ALPHA * time / square).is_integral:
                continue
            choices = [y for y in nonnegative if y*y <= target
                       and (y*y).conjugate() <= target.conjugate()
                       and (2 * y / square).is_integral and y <= (Q - 2) * time]
            squares = [(int((y*y).a), int((y*y).b)) for y in choices]

            @lru_cache(maxsize=35000)
            def possible(slots, index, a, b):
                if a < 0:
                    return False
                if slots == 0:
                    return a == b == 0
                return any(possible(slots - 1, j, a - x, b - y)
                           for j, (x, y) in enumerate(squares[:index + 1]) if x <= a)

            def visit(prefix, index, a, b):
                if not possible(9 - len(prefix), index, a, b):
                    return
                if len(prefix) == 9:
                    for last in dict.fromkeys((prefix[-1], -prefix[-1])):
                        g = prefix[:-1] + (last,)
                        wall = Wall.make(time, g)
                        assert wall.square == square
                        counters["norm_shell_signed"] += 1
                        if all(angle(wall, s) is not None for s in seed):
                            key = tuple(y/time for y in g)
                            found.setdefault(key, wall)
                    return
                for j, (x, y) in enumerate(squares[:index + 1]):
                    if x <= a:
                        visit(prefix + (choices[j],), j, a - x, b - y)

            visit((), len(choices) - 1, int(target.a), int(target.b))
            possible.cache_clear()
    return list(found.values()), dict(counters)


def active(h, walls):
    slacks = [wall.slack(h) for wall in walls]
    assert all(s >= 0 for s in slacks)
    return sum(1 << i for i, s in enumerate(slacks) if not s)


def initial_vertices(walls):
    points = [(ZERO,) * 9]
    for length in range(1, 8):
        points.append((Q - 2,) * length + (ZERO,) * (9 - length))
    for sign in (-1, 1):
        points.append((Q - 2,) * 8 + (sign * (Q - 2),))
    return {h: active(h, walls) for h in points}


def clip(vertices, wall, label):
    slacks = {h: wall.slack(h) for h in vertices}
    if all(s >= 0 for s in slacks.values()):
        return vertices
    new = {}
    positive = [h for h in vertices if slacks[h] > 0]
    negative = [h for h in vertices if slacks[h] < 0]
    for h, mask in vertices.items():
        if slacks[h] >= 0:
            new[h] = mask if slacks[h] else mask | (1 << label)
    for x in positive:
        for y in negative:
            face = vertices[x] & vertices[y]
            if face.bit_count() < 8:
                continue
            # In a bounded polytope x,y span an edge exactly when their
            # common active facets contain no third vertex.
            if any(z != x and z != y and mask & face == face for z, mask in vertices.items()):
                continue
            t = slacks[x] / (slacks[x] - slacks[y])
            h = tuple(a + t * (b-a) for a, b in zip(x, y, strict=True))
            assert not wall.slack(h)
            new[h] = face | (1 << label)
    return new


def radial(h):
    return dot(h, h) - ALPHA


def assemble(pool, base, first_vertices, cap, trial):
    walls = list(base)
    points = dict(first_vertices)
    options = list(pool)
    order = []
    while len(walls) < cap:
        outside = sorted(((radial(v), v) for v in points if radial(v) >= 0), reverse=True)
        if not outside:
            break
        scored = []
        for i, wall in enumerate(options):
            slacks = [wall.slack(v) for _, v in outside]
            hits = [j for j, s in enumerate(slacks) if s < 0]
            if not hits:
                continue
            height = wall.time**2 / wall.square
            if trial % 3 == 0:
                score = (-len(hits), hits[0], height)
            elif trial % 3 == 1:
                score = (hits[0], -len(hits), height)
            else:
                score = (height, hits[0], -len(hits))
            scored.append((score, i))
        if not scored:
            break
        scored.sort()
        pick = min(trial // 3, len(scored) - 1) if not order else 0
        chosen = options[scored[pick][1]]
        points = clip(points, chosen, len(walls))
        walls.append(chosen)
        order.append(pool.index(chosen))
        options = [w for w in options if w != chosen and angle(w, chosen) is not None]
    assert points
    return walls, points, order


def ser(vec):
    return [v.to_json() for v in vec]


def record(walls, points):
    eps = ONE
    while True:
        interior = tuple(eps * j for j in range(9, 0, -1))
        if radial(interior) < 0 and all(w.slack(interior) > 0 for w in walls):
            break
        eps /= 2
    for h, mask in points.items():
        assert active(h, walls) == mask
    radii = {h: radial(h) for h in points}
    extremum = max(radii, key=radii.get)
    compact = radii[extremum] < 0
    escape = None
    if radii[extremum] > 0:
        t = ONE / 2
        while True:
            z = tuple((1-t)*a + t*b for a,b in zip(extremum, interior, strict=True))
            if radial(z) > 0:
                assert all(w.slack(z) > 0 for w in walls)
                escape = dict(klein=ser(z), square=radial(z).to_json())
                break
            t /= 2
    return dict(compact=compact, facets=len(walls), vertex_count=len(points),
                radial_sign_counts=dict(Counter(map(lambda v: v.sign(), radii.values()))),
                maximum_klein_square=radii[extremum].to_json(), strict_escape=escape,
                strict_interior=ser(interior),
                normals=[ser((w.time, *(-y for y in w.g))) for w in walls],
                lower_gram=[ser([a.product(b) for b in walls[:i+1]])
                            for i, a in enumerate(walls)],
                diagram=[[angle(a, b) for b in walls[:i]] for i,a in enumerate(walls)],
                vertices=[dict(klein=ser(h), incident=[j for j in range(len(walls))
                                 if mask & (1 << j)], square=radii[h].to_json())
                          for h, mask in points.items()])


def main():
    if not __debug__ or not os.environ.get("COXETER_CHECK_OWNER"):
        raise RuntimeError("Use the serial scientific watchdog with assertions")
    inherited_lock()
    parser = argparse.ArgumentParser()
    parser.add_argument("--height", type=int, default=3)
    parser.add_argument("--coordinate-limit", type=int, default=5)
    parser.add_argument("--max-facets", type=int, default=28)
    parser.add_argument("--trials", type=int, default=3)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    output = (ROOT / args.output).resolve()
    if output.exists() or not output.is_relative_to(ROOT / "results"):
        raise ValueError("Select a fresh result file")
    if min(args.height, args.coordinate_limit, args.trials) < 1 or args.max_facets < 11:
        raise ValueError("Invalid search bounds")
    simple, w, v = start()
    base = simple + [w]
    points = clip(initial_vertices(base), v, len(base))
    base.append(v)
    pool, counts = generate(args.height, args.coordinate_limit, base)
    print("compatible walls in prescribed box", len(pool), counts, flush=True)
    best, attempts, ranks = None, [], []
    for trial in range(args.trials):
        walls, vertices, chosen = assemble(pool, base, points, args.max_facets, trial)
        signs = Counter(radial(h).sign() for h in vertices)
        worst = max(map(radial, vertices))
        summary = dict(trial=trial, selected=chosen, facets=len(walls), vertices=len(vertices),
                       radial_sign_counts=dict(signs), maximum_klein_square=worst.to_json())
        attempts.append(summary)
        rank = (worst, signs[1] + signs[0], -len(walls))
        if not ranks or rank < min(ranks):
            best = record(walls, vertices)
            best["trial"] = trial
        ranks.append(rank)
        print("trial", trial, "facets", len(walls), "vertex signs", signs, flush=True)
        if worst < 0:
            break
    result = dict(status="COMPACT_CANDIDATE" if best["compact"] else "BOUNDED_CONSTRUCTION_OPEN",
                  field="Q(sqrt(2))", gram_diagonal=ser((-ALPHA,) + (ONE,)*9),
                  coefficient_limit=args.coordinate_limit, time_upper=args.height,
                  wall_norms=ser(NORMS), max_facets=args.max_facets, counts=counts,
                  compatible_pool=[ser((s.time, *(-y for y in s.g))) for s in pool],
                  trials=attempts, best=best, global_bound_changed=False)
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(result["status"], output.relative_to(ROOT), flush=True)


if __name__ == "__main__":
    main()
