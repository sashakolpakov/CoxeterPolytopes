"""Fit simultaneous divisor caps over the compact (3,3,4) triangle in a D7 frame."""
import argparse
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from math import gcd, sqrt
from pathlib import Path

from check_arithmetic_dn_opposed_fork_models_20261019 import bilinear, field, inverse
from solve_compact_distance_lp import ROOT, inherited_lock


Q = field(2)
orders = {2: Q(), 3: Q(Fraction(1, 4)), 4: Q(Fraction(1, 2)),
          6: Q(Fraction(3, 4)), 8: Q(Fraction(1, 2), Fraction(1, 4))}


def scalar(x):
    return float(x.a) + sqrt(2) * float(x.b)


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def primitive(v):
    d = gcd(*v)
    return tuple(x//d for x in v)


def label(square):
    if (square-1).sign() > 0:
        return "separated"
    return next((m for m, x in orders.items() if x == square), None)


@dataclass
class Cap:
    p: tuple
    h: tuple
    A: object
    S: object
    corners: int

    def encode(self):
        return dict(triangle=self.p, transverse=self.h, A=self.A.encoded(), S=self.S.encoded(),
                    corners=[i for i in range(21) if self.corners >> i & 1])


def main():
    inherited_lock()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    out = (ROOT / ap.parse_args().out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    half, quarterturn = Q(Fraction(-1, 2)), Q(0, Fraction(-1, 2))
    B = [[Q(1), half, half], [half, Q(1), quarterturn], [half, quarterturn, Q(1)]]
    K = [[-x for x in row] for row in inverse(B, Q)]
    frame = [tuple(int(i < k) for i in range(7)) for k in range(1, 6)]
    frame += [(1,)*6 + (s,) for s in (-1, 1)]
    hs = sorted(set(frame) | {primitive(tuple(x+y for x,y in zip(a,b)))
                               for a,b in combinations_with_replacement(frame, 2)})
    ps = sorted({primitive(p) for p in product(range(3), repeat=3) if any(p)})
    slopes = list(orders.values())[1:] + [Q(Fraction(25,16)), Q(4), Q(9), Q(16), Q(64)]
    @lru_cache(None)
    def k(p,q):
        return bilinear(p, K, q)
    axes = [tuple(int(i==j) for i in range(3)) for j in range(3)]
    candidates = []
    all_corners = (1<<21)-1
    tested = 0
    for p,h in product(ps,hs):
        norm = dot(h,h)
        gaps = [a-b for a,b in zip(h,h[1:])] + [h[-2]+h[-1]]
        pp = k(p,p)
        amplitudes = [s/(v*v) for v in set(p)-{0} for s in slopes]
        amplitudes += [(2*norm*s/(v*v)-1)/pp for v in set(gaps)-{0} for s in slopes]
        seen = set()
        for A in amplitudes:
            key = (A.a,A.b)
            if key in seen or A.sign() <= 0:
                continue
            seen.add(key)
            tested += 1
            S = (1+A*pp)/norm
            if any(label(A*v*v) is None for v in set(p)) or any(label(S*v*v/2) is None for v in set(gaps)):
                continue
            mask = 0
            for j,q in enumerate(axes):
                threshold = A*k(p,q)*k(p,q)
                for t,u in enumerate(frame):
                    if (S*dot(h,u)**2*k(q,q)-threshold*dot(u,u)).sign()>0:
                        mask |= 1<<(7*j+t)
            candidates.append(Cap(p,h,A,S,mask))
    # A best-first search nominates compatible collections. Every pair accepted
    # and every covered ideal ray is checked by an exact quadratic-field sign.
    caps = [c for c in candidates if c.corners]
    @lru_cache(None)
    def can_pair(i,j):
        a,b = caps[i],caps[j]
        t, w = k(a.p,b.p), dot(a.h,b.h)
        X, Y = t*t*a.A*b.A, w*w*a.S*b.S
        if (X-Y).sign()<0:
            return False
        cross = 4*X*Y
        def compare(c):
            d = X+Y-c
            return -1 if d.sign()<0 else (d*d-cross).sign()
        return compare(Q(1))>0 or any(compare(c)==0 for c in orders.values())
    signatures = {}
    for i,c in enumerate(caps):
        signatures.setdefault(c.corners, i)
    best, best_mask = (), 0
    for start in sorted(signatures.values(),key=lambda i:-caps[i].corners.bit_count()):
        chosen, mask = [start], caps[start].corners
        rest = [i for i,c in enumerate(caps) if c.corners & ~mask]
        while rest and mask != all_corners:
            rest.sort(key=lambda i:-(caps[i].corners & ~mask).bit_count())
            node = next((i for i in rest if all(can_pair(min(i,j),max(i,j)) for j in chosen)),None)
            if node is None:
                break
            chosen.append(node)
            mask |= caps[node].corners
            rest = [i for i in rest if caps[i].corners & ~mask]
        if mask.bit_count()>best_mask.bit_count():
            best,best_mask = chosen,mask
    union = 0
    for c in caps:
        union |= c.corners
    def missing(mask):
        return [dict(triangle_vertex=i//7,D7_ray=frame[i%7]) for i in range(21) if not mask>>i&1]
    result=dict(prescribed_triangle_orders=[3,3,4],base_rays=axes,D7_rays=frame,
                trial_scales=list(map(lambda x:x.encoded(),slopes)),primitive_triangle_covectors=len(ps),
                transverse_directions=len(hs),exact_candidates_tested=tested,
                angle_compatible_with_frame=len(candidates),cut_at_least_one_corner=len(caps),
                corners_with_no_candidate_cover=missing(union),compatible_caps=[caps[i].encode() for i in best],
                covered_corners=best_mask.bit_count(),surviving_ideal_corners=missing(best_mask),
                compatible_selection_scope="Greedy over one start per distinct corner mask, exact pairs",
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    out.write_text(json.dumps(result,indent=2)+"\n")
    print("Exact frame-compatible candidates",len(candidates),"corner coverage",best_mask.bit_count(),
          "of 21; corners missed by the whole library",21-union.bit_count(),flush=True)


if __name__=="__main__":
    main()
