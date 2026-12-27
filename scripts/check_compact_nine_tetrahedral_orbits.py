"""Screen rotation orbits of matrix directions on the boundary of H9."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path

from flint import arb, ctx
import numpy as np
from scipy.optimize import linprog

from solve_compact_distance_lp import ROOT, inherited_lock


def frac_ball(x):
    return arb(x.numerator) / x.denominator


def rotations():
    # Even coordinate permutations and an even number of sign changes
    # preserve the tetrahedron with coordinate sign product +1.
    group = []
    for shift in range(3):
        for signs in product((-1, 1), repeat=3):
            if np.prod(signs) == 1:
                group.append(np.roll(np.eye(3, dtype=np.int64), shift, axis=1)*signs)
    return group


def directions():
    rank_one = set()
    nonzero = list(product((-1,0,1), repeat=3))
    for u in nonzero:
        for v in nonzero:
            m = tuple(a*b for a in u for b in v)
            if any(m):
                rank_one.add(m)
    partial = set()
    for p in permutations(range(3)):
        for s in nonzero:
            if any(s):
                partial.add(tuple(s[i] if j == p[i] else 0 for i in range(3) for j in range(3)))
    return rank_one, partial


def excluded(value, cosines):
    # Any inconclusive or large-order comparison is retained in the relaxation.
    if value > 0:
        return True
    return any(-cosines[m+1] < value < -cosines[m] for m in range(2, len(cosines)-1))


def lower_height(rows, cosines, last):
    n = int(rows[0] @ rows[0])
    gram = rows @ rows.T
    products = sorted(set(int(x) for x in gram[0])-{n}, reverse=True)
    assert len(products) and all(set(map(int,row)) == set(products)|{n} for row in gram)
    closest = Fraction(products[0],n)
    nearest_graph = (gram == products[0]).astype(np.int64)
    triangle = bool(np.any((nearest_graph @ nearest_graph) * nearest_graph))
    for m in range(2,last+1):
        c = cosines[m]
        q = (frac_ball(closest)+c)/(1+c)
        # The ball must have a strictly positive radius from the chamber center.
        if q < 0 or (m == 2 and closest <= 0) or (m == 3 and triangle):
            continue
        if m in (2,3):
            c_exact = Fraction(m==3,2)
            q_exact = (closest+c_exact)/(1+c_exact)
            if any(Fraction(k,n) == 2*q_exact-1 for k in products):
                continue
        if any(excluded((arb(k)/n-q)/(1-q), cosines) for k in products[1:]):
            continue
        return m, q
    c = cosines[last+1]
    return last+1, (frac_ball(closest)+c)/(1+c)


def check(family, group, cosines, args):
    left = set(family)
    orbits = []
    blocks = []
    bounds = []
    while left:
        center = min(left)
        mat = np.array(center).reshape(3,3)
        orbit = {tuple((v @ mat @ w.T).ravel().tolist()) for v in group for w in group}
        assert orbit <= left
        left -= orbit
        block = np.array(sorted(orbit), dtype=np.int64)
        order, q = lower_height(block, cosines, args.order)
        assert q>0
        norm = int(block[0] @ block[0])
        orbits.append(dict(center=center,size=len(orbit),squared_norm=norm,
                           first_order_not_eliminated=order, lower_height_squared=str(q)))
        blocks.append(block)
        bounds.append(q)
    normalized = np.vstack([b / np.sqrt(b[0]@b[0]) / float(q.mid().sqrt()) for b,q in zip(blocks,bounds)])
    rng = np.random.default_rng(19260)
    witness = None
    best = None
    def certify(z):
        u = [int(v) for v in np.rint(z*1000000)]
        length = sum(v*v for v in u)
        if not length:
            return None
        squared = []
        for b,q,rec in zip(blocks,bounds,orbits):
            h = int(np.max(b @ np.array(u,dtype=np.int64)))
            if h<0:
                squared.append(dict(maximum_dot=h))
                continue
            value = Fraction(h*h,length*rec["squared_norm"])
            if not frac_ball(value)<q:
                return None
            squared.append(dict(maximum_dot=h,squared_support=str(value)))
        return dict(integer_ray=u, squared_norm=length, orbit_supports=squared)
    for trial in range(args.trials):
        objective = rng.normal(size=9)
        res = linprog(-objective, A_ub=normalized, b_ub=np.ones(len(normalized)),
                      bounds=[(None,None)]*9,method="highs")
        if not res.success:
            raise ValueError(res.message)
        reach = np.linalg.norm(res.x)
        best = reach if best is None else max(best,reach)
        if reach > 1:
            witness = certify(res.x)
            if witness is not None:
                break
    return dict(orbit_count=len(orbits), directions=len(family), orbits=orbits,
                trials=trial+1, exploratory_maximum_reach=best, certified_common_escape=witness)


def main():
    inherited_lock()
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--trials", default=75, type=int)
    ap.add_argument("--order", default=24, type=int)
    a = ap.parse_args()
    out=(ROOT/a.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results") or not 2<=a.order<120 or a.trials<1:
        raise ValueError("Use a fresh result path and valid search limits")
    ctx.prec=144
    cosines = [None,None,arb(0)] + [(arb.pi()/m).cos() for m in range(3,129)]
    r,p = directions()
    regs = rotations()
    result = check(r|p,regs,cosines,a)
    out.write_text(json.dumps(dict(status="TETRAHEDRAL_MATRIX_ORBIT_CAPS",source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                                  angular_orders_tested=a.order, result=result),indent=2)+"\n")
    print("Orbit classes",result["orbit_count"],"directions",result["directions"],"common escape",
          result["certified_common_escape"] is not None,flush=True)


if __name__=="__main__":
    main()
