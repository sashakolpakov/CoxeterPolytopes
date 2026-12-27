"""Price D9 diameter and sphere consequences in the original wall-partition coordinates."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from math import isqrt
from pathlib import Path
import sys

from solve_compact_distance_lp import ROOT, inherited_lock


BASE = ROOT / "results/compact_distance_20261223/n9/radialSphere1sdp"
N = 9
SCALE = 10**10
BETA = Q(79, 128)
PREFIX = "flow_D9_"


def root_interval(x):
    lower = isqrt(x.numerator * SCALE**2 // x.denominator)
    exact = lower * lower * x.denominator == x.numerator * SCALE**2
    return Q(lower, SCALE), Q(lower + int(not exact), SCALE)


def half_floor(q):
    return root_interval(q)[0] / (1 + root_interval(1 - q)[1])


def dot(coefficients, values):
    return sum(a * b for a, b in zip(coefficients, values, strict=True))


def product_bounds(l, u, a, b, m, x, y):
    lo = max(l*y + a*x-l*a*m, u*y+b*x-u*b*m)
    hi = min(l*y + b*x-l*b*m, u*y+a*x-u*a*m)
    return lo, hi


def main():
    inherited_lock()
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--point", type=Path, default=BASE / "sphereSupported1/original_point.exact.json")
    args = parser.parse_args()
    out = (ROOT / args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT / "results"):
        raise ValueError("Use a fresh project result path with assertions enabled")
    sys.path.insert(0, str(ROOT))
    from research.global_formulation import conic, compact_nine_traces

    C = compact_nine_traces.trace_forms()[2]["D9"]
    assert C[0][0] == 2 and C[1][1] == 4
    assert all(C[1][j] == 2*C[0][j] - 2*int(j == 0) for j in range(N))
    model = json.loads((BASE / "model.json").read_bytes())
    blocks = {b["name"]: b["entries"][0][0] for b in model["blocks"]
              if b["name"].startswith(PREFIX + "wall_") and len(b["entries"]) == 1}
    del model
    raw = json.loads(args.point.read_bytes())
    canonical_hash = conic.digest_bytes(conic.canonical(raw))
    point = {k: Q(v) for k, v in raw.items() if k.startswith(PREFIX)}
    groups = {}
    for name, mass in point.items():
        if not name.startswith(PREFIX + "wall_") or not name.endswith("_mass"):
            continue
        base = name.removesuffix("mass")
        mask, dotted = map(int, base.removeprefix(PREFIX + "wall_").rstrip("_").split("_"))
        z = [point[base + f"height_{i}"] for i in range(N)]
        if not mass:
            assert not any(z)
            continue
        assert mass > 0
        box = []
        for i in range(N):
            lo = {k:Q(v) for k,v in blocks[base + f"left_{i}"].items()}
            hi = {k:Q(v) for k,v in blocks[base + f"right_{i}"].items()}
            l, u = -lo.get(name, 0), hi.get(name, 0)
            coord = base + f"height_{i}"
            assert lo == conic.form(**{coord:1, name:-l})
            assert hi == conic.form(**{coord:-1, name:u})
            box.append((l,min(u,root_interval(1/C[i][i])[1])))
        groups[mask,dotted] = mass, z, box

    d9mass = point[PREFIX + "mass"]
    radial_deficit = d9mass - point[PREFIX + "energy"]
    sq = [[point[PREFIX + f"square_{min(i,j)}_{max(i,j)}"] for j in range(N)] for i in range(N)]
    coeff = {f"f{i}":[Q(int(i == j)) for j in range(N)] for i in range(N)}
    coeff.update(long=C[0], second=C[1], turn=[c - 2*(1-BETA)*int(i == 0) for i,c in enumerate(C[0])],
                 radial=[root_interval(C[i][i])[1] for i in range(N)])
    prices = {}
    counts = {}
    worst = {}
    def price(family, label, slack):
        counts[family] = counts.get(family,0) + 1
        if slack < 0:
            prices[family] = prices.get(family,0) + 1
        if family not in worst or slack < worst[family][0]:
            worst[family] = (slack, label)

    cells = {}
    for key,(m,z,box) in groups.items():
        mask,dotted = key
        finite = bool(mask & 2) and not dotted
        beta = Q(439,800) if finite else BETA
        low = 1 - Q(99,100)**2/2 if finite else Q(1,2)
        if mask == 6 and not dotted:
            # q = 1/2 + 1/(2(8 gamma^2 + 8 gamma + 1)), 7/10 < gamma < 81/100.
            def q_shared(gamma):
                return Q(1,2) + 1/(2*(8*gamma**2+8*gamma+1))
            low = max(low,q_shared(Q(81,100)))
            beta = min(beta,q_shared(Q(7,10)))
        assert Q(1,2) <= low <= beta <= BETA
        # (sqrt(2q) - sqrt(2(1-q)(2q-1))) decreases on this interval.
        assert Q(1,2)*(3-4*BETA)**2 > Q(1,2)*(2*BETA-1) and 3-4*BETA > 0
        stop = root_interval(2*beta)[0] - root_interval(2*(1-beta)*(2*beta-1))[1]
        h = {s:dot(a,z) for s,a in coeff.items()}
        intervals = {}
        for s,a in coeff.items():
            assert min(a) >= 0
            intervals[s] = (dot(a,[l for l,u in box]),dot(a,[u for l,u in box]))
        def tighten(s,l,u):
            a,b = intervals[s]
            intervals[s] = max(l,a), min(u,b)
        tighten("long",root_interval(Q(2))[0]*half_floor(low),root_interval(2*beta)[1])
        tighten("second",2*half_floor(1/(2*beta)),Q(498,250))
        tighten("turn",stop+2*(BETA-beta)*box[0][0],
                intervals["long"][1] - 2*(1-BETA)*box[0][0])
        tighten("radial",root_interval(Q(120,121))[0],intervals["radial"][1])
        for s,(l,u) in intervals.items():
            price("conditional_lower", [mask,dotted,s],h[s]-l*m)
            price("conditional_upper", [mask,dotted,s],u*m-h[s])
        price("conditional_radial_deficit", [mask,dotted],h["radial"]-(m-radial_deficit))
        # The variable-q row is stronger than the common 'turn' projection.
        price("conditional_turn", [mask,dotted],h["turn"]-2*(BETA-beta)*z[0]-stop*m)
        upper_energy = 0
        for i in range(N):
            for j in range(N):
                upper_energy += C[i][j]*product_bounds(*box[i],*box[j],m,z[i],z[j])[1]
        price("conditional_energy", [mask,dotted],upper_energy-max(Q(120,121)*m,m-radial_deficit))
        cells[key] = h, intervals

    for axis in range(N):
        parts = [k for k in groups if k[0] & (1 << axis)]
        assert sum(groups[k][0] for k in parts) == d9mass
        for s,t in combinations_with_replacement(coeff,2):
            moment = sum(coeff[s][i]*sq[i][j]*coeff[t][j] for i in range(N) for j in range(N))
            lower,upper = 0,0
            for k in parts:
                h,intervals = cells[k]
                a,b = product_bounds(*intervals[s],*intervals[t],groups[k][0],h[s],h[t])
                lower += a
                upper += b
            price("partition_product_lower",[axis,s,t],moment-lower)
            price("partition_product_upper",[axis,s,t],upper-moment)
    sources = [args.point, BASE/"model.json", Path(__file__).resolve()]
    directory = ROOT/"research/global_formulation"
    sources += [directory/name for name in ("compact_d9_opening_rows.md","compact_d9_shared_opening_atoms.md",
                                            "compact_second_edge_floors.md","compact_nine_traces.py")]
    result = dict(status="EXACT_D9_DIAMETER_PARTITION_PRICING", positive_wall_groups=len(groups),
                  point_sha256=canonical_hash, dimensions=[9], rows_priced=counts, negative_counts=prices,
                  minimum_slacks={f:dict(value=str(v), at=label) for f,(v,label) in worst.items()},
                  cuts_saved_point=bool(prices),
                  source_sha256={str(p.relative_to(ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources})
    out.write_text(json.dumps(result,indent=2)+"\n")
    print(result["positive_wall_groups"],result["rows_priced"],result["negative_counts"],flush=True)


if __name__ == "__main__":
    main()
