"""Reflect exact finite Coxeter corners across the perpendicular bisector of two SDP endpoints."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import sqrt
from pathlib import Path
import sys

from flint import arb, ctx, fmpq
import numpy as np

from check_compact_nine_silver_polytope import ALPHA, SQRT2, Silver, d9_basis, dot, rank, slack, square
from solve_compact_distance_lp import ROOT, inherited_lock


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def scalar(x):
    return arb(fmpq(x.numerator, x.denominator))


def field(x):
    return scalar(x.a) + arb(2).sqrt() * scalar(x.b)


def simple_heights(f):
    # If the spatial component of q/s is -sqrt(2)*t, its simple-root
    # evaluations equal -f in the ordered unit D9 frame.
    t = [Q(0)] * 9
    t[7], t[8] = (f[7] + f[8]) / 2, (f[8] - f[7]) / 2
    for j in reversed(range(7)):
        t[j] = f[j] + t[j + 1]
    return t


def main():
    inherited_lock()
    if not __debug__:
        raise ValueError("Exact assertions must be enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    replay_path, out = (ROOT / args.replay).resolve(), (ROOT / args.out).resolve()
    if out.exists() or out.parent != ROOT / "results":
        raise ValueError("Use a fresh results file")
    replay = json.loads(replay_path.read_bytes())
    assert replay["status"] == "EXACT_FULL_REGISTERED_PRIMAL_WITH_FINITE_HEIGHT_SPHERE_LAW"
    bank_path = ROOT / replay["atom_witness"]
    assert digest(bank_path) == replay["atom_input_sha256"]
    bank = json.loads(bank_path.read_bytes())
    law = bank["candidates"][replay["chosen_index"]]
    assert law["label"] == replay["chosen_label"]
    s = 1 / Q(bank["r"])
    energy = 1 - 1 / s**2
    h = list(map(Q, bank["h"]))
    # Each direction has f = scale * raw. The last is the radial projection
    # of the SDP mean, retained separately from the actual support atoms.
    choices = []
    for index, raw in enumerate([*law["points"], h]):
        f = list(map(Q, raw))
        t = simple_heights(f)
        norm = 2 * sum(x*x for x in t)
        scale2 = energy / norm
        atomic = index < len(law["points"])
        if atomic:
            assert scale2 == 1 and Q(law["weights"][index]) > 0
        for swapped in (False, True):
            ordered = f[:7] + (f[7:][::-1] if swapped else f[7:])
            choices.append((index if atomic else None, swapped, simple_heights(ordered), scale2))
    ctx.prec = 180
    rt2, rta, ss = arb(2).sqrt(), field(ALPHA).sqrt(), scalar(s)
    sources = []
    for tag in ("triangles2", "construct2", "geometric1"):
        source = ROOT / f"results/compact_nine_silver_{tag}_20261225.json"
        audit = ROOT / f"results/compact_nine_silver_{tag}_audit_20261225.json"
        cert = json.loads(audit.read_bytes())
        assert cert["source_sha256"] == digest(source) and cert["method"] == "homogeneous_double_description"
        obj = json.loads(source.read_bytes())["best"]
        walls = [tuple(map(Silver.from_json, row)) for row in obj["normals"]]
        basis = d9_basis(walls)
        assert basis == list(range(9))
        verts = [(int(v["incidence"], 16), v["homogeneous"]) for v in cert["rays"]
                 if Silver.from_json(v["square"]) < 0]
        assert all(mask.bit_count() == 9 for mask, _ in verts)
        assert len(verts) == cert["ray_signs"]["-1"]
        numeric = np.array([[float(x.a)+sqrt(2)*float(x.b) for x in w] for w in walls])
        norms = np.array([sqrt(float(field(square(w)))) for w in walls])
        sources.append((source,audit,walls,verts,numeric,norms))

    def verify_choice(source_index, choice_index, kept):
        source, audit, walls, verts, _, _ = sources[source_index]
        atom, swapped, t, scale2 = choices[choice_index]
        scale = scalar(scale2).sqrt()
        distances = []
        for i in kept:
            w = walls[i]
            wd = sum((field(x)*scalar(y) for x,y in zip(w[1:], t)), arb(0))
            k = ((ss-1)*rta*field(w[0]) + ss*rt2*scale*wd) / ((2*(ss-1)*field(square(w))).sqrt())
            assert k > 1, (i,str(k))
            distances.append(str(k))
        # Check the Coxeter labels without accepting a rounded angle.
        spectrum = {Silver(0):2,Silver(1):3,Silver(2):4,Silver(3):6,Silver(2)+SQRT2:8}
        diagram = []
        for j,i in combinations(kept,2):
            a,b=walls[i],walls[j]
            g=dot(a[1:],b[1:])-ALPHA*a[0]*b[0]
            cosine4=4*g*g/(square(a)*square(b))
            assert g<=0
            diagram.append([j,i,"disjoint" if cosine4>4 else spectrum[cosine4]])
        keepmask = sum(1<<i for i in kept)
        finite = []
        for mask, ray in verts:
            if mask & keepmask != mask:
                continue
            p = tuple(map(Silver.from_json, ray))
            assert square(p)<0 and p[0]>0
            incidence = [i for i in kept if not slack(walls[i],p)]
            assert all(slack(walls[i],p)>=0 for i in kept)
            assert sum(1<<i for i in incidence)==mask and rank(walls[i] for i in incidence)==9
            finite.append(incidence)
        closed = [i for i in range(9) if any(i not in inc and len(set(range(9)) & set(inc))==8 for inc in finite)]
        return dict(source=str(source.relative_to(ROOT)), source_sha256=digest(source),
                    census=str(audit.relative_to(ROOT)), census_sha256=digest(audit),
                    atom=atom, from_actual_support=atom is not None, swap_fork=swapped,
                    scale_squared=str(scale2), spatial_coefficients_before_scale=list(map(str,t)),
                    time_origin="p=(1/sqrt(alpha),0)", other_endpoint="q=(s/sqrt(alpha),-s*sqrt(2)*sqrt(scale_squared)*t)",
                    mirror_copy="R(x)=x-2<x,m>m, m=(q-p)/sqrt(2*(s-1))",
                    kept_normal_indices=kept, normalized_minus_bisector_products=distances,
                    within_each_copy_Coxeter_orders=diagram, all_cross_pairs_strictly_ultraparallel=len(kept)**2,
                    finite_vertex_incidence_on_each_side=finite, closed_D9_edges_each_side=closed,
                    facets=2*len(kept), finite_vertices=2*len(finite),
                    bisector_dimension=8, compact=False, volume="infinite", extra_transverse_walls_needed_at_least=9)

    best = {}
    for ci,(atom,swapped,t,scale2) in enumerate(choices):
        for si,(_,_,walls,verts,x,norm) in enumerate(sources):
            tf = np.array(list(map(float,t))) * sqrt(float(scale2))
            k = ((float(s)-1)*sqrt(float(field(ALPHA)))*x[:,0] + float(s)*sqrt(2)*x[:,1:]@tf)/(sqrt(2*(float(s)-1))*norm)
            kept = [int(i) for i in np.flatnonzero(k > 1+1.e-9)]
            if kept[:9] != list(range(9)):
                continue
            keepmask = sum(1<<i for i in kept)
            masks = [m for m,_ in verts if m & keepmask == m]
            axes = sum((m&511).bit_count()==8 for m in masks)
            score = (axes,len(masks),len(kept),float(min(k[kept])))
            key = "atomic" if atom is not None else "radial_projection_of_mean"
            if key not in best or score > best[key][0]:
                best[key]=(score,si,ci,kept)
    assert "radial_projection_of_mean" in best
    candidates={k:verify_choice(si,ci,kept) for k,(_,si,ci,kept) in best.items()}
    report=dict(status="EXACT_REFLECTED_COXETER_CORNERS_WITH_OPEN_BISECTOR",s=str(s),
                source_law=str(bank_path.relative_to(ROOT)),law_sha256=digest(bank_path),
                full_sdp_witness=str(replay_path.relative_to(ROOT)),witness_sha256=digest(replay_path),
                checker_sha256=digest(Path(__file__)),seed_count=len(sources),directions_tested=len(choices),
                candidates=candidates,accepted_bounds_changed=False)
    with out.open("x") as stream:
        json.dump(report,stream,indent=2);stream.write("\n")
    for key,c in candidates.items():
        print(key,c["facets"],c["finite_vertices"],len(c["closed_D9_edges_each_side"]),flush=True)


if __name__ == "__main__":
    main()
