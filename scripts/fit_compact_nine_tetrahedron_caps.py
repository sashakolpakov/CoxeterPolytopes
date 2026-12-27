"""Choose compatible vertex-centered mirrors that roof entire faces of P8."""

import argparse
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from flint import arb, ctx
from ortools.sat.python import cp_model

from check_conway_nine_intersecting_caps import BASE, P8, PARENT, frame, normalized, stack
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    inherited_lock()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    out = (ROOT / args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT / "results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    ctx.prec = 192
    metric, vertices, points, a, walls, _, _ = frame()
    old = stack(walls[:22])
    wp = stack(points) * metric * old.transpose()
    vgram = stack(points) * metric * stack(points).transpose()
    wa = a * metric * old.transpose()
    parent_footprints = [set(i for i in range(41) if wp[i,k]-wa[0,k]>0) for k in range(12,22)]
    already_covered = set().union(*parent_footprints)
    faces = defaultdict(set)
    for i, vertex in enumerate(vertices):
        for size in range(3,9):
            for sides in combinations(sorted(vertex),size):
                faces[sides].add(i)
    by_dimension = {d:[f for sides,f in faces.items() if len(sides)==8-d] for d in range(1,6)}
    assert [len(by_dimension[d]) for d in range(1,6)]==[164,316,374,294,156]
    choices = []
    for i, vertex in enumerate(vertices):
        outside = sorted(set(range(11))-set(vertex))
        proposals = [(arb(s),None,None,s) for s in (8,16,32,64,128,256,1024)]
        for j in outside:
            for m in (3,4,5,6,8,10,12):
                proposals.append((-2*(arb.pi()/m).cos()/wp[i,j],j,m,None))
        by_footprint = {}
        for s, j, m, fixed in proposals:
            b = (s*s+2).sqrt()
            def gram(k):
                return s*wp[i,k]-b*wa[0,k]
            if any(not gram(k)<-2 for k in range(22) if k not in vertex and k!=j):
                continue
            assert all(gram(k).contains(0) for k in vertex)
            if j is not None:
                assert gram(j).contains(-2*(arb.pi()/m).cos())
            covered = tuple(k for k in range(41) if b+s*vgram[i,k]>0)
            if any(not b+s*vgram[i,k]<0 for k in range(41) if k not in covered):
                continue
            assert i in covered
            if covered in by_footprint and not s>by_footprint[covered]["s"]:
                continue
            by_footprint[covered] = dict(i=i, s=s, b=b, j=j, m=m, fixed=fixed, covered=covered)
        choices.extend(by_footprint.values())
    model = cp_model.CpModel()
    picked = [model.new_bool_var(str(k)) for k in range(len(choices))]
    def product(c,d):
        return c["s"]*d["s"]*vgram[c["i"],d["i"]]+c["b"]*d["b"]
    for k,l in combinations(range(len(choices)),2):
        if not product(choices[k],choices[l]) < -2:
            model.add_at_most_one(picked[k],picked[l])
    for i in sorted(set(range(41))-already_covered):
        model.add_exactly_one([p for p,c in zip(picked,choices) if i in c["covered"]])
    def whole_faces(c,dim):
        return [sorted(f) for f in by_dimension[dim] if f.issubset(c["covered"])]
    weights = [sum(1000**(d-1)*len(whole_faces(c,d)) for d in by_dimension) for c in choices]
    model.maximize(sum(w*p for w,p in zip(weights,picked)))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers=1
    solver.parameters.max_time_in_seconds=30
    status=solver.solve(model)
    if status not in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        raise RuntimeError(solver.status_name(status))
    selected = [c for c,p in zip(choices,picked) if solver.value(p)]
    assert all(product(c,d)<-2 for c,d in combinations(selected,2))
    assert already_covered | set().union(*(set(c["covered"]) for c in selected))==set(range(41))
    witness = normalized(points[1]+2*points[23],metric)
    x = witness-a
    products = x*metric*old.transpose()
    assert all(products[0,j]<0 for j in range(12,22))
    assert all((x*metric*(c["s"]*points[c["i"]]-c["b"]*a).transpose())[0,0]<0 for c in selected)
    footprints = parent_footprints+[set(c["covered"]) for c in selected]
    counts = {d:sum(any(f<=covered for covered in footprints) for f in by_dimension[d]) for d in by_dimension}
    report = dict(status="VERIFIED_COVERS_OF_WHOLE_FACES", parent_walls=22,
                  pooled=len(choices),selected=len(selected),covered_vertices=41,
                  counts_of_single_ball_faces=counts,selection_status=solver.status_name(status),
                  choice_data=[dict(center=c["i"],scale=c["fixed"],contact_wall=c["j"],
                                    contact_order=c["m"],vertices=c["covered"],whole_three_faces=whole_faces(c,3))
                               for c in selected],
                  surviving_ray_weights=[[1,1],[23,2]],
                  source_sha256={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in
                                 [Path(__file__).resolve(),BASE,P8,PARENT,
                                  Path(__file__).with_name("check_conway_nine_intersecting_caps.py").resolve()]})
    out.write_text(json.dumps(report,indent=2)+"\n")
    print(len(selected),"mirrors,",counts,"whole faces by dimension, exact remaining ideal ray")


if __name__=="__main__":
    main()
