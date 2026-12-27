"""Choose mutually compatible shared-edge mirrors over each complete parent."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from flint import ctx
from ortools.sat.python import cp_model
from continue_compact_nine_shared_edge_cycle import replay
from search_compact_nine_shared_edge_cycle import original_pool
from check_conway_nine_intersecting_caps import stack
from solve_compact_distance_lp import ROOT,inherited_lock


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--input",type=Path,required=True)
    ap.add_argument("--round2",type=Path)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    out=(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh result path with assertions enabled")
    ctx.prec=192
    inp=(ROOT/args.input).resolve()
    first=json.loads(inp.read_bytes())
    records=list(first["new_mirror_records"])
    files=[inp]
    if args.round2:
        path=(ROOT/args.round2).resolve()
        second=json.loads(path.read_bytes())
        assert second["input_sha256"]==sha256(inp.read_bytes()).hexdigest()
        records+=second["new_mirror_records"]
        files.append(path)
    g,walls,interior,original=original_pool()
    assert first["parent_sha256"]==sha256(original.read_bytes()).hexdigest()
    n0=len(walls)
    replay(g,walls,records)
    rows=stack(walls)
    G=rows*g*rows.transpose()
    recs={n0+k:rec for k,rec in enumerate(records)}
    def compatible(i,j):
        return G[i,j]<-2 or i in recs[j]["joint_rows"]
    parents=[set(range(60)),set(range(60))|set(range(79,83)),set(range(22))|set(range(60,79))]
    scenarios=[]
    for parent in parents:
        possible=[]
        owners={}
        for k,r in recs.items():
            needed=set(r["old_vertices"][0])|set(r["old_vertices"][1])
            if needed<=parent|set(possible) and all(compatible(i,k) for i in parent):
                possible.append(k)
                owners[k]=needed-parent
        model=cp_model.CpModel()
        used={k:model.new_bool_var(f"wall_{k}") for k in possible}
        for k,deps in owners.items():
            for j in deps:
                model.add_implication(used[k],used[j])
        for i,j in combinations(possible,2):
            if not compatible(i,j):
                model.add_at_most_one(used[i],used[j])
        supporting={}
        for i in possible:
            for edge in recs[i]["edges"]:
                supporting.setdefault(tuple(edge),[]).append(i)
        covered={t:model.new_bool_var("edge_"+"_".join(map(str,t))) for t in supporting}
        for t,ids in supporting.items():
            model.add_max_equality(covered[t],[used[i] for i in ids])
        model.maximize((1+len(possible))*sum(covered.values())+sum(used.values()))
        solver=cp_model.CpSolver()
        solver.parameters.num_search_workers=1
        solver.parameters.max_time_in_seconds=20
        status=solver.solve(model)
        assert status in (cp_model.FEASIBLE,cp_model.OPTIMAL)
        chosen=[i for i in possible if solver.value(used[i])]
        assert all(compatible(i,j) for i,j in combinations(chosen,2))
        assert all(compatible(i,j) for i in parent for j in chosen)
        assert all(owners[i]<=set(chosen) for i in chosen)
        actual=set().union(*(set(tuple(t) for t in recs[i]["edges"]) for i in chosen))
        assert actual=={t for t in covered if solver.value(covered[t])}
        scenarios.append(dict(parent_size=len(parent),verified_options=len(possible),chosen=chosen,
                              simultaneous_shared_mirrors=len(chosen),distinct_paired_edges=len(actual),
                              chamber_walls=len(parent)+len(chosen),solver=solver.status_name(status)))
    report=dict(chambers=scenarios,inputs={p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest() for p in files},
                source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    out.write_text(json.dumps(report,indent=2)+"\n")
    print([(r["parent_size"],r["simultaneous_shared_mirrors"],r["distinct_paired_edges"]) for r in scenarios])


if __name__=="__main__":
    main()
