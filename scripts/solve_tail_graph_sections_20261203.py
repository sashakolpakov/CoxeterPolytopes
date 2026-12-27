"""Certify feasibility of the graph extension at the previous positive excess."""
from fractions import Fraction as F
import os
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/"scripts")]
from scripts import register_tail_graph_rows_20261203 as install
from scripts import repair_cubical_outer_fiber_20261203 as repair
from research.global_formulation import cubical_face_counts as cubes
reg,outer=install.reg,install.outer
screen,native,conic,exact=reg.screen,reg.native,reg.conic,reg.exact
OUT=ROOT/"results/global_tail_graph_sections_native_20261203"


def solve(model,q,point,free,tag,bindings):
    phase,origins=repair.phase_rows(model,point,free)
    objective={repair.RELAX:F(-1)}
    path=OUT/tag
    report=native.solve_lp(phase,objective,seconds=100,output=path)
    audit=exact.verify_solution(phase,objective,report)
    result=dict(phase=audit,free=free,rows=len(phase["blocks"]))
    screen.bind(path/"result.json",bindings)
    if not audit["exact_optimum_verified"]:
        raise ValueError("Failed to verify phase-I optimum")
    if F(audit["upper_bound"])<0:
        result["farkas"]=repair.check_farkas(model,point,free,origins,report["dual"])
        return result,None
    values=dict(point)
    for v in free:
        values[v]+=F(report["primal"]["values"][v])
    result["new_values"]={v:values[v] for v in free if values[v]}
    primal=outer._report(model,q,dict(values=values,objective=conic.value(q,values)),None)
    result["full_check"]=exact.verify_solution(model,q,primal)
    if (not result["full_check"]["exact_primal_verified"] or conic.value(q,values)!=conic.value(q,point)
            or values["selected_height_index_56"]<=0):
        raise ValueError("The full model rejected the proposed positive-size repair")
    result["cube_counts"]={v:values[v] for v in cubes.variables()}
    result["four_face_counts"]={v:a for v,a in values.items() if v.startswith("count_h")}
    result["size"]=values["selected_height_index_56"]
    return result,primal


def minimum_tesseracts(model,point,free,bindings):
    phase,_=repair.phase_rows(model,point,free)
    blocks=[]
    for block in phase["blocks"][1:]:
        row=dict(block["entries"][0][0])
        row.pop(repair.RELAX)
        if row:
            blocks.append(dict(name=block["name"],entries=[[row]]))
    reduced=conic.model(free,blocks)
    objective={"compact_cube_f4":F(-1),"":-point["compact_cube_f4"]}
    trial=native.solve_lp(reduced,objective,seconds=80,output=OUT/"minimum_tesseracts")
    checked=exact.verify_solution(reduced,objective,trial)
    if not checked["exact_optimum_verified"]:
        raise ValueError("Compact tesseract minimum did not verify")
    screen.bind(OUT/"minimum_tesseracts/result.json",bindings)
    return dict(exact=checked,minimum=-F(checked["upper_bound"]))


def run(owner):
    if OUT.exists():
        raise ValueError("Use a fresh result directory")
    bindings={}
    for f in (__file__,repair.__file__,install.__file__,screen.__file__,native.__file__,conic.__file__,exact.__file__,outer.__file__):
        screen.bind(f,bindings)
    parent=reg._load_base(install.BASE,bindings)
    point,old=screen.load_point(parent["model"],parent["path"],parent["objective"],"witness",install.BASE/"full-exact.json",bindings)
    del parent
    child=reg._load_base(install.OUT,bindings)
    model,q=child["model"],child["objective"]
    new=sorted(set(model["variables"])-set(point))
    free=sorted(set(new)|set(cubes.variables()))
    point.update({v:F(0) for v in new})
    OUT.mkdir()
    results={}
    movable={v for v in model["variables"] if v.startswith(("count_","selected_height_index_"))}
    broad=sorted(set(free)|(movable-{"selected_height_index_56"}))
    for tag,domain in (("fixed_census",free),("movable_census",broad)):
        if set(domain)&set(q):
            raise ValueError("Incidence objective must be fixed in the phase-I solve")
        result,witness=solve(model,q,point,domain,tag,bindings)
        conic.write_json(OUT/(tag+".json"),result)
        results[tag]=dict(phase=result["phase"],full=result.get("full_check"))
        if witness:
            conic.write_json(OUT/"full-exact.json",witness)
            if tag=="fixed_census":
                results["minimum_tesseracts"]=minimum_tesseracts(model,point,free,bindings)
            break
    reg._audit_sources(bindings,owner)
    conic.write_json(OUT/"result.json",dict(model_sha256=native._sha(child["path"]),sections=results,
        parent_point=old,positive_size_witness=(OUT/"full-exact.json").is_file(),bindings=bindings))
    print("Verified sections",list(results),"positive size",(OUT/"full-exact.json").is_file(),flush=True)

if __name__=="__main__":
    fd,owner=native._lock()
    try:
        run(owner)
    finally:
        os.close(fd)
