"""Register all supported endpoint scalar and Gram tests and reoptimize the original deficit."""
from collections import Counter
from contextlib import redirect_stdout
from fractions import Fraction as Q
from itertools import combinations,permutations,product
from pathlib import Path
import gc
import os
import sys

import solve_compact_edge_dominance_lp as runner
from register_compact_edge_dominance import CHILD as FULL,ROOT,inherited_lock,read,register,write_child

BASE=runner.CHILD
CHILD=BASE.parent/"endpointScalarGram1lp"
MIXED=ROOT/"results/compact_mixed_axial_lp_20261226.json"
NOTE="research/global_formulation/compact_endpoint_scalar_gram_lp.md"


def gram_cuts(matrix,allowed,point,add,conic):
    ids=[i for i,line in enumerate(matrix) if line[i].keys()<=allowed]
    for i in ids:
        yield "diagonal_"+str(i),matrix[i][i]
    for i,j in combinations(ids,2):
        a,b,c=matrix[i][i],matrix[i][j],matrix[j][j]
        if not b or not b.keys()<=allowed:continue
        name=f"{i}_{j}"
        for sign in (-1,1):
            yield f"pair_{name}_{sign}",add((1,a),(2*sign,b),(1,c))
        av,bv,cv=[conic.value(z,point) for z in (a,b,c)]
        if min(av,cv)<0 or av*cv>=bv*bv:continue
        if av<cv:a,c,av=c,a,cv
        s=Q(round(1024*max(-1,min(1,bv/av))),1024) if av else Q(1 if bv>0 else -1)
        yield "signed_"+name,add((s*s,a),(-2*s,b),(1,c))


def all_pairs(edge,root):
    # Fixed rational time tangents, including all pairs regardless of parent mass.
    def tangent(s):return (1+s*s)**2/(2*(1-s*s)),-2*s**3/(1-s*s)
    alpha,beta=tangent(Q(3,4))
    for frame,C in edge.trace_forms()[2].items():
        tag="flow_"+frame.replace(":","_")+"_square_"
        for kind,pairs in edge.flow.components(frame):
            for (i,u),(j,v) in permutations(pairs,2):
                scale=root(C[i][i]*C[j][j])
                cross=edge.add(*[(C[i][k]*C[j][l],{tag+f"{min(k,l)}_{max(k,l)}":Q(1)}) for k,l in product(range(9),repeat=2)])
                pair={f"time_product_{kind}_{min(u,v)}_{max(u,v)}":Q(1)}
                yield f"mixed_{kind}_{u}_{v}",edge.add((1,cross),(-scale*alpha*alpha,pair),
                        (-scale*alpha*beta,{f"T_{kind}_{v}":1}),(-scale*beta,{f"W_{kind}_{u}":1}))


def coupled_rows(edge,root):
    def unit(v):return {v:Q(1)}
    C=edge.trace_forms()[2]["E8:1"]
    tips=[0,6,7]
    assert [[C[i][j] for j in tips] for i in tips]==[[4,4,6],[4,8,10],[6,10,16]]
    weights=[Q(1,2),Q(1,3),Q(1,6)]
    k2=sum(c*d*C[i][j]/root(C[i][i]*C[j][j]) for i,c in zip(tips,weights,strict=True)
           for j,d in zip(tips,weights,strict=True))
    s=Q(41,1000)
    assert (1-2*s)/(1+2*s)>k2
    m,t,tt=map(unit,("N_A1","T_A1_0","time_product_A1_0_0"))
    yield "singleton_three_tips",edge.add((1,t),(-s,m))
    yield "singleton_square_three_tips",edge.add((1,tt),(-s,t))
    for h in (Q(3,4),Q(7,8),Q(9,10),Q(1)):
        yield f"tip_energy_{h.numerator}_{h.denominator}",edge.add((k2,unit("E_E8")),(-2*h+h*h,m),(4*h,t))
    for j in range(8):
        yield f"singleton_time_to_axial_{j}",edge.add((1,unit(f"X_E8_{j}")),(2,t),(-1,m))
        yield f"singleton_square_to_time_{j}",edge.add((1,unit(f"time_product_E8_{j}_{j}")),(4,tt),(-1,m))
        yield f"singleton_to_sech_{j}",edge.add((2,unit(f"Y_E8_{j}")),(2,t),(-1,m))
    for (kind,j),(lo,hi) in edge.half.support().items():
        h=f"{kind}_{j}";minimum=2*lo/(1+lo*lo)
        yield "supported_time_square_"+h,edge.add((1,unit(f"time_product_{h}_{j}")),(-minimum,unit("T_"+h)))


def freeze():
    sys.path.insert(0,str(ROOT))
    from research.global_formulation import conic,solver_gate as gate,compact_edge_axial_dominance as edge
    from research.global_formulation.compact_distances import root
    meta={}
    pins=set()
    for place in (BASE,FULL):
        rec=gate.check_registered_input(gate.file_digest(place/"model.json"),place/"registration/result.json")
        pins.update(rec["bound_artifacts"])
    original=conic.read_model(BASE/"model.json")
    full=conic.read_model(FULL/"model.json")
    cert=read(BASE/"soplex/original_check.json")
    raw=read(BASE/"soplex/result.json")["primal"]["values"]
    point={k:Q(v) for k,v in raw.items()}
    assert cert["exact"]["exact_optimum_verified"] and cert["point_sha256"]==conic.digest_bytes(conic.canonical(point))
    assert set(point)==set(original["variables"])
    allowed=point.keys()|{""}
    zero={next(iter(row)) for row in original["equations"] if "" not in row and len(row)==1}
    # Rows which differ only by coordinates already fixed to zero are equivalent.
    def signature(row):
        return tuple(sorted((k,v) for k,v in row.items() if k not in zero and v))
    scalar={signature(b["entries"][0][0]) for b in original["blocks"]}
    scalar.add(())
    already={signature(f) for f in original["equations"]}
    already.add(())
    equations={}
    for name,f in zip(full["metadata"]["equality_labels"],full["equations"],strict=True):
        if f.keys()<=allowed and (key:=signature(f)) not in already:
            equations["endpoint_transfer_"+name]=f;already.add(key)
    blocks=[]
    counts=Counter()
    def append(name,row,kind):
        assert row.keys()<=allowed
        key=signature(row)
        if key in scalar:return
        scalar.add(key);counts[kind]+=1
        blocks.append(dict(name="endpoint_scalar_"+name,entries=[[row]]))
    for b in full["blocks"]:
        M=b["entries"];name=b["name"]
        if len(M)==1:
            if M[0][0].keys()<=allowed:append("transfer_"+name,M[0][0],"scalar_transfer")
        else:
            for tag,row in gram_cuts(M,allowed,point,edge.add,conic):
                append("gram_"+name+"_"+tag,row,tag.split("_")[0])
    del full,already
    gc.collect()
    mix=read(MIXED)
    assert mix["status"]=="EXACT_MIXED_AXIAL_PAIR_PRICES" and mix["point_sha256"]==cert["point_sha256"]
    assert all(gate.file_digest(ROOT/name)==sha for name,sha in mix["source_sha256"].items())
    assert len(mix["negative"])==18
    for name in mix["negative"]:
        row={k:Q(v) for k,v in mix["rows"][name]["negative_row"].items()}
        assert conic.value(row,point)==Q(mix["rows"][name]["gram_scaled_slack"])<0
        append("separating_"+name,row,"mixed_separating")
    for name,row in all_pairs(edge,root):append(name,row,"mixed_all")
    for name,row in coupled_rows(edge,root):
        if name=="singleton_square_three_tips":assert conic.value(row,point)<0
        append(name,row,"singleton_and_support")
    del scalar
    negative=[b["name"] for b in blocks if conic.value(b["entries"][0][0],point)<0]
    broken=[k for k,v in equations.items() if conic.value(v,point)]
    assert negative and len({b["name"] for b in blocks})==len(blocks)
    labels=original["metadata"]["equality_labels"]
    assert not equations.keys()&set(labels)
    meta=dict(original["metadata"],actual_polytope_lift=NOTE,equality_labels=labels+list(equations),
                uniform_strengthening_level=original["metadata"]["uniform_strengthening_level"]+1)
    shape=dict(original,equations=original["equations"]+list(equations.values()))
    CHILD.mkdir()
    write_child(shape,blocks,meta,conic,base=BASE,child_dir=CHILD)
    child=conic.read_model(CHILD/"model.json")
    assert child==dict(shape,metadata=meta,blocks=original["blocks"]+blocks)
    assert gate.scientific_contract(child)["intrinsic_feature_coordinates"]==26
    counts=dict(by_class=dict(counts),retained_scalar=len(original["blocks"]),added_equations=len(equations),
                added_blocks=len(blocks),equations=len(child["equations"]),variables=len(child["variables"]),scalar_cones=len(child["blocks"]))
    del original,child,equations,shape,blocks,point
    gc.collect()
    for name in ("reference.json","objective.json"):os.link(BASE/name,CHILD/name)
    pins.update(mix["source_sha256"])
    paths=[ROOT/NOTE,Path(__file__).resolve(),MIXED,BASE/"soplex/original_check.json",BASE/"soplex/result.json",
           ROOT/"research/global_formulation/compact_e8_bounded_star.md",ROOT/"research/global_formulation/compact_e8_opening_rows.md",
           ROOT/"research/global_formulation/compact_mixed_axial_dominance.md",
           ROOT/"scripts/solve_compact_edge_dominance_lp.py"]
    pins.update(str(p.relative_to(ROOT)) for p in paths)
    hashes={f:gate.file_digest(ROOT/f) for f in sorted(pins)}
    conic.write_json(CHILD/"local_lifts.json",dict(status="EXACT_REGISTERED_ENDPOINT_GRAM_SCALAR_TRANSFERS_PASSED",
        source_bindings=hashes,parent_optimal_point_sha256=cert["point_sha256"],negative_new_rows=negative,
        failed_transferred_equations=broken,**counts,accepted_bounds_changed=False))
    conic.write_json(CHILD/"family.json",dict(family_id="fixed_nine_endpoint_scalar_gram_tests",
        parameter_domain="Every compact H9 chamber covered by the registered two-frame diameter model.",
        uniform_lift_argument=NOTE,source_references=sorted(pins),implementation_modules=sorted(pins),
        local_lift_receipt=str((CHILD/"local_lifts.json").relative_to(ROOT)),moment_registry="All parent coordinate definitions and 26 features.",
        rank_conditions_treatment="Each projected PSD test is evaluated on a specified rational rank-one direction.",
        independence_status="The exact optimal E8+A1 parent assignment has negative original-coordinate prices."))
    with open(os.devnull,"w") as sink,redirect_stdout(sink):register(BASE/"model.json",CHILD/"model.json",CHILD)
    sha=gate.file_digest(CHILD/"model.json");gate.check_registered_input(sha,CHILD/"registration/result.json")
    conic.write_json(CHILD/"result.json",dict(status="REGISTERED_FIXED_H9_ENDPOINT_SCALAR_GRAM_LP",model_sha256=sha,
                    **counts,parent_model_sha256=gate.file_digest(BASE/"model.json"),accepted_bounds_changed=False))
    print("Registered scalar endpoint Gram LP",counts,"old negative rows",len(negative),flush=True)


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT));sys.set_int_max_str_digits(300000)
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    if not CHILD.exists():freeze()
    runner.CHILD=CHILD
    runner.main()


if __name__=="__main__":
    main()
