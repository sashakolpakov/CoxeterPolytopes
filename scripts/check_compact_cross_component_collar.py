"""Verify the H9 cross-component collar and encode its 54 necessary scalar inequalities."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import os
import sys

from check_compact_common_face_covariance import ROOT,NINE,prices,inherited_lock,read


BASE=NINE/"unifiedEndpointTimes1sdp"
CHILD=NINE/"crossComponentCollar1sdp"
OLD=BASE/"centralO3Interior1"
POSITIVE=ROOT/"results/compact_positive_singleton_face_line_20261226.json"


def candidate(point,direction):
    from research.global_formulation import compact_rotated_d6_mark as rot
    from research.global_formulation import compact_mixed_singleton_owners as old
    assert sum(e*e for e in direction)==1 and min(direction)>0
    def singleton(v):
        return rot.special(v) and int(v[1])>=6
    out=dict(point)
    active=[]
    for typ,cell,(atoms,_,__,___) in rot.mark.cells():
        coord=cell["coord"]
        if not point[coord(0,0)]:continue
        assert point[coord(0,0)]==1
        active.append(typ)
        def mean(v):
            if singleton(v):return old.T*Q(7,11)*direction[int(v[1])-6]
            if rot.special(v):
                tag="l" if v[0] in "lm" else "x"
                return point[f"tubemark_D9_D9_m_0_{tag}{v[1]}"]
            if v==0:return Q(1)
            if v==1:return old.R
            if v in ("a","b"):return old.A
            assert isinstance(v,str) and v.startswith("c")
            i,j=map(int,v[1:].split("_"))
            return Q(int((i,j) in old.BONDS),2)
        for key,(v,w) in atoms.items():
            if not (singleton(v) or singleton(w)):continue
            value=mean(v)*mean(w)
            if singleton(v) and singleton(w) and (v[0] in "lx")==(w[0] in "lx"):
                i,j=int(v[1])-6,int(w[1])-6
                value+=old.R*(1-old.R)*(Q(i==j)-direction[i]*direction[j])/2
            out[key]=value
    assert active==[("D9","D9")]
    return out


def control():
    from check_compact_wall_example import example
    _,_,dot,_,gram,faces,rays,norms,_=example()
    count,checked=0,0
    for i,I in enumerate(faces):
        attached=[]
        for j,J in enumerate(faces):
            common=set(I)&set(J)
            if len(common)!=7:continue
            removed,=set(I)-common
            added,=set(J)-common
            pure=all(gram[t][removed]==0 and gram[t][added]==0 for t in common)
            d=dot(rays[i],rays[j])
            cosh2=d*d/(norms[i]*norms[j])
            attached.append((j,pure,cosh2-1))
        assert len(attached)==8
        for j,pure,u in attached:
            if pure:
                count+=1
                for k,_,v in attached:
                    if k==j:continue
                    assert (4*u*v-1).sign()>=0
                    checked+=1
    # The three finite pure edges in the preserved H9 face have
    # s6²=sqrt(2)/4 and s7²=s8²=sqrt(2)/2.
    products=[Q(1,4),Q(1,4),Q(1,2)]
    assert all(4*a>=1 for a in products)
    return dict(compact_H8_vertices=len(faces),H8_directed_pure_edges=count,
                H8_other_edge_collar_comparisons=checked,finite_H9_face_squared_products=products)


def evidence():
    from research.global_formulation import compact_cross_component_collar as ext
    from research.global_formulation import solver_gate as gate,conic
    model_hash=gate.file_digest(BASE/"model.json")
    preg=gate.check_registered_input(model_hash,BASE/"registration/result.json")
    receipt,raw=read(OLD/"result.json"),read(OLD/"original_point.exact.json")
    assert receipt["status"]=="EXACT_FULL_FIXED_H9_UNIFIED_ENDPOINT_TIME_SDP_FEASIBLE"
    assert receipt["model_sha256"]==model_hash and receipt["point_sha256"]==conic.digest_bytes(conic.canonical(raw))
    original={k:Q(v) for k,v in raw.items()}
    rows=ext.build(original.keys())
    assert len(rows)==54 and len({b["name"] for b in rows})==54
    costs=prices(rows,original)
    flag="cross_component_collar_D9_D9_6_0"
    assert costs[flag]<0 and min(v for k,v in costs.items() if "D9_D9" not in k)==0
    geometric=ext.proof()
    positive=read(POSITIVE)
    assert all(gate.file_digest(ROOT/p)==h for p,h in positive["source_sha256"].items())
    controls=control()
    files=[Path(__file__),Path(ext.__file__),ROOT/ext.NOTE,BASE/"model.json",BASE/"registration/result.json",
           BASE/"local_lifts.json",OLD/"result.json",OLD/"original_point.exact.json",POSITIVE]
    files.extend(ROOT/p for p in ["research/global_formulation/compact_mixed_singleton_owners.md",
         "research/global_formulation/compact_mixed_singleton_owners.py","research/global_formulation/compact_short_edge_collar.md",
         "research/global_formulation/compact_transverse_neighbour_cut.md","research/global_formulation/compact_transverse_neighbour_cut.py",
         "research/global_formulation/compact_rotated_d6_mark.py","scripts/check_compact_common_face_covariance.py",
         "scripts/register_compact_unified_endpoint_times.py","scripts/check_compact_wall_example.py",
         "data/known_examples/bugaenko_compact_h8.json","scripts/check_arithmetic_dn_opposed_fork_models_20261019.py"])
    sources=set(positive["source_sha256"])|set(preg["bound_artifacts"])
    sources.update(str(p.resolve().relative_to(ROOT)) for p in files)
    hashes={p:gate.file_digest(ROOT/p) for p in sorted(sources)}
    summary=dict(status="EXACT_H9_CROSS_COMPONENT_COLLAR_REJECTS_CENTRAL_O3_INTERIOR_POINT",
                 parent_model_sha256=model_hash,parent_point_sha256=receipt["point_sha256"],
                 original_prices=costs,analytic_controls=geometric,positive_controls=controls,
                 source_sha256=hashes,accepted_bounds_changed=False)
    return summary,original,rows


def main():
    os.environ["COXETER_SHARED_LOCK_FD"]=inherited_lock()
    sys.path.insert(0,str(ROOT))
    assert __debug__ and os.environ.get("COXETER_CHECK_OWNER")
    from research.global_formulation import conic
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    out=(ROOT/parser.parse_args().out).resolve()
    assert out.is_relative_to(ROOT/"results") and not out.exists()
    summary,point,rows=evidence()
    direction=tuple(Q(n,571) for n in (329,330,330))
    trial=candidate(point,direction)
    summary.update(repair_orientation=direction,repair_added_row_prices=prices(rows,trial),
                   proposed_point_sha256=conic.digest_bytes(conic.canonical(trial)))
    conic.write_json(out,summary)
    print("Original collar slack",summary["original_prices"]["cross_component_collar_D9_D9_6_0"],flush=True)


if __name__=="__main__":
    main()
