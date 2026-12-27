"""Resume only the six bounded K3 inherited support orbits from the complete census."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from check_compact_nine_k3_inherited_faces import solve_case
from check_compact_nine_k3_transverse_flats import wall_actions
from search_compact_nine_k3_nef_transverse_sections import SOURCE, incidence_metric
from solve_compact_distance_lp import ROOT, inherited_lock


def main():
    inherited_lock()
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--input",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    args=ap.parse_args()
    inp,out=(ROOT/args.input).resolve(),(ROOT/args.out).resolve()
    if not __debug__ or out.exists() or not out.is_relative_to(ROOT/"results"):
        raise ValueError("Use a fresh output in results/ with assertions enabled")
    prior=json.loads(inp.read_bytes())
    assert prior["min_support"]==7 and prior["max_support"]==10 and prior["start"]==0
    rows=prior["records"]
    assert len(rows)==prior["stop"]==prior["support_orbits"]
    assert dict(Counter(r["status"] for r in rows))==prior["statuses"]
    assert sum(r["orbit"] for r in rows)==prior["oriented_supports"]
    assert all(sha256((ROOT/f).read_bytes()).hexdigest()==digest for f,digest in prior["source_sha256"].items())
    source=Path(__file__).with_name("check_compact_nine_k3_inherited_faces.py").resolve()
    assert all(p.relative_to(ROOT).as_posix() in prior["source_sha256"] for p in (source,SOURCE))
    remain=[i for i,r in enumerate(rows) if r["status"] not in ("forced_cusp","unsat")]
    assert remain==[3010,3587,3597,3625,3654,3713]
    assert all(rows[i]["status"]=="budget" and rows[i]["samples"]==120 for i in remain)
    data=json.loads(SOURCE.read_bytes())
    gram,_,vw,ideal,edges=incidence_metric(data)
    active=[tuple(i for i,n in enumerate(row) if n==0) for row in vw]
    opp={i:[] for i in range(len(vw)) if i not in ideal}
    for a,b,ids in edges:
        for v,w in ((a,b),(b,a)):
            if v in opp:
                deleted=set(active[v])-set(ids)
                assert len(deleted)==1
                opp[v].append((deleted.pop(),w))
    assert all(len(active[i])==len(opp[i])==len({j for j,w in opp[i]})==10 for i in opp)
    geo=gram,vw,ideal,active,edges,opp
    actions=wall_actions(data["rank11_22_reconstruction"]["simple_roots"])
    records=[]
    for i in remain:
        old=rows[i]
        s,k=tuple(old["support"]),old["singleton"]
        orbit={(tuple(sorted(p[j] for j in s)),p[k]) for p in actions}
        assert k in s and (s,k)==min(orbit) and len(orbit)==old["orbit"]
        assert any(set(s)<=set(active[v]) for v in opp)
        result=solve_case(s,k,geo,60,2000)
        records.append(dict(index=i,support=s,singleton=k,orbit=len(orbit),**result))
    statuses=dict(Counter(r["status"] for r in records))
    result=dict(original_orbits=len(rows),resumed_indices=remain,seconds_per_case=60,
                maximum_samples_per_case=2000,records=records,statuses=statuses,
                source_sha256=prior["source_sha256"]|{p.relative_to(ROOT).as_posix():sha256(p.read_bytes()).hexdigest()
                                                     for p in (Path(__file__).resolve(),inp)})
    out.write_text(json.dumps(result,indent=2)+"\n")
    print("Six resumed inherited supports",statuses,flush=True)


if __name__=="__main__":
    main()
